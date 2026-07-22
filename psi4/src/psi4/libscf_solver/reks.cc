/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#include "reks.h"
#include "reks_arch.h"
#include "reks_diis_step.h"
#include "reks_objectives.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libpsio/psio.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/factory.h"
#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libqt/qt.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/physconst.h"

#include <cmath>
#include <algorithm>
#include <string>
#include <array>
#include <limits>
#include <set>
#include <chrono>
#include <tuple>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace psi {
namespace scf {

namespace {

// RAII wall-time accumulator into a named bucket. nullptr bucket -> no-op.
class ScopedStage {
   public:
    ScopedStage(std::map<std::string, double>* bucket, const char* key)
        : bucket_(bucket), key_(key) {
        if (bucket_) start_ = std::chrono::steady_clock::now();
    }
    ~ScopedStage() { release(); }
    void release() {
        if (bucket_) {
            (*bucket_)[key_] += std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - start_)
                                    .count();
            bucket_ = nullptr;
        }
    }
    ScopedStage(const ScopedStage&) = delete;
    ScopedStage& operator=(const ScopedStage&) = delete;

   private:
    std::map<std::string, double>* bucket_;
    const char* key_;
    std::chrono::steady_clock::time_point start_;
};

// Returns true iff user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

// Returns the Data entry for whichever alias the user set; throws if both
// were set. Precondition: alias_changed() holds, else returns primary's
// (default-valued) Data.
Data& read_alias(Options& opts,
                 const std::string& primary,
                 const std::string& alias) {
    const bool p = opts[primary].has_changed();
    const bool a = opts[alias].has_changed();
    if (p && a) {
        reks::report::input_error("Specify only one of '" + primary + "' and '" + alias +
                                  "' (both were set).");
    }
    return a ? opts[alias] : opts[primary];
}

// One config-pool array (flat SA list or one SI row) -> global K indices.
// Element is a name (resolved) or an int index; no range/dup validation here.
std::vector<int> parse_config_indices(Data& arr, const reks::studio::Catalog& cat) {
    std::vector<int> out;
    const int n = static_cast<int>(arr.size());
    out.reserve(n);
    for (int i = 0; i < n; ++i) {
        const std::string t = arr[i].type();
        if (t == "string" || t == "istring") {
            const std::string nm = arr[i].to_string();
            const int K = reks::studio::find_config_index(cat, nm);
            if (K < 0)
                reks::report::input_error(
                    "Unknown REKS config name '" + nm +
                    "'. Valid names for this active space: " +
                    reks::studio::config_names_csv(cat) + ".");
            out.push_back(K);
        } else {
            out.push_back(static_cast<int>(arr[i].to_double()));
        }
    }
    return out;
}

}  // anonymous namespace

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func)
    : HF(ref_wfn, func, Process::environment.options, PSIO::shared_object()) {
    reks_common_init();
}

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func, Options& options,
           std::shared_ptr<PSIO> psio)
    : HF(ref_wfn, func, options, psio) {
    reks_common_init();
}

REKS::~REKS() {
    if (uv_potential_) {
        uv_potential_->finalize();
    }
    if (rv_potential_) {
        rv_potential_->finalize();
    }
}

void REKS::setup_potential() {
    if (functional_->needs_xc()) {
        polarized_functional_ = functional_->build_polarized();
        uv_potential_ = std::make_shared<psi::UV>(polarized_functional_, basisset_, options_);
        uv_potential_->initialize();

        rv_potential_ = std::make_shared<psi::RV>(functional_, basisset_, options_);
        rv_potential_->initialize();

        uv_potential_->share_collocation_cache_from(*rv_potential_);

        if (reks_debug_ >= 1) {
            outfile->Printf("\n  REKS: Initialized UV potential for spin-polarized XC\n");
            outfile->Printf("        Functional: %s -> %s (polarized)\n", functional_->name().c_str(),
                            polarized_functional_->name().c_str());
            outfile->Printf("  REKS: Initialized RV potential for closed-shell XC on Da_\n");
        }
    }
}

void REKS::save_density_and_energy() { Dold_->copy(Da_); }

double REKS::compute_initial_E() { return nuclearrep_ + Da_->vector_dot(H_); }

void REKS::damping_update(double damp) {
    Da_->scale(1.0 - damp);
    Da_->axpy(damp, Dold_);
}

int REKS::complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                  int n_loaded, int h) {
    const int nso = C->rowspi()[h];
    const int nmo = C->colspi()[h];
    if (!S || !X) {
        throw PSIEXCEPTION(
            "REKS::complete_orbital_basis: S_ or X_ is null at guess time");
    }

    double** Cp = C->pointer(h);
    double** Sp = S->pointer(h);
    double** Xp = X->pointer(h);

    constexpr double FILL_TOL = 1.0e-8;
    // Squared S-norm below which a loaded column is spanned by its predecessors. Looser
    // than FILL_TOL: normalizing such a column amplifies noise by 1/sqrt(DEP_TOL).
    constexpr double DEP_TOL = 1.0e-6;
    // max|Cl^T S Cl - I|, Cl = C[:, 0..n_loaded-1], under which the loaded block needs
    // no repair.
    constexpr double SKIP_TOL = 1.0e-10;

    // G = Cl^T S Cl, worst = max|G - I|; the lda=nmo stride selects Cl's columns out of C.
    bool loaded_ok = false;
    if (n_loaded > 0) {
        std::vector<double> T((size_t)nso * n_loaded);
        std::vector<double> G((size_t)n_loaded * n_loaded);
        C_DGEMM('N', 'N', nso, n_loaded, nso, 1.0, Sp[0], nso, Cp[0], nmo, 0.0,
                T.data(), n_loaded);
        C_DGEMM('T', 'N', n_loaded, n_loaded, nso, 1.0, Cp[0], nmo, T.data(), n_loaded,
                0.0, G.data(), n_loaded);
        double worst = 0.0;
        for (int i = 0; i < n_loaded; ++i)
            for (int j = 0; j < n_loaded; ++j)
                worst = std::max(worst,
                                 std::abs(G[(size_t)i * n_loaded + j] - (i == j ? 1.0 : 0.0)));
        loaded_ok = (worst <= SKIP_TOL);
    }
    if (loaded_ok && n_loaded == nmo) return n_loaded;

    // Column-major scratch: C columns are strided by nmo, MGS inner loops need them
    // contiguous.
    std::vector<double> Ck((size_t)nmo * nso);
    std::vector<double> SCk((size_t)nmo * nso);
    std::vector<double> c(nso);

    // Accept column k: Ck[k] = c, SCk[k] = S c.
    auto accept = [&](int k) {
        double* ck = &Ck[(size_t)k * nso];
        for (int mu = 0; mu < nso; ++mu) ck[mu] = c[mu];
        double* sck = &SCk[(size_t)k * nso];
        for (int mu = 0; mu < nso; ++mu) {
            const double* Srow = Sp[mu];
            double acc = 0.0;
            for (int nu = 0; nu < nso; ++nu) acc += Srow[nu] * c[nu];
            sck[mu] = acc;
        }
    };
    // Modified Gram-Schmidt, two passes, against accepted cols 0..upto-1. Sequential in
    // k, c updated in place:  c <- c - (sck . c) ck,  sck = S ck.
    auto orthogonalize = [&](int upto) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < upto; ++k) {
                const double* sck = &SCk[(size_t)k * nso];
                double ov = 0.0;
                for (int mu = 0; mu < nso; ++mu) ov += sck[mu] * c[mu];
                if (ov == 0.0) continue;
                const double* ck = &Ck[(size_t)k * nso];
                for (int mu = 0; mu < nso; ++mu) c[mu] -= ov * ck[mu];
            }
        }
    };
    auto s_norm_sq = [&]() {
        double sq = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            const double* Srow = Sp[mu];
            double sx = 0.0;
            for (int nu = 0; nu < nso; ++nu) sx += Srow[nu] * c[nu];
            sq += c[mu] * sx;
        }
        return sq;
    };

    // Loaded columns are S-orthonormalized, not trusted.
    int kept = 0;
    if (loaded_ok) {
        // Already orthonormal; the fill below still needs S times each loaded column.
        for (int j = 0; j < n_loaded; ++j) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Cp[mu][j];
            accept(j);
        }
        kept = n_loaded;
    } else {
        for (int j = 0; j < n_loaded; ++j) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Cp[mu][j];
            orthogonalize(kept);
            const double sq = s_norm_sq();
            if (sq > DEP_TOL) {
                const double inv = 1.0 / std::sqrt(sq);
                for (int mu = 0; mu < nso; ++mu) c[mu] *= inv;
                accept(kept);
                ++kept;
            }
        }
    }

    int x_cursor = 0;
    // Fill columns kept..nmo-1 from X, taking successive X columns until one is
    // independent of the accepted set (squared S-norm > FILL_TOL) via the same MGS
    // projection.
    for (int j = kept; j < nmo; ++j) {
        bool placed = false;

        while (!placed && x_cursor < X->colspi()[h]) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Xp[mu][x_cursor];
            ++x_cursor;

            orthogonalize(j);

            const double sq = s_norm_sq();
            if (sq > FILL_TOL) {
                const double inv = 1.0 / std::sqrt(sq);
                for (int mu = 0; mu < nso; ++mu) c[mu] *= inv;
                accept(j);
                placed = true;
            }
        }

        if (!placed) {
            throw PSIEXCEPTION(
                "REKS::complete_orbital_basis: ran out of canonical-orthogonalizer "
                "columns before filling Ca_. Possible degenerate AO basis.");
        }
    }

    // Every column 0..nmo-1 is written, so dropped columns leave no stale data.
    for (int mu = 0; mu < nso; ++mu)
        for (int j = 0; j < nmo; ++j) Cp[mu][j] = Ck[(size_t)j * nso + mu];
    return kept;
}

// The whole proxy occupation lands in irrep 0: REKS forces C1.
void REKS::find_occupation() {
    if (multiplicity_ > 1) {
        const int n_occ_proxy = Ncore_ + catalog_.data->n_active_orbitals;
        for (int h = 0; h < nirrep_; ++h) {
            nalphapi_[h] = (h == 0) ? n_occ_proxy : 0;
            nbetapi_[h] = nalphapi_[h];
        }
    } else {
        HF::find_occupation();
    }
}

void REKS::guess() {
    std::string guess_type = options_.get_str("GUESS");

    if (guess_type != "READ" || !guess_Ca_) {
        HF::guess();
        return;
    }

    if (print_) {
        outfile->Printf(
            "  SCF Guess: REKS orbitals restored from previous computation "
            "(REKS::guess override).\n\n");
    }

    std::string reference = options_.get_str("REFERENCE");
    bool single_orb = (reference == "RHF");

    if (single_orb) {
        guess_Cb_ = guess_Ca_;
    } else if (!guess_Cb_) {
        throw PSIEXCEPTION("REKS::guess READ: guess_Ca was set but guess_Cb is missing.");
    }

    if (guess_Ca_->nirrep() != nirrep_ || guess_Cb_->nirrep() != nirrep_) {
        throw PSIEXCEPTION("REKS::guess READ: irrep count of guess orbitals does not match wavefunction.");
    }
    if (guess_Ca_->rowspi() != nsopi_ || guess_Cb_->rowspi() != nsopi_) {
        throw PSIEXCEPTION("REKS::guess READ: nsopi of guess orbitals does not match wavefunction.");
    }

    int n_loaded_a[8] = {0};
    for (int h = 0; h < nirrep_; ++h) {
        const int ncols = std::min(guess_Ca_->colspi()[h], nmopi_[h]);
        n_loaded_a[h] = ncols;
        // Both sides are row-major: a row segment of the leading ncols columns is contiguous.
        for (int mu = 0; mu < nsopi_[h]; ++mu) {
            C_DCOPY(ncols, guess_Ca_->pointer(h)[mu], 1, Ca_->pointer(h)[mu], 1);
        }
    }

    int n_loaded_b[8] = {0};
    if (single_orb) {
        Cb_ = Ca_;
    } else {
        for (int h = 0; h < nirrep_; ++h) {
            const int ncols = std::min(guess_Cb_->colspi()[h], nmopi_[h]);
            n_loaded_b[h] = ncols;
            for (int mu = 0; mu < nsopi_[h]; ++mu) {
                C_DCOPY(ncols, guess_Cb_->pointer(h)[mu], 1, Cb_->pointer(h)[mu], 1);
            }
        }
    }

    auto report_dropped = [&](const char* label, int h, int kept, int n_loaded) {
        if (kept >= n_loaded) return;
        outfile->Printf(
            "  REKS READ: WARNING -- %s irrep %d: %d of %d loaded MOs were linearly "
            "dependent in the current AO metric and were dropped; refilled from the\n"
            "    canonical orthogonalizer. Columns after the first drop shifted, so the\n"
            "    active-window layout may no longer match guess_mo_swaps.\n",
            label, h, n_loaded - kept, n_loaded);
    };
    for (int h = 0; h < nirrep_; ++h) {
        int kept = complete_orbital_basis(Ca_, S_, X_, n_loaded_a[h], h);
        report_dropped("Ca", h, kept, n_loaded_a[h]);
    }
    if (!single_orb) {
        for (int h = 0; h < nirrep_; ++h) {
            int kept = complete_orbital_basis(Cb_, S_, X_, n_loaded_b[h], h);
            report_dropped("Cb", h, kept, n_loaded_b[h]);
        }
    }

    // Write the READ guess into reel_.fon_state per FON generation: gen 0 from
    // guess_fon_, gen >= 1 from guess_fon_upper_[gen]. FONs clamp into (0, 2). A
    // size mismatch clears that generation's guess.
    if (catalog_.data) {
        constexpr double fon_bnd_margin = 1e-8;
        auto restore_fon_layer = [&](int gen, SharedMatrix& src) {
            if (!src) return;
            const auto& act = sa_cassette_.geminals_active[gen];
            const int n    = static_cast<int>(act.size());
            const int rows = src->nrow();
            const int got  = rows * src->ncol();
            const char letter = reks::studio::generation_letter(gen);
            if (got != n) {
                outfile->Printf(
                    "  REKS READ: WARNING -- %c-FON guess size %d does not match active "
                    "count %d; falling back to default FON=1.0.\n", letter, got, n);
                src.reset();
                return;
            }
            double** Gp = src->pointer(0);
            outfile->Printf("  REKS READ: restoring %c-FON from saved wavefunction:\n", letter);
            for (int k = 0; k < n; ++k) {
                double f_raw = (rows == 1) ? Gp[0][k] : Gp[k][0];
                double f = f_raw;
                if (f > 2.0 - fon_bnd_margin) f = 2.0 - fon_bnd_margin;
                if (f < 0.0 + fon_bnd_margin) f = 0.0 + fon_bnd_margin;
                // A FON saved at the boundary reloads equal to it; report only real moves.
                const bool clamped = (f != f_raw);
                reel_.fon_state.layers[gen][act[k]] = {f, 2.0 - f};
                if (clamped)
                    outfile->Printf("    %c[%d] = %.12f  (clamped from %.12f)\n", letter, k, f, f_raw);
                else
                    outfile->Printf("    %c[%d] = %.12f\n", letter, k, f);
            }
        };
        restore_fon_layer(0, guess_fon_);
        for (int gen = 1; gen < sa_cassette_.n_generations(); ++gen)
            restore_fon_layer(gen, guess_fon_upper_[gen]);
    }

    if (reks_debug_ >= 1 && catalog_.data) {
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& act = sa_cassette_.geminals_active[gen];
            if (act.empty()) continue;
            const char letter = reks::studio::generation_letter(gen);
            outfile->Printf("  [READ_DBG] REKS::guess() post-restore %c-FON:", letter);
            for (int k = 0; k < static_cast<int>(act.size()); ++k)
                outfile->Printf(" %c%d=%.15f", letter, k,
                                reel_.fon_state.layers[gen][act[k]].p);
            outfile->Printf("\n");
        }
    }

    // Seed Fa_ from the saved wavefunction; skip on shape mismatch.
    if (guess_Fa_) {
        if (guess_Fa_->nirrep() == nirrep_ && guess_Fa_->rowspi() == nsopi_
                && guess_Fa_->colspi() == nsopi_) {
            Fa_->copy(guess_Fa_);
            if (!single_orb && Fb_ && Fb_.get() != Fa_.get()) {
                Fb_->copy(guess_Fa_);
            }
            if (reks_debug_ >= 1) {
                outfile->Printf("  [READ_DBG] REKS::guess() seeded Fa_ from guess_Fa_, "
                                "||Fa||_F=%.4e trace=%.6e\n",
                                Fa_->rms() * Fa_->nrow(), Fa_->trace());
            }
        } else {
            outfile->Printf(
                "  REKS READ: WARNING -- guess_Fa_ shape (%dx%d) does not "
                "match Fa_; Fa transport skipped.\n",
                guess_Fa_->nrow(), guess_Fa_->ncol());
        }
    }

    if (S_) {
        // Orthonormality in the AO metric: G = C^T S C must equal I.
        // Diagnostic only, no side effects on the wavefunction.
        auto G_ortho = linalg::triplet(Ca_, S_, Ca_, true, false, false);
        const int nmo = G_ortho->colspi()[0];
        double** Gp = G_ortho->pointer(0);
        double max_diag_err = 0.0, max_offdiag = 0.0;
        for (int i = 0; i < nmo; ++i) {
            for (int j = 0; j < nmo; ++j) {
                const double s = Gp[i][j];
                if (i == j) max_diag_err = std::max(max_diag_err, std::abs(s - 1.0));
                else max_offdiag = std::max(max_offdiag, std::abs(s));
            }
        }
        constexpr double ORTHO_TOL = 1e-8;
        if (max_diag_err > ORTHO_TOL || max_offdiag > ORTHO_TOL) {
            outfile->Printf("  REKS READ: WARNING -- Ca is NOT orthonormal in the current "
                            "AO metric after re-orthonormalization:\n");
            outfile->Printf("    max|diag(C^T S C) - 1| = %.3e\n", max_diag_err);
            outfile->Printf("    max|offdiag(C^T S C)|  = %.3e\n", max_offdiag);
            outfile->Printf("    complete_orbital_basis failed to repair the guess metric; "
                            "the SCF cannot recover it.\n");
        } else if (reks_debug_ >= 1) {
            outfile->Printf("  [READ_DBG] REKS::guess() orthonormality check: "
                            "max|diag-1|=%.2e  max|off|=%.2e (OK)\n",
                            max_diag_err, max_offdiag);
        }
    }

    format_guess();
    form_D();
    iteration_ = -1;
}

void REKS::form_V() {
    if (!rv_potential_) return;

    rv_potential_->set_D({Da_});
    rv_potential_->compute_V({Va_});  // Vb_ aliases Va_
}

void REKS::finalize() {
    // Print the converged E[SA-REKS] energy decomposition (per-config + extra-microstate terms).
    if (catalog_.data && !sa_cassette_.K_indices.empty()) {
        std::vector<double> e_config;
        e_config.reserve(sa_cassette_.K_indices.size());
        for (int K : sa_cassette_.K_indices) e_config.push_back(get_config_energy(K));
        std::vector<double> e_extra;
        const int n_extra = sa_cassette_.n_extra_microstates();
        e_extra.reserve(n_extra);
        for (int e = 0; e < n_extra; ++e)
            e_extra.push_back(reel_.E_L[sa_cassette_.n_catalog_microstates() + e]);
        reks::report::print_sa_energy_decomposition(
            sa_cassette_, e_config, e_extra,
            energies_["REKS SA"], energies_["IPR Penalty"], energies_["VV10"]);
    }

    print_ipr_final_diagnostic();

    if (use_gvb_diis_ && gvb_verdict_trips_ > 0 && reks_debug_ >= 1)
        outfile->Printf("  [GVB-VERDICT] iter=%d rollbacks=%d best_gorb=%.3e\n", iteration_,
                        gvb_verdict_trips_, gvb_best_gorb_);

    if (use_gvb_diis_) report_convergence_quality();

    reel_.lagrangians_frozen = true;

    // Persist each active FON generation + active-space metadata.
    if (catalog_.data) {
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& act = sa_cassette_.geminals_active[gen];
            const int n = static_cast<int>(act.size());
            if (n == 0) continue;
            const std::string base = reks::studio::fon_array_name(gen);
            auto fon_mat  = std::make_shared<Matrix>(base, 1, n);
            auto fon_meta = std::make_shared<Matrix>(base + " META", 3, n);
            for (int k = 0; k < n; ++k) {
                const int g = act[k];
                const auto& tmpl = sa_cassette_.geminal_templates()[g];
                fon_mat->set(0, k, reel_.fon_state.layers[gen][g].p);
                fon_meta->set(0, 0, k, static_cast<double>(tmpl.scheme));
                fon_meta->set(0, 1, k, static_cast<double>(tmpl.orbitals[0]));
                fon_meta->set(0, 2, k, static_cast<double>(tmpl.orbitals[1]));
            }
            set_array_variable(base, fon_mat);
            set_array_variable(base + " META", fon_meta);
        }
        set_scalar_variable("REKS N ACTIVE ELECTRONS",
                            static_cast<double>(sa_cassette_.n_electrons()));
        set_scalar_variable("REKS N ACTIVE ORBITALS",
                            static_cast<double>(sa_cassette_.n_active_orbitals()));
        set_scalar_variable("REKS SCHEME",
                            static_cast<double>(sa_cassette_.scheme()));
        set_scalar_variable("REKS G",
                            static_cast<double>(sa_cassette_.n_orbitals_per_geminal()));
        // W_PPS only exists for catalogs that carry a PPS1 config (S=0 sectors).
        const int k_pps = reks::studio::find_config_index(catalog_, "PPS1");
        if (k_pps >= 0)
            set_scalar_variable("REKS W_PPS", sa_cassette_.w_configs[k_pps]);
        if (!sa_cassette_.K_weights.empty()) {
            const auto& saw = sa_cassette_.K_weights;
            auto saw_mat = std::make_shared<Matrix>("REKS SA_WEIGHTS", 1,
                                                    static_cast<int>(saw.size()));
            for (size_t i = 0; i < saw.size(); ++i) {
                saw_mat->set(0, static_cast<int>(i), saw[i]);
            }
            set_array_variable("REKS SA_WEIGHTS", saw_mat);
        }
        if (reks_debug_ >= 1) {
            outfile->Printf("  REKS SAVE: persisted FON vectors and active-space metadata (");
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen)
                outfile->Printf("%s%c=%zu", gen ? ", " : "",
                                reks::studio::generation_letter(gen),
                                sa_cassette_.geminals_active[gen].size());
            outfile->Printf(")\n");
        }
    }

    if (!si_cassettes_.empty()) {
        {
            // Entry i = the cassette's position in SI_REKS_CONFIGS (0..N-1).
            const int N = static_cast<int>(si_cassettes_.size());
            auto list = std::make_shared<Matrix>("SSR SI LIST", 1, N);
            for (int i = 0; i < N; ++i)
                list->set(0, 0, i, static_cast<double>(i));
            set_array_variable("SSR SI LIST", list);
        }

        si_computed_ = false;
        compute_si();

        // Cassette-independent data built once: dipole integrals and the
        // active-orbital pair ERIs (frozen orbitals/active space).
        DipoleIntegralCache dip_cache;
        if (reks::studio::has_diabatic_rdm(catalog_)) {
            timer_on("REKS: dipole_mo_cache");
            dip_cache = build_dipole_integral_cache();
            timer_off("REKS: dipole_mo_cache");
        }

        reks::ActiveEriTiles pair_eris_for_print;
        {
            const auto& sa_micro = sa_cassette_.microstates();
            const bool sa_ran = !sa_micro.empty() &&
                std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD;
            const int n_act_for_print = static_cast<int>(active_mo_indices_.size());
            if (sa_ran && n_act_for_print >= 2) {
                std::vector<std::pair<int,int>> full_pairs;
                full_pairs.reserve(static_cast<size_t>(n_act_for_print) * (n_act_for_print - 1) / 2);
                for (int p = 0; p < n_act_for_print; ++p)
                    for (int q = p + 1; q < n_act_for_print; ++q) full_pairs.emplace_back(p, q);
                pair_eris_for_print = compute_active_mo_eri(active_mo_indices_, full_pairs);
            }
        }

        bool mo_consistency_printed = false;
        for (size_t i = 0; i < si_cassettes_.size(); ++i) {
            const reks::studio::Cassette& cassette = si_cassettes_[i];
            const reks::SIResult&         sir      = si_results_[i];
            const int si_cassette_pos = static_cast<int>(i);

            std::vector<double> rho_diab;
            if (reks::studio::has_diabatic_rdm(catalog_)) {
                timer_on("REKS: build_diabatic_rdm");
                ScopedStage _ss_bdr(reks_debug_ >= 1 ? &post_scf_times_ : nullptr,
                                    "build_diabatic_rdm");
                rho_diab = reks::rdm::diabatic(reel_, cassette);
                timer_off("REKS: build_diabatic_rdm");
            }

            SIProperties props = compute_state_properties(cassette, sir, rho_diab, dip_cache);

            const auto& sa_micro = sa_cassette_.microstates();
            if (!sa_micro.empty() &&
                std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD) {
                if (reks_debug_ >= 2 && !mo_consistency_printed) {
                    print_mo_consistency();
                    mo_consistency_printed = true;
                }
                if (reks_debug_ >= 2) print_f_reks_mo_debug();

                print_state_properties_header(cassette, si_cassette_pos);

                reks::report::print_microstate_energies(
                    sa_cassette_, cassette.microstates_active, reel_.E_L);
                print_fon_table(cassette);

                reks::report::print_lagrangian_eri_table(
                    sa_cassette_, reel_.lagrangians, pair_eris_for_print);

                print_si_hamiltonian_overlap(cassette, sir);
                reks::report::print_adiabatic_energies(sir);
                reks::report::print_excitation_energies(sir);

                print_state_dipoles(props, si_cassette_pos, sir);
            }

            register_si_wfn_variables(si_cassette_pos, sir, props,
                                      /*primary_alias=*/ i == 0, rho_diab);

            auto nos = compute_state_natural(cassette, sir, rho_diab);
            print_state_natural(nos, si_cassette_pos, cassette, sir, rho_diab);
            register_natural_wfn_variables(si_cassette_pos, nos,
                                           /*primary_alias=*/ i == 0);
        }
    }

    if (uv_potential_) {
        uv_potential_->finalize();
    }
    if (rv_potential_) {
        rv_potential_->finalize();
    }

    // L_mn = sum_i eps_i C_mi C_ni  (over occupied orbitals)
    for (int h = 0; h < nirrep_; ++h) {
        for (int m = 0; m < Lagrangian_->rowdim(h); ++m) {
            for (int n = 0; n < Lagrangian_->coldim(h); ++n) {
                double sum = 0.0;
                for (int i = 0; i < nalphapi_[h]; ++i) {
                    sum += epsilon_a_->get(h, i) * Ca_->get(h, m, i) * Ca_->get(h, n, i);
                }
                Lagrangian_->set(h, m, n, sum);
            }
        }
    }

    Dold_.reset();
    G_.reset();
    J_.reset();
    K_.reset();
    wK_.reset();

    HF::finalize();
}

SharedMatrix REKS::build_generalized_fock() const {
    ScopedStage _ss_bgf(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "build_generalized_fock");

    timer_on("REKS: build_generalized_fock");

    int nmo = Ca_->colspi()[0];
    int n_active = sa_cassette_.n_active_orbitals();

    if (!F_gen_workspace_ || F_gen_workspace_->rowdim(0) != nmo ||
        F_gen_workspace_->coldim(0) != nmo) {
        F_gen_workspace_ = std::make_shared<Matrix>("Generalized Fock", nmo, nmo);
    }
    // Single-writer workspace: only F_gen_workspace_ and, when F_gen_ aliases it,
    // F_gen_ may hold the SharedMatrix; any extra ref would be silently overwritten.
    const long expected_refs = 1 + (F_gen_.get() == F_gen_workspace_.get() ? 1 : 0);
    if (F_gen_workspace_.use_count() > expected_refs) {
        throw PSIEXCEPTION(
            "build_generalized_fock: workspace SharedMatrix is still held by an "
            "outside caller (use_count=" +
            std::to_string(F_gen_workspace_.use_count()) + ", expected<=" +
            std::to_string(expected_refs) +
            "). Do not retain the returned matrix across another call.");
    }
    SharedMatrix F_gen = F_gen_workspace_;
    F_gen->zero();
    double** Fgp = F_gen->pointer(0);

    // L is the global microstate index.
    for (int L : sa_cassette_.microstates()) {
        double C_L = reel_.C_L[L];

        if (std::abs(C_L) < 1e-14) continue;

        // Active rows from the compact store (row a_idx = MO active_mo_indices_[a_idx]).
        double** Farows_a = reel_.F_MO_arows_a_L[L]->pointer(0);
        double** Farows_b = reel_.F_MO_arows_b_L[L]->pointer(0);

        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];
            int n_alpha = sa_cassette_.microstate(L).alpha[a_idx];
            int n_beta = sa_cassette_.microstate(L).beta[a_idx];

            for (int q = 0; q < nmo; ++q) {
                Fgp[a][q] += C_L * (n_alpha * Farows_a[a_idx][q] + n_beta * Farows_b[a_idx][q]);
            }
        }

        // Virtual rows: n_alpha = n_beta = 0, no contribution.
    }

    // Core rows have the uniform weight C_L (n_alpha = n_beta = 1 in every
    // microstate); their L-sum is exactly the core rows of F_acc_MO.
    {
        double** Facc = reel_.F_acc_MO->pointer(0);
        for (int i = 0; i < Ncore_; ++i)
            for (int q = 0; q < nmo; ++q)
                Fgp[i][q] += Facc[i][q];
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === Generalized Fock Matrix Asymmetry ===\n");

        double max_asym_ca = 0.0;
        for (int i = 0; i < Ncore_; ++i) {
            for (int a_idx = 0; a_idx < n_active; ++a_idx) {
                int a = active_mo_indices_[a_idx];
                double asym = std::abs(Fgp[i][a] - Fgp[a][i]);
                if (asym > max_asym_ca) max_asym_ca = asym;
            }
        }
        outfile->Printf("  Max core-active asymmetry: %.6e\n", max_asym_ca);

        double max_asym_aa = 0.0;
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double asym = std::abs(Fgp[ai][aj] - Fgp[aj][ai]);
                if (asym > max_asym_aa) max_asym_aa = asym;
            }
        }
        outfile->Printf("  Max active-active asymmetry: %.6e\n", max_asym_aa);

        int last_active = active_mo_indices_.back();
        double max_asym_av = 0.0;
        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];
            for (int v = last_active + 1; v < nmo; ++v) {
                double asym = std::abs(Fgp[a][v] - Fgp[v][a]);
                if (asym > max_asym_av) max_asym_av = asym;
            }
        }
        outfile->Printf("  Max active-virtual asymmetry: %.6e\n", max_asym_av);
    }

    // IPR delocalization penalty (no-op when lambda_ipr_ == 0).
    add_ipr_contribution_to_F_gen(F_gen);

    timer_off("REKS: build_generalized_fock");
    return F_gen;
}

void REKS::build_F_acc_MO() {
    timer_on("REKS: build_F_acc_MO");

    const int  n_active = sa_cassette_.n_active_orbitals();
    const bool needs_xc = functional_->needs_xc();
    const reks::scf::FockExchangePolicy pol =
        reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);

    // sumC = Sum_L C_L; wJ[i] = Sum_L C_L*(na_i+nb_i).
    double sumC = 0.0;
    std::vector<double> wJ(n_active, 0.0);
    for (int L : sa_cassette_.microstates()) {
        const double C_L = reel_.C_L[L];
        sumC += C_L;
        const auto& m = sa_cassette_.microstate(L);
        for (int i = 0; i < n_active; ++i)
            wJ[i] += C_L * (m.alpha[i] + m.beta[i]);
    }
    std::vector<double> wJ2(n_active);
    for (int i = 0; i < n_active; ++i) wJ2[i] = 2.0 * wJ[i];

    // F_acc_AO = Sum_L C_L (Fa_AO_L + Fb_AO_L). Coulomb weight 2*wJ (spin-shared,
    // doubled by the both-spin add), exchange weight wJ; core weights 4*sumC : 2*sumC.
    SharedMatrix F_acc_AO = reel_.F_acc_AO;
    F_acc_AO->copy(H_);
    F_acc_AO->scale(2.0 * sumC);
    reks::scf::add_coulomb_pattern(F_acc_AO, reel_, Ncore_, n_active, 4.0 * sumC, wJ2.data());
    reks::scf::add_exchange_pattern(F_acc_AO, reel_, Ncore_, n_active, pol, 2.0 * sumC, wJ.data());
    if (needs_xc) {
        // reel_.V_acc_xc_{a,b} already hold Sum_L C_L V_xc_{a,b}^L as a single AO
        // back-projection; no per-L AO V_xc to sum here.
        F_acc_AO->add(reel_.V_acc_xc_a);
        F_acc_AO->add(reel_.V_acc_xc_b);
    }

    // AO -> MO: F_acc_MO = C^T F_acc_AO C (single transform, both spins folded in).
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    const int N  = Ca->rowspi()[0];   // nso (AO extent)
    const int Mn = Ca->colspi()[0];   // nmo (MO extent, reduced after form_Shalf)
    if (!reel_.F_acc_MO || reel_.F_acc_MO->coldim(0) != Mn) {
        reel_.F_acc_MO = std::make_shared<Matrix>("F_acc_MO", Mn, Mn);
    }
    double** Cp  = Ca->pointer(0);
    double** Tp  = reel_.temp_buffer->pointer(0);
    double** Aap = F_acc_AO->pointer(0);
    double** Amp = reel_.F_acc_MO->pointer(0);
    // T(nso x nmo) = F_AO(nso x nso) C(nso x nmo); F_acc_MO(nmo x nmo) = C^T T.
    C_DGEMM('N', 'N', N, Mn, N, 1.0, Aap[0], N, Cp[0], Mn, 0.0, Tp[0], N);
    C_DGEMM('T', 'N', Mn, Mn, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0, Amp[0], Mn);

    timer_off("REKS: build_F_acc_MO");
}

double REKS::compute_full_gradient_norm(SharedMatrix F_gen) const {
    // ||g|| over the aa, ca, cv, av rotation blocks, g[p,q] = -2*(F_gen[p,q]-F_gen[q,p]).
    double** Fg = F_gen->pointer(0);
    int nmo = nmopi_[0];
    int n_act = static_cast<int>(active_mo_indices_.size());
    int first_virt = active_mo_indices_.back() + 1;
    double norm_sq = 0.0;

    for (int i = 0; i < n_act; ++i)
        for (int j = i + 1; j < n_act; ++j) {
            int ai = active_mo_indices_[i], aj = active_mo_indices_[j];
            double g = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
            norm_sq += g * g;
        }
    for (int c = 0; c < Ncore_; ++c)
        for (int ai : active_mo_indices_) {
            double g = -2.0 * (Fg[c][ai] - Fg[ai][c]);
            norm_sq += g * g;
        }
    // Virtual rows of F_gen are zero, so Fg[v][c] = Fg[v][a] = 0.
    for (int c = 0; c < Ncore_; ++c)
        for (int v = first_virt; v < nmo; ++v) {
            double g = -2.0 * Fg[c][v];
            norm_sq += g * g;
        }
    for (int ai : active_mo_indices_)
        for (int v = first_virt; v < nmo; ++v) {
            double g = -2.0 * Fg[ai][v];
            norm_sq += g * g;
        }
    return std::sqrt(norm_sq);
}

void REKS::print_orbitals() {
    if (nirrep_ > 1) {
        throw PSIEXCEPTION("REKS::print_orbitals requires c1 symmetry (nirrep_=1)");
    }
    if (!catalog_.data || Ncore_ < 0) {
        HF::print_orbitals();
        return;
    }

    const int h = 0;
    const int nmo = nmopi_[h];
    const auto labels_irrep = molecule_->irrep_labels();
    const int n_active = static_cast<int>(active_mo_indices_.size());

    std::vector<int> mo_to_active(nmo, -1);
    for (int k = 0; k < n_active; ++k) {
        const int mo = active_mo_indices_[k];
        if (mo >= 0 && mo < nmo) mo_to_active[mo] = k;
    }

    const std::vector<int> rank = mo_energy_rank();

    using OrbEntry = std::pair<double, std::pair<std::string, int>>;
    std::vector<OrbEntry> core, vir;
    std::vector<std::tuple<double, int, int>> active;
    for (int a = 0; a < nmo; ++a) {
        const double e = epsilon_a_->get(h, a);
        const int rk = rank[a] + 1;
        if (mo_to_active[a] >= 0) {
            active.emplace_back(e, rk, mo_to_active[a]);
        } else if (a < Ncore_) {
            core.emplace_back(e, std::make_pair(labels_irrep[h], rk));
        } else {
            vir.emplace_back(e, std::make_pair(labels_irrep[h], rk));
        }
    }
    std::sort(core.begin(), core.end());
    std::sort(vir.begin(), vir.end());
    // Order active rows by active-window slot (apos), not energy, so labels
    // a,b,c,... track the fixed geminal slots; the energy rank is still shown.
    std::sort(active.begin(), active.end(),
              [](const std::tuple<double, int, int>& x, const std::tuple<double, int, int>& y) {
                  return std::get<2>(x) < std::get<2>(y);
              });

    outfile->Printf("    Orbital Energies [Eh]\n    ---------------------\n\n");

    char hdr[80];
    std::snprintf(hdr, sizeof(hdr), "Core Doubly Occupied (%d):", static_cast<int>(core.size()));
    print_orbital_pairs(hdr, core);

    if (!active.empty()) {
        std::snprintf(hdr, sizeof(hdr), "Active Fractionally Occupied (%d):",
                      static_cast<int>(active.size()));
        outfile->Printf("    %-70s\n\n", hdr);

        // One occupation column per (FON generation, pairing scheme) the SA
        // cassette varied. A generation with no active geminals was not used in
        // SCF and yields no column; a single scheme collapses each generation to
        // one column (n, m, u, ...). Orbitals absent from a partition read NaN.
        struct FonColumn {
            char letter;
            int scheme;
            std::vector<double> fon;
        };
        std::vector<FonColumn> cols;
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& act = sa_cassette_.geminals_active[gen];
            if (act.empty()) continue;
            std::vector<int> gen_schemes;
            for (int g : act) {
                const int s = sa_cassette_.geminal_templates()[g].scheme;
                if (std::find(gen_schemes.begin(), gen_schemes.end(), s) == gen_schemes.end())
                    gen_schemes.push_back(s);
            }
            std::sort(gen_schemes.begin(), gen_schemes.end());
            for (int s : gen_schemes) {
                FonColumn col;
                col.letter = reks::studio::generation_letter(gen);
                col.scheme = s;
                col.fon.assign(n_active, std::numeric_limits<double>::quiet_NaN());
                for (int g : act) {
                    const auto& tpl = sa_cassette_.geminal_templates()[g];
                    if (tpl.scheme != s) continue;
                    col.fon[tpl.orbitals[0]] = reel_.fon_state.layers[gen][g].p;
                    col.fon[tpl.orbitals[1]] = reel_.fon_state.layers[gen][g].q;
                }
                cols.push_back(std::move(col));
            }
        }

        std::vector<int> all_schemes;
        for (const auto& c : cols)
            if (std::find(all_schemes.begin(), all_schemes.end(), c.scheme) == all_schemes.end())
                all_schemes.push_back(c.scheme);
        std::sort(all_schemes.begin(), all_schemes.end());
        const bool multi_scheme = all_schemes.size() > 1;
        const int ncol = static_cast<int>(cols.size());

        // Slot-letter partition "(a,f) & ..." of one scheme and its energy-rank
        // twin. Pairs are collected over every generation (the partition is
        // generation-independent) and deduplicated. Returns the pair count.
        auto partition_strings = [&](int s, std::string& slots, std::string& ranks) {
            std::vector<std::pair<int, int>> pairs;
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen)
                for (int g : sa_cassette_.geminals_active[gen]) {
                    const auto& tpl = sa_cassette_.geminal_templates()[g];
                    if (tpl.scheme != s) continue;
                    std::pair<int, int> pr{tpl.orbitals[0], tpl.orbitals[1]};
                    if (std::find(pairs.begin(), pairs.end(), pr) == pairs.end())
                        pairs.push_back(pr);
                }
            std::sort(pairs.begin(), pairs.end());
            slots.clear();
            ranks.clear();
            for (size_t i = 0; i < pairs.size(); ++i) {
                const int p = pairs[i].first;
                const int q = pairs[i].second;
                if (i) { slots += " & "; ranks += " & "; }
                slots += "(" + reks::report::orbital_label(p) + ","
                             + reks::report::orbital_label(q) + ")";
                const std::string r_p =
                    std::to_string(rank[active_mo_indices_[p]] + 1) + labels_irrep[h];
                const std::string r_q =
                    std::to_string(rank[active_mo_indices_[q]] + 1) + labels_irrep[h];
                ranks += "(" + r_p + "," + r_q + ")";
            }
            return pairs.size();
        };

        if (ncol > 1) {
            // Header: one shared scheme line when a single pairing scheme spans
            // all generations, else a per-scheme legend.
            if (!multi_scheme) {
                std::string slots, ranks;
                if (partition_strings(all_schemes[0], slots, ranks) > 1)
                    outfile->Printf("      Geminal Pairs Scheme: %s  =  %s\n\n",
                                    slots.c_str(), ranks.c_str());
            } else {
                for (size_t i = 0; i < all_schemes.size(); ++i) {
                    std::string slots, ranks;
                    partition_strings(all_schemes[i], slots, ranks);
                    outfile->Printf("      %-14s Scheme %d: %s\n",
                                    i == 0 ? "Geminal Pairs" : "", all_schemes[i], slots.c_str());
                }
                outfile->Printf("\n");
            }

            // Cell body "<label> = <fon>"; label carries a scheme index only when
            // more than one pairing scheme is present.
            auto make_body = [&](const FonColumn& c, const std::string& orb, double v) {
                std::string lab(1, c.letter);
                if (multi_scheme) lab += std::to_string(c.scheme);
                lab += "_" + orb;
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%s = %9.6f", lab.c_str(), v);
                return std::string(buf);
            };

            // Uniform value-cell width so the columns line up.
            size_t body_w = 0;
            for (const auto& it : active) {
                const int apos = std::get<2>(it);
                const std::string orb = reks::report::orbital_label(apos);
                for (const auto& c : cols)
                    if (!std::isnan(c.fon[apos]))
                        body_w = std::max(body_w, make_body(c, orb, c.fon[apos]).size());
            }

            constexpr int col_gap = 4;
            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string orb = reks::report::orbital_label(apos);
                char prefix[64];
                std::snprintf(prefix, sizeof(prefix), "    %4d%-4s(%s) %9.6f",
                              rk, labels_irrep[h].c_str(), orb.c_str(), e);
                std::string row = prefix;
                for (const auto& c : cols) {
                    row += std::string(col_gap, ' ');
                    std::string body = std::isnan(c.fon[apos])
                                           ? std::string()
                                           : make_body(c, orb, c.fon[apos]);
                    body.resize(body_w, ' ');
                    row += body;
                }
                while (!row.empty() && row.back() == ' ') row.pop_back();
                outfile->Printf("%s\n", row.c_str());
            }
        } else {
            std::vector<double> fon_of_active_pos(
                n_active, std::numeric_limits<double>::quiet_NaN());
            for (int g : sa_cassette_.geminals_active[0]) {
                const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
                fon_of_active_pos[orbs[0]] = reel_.fon_state.layers[0][g].p;
                fon_of_active_pos[orbs[1]] = reel_.fon_state.layers[0][g].q;
            }
            const int n_pairs = static_cast<int>(sa_cassette_.geminals_active[0].size());
            if (n_pairs > 1) {
                std::vector<std::pair<int, int>> pairs;
                pairs.reserve(n_pairs);
                for (int g : sa_cassette_.geminals_active[0]) {
                    const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
                    pairs.emplace_back(orbs[0], orbs[1]);
                }
                std::sort(pairs.begin(), pairs.end());

                std::string scheme;
                std::string scheme_rank;
                for (size_t i = 0; i < pairs.size(); ++i) {
                    const int p = pairs[i].first;
                    const int q = pairs[i].second;
                    const std::string lbl_p = reks::report::orbital_label(p);
                    const std::string lbl_q = reks::report::orbital_label(q);
                    if (i > 0) scheme += " & ";
                    scheme += "(" + lbl_p + "," + lbl_q + ")";
                    // Energy-rank twin of the slot-letter pair.
                    const std::string r_p = std::to_string(rank[active_mo_indices_[p]] + 1) + labels_irrep[h];
                    const std::string r_q = std::to_string(rank[active_mo_indices_[q]] + 1) + labels_irrep[h];
                    if (i > 0) scheme_rank += " & ";
                    scheme_rank += "(" + r_p + "," + r_q + ")";
                }
                outfile->Printf("      Geminal Pairs Scheme: %s  =  %s\n\n",
                                scheme.c_str(), scheme_rank.c_str());
            }

            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string lbl = reks::report::orbital_label(apos);
                outfile->Printf("    %4d%-4s(%s) %9.6f    n_%s = %9.6f\n",
                                rk, labels_irrep[h].c_str(), lbl.c_str(), e, lbl.c_str(),
                                fon_of_active_pos[apos]);
            }
        }
        outfile->Printf("\n");
    }

    std::snprintf(hdr, sizeof(hdr), "Virtual (%d):", static_cast<int>(vir.size()));
    print_orbital_pairs(hdr, vir);
}

// rank[mo] = position of mo when all MOs are sorted by (epsilon_a_, mo_index)
// ascending, on irrep 0.
std::vector<int> REKS::mo_energy_rank() const {
    const int h = 0;
    const int nmo = nmopi_[h];
    std::vector<std::pair<double, int>> orb_e(nmo);
    for (int a = 0; a < nmo; ++a) orb_e[a] = std::make_pair(epsilon_a_->get(h, a), a);
    std::sort(orb_e.begin(), orb_e.end());
    std::vector<int> rank(nmo);
    for (int a = 0; a < nmo; ++a) rank[orb_e[a].second] = a;
    return rank;
}

// Energy-rank + irrep label per active slot. Irrep is always "A": REKS forces C1.
std::vector<std::string> REKS::active_orbital_labels() const {
    const auto rank = mo_energy_rank();
    const std::string irrep = molecule_->irrep_labels()[0];
    std::vector<std::string> out(active_mo_indices_.size());
    for (size_t k = 0; k < active_mo_indices_.size(); ++k)
        out[k] = std::to_string(rank[active_mo_indices_[k]] + 1) + irrep;
    return out;
}

void REKS::combined_step() {
    timer_on("REKS: combined_step");
    ScopedStage _ss_cs(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "combined_step");

    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    // Joint vector [n_rot | gen0 FONs | gen1 FONs | ...]; off_gen[gen] is the
    // start of generation gen's FON block, nfon_gen[gen] its length. N == gh.N.
    const int n_gen = sa_cassette_.n_generations();
    std::array<int, reks::studio::kMaxGen> nfon_gen{};
    std::array<int, reks::studio::kMaxGen> off_gen{};
    int N = n_rot;
    for (int gen = 0; gen < n_gen; ++gen) {
        nfon_gen[gen] = static_cast<int>(sa_cassette_.geminals_active_gen(gen).size());
        off_gen[gen]  = N;
        N += nfon_gen[gen];
    }
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 0.
    auto fon_lower = [&](int gen) {
        return reks_fon_lower_[gen] >= 0.0 ? reks_fon_lower_[gen] : 0.0;
    };
    // gen 0 (n, PPS) FON count.
    const int n_fon = nfon_gen[0];

    if (reks_debug_ >= 1 && iteration_ <= 2) {
        int n_sa = n_sa_microstates();
        std::string fon_counts;
        for (int gen = 0; gen < n_gen; ++gen)
            fon_counts += " " + std::string(1, reks::studio::generation_letter(gen)) +
                          "fon=" + std::to_string(nfon_gen[gen]);
        outfile->Printf("  [COMBINED_STEP] entry iter=%d  n_act=%d n_rot=%d%s n_sa=%d N=%d\n",
                        iteration_, n_act, n_rot, fon_counts.c_str(), n_sa, N);
        outfile->Printf("  [COMBINED_STEP]   trah_state_.initialized=%d trust_radius=%.6f bfgs_update_count=%d\n",
                        trah_state_.initialized ? 1 : 0, trah_state_.trust_radius, bfgs_update_count_);
        outfile->Printf("  [COMBINED_STEP]   guess_Ca_=%s  kappa_disabled=%d gvb_diis_active=%d\n",
                        guess_Ca_ ? "SET" : "nullptr",
                        trah_kappa_disabled_ ? 1 : 0, ctrl_state_.is_active() ? 1 : 0);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" E[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" C[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < n_gen; ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (int k = 0; k < nfon_gen[gen]; ++k) {
                const auto& fon = reel_.fon_state.layers[gen][gem[k]];
                outfile->Printf(" %c-FON%d=(%.8f, %.8f)", letter, k, fon.p, fon.q);
            }
        }
        outfile->Printf("\n");
    }

    // TR update from PREVIOUS step's prediction. Skip when predicted
    // decrease is negligible (DIIS dominates energy change -> bogus rho).
    if (trah_state_.initialized) {
        double E_SA_actual = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

        constexpr double pred_threshold = 1e-10;
        if (trah_state_.prev_predicted > pred_threshold) {
            double actual_decrease = trah_state_.prev_energy - E_SA_actual;
            double rho = actual_decrease / trah_state_.prev_predicted;
            trah_state_.prev_rho = rho;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TRAH] iter=%d E_prev=%14.8f E_now=%14.8f actual=%12.8f pred=%12.8f rho=%8.4f %s\n",
                                iteration_, trah_state_.prev_energy, E_SA_actual, actual_decrease,
                                trah_state_.prev_predicted, rho, (rho < 0.0 ? "E_UP" : "accept"));
                outfile->Printf("  [TRAH] iter=%d pred_decomp: orb=%+.6f", iteration_,
                                trah_state_.prev_pred_orb);
                for (int gen = 0; gen < n_gen; ++gen)
                    outfile->Printf(" %cfon=%+.6f cross_%c=%+.6f",
                                    reks::studio::generation_letter(gen),
                                    trah_state_.prev_pred_fon[gen],
                                    reks::studio::generation_letter(gen),
                                    trah_state_.prev_pred_cross[gen]);
                outfile->Printf("\n");
            }
            reks::TrustRegionSolver::update_trust_radius(E_SA_actual, trah_state_);

            if (actual_decrease >= 0) {
                // AHC PI-controller state update from accepted-step feedback:
                //   EMA s <- (1-AHC_BETA_)*s + AHC_BETA_*x  for rho and the per-block
                //   prediction fractions frac = |pred_block| / sum_blocks |pred|;
                //   integral winds up by AHC_I_RATE_*(1-rho_smooth) (capped AHC_I_MAX_)
                //   when rho_smooth low, decays when rho_smooth high.
                ahc_rho_smooth_ = (1.0 - AHC_BETA_) * ahc_rho_smooth_ + AHC_BETA_ * rho;
                double pred_total = std::abs(trah_state_.prev_pred_orb) + 1e-15;
                for (int gen = 0; gen < n_gen; ++gen)
                    pred_total += std::abs(trah_state_.prev_pred_fon[gen]);
                double orb_frac  = std::abs(trah_state_.prev_pred_orb)  / pred_total;
                ahc_pred_orb_frac_smooth_  = (1.0 - AHC_BETA_) * ahc_pred_orb_frac_smooth_  + AHC_BETA_ * orb_frac;
                for (int gen = 0; gen < n_gen; ++gen) {
                    double fon_frac = std::abs(trah_state_.prev_pred_fon[gen]) / pred_total;
                    ahc_pred_fon_frac_smooth_[gen] =
                        (1.0 - AHC_BETA_) * ahc_pred_fon_frac_smooth_[gen] + AHC_BETA_ * fon_frac;
                }
                if (ahc_rho_smooth_ < 0.4) {
                    ahc_integral_ += AHC_I_RATE_ * (1.0 - ahc_rho_smooth_);
                    ahc_integral_ = std::min(ahc_integral_, AHC_I_MAX_);
                } else if (ahc_rho_smooth_ > 0.8) {
                    ahc_integral_ *= 0.7;
                }
                consecutive_bad_rho_ = 0;
            } else {
                // rho < 0: do not corrupt AHC. 2 consecutive bad -> BFGS reset.
                consecutive_bad_rho_++;
                if (consecutive_bad_rho_ >= 2 && bfgs_update_count_ > 0) {
                    bfgs_initialized_ = false;
                    bfgs_update_count_ = 0;
                    bfgs_B_.clear();
                    bfgs_prev_step_.clear();
                    consecutive_bad_rho_ = 0;
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [BFGS] iter=%d RESET: 2 consecutive energy increases -> diagonal H_oo\n",
                                        iteration_);
                    }
                }
            }
            // 2 consecutive kDIIS energy increases -> reset kDIIS state.
            if (kdiis_used_prev_) {
                if (actual_decrease < 0) {
                    kdiis_energy_fail_++;
                    if (kdiis_energy_fail_ >= 2) {
                        kdiis_active_ = false;
                        kdiis_count_ = 0;
                        kdiis_oldest_ = 0;
                        kdiis_stag_count_ = 0;
                        kdiis_energy_fail_ = 0;
                        if (reks_debug_ >= 1) {
                            outfile->Printf("  [kDIIS] iter=%d RESET: 2 consecutive energy increases\n", iteration_);
                        }
                    }
                } else {
                    kdiis_energy_fail_ = 0;
                }
            }
        } else {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TRAH] iter=%d pred=%.2e < threshold -- skipping TR update (DIIS-dominated)\n",
                                iteration_, trah_state_.prev_predicted);
            }
        }

        trah_state_.prev_energy = E_SA_actual;
    }

    // First-call FON seed (gen 0): READ guess kept as-is, else set to 1.0 (equal
    // occupancy); the CI-Hamiltonian-diag seed is computed for debug print only.
    if (!trah_state_.initialized) {
        if (guess_Ca_ && guess_fon_ && !read_boundary_trap_) {
            // FON already holds the restored READ guess; keep as-is.
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [TRAH] iter=%d CI-init SKIPPED: FON restored from READ guess, keeping",
                    iteration_);
                for (int k = 0; k < n_fon; ++k) {
                    outfile->Printf(" %.10f", reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][k]].p);
                }
                outfile->Printf("\n");
            }
        } else if (guess_Ca_ && guess_fon_ && read_boundary_trap_) {
            // READ boundary trap escape: prev step was zero (KKT + g_orb=0).
            // Reset FON to 1.0 so TRAH explores the full landscape.
            for (int k = 0; k < n_fon; ++k) {
                reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][k]] = {1.0, 2.0 - 1.0};
            }
            read_boundary_trap_ = false;
            guess_fon_ = nullptr;
            if (reks_debug_ >= 1) {
                auto ci_fon = reks::fon_init_from_ci(sa_cassette_, reel_.E_L, reks_debug_, iteration_);
                outfile->Printf("  [TRAH] iter=%d BOUNDARY TRAP ESCAPE: CI-init FON (raw):", iteration_);
                for (int k = 0; k < n_fon; ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> all set to 1.0 (reset to explore full landscape)\n");
            }
        } else {
            // Cold path: CI-init from noisy early E_L is unreliable;
            // start FON at 1.0 (equal occupancy) and let gradients find it.
            for (int k = 0; k < n_fon; ++k) {
                reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][k]] = {1.0, 2.0 - 1.0};
            }
            if (reks_debug_ >= 1) {
                auto ci_fon = reks::fon_init_from_ci(sa_cassette_, reel_.E_L, reks_debug_, iteration_);
                outfile->Printf("  [TRAH] iter=%d CI-init FON (raw):", iteration_);
                for (int k = 0; k < n_fon; ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> all set to 1.0 (cold path)\n");
            }
        }
    }

    auto F_gen = build_generalized_fock();

    // Joint gradient + Hessian, one FON block per active generation.
    // The last arg fills the raw Hessian spectra only when debug printing is on.
    auto gh = reks::REKSGradientEngine::compute(F_gen, reel_, sa_cassette_,
                                                reel_.F_MO_arows_a_L, reel_.F_MO_arows_b_L,
                                                reel_.E_L, reel_.C_L, active_mo_indices_,
                                                reks_debug_ >= 1);

    // Engine and host must agree on the joint-vector length.
    if (gh.N != N)
        throw PSIEXCEPTION(
            "combined_step: gradient engine joint size " + std::to_string(gh.N) +
            " != combined_step joint size " + std::to_string(N) +
            "; engine/host FON layout mismatch.");

    // IPR penalty Hessian (gradient already routed through F_gen).
    add_ipr_contribution_to_hessian(gh.H, N);

    if (reks_debug_ >= 1 && lambda_ipr_ > 0.0) {
        double g_orb_max = 0.0;
        for (int i = 0; i < n_rot; ++i)
            g_orb_max = std::max(g_orb_max, std::abs(gh.g[i]));
        print_ipr_iteration_diagnostic(iteration_, g_orb_max);
    }

    // READ pair-identity constraint: zero same-role inter-pair orbital
    // gradient (basis-projection coupling pulls FON to symmetric spurious min).
    if (guess_Ca_ && guess_fon_ && catalog_.data && n_rot > 0) {
        std::vector<int> pr_unit(n_act, -1), pr_role(n_act, -1);
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
            int g = sa_cassette_.geminals_active[0][u];
            const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
            for (int r = 0; r < static_cast<int>(orbs.size()); ++r) {
                pr_unit[orbs[r]] = u;
                pr_role[orbs[r]] = r;
            }
        }
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                if (pr_unit[i] >= 0 && pr_unit[j] >= 0
                    && pr_unit[i] != pr_unit[j]
                    && pr_role[i] == pr_role[j]) {
                    gh.g[idx] = 0.0;
                }
                ++idx;
            }
        }
    }

    // x_current = [kappa=0..., one FON block per generation...].
    std::vector<double> x_current(N, 0.0);
    for (int gen = 0; gen < n_gen; ++gen) {
        const auto& gem = sa_cassette_.geminals_active_gen(gen);
        for (int k = 0; k < nfon_gen[gen]; ++k)
            x_current[off_gen[gen] + k] = reel_.fon_state.layers[gen][gem[k]].p;
    }

    // Bounds: kappa in [-max_kappa, max_kappa]; FON in [fon_lower(gen), 2].
    double max_kappa = 0.3;
    std::vector<double> lower(N), upper(N);
    for (int i = 0; i < n_rot; ++i) {
        lower[i] = -max_kappa;
        upper[i] = max_kappa;
    }
    for (int gen = 0; gen < n_gen; ++gen) {
        const double lo = fon_lower(gen);
        for (int k = 0; k < nfon_gen[gen]; ++k) {
            lower[off_gen[gen] + k] = lo;
            upper[off_gen[gen] + k] = 2.0;
        }
    }

    // Boundary stagnation detection. Requires ALL FON pinned at boundary
    // with gradient pointing further out.
    bool all_at_boundary = (n_fon > 0);
    bool do_odb = false;
    {
        for (int gen = 0; gen < n_gen && all_at_boundary; ++gen) {
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (int k = 0; k < nfon_gen[gen] && all_at_boundary; ++k) {
                int idx = off_gen[gen] + k;
                double fon = reel_.fon_state.layers[gen][gem[k]].p;
                double g_fon_k = gh.g[idx];
                bool at_upper = (fon >= upper[idx] - 1e-8) && (g_fon_k < 0);
                bool at_lower = (fon <= lower[idx] + 1e-8) && (g_fon_k > 0);
                if (!at_upper && !at_lower) all_at_boundary = false;
            }
        }

        if (all_at_boundary) {
            double g_orb_sq = 0.0;
            for (int i = 0; i < n_rot; ++i) g_orb_sq += gh.g[i] * gh.g[i];
            double g_orb_norm = std::sqrt(g_orb_sq);

            if (prev_gorb_at_boundary_ > 0.0) {
                // Stagnation: orbital gradient norm dropped < 5% since last boundary iter.
                do_odb = (g_orb_norm >= 0.95 * prev_gorb_at_boundary_);
            }
            prev_gorb_at_boundary_ = g_orb_norm;
        } else {
            prev_gorb_at_boundary_ = -1.0;
        }
    }

    if (do_odb && all_at_boundary) {
        kdiis_stag_count_++;
        if (reks_debug_ >= 1) {
            outfile->Printf("  [kDIIS] iter=%d stag=%d/%d buf=%d/%d\n", iteration_, kdiis_stag_count_, KDIIS_TRIGGER,
                            kdiis_count_, KDIIS_MAX_VEC);
        }
    } else if (!all_at_boundary) {
        if (kdiis_stag_count_ > 0 && reks_debug_ >= 1) {
            outfile->Printf("  [kDIIS] iter=%d stag RESET: left boundary (was %d)\n", iteration_, kdiis_stag_count_);
        }
        kdiis_stag_count_ = 0;
        if (kdiis_active_) {
            kdiis_active_ = false;
            kdiis_count_ = 0;
            kdiis_oldest_ = 0;
            kdiis_energy_fail_ = 0;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [kDIIS] iter=%d deactivated: left boundary\n", iteration_);
            }
        }
    } else {
        if (kdiis_stag_count_ > 0 && reks_debug_ >= 1) {
            outfile->Printf("  [kDIIS] iter=%d stag RESET: g_orb improved (was %d)\n", iteration_, kdiis_stag_count_);
        }
        kdiis_stag_count_ = 0;
    }

    // AHC: PI-controller diagonal Hessian shift from rho feedback, one lambda
    // per block (orbital, then per FON generation):
    //   P = max(0, 1/rho_smooth - 1),  correction = P + I (= ahc_integral_)
    //   lambda_block = mean(block's H diagonal) * correction * frac_block
    //   orbital block: signed mean (curvature stays > 0); FON block: abs mean
    //   (H_ff diagonal can go negative at a saddle)
    //   H_diag[block] += lambda_block      (applied only when correction > 1e-4)
    {
        double ahc_p = std::max(0.0, 1.0 / std::max(ahc_rho_smooth_, 0.01) - 1.0);
        double ahc_correction = ahc_p + ahc_integral_;
        if (ahc_correction > 1e-4) {
            double h_oo_mean = 0.0;
            for (int i = 0; i < n_rot; ++i) h_oo_mean += gh.H[i * N + i];
            if (n_rot > 0) h_oo_mean /= n_rot;

            double lambda_orb = h_oo_mean * ahc_correction * ahc_pred_orb_frac_smooth_;
            for (int i = 0; i < n_rot; ++i) gh.H[i * N + i] += lambda_orb;

            // One lambda per generation: H_ff diagonals across generations differ in
            // scale by ~O(10), so a single lumped mean would over-/under-shift.
            std::array<double, reks::studio::kMaxGen> lambda_fon{};
            for (int gen = 0; gen < n_gen; ++gen) {
                const int nf = gh.n_fon_gen[gen];
                if (nf == 0) continue;
                const int off = gh.fon_offset[gen];
                double h_mean = 0.0;
                for (int k = 0; k < nf; ++k)
                    h_mean += std::abs(gh.H[(off + k) * N + (off + k)]);
                h_mean /= nf;
                lambda_fon[gen] = h_mean * ahc_correction * ahc_pred_fon_frac_smooth_[gen];
                for (int k = 0; k < nf; ++k)
                    gh.H[(off + k) * N + (off + k)] += lambda_fon[gen];
            }

            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [AHC] iter=%d rho_s=%.4f P=%.4f I=%.4f corr=%.4f lam_orb=%.6f",
                    iteration_, ahc_rho_smooth_, ahc_p, ahc_integral_, ahc_correction, lambda_orb);
                for (int gen = 0; gen < n_gen; ++gen)
                    outfile->Printf(" lam_%cfon=%.6f", reks::studio::generation_letter(gen),
                                    lambda_fon[gen]);
                outfile->Printf("\n");
            }
        }
    }

    // BFGS quasi-Newton update for H_oo only. Activation max|g_orb| < 0.25
    // (Chaban, Schmidt, Gordon, Theor. Chem. Acc. 97, 88 (1997)).
    // Powell-damped rank-2; H_ff / H_of recomputed exactly.
    {
        double g_orb_max = 0.0;
        for (int i = 0; i < n_rot; ++i) g_orb_max = std::max(g_orb_max, std::abs(gh.g[i]));
        constexpr double BFGS_ACTIVATION_THRESHOLD = 0.25;
        if (g_orb_max >= BFGS_ACTIVATION_THRESHOLD) {
            bfgs_initialized_ = false;
            bfgs_update_count_ = 0;
            bfgs_B_.clear();
        }
    }
    if (n_rot > 0) {
        if (bfgs_initialized_ && !bfgs_prev_step_.empty()) {
            // s = prev kappa step, y = orbital gradient difference.
            std::vector<double> s_orb(n_rot), y_orb(n_rot);
            for (int i = 0; i < n_rot; ++i) {
                s_orb[i] = bfgs_prev_step_[i];
                y_orb[i] = gh.g[i] - bfgs_prev_g_[i];
            }

            double s_norm2 = 0.0;
            for (int i = 0; i < n_rot; ++i) s_norm2 += s_orb[i] * s_orb[i];

            // READ curvature correction: scale B_oo by rho before first update.
            if (bfgs_update_count_ == 0 && guess_Ca_ && guess_fon_) {
                double scale = std::max(trah_state_.prev_rho, 1.0);
                if (scale > 1.5) {
                    for (int i = 0; i < n_rot; ++i)
                        bfgs_B_[i * n_rot + i] *= scale;
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [BFGS] iter=%d pre-update H_oo scaled by rho=%.2f (READ curvature correction)\n",
                                        iteration_, scale);
                    }
                }
            }

            if (std::sqrt(s_norm2) > 1e-8) {
                std::vector<double> Bs(n_rot, 0.0);
                for (int i = 0; i < n_rot; ++i)
                    for (int j = 0; j < n_rot; ++j) Bs[i] += bfgs_B_[i * n_rot + j] * s_orb[j];

                double sTBs = 0.0, yTs = 0.0;
                for (int i = 0; i < n_rot; ++i) {
                    sTBs += s_orb[i] * Bs[i];
                    yTs += y_orb[i] * s_orb[i];
                }

                // Powell damping (preserves positive-definiteness).
                double theta = 1.0;
                if (sTBs > 1e-15 && yTs < 0.2 * sTBs) {
                    theta = 0.8 * sTBs / (sTBs - yTs);
                    for (int i = 0; i < n_rot; ++i) y_orb[i] = theta * y_orb[i] + (1.0 - theta) * Bs[i];
                    yTs = 0.0;
                    for (int i = 0; i < n_rot; ++i) yTs += y_orb[i] * s_orb[i];
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [BFGS] iter=%d Powell damping: theta=%.4f yTs_new=%.6f\n", iteration_, theta,
                                        yTs);
                    }
                }

                // B <- B - (Bs)(Bs)^T/(s^TBs) + (y)(y)^T/(y^Ts)
                if (sTBs > 1e-15 && yTs > 1e-15) {
                    for (int i = 0; i < n_rot; ++i)
                        for (int j = 0; j < n_rot; ++j)
                            bfgs_B_[i * n_rot + j] += -Bs[i] * Bs[j] / sTBs + y_orb[i] * y_orb[j] / yTs;
                    bfgs_update_count_++;

                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [BFGS] iter=%d update #%d: sTBs=%.6f yTs=%.6f theta=%.4f B_oo_diag=[",
                                        iteration_, bfgs_update_count_, sTBs, yTs, theta);
                        for (int i = 0; i < n_rot; ++i) outfile->Printf(" %.4f", bfgs_B_[i * n_rot + i]);
                        outfile->Printf(" ]\n");
                    }
                } else if (reks_debug_ >= 1) {
                    outfile->Printf("  [BFGS] iter=%d update SKIPPED: sTBs=%.2e yTs=%.2e\n", iteration_, sTBs, yTs);
                }
            } else if (reks_debug_ >= 1) {
                outfile->Printf("  [BFGS] iter=%d update SKIPPED: ||s_orb||=%.2e < 1e-8\n", iteration_,
                                std::sqrt(s_norm2));
            }

            // Use BFGS H_oo only after at least one successful update.
            if (bfgs_update_count_ > 0) {
                for (int i = 0; i < n_rot; ++i)
                    for (int j = 0; j < n_rot; ++j) gh.H[i * N + j] = bfgs_B_[i * n_rot + j];
            } else {
                for (int i = 0; i < n_rot; ++i)
                    for (int j = 0; j < n_rot; ++j) bfgs_B_[i * n_rot + j] = gh.H[i * N + j];
                constexpr double RHO_SCALE_THRESHOLD_SYNC = 2.0;
                if (guess_Ca_ && guess_fon_ && trah_state_.prev_rho > RHO_SCALE_THRESHOLD_SYNC) {
                    double scale = trah_state_.prev_rho;
                    for (int i = 0; i < n_rot; ++i) {
                        bfgs_B_[i * n_rot + i] *= scale;
                        gh.H[i * N + i] *= scale;
                    }
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [BFGS] iter=%d re-sync H_oo scaled by rho=%.2f (READ curvature correction)\n",
                                        iteration_, scale);
                    }
                }
            }
        } else if (!bfgs_initialized_) {
            // Initialize B_oo from current H_oo. READ guess: scale by prev_rho
            // to compensate frozen-Fock H^{1e} curvature underestimate.
            bfgs_B_.resize(n_rot * n_rot);
            for (int i = 0; i < n_rot; ++i)
                for (int j = 0; j < n_rot; ++j) bfgs_B_[i * n_rot + j] = gh.H[i * N + j];

            constexpr double RHO_SCALE_THRESHOLD = 2.0;
            if (guess_Ca_ && guess_fon_ && trah_state_.prev_rho > RHO_SCALE_THRESHOLD) {
                double scale = trah_state_.prev_rho;
                for (int i = 0; i < n_rot; ++i) {
                    bfgs_B_[i * n_rot + i] *= scale;
                    gh.H[i * N + i] *= scale;
                }
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [BFGS] iter=%d initialized B_oo(%dx%d), H_oo scaled by rho=%.2f (READ curvature correction)\n",
                                    iteration_, n_rot, n_rot, scale);
                }
            } else if (reks_debug_ >= 1) {
                outfile->Printf("  [BFGS] iter=%d initialized B_oo(%dx%d) from diagonal Hessian\n", iteration_, n_rot,
                                n_rot);
            }
            bfgs_initialized_ = true;
        }
    }

    // Snapshot gradient BEFORE KKT elimination zeroes locked entries.
    bfgs_prev_g_.assign(gh.g.begin(), gh.g.end());

    // kDIIS ring-buffer for orbital gradient (unaffected by KKT on FON).
    if (all_at_boundary && n_rot > 0) {
        if (static_cast<int>(kdiis_g_history_.size()) < KDIIS_MAX_VEC) {
            kdiis_g_history_.resize(KDIIS_MAX_VEC);
        }
        int write_idx;
        if (kdiis_count_ < KDIIS_MAX_VEC) {
            write_idx = kdiis_count_;
            kdiis_count_++;
        } else {
            write_idx = kdiis_oldest_;
            kdiis_oldest_ = (kdiis_oldest_ + 1) % KDIIS_MAX_VEC;
        }
        kdiis_g_history_[write_idx].assign(gh.g.begin(), gh.g.begin() + n_rot);
        if (reks_debug_ >= 2) {
            double gn = 0;
            for (int r = 0; r < n_rot; ++r) gn += gh.g[r] * gh.g[r];
            outfile->Printf("  [kDIIS] iter=%d stored g_orb ||g||=%.6e buf=%d/%d\n", iteration_, std::sqrt(gn),
                            kdiis_count_, KDIIS_MAX_VEC);
        }
    }

    // Boundary ODB: zero all orbital x FON cross-coupling on the BFGS Hessian
    // (every FON column block, all generations).
    const int n_fon_total = N - n_rot;
    if (do_odb && all_at_boundary && n_fon_total > 0) {
        for (int i = 0; i < n_rot; ++i) {
            for (int c = n_rot; c < N; ++c) {
                gh.H[i * N + c] = 0.0;
                gh.H[c * N + i] = 0.0;
            }
        }
        if (reks_debug_ >= 1) {
            double g_orb_sq = 0.0;
            for (int i = 0; i < n_rot; ++i) g_orb_sq += gh.g[i] * gh.g[i];
            double g_fon_sq = 0.0;
            for (int c = n_rot; c < N; ++c) g_fon_sq += gh.g[c] * gh.g[c];
            outfile->Printf("  [AUTOPILOT] iter=%d BOUNDARY ODB: ||g_orb||=%.4e ||g_fon||=%.4e"
                            " (zeroed orbital-FON cross-coupling, all generations)\n",
                            iteration_, std::sqrt(g_orb_sq), std::sqrt(g_fon_sq));
        }
    }

    // KKT elimination: zero gradient/row/col for boundary-locked FON;
    // prevents phantom leakage through H_of into other variables. Each
    // generation honours its own lower bound (e.g. the REKS_M_FON floor on m).
    for (int gen = 0; gen < n_gen; ++gen) {
        const char letter = reks::studio::generation_letter(gen);
        for (int k = 0; k < nfon_gen[gen]; ++k) {
            int idx = off_gen[gen] + k;
            double fon_k = x_current[idx];
            double g_fon_k = gh.g[idx];
            bool locked_upper = (fon_k >= upper[idx] - 1e-8) && (g_fon_k < 0);
            bool locked_lower = (fon_k <= lower[idx] + 1e-8) && (g_fon_k > 0);
            if (locked_upper || locked_lower) {
                gh.g[idx] = 0.0;
                for (int j = 0; j < N; ++j) {
                    gh.H[idx * N + j] = 0.0;
                    gh.H[j * N + idx] = 0.0;
                }
                gh.H[idx * N + idx] = 1.0;
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [TRAH] iter=%d KKT-eliminate %cfon%d (f=%.6f, g=%+.6f)\n",
                                    iteration_, letter, k, fon_k, g_fon_k);
                }
            }
        }
    }

    auto step_result = reks::TrustRegionSolver::compute_step(gh.g, gh.H, lower, upper, x_current, trah_state_);

    if (reks_debug_ >= 1 && step_result.n_active_bounds > 0) {
        outfile->Printf("  [AUTOPILOT] iter=%d BOUNDS: %d vars clamped.", iteration_, step_result.n_active_bounds);
        for (int gen = 0; gen < n_gen; ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            for (int k = 0; k < nfon_gen[gen]; ++k) {
                int idx = off_gen[gen] + k;
                double fon = x_current[idx];
                double s_fon = step_result.step[idx];
                double fon_new = fon + s_fon;
                if (std::abs(s_fon) < 1e-12 && (fon >= 2.0 - 1e-8 || fon <= 1e-8)) {
                    outfile->Printf(" %cfon%d=%.4f(clamped,delta=0)", letter, k, fon);
                } else {
                    outfile->Printf(" %cfon%d=%.4f->%.4f(delta=%+.6f)", letter, k, fon, fon_new, s_fon);
                }
            }
        }
        double s_orb_sq = 0.0, s_fon_sq = 0.0;
        for (int i = 0; i < n_rot; ++i) s_orb_sq += step_result.step[i] * step_result.step[i];
        for (int c = n_rot; c < N; ++c) s_fon_sq += step_result.step[c] * step_result.step[c];
        double s_total = std::sqrt(s_orb_sq + s_fon_sq);
        outfile->Printf(" orb_frac=%.4f\n", s_total > 1e-15 ? std::sqrt(s_orb_sq) / s_total : 0.0);
    }

    // kDIIS: orbital-gradient DIIS on kappa only at boundary stagnation
    // (Fischer, Almlof, J. Phys. Chem. 96, 9768 (1992) SO/DIIS, simplified for kappa-reset basis).
    bool kdiis_used = false;
    bool aitken_fired_step = false;
    if (kdiis_stag_count_ >= KDIIS_TRIGGER && kdiis_count_ >= KDIIS_MIN_VEC && n_rot > 0 && !trah_kappa_disabled_) {
        kdiis_active_ = true;
        int m = kdiis_count_;

        // Build DIIS matrix B_ij = g_i^T * g_j (m x m)
        std::vector<double> B_diis(m * m, 0.0);
        for (int i = 0; i < m; ++i) {
            int ii = (kdiis_oldest_ + i) % KDIIS_MAX_VEC;
            for (int j = i; j < m; ++j) {
                int jj = (kdiis_oldest_ + j) % KDIIS_MAX_VEC;
                double dot = 0.0;
                for (int r = 0; r < n_rot; ++r) {
                    dot += kdiis_g_history_[ii][r] * kdiis_g_history_[jj][r];
                }
                B_diis[i * m + j] = dot;
                B_diis[j * m + i] = dot;
            }
        }

        // [B 1; 1^T 0] [c; lam] = [0; 1]
        int mp1 = m + 1;
        std::vector<double> A_pulay(mp1 * mp1, 0.0);
        std::vector<double> rhs(mp1, 0.0);
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < m; ++j) {
                A_pulay[i * mp1 + j] = B_diis[i * m + j];
            }
            A_pulay[i * mp1 + m] = 1.0;
            A_pulay[m * mp1 + i] = 1.0;
        }
        rhs[m] = 1.0;

        bool solve_ok = true;
        for (int col = 0; col < mp1 && solve_ok; ++col) {
            int pivot = col;
            double max_val = std::abs(A_pulay[col * mp1 + col]);
            for (int row = col + 1; row < mp1; ++row) {
                if (std::abs(A_pulay[row * mp1 + col]) > max_val) {
                    max_val = std::abs(A_pulay[row * mp1 + col]);
                    pivot = row;
                }
            }
            if (max_val < 1e-14) {
                solve_ok = false;
                break;
            }
            if (pivot != col) {
                for (int j = 0; j < mp1; ++j) std::swap(A_pulay[col * mp1 + j], A_pulay[pivot * mp1 + j]);
                std::swap(rhs[col], rhs[pivot]);
            }
            for (int row = col + 1; row < mp1; ++row) {
                double factor = A_pulay[row * mp1 + col] / A_pulay[col * mp1 + col];
                for (int j = col; j < mp1; ++j) A_pulay[row * mp1 + j] -= factor * A_pulay[col * mp1 + j];
                rhs[row] -= factor * rhs[col];
            }
        }
        std::vector<double> diis_c(mp1, 0.0);
        if (solve_ok) {
            for (int i = mp1 - 1; i >= 0; --i) {
                double s = rhs[i];
                for (int j = i + 1; j < mp1; ++j) s -= A_pulay[i * mp1 + j] * diis_c[j];
                if (std::abs(A_pulay[i * mp1 + i]) < 1e-14) {
                    solve_ok = false;
                    break;
                }
                diis_c[i] = s / A_pulay[i * mp1 + i];
            }
        }

        if (solve_ok) {
            for (int i = 0; i < m; ++i) {
                if (std::abs(diis_c[i]) > 10.0) {
                    solve_ok = false;
                    break;
                }
            }
        }

        if (solve_ok) {
            // Extrapolated orbital gradient g_interp = sum_i c_i g_i.
            std::vector<double> g_interp(n_rot, 0.0);
            for (int i = 0; i < m; ++i) {
                int ii = (kdiis_oldest_ + i) % KDIIS_MAX_VEC;
                for (int r = 0; r < n_rot; ++r) {
                    g_interp[r] += diis_c[i] * kdiis_g_history_[ii][r];
                }
            }

            // H_oo kappa = -g_interp; Cholesky on BFGS H_oo or diagonal fallback.
            std::vector<double> kappa_diis(n_rot, 0.0);
            if (bfgs_update_count_ > 0) {
                std::vector<double> L_chol(n_rot * n_rot, 0.0);
                bool chol_ok = true;
                for (int i = 0; i < n_rot; ++i) {
                    for (int j = 0; j <= i; ++j) {
                        double sum = gh.H[i * N + j];
                        for (int k = 0; k < j; ++k) sum -= L_chol[i * n_rot + k] * L_chol[j * n_rot + k];
                        if (i == j) {
                            if (sum <= 0.0) {
                                chol_ok = false;
                                break;
                            }
                            L_chol[i * n_rot + j] = std::sqrt(sum);
                        } else {
                            L_chol[i * n_rot + j] = sum / L_chol[j * n_rot + j];
                        }
                    }
                    if (!chol_ok) break;
                }
                if (chol_ok) {
                    std::vector<double> z(n_rot);
                    for (int i = 0; i < n_rot; ++i) {
                        double s = -g_interp[i];
                        for (int j = 0; j < i; ++j) s -= L_chol[i * n_rot + j] * z[j];
                        z[i] = s / L_chol[i * n_rot + i];
                    }
                    for (int i = n_rot - 1; i >= 0; --i) {
                        double s = z[i];
                        for (int j = i + 1; j < n_rot; ++j) s -= L_chol[j * n_rot + i] * kappa_diis[j];
                        kappa_diis[i] = s / L_chol[i * n_rot + i];
                    }
                } else {
                    for (int i = 0; i < n_rot; ++i) {
                        double h_ii = gh.H[i * N + i];
                        kappa_diis[i] = (std::abs(h_ii) > 1e-10) ? -g_interp[i] / h_ii : 0.0;
                    }
                }
            } else {
                for (int i = 0; i < n_rot; ++i) {
                    double h_ii = gh.H[i * N + i];
                    kappa_diis[i] = (std::abs(h_ii) > 1e-10) ? -g_interp[i] / h_ii : 0.0;
                }
            }

            for (int i = 0; i < n_rot; ++i) {
                kappa_diis[i] = std::max(-max_kappa, std::min(max_kappa, kappa_diis[i]));
            }

            double trs_kappa_norm = 0.0;
            for (int i = 0; i < n_rot; ++i) trs_kappa_norm += step_result.step[i] * step_result.step[i];
            trs_kappa_norm = std::sqrt(trs_kappa_norm);
            double trs_pred = step_result.predicted_decrease;

            for (int i = 0; i < n_rot; ++i) {
                step_result.step[i] = kappa_diis[i];
            }

            step_result.predicted_decrease =
                reks::TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), step_result.step.data(), N);

            kdiis_used = true;

            if (reks_debug_ >= 1) {
                double kdiis_norm = 0.0;
                for (int i = 0; i < n_rot; ++i) kdiis_norm += kappa_diis[i] * kappa_diis[i];
                kdiis_norm = std::sqrt(kdiis_norm);
                double g_interp_norm = 0.0, g_orb_norm = 0.0;
                for (int i = 0; i < n_rot; ++i) {
                    g_interp_norm += g_interp[i] * g_interp[i];
                    g_orb_norm += gh.g[i] * gh.g[i];
                }
                g_interp_norm = std::sqrt(g_interp_norm);
                g_orb_norm = std::sqrt(g_orb_norm);
                outfile->Printf("  [kDIIS] iter=%d active: m=%d c=[", iteration_, m);
                for (int i = 0; i < m; ++i) outfile->Printf(" %.3f", diis_c[i]);
                outfile->Printf(" ]\n");
                outfile->Printf("  [kDIIS] iter=%d ||g_interp||=%.6e ||g_orb||=%.6e ratio=%.4f\n", iteration_,
                                g_interp_norm, g_orb_norm, g_orb_norm > 1e-15 ? g_interp_norm / g_orb_norm : 0.0);
                outfile->Printf(
                    "  [kDIIS] iter=%d ||kappa_diis||=%.6f ||kappa_trs||=%.6f "
                    "pred_diis=%.8f pred_trs=%.8f\n",
                    iteration_, kdiis_norm, trs_kappa_norm, step_result.predicted_decrease, trs_pred);
            }
        } else {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [kDIIS] iter=%d solve FAILED (m=%d) -- using TRS step\n", iteration_, m);
            }
        }
    }

    // Aitken/secant extrapolation of the orbital step along a single soft mode.
    // When the TRS step under-shoots one near-degenerate rotation the raw step
    // sequence is ~collinear and geometric (kappa_n ~ rho*kappa_{n-1}); sum the
    // remaining geometric series: kappa_inf = kappa_n / (1 - rho).
    // rho = dot(s_n, s_{n-1}) / |s_{n-1}|^2; gated on tight collinearity
    // (cosang > 0.99) so it only completes a step to the same stationary point.
    std::vector<double> cur_raw_orb;
    if (n_rot > 0) cur_raw_orb.assign(step_result.step.begin(), step_result.step.begin() + n_rot);
    if (!kdiis_used && !trah_kappa_disabled_ && n_rot > 0 &&
        static_cast<int>(prev_orb_step_.size()) == n_rot) {
        double dot = 0.0, np2 = 0.0, nn2 = 0.0;
        for (int i = 0; i < n_rot; ++i) {
            dot += cur_raw_orb[i] * prev_orb_step_[i];
            np2 += prev_orb_step_[i] * prev_orb_step_[i];
            nn2 += cur_raw_orb[i] * cur_raw_orb[i];
        }
        if (np2 > 1e-20 && nn2 > 1e-20) {
            double rho = dot / np2;
            double cosang = dot / std::sqrt(nn2 * np2);
            if (cosang > 0.99 && rho > 0.6 && rho < 0.999) {
                double factor = std::min(1.0 / (1.0 - rho), 50.0);
                for (int i = 0; i < n_rot; ++i) step_result.step[i] *= factor;
                aitken_fired_step = true;
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [AITKEN] iter=%d cos=%.4f rho=%.4f factor=%.2f soft-mode step extrapolation\n",
                                    iteration_, cosang, rho, factor);
                }
            }
        }
    }
    // Store the RAW (pre-extrapolation) orbital step. Reset when
    // kDIIS/DIIS-takeover broke the natural step sequence.
    if (kdiis_used || trah_kappa_disabled_) {
        prev_orb_step_.clear();
    } else if (n_rot > 0) {
        prev_orb_step_ = cur_raw_orb;
    }

    // trah_kappa_disabled (DIIS takeover): kappa zeroed, FON-only step.
    if (trah_kappa_disabled_) {
        for (int k = 0; k < n_rot; ++k) {
            step_result.step[k] = 0.0;
        }
        step_result.predicted_decrease =
            reks::TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), step_result.step.data(), N);
    }

    // Damp intra-pair orbital rotations near degeneracy: damp = gap/THR.
    // Suppresses spontaneous localization at flat-surface directions.
    {
        constexpr double GAP_THRESHOLD = 0.1;
        double* eps = epsilon_a_->pointer(0);
        bool any_damped = false;

        std::vector<int> mo_to_unit(n_act, -1);
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
            int g = sa_cassette_.geminals_active[0][u];
            for (int orb : sa_cassette_.geminal_templates()[g].orbitals) mo_to_unit[orb] = u;
        }

        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                bool is_intra = (mo_to_unit[i] >= 0 && mo_to_unit[i] == mo_to_unit[j]);
                if (is_intra) {
                    int mo_i = active_mo_indices_[i];
                    int mo_j = active_mo_indices_[j];
                    double gap = std::abs(eps[mo_i] - eps[mo_j]);

                    if (gap < GAP_THRESHOLD) {
                        double damp = gap / GAP_THRESHOLD;
                        double kappa_before = step_result.step[idx];
                        step_result.step[idx] *= damp;
                        any_damped = true;

                        if (reks_debug_ >= 1) {
                            outfile->Printf(
                                "  [DELOC] iter=%d damp pair(%d,%d) gap=%.6f damp=%.4f "
                                "kappa=%.6f->%.6f\n",
                                iteration_, mo_i, mo_j, gap, damp,
                                kappa_before, step_result.step[idx]);
                        }
                    }
                }
                ++idx;
            }
        }

        if (any_damped) {
            step_result.predicted_decrease =
                reks::TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), step_result.step.data(), N);
        }
    }

    // READ boundary trap: zero step + all-FON KKT-locked = wrong basin.
    if (guess_Ca_ && guess_fon_ && !trah_state_.initialized) {
        double step_norm_trap = 0.0;
        for (int i = 0; i < N; ++i) step_norm_trap += step_result.step[i] * step_result.step[i];
        step_norm_trap = std::sqrt(step_norm_trap);
        if (step_norm_trap < 1e-10) {
            read_boundary_trap_ = true;
            trah_state_.prev_energy = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
            // Do NOT mark initialized; CI-init must re-run.
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [TRAH] iter=%d BOUNDARY TRAP DETECTED: ||step||=%.2e, "
                    "will restart FON via CI-init on next iteration\n",
                    iteration_, step_norm_trap);
            }
            timer_off("REKS: combined_step");
            return;
        }
    }

    // First call: seed trah_state_ with the current SA energy baseline.
    if (!trah_state_.initialized) {
        trah_state_.prev_energy = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
        trah_state_.initialized = true;
    }
    // Aitken-extrapolated step is off the quadratic model; zero predicted decrease
    // so next iter skips the TR/AHC update (rho from an off-model step is bogus).
    if (aitken_fired_step) step_result.predicted_decrease = 0.0;
    trah_state_.prev_predicted = step_result.predicted_decrease;

    // Decompose the quadratic model -dE = -(g^T s + 0.5 s^T H s) by subspace block:
    // orb (rotation block), one FON term per generation (its own diagonal block),
    // and one orbital x FON cross term per generation (s_orb^T H_of s_fon). Cross-
    // generation FON x FON blocks are identically zero (block-diagonal Hessian).
    {
        const auto& s = step_result.step;
        const auto& g = gh.g;
        const auto& H = gh.H;

        double pred_orb = 0.0;
        for (int i = 0; i < n_rot; ++i) {
            pred_orb += g[i] * s[i];
            for (int j = 0; j < n_rot; ++j) {
                pred_orb += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }

        std::array<double, reks::studio::kMaxGen> pred_fon{}, pred_cross{};
        for (int gen = 0; gen < n_gen; ++gen) {
            const int b = gh.fon_offset[gen];
            const int e = b + gh.n_fon_gen[gen];
            for (int i = b; i < e; ++i) {
                pred_fon[gen] += g[i] * s[i];
                for (int j = b; j < e; ++j) {
                    pred_fon[gen] += 0.5 * s[i] * H[i * N + j] * s[j];
                }
            }
            // Cross orbital-FON predicted-decrease term: debug print only.
            if (reks_debug_ >= 1) {
                for (int i = 0; i < n_rot; ++i) {
                    for (int j = b; j < e; ++j) {
                        pred_cross[gen] += s[i] * H[i * N + j] * s[j];
                    }
                }
            }
        }

        // Sign flip: positive = decrease.
        step_result.pred_orb = -pred_orb;
        trah_state_.prev_pred_orb = step_result.pred_orb;
        for (int gen = 0; gen < n_gen; ++gen) {
            step_result.pred_fon[gen]   = -pred_fon[gen];
            step_result.pred_cross[gen] = -pred_cross[gen];
            trah_state_.prev_pred_fon[gen]   = step_result.pred_fon[gen];
            trah_state_.prev_pred_cross[gen] = step_result.pred_cross[gen];
        }
        trah_state_.prev_step_on_boundary = step_result.step_on_boundary;
    }

    // Apply FON step, one block per generation: fon_post = clamp(fon_pre + step,
    // [0,2]). Margin guard caps the first entry into the margin zone at
    // +/- fon_bnd_margin from a bound; once inside, small steps reach it naturally.
    constexpr double fon_bnd_margin = 1e-8;
    std::array<std::vector<double>, reks::studio::kMaxGen> fon_pre, fon_post;
    for (int gen = 0; gen < n_gen; ++gen) {
        const auto& gem = sa_cassette_.geminals_active_gen(gen);
        fon_pre[gen].resize(nfon_gen[gen]);
        fon_post[gen].resize(nfon_gen[gen]);
        for (int k = 0; k < nfon_gen[gen]; ++k) {
            fon_pre[gen][k] = x_current[off_gen[gen] + k];
            double new_fon = fon_pre[gen][k] + step_result.step[off_gen[gen] + k];
            new_fon = std::max(0.0, std::min(2.0, new_fon));
            if (new_fon >= 2.0 - fon_bnd_margin && fon_pre[gen][k] < 2.0 - fon_bnd_margin) {
                new_fon = 2.0 - fon_bnd_margin;
            }
            if (new_fon <= fon_bnd_margin && fon_pre[gen][k] > fon_bnd_margin) {
                new_fon = fon_bnd_margin;
            }
            fon_post[gen][k] = new_fon;
            reel_.fon_state.layers[gen][gem[k]] = {new_fon, 2.0 - new_fon};
        }
    }

    // Apply orbital rotation Ca_ <- Ca_ * exp(K) (antisymmetric K).
    // K is nonzero only in the active x active block, so exp(K) is identity
    // outside it and the rotation only mixes the n_act active columns of Ca_.
    // Work the n_act x n_act block directly: O(nso*n_act^2), not O(nso^3).
    if (n_rot > 0) {
        int nso = Ca_->rowspi()[0];

        // Persistent scratch (run-constant shapes).
        if (!reel_.trah_K)
            reel_.trah_K = std::make_shared<Matrix>("trah K", n_act, n_act);
        if (!reel_.trah_Ca_act)
            reel_.trah_Ca_act = std::make_shared<Matrix>("trah Ca_act", nso, n_act);
        if (!reel_.trah_Ca_act_rot)
            reel_.trah_Ca_act_rot = std::make_shared<Matrix>("trah Ca_act_rot", nso, n_act);

        double** Kp = reel_.trah_K->pointer(0);
        reel_.trah_K->zero();

        int idx = 0;
        double max_kappa = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                double kappa_ij = step_result.step[idx];
                Kp[i][j] = kappa_ij;
                Kp[j][i] = -kappa_ij;
                if (std::abs(kappa_ij) > max_kappa) max_kappa = std::abs(kappa_ij);
                ++idx;
            }
        }

        reel_.trah_K->expm(4, true);  // K_act -> U = exp(K_act)

        // Gather active columns, rotate (Ca_act * U), scatter back.
        double** Cap = Ca_->pointer(0);
        double** Aa = reel_.trah_Ca_act->pointer(0);
        for (int i = 0; i < n_act; ++i) {
            int ai = active_mo_indices_[i];
            for (int mu = 0; mu < nso; ++mu) Aa[mu][i] = Cap[mu][ai];
        }

        double** Rp = reel_.trah_Ca_act_rot->pointer(0);
        C_DGEMM('N', 'N', nso, n_act, n_act, 1.0, Aa[0], n_act, Kp[0], n_act, 0.0, Rp[0], n_act);

        for (int j = 0; j < n_act; ++j) {
            int aj = active_mo_indices_[j];
            for (int mu = 0; mu < nso; ++mu) Cap[mu][aj] = Rp[mu][j];
        }
        Cb_->copy(Ca_);

        if (reks_debug_ >= 1) {
            outfile->Printf("  [TRAH] iter=%d Applied orbital rotation: max|kappa|=%.6f\n", iteration_, max_kappa);
        }
    }

    {
        bfgs_prev_step_.resize(N);
        for (int i = 0; i < n_rot; ++i) bfgs_prev_step_[i] = step_result.step[i];
        for (int gen = 0; gen < n_gen; ++gen)
            for (int k = 0; k < nfon_gen[gen]; ++k)
                bfgs_prev_step_[off_gen[gen] + k] = fon_post[gen][k] - fon_pre[gen][k];
    }

    kdiis_used_prev_ = kdiis_used;

    if (reks_debug_ >= 1) {
        int it = iteration_;

        outfile->Printf("  [TRAH] iter=%d", it);
        if (trah_kappa_disabled_) outfile->Printf(" (kappa disabled)");
        if (kdiis_used)
            outfile->Printf(" kDIIS=ON(stag=%d,buf=%d)", kdiis_stag_count_, kdiis_count_);
        else if (kdiis_stag_count_ > 0)
            outfile->Printf(" kDIIS=arming(%d/%d)", kdiis_stag_count_, KDIIS_TRIGGER);
        outfile->Printf("\n");

        double g_norm = 0.0;
        for (int i = 0; i < N; ++i) g_norm += gh.g[i] * gh.g[i];
        g_norm = std::sqrt(g_norm);

        double step_norm = 0.0;
        for (int i = 0; i < N; ++i) step_norm += step_result.step[i] * step_result.step[i];
        step_norm = std::sqrt(step_norm);

        double step_over_tr = (trah_state_.trust_radius > 1e-15) ? step_norm / trah_state_.trust_radius : 0.0;
        outfile->Printf("  [TRAH] iter=%d ||g||=%10.6f ||step||=%10.6f TR=%6.3f step/TR=%.4f mu=%10.6f pred=%12.8f", it,
                        g_norm, step_norm, trah_state_.trust_radius, step_over_tr, step_result.mu,
                        step_result.predicted_decrease);
        if (step_result.n_active_bounds > 0) outfile->Printf(" bounds=%d", step_result.n_active_bounds);
        outfile->Printf("\n");

        // Step-gradient alignment per subspace (cos=-1 steepest descent, ~0 TR fighting Newton).
        {
            double dot_orb = 0.0, sn_orb = 0.0, gn_orb = 0.0;
            for (int i = 0; i < n_rot; ++i) {
                dot_orb += step_result.step[i] * gh.g[i];
                sn_orb  += step_result.step[i] * step_result.step[i];
                gn_orb  += gh.g[i] * gh.g[i];
            }
            double dot_total = 0.0;
            for (int i = 0; i < N; ++i) dot_total += step_result.step[i] * gh.g[i];
            double denom_orb   = std::sqrt(sn_orb) * std::sqrt(gn_orb);
            double denom_total = step_norm * g_norm;
            outfile->Printf("  [TRAH] iter=%d cos(step,g): total=%+.4f orb=%+.4f", it,
                            denom_total > 1e-15 ? dot_total / denom_total : 0.0,
                            denom_orb   > 1e-15 ? dot_orb   / denom_orb   : 0.0);
            for (int gen = 0; gen < n_gen; ++gen) {
                if (nfon_gen[gen] == 0) continue;
                double dot = 0.0, sn = 0.0, gn = 0.0;
                for (int i = off_gen[gen]; i < off_gen[gen] + nfon_gen[gen]; ++i) {
                    dot += step_result.step[i] * gh.g[i];
                    sn  += step_result.step[i] * step_result.step[i];
                    gn  += gh.g[i] * gh.g[i];
                }
                double denom = std::sqrt(sn) * std::sqrt(gn);
                outfile->Printf(" %cfon=%+.4f", reks::studio::generation_letter(gen),
                                denom > 1e-15 ? dot / denom : 0.0);
            }
            outfile->Printf("\n");
        }

        std::vector<std::string> labels(N);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    labels[idx] = "k(" + std::to_string(active_mo_indices_[i]) + "," +
                                  std::to_string(active_mo_indices_[j]) + ")";
                    ++idx;
                }
            }
            for (int gen = 0; gen < n_gen; ++gen) {
                const char letter = reks::studio::generation_letter(gen);
                const auto& gem = sa_cassette_.geminals_active_gen(gen);
                for (int k = 0; k < nfon_gen[gen]; ++k) {
                    const auto& orbs = sa_cassette_.geminal_templates()[gem[k]].orbitals;
                    labels[off_gen[gen] + k] = std::string(1, letter) + "(" +
                        std::to_string(active_mo_indices_[orbs[0]]) + "," +
                        std::to_string(active_mo_indices_[orbs[1]]) + ")";
                }
            }
        }

        int lw = 0;
        for (const auto& lb : labels) lw = std::max(lw, static_cast<int>(lb.size()));
        lw = std::max(lw, 10);

        outfile->Printf("  [TRAH] iter=%d g = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.g[i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d H_diag = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.H[i * N + i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d h_oo_intra:", it);
        for (int k = 0; k < n_fon; ++k) {
            const auto& orbs = sa_cassette_.geminal_templates()[sa_cassette_.geminals_active[0][k]].orbitals;
            int p = orbs[0], q = orbs[1];
            int idx = p * (2 * n_act - p - 1) / 2 + (q - p - 1);
            outfile->Printf(" unit%d=%.6f", k, gh.H[idx * N + idx]);
        }
        outfile->Printf("\n");

        if (bfgs_initialized_ && n_rot > 1) {
            outfile->Printf("  [BFGS_DIAG] iter=%d B_oo off-diag per row:", it);
            for (int i = 0; i < n_rot; ++i) {
                double max_off = 0.0;
                for (int j = 0; j < n_rot; ++j)
                    if (i != j) max_off = std::max(max_off, std::abs(bfgs_B_[i * n_rot + j]));
                outfile->Printf(" r%d=%.4f", i, max_off);
            }
            outfile->Printf("\n");

            outfile->Printf("  [BFGS_DIAG] iter=%d step_diag_only = [", it);
            for (int i = 0; i < n_rot; ++i) {
                double hii = gh.H[i * N + i];
                double s_diag = (std::abs(hii) > 1e-15) ? -gh.g[i] / hii : 0.0;
                outfile->Printf(" %+.6f", s_diag);
            }
            outfile->Printf(" ]\n");
            outfile->Printf("  [BFGS_DIAG] iter=%d step_actual   = [", it);
            for (int i = 0; i < n_rot; ++i) {
                outfile->Printf(" %+.6f", step_result.step[i]);
            }
            outfile->Printf(" ]\n");
        }

        outfile->Printf("  [TRAH] iter=%d h_of_cross:", it);
        for (int gen = 0; gen < n_gen; ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            for (int k = 0; k < nfon_gen[gen]; ++k) {
                int fon_idx = off_gen[gen] + k;
                double max_cross = 0.0;
                for (int r = 0; r < n_rot; ++r) {
                    double v = std::abs(gh.H[r * N + fon_idx]);
                    if (v > max_cross) max_cross = v;
                }
                outfile->Printf(" %cfon%d_max=%.6f", letter, k, max_cross);
            }
        }
        outfile->Printf("\n");

        if (!gh.hoo_evals_raw.empty()) {
            outfile->Printf("  [TRAH] iter=%d H_oo evals:", it);
            for (size_t i = 0; i < gh.hoo_evals_raw.size(); ++i) {
                outfile->Printf(" %.6f", gh.hoo_evals_raw[i]);
            }
            outfile->Printf("\n");
        }

        // Per-generation FON-Hessian spectrum + block (n, m, u, ...).
        for (int gen = 0; gen < gh.n_generations; ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            if (!gh.fon_hess_evals[gen].empty()) {
                outfile->Printf("  [TRAH] iter=%d H_%cf evals:", it, letter);
                for (double ev : gh.fon_hess_evals[gen]) outfile->Printf(" %.6f", ev);
                outfile->Printf("\n");
            }
            if (gh.fon_hess_block[gen].empty()) continue;
            const int nf  = gh.n_fon_gen[gen];
            const int off = gh.fon_offset[gen];
            const std::vector<double>& blk = gh.fon_hess_block[gen];
            outfile->Printf("  [TRAH] iter=%d H_%cf: %*s", it, letter, lw, "");
            for (int j = 0; j < nf; ++j) {
                outfile->Printf(" %*s", lw, labels[off + j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < nf; ++i) {
                outfile->Printf("  [TRAH] iter=%d H_%cf: %*s", it, letter, lw, labels[off + i].c_str());
                for (int j = 0; j < nf; ++j) {
                    outfile->Printf(" %*.6f", lw, blk[i * nf + j]);
                }
                outfile->Printf("\n");
            }
        }

        if (N <= 25) {
            outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, "");
            for (int j = 0; j < N; ++j) {
                outfile->Printf(" %*s", lw, labels[j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < N; ++i) {
                outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, labels[i].c_str());
                for (int j = 0; j < N; ++j) {
                    outfile->Printf(" %*.6f", lw, gh.H[i * N + j]);
                }
                outfile->Printf("\n");
            }
        }

        outfile->Printf("  [TRAH] iter=%d kappa:", it);
        for (int i = 0; i < n_rot; ++i) outfile->Printf(" %s=%+.6f", labels[i].c_str(), step_result.step[i]);
        outfile->Printf("\n");

        for (int gen = 0; gen < n_gen; ++gen) {
            if (nfon_gen[gen] == 0) continue;
            outfile->Printf("  [TRAH] iter=%d %c-FON:", it, reks::studio::generation_letter(gen));
            for (int k = 0; k < nfon_gen[gen]; ++k) {
                int idx = off_gen[gen] + k;
                outfile->Printf(" %s=%.6f%+.6f->%.6f(delta=%+.6f)",
                                labels[idx].c_str(), fon_pre[gen][k], step_result.step[idx],
                                fon_post[gen][k], fon_post[gen][k] - fon_pre[gen][k]);
            }
            outfile->Printf("\n");
        }
    }

    timer_off("REKS: combined_step");
}

void REKS::reks_common_init() {
    Fa_ = SharedMatrix(factory_->create_matrix("F"));
    Ca_ = SharedMatrix(factory_->create_matrix("MO coefficients (C)"));
    Da_ = SharedMatrix(factory_->create_matrix("SCF density"));
    epsilon_a_ = SharedVector(factory_->create_vector());
    epsilon_a_->set_name("orbital energies");
    Lagrangian_ = SharedMatrix(factory_->create_matrix("X"));
    Va_ = SharedMatrix(factory_->create_matrix("V"));

    // REKS is restricted: beta aliases alpha.
    Fb_ = Fa_;
    Cb_ = Ca_;
    Db_ = Da_;
    epsilon_b_ = epsilon_a_;
    Vb_ = Va_;

    Dold_ = SharedMatrix(factory_->create_matrix("D old"));
    G_ = SharedMatrix(factory_->create_matrix("G"));
    J_ = SharedMatrix(factory_->create_matrix("J"));
    K_ = SharedMatrix(factory_->create_matrix("K"));
    wK_ = SharedMatrix(factory_->create_matrix("wK"));

    same_a_b_orbs_ = true;
    same_a_b_dens_ = true;

    // REKS_DEBUG takes priority over the global DEBUG option. Set before subclass_init()
    // so setup_potential()'s diagnostics honor it.
    int reks_dbg = options_.get_int("REKS_DEBUG");
    reks_debug_ = (reks_dbg >= 0) ? reks_dbg : options_.get_int("DEBUG");

    subclass_init();

    name_ = "REKS";

    si_computed_ = false;

    // FON interpolant delta (process-wide global).
    reks::delta_interp = options_.get_double("REKS_FON_INTERP_DELTA");
    if (reks::delta_interp < 0.0)
        reks::report::input_error("REKS_FON_INTERP_DELTA must be >= 0.", false);

    if (options_["REKS_INITIAL_M_FON"].has_changed()) {
        int n_mfon = options_["REKS_INITIAL_M_FON"].size();
        reks_initial_m_fons_.resize(n_mfon);
        for (int i = 0; i < n_mfon; ++i) {
            reks_initial_m_fons_[i] = options_["REKS_INITIAL_M_FON"][i].to_double();
        }
    }
    // Per-generation FON floor from REKS_<G>_FON (G = N/M/U/V/W for gen 0..4).
    // floor >= 0 pins generation g FONs to [floor, fon_floor_max]; -1 disables.
    constexpr double fon_floor_max = 2.0 - 1e-8;
    for (int gen = 0; gen < reks::studio::kMaxGen; ++gen) {
        char up = static_cast<char>(reks::studio::generation_letter(gen) - 'a' + 'A');
        std::string opt = std::string("REKS_") + up + "_FON";
        double floor = options_.get_double(opt);
        if (floor > fon_floor_max) {
            outfile->Printf("  [REKS] WARNING: %s=%.8f exceeds maximum valid floor "
                            "%.8f; clamped (FON frozen at upper boundary).\n",
                            opt.c_str(), floor, fon_floor_max);
            floor = fon_floor_max;
        }
        reks_fon_lower_[gen] = floor;
        if (floor >= 0.0 && reks_debug_ >= 1)
            outfile->Printf("  [REKS] %s lower bound = %.8f (experimental limiter active)\n",
                            opt.c_str(), floor);
    }
    if (nirrep_ != 1)
        reks::report::input_error(
            "REKS requires C1 symmetry, but the molecule has " + std::to_string(nirrep_) +
            " irreps. Add 'symmetry c1' to the molecule.", false);

    lambda_ipr_ = options_.get_double("REKS_DELOC_IPR_PENALTY");
    ipr_method_ = options_.get_str   ("REKS_DELOC_IPR_METHOD");
    if (lambda_ipr_ < 0.0)
        reks::report::input_error("REKS_DELOC_IPR_PENALTY must be >= 0.", false);

    ipr_prev_ = -1.0;
    ipr_prevprev_ = -1.0;
    ipr_guard_streak_ = 0;
    ipr_guard_streak_start_ipr_ = -1.0;
    ipr_guard_disabled_ = false;

    // S^{1/2} + AO->atom maps are IPR-only.
    if (lambda_ipr_ > 0.0) {
        build_ipr_static_data();
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === REKS IPR Penalty ===\n");
            outfile->Printf("  [IPR] init: method=%s lambda=%.3e nso=%d n_atoms=%d\n",
                            ipr_method_.c_str(), lambda_ipr_,
                            static_cast<int>(ao2atom_.size()), n_atoms_ipr_);
        }
    }

    orbital_guard_.set_adaptive(options_.get_bool("LEVEL_SHIFT_ADAPT"));

    if (!options_["REKS"].has_changed()) {
        reks::report::input_error(
            "REKS active space not specified: set the 'reks' option to [N, M, S].");
    }
    if (options_["REKS"].size() != 3) {
        reks::report::input_error(
            "REKS: the 'reks' option must have exactly 3 elements [N, M, S], got " +
            std::to_string(options_["REKS"].size()) + ".");
    }
    const int reks_N      = static_cast<int>(options_["REKS"][0].to_double());
    const int reks_M      = static_cast<int>(options_["REKS"][1].to_double());
    const int reks_S      = static_cast<int>(options_["REKS"][2].to_double());

    if (reks_S + 1 != multiplicity_) {
        reks::report::input_error(
            "REKS spin does not match the molecule: parameter 2S=" + std::to_string(reks_S) +
            " implies multiplicity " + std::to_string(reks_S + 1) +
            ", but the molecule multiplicity is " + std::to_string(multiplicity_) + ".");
    }

    if (!reks::studio::variant_supported(reks_N, reks_M, reks_S)) {
        reks::report::input_error(
            "REKS variant [N=" + std::to_string(reks_N) + ", M=" + std::to_string(reks_M) +
            ", S=" + std::to_string(reks_S) +
            "] is not registered. Registered [N,M,S] variants: " +
            reks::studio::supported_variants_str() + ".");
    }
    timer_on("REKS: make_catalog");
    catalog_ = reks::studio::make_catalog(reks_N, reks_M, reks_S);
    timer_off("REKS: make_catalog");

    // Core = Ncore doubly occupied orbitals holding nelectron - N electrons:
    // require (nelectron - N) even and >= 0, and Ncore + M <= nmo.
    if ((nelectron_ - reks_N) % 2 != 0) {
        reks::report::input_error(
            "REKS active space mismatch: total electrons (" + std::to_string(nelectron_) +
            ") minus active electrons N=" + std::to_string(reks_N) + " = " +
            std::to_string(nelectron_ - reks_N) +
            " is odd, so the closed core cannot be doubly occupied. Check N in 'reks'.");
    }
    Ncore_ = (nelectron_ - reks_N) / 2;
    if (Ncore_ < 0) {
        reks::report::input_error(
            "REKS active space mismatch: active electrons N=" + std::to_string(reks_N) +
            " exceed the molecule's " + std::to_string(nelectron_) +
            " total electrons (implied core orbitals = " + std::to_string(Ncore_) + " < 0).");
    }
    if (Ncore_ + reks_M > nmo_) {
        reks::report::input_error(
            "REKS active space does not fit the basis: core (" + std::to_string(Ncore_) +
            ") + active orbitals M=" + std::to_string(reks_M) + " = " +
            std::to_string(Ncore_ + reks_M) + " exceed the " + std::to_string(nmo_) +
            " molecular orbitals available. Enlarge the basis or shrink the active space.");
    }

    // SA configs: each entry an index or a name (PPS1, ...). Default = the
    // catalog's declared sa_default pool.
    std::vector<int> sa_Ks;
    if (alias_changed(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS")) {
        Data& src = read_alias(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
        sa_Ks = parse_config_indices(src, catalog_);
    } else {
        const int* sa_def = catalog_.sa_default(catalog_.base);
        for (int i = 0; i < catalog_.data->n_sa_default; ++i) sa_Ks.push_back(sa_def[i]);
    }
    {
        std::set<int> seen;
        for (int K : sa_Ks) {
            if (K < 0 || K >= catalog_.data->n_configs) {
                reks::report::input_error(
                    "SA_REKS_CONFIGS: config index K=" + std::to_string(K) +
                    " is out of range [0, " + std::to_string(catalog_.data->n_configs) +
                    ") for this active space.");
            }
            if (!seen.insert(K).second) {
                reks::report::input_error(
                    "SA_REKS_CONFIGS: duplicate config K=" + std::to_string(K) +
                    " (each config may appear at most once in the SA pool).");
            }
        }
    }

    // SA extra determinants: runtime Slater determinants added to the SA ensemble
    // (orbital optimization only; absent from SI). One microstate each, occupation
    // vector [alpha(M) | beta(M)].
    const int n_active_orb = catalog_.data->n_active_orbitals;
    const int n_active_elec = catalog_.data->n_electrons;
    std::vector<reks::studio::Microstate> extra_microstates;
    if (alias_changed(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA")) {
        Data& src = read_alias(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
        const int n = static_cast<int>(src.size());
        extra_microstates.reserve(n);
        for (int i = 0; i < n; ++i) {
            Data& occ = src[i];
            if (static_cast<int>(occ.size()) != 2 * n_active_orb) {
                reks::report::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: expected " +
                    std::to_string(2 * n_active_orb) +
                    " occupation entries [alpha(M)|beta(M)] for the M=" +
                    std::to_string(n_active_orb) + " active orbitals, got " +
                    std::to_string(occ.size()) + ".");
            }
            reks::studio::Microstate m{};
            int n_e = 0;
            for (int j = 0; j < 2 * n_active_orb; ++j) {
                const int v = static_cast<int>(occ[j].to_double());
                if (v != 0 && v != 1) {
                    reks::report::input_error(
                        "SA_REKS_EXTRA[" + std::to_string(i) + "][" + std::to_string(j) +
                        "] = " + std::to_string(v) + ": occupations must be 0 or 1.");
                }
                if (j < n_active_orb) m.alpha[j] = static_cast<int8_t>(v);
                else                  m.beta[j - n_active_orb] = static_cast<int8_t>(v);
                n_e += v;
            }
            if (n_e != n_active_elec) {
                reks::report::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: determinant has " +
                    std::to_string(n_e) + " electrons but the active space holds N=" +
                    std::to_string(n_active_elec) + ".");
            }
            extra_microstates.push_back(m);
        }
    }
    const int n_extra = static_cast<int>(extra_microstates.size());

    // SA weights over the full pool: config weights first, then extra-determinant
    // weights. Length = n_configs_selected + n_extra; non-negative, sum to 1.
    const int n_pool = static_cast<int>(sa_Ks.size()) + n_extra;
    if (n_pool == 0) {
        reks::report::input_error(
            "The REKS SA ensemble is empty: SA_REKS_CONFIGS selected no configurations "
            "and SA_REKS_EXTRA supplied no determinants. The SA ensemble needs at least one.");
    }
    std::vector<double> sa_weights;
    std::vector<double> extra_weights;
    if (alias_changed(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if (static_cast<int>(src.size()) != n_pool) {
            reks::report::input_error(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_pool) +
                " weights (SA_REKS_CONFIGS=" + std::to_string(sa_Ks.size()) +
                " + SA_REKS_EXTRA=" + std::to_string(n_extra) +
                "), got " + std::to_string(src.size()) + ".");
        }
        std::vector<double> all;
        all.reserve(n_pool);
        for (int i = 0; i < n_pool; ++i) all.push_back(src[i].to_double());
        double sum = 0.0;
        for (int i = 0; i < n_pool; ++i) {
            if (all[i] < 0.0) {
                reks::report::input_error(
                    "SA_REKS_WEIGHTS[" + std::to_string(i) +
                    "] = " + std::to_string(all[i]) + ": weights must be non-negative.");
            }
            sum += all[i];
        }
        if (std::abs(sum - 1.0) > 1.0e-8) {
            reks::report::input_error(
                "SA_REKS_WEIGHTS: weights sum to " + std::to_string(sum) +
                ", which differs from 1.0 by more than 1e-8.");
        }
        sa_weights.assign(all.begin(), all.begin() + sa_Ks.size());
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    } else {
        std::vector<double> all = reks::studio::uniform_weights(n_pool);
        sa_weights.assign(all.begin(), all.begin() + sa_Ks.size());
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    }

    // SI si_cassettes: list-of-lists of indices or names. Empty inner lists dropped.
    std::vector<std::vector<int>> si_lists_raw;
    if (alias_changed(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS")) {
        Data& src = read_alias(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
        const int n = static_cast<int>(src.size());
        si_lists_raw.reserve(n);
        for (int i = 0; i < n; ++i) {
            si_lists_raw.push_back(parse_config_indices(src[i], catalog_));
        }
    } else {
        si_lists_raw = reks::studio::default_si_indices(catalog_);
    }
    std::vector<std::vector<int>> si_lists;
    si_lists.reserve(si_lists_raw.size());
    for (auto& sl : si_lists_raw) {
        if (sl.empty()) continue;
        std::set<int> seen;
        for (int K : sl) {
            if (K < 0 || K >= catalog_.data->n_configs) {
                reks::report::input_error(
                    "SI_REKS_CONFIGS: config index K=" + std::to_string(K) +
                    " is out of range [0, " + std::to_string(catalog_.data->n_configs) +
                    ") for this active space.");
            }
            if (!seen.insert(K).second) {
                reks::report::input_error(
                    "SI_REKS_CONFIGS: duplicate config K=" + std::to_string(K) +
                    " within one SI cassette.");
            }
        }
        si_lists.push_back(std::move(sl));
    }

    // S!=0: the symmetric occupation proxy would silently ignore user DOCC/SOCC.
    if ((input_docc_ || input_socc_) && reks_S > 0) {
        reks::report::input_error(
            "DOCC/SOCC cannot be combined with a spin-polarized REKS (2S=" +
            std::to_string(reks_S) + "): occupations are fixed by the symmetric "
            "Ms=0 proxy. Remove DOCC/SOCC.");
    }
    if (reks_S > 0) find_occupation();

    use_trah_ = options_.get_bool("REKS_USE_TRAH");
    if (use_trah_) {
        trah_state_ = reks::TRAHState();
        trah_state_.trust_radius = 0.1;
    }

    use_gvb_diis_ = options_.get_bool("REKS_GVB_DIIS");

    // Plain solver: no accelerator, plain F_reks diag + FON Newton.
    use_plain_ = !use_trah_ && !use_gvb_diis_;
    if (use_plain_) {
        outfile->Printf("  REKS: plain solver (no GVB-DIIS/TRAH).\n");
    }
    if (use_gvb_diis_) {
        if (use_trah_) {
            if (reks_debug_ >= 1)
                outfile->Printf("  GVB-DIIS hybrid: TRAH warmup, switching to GVB-DIIS at iteration %d.\n",
                                options_.get_int("REKS_GVB_DIIS_START"));
            ctrl_state_.set_burn_in();
        } else {
            if (reks_debug_ >= 1)
                outfile->Printf("  GVB-DIIS: pure mode (no TRAH warmup).\n");
            ctrl_state_.set_burn_in();
        }
        reks::DiisConfig dcfg;
        dcfg.max_vectors       = options_.get_int("DIIS_MAX_VECS");
        dcfg.level_shift       = options_.get_double("REKS_GVB_LEVEL_SHIFT");
        dcfg.cond_angle_filter = options_.get_bool("REKS_DIIS_COND_ANGLE_FILTER");
        dcfg.angle_tol         = options_.get_double("REKS_DIIS_COND_ANGLE_TOL");
        dcfg.stale_delta       = options_.get_double("REKS_DIIS_COND_STALE_DELTA");
        dcfg.kappa_bypass      = options_.get_double("REKS_DIIS_COND_KAPPA_BYPASS");
        dcfg.svd_rcond         = options_.get_double("REKS_DIIS_COND_SVD_RCOND");
        dcfg.coeff_norm_max    = options_.get_double("REKS_DIIS_COND_COEFF_NORM_MAX");
        dcfg.cond_tikhonov     = options_.get_bool("REKS_DIIS_COND_TIKHONOV");
        dcfg.tikhonov_scale    = options_.get_double("REKS_DIIS_COND_TIKHONOV_SCALE");
        dcfg.mon_verdict       = options_.get_bool("REKS_GVB_ROBUST_VERDICT");
        dcfg.verdict_rho       = options_.get_double("REKS_DIIS_MON_VERDICT_RHO");
        dcfg.verdict_rewind_streak = options_.get_int("REKS_DIIS_MON_VERDICT_STREAK");
        dcfg.mon_grace         = options_.get_int("REKS_DIIS_MON_GRACE");
        dcfg.guard_latch_grace = options_.get_int("REKS_DIIS_GUARD_LATCH_GRACE");
        dcfg.mon_progress_eps  = options_.get_double("REKS_DIIS_MON_PROGRESS_EPS");
        dcfg.fon_branch_tol    = options_.get_double("REKS_DIIS_FON_BRANCH_TOL");
        dcfg.restart_budget    = options_.get_int("REKS_DIIS_RESTART_BUDGET");
        dcfg.mon_cycle         = options_.get_bool("REKS_DIIS_MON_CYCLE");
        dcfg.cycle_window      = options_.get_int("REKS_DIIS_MON_CYCLE_WINDOW");
        dcfg.cycle_cap_streak  = options_.get_int("REKS_DIIS_MON_CYCLE_CAP_STREAK");
        dcfg.orb_base_map_damp = options_.get_double("REKS_DIIS_ORB_BASE_MAP_DAMP");
        gvb_diis_ = reks::GVBDIISEngine(dcfg);
        gvb_diis_.reset();
        gvb_diis_start_ = options_.get_int("REKS_GVB_DIIS_START");
        diis_orb_base_map_damp_ = dcfg.orb_base_map_damp;
        diis_controller_.configure(dcfg);
        diis_controller_.bind(&cfm_adapter_, &orb_adapter_);
        gvb_d_conv_ = options_.get_double("D_CONVERGENCE");
        gvb_e_conv_ = options_.get_double("E_CONVERGENCE");
        gvb_scf_maxiter_ = options_.get_int("MAXITER");
        // The adjudication band is the quadratic-model energy of one Newton step at
        // the floored curvature, so it reads the floor through the step plane's owner
        // rather than re-reading DiisConfig::B_floor.
        const reks::DenominatorPolicy denom_policy(dcfg);
        outcome_guard_.configure(options_.get_double("E_CONVERGENCE"), dcfg.fon_branch_tol,
                                 denom_policy.floor(), dcfg.guard_latch_grace,
                                 dcfg.restart_budget, dcfg.mon_progress_eps);

        // ORBITAL (default, Ionova & Carter 1995; Sethio et al. 2024) vs CFM (Muller 1994).
        std::string diis_form = options_.get_str("REKS_DIIS_FORMULATION");
        diis_formulation_ = (diis_form == "ORBITAL") ? DIISFormulation::ORBITAL
                                                     : DIISFormulation::CFM;
        orbital_runtime_active_ = false;
        orbital_cap_fired_this_iter_ = false;
        n_fon_ref_.clear();
        m_fon_ref_.clear();
        if (diis_formulation_ == DIISFormulation::ORBITAL) {
            outfile->Printf("  GVB-DIIS formulation: ORBITAL (Ionova & Carter 1995; Sethio et al. 2024) "
                            "with limit-cycle re-anchored restart\n");
            orbital_diis_ = reks::OrbitalDIISEngine(dcfg);
            orbital_diis_.reset();
            orbital_diis_cum_kappa_.clear();
            Ca_ref_.reset();
        }

        if (std::getenv("REKS_DIIS_ADAPTER_SELFCHECK")) {
            const bool ok = reks::reks_diis_adapter_lockstep_selfcheck();
            outfile->Printf("  [DIIS-ADAPTER-SELFCHECK] lockstep contract: %s\n", ok ? "PASS" : "FAIL");
            if (!ok) throw PSIEXCEPTION("REKS DIIS adapter lockstep self-check FAILED");
            const bool bok = reks::reks_diis_core_bordered_selfcheck();
            outfile->Printf("  [DIIS-CORE-SELFCHECK] bordered solve contract: %s\n", bok ? "PASS" : "FAIL");
            if (!bok) throw PSIEXCEPTION("REKS DIIS core bordered-solve self-check FAILED");
        }
    }

    // Opt-in spatial-symmetry restriction: build the AO->SO projector once. TRAH rotates the
    // active block directly, bypassing the form_D projection, so it is rejected here.
    symmetrize_ = options_.get_bool("REKS_SYMMETRIZE");
    if (symmetrize_) {
        if (use_trah_)
            reks::report::input_error(
                "REKS_SYMMETRIZE is not supported with REKS_USE_TRAH. Use GVB-DIIS with "
                "REKS_DIIS_FORMULATION=CFM.", false);
        symmetrizer_ = std::make_unique<reks::OrbitalSymmetrizer>(basisset_, S_, options_, reks_debug_);
    }

    active_mo_indices_.resize(catalog_.data->n_active_orbitals);
    for (int i = 0; i < catalog_.data->n_active_orbitals; ++i)
        active_mo_indices_[i] = Ncore_ + i;

    reks::studio::allocate_reel(reel_, catalog_, nsopi_, nso_, n_extra);

    si_cassettes_.clear();

    // Source vectors are not read again, so move them in.
    sa_cassette_ = reks::studio::make_cassette(catalog_, std::move(sa_Ks),
                                          std::move(sa_weights),
                                          reks::studio::CassetteRole::SA,
                                          std::move(extra_microstates),
                                          std::move(extra_weights));

    // Per-config geminal weight dependencies (DiagDeps) and the unioned active
    // geminal set per FON generation.
    if (reks_debug_ >= 1) {
        const auto* gt = sa_cassette_.geminal_templates();
        auto print_geminal_set = [&](const std::vector<int>& gset, const auto* tpl) {
            outfile->Printf("{");
            for (size_t i = 0; i < gset.size(); ++i) {
                const int g = gset[i];
                outfile->Printf("g%d(%c,%c)%s", g, 'a' + tpl[g].orbitals[0],
                                'a' + tpl[g].orbitals[1], i + 1 < gset.size() ? ", " : "");
            }
            outfile->Printf("}");
        };
        outfile->Printf("  [POOL] SA pool: %zu configs -> FON dependency union\n",
                        sa_cassette_.K_indices.size());
        for (int K : sa_cassette_.K_indices) {
            const auto& d = sa_cassette_.diag_deps(K);
            const char* nm = sa_cassette_.si_config_name(K);
            outfile->Printf("  [POOL]   K=%-2d %-12s reads", K, nm ? nm : "?");
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const auto& reads = d.geminal_reads[gen];
                outfile->Printf(" %c={", reks::studio::generation_letter(gen));
                for (size_t j = 0; j < reads.size(); ++j)
                    outfile->Printf("%d%s", reads[j], j + 1 < reads.size() ? "," : "");
                outfile->Printf("}");
            }
            outfile->Printf("\n");
        }
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& act = sa_cassette_.geminals_active[gen];
            outfile->Printf("  [POOL]   => %c-FON (%zu) active = ",
                            reks::studio::generation_letter(gen), act.size());
            print_geminal_set(act, gt);
            outfile->Printf("\n");
        }
    }

    // m-FON seed: one value per active m-geminal of the SA cassette; count must match.
    if (!reks_initial_m_fons_.empty()) {
        int expected_m = static_cast<int>(sa_cassette_.geminals_active[1].size());
        if (static_cast<int>(reks_initial_m_fons_.size()) != expected_m) {
            reks::report::input_error(
                "REKS_INITIAL_M_FON: expected " + std::to_string(expected_m) +
                " values (active m-geminals of the SA pool), got " +
                std::to_string(reks_initial_m_fons_.size()) + ".");
        }
        set_m_fon_vector(reks_initial_m_fons_);
        outfile->Printf("  REKS: seeded m-FON from REKS_INITIAL_M_FON =");
        for (double v : reks_initial_m_fons_) outfile->Printf(" %.6f", v);
        outfile->Printf("\n");
    }

    si_cassettes_.reserve(si_lists.size());
    for (const auto& sl : si_lists) {
        std::vector<int> sl_copy(sl);
        si_cassettes_.push_back(
            reks::studio::make_cassette(catalog_, std::move(sl_copy), {},
                                        reks::studio::CassetteRole::SI));
    }

    call_sheet_ = reks::studio::build_call_sheet(sa_cassette_, si_cassettes_);

    // Active-only allocation: the compact per-L MO Fock (diagonal + active rows)
    // and the referenced base densities are allocated here for the si_sa_active
    // ceiling. Inactive entries stay null.
    reks::studio::allocate_active_matrices(reel_, call_sheet_, nsopi_);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [REKS_INIT] N=%d M=%d S=%d | "
                        "sa_Ks.size=%zu si_cassettes=%zu G=%d\n",
                        reks_N, reks_M, reks_S,
                        sa_cassette_.K_indices.size(), si_cassettes_.size(),
                        sa_cassette_.n_orbitals_per_geminal());
    }

    allocate_reks_matrices();
    if (reks_debug_ >= 1) print_memory_footprint("after allocate_reks_matrices");

    if (functional_->needs_xc()) {
        Vb_ = SharedMatrix(factory_->create_matrix("V beta"));
    }

    reks::report::print_studio_banner();
    reks::report::print_studio_setup(sa_cassette_, reks_S, Ncore_, active_mo_indices_);
    reks::report::print_pairing_schemes(sa_cassette_);
    reks::report::print_sa_pool(sa_cassette_);
    reks::report::print_si_pool(si_cassettes_, sa_cassette_);

    if (reks_debug_ >= 1) {
        outfile->Printf("    Run diagnostics\n");
        outfile->Printf("    ---------------\n");
        if (use_plain_) {
            outfile->Printf("      FON solver:          plain F_reks + FON Newton (no accelerator)\n");
        } else if (use_gvb_diis_ && !use_trah_) {
            outfile->Printf("      FON solver:          GVB-DIIS (no TRAH warmup)\n");
        } else if (use_gvb_diis_) {
            outfile->Printf("      FON solver:          TRAH warmup + GVB-DIIS\n");
        } else {
            outfile->Printf("      FON solver:          TRAH (combined orbital+FON)\n");
        }
        outfile->Printf("      Interpolation delta: %.4f\n", reks::delta_interp);
        outfile->Printf("      Initial FONs:       ");
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
            int g = sa_cassette_.geminals_active[0][u];
            double f0 = reel_.fon_state.layers[0][g].p;
            outfile->Printf("  unit %d: (%.6f, %.6f)", u, f0, 2.0 - f0);
        }
        outfile->Printf("\n");
        outfile->Printf("      Debug level:         %d\n", reks_debug_);
        outfile->Printf("      f_interp sanity:     f(0)=%.4f f(0.25)=%.4f f(0.5)=%.4f f(1)=%.4f\n",
                        reks::f_interp(0.0), reks::f_interp(0.25), reks::f_interp(0.5), reks::f_interp(1.0));
        outfile->Printf("\n");
    }

}

void REKS::allocate_reks_matrices() {
    int n_sa = n_sa_microstates();
    int n_base = (1 << sa_cassette_.n_active_orbitals());

    if (static_cast<int>(reel_.base_densities.size()) != n_base) {
        throw PSIEXCEPTION(
            "REKS aliasing: reel_.base_densities size " +
            std::to_string(reel_.base_densities.size()) +
            " != n_base " + std::to_string(n_base));
    }
    if (static_cast<int>(reel_.F_MO_arows_a_L.size()) < n_sa) {
        throw PSIEXCEPTION(
            "REKS aliasing: reel_.F_MO_arows_a_L size " +
            std::to_string(reel_.F_MO_arows_a_L.size()) +
            " < n_sa_microstates " + std::to_string(n_sa));
    }
}

void REKS::print_memory_footprint(const std::string& tag) const {
    auto mat_elems = [](const SharedMatrix& M) -> std::size_t {
        if (!M) return 0;
        std::size_t n = 0;
        for (int h = 0; h < M->nirrep(); ++h) {
            n += static_cast<std::size_t>(M->rowspi()[h]) *
                 static_cast<std::size_t>(M->colspi()[h]);
        }
        return n;
    };
    auto vec_elems = [&](const std::vector<SharedMatrix>& v) -> std::size_t {
        std::size_t n = 0;
        for (const auto& M : v) n += mat_elems(M);
        return n;
    };
    auto elems_to_mib = [](std::size_t n) -> double {
        return static_cast<double>(n) * 8.0 / 1048576.0;
    };

    const int nso = nsopi_[0];
    const int n_sa = n_sa_microstates();
    const int n_micro = sa_cassette_.n_total_microstates();  // per-L reel arrays are this long
    const int n_active = sa_cassette_.n_active_orbitals();
    const int n_base = (1 << sa_cassette_.n_active_orbitals());

    auto diag_elems = [](const std::vector<std::vector<double>>& v) -> std::size_t {
        std::size_t n = 0;
        for (const auto& d : v) n += d.size();
        return n;
    };
    const std::size_t e_F_AO_a = mat_elems(reel_.F_alpha_AO_buffer);
    const std::size_t e_F_AO_b = mat_elems(reel_.F_beta_AO_buffer);
    const std::size_t e_F_MO_a = vec_elems(reel_.F_MO_arows_a_L)
                               + diag_elems(reel_.F_MO_diag_a_L);
    const std::size_t e_F_MO_b = vec_elems(reel_.F_MO_arows_b_L)
                               + diag_elems(reel_.F_MO_diag_b_L);
    const std::size_t e_F_acc  = mat_elems(reel_.F_acc_AO) + mat_elems(reel_.F_acc_MO);
    const std::size_t e_Vxc_a  = vec_elems(reel_.Vxc_arows_a_L) + diag_elems(reel_.Vxc_diag_a_L)
                               + mat_elems(reel_.V_acc_xc_a);
    const std::size_t e_Vxc_b  = vec_elems(reel_.Vxc_arows_b_L) + diag_elems(reel_.Vxc_diag_b_L)
                               + mat_elems(reel_.V_acc_xc_b);
    const std::size_t e_Dbase  = vec_elems(reel_.base_densities);
    const std::size_t e_J_act  = vec_elems(reel_.J_act);
    const std::size_t e_K_act  = vec_elems(reel_.K_act);
    const std::size_t e_wK_act = vec_elems(reel_.wK_act);
    const std::size_t e_J_core = mat_elems(reel_.J_core);
    const std::size_t e_K_core = mat_elems(reel_.K_core);
    const std::size_t e_wK_core= mat_elems(reel_.wK_core);
    const std::size_t e_Freks  = mat_elems(reel_.F_reks);
    const std::size_t e_Jwork  = mat_elems(reel_.J_buffer);
    const std::size_t e_Twork  = mat_elems(reel_.temp_buffer);
    const std::size_t e_Ca     = mat_elems(Ca_);
    const std::size_t e_Cb     = mat_elems(Cb_);
    const std::size_t e_Da     = mat_elems(Da_);
    const std::size_t e_Db     = mat_elems(Db_);
    const std::size_t e_H      = mat_elems(H_);
    const std::size_t e_S      = mat_elems(S_);

    const std::size_t e_total =
        e_F_AO_a + e_F_AO_b + e_F_MO_a + e_F_MO_b + e_F_acc +
        e_Vxc_a  + e_Vxc_b  +
        e_Dbase  +
        e_J_act  + e_K_act  + e_wK_act +
        e_J_core + e_K_core + e_wK_core +
        e_Freks  + e_Jwork  + e_Twork  +
        e_Ca + e_Cb + e_Da + e_Db + e_H + e_S;

    outfile->Printf("\n  ==> REKS Memory Footprint (%s) <==\n\n", tag.c_str());
    outfile->Printf("    Dimensions: nso=%d  Ncore=%d  n_active=%d  n_sa=%d  n_micro=%d  n_base=%d\n",
                    nso, Ncore_, n_active, n_sa, n_micro, n_base);
    outfile->Printf("    %-22s  %6s  %20s  %12s\n", "Pool", "Count", "Dim", "MiB");
    outfile->Printf("    ---------------------------------------------------------------------\n");

    auto row_vec = [&](const char* name, const std::vector<SharedMatrix>& v, std::size_t e) {
        const int cnt = static_cast<int>(v.size());
        int r = 0, c = 0;
        for (const auto& M : v) { if (M) { r = M->rowspi()[0]; c = M->colspi()[0]; break; } }
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.2f\n", name, cnt, dim, elems_to_mib(e));
    };
    auto row_mat = [&](const char* name, const SharedMatrix& M, std::size_t e) {
        int r = M ? M->rowspi()[0] : 0;
        int c = M ? M->colspi()[0] : 0;
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.2f\n", name, M ? 1 : 0, dim, elems_to_mib(e));
    };

    row_mat("reel_.F_alpha_AO_buffer",  reel_.F_alpha_AO_buffer, e_F_AO_a);
    row_mat("reel_.F_beta_AO_buffer",   reel_.F_beta_AO_buffer,  e_F_AO_b);
    row_vec("F_MO_arows_a (MO)",     reel_.F_MO_arows_a_L, e_F_MO_a);
    row_vec("F_MO_arows_b (MO)",     reel_.F_MO_arows_b_L, e_F_MO_b);
    row_mat("reel_.F_acc_MO",        reel_.F_acc_MO,       e_F_acc);
    row_vec("Vxc_arows_a (MO)",   reel_.Vxc_arows_a_L, e_Vxc_a);
    row_vec("Vxc_arows_b (MO)",   reel_.Vxc_arows_b_L, e_Vxc_b);
    row_vec("reel_.base_densities",    reel_.base_densities, e_Dbase);
    row_vec("reel_.J_act",              reel_.J_act,  e_J_act);
    row_vec("reel_.K_act",              reel_.K_act,  e_K_act);
    row_vec("reel_.wK_act",             reel_.wK_act, e_wK_act);
    row_mat("reel_.J_core",             reel_.J_core,  e_J_core);
    row_mat("reel_.K_core",             reel_.K_core,  e_K_core);
    row_mat("reel_.wK_core",            reel_.wK_core, e_wK_core);
    row_mat("reel_.F_reks",             reel_.F_reks,  e_Freks);
    row_mat("reel_.J_buffer",             reel_.J_buffer,  e_Jwork);
    row_mat("reel_.temp_buffer",          reel_.temp_buffer, e_Twork);
    row_mat("Ca_",                 Ca_, e_Ca);
    row_mat("Cb_",                 Cb_, e_Cb);
    row_mat("Da_",                 Da_, e_Da);
    row_mat("Db_",                 Db_, e_Db);
    row_mat("H_",                  H_,  e_H);
    row_mat("S_",                  S_,  e_S);
    outfile->Printf("    ---------------------------------------------------------------------\n");
    outfile->Printf("    %-22s  %6s  %20s  %12.2f\n", "TOTAL", "", "", elems_to_mib(e_total));
    outfile->Printf("\n");
}

void REKS::build_base_densities() {
    timer_on("REKS: build_base_densities");
    ScopedStage _ss(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr,
                    "build_base_densities");
    reks::scf::build_base_densities(sa_cassette_, call_sheet_.sa_referenced_bitmask,
                                         reel_, Ncore_, active_mo_indices_, Ca_);
    timer_off("REKS: build_base_densities");
}

int REKS::base_idx(int L, bool alpha) const {
    return reks::studio::base_density_index(
        sa_cassette_.microstate(L), sa_cassette_.n_active_orbitals(), /*beta=*/!alpha);
}

void REKS::assemble_F_reks_MO() {
    const int nmo = Ca_->colspi()[0];
    // F_reks_MO is the MO-space coupling Fock (nmo x nmo); sized lazily here at
    // its first touch, since nmo is set only after form_Shalf.
    if (!reel_.F_reks_MO || reel_.F_reks_MO->coldim(0) != nmo) {
        reel_.F_reks_MO = std::make_shared<Matrix>("F_REKS_MO", nmo, nmo);
    }

    reks::scf::assemble_F_reks_MO(
        reel_, sa_cassette_,
        reel_.C_L, active_mo_indices_, Ncore_, nmo, reel_.F_reks_MO);
}

void REKS::compute_weighting_factors() {
    timer_on("REKS: compute_weighting_factors");
    ScopedStage _ss_cwf(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "compute_weighting_factors");
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Weighting Factors C_L ===\n");
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
            int g = sa_cassette_.geminals_active[0][u];
            double f0 = reel_.fon_state.layers[0][g].p;
            double f1 = 2.0 - f0;
            outfile->Printf("  unit %d: fon_p = %.6f, fon_q = %.6f, f = %.6f\n", u, f0, f1, reks::f_interp(f0 * f1));
        }
        outfile->Printf("  SA config weights:");
        for (int K : sa_cassette_.K_indices) {
            outfile->Printf(" w[%d]=%.4f", K, sa_cassette_.w_configs[K]);
        }
        outfile->Printf("\n");

        int n_micro = sa_cassette_.n_total_microstates();
        double sum = 0.0;
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf("  C_L[%d] = %12.8f\n", L, reel_.C_L[L]);
            sum += reel_.C_L[L];
        }
        outfile->Printf("  Sum C_L = %12.8f (should be ~1.0)\n", sum);
    }
    timer_off("REKS: compute_weighting_factors");
}

void REKS::fill_C_core_active() {
    const int nso = nsopi_[0];
    const int n_active = sa_cassette_.n_active_orbitals();
    const int n_p = Ncore_ + n_active;

    if (!C_core_active_buffer_ || C_core_active_buffer_->rowdim(0) != nso ||
        C_core_active_buffer_->coldim(0) != n_p) {
        C_core_active_buffer_ = std::make_shared<Matrix>("C subset (core+active)", nso, n_p);
    }
    double** Cp = Ca_->pointer(0);
    double** Csp = C_core_active_buffer_->pointer(0);
    for (int mu = 0; mu < nso; ++mu) {
        for (int i = 0; i < Ncore_; ++i) {
            Csp[mu][i] = Cp[mu][i];
        }
        for (int i = 0; i < n_active; ++i) {
            const int mo_idx = active_mo_indices_[i];
            Csp[mu][Ncore_ + i] = Cp[mu][mo_idx];
        }
    }
}

void REKS::build_sa_focks() {
    timer_on("REKS: build_sa_focks");
    ScopedStage _ss(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr,
                    "build_sa_focks");

    if (!C_occ_cache_) {
        throw PSIEXCEPTION(
            "build_sa_focks: C_occ_cache_ not populated; form_D() "
            "must run first");
    }
    fill_C_core_active();

    // Refresh microstate weights from the current FON before the XC build, so the
    // C_L the grid-direct accumulator folds into Sum_L C_L V_xc^L is the same C_L the
    // Fock build uses (FON is stable until form_C's combined_step).
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    {
        ScopedStage _ss_jk(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "jk_compute_sa");
        reks::scf::build_jk_cache(
            sa_cassette_, reel_, Ncore_, active_mo_indices_, Ca_, C_occ_cache_,
            *jk_, *functional_, J_, K_, wK_, G_);
    }

    // Closed-shell RV grid sweep, live only for its two disjoint consumers:
    //   pure-GGA (x_alpha < 0.01): form_F folds Va_ into G_ as the virt-virt XC;
    //   VV10: the nonlocal energy vv10_E_rv_ enters E_total.
    // A hybrid without VV10 reads neither, so the sweep is skipped.
    const bool rv_G_gga = functional_->is_gga() && functional_->x_alpha() < 0.01;
    const bool rv_xc_live = functional_->needs_xc() && rv_potential_ &&
        (rv_G_gga || functional_->needs_vv10());
    if (rv_xc_live) {
        timer_on("REKS: xc_compute (sa rv)");
        ScopedStage _ss_rv(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "xc_compute_sa_rv");
        rv_potential_->set_D({Da_});
        rv_potential_->compute_V({Va_});
        vv10_E_rv_ = functional_->needs_vv10()
                         ? rv_potential_->quadrature_values()["VV10"]
                         : 0.0;
        if (rv_G_gga) G_->add(Va_);
        timer_off("REKS: xc_compute (sa rv)");
    } else {
        vv10_E_rv_ = 0.0;
    }

    // Snapshot the Fock-basis Ca once per SCF iter, before build_microstate_xc, so
    // the kernel's chi tensor and the AO->MO transform share one MO basis.
    if (!reel_.Ca_fock_transform ||
        reel_.Ca_fock_transform->rowspi() != Ca_->rowspi() ||
        reel_.Ca_fock_transform->colspi() != Ca_->colspi()) {
        reel_.Ca_fock_transform = Ca_->clone();
    } else {
        reel_.Ca_fock_transform->copy(Ca_);
    }

    // need_diag gates the per-L V_xc MO diagonal and its costly full-MO projection;
    // only GVB-DIIS needs it, the default path reads only the active rows.
    {
        ScopedStage _ss_uv(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "xc_compute_sa_uv");
        reks::scf::build_microstate_xc(
            reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_,
            uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, reel_.C_L,
            /*need_diag=*/use_gvb_diis_);
    }

    // Python finalize print "Electrons on quadrature grid" reads RV's
    // V_potential()->quadrature_values(); mirror the UV sweep's C_L-weighted
    // density integral there each iteration, so it holds converged values
    // even when the RV grid sweep above is skipped.
    if (functional_->needs_xc() && uv_potential_ && rv_potential_) {
        const auto& uvq = uv_potential_->quadrature_values();
        const auto it = uvq.find("RHO_A");
        if (it != uvq.end()) {
            auto& rvq = rv_potential_->quadrature_values();
            rvq["RHO_A"] = it->second;
            rvq["RHO_B"] = uvq.at("RHO_B");
        }
    }

    reks::scf::build_sa_focks_MO(
        reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_, *jk_, H_);

    timer_off("REKS: build_sa_focks");
}

void REKS::compute_si() {
    if (si_computed_) return;
    timer_on("REKS: compute_si");
    // build_sa_focks snapshots reel_.Ca_fock_transform before form_D projects Ca_, so the
    // snapshot lags by one projection; refresh it to the final projected Ca_.
    if (symmetrize_ && symmetrizer_ && symmetrizer_->active() && reel_.Ca_fock_transform)
        reel_.Ca_fock_transform->copy(Ca_);
    // SCF is finished here; flush the SCF [TIME] summary once.
    if (reks_debug_ >= 1 && !scf_summary_printed_) {
        log_scf_summary_();
        scf_summary_printed_ = true;
        post_scf_times_.clear();
        post_scf_start_time_ = std::chrono::steady_clock::now();
    }
    ScopedStage _ss_csi(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "compute_si");

    si_results_.assign(si_cassettes_.size(), reks::SIResult{});
    const bool needs_xc = functional_->needs_xc();

    // SCF form_D built only the SA-referenced patterns; build the SI-only patterns
    // here from the live Ca_. Ca_ is unchanged since the converged form_D, so these
    // gap densities are bit-identical to a per-iteration form_D build.
    if (!call_sheet_.si_only_bitmask.empty()) {
        reks::scf::build_base_densities(sa_cassette_, call_sheet_.si_only_bitmask,
                                        reel_, Ncore_, active_mo_indices_, Ca_);
    }

    // SCF built the per-L Fock cache only for the SA cassette's L set; each SI
    // cassette's Hamiltonian reads L's outside it. Fill those once, reusing the
    // still-valid SCF JK cache and the SCF-snapshot Ca in Ca_fock_transform.
    // Stage label covers the gap-L grid sweep plus its AO->MO Fock transform
    // (the latter is ms-scale next to the grid).
    {
        ScopedStage _ss_xsi(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "xc_compute_si");
        reks::scf::fill_missing_si_focks(
            reel_, sa_cassette_, si_cassettes_, Ncore_, *functional_,
            uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, *jk_, H_);
    }

    // E_L for the SI L's, from the cached SA Fock scalars. E_L[L] is FON-independent
    // and L-keyed, so filling it per real cassette is dedup-safe (a shared L gets the
    // same value from any cassette). Driven by the real cassettes, never the union
    // cassette, whose cross-cassette pairs reference microstates with no per-L Fock.
    for (const reks::studio::Cassette& cassette : si_cassettes_) {
        reks::scf::build_si_microstate_focks(
            reel_, cassette, sa_cassette_,
            H_, nuclearrep_, needs_xc, reel_.E_L);
    }

    // One global SI FON: the union of all SI cassettes' configs forms a single SI
    // cassette (the diabatic-basis authority), relaxed once so every real cassette
    // assembles its H / overlap / 1-RDM from the same FON. Order-invariant because
    // primary-K is the global min config (find_primary_K), independent of how the
    // pool is partitioned. The relaxation reads only diagonal E_L scalars, all
    // allocated, so the union's cross-cassette phantom microstates are never read.
    {
        std::vector<int> union_K;
        for (const reks::studio::Cassette& cassette : si_cassettes_)
            union_K.insert(union_K.end(),
                           cassette.K_indices.begin(), cassette.K_indices.end());
        std::sort(union_K.begin(), union_K.end());
        union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());

        reks::studio::Cassette union_cassette = reks::studio::make_cassette(
            catalog_, std::move(union_K), {}, reks::studio::CassetteRole::SI);

        // Seed from the SA-converged FON, relax once, write the single global
        // FON back. fon_relax moves only the SI-only geminals; the SA geminals
        // keep their SA-converged value.
        timer_on("REKS: fon_relax");
        ScopedStage _ss_fr(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "fon_relax");
        auto post = reks::fon_relax::optimize(
            union_cassette, sa_cassette_, reel_.fon_state, reel_.E_L, symmetrize_, reks_debug_);
        reel_.fon_state.layers = std::move(post.layers);
        timer_off("REKS: fon_relax");
    }

    // FON-independent element pool, built once over the cassette union. The
    // active-orbital ERI tiles depend only on the converged orbitals, so they
    // are shared across all SI cassettes.
    reks::ActiveEriTiles active_eri_pool;
    if (!call_sheet_.eri_pairs.empty())
        active_eri_pool = compute_active_mo_eri(active_mo_indices_, call_sheet_.eri_pairs);

    // SI H/S built from SCF-catalog coupling tables via cassette.pairs()/fon_pool().
    for (size_t k = 0; k < si_cassettes_.size(); ++k) {
        const reks::studio::Cassette& cassette = si_cassettes_[k];

        std::vector<double> H_si, S_si;
        int n_out = 0, n_overlap = 0;
        {
            timer_on("REKS: compute_SI_energies");
            ScopedStage _ss_cse(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "compute_SI_energies");
            reks::si::build_hamiltonian(
                reel_, cassette, reel_.E_L,
                reel_.lagrangians, functional_->x_alpha(), H_si, n_out,
                &reel_.F_MO_arows_a_L, &reel_.F_MO_arows_b_L,
                &active_mo_indices_, &active_eri_pool);
            reks::si::build_overlap(
                reel_, cassette, S_si, n_overlap);
            si_results_[k] = reks::si::diagonalize(
                cassette, std::move(H_si), std::move(S_si), n_out);
            timer_off("REKS: compute_SI_energies");
        }
    }

    if (!si_results_.empty()) si_result_ = si_results_[0];
    si_computed_ = true;
    timer_off("REKS: compute_si");
    _ss_csi.release();
    if (reks_debug_ >= 1) log_post_scf_summary_("compute_si");
}

// Pair-driven active-space (ij|kl) MO ERI build. For each canonical pair (k<=l)
// in rank1_pairs only:
//   k == l : 1 density (c_k)
//   k <  l : 2 densities, u_+ = (c_k+c_l)/sqrt(2) and u_- = (c_l-c_k)/sqrt(2)
// D_kl_sym contraction gives (J(u_+) - J(u_-))/2.
reks::ActiveEriTiles REKS::compute_active_mo_eri(
    const std::vector<int>& active_mo_indices,
    const std::vector<std::pair<int,int>>& rank1_pairs) {
    const int N = static_cast<int>(active_mo_indices.size());
    if (N == 0 || rank1_pairs.empty()) {
        return reks::ActiveEriTiles(N, {});
    }

    // Validate canonical sorted unique input (codegen invariant).
    for (size_t p = 0; p < rank1_pairs.size(); ++p) {
        const auto& kv = rank1_pairs[p];
        if (kv.first < 0 || kv.second < kv.first || kv.second >= N) {
            throw PSIEXCEPTION(
                "compute_active_mo_eri: pair (" + std::to_string(kv.first) + "," +
                std::to_string(kv.second) + ") out of range for N=" + std::to_string(N));
        }
        if (p > 0 && !(rank1_pairs[p - 1] < kv)) {
            throw PSIEXCEPTION(
                "compute_active_mo_eri: pairs must be canonical (k<=l) and "
                "lexicographically strictly sorted; got duplicate or unsorted entry");
        }
    }

    timer_on("REKS: compute_active_mo_eri");
    reks::ActiveEriTiles result(N, rank1_pairs);

    const int nso = Ca_->rowspi()[0];

    // Phase consistency: same MOs that built F_MO and Lagrangians.
    auto C_source = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    auto C_active = std::make_shared<Matrix>("C_active", nso, N);
    for (int i = 0; i < N; ++i) {
        const int mo = active_mo_indices[i];
        for (int mu = 0; mu < nso; ++mu) {
            C_active->set(mu, i, C_source->get(mu, mo));
        }
    }
    double** Ca = C_active->pointer();

    // Build only the requested rank-1 densities. For off-diagonal pair we need
    // both u_+ and u_-; record their index in slot_meta to recover R+/R- post-J.
    enum SlotKind { Diag, Plus, Minus };
    struct SlotMeta { SlotKind kind; int k, l; };

    std::vector<SharedMatrix> col_alpha;
    col_alpha.reserve(rank1_pairs.size() * 2);
    std::vector<SlotMeta> slot_meta;
    slot_meta.reserve(rank1_pairs.size() * 2);

    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    for (const auto& kv : rank1_pairs) {
        const int k = kv.first;
        const int l = kv.second;
        if (k == l) {
            auto col = std::make_shared<Matrix>("u_diag", nso, 1);
            double* up = col->pointer()[0];
            for (int mu = 0; mu < nso; ++mu) up[mu] = Ca[mu][k];
            col_alpha.push_back(col);
            slot_meta.push_back({Diag, k, l});
        } else {
            auto cp = std::make_shared<Matrix>("u_plus",  nso, 1);
            auto cm = std::make_shared<Matrix>("u_minus", nso, 1);
            double* p_plus  = cp->pointer()[0];
            double* p_minus = cm->pointer()[0];
            for (int mu = 0; mu < nso; ++mu) {
                p_plus [mu] = inv_sqrt2 * (Ca[mu][k] + Ca[mu][l]);
                p_minus[mu] = inv_sqrt2 * (Ca[mu][l] - Ca[mu][k]);
            }
            col_alpha.push_back(cp);
            slot_meta.push_back({Plus,  k, l});
            col_alpha.push_back(cm);
            slot_meta.push_back({Minus, k, l});
        }
    }

    // Push to C_left only -> JK runs lr_symmetric_=true.
    bool prev_do_K = functional_->is_x_hybrid() || functional_->is_x_lrc();

    auto& C_left  = jk_->C_left();
    auto& C_right = jk_->C_right();
    C_left.clear();
    C_right.clear();
    for (const auto& cm : col_alpha) C_left.push_back(cm);

    jk_->set_do_J(true);
    jk_->set_do_K(false);
    {
        timer_on("REKS: jk_compute (active_eri)");
        ScopedStage _ss_jk(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "jk_compute_active_eri");
        jk_->compute();
        timer_off("REKS: jk_compute (active_eri)");
    }

    const std::vector<SharedMatrix>& Jvec = jk_->J();

    auto Tmp = std::make_shared<Matrix>("Tmp", nso, N);
    auto Tij = std::make_shared<Matrix>("Tij", N,   N);

    auto compute_T_alpha = [&](size_t alpha, double** Rij) {
        Tmp->gemm(false, false, 1.0, Jvec[alpha], C_active, 0.0);
        Tij->gemm(true,  false, 1.0, C_active,    Tmp,      0.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                Rij[i][j] = Tij->get(i, j);
    };

    auto Rplus_buf  = std::make_shared<Matrix>("Rij+", N, N);
    auto Rminus_buf = std::make_shared<Matrix>("Rij-", N, N);
    double** Rp = Rplus_buf->pointer();
    double** Rm = Rminus_buf->pointer();

    // slot_meta order: each off-diag pair emits Plus then Minus contiguously.
    for (size_t alpha = 0; alpha < slot_meta.size(); ++alpha) {
        const SlotMeta& sm = slot_meta[alpha];
        if (sm.kind == Diag) {
            compute_T_alpha(alpha, Rp);
            double* tile = result.tile_data(sm.k, sm.l);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    tile[static_cast<size_t>(i) * N + j] = Rp[i][j];
        } else if (sm.kind == Plus) {
            compute_T_alpha(alpha, Rp);
            // Defer write until paired Minus is available (next slot).
        } else {  // Minus
            compute_T_alpha(alpha, Rm);
            double* tile = result.tile_data(sm.k, sm.l);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    tile[static_cast<size_t>(i) * N + j] = 0.5 * (Rp[i][j] - Rm[i][j]);
        }
    }

    C_left.clear();
    C_right.clear();
    jk_->set_do_K(prev_do_K);
    timer_off("REKS: compute_active_mo_eri");

    return result;
}

GvbPairEris REKS::compute_pair_eris() {
    ScopedStage _ss_cpe(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "compute_pair_eris");
    timer_on("REKS: compute_pair_eris");
    const int n_act = static_cast<int>(active_mo_indices_.size());
    const int M = Ncore_ + n_act;
    const int nso = Ca_->rowspi()[0];

    auto C_source = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;

    // Persistent scratch (run-constant shapes), refilled from Ca each iteration.
    if (!reel_.pair_eri_C_ext)
        reel_.pair_eri_C_ext = std::make_shared<Matrix>("pair_eri C_ext", nso, M);
    if (!reel_.pair_eri_T)
        reel_.pair_eri_T = std::make_shared<Matrix>("pair_eri T", nso, M);

    // C_ext = [core columns | active columns], the targets we contract against.
    // J(D_k) contracted with column q gives (qq|kk); K(D_k) gives (qk|qk).
    SharedMatrix C_ext = reel_.pair_eri_C_ext;
    double** Cext_p = C_ext->pointer();
    double** Csrc_p = C_source->pointer();
    for (int c = 0; c < Ncore_; ++c)
        for (int mu = 0; mu < nso; ++mu) Cext_p[mu][c] = Csrc_p[mu][c];
    for (int k = 0; k < n_act; ++k) {
        const int mo = active_mo_indices_[k];
        for (int mu = 0; mu < nso; ++mu) Cext_p[mu][Ncore_ + k] = Csrc_p[mu][mo];
    }

    // Reuse the per-active J(c_k c_k^T)/K(c_k c_k^T) cached by build_jk_cache this same
    // SCF iteration (form_G runs before form_F; Ca unchanged until form_C) -- bitwise
    // identical to a fresh PK build of the same densities, so no second jk_->compute().
    if (reel_.K_act.empty() || static_cast<int>(reel_.J_act.size()) != n_act)
        throw PSIEXCEPTION(
            "compute_pair_eris: active J/K cache absent. GVB-DIIS needs exact exchange; "
            "build_jk_cache caches K_act only for hybrid/HF functionals. Pure-DFT REKS + "
            "GVB-DIIS is not supported.");
    const std::vector<SharedMatrix>& Jvec = reel_.J_act;
    const std::vector<SharedMatrix>& Kvec = reel_.K_act;

    GvbPairEris pe;
    pe.Ncore = Ncore_;
    pe.n_act = n_act;
    pe.J_aa.assign(static_cast<size_t>(n_act) * n_act, 0.0);
    pe.K_aa.assign(static_cast<size_t>(n_act) * n_act, 0.0);
    pe.J_ca.assign(static_cast<size_t>(Ncore_) * n_act, 0.0);
    pe.K_ca.assign(static_cast<size_t>(Ncore_) * n_act, 0.0);

    // Per active density k: T = J_k C_ext (one DGEMM), then val[q] = c_q . T[:,q]
    // = c_q^T J_k c_q = (qq|kk). Same for K_k -> (qk|qk). O(n_act*M*N^2).
    double** Tp = reel_.pair_eri_T->pointer();
    for (int k = 0; k < n_act; ++k) {
        for (int chan = 0; chan < 2; ++chan) {
            SharedMatrix Mat = (chan == 0) ? Jvec[k] : Kvec[k];
            double* aa_out = (chan == 0) ? pe.J_aa.data() : pe.K_aa.data();
            double* ca_out = (chan == 0) ? pe.J_ca.data() : pe.K_ca.data();

            C_DGEMM('N', 'N', nso, M, nso, 1.0, Mat->pointer()[0], nso,
                    Cext_p[0], M, 0.0, Tp[0], M);

            // val[q] = c_q . T[:,q] (column dot, stride M over the nso rows).
            for (int q = 0; q < M; ++q) {
                double val = C_DDOT(nso, &Cext_p[0][q], M, &Tp[0][q], M);
                if (q < Ncore_)
                    ca_out[q * n_act + k] = val;            // (cc|kk) / (ck|ck)
                else
                    aa_out[(q - Ncore_) * n_act + k] = val;  // (a_i a_i|kk) / (a_i k|a_i k)
            }
        }
    }

    timer_off("REKS: compute_pair_eris");
    return pe;
}

void REKS::compute_gamma_vectors(const GvbPairEris& pe, std::vector<double>& gamma_aa,
                                 std::vector<double>& gamma_ca) const {
    const int n_act = static_cast<int>(active_mo_indices_.size());

    // loc < Ncore -> core (1,1); else active occupations.
    auto get_occ = [&](int L, int loc) -> std::pair<int, int> {
        if (loc < Ncore_) return {1, 1};
        int act = loc - Ncore_;
        return {sa_cassette_.microstate(L).alpha[act], sa_cassette_.microstate(L).beta[act]};
    };

    // SA-weighted orbital-pair coupling gamma_ij, summed over microstates with
    // weight C_L. Per L, with f_p = na_p + nb_p the occupation of orbital p:
    //   a_pq = 0.5 f_p f_q,  a_pp = 0.5 f_p (f_p - 1)
    //   b_pq = -0.5 (na_p na_q + nb_p nb_q)
    //   b_pp = -0.5 (na_p (na_p - 1) + nb_p (nb_p - 1))
    // gamma_ij = 2(a_ii + a_jj - 2 a_ij) K_ij + (b_ii + b_jj - 2 b_ij)(J_ij + K_ij),
    // every a/b coefficient SA-averaged as sum_L C_L (.).
    auto compute_gamma = [&](int i_loc, int j_loc, double J_ij, double K_ij) -> double {
        double a_ii = 0, a_jj = 0, a_ij = 0;
        double b_ii = 0, b_jj = 0, b_ij = 0;

        for (int L : sa_cassette_.microstates()) {
            double CL = reel_.C_L[L];
            if (std::abs(CL) < 1e-14) continue;

            auto [na_i, nb_i] = get_occ(L, i_loc);
            auto [na_j, nb_j] = get_occ(L, j_loc);
            double fi = na_i + nb_i;
            double fj = na_j + nb_j;

            a_ij += CL * 0.5 * fi * fj;
            a_ii += CL * 0.5 * fi * (fi - 1);
            a_jj += CL * 0.5 * fj * (fj - 1);
            b_ij += CL * (-0.5) * (na_i * na_j + nb_i * nb_j);
            b_ii += CL * (-0.5) * (na_i * (na_i - 1) + nb_i * (nb_i - 1));
            b_jj += CL * (-0.5) * (na_j * (na_j - 1) + nb_j * (nb_j - 1));
        }

        return 2.0 * (a_ii + a_jj - 2.0 * a_ij) * K_ij + (b_ii + b_jj - 2.0 * b_ij) * (J_ij + K_ij);
    };

    int n_rot_aa = n_act * (n_act - 1) / 2;
    gamma_aa.resize(n_rot_aa);
    {
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                gamma_aa[idx++] = compute_gamma(Ncore_ + i, Ncore_ + j,
                                                pe.J_aa[i * n_act + j], pe.K_aa[i * n_act + j]);
            }
        }
    }

    gamma_ca.resize(Ncore_ * n_act);
    for (int c = 0; c < Ncore_; ++c) {
        for (int k = 0; k < n_act; ++k) {
            gamma_ca[c * n_act + k] = compute_gamma(c, Ncore_ + k,
                                                    pe.J_ca[c * n_act + k], pe.K_ca[c * n_act + k]);
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("  [GVB-DIIS] iter=%d gamma_aa (%d pairs):", iteration_, n_rot_aa);
        for (int i = 0; i < n_rot_aa; ++i) outfile->Printf(" %.6f", gamma_aa[i]);
        outfile->Printf("\n");
        if (Ncore_ > 0) {
            outfile->Printf("  [GVB-DIIS] iter=%d gamma_ca (%d pairs): min=%.6f max=%.6f\n", iteration_, Ncore_ * n_act,
                            *std::min_element(gamma_ca.begin(), gamma_ca.end()),
                            *std::max_element(gamma_ca.begin(), gamma_ca.end()));
        }
    }
}

void REKS::compute_sa_energies() {
    timer_on("REKS: compute_sa_energies");
    ScopedStage _ss_csae(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "compute_sa_energies");
    // E_L = tr(Da H) + tr(Db H) + 1/2 [tr(Da Fa) + tr(Db Fb) - E_1e] + E_nuc
    //       + (E_xc - 1/2 tr(D V_xc))   (DFT correction)

    double E_nuc = nuclearrep_;
    bool needs_xc = functional_->needs_xc();
    double alpha = functional_->x_alpha();

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  Microstate energy computation:\n");
        outfile->Printf("  E_nuc = %.10f, needs_xc = %d, alpha = %.4f\n", E_nuc, needs_xc, alpha);
    }

    // Per-microstate energy over the SA cassette's active list (global L). base
    // densities, E_Fa_L/E_Fb_L, reel_.E_L and the XC scalars are all global-L indexed.
    const bool apply_xc = needs_xc && uv_potential_;
    for (int L : sa_cassette_.microstates()) {
        const int alpha_idx = base_idx(L, /*alpha=*/true);
        const int beta_idx  = base_idx(L, /*alpha=*/false);
        const auto e = reks::scf::microstate_energy(
            reel_, L, alpha_idx, beta_idx, H_, E_nuc, apply_xc);
        reel_.E_L[L] = e.total;

        if (apply_xc && reks_debug_ >= 2) {
            const double tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
            outfile->Printf("  L=%d: E_1e=%.10f, E_2e=%.10f, E_nuc=%.10f\n", L, e.E_1e, e.E_2e, E_nuc);
            outfile->Printf("        E_L(before XC)=%.10f\n", e.E_1e + e.E_2e + E_nuc);
            outfile->Printf("        E_xc=%.10f, tr(D*Vxc)=%.10f, 0.5*tr=%.10f\n", reel_.E_xc_L[L], tr_D_Vxc,
                            0.5 * tr_D_Vxc);
            outfile->Printf("        xc_correction=%.10f\n", e.xc_correction);
            outfile->Printf("        E_L(after XC)=%.10f\n", reel_.E_L[L]);
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("  Microstate energies:");
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" E[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
        }
        outfile->Printf("\n");
        outfile->Printf("  Microstate weights: ");
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" C[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
        }
        outfile->Printf("\n");
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" E[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
        }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" C[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
        }
        outfile->Printf("\n");
        // FON pairs (fon_p, fon_q) per generation: n (PPS), m (OSS), u (DOSS), ...
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t p = 0; p < gem.size(); ++p) {
                const auto& fon = reel_.fon_state.layers[gen][gem[p]];
                outfile->Printf(" %c-FON%zu=(%.8f, %.8f)", letter, p, fon.p, fon.q);
            }
        }
        outfile->Printf("\n");
    }
    timer_off("REKS: compute_sa_energies");
}

// GVB-DIIS FON relaxation. First entry: multi-start NR over {(1,...,1), CI-init},
// keep the lowest-E_SA interior candidate (boundary basins rejected). Thereafter:
// per-generation joint NR from the current FON snapshot.
void REKS::gvb_fon_step() {
    timer_on("REKS: gvb_fon_step");
    ScopedStage _ss_gfs(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "gvb_fon_step");

    // Skip if SA microstate energies not yet computed. A computed microstate
    // energy carries E_nuc, so a near-zero first-active-microstate energy means
    // compute_sa_energies has not run yet.
    const auto& sa_micro = sa_cassette_.microstates();
    if (sa_micro.empty() ||
        std::abs(reel_.E_L[sa_micro.front()]) < reks::constants::ENERGY_THRESHOLD) {
        timer_off("REKS: gvb_fon_step");
        return;
    }

    int P = static_cast<int>(sa_cassette_.geminals_active[0].size());
    auto fon_before = n_fon_vector();

    if (!gvb_fon_initialized_) {
        // Pre-NR fgap inv-swap: if eps[mo_q] < eps[mo_p] for any pair, swap
        // bonding/antibonding columns in Ca_ (READ guess across state boundary).
        bool any_swap = false;
        if (epsilon_a_) {
            double* eps = epsilon_a_->pointer(0);
            for (int p = 0; p < P; ++p) {
                int g = sa_cassette_.geminals_active[0][p];
                const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
                int i_idx = active_mo_indices_[orbs[0]];
                int j_idx = active_mo_indices_[orbs[1]];
                double gap = eps[j_idx] - eps[i_idx];
                if (gap < 0.0) {
                    if (reks_debug_ >= 1) {
                        outfile->Printf(
                            "  [GVB-FON] iter=%d INV-SWAP pair %d (fgap=%+.6f -> swap MO %d <-> %d)\n",
                            iteration_, p, gap, i_idx, j_idx);
                    }
                    for (int row = 0; row < nso_; ++row) {
                        double tmp = Ca_->get(row, i_idx);
                        Ca_->set(row, i_idx, Ca_->get(row, j_idx));
                        Ca_->set(row, j_idx, tmp);
                    }
                    double e_tmp = eps[i_idx];
                    eps[i_idx] = eps[j_idx];
                    eps[j_idx] = e_tmp;
                    gvb_diis_had_swaps_ = true;
                    any_swap = true;
                }
            }
        }

        // SA pool with no active n-geminals (OSS-only, extra-determinant-only,
        // DOSS_SPS-only): no n-FON to seed. A zero-dimension FONMicroSolver would
        // call LAPACK DSYEV with N=0.
        if (P == 0) {
            gvb_fon_initialized_ = true;
            compute_weighting_factors();
            timer_off("REKS: gvb_fon_step");
            return;
        }

        // Boundary basins are typically wrong-character traps before the
        // orbitals adapt, so the candidate scan below keeps the interior minimum.
        auto snap_init = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state);
        auto obj_init  = reks::build_geminal_objective(0, sa_cassette_,
                                                       snap_init, reel_.E_L);
        reks::FONMicroSolver init_solver(P);
        reks::MicroSolverConfig init_cfg;
        init_cfg.max_nr_iter = 20;
        init_cfg.max_ls_iter = 20;
        init_cfg.convergence_tol = 1e-12;
        init_cfg.lower_bound = 1e-8;
        init_cfg.upper_bound = 2.0 - 1e-8;
        init_cfg.min_eigenvalue = 1e-8;
        init_cfg.two_pass_ls = true;
        init_cfg.debug_level = 0;

        std::vector<std::vector<double>> starts;
        starts.push_back(std::vector<double>(P, 1.0));
        auto fon_ci = reks::fon_init_from_ci(sa_cassette_, reel_.E_L, 0, iteration_);
        if (static_cast<int>(fon_ci.size()) == P) {
            bool different = false;
            for (int p = 0; p < P; ++p)
                if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
            if (different) starts.push_back(fon_ci);
        }

        constexpr double bnd_skin = 0.05;
        auto is_boundary = [&](const std::vector<double>& f) {
            for (int p = 0; p < P; ++p) {
                double d = std::min(f[p], 2.0 - f[p]);
                if (d <= bnd_skin) return true;
            }
            return false;
        };

        std::vector<double> best_interior_fon;
        double best_interior_E = std::numeric_limits<double>::infinity();
        std::vector<double> best_any_fon = starts[0];
        double best_any_E = std::numeric_limits<double>::infinity();
        int best_idx_any = -1, best_idx_int = -1;
        for (size_t s = 0; s < starts.size(); ++s) {
            auto res = init_solver.solve(obj_init, starts[s], init_cfg);
            double E_try = obj_init.energy(res.fon);
            bool boundary = is_boundary(res.fon);
            if (reks_debug_ >= 1) {
                outfile->Printf("  [GVB-FON] iter=%d multi-start %zu: start=(", iteration_, s);
                for (int p = 0; p < P; ++p)
                    outfile->Printf("%.4f%s", starts[s][p], p + 1 < P ? "," : "");
                outfile->Printf(") -> FON=(");
                for (int p = 0; p < P; ++p)
                    outfile->Printf("%.6f%s", res.fon[p], p + 1 < P ? "," : "");
                outfile->Printf(") E=%.10f%s\n", E_try, boundary ? " [boundary]" : "");
            }
            if (E_try < best_any_E) {
                best_any_E = E_try;
                best_any_fon = res.fon;
                best_idx_any = static_cast<int>(s);
            }
            if (!boundary && E_try < best_interior_E) {
                best_interior_E = E_try;
                best_interior_fon = res.fon;
                best_idx_int = static_cast<int>(s);
            }
        }
        std::vector<double> best_fon = best_interior_fon.empty() ? best_any_fon : best_interior_fon;
        double best_E = best_interior_fon.empty() ? best_any_E : best_interior_E;
        int best_idx = best_interior_fon.empty() ? best_idx_any : best_idx_int;
        if (reks_debug_ >= 1 && starts.size() > 1) {
            outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                            iteration_, best_idx, best_E,
                            best_interior_fon.empty() ? "no interior found, using best E" : "interior preferred");
        }

        set_n_fon_vector(best_fon);
        gvb_fon_initialized_ = true;
        if (reks_debug_ >= 1) {
            outfile->Printf("  [GVB-FON] iter=%d init: FON=(", iteration_);
            for (int p = 0; p < P; ++p)
                outfile->Printf("%.6f%s", best_fon[p], p + 1 < P ? "," : "");
            outfile->Printf(")%s\n", any_swap ? " (after fgap inv-swap)" : "");
        }
        compute_weighting_factors();
        timer_off("REKS: gvb_fon_step");
        return;
    }

    const int n_gen = sa_cassette_.n_generations();
    constexpr double fon_bnd_margin = 1e-8;
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 1e-8.
    auto fon_lower = [&](int gen) {
        return reks_fon_lower_[gen] >= 0.0 ? reks_fon_lower_[gen] : 1e-8;
    };

    // gen-0 (n) relaxed FON.
    std::vector<double> gen0_after = fon_before;

    // Per-generation joint multidim Newton-Raphson over each generation's active
    // geminals. One generic solve per generation (n=0, m=1, u=2, ...): the joint
    // Hessian carries the within-generation off-diagonal FON-FON coupling
    // (compute_mixed_weight_derivs[gen]). Generations are independent (the FON-FON
    // Hessian is block-diagonal across generations), so the loop order is irrelevant;
    // each solve holds the other generations fixed at their current snapshot value.
    for (int gen = 0; gen < n_gen; ++gen) {
        const auto& gem = sa_cassette_.geminals_active_gen(gen);
        const int Pg = static_cast<int>(gem.size());
        if (Pg == 0) continue;  // no active geminals: skip the zero-dim DSYEV.

        const double lo = fon_lower(gen);
        std::vector<double> x0 = fon_vector(gen);

        auto snap = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state);
        auto obj  = reks::build_geminal_objective(gen, sa_cassette_, snap, reel_.E_L);

        reks::FONMicroSolver solver(Pg);
        reks::MicroSolverConfig cfg;
        cfg.max_nr_iter = 20;
        cfg.max_ls_iter = 20;
        cfg.convergence_tol = 1e-12;
        cfg.lower_bound = lo;
        cfg.upper_bound = 2.0 - 1e-8;
        cfg.min_eigenvalue = 1e-8;
        cfg.two_pass_ls = true;
        cfg.debug_level = (reks_debug_ >= 2) ? reks_debug_ : 0;

        auto res = solver.solve(obj, x0, cfg);

        // Snap to the boundary only on a fresh crossing.
        for (int k = 0; k < Pg; ++k) {
            if (res.fon[k] >= 2.0 - fon_bnd_margin && x0[k] < 2.0 - fon_bnd_margin)
                res.fon[k] = 2.0 - fon_bnd_margin;
            if (res.fon[k] <= lo && x0[k] > lo)
                res.fon[k] = lo;
        }

        set_fon_vector(gen, res.fon);
        if (gen == 0) gen0_after = res.fon;

        if (reks_debug_ >= 1) {
            const char letter = reks::studio::generation_letter(gen);
            outfile->Printf("  [GVB-FON] iter=%d %c-NR_iters=%d %c-FON=(",
                            iteration_, letter, res.nr_iterations, letter);
            for (int k = 0; k < Pg; ++k)
                outfile->Printf("%.8f%s", res.fon[k], k + 1 < Pg ? ", " : "");
            outfile->Printf(") %c-prev=(", letter);
            for (int k = 0; k < Pg; ++k)
                outfile->Printf("%.8f%s", x0[k], k + 1 < Pg ? ", " : "");
            outfile->Printf(")\n");
        }
    }

    // Orbital swap when a gen-0 (n) FON crosses 1.0: swap the bonding/antibonding
    // columns and reflect every FON sharing that orbital pair across ALL higher
    // generations (each (gen, slot) on the pair is an independent FON of value
    // 2 - FON after the relabel).
    for (int p = 0; p < P; ++p) {
        const bool crossed =
            (fon_before[p] > 1.0 && gen0_after[p] < 1.0) ||
            (fon_before[p] < 1.0 && gen0_after[p] > 1.0);
        if (!crossed) continue;

        if (reks_debug_ >= 1) {
            outfile->Printf("  [GVB-FON] iter=%d swap pair %d (FON %.6f -> %.6f)\n",
                            iteration_, p, fon_before[p], gen0_after[p]);
        }
        const int g0 = sa_cassette_.geminals_active[0][p];
        const auto& orbs = sa_cassette_.geminal_templates()[g0].orbitals;
        const int i_idx = active_mo_indices_[orbs[0]];
        const int j_idx = active_mo_indices_[orbs[1]];
        for (int row = 0; row < nso_; ++row) {
            double tmp = Ca_->get(row, i_idx);
            Ca_->set(row, i_idx, Ca_->get(row, j_idx));
            Ca_->set(row, j_idx, tmp);
        }
        gen0_after[p] = 2.0 - gen0_after[p];
        gvb_diis_had_swaps_ = true;

        for (int gen = 1; gen < n_gen; ++gen) {
            for (int gg : sa_cassette_.geminals_active_gen(gen)) {
                const auto& go = sa_cassette_.geminal_templates()[gg].orbitals;
                if ((go[0] == orbs[0] && go[1] == orbs[1]) ||
                    (go[0] == orbs[1] && go[1] == orbs[0])) {
                    const double f_new = 2.0 - reel_.fon_state.layers[gen][gg].p;
                    reel_.fon_state.layers[gen][gg] = {f_new, 2.0 - f_new};
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [GVB-FON] iter=%d %c-geminal %d synced (-> %.6f) with pair %d swap\n",
                                        iteration_, reks::studio::generation_letter(gen),
                                        gg, f_new, p);
                    }
                }
            }
        }
    }
    set_n_fon_vector(gen0_after);

    compute_weighting_factors();
    timer_off("REKS: gvb_fon_step");
}

void REKS::form_D() {
    timer_on("REKS: form_D");
    ScopedStage _ss_form_D(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_D");
    // Spatial-symmetry restriction (REKS_SYMMETRIZE): project Ca_ onto the point-group
    // irreps here so Da_ -- and the Fock built from it next iteration -- stay symmetric.
    if (symmetrize_ && symmetrizer_ && symmetrizer_->active()) {
        // Cb_ aliases Ca_ (projected in place); epsilon_a_ is kept as form_C set it. Fa_ still
        // holds whatever form_F wrote last iteration -- under CFM, the F^g composite Fock with
        // an artificial i*ls diagonal, not the physical Fock -- and is untouched here.
        timer_on("REKS: symmetrize");
        symmetrizer_->project(Ca_, Ncore_, sa_cassette_.n_active_orbitals());
        timer_off("REKS: symmetrize");
    }
    // Da_ = C_occ * C_occ^T. C_occ_cache_ stays valid for the rest of this SCF
    // iter: Ca_ does not change between form_D and build_sa_focks.
    C_occ_cache_ = Ca_subset("SO", "OCC");
    if (reks_debug_ >= 1 && iteration_ <= 1) {
        outfile->Printf("  [READ_DBG] form_D iter=%d: C_occ cols=%d  nalphapi_[0]=%d  Ncore+n_active=%d\n",
                        iteration_, C_occ_cache_->colspi()[0], nalphapi_[0],
                        Ncore_ + sa_cassette_.n_active_orbitals());
        int nso = Ca_->rowspi()[0];
        int ncol = std::min(nmopi_[0], 8);
        outfile->Printf("  [READ_DBG]   Ca_ col norms at form_D iter=%d:", iteration_);
        double** Cp = Ca_->pointer(0);
        for (int i = 0; i < ncol; ++i) {
            double nn = 0.0;
            for (int mu = 0; mu < nso; ++mu) nn += Cp[mu][i] * Cp[mu][i];
            outfile->Printf(" c%d=%.4f", i, std::sqrt(nn));
        }
        outfile->Printf("\n");
    }
    Da_->gemm(false, true, 1.0, C_occ_cache_, C_occ_cache_, 0.0);

    build_base_densities();

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === Active Orbitals (after form_D) ===\n");

        int active_r = active_mo_indices_[0];
        int active_s = active_mo_indices_[1];

        // Overlap <r|s> = C_r^T * S * C_s
        int nso = nsopi_[0];
        double** Cp = Ca_->pointer(0);
        double** Sp = S_->pointer(0);
        double overlap_rs = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                overlap_rs += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|s> = %12.8f (should be ~0)\n", overlap_rs);

        // Norms <r|r>, <s|s>
        double norm_r = 0.0, norm_s = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                norm_r += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_r];
                norm_s += Cp[mu][active_s] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|r> = %12.8f, <s|s> = %12.8f (should be 1.0)\n", norm_r, norm_s);
    }
    _ss_form_D.release();
    if (reks_debug_ >= 1 && iteration_ > 0 && iteration_ != last_logged_iter_) {
        double iter_total = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - iter_start_time_).count();
        log_iter_timings_(iteration_, iter_total);
        for (const auto& kv : scf_iter_times_) scf_total_times_[kv.first] += kv.second;
        ++n_iters_logged_;
        last_logged_iter_ = iteration_;
    }
    timer_off("REKS: form_D");
}

void REKS::form_G() {
    timer_on("REKS: form_G");
    // One-shot: a stand-on-best reported pair lives exactly one iteration.
    gvb_report_E_override_armed_ = false;
    // SCF-iter boundary: reset per-iter timer.
    if (reks_debug_ >= 1 && iteration_ > 0 && iteration_ != last_logged_iter_) {
        if (n_iters_logged_ == 0) {
            scf_start_time_ = std::chrono::steady_clock::now();
        }
        scf_iter_times_.clear();
        iter_start_time_ = std::chrono::steady_clock::now();
    }
    ScopedStage _ss_form_G(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_G");
    if (reks_debug_ >= 1 && iteration_ <= 2) {
        outfile->Printf("  [READ_DBG] form_G entry: iter=%d sad_=%d  Ca_subset(OCC).colspi=%d  nalphapi_[0]=%d\n",
                        iteration_, sad_ ? 1 : 0,
                        Ca_subset("SO", "OCC")->colspi()[0], nalphapi_[0]);
    }
    // SAD guess iteration: inline JK build.
    if (sad_ && iteration_ <= 0) {
        auto C_occ_sad = Ca_subset("SO", "OCC");
        jk_->C_left().clear();
        jk_->C_left().push_back(C_occ_sad);
        {
            timer_on("REKS: jk_compute (sad)");
            ScopedStage _ss_jk(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "jk_compute_sad");
            jk_->compute();
            timer_off("REKS: jk_compute (sad)");
        }
        J_->copy(jk_->J()[0]);
        G_->copy(J_);
        G_->scale(2.0);
        if (functional_->is_x_hybrid()) {
            K_->copy(jk_->K()[0]);
            G_->axpy(-functional_->x_alpha(), K_);
        }
        if (functional_->is_x_lrc()) {
            wK_->copy(jk_->wK()[0]);
            G_->axpy(jk_->get_wcombine() ? -1.0 : -functional_->x_beta(), wK_);
        }
        if (functional_->needs_xc() && rv_potential_) {
            rv_potential_->set_D({Da_});
            {
                timer_on("REKS: xc_compute (sad)");
                ScopedStage _ss_xc(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "xc_compute_sad");
                rv_potential_->compute_V({Va_});
                timer_off("REKS: xc_compute (sad)");
            }
            G_->add(Va_);
        }
        timer_off("REKS: form_G");
        return;
    }

    // SA microstate Focks in a single JK batch.
    build_sa_focks();

    compute_sa_energies();

    if (reks_debug_ >= 1) {
        print_sa_diagnostics();
    }

    // FON relaxation: TRAH already moved it in combined_step -> refresh weights only;
    // otherwise gvb_fon_step (a Newton solver despite the GVB name) relaxes it.
    const bool trah_owns_fon = use_trah_ && !ctrl_state_.is_active();
    if (trah_owns_fon) {
        compute_weighting_factors();
    } else {
        gvb_fon_step();
    }

    if (use_gvb_diis_ && reks_debug_ >= 1) {
        auto fon_vec = n_fon_vector();
        auto fon_grad = reks::REKSGradientEngine::compute_fon_gradient(
            0, sa_cassette_, reel_.fon_state, reel_.E_L);
        auto fon_hess = reks::REKSGradientEngine::compute_fon_hessian(
            0, sa_cassette_, reel_.fon_state, reel_.E_L);
        int np = static_cast<int>(sa_cassette_.geminals_active[0].size());
        outfile->Printf("  [GVB-FON] iter=%d FON=(", iteration_);
        for (int p = 0; p < np; ++p)
            outfile->Printf("%.8f%s", fon_vec[p], p + 1 < np ? ", " : "");
        outfile->Printf(") grad=(");
        for (int p = 0; p < np; ++p)
            outfile->Printf("%+.6e%s", fon_grad[p], p + 1 < np ? ", " : "");
        outfile->Printf(") hess_diag=(");
        for (int p = 0; p < np; ++p)
            outfile->Printf("%+.6e%s", fon_hess[p * np + p], p + 1 < np ? ", " : "");
        outfile->Printf(")\n");

        for (int p = 0; p < np; ++p) {
            if (fon_vec[p] > 1.99 || fon_vec[p] < 1.01) {
                double newton_step = (std::abs(fon_hess[p * np + p]) > 1e-10)
                    ? -fon_grad[p] / fon_hess[p * np + p] : 0.0;
                outfile->Printf("  [GVB-FON] iter=%d BOUNDARY pair %d: f=%.8f g=%+.6e h=%+.6e newton_step=%+.6e\n",
                                iteration_, p, fon_vec[p], fon_grad[p], fon_hess[p * np + p], newton_step);
            }
        }
    }

    if (reks_debug_ >= 1) {
        print_iteration_diagnostics();
    }

    timer_off("REKS: form_G");
}

// Convergence quality of the finished GVB-DIIS run, exported as wfn variables and one
// trace line. Iteration counts and raw energy deltas are not comparable across binaries
// at a grazing gate crossing; these fields are.
//
//   crossing  CLEAN   the final iterate cleared both gates with margin
//             GRAZING it landed within a decade of one of them -- an iteration-count or
//                     tight-energy comparison against another binary is meaningless here
void REKS::report_convergence_quality() {
    const double gorb_fro = gvb_diis_gorb_norm_;
    const double rms = gorb_rms(gorb_fro);
    const int rung = static_cast<int>(ctrl_state_.rung());

    const bool grazing = (gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) > 0.1 * gvb_e_conv_) ||
                         (rms > 0.1 * gvb_d_conv_);

    set_scalar_variable("REKS QUALITY GORB FRO", gorb_fro);
    set_scalar_variable("REKS QUALITY GORB RMS", rms);
    set_scalar_variable("REKS QUALITY LANDINGS", static_cast<double>(gvb_landing_count_));
    set_scalar_variable("REKS QUALITY VERDICT TRIPS", static_cast<double>(gvb_verdict_trips_));
    set_scalar_variable("REKS QUALITY MAX RUNG", static_cast<double>(rung));
    set_scalar_variable("REKS QUALITY BASIN FIRES",
                        static_cast<double>(outcome_guard_.b_fire_count()));
    set_scalar_variable("REKS QUALITY GRAZING", grazing ? 1.0 : 0.0);

    if (reks_debug_ >= 1) {
        static const char* kRung[] = {"ARMED", "RETAIN", "FALLBACK"};
        outfile->Printf(
            "  [QUALITY] iter=%d gorb_fro=%.3e gorb_rms=%.3e landings=%d trips=%d rung=%s "
            "basin_fires=%d crossing=%s\n",
            iteration_, gorb_fro, rms, gvb_landing_count_, gvb_verdict_trips_, kRung[rung],
            outcome_guard_.b_fire_count(), grazing ? "GRAZING" : "CLEAN");
    }
}

// Rejected step = null step (Conn, Gould & Toint, Trust-Region Methods, SIAM, 2000).
void REKS::execute_landed_rewind(GvbReportWitness witness, bool retain_history) {
    Ca_->copy(gvb_best_Ca_);
    Cb_->copy(gvb_best_Ca_);
    restore_all_fons(gvb_best_fons_);
    reks::StepContext ctx;
    ctx.Ca = &Ca_;
    ctx.Ca_ref = &Ca_ref_;
    ctx.cum_kappa = &orbital_diis_cum_kappa_;
    ctx.symmetrizer = symmetrizer_.get();
    ctx.Ncore = Ncore_;
    ctx.n_active_orbitals = sa_cassette_.n_active_orbitals();
    // Frame guard: a frame-relative (ORB) history survives only in its own anchor frame.
    // Compared by frame identity, evaluated before restore(): a bitwise Ca_ref test would
    // spuriously fail whenever the anchor projection perturbs coefficients at ~1e-16.
    bool retain = retain_history;
    if (retain && gvb_best_engine_memento_.Ca_ref &&
        gvb_best_engine_memento_.epoch != diis_controller_.active()->epoch())
        retain = false;
    diis_controller_.active()->restore(gvb_best_engine_memento_, ctx);
    if (retain)
        diis_controller_.active()->on_rewind_retain(ctx);
    else
        diis_controller_.active()->on_rewind(ctx);
    ctrl_state_.on_landing_or_restart(iteration_);
    ++gvb_landing_count_;
    gvb_null_step_ = true;
    gvb_prev_gorb_ = gvb_best_gorb_;
    gvb_report_witness_ = witness;
}

void REKS::gvb_report_pair(GvbReportWitness witness) {
    switch (witness) {
        case GvbReportWitness::CURRENT:
        case GvbReportWitness::REJECTED:
            gvb_report_E_override_armed_ = false;
            break;
        case GvbReportWitness::BEST:
            gvb_diis_gorb_norm_ = gvb_best_gorb_;
            gvb_report_E_override_armed_ = true;
            gvb_report_E_override_ = gvb_best_E_;
            break;
    }
}

void REKS::form_F() {
    timer_on("REKS: form_F");
    ScopedStage _ss_form_F(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_F");
    // Snapshot INCOMING Fa_ on iter<=0 before form_F overwrites it.
    if (reks_debug_ >= 1 && iteration_ <= 0 && Fa_) {
        int nmo = Ca_->colspi()[0];
        int n_act = static_cast<int>(active_mo_indices_.size());
        if (n_act > 0 && nmo >= n_act) {
            auto F_MO_in = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);
            double** Fmo = F_MO_in->pointer(0);
            double max_off_aa = 0.0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    max_off_aa = std::max(max_off_aa,
                                          std::abs(Fmo[active_mo_indices_[i]][active_mo_indices_[j]]));
                }
            }
            double max_av_in = 0.0;
            int last_active = active_mo_indices_.back();
            for (int ai : active_mo_indices_) {
                for (int v = last_active + 1; v < nmo; ++v) {
                    max_av_in = std::max(max_av_in, std::abs(Fmo[ai][v]));
                }
            }
            outfile->Printf("  [READ_DBG] form_F iter=%d INCOMING Fa_ in MO: "
                            "max_off_aa=%.3e max_av=%.3e (sad=%d guess_Ca=%s)\n",
                            iteration_, max_off_aa, max_av_in,
                            sad_ ? 1 : 0, guess_Ca_ ? "SET" : "null");
        }
    }

    if (reks_debug_ >= 1 && iteration_ <= 2) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        outfile->Printf("  [READ_DBG] form_F entry: iter=%d sad_=%d guess_Ca_=%s\n",
                        iteration_, sad_ ? 1 : 0, guess_Ca_ ? "SET" : "nullptr");
        outfile->Printf("  [READ_DBG]   nalphapi_[0]=%d nbetapi_[0]=%d\n", nalphapi_[0], nbetapi_[0]);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) { outfile->Printf(" ..."); break; }
              outfile->Printf(" E[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) { outfile->Printf(" ..."); break; }
              outfile->Printf(" C[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const char letter = reks::studio::generation_letter(gen);
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = reel_.fon_state.layers[gen][gem[k]];
                outfile->Printf(" %c-FON%zu=(%.8f, %.8f)", letter, k, fon.p, fon.q);
            }
        }
        outfile->Printf("\n");
        int nso = Ca_->rowspi()[0];
        int nmo = Ca_->colspi()[0];
        double** Cp = Ca_->pointer(0);
        auto col_norm = [&](int a) {
            double nn = 0.0;
            for (int mu = 0; mu < nso; ++mu) nn += Cp[mu][a] * Cp[mu][a];
            return std::sqrt(nn);
        };
        outfile->Printf("  [READ_DBG] iter=%d Ca_ col norms:", iteration_);
        for (int c = 0; c < Ncore_; ++c)
            outfile->Printf(" core[%d]=%.4f", c, col_norm(c));
        for (int k = 0; k < n_act; ++k) {
            int a = active_mo_indices_[k];
            outfile->Printf(" act[%d]=%.4f", a, col_norm(a));
        }
        int first_virt = n_act > 0 ? active_mo_indices_.back() + 1 : Ncore_;
        for (int v = first_virt; v < nmo; ++v)
            outfile->Printf(" virt[%d]=%.4f", v, col_norm(v));
        outfile->Printf("\n");
    }
    if (sad_ && iteration_ <= 0) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  form_F: SAD iteration\n");
        }
        Fa_->copy(H_);
        Fa_->add(G_);
        timer_off("REKS: form_F");
        return;
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  form_F: REKS iteration %d\n", iteration_);
    }

    int N = nmopi_[0];

    // C_L-weighted accumulated MO Fock for the uniform off-diagonal blocks.
    build_F_acc_MO();

    if (reks_debug_ >= 1 && iteration_ > 0) {
        auto F_gen = build_generalized_fock();
        double** Fg = F_gen->pointer(0);
        int n_act = active_mo_indices_.size();

        double g_orb_sq = 0.0;
        std::vector<std::tuple<int, int, double>> g_orb_elems;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double g_ij = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
                g_orb_elems.emplace_back(ai, aj, g_ij);
                g_orb_sq += g_ij * g_ij;
            }
        }

        auto g_fon = reks::REKSGradientEngine::compute_fon_gradient(
            0, sa_cassette_, reel_.fon_state, reel_.E_L);

        outfile->Printf("  [TRAH] iter=%d grad_check ||g_orb||=%.5e", iteration_, std::sqrt(g_orb_sq));
        for (size_t k = 0; k < g_fon.size(); ++k) {
            outfile->Printf(" g_fon%zu=%+.5e", k, g_fon[k]);
        }
        outfile->Printf(" g_orb:");
        for (auto& [ai, aj, g] : g_orb_elems) {
            outfile->Printf(" (%d,%d)=%+.5e", ai, aj, g);
        }
        outfile->Printf("\n");
    }

    // PGC: KKT boundary stationarity check. all_boundary holds when every pool
    // FON is pinned at a bound with the gradient pointing into the wall:
    //   FON >= 2 - eps and g < 0 (upper), or FON <= eps and g > 0 (lower).
    // Suppressed once GVB-DIIS is active: its form_FDSmSDF branch owns the reported rms.
    if (use_trah_ && !ctrl_state_.is_active() && iteration_ > 0) {
        int n_fon_pgc = static_cast<int>(sa_cassette_.geminals_active[0].size());
        // Pool-sized engine gradient: g_fon_pgc[k] is geminal geminals_active[0][k].
        auto g_fon_pgc = reks::REKSGradientEngine::compute_fon_gradient(
            0, sa_cassette_, reel_.fon_state, reel_.E_L);
        bool all_boundary = (n_fon_pgc > 0);
        for (int k = 0; k < n_fon_pgc && all_boundary; ++k) {
            double fon = reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][k]].p;
            bool at_upper = (fon >= 2.0 - 1e-8) && (g_fon_pgc[k] < 0);
            bool at_lower = (fon <= 1e-8) && (g_fon_pgc[k] > 0);
            if (!at_upper && !at_lower) all_boundary = false;
        }
        double g_orb_sq_pgc = 0.0;
        {
            auto F_gen_pgc = build_generalized_fock();
            double** Fg = F_gen_pgc->pointer(0);
            int n_act = static_cast<int>(active_mo_indices_.size());
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices_[i], aj = active_mo_indices_[j];
                    double g_ij = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
                    g_orb_sq_pgc += g_ij * g_ij;
                }
        }
        pgc_gorb_norm_ = std::sqrt(g_orb_sq_pgc);
        // Suppress PGC boundary convergence on un-validated READ guess:
        // converging here would short-circuit the boundary-trap escape.
        if (all_boundary && guess_Ca_ && guess_fon_ && !trah_state_.initialized) {
            pgc_boundary_stationary_ = false;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTOPILOT] iter=%d PGC: boundary detected but SUPPRESSED "
                                "(READ guess, TRAH not yet initialized, ||g_orb||=%.6e)\n",
                                iteration_, pgc_gorb_norm_);
            }
        } else {
            pgc_boundary_stationary_ = all_boundary;
            if (all_boundary && reks_debug_ >= 1) {
                outfile->Printf("  [AUTOPILOT] iter=%d PGC: boundary stationary, ||g_orb||=%.6e\n", iteration_,
                                pgc_gorb_norm_);
            }
        }
    } else {
        pgc_boundary_stationary_ = false;
    }

    assemble_F_reks_MO();

    // Pure-GGA virt-virt: replace F_reks block with the closed-shell RKS Fock to avoid
    // pathological virtual energies from negative microstate weights. Transform only the
    // virtual columns (O(nso^2 n_virt)), not the full MO Fock.
    if (functional_ && functional_->needs_xc() && functional_->is_gga() && functional_->x_alpha() < 0.01) {
        const int first_virt = active_mo_indices_.back() + 1;
        const int n_virt = N - first_virt;
        if (n_virt > 0) {
            const int nso = Ca_->rowspi()[0];
            // G_ is the closed-shell Fock contribution (2J - x_alpha K - .. wK + Vxc).
            auto F_rhf_AO = std::make_shared<Matrix>("F_rhf_AO", nsopi_, nsopi_);
            F_rhf_AO->copy(H_);
            F_rhf_AO->add(G_);

            auto Cv = std::make_shared<Matrix>("Ca_virt", nso, n_virt);
            double** Cap = Ca_->pointer(0);
            double** Cvp = Cv->pointer(0);
            for (int mu = 0; mu < nso; ++mu)
                for (int v = 0; v < n_virt; ++v)
                    Cvp[mu][v] = Cap[mu][first_virt + v];

            auto Fvv = linalg::triplet(Cv, F_rhf_AO, Cv, true, false, false);  // n_virt x n_virt
            double** Fvvp = Fvv->pointer(0);
            double** Freks = reel_.F_reks_MO->pointer(0);
            for (int v1 = 0; v1 < n_virt; ++v1)
                for (int v2 = 0; v2 < n_virt; ++v2)
                    Freks[first_virt + v1][first_virt + v2] = Fvvp[v1][v2];
        }
    }

    // SC = S*Ca, the AO<-MO map: F_AO = SC F_MO SC^T.
    auto SC = linalg::doublet(S_, Ca_, false, false);

    // Activation gate: ORBITAL activates immediately; CFM waits for gorb < gorb_thresh
    // unless TRAH is off.
    if (use_gvb_diis_ && !ctrl_state_.is_active() && iteration_ >= gvb_diis_start_) {
        bool gate_passes = false;
        double gorb_check = 0.0;
        if (diis_formulation_ == DIISFormulation::ORBITAL) {
            gate_passes = true;
        } else {
            auto F_gen_check = build_generalized_fock();
            gorb_check = compute_full_gradient_norm(F_gen_check);
            const double gorb_thresh = 1e-3;
            gate_passes = (gorb_check < gorb_thresh || !use_trah_);
            if (!gate_passes && reks_debug_ >= 1) {
                outfile->Printf("  [GVB-DIIS] iter=%d WAITING: gorb=%.3e > thresh=%.3e\n",
                                iteration_, gorb_check, gorb_thresh);
            }
        }

        if (gate_passes) {
            // Activation resets both axes and the landing accounting in one place.
            ctrl_state_.activate();
            cfm_adapter_.reset();
            gvb_best_Ca_.reset();
            gvb_best_fons_.clear();
            gvb_best_engine_memento_ = reks::EngineMemento{};
            gvb_best_gorb_ = -1.0;
            gvb_best_E_ = 0.0;
            gvb_prev_gorb_ = -1.0;
            gvb_prev_did_extrap_ = false;
            gvb_verdict_trips_ = 0;
            gvb_landing_count_ = 0;
            gvb_null_step_ = false;
            gvb_activation_gorb_ = -1.0;
            gvb_report_witness_ = GvbReportWitness::CURRENT;
            gvb_report_E_override_armed_ = false;
            diis_controller_.arm();
            outcome_guard_.arm();

            if (diis_formulation_ == DIISFormulation::ORBITAL) {
                int nmo_act = Ca_->colspi()[0];
                int n_act = static_cast<int>(active_mo_indices_.size());
                int first_virt = (n_act > 0) ? active_mo_indices_.back() + 1 : Ncore_;
                int n_virt = nmo_act - first_virt;
                n_fon_ref_ = n_fon_vector();
                m_fon_ref_ = m_fon_vector();
                orb_adapter_.reset();
                orbital_diis_cum_kappa_.assign(
                    reks::OrbAdapter::n_nonred(Ncore_, n_act, n_virt), 0.0);
                // Mint the activation anchor through the adapter so it passes the one
                // epoch owner and the same projection as every other anchor event.
                {
                    reks::StepContext anchor_ctx;
                    anchor_ctx.Ca = &Ca_;
                    anchor_ctx.Ca_ref = &Ca_ref_;
                    anchor_ctx.cum_kappa = &orbital_diis_cum_kappa_;
                    anchor_ctx.symmetrizer = symmetrizer_.get();
                    anchor_ctx.Ncore = Ncore_;
                    anchor_ctx.n_active_orbitals = sa_cassette_.n_active_orbitals();
                    orb_adapter_.anchor_here(anchor_ctx);
                }
                orbital_runtime_active_ = true;
                orbital_cap_fired_this_iter_ = false;
                if (reks_debug_ >= 1) {
                    outfile->Printf(
                        "  [GVB-DIIS] iter=%d SWITCH: %s -> ORBITAL-DIIS (n_kappa=%d)\n",
                        iteration_, use_trah_ ? "TRAH" : "burn-in",
                        static_cast<int>(orbital_diis_cum_kappa_.size()));
                }
            } else if (reks_debug_ >= 1) {
                outfile->Printf("  [GVB-DIIS] iter=%d SWITCH: %s -> GVB-DIIS (gorb=%.3e)\n",
                                iteration_, use_trah_ ? "TRAH" : "burn-in", gorb_check);
            }
        }
    }

    if (ctrl_state_.is_active()) {
        timer_on("REKS: gvb_diis_step");
        // Orbital swaps change MO ordering, invalidating the stored error vectors and the
        // cumulative kappa.
        const bool swap_detected = gvb_diis_had_swaps_;
        gvb_diis_had_swaps_ = false;
        if (swap_detected && reks_debug_ >= 1)
            outfile->Printf("  [GVB-DIIS] iter=%d RESET: orbital swap detected\n", iteration_);

        diis_controller_.select(orbital_runtime_active_);

        F_gen_ = build_generalized_fock();
        int nmo = Ca_->colspi()[0];

        // Orbital gradient at the current point (= the result of the previous step).
        gvb_diis_gorb_norm_ = compute_full_gradient_norm(F_gen_);
        gvb_report_witness_ = GvbReportWitness::CURRENT;
        // First gvb iteration measures the activation frame (Ca_ == Ca_ref_, kappa = 0).
        if (gvb_activation_gorb_ < 0.0) gvb_activation_gorb_ = gvb_diis_gorb_norm_;

        // Frame handles only: the verdict path passes ctx to restart(). The build inputs are
        // filled in the solve branch, which a null step skips.
        reks::StepContext ctx;
        ctx.Ca = &Ca_;
        ctx.Ca_ref = &Ca_ref_;
        ctx.cum_kappa = &orbital_diis_cum_kappa_;
        ctx.orb_base_map_damp = diis_orb_base_map_damp_;
        ctx.symmetrizer = symmetrizer_.get();
        ctx.n_active_orbitals = sa_cassette_.n_active_orbitals();

        // e_sa_cur = SA energy of the current frame;
        // fon_disp = max_{gen,i} |fon_cur[gen][i] - fon_best[gen][i]|, 0 until a best exists.
        const double e_sa_cur = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
        double fon_disp = 0.0;
        if (gvb_best_gorb_ >= 0.0) {
            const auto fons_cur = capture_all_fons();
            for (size_t gen = 0; gen < fons_cur.size() && gen < gvb_best_fons_.size(); ++gen)
                for (size_t i = 0; i < fons_cur[gen].size() && i < gvb_best_fons_[gen].size(); ++i)
                    fon_disp =
                        std::max(fon_disp, std::abs(fons_cur[gen][i] - gvb_best_fons_[gen][i]));
        }
        outcome_guard_.observe(e_sa_cur, fon_disp);

        // Convergence refusal: the D-gate would pass at a localization signature (a FON-silent
        // lower well against a stationary-grade best) -- land on best (null step) and restart the
        // accelerator instead. Supersedes the iterate, so the monitor review below is skipped.
        bool s_adjudicated = false;
        if (gorb_rms(gvb_diis_gorb_norm_) < gvb_d_conv_ && outcome_guard_.localization_signature()) {
            const double gorb_refused = gvb_diis_gorb_norm_;
            execute_landed_rewind(GvbReportWitness::BEST);
            // Past the restart budget the refusal keeps the rewind but drops the accelerator
            // restart and the budget count.
            if (!outcome_guard_.budget_exhausted()) {
                diis_controller_.active()->restart(ctx);
                outcome_guard_.on_monitor_restart();
            }
            s_adjudicated = true;
            if (reks_debug_ >= 1)
                outfile->Printf(
                    "  [DIIS-CTRL] iter=%d CONVERGENCE REFUSED: orbital symmetry breaking detected "
                    "(gorb %.3e, E_sa %.10f below stationary best %.10f, fon_disp %.3e)\n",
                    iteration_, gorb_refused, e_sa_cur, gvb_best_E_, fon_disp);
        }

        // Basin transition: the FON branch moved off the tracked one -- invalidate best (capture
        // re-seeds on the current iterate this iteration) and re-arm detection. Structural
        // directive: the base map restarts from the current frame, with no rewind.
        bool basin_fire = false;
        if (!s_adjudicated && outcome_guard_.basin_transition_fire()) {
            basin_fire = true;
            gvb_best_gorb_ = -1.0;
            gvb_best_E_ = 0.0;
            gvb_best_Ca_.reset();
            gvb_best_fons_.clear();
            gvb_best_engine_memento_ = reks::EngineMemento{};
            outcome_guard_.on_best_invalidated();
            diis_controller_.arm();
            ctrl_state_.set_rung(QuiesceLadder::ARMED);
            if (reks_debug_ >= 1)
                outfile->Printf(
                    "  [DIIS-CTRL] iter=%d BASIN TRANSITION #%d: FON branch moved (fon_disp %.3e), "
                    "re-baseline from current frame\n",
                    iteration_, outcome_guard_.b_fire_count(), fon_disp);
        }

        // Trajectory verdict on the step just applied: VerdictMonitor rewinds to the best iterate
        // on a ||g_orb|| increase beyond rho and escalates a rewind streak to a restart;
        // CycleMonitor restarts the base map on a no-progress stall or an ORB cap-streak.
        // Pre-step directives (basin transition, orbital swap, IPR basin guard) are evaluated
        // before the review and compose rewind-before-restart.
        if (!s_adjudicated) {
            reks::TrajectoryView traj;
            traj.iteration = iteration_;
            traj.gorb = gvb_diis_gorb_norm_;
            traj.best_gorb = gvb_best_gorb_;
            traj.prev_did_extrap = gvb_prev_did_extrap_;
            traj.best_available = (gvb_best_Ca_ != nullptr);
            traj.cap_fired = orbital_runtime_active_ && orbital_cap_fired_this_iter_;
            traj.last_rollback_iter = ctrl_state_.last_rollback_iter();
            traj.energy_descent = outcome_guard_.energy_descent();

            reks::MonitorAction pre = diis_controller_.pre_step_directive(
                swap_detected, ipr_basin_guard_prestep(), basin_fire);
            reks::ResolvedAction act = diis_controller_.review(traj);
            // Safeguarded restart (Toth-Kelley 2015): a monitor-driven restart re-anchors from the
            // best iterate, so co-fire a rewind-to-best when best is strictly below the current
            // frame.
            if (act.restart && traj.best_available &&
                traj.best_gorb >= 0.0 && traj.best_gorb < traj.gorb) {
                act.rewind = true;
            }

            // Quiescence ladder: past the restart budget, monitor verdicts escalate
            // deterministically. RETAIN: rewind to best keeping the DIIS subspace minus its
            // newest vector (damped base map) -- the surviving history breaks the rewind
            // replay. FALLBACK: once a landing recurs on an unchanged best in RETAIN, DIIS
            // keeps running with monitor verdicts discarded until convergence or MAXITER.
            // Structural directives (basin transition, swap, IPR) stay live throughout.
            reks::QuiesceInputs qin;
            qin.rung = ctrl_state_.rung();
            qin.quiesced = outcome_guard_.budget_exhausted();
            qin.landing_repeat = outcome_guard_.landing_repeat(gvb_best_E_, gvb_best_gorb_);
            qin.best_below_current = (gvb_best_Ca_ != nullptr) && gvb_best_gorb_ >= 0.0 &&
                                     gvb_best_gorb_ < gvb_diis_gorb_norm_;

            const reks::ResolvedAction dec = diis_controller_.apply_quiescence(act, qin);

            const double gorb_bad = gvb_diis_gorb_norm_;
            const double prev_ref = gvb_prev_gorb_;

            if (dec.set_rung) ctrl_state_.set_rung(dec.rung_target);
            if (dec.rewind)
                execute_landed_rewind(dec.landing == reks::LandingKind::QUIESCE_BEST
                                          ? GvbReportWitness::BEST
                                          : GvbReportWitness::REJECTED,
                                      dec.retain_history);
            if (dec.record_landing) outcome_guard_.record_landing(gvb_best_E_, gvb_best_gorb_);
            if (dec.count_toward_budget) outcome_guard_.on_monitor_restart();
            if (dec.verdict_trip) ++gvb_verdict_trips_;

            if (dec.set_rung && dec.rung_target == QuiesceLadder::FALLBACK) {
                if (reks_debug_ >= 1)
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d QUIESCE FALLBACK: retain restart landed on an "
                        "unchanged best; monitor verdicts discarded until convergence or "
                        "MAXITER (%s)\n",
                        iteration_, dec.reason);
            } else if (dec.set_rung && dec.rung_target == QuiesceLadder::RETAIN) {
                if (reks_debug_ >= 1)
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d QUIESCE RETAIN: restart budget exhausted (%d); "
                        "rewind to best keeping DIIS history (%s)\n",
                        iteration_, outcome_guard_.restarts_since_improvement(), dec.reason);
            } else if (dec.rewind) {
                if (dec.repeat_landing && reks_debug_ >= 1)
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d REWIND_REPEAT: landing on unchanged best "
                        "(gorb %.3e) counted toward restart budget (%d)\n",
                        iteration_, gvb_best_gorb_, outcome_guard_.restarts_since_improvement());
                if (reks_debug_ >= 1)
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d REWIND_TO_BEST (%s): gorb %.3e (prev %.3e) "
                        "-> best %.3e (null step)\n",
                        iteration_, dec.reason, gorb_bad, prev_ref, gvb_best_gorb_);
            }

            if (dec.restart) {
                diis_controller_.active()->restart(ctx);
                ctrl_state_.on_landing_or_restart(iteration_);
                if (reks_debug_ >= 1)
                    outfile->Printf("  [DIIS-CTRL] iter=%d RESTART_BASE_MAP (%s)\n", iteration_,
                                    dec.reason);
            }

            // Structural directives run regardless of the monitor verdict: idempotent history
            // flush + re-anchor from the current frame.
            if (pre.verdict == reks::MonitorVerdict::RESTART_BASE_MAP) {
                diis_controller_.active()->restart(ctx);
                ctrl_state_.on_landing_or_restart(iteration_);
                ctrl_state_.set_gate_streak(0);
                if (reks_debug_ >= 1)
                    outfile->Printf("  [DIIS-CTRL] iter=%d RESTART_BASE_MAP (%s)\n", iteration_,
                                    pre.reason);
            }
        }

        // Terminal MAXITER landing: exhaustion without convergence ends on the best iterate in a
        // consistent frame.
        if (iteration_ >= gvb_scf_maxiter_ && gorb_rms(gvb_diis_gorb_norm_) >= gvb_d_conv_ &&
            gvb_best_Ca_ && gvb_best_gorb_ >= 0.0) {
            if (gvb_null_step_) {
                gvb_report_witness_ = GvbReportWitness::BEST;
            } else if (gvb_best_gorb_ < gvb_diis_gorb_norm_) {
                const double gorb_last = gvb_diis_gorb_norm_;
                execute_landed_rewind(GvbReportWitness::BEST);
                if (reks_debug_ >= 1)
                    outfile->Printf("  [DIIS-CTRL] iter=%d MAXITER: landing on best (gorb %.3e -> %.3e)\n",
                                    iteration_, gorb_last, gvb_best_gorb_);
            }
        }

        // Best-iterate capture (lowest gorb seen this SCF): the rewind target. Skipped on a null
        // step -- the reported gorb belongs to the rejected iterate, not the restored frame.
        if (!gvb_null_step_ && !outcome_guard_.refuse_capture() &&
            (gvb_best_gorb_ < 0.0 || gvb_diis_gorb_norm_ < gvb_best_gorb_)) {
            gvb_best_gorb_ = gvb_diis_gorb_norm_;
            gvb_best_E_ = e_sa_cur;
            gvb_best_Ca_ = Ca_->clone();
            gvb_best_fons_ = capture_all_fons();
            reks::StepContext snap_ctx;
            snap_ctx.Ca_ref = &Ca_ref_;
            snap_ctx.cum_kappa = &orbital_diis_cum_kappa_;
            gvb_best_engine_memento_ = diis_controller_.active()->snapshot(snap_ctx);
            outcome_guard_.on_capture(gvb_best_E_, gvb_best_gorb_);
        }

        if (reks_debug_ >= 1 && lambda_ipr_ > 0.0) {
            double** Fg_ptr = F_gen_->pointer(0);
            int n_act_loc = static_cast<int>(active_mo_indices_.size());
            double g_orb_max = 0.0;
            for (int i = 0; i < n_act_loc; ++i)
                for (int j = i + 1; j < n_act_loc; ++j) {
                    int ai = active_mo_indices_[i];
                    int aj = active_mo_indices_[j];
                    double g = -2.0 * (Fg_ptr[ai][aj] - Fg_ptr[aj][ai]);
                    g_orb_max = std::max(g_orb_max, std::abs(g));
                }
            print_ipr_iteration_diagnostic(iteration_, g_orb_max);
        }

        if (!gvb_null_step_) {
            // Collapsed solve through the active adapter: build payload + error, store,
            // extrapolate (else base map), apply -- CFM diagonalizes F^opt, ORB accumulates
            // kappa for the deferred expm rotation.
            auto pair_eris = compute_pair_eris();
            std::vector<double> gamma_aa, gamma_ca;
            compute_gamma_vectors(pair_eris, gamma_aa, gamma_ca);
            std::vector<double> ipr_diag_aa;
            ipr_hessian_diag_aa(ipr_diag_aa);

            std::vector<double> fon_dbg;
            if (reks_debug_ >= 1 && !orbital_runtime_active_) fon_dbg = n_fon_vector();

            ctx.F_gen             = F_gen_;
            ctx.F_MO_diag_a_L     = &reel_.F_MO_diag_a_L;
            ctx.F_MO_diag_b_L     = &reel_.F_MO_diag_b_L;
            ctx.C_L               = &reel_.C_L;
            ctx.sa_cassette       = &sa_cassette_;
            ctx.active_mo_indices = &active_mo_indices_;
            ctx.Ncore             = Ncore_;
            ctx.nmo               = nmo;
            ctx.gamma_aa          = &gamma_aa;
            ctx.gamma_ca          = &gamma_ca;
            ctx.ipr_diag_aa       = &ipr_diag_aa;
            ctx.SC                = SC;
            ctx.F_reks_MO         = reel_.F_reks_MO;
            ctx.reel_F_reks       = reel_.F_reks;
            ctx.Fa                = &Fa_;
            ctx.Fb                = &Fb_;
            ctx.debug_level       = reks_debug_;
            ctx.iteration         = iteration_;
            ctx.gorb              = gvb_diis_gorb_norm_;
            ctx.n_fon_dbg         = fon_dbg.empty() ? nullptr : &fon_dbg;

            reks::StepResult sr = diis_controller_.step(ctx);
            gvb_prev_did_extrap_         = sr.extrap_ok;
            orbital_cap_fired_this_iter_ = sr.cap_fired;
            gvb_prev_gorb_ = gvb_diis_gorb_norm_;
        } else {
            // Null step: no solve; gvb_prev_gorb_ already holds the restored frame's gradient
            // from the rewind/switch path.
            gvb_prev_did_extrap_ = false;
            orbital_cap_fired_this_iter_ = false;
        }
        gvb_report_pair(gvb_report_witness_);
        timer_off("REKS: gvb_diis_step");
    } else {
        auto F_reks_AO = linalg::triplet(SC, reel_.F_reks_MO, SC, false, false, true);
        reel_.F_reks->copy(F_reks_AO);
        Fa_->copy(reel_.F_reks);
        Fb_->copy(Fa_);
    }

    if (reks_debug_ >= 1) {
        double** Fmo = reel_.F_reks_MO->pointer(0);
        int n_act = active_mo_indices_.size();

        outfile->Printf("  [F_REKS] iter=%d        ", iteration_);
        for (int j = 0; j < n_act; ++j) {
            outfile->Printf("    %4d        ", active_mo_indices_[j]);
        }
        outfile->Printf("\n");
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            outfile->Printf("  [F_REKS] iter=%d %4d", iteration_, mi);
            for (int j = 0; j < n_act; ++j) {
                int mj = active_mo_indices_[j];
                outfile->Printf("  %12.6f  ", Fmo[mi][mj]);
            }
            outfile->Printf("\n");
        }

        // Pair gaps + max off-diag (active block) + max core-active/active-virt couplings.
        int np_local = static_cast<int>(sa_cassette_.geminals_active[0].size());
        outfile->Printf("  [F_REKS] iter=%d", iteration_);
        for (int p = 0; p < np_local; ++p) {
            int g = sa_cassette_.geminals_active[0][p];
            const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
            int pp = orbs[0];
            int qq = orbs[1];
            int ip = active_mo_indices_[pp];
            int iq = active_mo_indices_[qq];
            outfile->Printf(" GVB(%d,%d)[%d,%d]=%.6f", pp, qq, ip, iq, Fmo[ip][ip] - Fmo[iq][iq]);
        }

        double maxOff = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                maxOff = std::max(maxOff, std::abs(Fmo[active_mo_indices_[i]][active_mo_indices_[j]]));
            }
        }
        outfile->Printf(" maxoff=%.6f", maxOff);

        double max_ca = 0.0, max_av = 0.0;
        int first_active = active_mo_indices_.front();
        int last_active = active_mo_indices_.back();
        for (int a : active_mo_indices_) {
            for (int c = 0; c < first_active; ++c) {
                max_ca = std::max(max_ca, std::abs(Fmo[c][a]));
            }
            for (int v = last_active + 1; v < N; ++v) {
                max_av = std::max(max_av, std::abs(Fmo[a][v]));
            }
        }
        outfile->Printf(" max_ca=%.6f max_av=%.6f\n", max_ca, max_av);
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Coupling Fock Matrix ===\n");
        outfile->Printf("  tr(F_reks_AO) = %15.10f\n", reel_.F_reks->trace());
        outfile->Printf("  tr(F_reks_MO) = %15.10f\n", reel_.F_reks_MO->trace());
        const auto& lagr = reel_.lagrangians;
        for (size_t i = 0; i < lagr.size(); ++i) {
            outfile->Printf("  lagrangian[%zu] = %15.10f\n", i, lagr[i]);
        }

        double** Fmo = reel_.F_reks_MO->pointer(0);
        outfile->Printf("  REKS Fock diagonal: ");
        for (int i = 0; i < std::min(8, N); ++i) {
            outfile->Printf("F(%d)=%10.6f ", i, Fmo[i][i]);
        }
        outfile->Printf("\n");
        outfile->Printf("  REKS Fock active block:\n");
        for (size_t i = 0; i < active_mo_indices_.size(); ++i) {
            int mi = active_mo_indices_[i];
            for (size_t j = 0; j < active_mo_indices_.size(); ++j) {
                int mj = active_mo_indices_[j];
                outfile->Printf("    F(%d,%d)=%10.6f", mi, mj, Fmo[mi][mj]);
            }
            outfile->Printf("\n");
        }

        double max_asym = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double asym = std::abs(Fmo[i][j] - Fmo[j][i]);
                if (asym > max_asym) max_asym = asym;
            }
        }
        outfile->Printf("  Max MO asymmetry: %.3e\n", max_asym);
    }

    timer_off("REKS: form_F");
}

SharedMatrix REKS::form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) {
    auto result = HF::form_FDSmSDF(Fso, Dso);

    // GVB-DIIS: rescale the commutator so rms(result) == ||g_orb||_F / nmo
    // (stock D_CONVERGENCE units).
    if (ctrl_state_.is_active() && gvb_diis_gorb_norm_ > 0.0) {
        set_scalar_variable("REKS GORB FRO", gvb_diis_gorb_norm_);
        const double true_rms = gorb_rms(gvb_diis_gorb_norm_);
        // Streak advances once per iteration_; repeat calls this iteration_ are no-ops.
        if (gvb_gate_streak_iter_ != iteration_) {
            gvb_gate_streak_iter_ = iteration_;
            const bool joint = gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) < gvb_e_conv_ &&
                               true_rms < gvb_d_conv_;
            ctrl_state_.set_gate_streak(joint ? ctrl_state_.gate_streak() + 1 : 0);
        }
        // Until the 2-streak confirms, the reported rms is clamped just above the D-gate.
        const double target_rms =
            (ctrl_state_.gate_streak() >= 2) ? true_rms : std::max(true_rms, gvb_d_conv_ * 1.01);
        set_scalar_variable("REKS GATE RMS", target_rms);
        double current_rms = result->rms();
        if (current_rms > 1e-15) {
            result->scale(target_rms / current_rms);
        }
    }

    // KKT boundary: replace Dnorm by ||g_orb|| (FON gradient is irrelevant
    // when FON is pinned). Safe -- DIIS is disabled for REKS.
    if (pgc_boundary_stationary_ && use_trah_) {
        double current_rms = result->rms();
        if (current_rms > 1e-15 && pgc_gorb_norm_ < current_rms) {
            result->scale(pgc_gorb_norm_ / current_rms);
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTOPILOT] PGC: Dnorm %.2e -> ||g_orb|| %.2e (KKT boundary)\n", current_rms,
                                pgc_gorb_norm_);
            }
        }
    }
    return result;
}

// Build Ca_ from Fa_: iter<=0 dispatch, optional TRAH/ORB-DIIS, F_MO diag with staircase shift, SwapOrbs.
void REKS::form_C(double shift) {
    timer_on("REKS: form_C");
    ScopedStage _ss_form_C(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_C");
    // iter<=0 dispatch: READ-guess path if guess_Ca_ provided (keeps user MO layout),
    // else cold-start blind-diag of Fa_.
    if (iteration_ <= 0) {
        if (guess_Ca_) {
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [FORM_C] iter=%d READ-guess path: frozen active block (guess_fon_=%s)\n",
                    iteration_, guess_fon_ ? "SET" : "nullptr");
            }
            form_C_read_guess_update();
            timer_off("REKS: form_C");
            return;
        }

        // Cold start: blind-diag of Fa_.
        if (reks_debug_ >= 1) {
            outfile->Printf("  [FORM_C] iter=%d cold path: blind-diag of Fa_\n", iteration_);
        }
        diagonalize_F(Fa_, Ca_, epsilon_a_);
        find_occupation();

        if (reks_debug_ >= 1) {
            int N_guess = nmopi_[0];
            int first_virt_g = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
            double* eps_g = epsilon_a_->pointer(0);
            outfile->Printf("  [LEVEL_SHIFT] iter=%d GUESS eps:", iteration_);
            for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c)
                outfile->Printf(" core[%d]=%+.6f", c, eps_g[c]);
            for (int a : active_mo_indices_) outfile->Printf(" act[%d]=%+.6f", a, eps_g[a]);
            for (int v = first_virt_g; v < N_guess && v < first_virt_g + 4; ++v)
                outfile->Printf(" virt[%d]=%+.6f", v, eps_g[v]);
            outfile->Printf("\n");
        }

        timer_off("REKS: form_C");
        return;
    }

    // Null step: form_F already restored the state -- hold Ca_/Cb_/epsilons untouched.
    if (ctrl_state_.is_active() && gvb_null_step_) {
        gvb_null_step_ = false;
        if (reks_debug_ >= 1)
            outfile->Printf("  [GVB-DIIS] iter=%d form_C: null step, orbitals held\n", iteration_);
        timer_off("REKS: form_C");
        return;
    }

    // ORBITAL-DIIS path (Ionova-Carter): cumulative kappa rotates Ca_, bypassing Fock-diag.
    if (ctrl_state_.is_active() && orbital_runtime_active_) {
        const int N_orb = Ca_->colspi()[0];
        auto Ca_new = orb_adapter_.apply_rotation(
            Ca_ref_, orbital_diis_cum_kappa_, active_mo_indices_, Ncore_, N_orb);
        Ca_->copy(Ca_new);
        Cb_->copy(Ca_);

        // Eigenvalue placeholder: F_MO diagonal of rotated Fa_.
        auto F_MO_orb = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);
        double** Fmo_orb = F_MO_orb->pointer(0);
        double* eps_a_orb = epsilon_a_->pointer(0);
        for (int i = 0; i < N_orb; ++i) eps_a_orb[i] = Fmo_orb[i][i];
        epsilon_b_->copy(*epsilon_a_);

        find_occupation();
        if (reks_debug_ >= 1) {
            double max_kappa = 0.0;
            for (double v : orbital_diis_cum_kappa_) max_kappa = std::max(max_kappa, std::abs(v));
            outfile->Printf("  [ORB-DIIS] iter=%d form_C: applied expm(K), max|kappa_cum|=%.4f\n",
                            iteration_, max_kappa);
        }
        timer_off("REKS: form_C");
        return;
    }

    // TRAH joint kappa+FON step before Fock diag, so F_MO sees rotated Ca_.
    if (use_trah_ && iteration_ > 0 && !ctrl_state_.is_active()) {
        combined_step();
    }

    int N = nmopi_[0];

    // F_MO = Ca^T Fa Ca: diagonalize in current MO basis (numerical stability vs raw Fa).
    auto F_MO_diis = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);

    // Freeze active-active off-diag so Fock diag does not undo TRAH rotations.
    if (use_trah_ && iteration_ > 0 && !trah_kappa_disabled_ && !ctrl_state_.is_active()) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        double** Fmo = F_MO_diis->pointer(0);
        for (int i = 0; i < n_act; ++i)
            for (int j = 0; j < n_act; ++j)
                if (i != j) Fmo[active_mo_indices_[i]][active_mo_indices_[j]] = 0.0;
    }

    auto U = std::make_shared<Matrix>("Eigenvectors", N, N);
    auto eps = std::make_shared<Vector>("Eigenvalues", N);

    double** Fmo_guard = F_MO_diis->pointer(0);

    std::vector<int> ls_window;
    for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c) ls_window.push_back(c);
    for (int a : active_mo_indices_) ls_window.push_back(a);
    int ls_first_virt = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
    for (int v = ls_first_virt; v < N && v < ls_first_virt + 4; ++v) ls_window.push_back(v);

    auto ls_print_diag = [&](const char* stage, double* eps_or_diag, bool is_eps) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d %s", iteration_, stage);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            double val = is_eps ? eps_or_diag[idx] : Fmo_guard[idx][idx];
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, val);
        }
        outfile->Printf("\n");
    };

    if (reks_debug_ >= 1) {
        ls_print_diag("before_shift F_diag:", nullptr, false);
    }

    // Collect GVB pairs; pre_diag applies staircase shift to F_MO active/virt diag.
    std::vector<std::pair<int, int>> gvb_pairs;
    for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
        int g = sa_cassette_.geminals_active[0][u];
        const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
        gvb_pairs.emplace_back(orbs[0], orbs[1]);
    }
    double applied_shift = orbital_guard_.pre_diag(Fmo_guard, N, Ncore_, active_mo_indices_, gvb_pairs,
                                                   iteration_, shift);

    if (reks_debug_ >= 1) {
        ls_print_diag("after_shift  F_diag:", nullptr, false);
    }

    if (reks_debug_ >= 1 && applied_shift > 0.0) {
        if (std::abs(applied_shift - shift) > 1e-6) {
            outfile->Printf("  [FORM_C] iter=%d adaptive_shift: %.4f (user=%.3f)\n", iteration_, applied_shift, shift);
        }
        for (const auto& inv : orbital_guard_.inverted_pairs()) {
            outfile->Printf("  [FORM_C] iter=%d staircase_swap: pair(%d,%d) F(%d)=%.6f > F(%d)=%.6f\n", iteration_,
                            inv.p, inv.q, active_mo_indices_[inv.p], inv.F_p, active_mo_indices_[inv.q], inv.F_q);
        }
    }

    // Diagonalize shifted F_MO: U = mixing matrix, eps = shifted eigenvalues.
    F_MO_diis->diagonalize(U, eps);

    double** Up = U->pointer(0);
    double* eps_raw = eps->pointer();

    if (reks_debug_ >= 1) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d after_diag (shifted) eps:", iteration_);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
        }
        outfile->Printf("\n");

        // U eigenvector block: rows = old MO (basis index), cols = new MO (slot index)
        outfile->Printf("  [LEVEL_SHIFT] iter=%d U overlap (rows=old MO, cols=new MO):\n", iteration_);
        outfile->Printf("                       ");
        for (int j : ls_window) outfile->Printf(" %9d", j);
        outfile->Printf("\n");
        for (int i : ls_window) {
            const char* tag = (i < Ncore_) ? "core" : (i >= ls_first_virt) ? "virt" : "act ";
            outfile->Printf("           %s[%4d]", tag, i);
            for (int j : ls_window) outfile->Printf(" %+9.4f", Up[i][j]);
            outfile->Printf("\n");
        }
    }

    // Exact level-shift undo (before SwapOrbs): eps[j] -= sum_i |U[i][j]|^2 * shift[i].
    if (applied_shift > 0.0) {
        const std::vector<double>& shifts = orbital_guard_.applied_shifts();
        for (int j = 0; j < N; ++j) {
            double sub = 0.0;
            for (int i = 0; i < N; ++i) {
                double uij = Up[i][j];
                sub += uij * uij * shifts[i];
            }
            eps_raw[j] -= sub;
        }
        if (reks_debug_ >= 1) {
            outfile->Printf("  [LEVEL_SHIFT] iter=%d shift_undo  eps:", iteration_);
            for (int idx : ls_window) {
                const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
                outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
            }
            outfile->Printf("\n");
        }
    }

    // MOM: assign each slot to U column with max |U[i][j]| (max overlap with old MO).
    auto mixing = orbital_guard_.post_diag(Up, eps_raw, N, Ncore_, active_mo_indices_);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d after_reorder eps:", iteration_);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
        }
        outfile->Printf("\n");

        // Final U after phase fix + MOM reorder (rows=old MO, cols=new slot).
        outfile->Printf("  [LEVEL_SHIFT] iter=%d U overlap final (after phase+MOM):\n", iteration_);
        outfile->Printf("                       ");
        for (int j : ls_window) outfile->Printf(" %9d", j);
        outfile->Printf("\n");
        for (int i : ls_window) {
            const char* tag = (i < Ncore_) ? "core" : (i >= ls_first_virt) ? "virt" : "act ";
            outfile->Printf("           %s[%4d]", tag, i);
            for (int j : ls_window) outfile->Printf(" %+9.4f", Up[i][j]);
            outfile->Printf("\n");
        }
    }

    if (use_gvb_diis_ && mixing.n_swaps > 0) {
        gvb_diis_had_swaps_ = true;
    }

    if (reks_debug_ >= 1) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        outfile->Printf("  [FORM_C] iter=%d post_diag: eps=", iteration_);
        for (int k = 0; k < n_act; ++k) outfile->Printf(" %.6f", eps_raw[active_mo_indices_[k]]);
        outfile->Printf(" max_mix=%.4f mix_target=%d swaps=%d\n", mixing.max_active_mixing, mixing.max_mixing_target,
                        mixing.n_swaps);

        if (mixing.max_active_mixing > 0.1) {
            int first_virt = active_mo_indices_.back() + 1;
            for (int a : active_mo_indices_) {
                double max_mix = 0.0;
                int max_j = -1;
                for (int j = 0; j < N; ++j) {
                    if (j == a) continue;
                    if (std::abs(Up[a][j]) > max_mix) {
                        max_mix = std::abs(Up[a][j]);
                        max_j = j;
                    }
                }
                if (max_mix > 0.1) {
                    const char* block = (max_j < Ncore_) ? "core" : (max_j >= first_virt) ? "virt" : "active";
                    outfile->Printf("  [FORM_C] iter=%d mixing: MO %d diag=%.3f max_offdiag=%.3f -> MO %d (%s)\n",
                                    iteration_, a, Up[a][a], max_mix, max_j, block);
                }
            }
        }
    }

    // Apply rotation: Ca_ <- Ca_ * U.
    auto C_new = linalg::doublet(Ca_, U, false, false);
    Ca_->copy(C_new);
    Cb_->copy(Ca_);

    // eps already shift-clean: level-shift undo + reorder applied.
    double* eps_p = eps->pointer();
    double* eps_a = epsilon_a_->pointer(0);
    if (ctrl_state_.is_active() && !orbital_runtime_active_ && reel_.F_reks_MO) {
        // CFM runtime (native CFM or ORBITAL fallen back to CFM): Fa_=F^g carries an
        // artificial diag i*ls, so take eps from F_reks projected to the new MO basis:
        // F_phys_new = U^T reel_.F_reks_MO U.
        auto F_phys_new = linalg::triplet(U, reel_.F_reks_MO, U, true, false, false);
        double** Fp = F_phys_new->pointer(0);
        for (int i = 0; i < N; ++i) {
            eps_a[i] = Fp[i][i];
        }
    } else {
        for (int i = 0; i < N; ++i) {
            eps_a[i] = eps_p[i];
        }
    }
    epsilon_b_->copy(*epsilon_a_);

    if (reks_debug_ >= 1) {
        int n_act = active_mo_indices_.size();
        // U diagonal: 1.0 = no rotation, cos(theta) for rotation angle theta.
        char buf[48];
        std::string u_str;
        snprintf(buf, sizeof(buf), "  [FORM_C] iter=%d U_diag:", iteration_);
        u_str = buf;
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            snprintf(buf, sizeof(buf), " U(%d,%d)=%.6f", mi, mi, Up[mi][mi]);
            u_str += buf;
        }
        u_str += " | offdiag:";
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int mi = active_mo_indices_[i];
                int mj = active_mo_indices_[j];
                snprintf(buf, sizeof(buf), " U(%d,%d)=%.6f", mi, mj, Up[mi][mj]);
                u_str += buf;
            }
        }
        outfile->Printf("%s\n", u_str.c_str());
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === MO-basis Orbital Update ===\n");
        int first_active = active_mo_indices_.front();
        int last_active = active_mo_indices_.back();
        outfile->Printf("  Eigenvalues around active space:\n");
        for (int i = std::max(0, first_active - 2); i < std::min(N, last_active + 3); ++i) {
            outfile->Printf("    eps(%d) = %10.6f\n", i, eps_p[i]);
        }
    }

    timer_off("REKS: form_C");
}

void REKS::form_C_read_guess_update() {
    timer_on("REKS: form_C_read_guess_update");
    ScopedStage _ss_fcrgu(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_C_read_guess_update");
    const int N = nmopi_[0];
    const int n_act = static_cast<int>(active_mo_indices_.size());

    // F_MO is built only for diagnostics + epsilon_a_ estimate; Ca_ untouched.
    auto F_MO = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);
    double** Fmo = F_MO->pointer(0);

    double max_off_aa = 0.0;
    double max_off_av = 0.0;
    int last_active = (n_act > 0) ? active_mo_indices_.back() : -1;
    for (int i = 0; i < n_act; ++i) {
        int mi = active_mo_indices_[i];
        for (int j = 0; j < n_act; ++j) {
            if (i == j) continue;
            int mj = active_mo_indices_[j];
            max_off_aa = std::max(max_off_aa, std::abs(Fmo[mi][mj]));
        }
        for (int v = last_active + 1; v < N; ++v) {
            max_off_av = std::max(max_off_av, std::abs(Fmo[mi][v]));
        }
    }

    // F_MO diagonal -> epsilon_a_ (exact for selfread, 1st-order otherwise).
    double* eps_a = epsilon_a_->pointer(0);
    for (int i = 0; i < N; ++i) {
        eps_a[i] = Fmo[i][i];
    }
    epsilon_b_->copy(*epsilon_a_);

    find_occupation();

    if (reks_debug_ >= 1) {
        outfile->Printf(
            "  [FORM_C] iter=%d read_guess_update: NO-OP on Ca_ (joint kappa+FON "
            "delegated to combined_step iter>=1)\n",
            iteration_);
        outfile->Printf(
            "  [FORM_C] iter=%d read_guess_update: F_MO max_off_aa=%.3e max_off_av=%.3e\n",
            iteration_, max_off_aa, max_off_av);
        outfile->Printf("  [FORM_C] iter=%d read_guess_update: F_MO active diag =",
                        iteration_);
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            outfile->Printf(" %+.6f", Fmo[mi][mi]);
        }
        outfile->Printf("\n");

        int first_virt_r = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
        outfile->Printf("  [LEVEL_SHIFT] iter=%d GUESS_read eps:", iteration_);
        for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c)
            outfile->Printf(" core[%d]=%+.6f", c, eps_a[c]);
        for (int a : active_mo_indices_) outfile->Printf(" act[%d]=%+.6f", a, eps_a[a]);
        for (int v = first_virt_r; v < N && v < first_virt_r + 4; ++v)
            outfile->Printf(" virt[%d]=%+.6f", v, eps_a[v]);
        outfile->Printf("\n");
    }
    timer_off("REKS: form_C_read_guess_update");
}

// SAD-guess branch returns the RHF-style component energy of Da_; the converged
// branch returns the SA total E_total = E_SA + E_pen + vv10, E_SA = sum_L C_L E_L.
double REKS::compute_E() {
    if (sad_ && iteration_ <= 0) {
        double one_electron_E = 2.0 * Da_->vector_dot(H_);
        double kinetic_E = 2.0 * Da_->vector_dot(T_);
        double coulomb_E = 2.0 * Da_->vector_dot(J_);

        double XC_E = 0.0;
        double VV10_E = 0.0;
        if (functional_->needs_xc() && rv_potential_) {
            XC_E = rv_potential_->quadrature_values()["FUNCTIONAL"];
        }
        if (functional_->needs_vv10() && rv_potential_) {
            VV10_E = rv_potential_->quadrature_values()["VV10"];
        }

        double exchange_E = 0.0;
        double alpha = functional_->x_alpha();
        double beta_lrc = functional_->x_beta();

        if (functional_->is_x_hybrid() && K_) {
            exchange_E -= alpha * Da_->vector_dot(K_);
        }
        if (functional_->is_x_lrc()) {
            if (jk_->get_do_wK() && jk_->get_wcombine()) {
                exchange_E -= Da_->vector_dot(wK_);
            } else {
                exchange_E -= beta_lrc * Da_->vector_dot(wK_);
            }
        }

        double dashD_E = scalar_variable("-D Energy");

        energies_["Nuclear"] = nuclearrep_;
        energies_["Kinetic"] = kinetic_E;
        energies_["One-Electron"] = one_electron_E;
        energies_["Two-Electron"] = coulomb_E + exchange_E;
        energies_["XC"] = XC_E;
        energies_["VV10"] = VV10_E;
        energies_["-D"] = dashD_E;

        return nuclearrep_ + one_electron_E + coulomb_E + exchange_E + XC_E + VV10_E + dashD_E;
    }

    double kinetic_E = 2.0 * Da_->vector_dot(T_);
    energies_["Kinetic"] = kinetic_E;

    // E_SA = sum over the SCF pool of C_L * E_L (SI-only microstates are not
    // in sa_cassette_.microstates() and so do not contribute).
    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

    // SA-decomposed energy components, weighted by C_L:
    //   E_1e_L = tr(Da*H) + tr(Db*H)
    //   E_2e_pure_L = 0.5*(Da*Fa + Db*Fb - E_1e_L) - 0.5*tr(D_L*V_xc_L)   (pure 2e, RHF/UHF convention)
    const bool needs_xc = functional_->needs_xc();
    double one_electron_E = 0.0;
    double two_electron_E = 0.0;
    double xc_E = 0.0;
    for (int L : sa_cassette_.microstates()) {
        double C_L = reel_.C_L[L];
        if (C_L == 0.0) continue;
        int alpha_idx = base_idx(L, /*alpha=*/true);
        int beta_idx  = base_idx(L, /*alpha=*/false);
        SharedMatrix Da = reel_.base_densities[alpha_idx];
        SharedMatrix Db = reel_.base_densities[beta_idx];

        double E_1e_L = Da->vector_dot(H_) + Db->vector_dot(H_);
        double E_Fa   = reel_.E_Fa_L[L];
        double E_Fb   = reel_.E_Fb_L[L];
        double E_2e_L_code = 0.5 * (E_Fa + E_Fb - E_1e_L);

        double tr_D_Vxc = 0.0;
        if (needs_xc && uv_potential_) {
            tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
        }
        double E_2e_pure_L = E_2e_L_code - 0.5 * tr_D_Vxc;

        one_electron_E += C_L * E_1e_L;
        two_electron_E += C_L * E_2e_pure_L;
        if (needs_xc) {
            xc_E += C_L * reel_.E_xc_L[L];
        }
    }

    double dashD_E = scalar_variable("-D Energy");
    double E_pen   = compute_ipr_penalty_energy();
    double E_total = E_SA + E_pen + vv10_E_rv_;

    energies_["Nuclear"]      = nuclearrep_;
    energies_["One-Electron"] = one_electron_E;
    energies_["Two-Electron"] = two_electron_E;
    energies_["XC"]           = xc_E;
    energies_["-D"]           = dashD_E;
    energies_["REKS SA"]      = E_SA;
    energies_["IPR Penalty"]  = E_pen;
    energies_["VV10"]         = vv10_E_rv_;
    energies_["Total Energy"] = E_total;

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS State-Averaged Energy ===\n");
        outfile->Printf("  E_SA    = %20.12f\n", E_SA);
        outfile->Printf("  E_pen   = %20.12f\n", E_pen);
        outfile->Printf("  E_total = %20.12f\n", E_total);
    }

    // Stand-on-best: report the best iterate's energy so the SCF gate sees one coherent
    // (E, Dnorm) pair.
    const double E_report = gvb_report_E_override_armed_ ? gvb_report_E_override_ : E_total;

    // dE latch: shifts prev <- cur only on the first compute_E() call of a new iteration_.
    if (gvb_gate_E_iter_ != iteration_) {
        gvb_gate_dE_valid_ = (gvb_gate_E_iter_ >= 0);
        gvb_gate_E_prev_ = gvb_gate_E_cur_;
        gvb_gate_E_iter_ = iteration_;
    }
    gvb_gate_E_cur_ = E_report;
    if (gvb_gate_dE_valid_) gvb_gate_dE_ = E_report - gvb_gate_E_prev_;

    return E_report;
}

void REKS::print_sa_diagnostics() {
    int n_sa = n_sa_microstates();
    if (n_sa < 2) return;
    if (!catalog_.data || reel_.E_L.empty()) return;

    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

    // last_computed_dE_ must be set before prev_E_total_ is overwritten below.
    last_computed_dE_ = (iteration_ > 1 && std::abs(prev_E_total_) > 1e-10) ? (E_SA - prev_E_total_) : 0.0;
    if (iteration_ > 1 && std::abs(prev_E_total_) > 1e-10) {
        if (iteration_ > 2 && std::abs(prev_dE_) > 1e-10 && last_computed_dE_ * prev_dE_ < 0) {
            energy_oscillation_count_++;
            outfile->Printf("  *** E_SA OSCILLATION (total: %d) ***\n", energy_oscillation_count_);
        }
        prev_dE_ = last_computed_dE_;
    }
    prev_E_total_ = E_SA;
}

void REKS::print_iteration_diagnostics() {
    int np = static_cast<int>(sa_cassette_.geminals_active[0].size());

    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
    double dE = last_computed_dE_;

    outfile->Printf("  [REKS] iter=%d E_SA=%.14f dE=%+.6e", iteration_, E_SA, dE);

    // FON value + delta vs previous iteration.
    for (int p = 0; p < np; ++p) {
        double fp = reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][p]].p;
        double prev_fp = (p < static_cast<int>(prev_fon_.size())) ? prev_fon_[p] : fp;
        outfile->Printf(" f%d=%.8f df%d=%+.4e", p, fp, p, fp - prev_fp);
    }

    // Per-unit Fock eigenvalue gap eps[q] - eps[p].
    {
        double* eps = epsilon_a_->pointer(0);
        for (int p = 0; p < np; ++p) {
            int g = sa_cassette_.geminals_active[0][p];
            const auto& orbs = sa_cassette_.geminal_templates()[g].orbitals;
            int mo_p = active_mo_indices_[orbs[0]];
            int mo_q = active_mo_indices_[orbs[1]];
            outfile->Printf(" fgap%d=%+.6f", p, eps[mo_q] - eps[mo_p]);
        }
    }

    if (energy_oscillation_count_ > 0) outfile->Printf(" osc=%d", energy_oscillation_count_);
    outfile->Printf("\n");

    prev_fon_.resize(np);
    for (int p = 0; p < np; ++p) prev_fon_[p] = reel_.fon_state.layers[0][sa_cassette_.geminals_active[0][p]].p;
}

SharedVector REKS::fon_occupation() const {
    SharedVector occ = occupation_a();
    for (int g : sa_cassette_.geminals_active[0]) {    // gen 0 = n
        const auto& tpl = sa_cassette_.geminal_templates()[g];
        if (tpl.scheme != 0) continue;                 // scheme 0 = canonical SCF pairs
        const int mo_p = active_mo_indices_[tpl.orbitals[0]];
        const int mo_q = active_mo_indices_[tpl.orbitals[1]];
        occ->set(0, mo_p, 0.5 * reel_.fon_state.layers[0][g].p);
        occ->set(0, mo_q, 0.5 * reel_.fon_state.layers[0][g].q);
    }
    return occ;
}

SharedMatrix REKS::SI_hamiltonian() const {
    int n = si_result_.n_states;
    auto H = std::make_shared<Matrix>("SI Hamiltonian", n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) H->set(0, i, j, si_result_.hamiltonian[i * n + j]);
    return H;
}

SharedVector REKS::SI_energies() const {
    int n = si_result_.n_physical;  // physical eigenstates only; null-space suffix excluded
    auto E = std::make_shared<Vector>("SI Energies", n);
    for (int i = 0; i < n; i++) E->set(0, i, si_result_.energies[i]);
    return E;
}

SharedMatrix REKS::SI_coefficients() const {
    int n = si_result_.n_states;
    auto C = std::make_shared<Matrix>("SI Coefficients", n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) C->set(0, i, j, si_result_.coeffs[i * n + j]);
    return C;
}

SharedMatrix REKS::SI_overlap() const {
    int n = si_result_.n_states;
    auto S = std::make_shared<Matrix>("SI Overlap", n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) S->set(0, i, j, si_result_.overlap[i * n + j]);
    return S;
}

REKS::DipoleIntegralCache REKS::build_dipole_integral_cache() const {
    DipoleIntegralCache dip;
    const int N_act  = sa_cassette_.n_active_orbitals();
    const size_t N2  = static_cast<size_t>(N_act) * N_act;

    // AO dipole integrals + nuclear dipole.
    auto mints = std::make_shared<MintsHelper>(basisset_);
    std::vector<SharedMatrix> ao_dip = mints->ao_dipole();  // [0]=x, [1]=y, [2]=z

    for (int A = 0; A < molecule_->natom(); ++A) {
        double Z = molecule_->Z(A);
        dip.mu_nuc[0] += Z * molecule_->x(A);
        dip.mu_nuc[1] += Z * molecule_->y(A);
        dip.mu_nuc[2] += Z * molecule_->z(A);
    }

    // AO -> MO dipole. Must use reel_.Ca_fock_transform (same MOs as F_MO / active_mo_indices_).
    auto C = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    int nso = C->rowspi()[0];
    int nmo = C->colspi()[0];

    std::vector<SharedMatrix> mo_dip(3);
    auto temp = std::make_shared<Matrix>("temp", nso, nmo);
    for (int axis = 0; axis < 3; ++axis) {
        mo_dip[axis] = std::make_shared<Matrix>("MO dipole", nmo, nmo);
        temp->gemm(false, false, 1.0, ao_dip[axis], C, 0.0);
        mo_dip[axis]->gemm(true, false, 1.0, C, temp, 0.0);
    }

    // Core contribution: 2 * sum_{p<Ncore_} d_pp.
    for (int axis = 0; axis < 3; ++axis)
        for (int p = 0; p < Ncore_; ++p)
            dip.mu_core[axis] += 2.0 * mo_dip[axis]->get(p, p);

    // Active-block MO dipole: d_act[axis][p*N_act+q] = mo_dip[axis](MO_p, MO_q).
    for (int axis = 0; axis < 3; ++axis) {
        dip.d_act[axis].resize(N2);
        for (int p = 0; p < N_act; ++p)
            for (int q = 0; q < N_act; ++q)
                dip.d_act[axis][p * N_act + q] =
                    mo_dip[axis]->get(active_mo_indices_[p],
                                      active_mo_indices_[q]);
    }
    return dip;
}

REKS::SIProperties REKS::compute_state_properties(
    const reks::studio::Cassette& cassette, const reks::SIResult& sir,
    const std::vector<double>& rho_diab, const DipoleIntegralCache& dip) const {
    timer_on("REKS: compute_state_properties");
    ScopedStage _ss_csp(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "state_properties");
    SIProperties out;

    if (sir.n_states < 1 || sir.coeffs.empty()) {
        timer_off("REKS: compute_state_properties");
        return out;
    }
    // Diabatic-RDM availability is variant-global; absent it there are no
    // cross-state dipoles.
    if (!reks::studio::has_diabatic_rdm(catalog_)) {
        timer_off("REKS: compute_state_properties");
        return out;
    }

    const int n_si    = sir.n_states;      // config-space dimension (rho_adiab / coeffs stride)
    const int n_phys  = sir.n_physical;    // physical states; null-space suffix carries no dipole
    const int N_act   = sa_cassette_.n_active_orbitals();
    const int n_pairs = n_phys * (n_phys - 1) / 2;
    const size_t N2   = static_cast<size_t>(N_act) * N_act;

    // Adiabatic 1-RDM rho^(IJ)_adiab = sum_{K,L} c_I^K c_J^L rho^(KL)_diab.
    std::vector<double> rho_adiab =
        reks::rdm::adiabatic(rho_diab, cassette, sir);

    // Output buffers (physical states only).
    out.perm_dipole.assign(n_phys, {0.0, 0.0, 0.0});
    out.trans_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
    out.osc_str.assign(n_pairs, 0.0);

    // mu_IJ[axis] = Tr[rho^(IJ)_adiab d_act[axis]] = sum_pq rho^(IJ)_pq d_pq.
    auto contract_axis = [&](int I, int J, int axis) -> double {
        const double* blk = &rho_adiab[(static_cast<size_t>(I) * n_si + J) * N2];
        double s = 0.0;
        for (size_t pq = 0; pq < N2; ++pq) s += blk[pq] * dip.d_act[axis][pq];
        return s;
    };

    // Permanent dipoles: mu_nuc + mu_core + Tr[rho^(II) d_active].
    for (int I = 0; I < n_phys; ++I)
        for (int axis = 0; axis < 3; ++axis)
            out.perm_dipole[I][axis] =
                dip.mu_nuc[axis] + dip.mu_core[axis] + contract_axis(I, I, axis);

    // Transition dipoles mu_IJ; oscillator strength f = (2/3) dE |mu_IJ|^2.
    int idx = 0;
    for (int I = 0; I < n_phys; ++I) {
        for (int J = I + 1; J < n_phys; ++J) {
            for (int axis = 0; axis < 3; ++axis)
                out.trans_dipole[idx][axis] = contract_axis(I, J, axis);
            double dE  = sir.energies[J] - sir.energies[I];
            double mu2 = 0.0;
            for (int a = 0; a < 3; ++a)
                mu2 += out.trans_dipole[idx][a] * out.trans_dipole[idx][a];
            out.osc_str[idx] = (2.0 / 3.0) * dE * mu2;
            ++idx;
        }
    }

    out.rho_adiab = std::move(rho_adiab);

    timer_off("REKS: compute_state_properties");
    _ss_csp.release();
    if (reks_debug_ >= 1) log_post_scf_summary_("state_properties");
    return out;
}

void REKS::print_state_properties_header(const reks::studio::Cassette& cassette, int K) const {
    const std::string ml = reks::report::method_label(
        sa_cassette_,
        static_cast<int>(cassette.K_indices.size()));
    outfile->Printf("\n  ==> %s State Properties (K=%d) <==\n\n", ml.c_str(), K);
}

void REKS::print_state_dipoles(const SIProperties& props, int K,
                               const reks::SIResult& sir) const {
    (void)K;
    const int n_si = static_cast<int>(props.perm_dipole.size());
    if (n_si < 1) return;
    const int n_pairs = n_si * (n_si - 1) / 2;
    if (n_pairs <= 0) return;

    outfile->Printf("\n    Transition Dipole Moments (a.u.)\n");
    outfile->Printf("    --------------------------------\n");
    outfile->Printf("      %-12s %12s %12s %12s %12s\n", "Pair", "mu_x", "mu_y", "mu_z", "|mu|");
    int idx = 0;
    for (int I = 0; I < n_si; I++) {
        for (int J = I + 1; J < n_si; J++) {
            double mx = props.trans_dipole[idx][0];
            double my = props.trans_dipole[idx][1];
            double mz = props.trans_dipole[idx][2];
            double mag = std::sqrt(mx * mx + my * my + mz * mz);
            outfile->Printf("      S%d -> S%-6d %12.6f %12.6f %12.6f %12.6f\n", I, J, mx, my, mz, mag);
            idx++;
        }
    }
    outfile->Printf("    --------------------------------\n");

    outfile->Printf("\n    Oscillator Strengths\n");
    outfile->Printf("    --------------------\n");
    outfile->Printf("      %-12s %12s %12s\n", "Pair", "f", "dE (eV)");
    idx = 0;
    for (int I = 0; I < n_si; I++) {
        for (int J = I + 1; J < n_si; J++) {
            double dE = sir.energies[J] - sir.energies[I];
            outfile->Printf("      S%d -> S%-6d %12.5f %12.4f\n", I, J, props.osc_str[idx],
                            dE * pc_hartree2ev);
            idx++;
        }
    }
    outfile->Printf("    --------------------\n");
    outfile->Printf("\n");
}

void REKS::register_si_wfn_variables(int K,
                                     const reks::SIResult& sir,
                                     const SIProperties& props,
                                     bool primary_alias,
                                     const std::vector<double>& rho_diab) {
    // Per-module key "<BASE> K=<K>"; primary_alias also aliases the bare base name.
    // Names must not end with "DIPOLE" (Psi4 reshapes to (3,)) -- use "DIPOLES".
    const std::string suf = " K=" + std::to_string(K);
    const int n    = sir.n_states;     // config-space dimension (C/H/S matrices, diabatic RDM)
    const int n_st = sir.n_physical;   // physical states (per-state exports: energies, dipoles, osc)
    if (n < 1) return;

    auto record = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(base + suf, M);
        if (primary_alias) set_array_variable(base, M);
    };

    // SI eigensystem.
    auto E = std::make_shared<Matrix>("SSR ENERGIES" + suf, 1, n_st);
    for (int i = 0; i < n_st; ++i) E->set(0, 0, i, sir.energies[i]);
    record("SSR ENERGIES", E);

    auto make_sq = [&](const std::string& name, const std::vector<double>& flat) {
        auto M = std::make_shared<Matrix>(name + suf, n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) M->set(0, i, j, flat[i * n + j]);
        return M;
    };
    record("SSR COEFFICIENTS", make_sq("SSR COEFFICIENTS", sir.coeffs));
    record("SSR HAMILTONIAN", make_sq("SSR HAMILTONIAN", sir.hamiltonian));  // pre-diagonalization
    record("SSR OVERLAP", make_sq("SSR OVERLAP", sir.overlap));              // pre-diagonalization

    // State properties (physical states only); empty for catalogs without a diabatic RDM.
    const bool have_props = !props.perm_dipole.empty();
    if (have_props) {
        auto pdm = std::make_shared<Matrix>("SSR PERMANENT DIPOLES" + suf, n_st, 3);
        for (int I = 0; I < n_st; ++I)
            for (int a = 0; a < 3; ++a)
                pdm->set(0, I, a, props.perm_dipole[I][a] * pc_dipmom_au2debye);
        record("SSR PERMANENT DIPOLES", pdm);
    }

    const int n_pairs = n_st * (n_st - 1) / 2;
    if (have_props && n_pairs > 0) {
        auto tdm = std::make_shared<Matrix>("SSR TRANSITION DIPOLES" + suf, n_pairs, 3);
        for (int idx = 0; idx < n_pairs; ++idx)
            for (int a = 0; a < 3; ++a) tdm->set(0, idx, a, props.trans_dipole[idx][a]);
        record("SSR TRANSITION DIPOLES", tdm);

        auto osc = std::make_shared<Matrix>("SSR OSCILLATOR STRENGTHS" + suf, n_st, n_st);
        int idx = 0;
        for (int I = 0; I < n_st; ++I)
            for (int J = I + 1; J < n_st; ++J) {
                osc->set(0, I, J, props.osc_str[idx]);
                osc->set(0, J, I, props.osc_str[idx]);
                ++idx;
            }
        record("SSR OSCILLATOR STRENGTHS", osc);
    }

    if (have_props && n_st > 1) {
        auto ddm = std::make_shared<Matrix>("SSR DIFFERENCE DIPOLES" + suf, n_st - 1, 3);
        for (int I = 1; I < n_st; ++I)
            for (int a = 0; a < 3; ++a)
                ddm->set(0, I - 1, a,
                        (props.perm_dipole[I][a] - props.perm_dipole[0][a]) * pc_dipmom_au2debye);
        record("SSR DIFFERENCE DIPOLES", ddm);
    }

    // Cross-state diabatic 1-RDM rho^(KL), K/L over config space: rows K*n+L, cols p*N_act+q.
    if (reks::studio::has_diabatic_rdm(catalog_)) {
        const int N_act = sa_cassette_.n_active_orbitals();
        const size_t N2 = static_cast<size_t>(N_act) * N_act;
        auto rho_mat = std::make_shared<Matrix>(
            "SSR 1-RDM DIABATIC" + suf, n * n, N_act * N_act);
        for (int KL = 0; KL < n * n; ++KL)
            for (size_t pq = 0; pq < N2; ++pq)
                rho_mat->set(0, KL, static_cast<int>(pq),
                             rho_diab[static_cast<size_t>(KL) * N2 + pq]);
        record("SSR 1-RDM DIABATIC", rho_mat);
    }

    // Adiabatic 1-RDM rho^(IJ): rows I*n_st+J, cols p*N_act+q. Physical states
    // only; source stride is config-space n, destination stride n_st.
    if (reks::studio::has_diabatic_rdm(catalog_) && !props.rho_adiab.empty()) {
        const int N_act = sa_cassette_.n_active_orbitals();
        const size_t N2 = static_cast<size_t>(N_act) * N_act;
        auto rho_mat = std::make_shared<Matrix>(
            "SSR 1-RDM ADIABATIC" + suf, n_st * n_st, N_act * N_act);
        for (int I = 0; I < n_st; ++I)
            for (int J = 0; J < n_st; ++J) {
                const size_t src = (static_cast<size_t>(I) * n + J) * N2;
                for (size_t pq = 0; pq < N2; ++pq)
                    rho_mat->set(0, I * n_st + J, static_cast<int>(pq),
                                 props.rho_adiab[src + pq]);
            }
        record("SSR 1-RDM ADIABATIC", rho_mat);
    }

    // Path B MOs (reel_.Ca_fock_transform) + Ncore.
    {
        auto C_path_b = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
        record("REKS C PATH B", C_path_b);
        auto ncore_mat = std::make_shared<Matrix>("REKS NCORE" + suf, 1, 1);
        ncore_mat->set(0, 0, 0, static_cast<double>(Ncore_));
        record("REKS NCORE", ncore_mat);
    }

    // K-suffixed FON + META rows (scheme / orb_p / orb_q), one array per FON
    // generation the variant carries. The geminal template table is
    // variant-global (sa_cassette_).
    {
        const int ng = sa_cassette_.n_geminals();
        for (int gen = 0; ng > 0 && gen < sa_cassette_.n_generations(); ++gen) {
            const std::string base = reks::studio::fon_array_name(gen);
            auto fon_si = std::make_shared<Matrix>(base + suf, 1, ng);
            auto fon_si_meta = std::make_shared<Matrix>(base + " META" + suf, 3, ng);
            for (int g = 0; g < ng; ++g) {
                const auto& tpl = sa_cassette_.geminal_templates()[g];
                const auto& fon = reel_.fon_state.layers[gen][g];
                fon_si->set(0, 0, g, fon.p);
                fon_si_meta->set(0, 0, g, static_cast<double>(tpl.scheme));
                fon_si_meta->set(0, 1, g, static_cast<double>(tpl.orbitals[0]));
                fon_si_meta->set(0, 2, g, static_cast<double>(tpl.orbitals[1]));
            }
            set_array_variable(base + suf, fon_si);
            set_array_variable(base + " META" + suf, fon_si_meta);
        }
    }
}

reks::StateNaturalOrbitals
REKS::compute_state_natural(const reks::studio::Cassette& cassette,
                            const reks::SIResult& sir,
                            const std::vector<double>& rho_diab) const {
    timer_on("REKS: compute_state_natural");
    ScopedStage _ss_csn(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "state_natural");
    if (sir.n_states < 1 || !catalog_.data) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    if (!reks::studio::has_diabatic_rdm(catalog_)) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    auto result = reks::naturals::compute(rho_diab, cassette, sir);
    timer_off("REKS: compute_state_natural");
    _ss_csn.release();
    if (reks_debug_ >= 1) log_post_scf_summary_("state_natural");
    return result;
}

void REKS::print_state_natural(
    const reks::StateNaturalOrbitals& nos, int K,
    const reks::studio::Cassette& cassette, const reks::SIResult& sir,
    const std::vector<double>& rho_diab) const {
    const int n_st  = nos.n_states;   // physical states (null-space roots excluded)
    const int n_cfg = sir.n_states;   // config-space dimension; stride of coeffs and rho_diab
    const int N    = nos.n_active;
    if (n_st < 1 || N < 1) return;
    // active_orbital_labels() dereferences epsilon_a_.
    if (!epsilon_a_) return;

    const std::string ml = reks::report::method_label(
        sa_cassette_,
        static_cast<int>(cassette.K_indices.size()));

    const std::vector<int>& slice_K = cassette.K_indices;
    auto slice_name = [&](int J) -> std::string {
        const int idx = (static_cast<int>(slice_K.size()) == n_cfg) ? slice_K[J] : J;
        return reks::report::si_config_name(sa_cassette_, idx);
    };

    // Frame width = 31 char label + 14 per coeff cell, over the columns shown
    // per block (n_cfg capped at kSIBlockColumns; wider n_cfg wraps to more blocks).
    const int ncol_si = std::min(n_cfg, reks::kSIBlockColumns);
    const int frame_w = std::max(60, 31 + ncol_si * 14);
    const std::string heq(static_cast<size_t>(frame_w), '=');
    const std::string hdh(static_cast<size_t>(frame_w), '-');

    outfile->Printf("\n  %s\n", heq.c_str());
    outfile->Printf("    SSR Natural Occupations / Orbitals (unrelaxed)  K=%d  %s\n",
                    K, ml.c_str());
    outfile->Printf("  %s\n", hdh.c_str());

    // Table A coeffs[k*n_cfg+J]: rows = physical states, cols = configs.
    if (!sir.coeffs.empty() &&
        static_cast<int>(sir.coeffs.size()) == n_cfg * n_cfg) {
        outfile->Printf("\n    Table A: SI eigenvector composition (full)\n");
        outfile->Printf("    ------------------------------------------\n");

        // kSIBlockColumns configs per block; n_cfg beyond that wraps to more blocks.
        const int ncol = std::max(1, reks::kSIBlockColumns);
        const int nblocks = (n_cfg + ncol - 1) / ncol;
        for (int b = 0; b < nblocks; ++b) {
            const int j0 = b * ncol;
            const int j1 = std::min(j0 + ncol, n_cfg);
            outfile->Printf("      %-3s  %-20s", "k", "E_k (Ha)");
            for (int J = j0; J < j1; ++J) {
                outfile->Printf("  %12s", slice_name(J).c_str());
            }
            outfile->Printf("\n");
            for (int k = 0; k < n_st; ++k) {
                const double E_k =
                    (k < static_cast<int>(sir.energies.size())) ? sir.energies[k] : 0.0;
                outfile->Printf("      %-3d  %+20.12f", k, E_k);
                for (int J = j0; J < j1; ++J) {
                    outfile->Printf("  %+12.6f", sir.coeffs[k * n_cfg + J]);
                }
                outfile->Printf("\n");
            }
            if (b + 1 < nblocks) outfile->Printf("\n");
        }
        outfile->Printf("    ------------------------------------------\n");
    }

    outfile->Printf("\n    Table B: per-state FONs and natural orbitals\n");
    outfile->Printf("    --------------------------------------------\n");
    outfile->Printf("      columns = natural orbitals alpha with occupation n_alpha\n");
    outfile->Printf("      rows = coefficient on each active SCF MO by energy-rank label\n");
    // Slot-letter -> energy-rank key; state-independent, printed once.
    const std::vector<std::string> rk_lab = active_orbital_labels();
    outfile->Printf("      active SCF MO rows: ");
    for (int p = 0; p < N; ++p)
        outfile->Printf(" %s=%s", reks::report::orbital_label(p).c_str(), rk_lab[p].c_str());
    outfile->Printf("\n");
    for (int k = 0; k < n_st; ++k) {
        outfile->Printf("\n      SSR state %d:\n", k);

        outfile->Printf("        %-12s", "n_alpha:");
        for (int alpha = 0; alpha < N; ++alpha)
            outfile->Printf("  %10.6f", nos.occupations[k * N + alpha]);
        outfile->Printf("\n");

        // Row p = active SCF MO; column alpha = natural orbital (occupation n_alpha above).
        for (int p = 0; p < N; ++p) {
            outfile->Printf("        MO %-9s", rk_lab[p].c_str());
            for (int alpha = 0; alpha < N; ++alpha) {
                const double cpa = nos.orbitals[k * N * N + p * N + alpha];
                outfile->Printf("  %+10.4f", cpa);
            }
            outfile->Printf("\n");
        }
    }
    outfile->Printf("    --------------------------------------------\n");

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  [DEBUG rho^(k) before diag, K=%d]\n", K);
        for (int k = 0; k < n_st; ++k) {
            outfile->Printf("    state %2d:\n", k);
            for (int p = 0; p < N; ++p) {
                outfile->Printf("     ");
                for (int q = 0; q < N; ++q) {
                    outfile->Printf(" %+12.8f",
                                    nos.rdm[k * N * N + p * N + q]);
                }
                outfile->Printf("\n");
            }
        }

        outfile->Printf("\n  [DEBUG diabatic rho^(IJ), nonzero blocks, K=%d]\n", K);
        const size_t N2 = static_cast<size_t>(N) * N;
        for (int I = 0; I < n_cfg; ++I) {
            for (int J = 0; J < n_cfg; ++J) {
                const double* blk =
                    &rho_diab[(static_cast<size_t>(I) * n_cfg + J) * N2];
                double bmax = 0.0;
                for (size_t pq = 0; pq < N2; ++pq)
                    bmax = std::max(bmax, std::abs(blk[pq]));
                if (bmax < 1.0e-14) continue;
                outfile->Printf("    rho^[%s,%s]:\n",
                                slice_name(I).c_str(), slice_name(J).c_str());
                for (int p = 0; p < N; ++p) {
                    outfile->Printf("     ");
                    for (int q = 0; q < N; ++q) {
                        outfile->Printf(" %+12.8f", blk[p * N + q]);
                    }
                    outfile->Printf("\n");
                }
            }
        }
    }

    // Integrity: trace = n_act_e, asym ~ 1e-14, occ in [0,2]. Deviation = codegen bug.
    outfile->Printf("\n    Integrity check\n");
    outfile->Printf("    ---------------\n");
    const double n_act_e = static_cast<double>(sa_cassette_.n_electrons());
    for (int k = 0; k < n_st; ++k) {
        double trace = 0.0;
        for (int p = 0; p < N; ++p) trace += nos.rdm[k * N * N + p * N + p];

        double max_asym = 0.0;
        for (int p = 0; p < N; ++p) {
            for (int q = p + 1; q < N; ++q) {
                const double a = nos.rdm[k * N * N + p * N + q];
                const double b = nos.rdm[k * N * N + q * N + p];
                max_asym = std::max(max_asym, std::abs(a - b));
            }
        }

        double n_min = +2.0, n_max = -1.0;
        for (int alpha = 0; alpha < N; ++alpha) {
            n_min = std::min(n_min, nos.occupations[k * N + alpha]);
            n_max = std::max(n_max, nos.occupations[k * N + alpha]);
        }

        outfile->Printf("      state %2d: trace=%.10f (expect %.1f)  asym=%.2e  "
                        "n in [%+0.4f, %+0.4f]\n",
                        k, trace, n_act_e, max_asym, n_min, n_max);
    }
    outfile->Printf("    ---------------\n");

    outfile->Printf("  %s\n", heq.c_str());
    outfile->Printf("  End of %s SSR output.\n", ml.c_str());
    outfile->Printf("  %s\n\n", heq.c_str());
}

void REKS::register_natural_wfn_variables(
    int K,
    const reks::StateNaturalOrbitals& nos,
    bool primary_alias) {
    const int n_si = nos.n_states;
    const int N    = nos.n_active;
    if (n_si < 1 || N < 1) return;

    const std::string suf_K = " K=" + std::to_string(K);

    auto record = [&](const std::string& base_with_state, SharedMatrix M) {
        set_array_variable(base_with_state + suf_K, M);
        if (primary_alias) set_array_variable(base_with_state, M);
    };

    {
        auto occ = std::make_shared<Matrix>("SSR NATURAL OCCUPATIONS" + suf_K,
                                            n_si, N);
        for (int k = 0; k < n_si; ++k)
            for (int alpha = 0; alpha < N; ++alpha)
                occ->set(0, k, alpha, nos.occupations[k * N + alpha]);
        record("SSR NATURAL OCCUPATIONS", occ);
    }

    // Per-state matrices: rho (active), U (active), C * U (AO).
    auto C_full = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    const int nso = C_full->rowspi()[0];

    auto C_active = std::make_shared<Matrix>("C_active", nso, N);
    {
        double** Cp = C_full->pointer(0);
        for (int p = 0; p < N; ++p) {
            const int mo = active_mo_indices_[p];
            for (int mu = 0; mu < nso; ++mu) {
                C_active->set(0, mu, p, Cp[mu][mo]);
            }
        }
    }

    for (int k = 0; k < n_si; ++k) {
        const std::string suf_S = " STATE=" + std::to_string(k);

        // rho^(k): active-basis pre-diag, symmetric.
        auto rho_k = std::make_shared<Matrix>(
            "SSR 1-RDM ACTIVE" + suf_K + suf_S, N, N);
        for (int p = 0; p < N; ++p)
            for (int q = 0; q < N; ++q)
                rho_k->set(0, p, q, nos.rdm[k * N * N + p * N + q]);
        record("SSR 1-RDM ACTIVE" + suf_S, rho_k);

        // U^(k): natural orbitals in active MO basis.
        auto Uk = std::make_shared<Matrix>(
            "SSR NATURAL ORBITALS ACTIVE" + suf_K + suf_S, N, N);
        for (int p = 0; p < N; ++p)
            for (int alpha = 0; alpha < N; ++alpha)
                Uk->set(0, p, alpha, nos.orbitals[k * N * N + p * N + alpha]);
        record("SSR NATURAL ORBITALS ACTIVE" + suf_S, Uk);

        // C * U^(k): natural orbitals expanded in AO basis.
        auto C_NO_k = std::make_shared<Matrix>(
            "SSR NATURAL ORBITALS AO" + suf_K + suf_S, nso, N);
        C_NO_k->gemm(false, false, 1.0, C_active, Uk, 0.0);
        record("SSR NATURAL ORBITALS AO" + suf_S, C_NO_k);
    }
}

void REKS::print_mo_consistency() const {
    if (!reel_.Ca_fock_transform) return;

    const int nao = Ca_->nrow();
    const int nmo = Ca_->ncol();
    double** Cp = Ca_->pointer(0);
    double** Cp_fock = reel_.Ca_fock_transform->pointer(0);

    int act_min = active_mo_indices_[0], act_max = active_mo_indices_[0];
    for (int idx : active_mo_indices_) {
        act_min = std::min(act_min, idx);
        act_max = std::max(act_max, idx);
    }
    const int mo_lo = std::max(0, act_min - 4);
    const int mo_hi = std::min(nmo - 1, act_max + 4);
    const int nshow = mo_hi - mo_lo + 1;

    outfile->Printf("\n  [MO-CONSISTENCY] Ca_ (post form_C) vs reel_.Ca_fock_transform (used for F_MO / SI):\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) {
        int mo_j = mo_lo + j;
        const char* tag = (mo_j < act_min) ? "core" : (mo_j > act_max ? "virt" : "act ");
        outfile->Printf("    %s[%4d]      ", tag, mo_j);
    }
    outfile->Printf("\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) outfile->Printf("        Ca     Cfock");
    outfile->Printf("\n");

    for (int mu = 0; mu < nao; ++mu) {
        outfile->Printf("           AO  [%4d]", mu);
        for (int j = 0; j < nshow; ++j) {
            int mo_j = mo_lo + j;
            outfile->Printf("   %+7.4f   %+7.4f", Cp[mu][mo_j], Cp_fock[mu][mo_j]);
        }
        outfile->Printf("\n");
    }
}

void REKS::print_f_reks_mo_debug() const {
    if (!reel_.F_reks_MO) return;

    const int nmo = reel_.F_reks_MO->ncol();
    double** Fp = reel_.F_reks_MO->pointer(0);

    int act_min = active_mo_indices_[0], act_max = active_mo_indices_[0];
    for (int idx : active_mo_indices_) {
        act_min = std::min(act_min, idx);
        act_max = std::max(act_max, idx);
    }
    const int mo_lo = std::max(0, act_min - 4);
    const int mo_hi = std::min(nmo - 1, act_max + 4);
    const int nshow = mo_hi - mo_lo + 1;

    outfile->Printf("\n  [F_REKS_MO] SA coupling Fock in MO basis\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) {
        int mo_j = mo_lo + j;
        const char* tag = (mo_j < act_min) ? "core" : (mo_j > act_max ? "virt" : "act ");
        outfile->Printf("  %s[%4d]", tag, mo_j);
    }
    outfile->Printf("\n");

    for (int i = 0; i < nshow; ++i) {
        int mo_i = mo_lo + i;
        const char* tag = (mo_i < act_min) ? "core" : (mo_i > act_max ? "virt" : "act ");
        outfile->Printf("           %s[%4d]", tag, mo_i);
        for (int j = 0; j < nshow; ++j) {
            int mo_j = mo_lo + j;
            outfile->Printf("   %+9.5f", Fp[mo_i][mo_j]);
        }
        outfile->Printf("\n");
    }
}

void REKS::print_si_hamiltonian_overlap(const reks::studio::Cassette& cassette,
                                        const reks::SIResult& sir) const {
    if (sir.hamiltonian.empty()) return;
    const int nsi = sir.n_states;
    if (nsi <= 0) return;

    const std::vector<int>& K_indices = cassette.K_indices;

    reks::report::print_si_matrix(sa_cassette_, "Pre-diagonalization SI Hamiltonian",
                                    sir.hamiltonian, nsi, K_indices);
    if (!sir.overlap.empty()) {
        reks::report::print_si_matrix(sa_cassette_, "SI Overlap S",
                                        sir.overlap, nsi, K_indices);
    }
}

void REKS::print_fon_table(const reks::studio::Cassette& cassette) const {
    const int n_active = static_cast<int>(active_mo_indices_.size());
    if (n_active <= 0 || !epsilon_a_) return;

    const int n_gen = cassette.n_generations();
    const auto* tpl_tab = cassette.geminal_templates();

    auto add_unique = [](std::vector<int>& v, int x) {
        if (std::find(v.begin(), v.end(), x) == v.end()) v.push_back(x);
    };

    // Distinct geminal scheme tags over every active FON generation of the
    // cassette: a tag enters if any generation activates a geminal in it.
    std::vector<int> scheme_tags;
    for (int gen = 0; gen < n_gen; ++gen)
        for (int g : cassette.geminals_active[gen])
            add_unique(scheme_tags, tpl_tab[g].scheme);
    std::sort(scheme_tags.begin(), scheme_tags.end());

    auto gen_has_tag = [&](int gen, int tag) {
        for (int g : cassette.geminals_active[gen])
            if (tpl_tab[g].scheme == tag) return true;
        return false;
    };
    auto orb_letter = [&](int p) { return reks::report::orbital_label(p); };

    // A scheme's pair partition is generation-independent (the geminal template
    // table is shared across generations); collect its distinct orbital pairs.
    auto pair_partition_label = [&](int tag) {
        std::string out;
        std::vector<std::pair<int, int>> seen;
        for (int gen = 0; gen < n_gen; ++gen) {
            for (int g : cassette.geminals_active[gen]) {
                const auto& gem = tpl_tab[g];
                if (gem.scheme != tag) continue;
                std::pair<int, int> pr{gem.orbitals[0], gem.orbitals[1]};
                if (std::find(seen.begin(), seen.end(), pr) != seen.end()) continue;
                seen.push_back(pr);
                if (!out.empty()) out += " & ";
                out += "(" + orb_letter(pr.first) + "," + orb_letter(pr.second) + ")";
            }
        }
        return out;
    };

    // Geminal -> FONs by orbital position for one (generation, scheme tag).
    // `filled[k]` flags orbitals that participate in any pair of the scheme. FONs
    // read from the global reel_.fon_state by catalog geminal index g.
    auto build_fon = [&](int gen, int tag) {
        std::vector<double> fon(n_active, 0.0);
        std::vector<int> filled(n_active, 0);
        for (int g : cassette.geminals_active[gen]) {
            const auto& tmpl = tpl_tab[g];
            if (tmpl.scheme != tag) continue;
            const int p = tmpl.orbitals[0];
            const int q = tmpl.orbitals[1];
            if (p < 0 || p >= n_active || q < 0 || q >= n_active) continue;
            const auto& fon_g = reel_.fon_state.layers[gen][g];
            fon[p] = fon_g.p;
            fon[q] = fon_g.q;
            filled[p] = 1;
            filled[q] = 1;
        }
        return std::make_pair(std::move(fon), std::move(filled));
    };

    const int label_w = 22;
    const int cell_w = 12;
    const int rule_w = label_w + cell_w * n_active + 4;
    const std::string rule(rule_w, '-');

    outfile->Printf("\n    Fractional Occupation Numbers (active orbitals)\n");
    outfile->Printf("    %s\n", rule.c_str());

    for (size_t i = 0; i < scheme_tags.size(); ++i) {
        outfile->Printf("      %-14s Scheme %d: %s\n",
                        i == 0 ? "Geminal Pairs" : "",
                        scheme_tags[i],
                        pair_partition_label(scheme_tags[i]).c_str());
    }
    outfile->Printf("    %s\n", rule.c_str());

    // Energy-rank labels (slot order), matching the orbital-energy block.
    const std::vector<std::string> rk_lab = active_orbital_labels();
    outfile->Printf("      %-14s ", "Orbital");
    for (int k = 0; k < n_active; ++k)
        outfile->Printf(" %10s ", rk_lab[k].c_str());
    outfile->Printf("\n");

    // epsilon_a_ irrep 0: REKS is C1.
    outfile->Printf("      %-14s ", "Energy (Ha)");
    for (int k = 0; k < n_active; ++k) {
        outfile->Printf(" %10.6f ", epsilon_a_->get(0, active_mo_indices_[k]));
    }
    outfile->Printf("\n");

    outfile->Printf("      %-14s ", "REKS label");
    for (int k = 0; k < n_active; ++k) {
        const std::string lab = reks::report::orbital_label(k);
        outfile->Printf(" %10s ", lab.c_str());
    }
    outfile->Printf("\n");

    for (int tag : scheme_tags) {
        for (int gen = 0; gen < n_gen; ++gen) {
            if (!gen_has_tag(gen, tag)) continue;
            auto [fon, filled] = build_fon(gen, tag);
            char header[32];
            std::snprintf(header, sizeof(header), "%c-FON (Scheme%d)",
                          reks::studio::generation_letter(gen), tag);
            outfile->Printf("      %-13s", header);
            for (int k = 0; k < n_active; ++k) {
                if (filled[k]) outfile->Printf(" %10.6f ", fon[k]);
                else           outfile->Printf(" %10s ", "--");
            }
            outfile->Printf("\n");
        }
    }

    outfile->Printf("    %s\n", rule.c_str());
}

std::shared_ptr<REKS> REKS::c1_deep_copy(std::shared_ptr<BasisSet> basis) {
    auto wfn = Wavefunction::c1_deep_copy(basis);
    auto reks_wfn = std::make_shared<REKS>(wfn, functional_, wfn->options(), wfn->psio());

    // Copy persistent REKS/RHF matrices.
    if (Ca_) {
        reks_wfn->Ca_ = Ca_subset("AO", "ALL");
        reks_wfn->Cb_ = reks_wfn->Ca_;
    }
    if (Da_) {
        reks_wfn->Da_ = Da_subset("AO");
        reks_wfn->Db_ = reks_wfn->Da_;
    }
    if (Fa_) {
        reks_wfn->Fa_ = Fa_subset("AO");
        reks_wfn->Fb_ = reks_wfn->Fa_;
    }
    if (epsilon_a_) {
        reks_wfn->epsilon_a_ = epsilon_subset_helper(epsilon_a_, nalphapi_, "AO", "ALL");
        reks_wfn->epsilon_b_ = reks_wfn->epsilon_a_;
    }

    // H_ and X_ come back empty from base construction; restore them.
    auto SO2AO = aotoso()->transpose();
    if (H_) reks_wfn->H_->remove_symmetry(H_, SO2AO);
    if (X_) reks_wfn->X_->remove_symmetry(X_, SO2AO);

    return reks_wfn;
}

// IPR delocalization penalty:
//   E_pen  = lambda * sum_i sum_A p_A(i)^2
//   p_A(i) = sum_{mu in A} Ctil[mu,i]^2,  Ctil = S^{1/2} * Ca[:, active]

void REKS::build_ipr_static_data() {
    if (!S_)
        throw PSIEXCEPTION("[IPR] S_ not allocated");
    if (nirrep_ != 1)
        throw PSIEXCEPTION("[IPR] requires c1 symmetry (nirrep_=1)");

    S_half_ = S_->clone();
    S_half_->set_name("S^{1/2} for IPR penalty");
    S_half_->power(0.5, 1.0e-12);

    int nso = basisset_->nbf();
    ao2atom_.resize(nso);
    for (int mu = 0; mu < nso; ++mu)
        ao2atom_[mu] = basisset_->function_to_center(mu);

    n_atoms_ipr_ = molecule_->natom();
    atom_to_ao_.assign(n_atoms_ipr_, std::vector<int>());
    for (int mu = 0; mu < nso; ++mu)
        atom_to_ao_[ao2atom_[mu]].push_back(mu);
}

void REKS::compute_loewdin_populations(
    std::vector<std::vector<double>>& p_A,
    std::vector<std::vector<double>>& a_A) const {
    timer_on("REKS: compute_loewdin_populations");

    int nso    = basisset_->nbf();
    int n_act  = static_cast<int>(active_mo_indices_.size());
    int npairs = n_act * (n_act - 1) / 2;

    auto Ca_act = std::make_shared<Matrix>("Ca_active", nso, n_act);
    double** Cap      = Ca_->pointer(0);
    double** Ca_act_p = Ca_act->pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int i = 0; i < n_act; ++i)
            Ca_act_p[mu][i] = Cap[mu][active_mo_indices_[i]];

    // Reuse the memo when the active columns are bit-identical to the last build.
    if (ipr_pop_Ca_act_ && ipr_pop_Ca_act_->rowdim(0) == nso &&
        ipr_pop_Ca_act_->coldim(0) == n_act) {
        double** Cached = ipr_pop_Ca_act_->pointer(0);
        bool same = true;
        for (int mu = 0; mu < nso && same; ++mu)
            for (int i = 0; i < n_act; ++i)
                if (Ca_act_p[mu][i] != Cached[mu][i]) { same = false; break; }
        if (same) {
            p_A = ipr_pop_p_A_;
            a_A = ipr_pop_a_A_;
            timer_off("REKS: compute_loewdin_populations");
            return;
        }
    }

    // W = S^{1/2}*Ca (LOWDIN -> Ctil) or S*Ca (MULLIKEN).
    auto W = std::make_shared<Matrix>("W (IPR)", nso, n_act);
    double** Wp = W->pointer(0);

    const bool use_lowdin = (ipr_method_ == "LOWDIN");
    if (use_lowdin) {
        double** Sh = S_half_->pointer(0);
        C_DGEMM('N', 'N', nso, n_act, nso,
                1.0, Sh[0], nso,
                     Ca_act_p[0], n_act,
                0.0, Wp[0], n_act);
    } else {
        double** Sp = S_->pointer(0);
        C_DGEMM('N', 'N', nso, n_act, nso,
                1.0, Sp[0], nso,
                     Ca_act_p[0], n_act,
                0.0, Wp[0], n_act);
    }

    p_A.assign(n_act, std::vector<double>(n_atoms_ipr_, 0.0));
    a_A.assign(npairs, std::vector<double>(n_atoms_ipr_, 0.0));

    for (int A = 0; A < n_atoms_ipr_; ++A) {
        for (int mu : atom_to_ao_[A]) {
            if (use_lowdin) {
                for (int i = 0; i < n_act; ++i) {
                    double wi = Wp[mu][i];
                    p_A[i][A] += wi * wi;
                }
                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    double wi = Wp[mu][i];
                    for (int j = i + 1; j < n_act; ++j) {
                        a_A[idx][A] += wi * Wp[mu][j];
                        ++idx;
                    }
                }
            } else {
                for (int i = 0; i < n_act; ++i) {
                    p_A[i][A] += Ca_act_p[mu][i] * Wp[mu][i];
                }
                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j) {
                        a_A[idx][A] += 0.5 * (Ca_act_p[mu][i] * Wp[mu][j]
                                            + Ca_act_p[mu][j] * Wp[mu][i]);
                        ++idx;
                    }
                }
            }
        }
    }

    // Closure invariant: sum_A p_A(i) = 1 for every active MO.
    for (int i = 0; i < n_act; ++i) {
        double s = 0.0;
        for (int A = 0; A < n_atoms_ipr_; ++A) s += p_A[i][A];
        if (std::abs(s - 1.0) > 1.0e-6) {
            timer_off("REKS: compute_loewdin_populations");
            throw PSIEXCEPTION(
                "[IPR] population closure failed for active MO; "
                "basis or S_half_ is corrupt");
        }
    }

    ipr_pop_Ca_act_ = Ca_act;
    ipr_pop_p_A_    = p_A;
    ipr_pop_a_A_    = a_A;
    timer_off("REKS: compute_loewdin_populations");
}

double REKS::compute_ipr_penalty_energy() const {
    if (lambda_ipr_ == 0.0) {
        last_ipr_total_ = 0.0;
        last_ipr_epen_  = 0.0;
        return 0.0;
    }
    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    double ipr = 0.0;
    for (int i = 0; i < n_act; ++i)
        for (int A = 0; A < n_atoms_ipr_; ++A)
            ipr += p_A[i][A] * p_A[i][A];

    last_ipr_total_ = ipr;
    last_ipr_epen_  = lambda_ipr_ * ipr;
    return last_ipr_epen_;
}

void REKS::add_ipr_contribution_to_F_gen(SharedMatrix F_gen) const {
    if (lambda_ipr_ == 0.0) return;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    double** Fg = F_gen->pointer(0);

    // Transpose entry [q,p] uses p_A(q), not p_A(p): the fill is asymmetric.
    // Diagonal stays zero (no shift of orbital energies).
    double gmax = 0.0;
    int idx = 0;
    for (int i = 0; i < n_act; ++i) {
        for (int j = i + 1; j < n_act; ++j) {
            int mi = active_mo_indices_[i];
            int mj = active_mo_indices_[j];
            double fij = 0.0, fji = 0.0;
            for (int A = 0; A < n_atoms_ipr_; ++A) {
                double a = a_A[idx][A];
                fij += p_A[i][A] * a;
                fji += p_A[j][A] * a;
            }
            fij *= 2.0 * lambda_ipr_;
            fji *= 2.0 * lambda_ipr_;
            Fg[mi][mj] += fij;
            Fg[mj][mi] += fji;
            double g = -2.0 * (fij - fji);
            gmax = std::max(gmax, std::abs(g));
            ++idx;
        }
    }
    last_ipr_gmax_ = gmax;
}

void REKS::add_ipr_contribution_to_hessian(
    std::vector<double>& hess, int N) const {

    if (lambda_ipr_ == 0.0) return;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    if (n_rot == 0) return;

    // IPR penalty Hessian in the orbital-rotation basis (rows/cols = active pairs
    // (p<q)):
    //   Hess[(pq),(rs)] = lambda * sum_A (H1 + H2)
    //   H1 = first-order-squared term (8 * a_pq * a_rs * Kronecker pattern)
    //   H2 = exp(K) second-order curvature term (double commutator)
    // M_A(i,j) below unifies the two population kinds: p_A on the diagonal, a_A
    // off-diagonal.

    // Pair index for i<j on a flat upper-triangle row-major layout.
    auto pidx = [n_act](int i, int j) {
        return i * n_act - i * (i + 1) / 2 + (j - i - 1);
    };
    auto Mget = [&](int A, int i, int j) -> double {
        if (i == j) return p_A[i][A];
        return (i < j) ? a_A[pidx(i, j)][A] : a_A[pidx(j, i)][A];
    };

    for (int p = 0; p < n_act; ++p) {
        for (int q = p + 1; q < n_act; ++q) {
            int row = pidx(p, q);
            for (int r = 0; r < n_act; ++r) {
                for (int s = r + 1; s < n_act; ++s) {
                    int col = pidx(r, s);
                    if (col < row) continue;

                    double H1 = 0.0, H2 = 0.0;
                    for (int A = 0; A < n_atoms_ipr_; ++A) {
                        double apq = a_A[pidx(p, q)][A];
                        double ars = a_A[pidx(r, s)][A];

                        // H^{(1)} = 8 * a_pq * a_rs * (d_pr + d_qs - d_ps - d_qr)
                        double sign = static_cast<double>(
                            (p == r) - (p == s) + (q == s) - (q == r));
                        H1 += 8.0 * apq * ars * sign;

                        // H^{(2)}, the exp(K) second-order term
                        // sum_i P^{ii} ([[P,E_pq],E_rs] + [[P,E_rs],E_pq])^{ii}: the
                        // double commutator symmetrized over both orderings of the
                        // rotation pair. G1 is the (r,s) ordering, G2 the (p,q)
                        // ordering; G1 == G2 when (p,q) == (r,s).
                        //   G1 = d_ps M(r,q) - d_pr M(s,q) + d_qs M(p,r) - d_qr M(p,s)
                        //   G2 = d_sq M(r,p) + d_rq M(p,s) - d_sp M(r,q) - d_rp M(q,s)
                        double G1 = 0.0;
                        if (p == s) G1 += Mget(A, r, q);
                        if (p == r) G1 -= Mget(A, s, q);
                        if (q == s) G1 += Mget(A, p, r);
                        if (q == r) G1 -= Mget(A, p, s);

                        double G2 = 0.0;
                        if (s == q) G2 += Mget(A, r, p);
                        if (r == q) G2 += Mget(A, p, s);
                        if (s == p) G2 -= Mget(A, r, q);
                        if (r == p) G2 -= Mget(A, q, s);

                        H2 += 2.0 * G1 * (p_A[q][A] - p_A[p][A])
                            + 2.0 * G2 * (p_A[s][A] - p_A[r][A]);
                    }

                    double Hpq_rs = lambda_ipr_ * (H1 + H2);
                    hess[row * N + col] += Hpq_rs;
                    if (row != col)
                        hess[col * N + row] += Hpq_rs;
                }
            }
        }
    }
}

void REKS::ipr_hessian_diag_aa(std::vector<double>& diag_out) const {
    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    diag_out.assign(n_rot, 0.0);
    if (lambda_ipr_ == 0.0 || n_rot == 0) return;

    // N = n_rot packs the active-active Hessian block densely; [idx][idx] is
    // then the per-pair IPR curvature.
    std::vector<double> H(static_cast<size_t>(n_rot) * n_rot, 0.0);
    add_ipr_contribution_to_hessian(H, n_rot);
    for (int idx = 0; idx < n_rot; ++idx)
        diag_out[idx] = H[static_cast<size_t>(idx) * n_rot + idx];
}

void REKS::print_ipr_iteration_diagnostic(int iter, double g_orb_max) const {
    int n_act = static_cast<int>(active_mo_indices_.size());

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);
    double ipr_tot = 0.0;
    for (int i = 0; i < n_act; ++i)
        for (int A = 0; A < n_atoms_ipr_; ++A)
            ipr_tot += p_A[i][A] * p_A[i][A];
    last_ipr_total_ = ipr_tot;

    double ipr_can_ref = (n_atoms_ipr_ > 0)
                         ? static_cast<double>(n_act) / n_atoms_ipr_
                         : 0.0;
    double ipr_loc_ref = 0.5 * static_cast<double>(n_act);
    double threshold   = 0.5 * (ipr_can_ref + ipr_loc_ref);
    const char* basin  = (ipr_tot < threshold) ? "CAN" : "LOC";

    double lam   = lambda_ipr_;
    double E_pen = lam * ipr_tot;
    double gmax  = last_ipr_gmax_;
    double ratio = (g_orb_max > 1e-15) ? (gmax / g_orb_max) : 0.0;

    outfile->Printf(
        "  [IPR] iter=%d lambda=%.3e IPR=%.4f Epen=%.3e "
        "|g|max=%.3e g/gSA=%.2f basin=%s(can=%.3f loc=%.3f)\n",
        iter, lam, ipr_tot, E_pen, gmax, ratio,
        basin, ipr_can_ref, ipr_loc_ref);

    if (catalog_.data) {
        auto n_fon_vec = n_fon_vector();
        auto m_fon_vec = m_fon_vector();
        outfile->Printf("  [IPR] iter=%d n-FON=(", iter);
        for (size_t k = 0; k < n_fon_vec.size(); ++k)
            outfile->Printf("%.6f%s", n_fon_vec[k],
                            k + 1 < n_fon_vec.size() ? ", " : "");
        outfile->Printf(") m-FON=(");
        for (size_t k = 0; k < m_fon_vec.size(); ++k)
            outfile->Printf("%.6f%s", m_fon_vec[k],
                            k + 1 < m_fon_vec.size() ? ", " : "");
        outfile->Printf(")\n");
    }

    if (reks_debug_ >= 2 && catalog_.data) {
        std::vector<int> mo_to_unit(n_act, -1);
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active[0].size()); ++u) {
            int g = sa_cassette_.geminals_active[0][u];
            for (int orb : sa_cassette_.geminal_templates()[g].orbitals) mo_to_unit[orb] = u;
        }
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                double g = 0.0;
                for (int A = 0; A < n_atoms_ipr_; ++A)
                    g += (p_A[j][A] - p_A[i][A]) * a_A[idx][A];
                g *= 4.0 * lam;
                bool intra = (mo_to_unit[i] >= 0 &&
                              mo_to_unit[i] == mo_to_unit[j]);
                outfile->Printf(
                    "    [IPR] iter=%d pair(%d,%d) %s g=%.3e\n",
                    iter, active_mo_indices_[i], active_mo_indices_[j],
                    intra ? "intra" : "cross", g);
                ++idx;
            }
        }
    }

    // Warn only if penalty dominates SA pull (ratio>10) AND |g_IPR| is
    // SCF-relevant (>1e-3 Ha) -- the absolute gate suppresses false alarms
    // near convergence where g_SA -> 0.
    if (ratio > 10.0 && gmax > 1.0e-3) {
        outfile->Printf(
            "  [IPR] WARNING iter=%d: g_IPR=%.3e > 10x g_SA -- "
            "penalty may over-bias SCF.\n",
            iter, gmax);
    }
}

// IPR basin guard: IPR rising across three consecutive iterations, with the IPR past drift_lim,
// means the accelerator is crossing the basin divide.
//   can_ref = n_act / n_atoms   (IPR of fully delocalized active MOs)
//   loc_ref = n_act / 2         (IPR of active MOs each localized on 2 atoms)
bool REKS::ipr_basin_guard_prestep() {
    bool ipr_guard_fires = false;
    if (lambda_ipr_ > 0.0 && n_atoms_ipr_ > 0 && ipr_prevprev_ > 0.0 && !ipr_guard_disabled_) {
        int    n_act_g   = static_cast<int>(active_mo_indices_.size());
        double can_ref   = static_cast<double>(n_act_g) / n_atoms_ipr_;
        double loc_ref   = 0.5 * static_cast<double>(n_act_g);
        double midpoint  = 0.5 * (can_ref + loc_ref);
        double drift_lim = can_ref + 0.6 * (midpoint - can_ref);

        bool rising_3 = (ipr_prevprev_ < ipr_prev_) && (ipr_prev_ < last_ipr_total_);
        bool in_zone  = (last_ipr_total_ > drift_lim);
        ipr_guard_fires = rising_3 && in_zone;
    }

    // Streak fail-safe: STREAK_LIMIT fires with no net IPR drop => basin unreachable, disable.
    constexpr int STREAK_LIMIT = 10;
    if (ipr_guard_fires) {
        if (ipr_guard_streak_ == 0) ipr_guard_streak_start_ipr_ = last_ipr_total_;
        ipr_guard_streak_++;
        if (ipr_guard_streak_ >= STREAK_LIMIT && last_ipr_total_ >= ipr_guard_streak_start_ipr_) {
            ipr_guard_disabled_ = true;
            ipr_guard_fires     = false;
            if (reks_debug_ >= 1)
                outfile->Printf(
                    "  [IPR-GUARD] iter=%d DISABLED: fired %d iters, IPR %.4f -> %.4f no net "
                    "decrease. Target basin unreachable from this trajectory; letting SCF converge "
                    "on its natural basin.\n",
                    iteration_, ipr_guard_streak_, ipr_guard_streak_start_ipr_, last_ipr_total_);
        }
    } else {
        ipr_guard_streak_           = 0;
        ipr_guard_streak_start_ipr_ = -1.0;
    }

    if (ipr_guard_fires && reks_debug_ >= 1)
        outfile->Printf(
            "  [IPR-GUARD] iter=%d trigger: IPR rising %.4f -> %.4f -> %.4f, in transition zone; "
            "flushing DIIS history and using the raw base map\n",
            iteration_, ipr_prevprev_, ipr_prev_, last_ipr_total_);

    ipr_prevprev_ = ipr_prev_;
    ipr_prev_     = last_ipr_total_;
    return ipr_guard_fires;
}

void REKS::print_ipr_final_diagnostic() const {
    if (lambda_ipr_ == 0.0) return;

    int n_act = static_cast<int>(active_mo_indices_.size());
    double ipr_can_ref = (n_atoms_ipr_ > 0)
                         ? static_cast<double>(n_act) / n_atoms_ipr_
                         : 0.0;
    double ipr_loc_ref = 0.5 * static_cast<double>(n_act);

    outfile->Printf("\n  === REKS IPR Penalty Final ===\n");
    outfile->Printf("  [IPR] final: IPR_total=%.4f  (can_ref=%.3f, "
                    "loc_ref=%.3f)\n",
                    last_ipr_total_, ipr_can_ref, ipr_loc_ref);
    outfile->Printf("  [IPR] final: E_pen=%.6e Ha (lambda=%.3e)\n",
                    lambda_ipr_ * last_ipr_total_, lambda_ipr_);
    const char* verdict =
        (last_ipr_total_ < 0.5 * (ipr_loc_ref + ipr_can_ref))
        ? "CANONICAL" : "LOCALIZED (WARNING)";
    outfile->Printf("  [IPR] final: basin verdict = %s\n", verdict);
}

// [TIME] logging helpers. Sub-stages nest inside top-level stages -- the
// breakdown is NOT a disjoint partition.

namespace {

const char* const kScfStageOrder[] = {
    "form_G",       "build_sa_focks",        "compute_sa_energies",
    "compute_weighting_factors",
    "form_F",       "build_generalized_fock",
    "form_C",       "combined_step",         "form_C_read_guess_update",
    "form_D",       "build_base_densities",
    "gvb_fon_step",
    "jk_compute_sa", "jk_compute_sad",
    "xc_compute_sa_rv", "xc_compute_sa_uv", "xc_compute_sad",
};

const char* const kPostScfStageOrder[] = {
    "compute_si",        "fon_relax",         "compute_SI_energies",
    "state_properties",  "state_natural",     "build_diabatic_rdm",
    "jk_compute_active_eri", "xc_compute_si",
};

const char* const kJkSubstages[] = {
    "jk_compute_sa", "jk_compute_sad", "jk_compute_active_eri",
};
const char* const kXcSubstages[] = {
    "xc_compute_sa_rv", "xc_compute_sa_uv", "xc_compute_sad", "xc_compute_si",
};

double sum_keys(const std::map<std::string, double>& bucket,
                const char* const* keys, std::size_t n) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        auto it = bucket.find(keys[i]);
        if (it != bucket.end()) s += it->second;
    }
    return s;
}

void print_breakdown(const std::map<std::string, double>& bucket,
                     const char* const* keys, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) {
        auto it = bucket.find(keys[i]);
        if (it == bucket.end() || it->second <= 0.0) continue;
        outfile->Printf("  %s=%.3fms", keys[i], it->second * 1000.0);
    }
}

}  // anonymous namespace

void REKS::log_iter_timings_(int iter, double iter_total_seconds) const {
    outfile->Printf("[TIME] iter=%d  total=%.3fms", iter, iter_total_seconds * 1000.0);
    print_breakdown(scf_iter_times_,
                    kScfStageOrder,
                    sizeof(kScfStageOrder) / sizeof(kScfStageOrder[0]));
    outfile->Printf("\n");
}

void REKS::log_scf_summary_() const {
    double scf_total = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - scf_start_time_)
                           .count();
    outfile->Printf("[TIME] SCF SUMMARY  iters=%d  total=%.3fs", n_iters_logged_, scf_total);
    for (auto key : kScfStageOrder) {
        auto it = scf_total_times_.find(key);
        if (it == scf_total_times_.end() || it->second <= 0.0) continue;
        outfile->Printf("  %s=%.3fs", key, it->second);
    }
    outfile->Printf("\n");
    log_jk_xc_summary_("SCF SUMMARY", scf_total_times_, scf_total);
}

void REKS::log_post_scf_summary_(const char* phase_label) const {
    // total = wall span since post-SCF start; stages below are nested and do not sum to it.
    double total = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - post_scf_start_time_)
                       .count();
    outfile->Printf("[TIME] POST-SCF (%s done)  total=%.3fms", phase_label, total * 1000.0);
    print_breakdown(post_scf_times_,
                    kPostScfStageOrder,
                    sizeof(kPostScfStageOrder) / sizeof(kPostScfStageOrder[0]));
    outfile->Printf("\n");
    log_jk_xc_summary_(phase_label, post_scf_times_, total);
}

void REKS::log_jk_xc_summary_(const char* phase_label,
                              const std::map<std::string, double>& bucket,
                              double phase_total_seconds) const {
    const std::size_t n_jk = sizeof(kJkSubstages) / sizeof(kJkSubstages[0]);
    const std::size_t n_xc = sizeof(kXcSubstages) / sizeof(kXcSubstages[0]);
    const double t_jk = sum_keys(bucket, kJkSubstages, n_jk);
    const double t_xc = sum_keys(bucket, kXcSubstages, n_xc);
    const double t_total = (phase_total_seconds > 0.0) ? phase_total_seconds : (t_jk + t_xc);
    const double t_other = std::max(0.0, t_total - t_jk - t_xc);
    auto pct = [t_total](double v) -> double {
        return (t_total > 0.0) ? (100.0 * v / t_total) : 0.0;
    };
    outfile->Printf("[TIME] %s f_jk/f_xc  total=%.3fs  jk=%.3fs (%.1f%%)  xc=%.3fs (%.1f%%)  other=%.3fs (%.1f%%)\n",
                    phase_label, t_total, t_jk, pct(t_jk), t_xc, pct(t_xc), t_other, pct(t_other));
    if (t_jk > 0.0) {
        outfile->Printf("[TIME] %s   jk: ", phase_label);
        for (std::size_t i = 0; i < n_jk; ++i) {
            auto it = bucket.find(kJkSubstages[i]);
            if (it == bucket.end() || it->second <= 0.0) continue;
            outfile->Printf(" %s=%.3fs", kJkSubstages[i], it->second);
        }
        outfile->Printf("\n");
    }
    if (t_xc > 0.0) {
        outfile->Printf("[TIME] %s   xc: ", phase_label);
        for (std::size_t i = 0; i < n_xc; ++i) {
            auto it = bucket.find(kXcSubstages[i]);
            if (it == bucket.end() || it->second <= 0.0) continue;
            outfile->Printf(" %s=%.3fs", kXcSubstages[i], it->second);
        }
        outfile->Printf("\n");
    }
}

std::vector<std::string> REKS::get_iter_accel_labels() const {
    std::vector<std::string> labels;
    if (iteration_ <= 0) return labels;

    if (ctrl_state_.is_active()) {
        if (diis_formulation_ != DIISFormulation::ORBITAL) {
            labels.emplace_back("CFM-GVB-DIIS");
        } else if (orbital_runtime_active_) {
            labels.emplace_back("ORB-GVB-DIIS");
        } else {
            labels.emplace_back("CFM-GVB-DIIS");
        }
    } else if (use_trah_) {
        labels.emplace_back("TRAH");
    } else if (use_plain_) {
        labels.emplace_back("PLAIN");
    }
    if (kdiis_active_) {
        labels.emplace_back("kDIIS");
    }
    return labels;
}

}  // namespace scf
}  // namespace psi
