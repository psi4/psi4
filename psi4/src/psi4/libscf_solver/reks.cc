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
#include <numeric>
#include <set>
#include <chrono>
#include <tuple>
#include <cstdio>

namespace psi {
namespace scf {

namespace {

// RAII wall-time accumulator for [TIME] log output. nullptr bucket -> no-op.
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

// Default SA pool (host policy) as config names; resolved to K by name so the
// default survives codegen renumbering. Used when SA_REKS_CONFIGS is unset.
std::vector<std::string> default_sa_config_names(const reks::studio::Catalog& s) {
    using reks::studio::Variant;
    switch (s.variant) {
        case Variant::Reks22_Scheme0_Spin0: return {"PPS1", "OSS1"};
        case Variant::Reks44_Scheme0_Spin0: return {"PPS1", "OSS1", "OSS2"};
        case Variant::Reks44_Scheme1_Spin0: return {"PPS1", "OSS1", "OSS2"};
        case Variant::Reks66_Scheme0_Spin0: return {"PPS1", "OSS1", "OSS2", "OSS3"};
    }
    throw PSIEXCEPTION("default_sa_config_names: unknown Catalog::variant");
}

// Returns true iff user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

// Returns the Data entry for whichever alias the user set; throws if both
// were set. Caller is responsible for checking alias_changed() first;
// otherwise primary's (default-valued) Data is returned.
Data& read_alias(Options& opts,
                 const std::string& primary,
                 const std::string& alias) {
    const bool p = opts[primary].has_changed();
    const bool a = opts[alias].has_changed();
    if (p && a) {
        throw PSIEXCEPTION("REKS input: specify only one of '" + primary +
                           "' and '" + alias + "' (both set).");
    }
    return a ? opts[alias] : opts[primary];
}

// One config-pool array (flat SA list or one SI row) -> global K indices.
// Element is a name (resolved) or an int index. Range/dup checked downstream.
std::vector<int> parse_config_indices(Data& arr, const reks::studio::Catalog& cat) {
    std::vector<int> out;
    const int n = static_cast<int>(arr.size());
    out.reserve(n);
    for (int i = 0; i < n; ++i) {
        const std::string t = arr[i].type();
        if (t == "string" || t == "istring") {
            out.push_back(reks::studio::config_index_by_name(cat, arr[i].to_string()));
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

        outfile->Printf("\n  REKS: Initialized UV potential for spin-polarized XC\n");
        outfile->Printf("        Functional: %s -> %s (polarized)\n", functional_->name().c_str(),
                        polarized_functional_->name().c_str());
        outfile->Printf("  REKS: Initialized RV potential for closed-shell XC on Da_\n");
    } else {
        outfile->Printf("\n  REKS: WARNING - functional does not need XC, uv_potential_ not created!\n");
    }
}

void REKS::save_density_and_energy() { Dold_->copy(Da_); }

double REKS::compute_initial_E() { return nuclearrep_ + Da_->vector_dot(H_); }

void REKS::damping_update(double damp) {
    Da_->scale(1.0 - damp);
    Da_->axpy(damp, Dold_);
}

void REKS::complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                   int n_loaded, int h) {
    const int nso = C->rowspi()[h];
    const int nmo = C->colspi()[h];
    if (n_loaded >= nmo) return;
    if (!S || !X) {
        throw PSIEXCEPTION(
            "REKS::complete_orbital_basis: S_ or X_ is null at guess time");
    }

    double** Cp = C->pointer(h);
    double** Sp = S->pointer(h);
    double** Xp = X->pointer(h);

    // SC[k][mu] = sum_nu S[mu, nu] * C[nu, k], grown column-by-column.
    std::vector<std::vector<double>> SC(nmo, std::vector<double>(nso, 0.0));
    auto recompute_SC = [&](int k) {
        for (int mu = 0; mu < nso; ++mu) {
            double acc = 0.0;
            for (int nu = 0; nu < nso; ++nu) acc += Sp[mu][nu] * Cp[nu][k];
            SC[k][mu] = acc;
        }
    };
    for (int k = 0; k < n_loaded; ++k) recompute_SC(k);

    int x_cursor = 0;
    constexpr double FILL_TOL = 1.0e-8;

    for (int j = n_loaded; j < nmo; ++j) {
        bool placed = false;

        while (!placed && x_cursor < X->colspi()[h]) {
            for (int mu = 0; mu < nso; ++mu) Cp[mu][j] = Xp[mu][x_cursor];
            ++x_cursor;

            // Modified Gram-Schmidt with double-pass against cols 0..j-1.
            for (int pass = 0; pass < 2; ++pass) {
                for (int k = 0; k < j; ++k) {
                    double ov = 0.0;
                    for (int mu = 0; mu < nso; ++mu) ov += SC[k][mu] * Cp[mu][j];
                    if (ov == 0.0) continue;
                    for (int mu = 0; mu < nso; ++mu) Cp[mu][j] -= ov * Cp[mu][k];
                }
            }

            double sq = 0.0;
            for (int mu = 0; mu < nso; ++mu) {
                double sx = 0.0;
                for (int nu = 0; nu < nso; ++nu) sx += Sp[mu][nu] * Cp[nu][j];
                sq += Cp[mu][j] * sx;
            }
            if (sq > FILL_TOL) {
                double inv = 1.0 / std::sqrt(sq);
                for (int mu = 0; mu < nso; ++mu) Cp[mu][j] *= inv;
                recompute_SC(j);
                placed = true;
            }
        }

        if (!placed) {
            throw PSIEXCEPTION(
                "REKS::complete_orbital_basis: ran out of canonical-orthogonalizer "
                "columns before filling Ca_. Possible degenerate AO basis.");
        }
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
        int ncols = std::min(guess_Ca_->colspi()[h], nmopi_[h]);
        n_loaded_a[h] = ncols;
        for (int i = 0; i < ncols; ++i) {
            C_DCOPY(nsopi_[h],
                    &guess_Ca_->pointer(h)[0][i], guess_Ca_->colspi()[h],
                    &Ca_->pointer(h)[0][i],      nmopi_[h]);
        }
    }

    int n_loaded_b[8] = {0};
    if (single_orb) {
        Cb_ = Ca_;
    } else {
        for (int h = 0; h < nirrep_; ++h) {
            int ncols = std::min(guess_Cb_->colspi()[h], nmopi_[h]);
            n_loaded_b[h] = ncols;
            for (int i = 0; i < ncols; ++i) {
                C_DCOPY(nsopi_[h],
                        &guess_Cb_->pointer(h)[0][i], guess_Cb_->colspi()[h],
                        &Cb_->pointer(h)[0][i],      nmopi_[h]);
            }
        }
    }

    for (int h = 0; h < nirrep_; ++h) {
        if (n_loaded_a[h] >= nmopi_[h]) continue;
        complete_orbital_basis(Ca_, S_, X_, n_loaded_a[h], h);
    }
    if (!single_orb) {
        for (int h = 0; h < nirrep_; ++h) {
            if (n_loaded_b[h] >= nmopi_[h]) continue;
            complete_orbital_basis(Cb_, S_, X_, n_loaded_b[h], h);
        }
    }

    if (guess_fon_ && catalog_.data) {
        const int n_fon = static_cast<int>(sa_cassette_.n_geminals_active.size());
        const int rows = guess_fon_->nrow();
        const int cols = guess_fon_->ncol();
        const int got = rows * cols;
        if (got == n_fon) {
            constexpr double fon_bnd_margin = 1e-8;
            double** Gp = guess_fon_->pointer(0);
            outfile->Printf("  REKS READ: restoring FON from saved wavefunction:\n");
            for (int k = 0; k < n_fon; ++k) {
                double f_raw = (rows == 1) ? Gp[0][k] : Gp[k][0];
                double f = f_raw;
                bool clamped = false;
                if (f >= 2.0 - fon_bnd_margin) {
                    f = 2.0 - fon_bnd_margin;
                    clamped = true;
                }
                if (f <= 0.0 + fon_bnd_margin) {
                    f = 0.0 + fon_bnd_margin;
                    clamped = true;
                }
                reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]] = {f, 2.0 - f};
                if (clamped) {
                    outfile->Printf("    f[%d] = %.12f  (clamped from %.12f)\n", k, f, f_raw);
                } else {
                    outfile->Printf("    f[%d] = %.12f\n", k, f);
                }
            }
        } else {
            outfile->Printf(
                "  REKS READ: WARNING -- guess_fon_ size %d does not match active n-FON count %d; "
                "using default FON=1.0 (active-active freeze in form_C will be DISABLED).\n",
                got, n_fon);
            guess_fon_.reset();
        }
    }

    if (reks_debug_ >= 1) {
        const int n_fon = catalog_.data ? static_cast<int>(sa_cassette_.n_geminals_active.size()) : 0;
        outfile->Printf("  [READ_DBG] REKS::guess() post-restore FON:");
        for (int k = 0; k < n_fon; ++k) {
            outfile->Printf(" f%d=%.15f", k, reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]].p);
        }
        outfile->Printf(" (guess_fon_=%s)\n", guess_fon_ ? "SET" : "nullptr");
    }

    if (guess_m_fon_ && catalog_.data) {
        const int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
        const int rows = guess_m_fon_->nrow();
        const int cols = guess_m_fon_->ncol();
        const int got = rows * cols;
        if (got == n_mfon) {
            constexpr double fon_bnd_margin = 1e-8;
            double** Gp = guess_m_fon_->pointer(0);
            outfile->Printf("  REKS READ: restoring m-FON from saved wavefunction:\n");
            for (int k = 0; k < n_mfon; ++k) {
                double f_raw = (rows == 1) ? Gp[0][k] : Gp[k][0];
                double f = f_raw;
                bool clamped = false;
                if (f >= 2.0 - fon_bnd_margin) {
                    f = 2.0 - fon_bnd_margin;
                    clamped = true;
                }
                if (f <= 0.0 + fon_bnd_margin) {
                    f = 0.0 + fon_bnd_margin;
                    clamped = true;
                }
                reel_.fon_state.m_fons[sa_cassette_.m_geminals_active[k]] = {f, 2.0 - f};
                if (clamped) {
                    outfile->Printf("    m[%d] = %.12f  (clamped from %.12f)\n", k, f, f_raw);
                } else {
                    outfile->Printf("    m[%d] = %.12f\n", k, f);
                }
            }
        } else {
            outfile->Printf(
                "  REKS READ: WARNING -- guess_m_fon_ size %d does not match n_m_geminals %d; "
                "falling back to default m-FON=1.0.\n",
                got, n_mfon);
            guess_m_fon_.reset();
        }
    }

    if (reks_debug_ >= 1 && catalog_.data) {
        const int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
        if (n_mfon > 0) {
            outfile->Printf("  [READ_DBG] REKS::guess() post-restore m-FON:");
            for (int k = 0; k < n_mfon; ++k) {
                outfile->Printf(" m%d=%.15f", k, reel_.fon_state.m_fons[sa_cassette_.m_geminals_active[k]].p);
            }
            outfile->Printf(" (guess_m_fon_=%s)\n", guess_m_fon_ ? "SET" : "nullptr");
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
        // Diagnostic only (feeds the warning below, no side effects); the BLAS
        // triplet keeps it O(nso^3) instead of a naive O(nso^4) element loop.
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
            outfile->Printf("  REKS READ: WARNING -- loaded Ca is NOT orthonormal "
                            "in current AO metric:\n");
            outfile->Printf("    max|diag(C^T S C) - 1| = %.3e\n", max_diag_err);
            outfile->Printf("    max|offdiag(C^T S C)|  = %.3e\n", max_offdiag);
            outfile->Printf("    This indicates a guess loaded from a different geometry\n"
                            "    without basis_projection. Convergence may be degraded.\n");
        } else if (reks_debug_ >= 1) {
            outfile->Printf("  [READ_DBG] REKS::guess() orthonormality check: "
                            "max|diag-1|=%.2e  max|off|=%.2e (OK)\n",
                            max_diag_err, max_offdiag);
        }
    }

    format_guess();
    form_D();
    iteration_ = -1;
    double guess_E = compute_initial_E();
    (void)guess_E;
}

void REKS::form_V() {
    if (!rv_potential_) return;

    rv_potential_->set_D({Da_});
    rv_potential_->compute_V({Va_});  // Vb_ aliases Va_
}

void REKS::finalize() {
    // Converged numeric form of the header's E[SA-REKS] equation, printed right
    // after the Energetics block (finalize runs after scf_print_energies).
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

    reel_.lagrangians_frozen = true;

    // Persist n/m-FON and active-space metadata for READ-guess restart.
    if (catalog_.data) {
        const int n_fon = static_cast<int>(sa_cassette_.n_geminals_active.size());
        auto fon_mat = std::make_shared<Matrix>("REKS FON", 1, n_fon);
        auto fon_meta = std::make_shared<Matrix>("REKS FON META", 3, n_fon);
        for (int k = 0; k < n_fon; ++k) {
            const int g = sa_cassette_.n_geminals_active[k];
            const auto& tmpl = sa_cassette_.n_geminal_templates()[g];
            fon_mat->set(0, k, reel_.fon_state.n_fons[g].p);
            fon_meta->set(0, 0, k, static_cast<double>(tmpl.scheme));
            fon_meta->set(0, 1, k, static_cast<double>(tmpl.orbitals[0]));
            fon_meta->set(0, 2, k, static_cast<double>(tmpl.orbitals[1]));
        }
        set_array_variable("REKS FON", fon_mat);
        set_array_variable("REKS FON META", fon_meta);

        const int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
        if (n_mfon > 0) {
            auto m_fon_mat = std::make_shared<Matrix>("REKS M_FON", 1, n_mfon);
            auto m_fon_meta = std::make_shared<Matrix>("REKS M_FON META", 3, n_mfon);
            for (int k = 0; k < n_mfon; ++k) {
                const int g = sa_cassette_.m_geminals_active[k];
                const auto& tmpl = sa_cassette_.m_geminal_templates()[g];
                m_fon_mat->set(0, k, reel_.fon_state.m_fons[g].p);
                m_fon_meta->set(0, 0, k, static_cast<double>(tmpl.scheme));
                m_fon_meta->set(0, 1, k, static_cast<double>(tmpl.orbitals[0]));
                m_fon_meta->set(0, 2, k, static_cast<double>(tmpl.orbitals[1]));
            }
            set_array_variable("REKS M_FON", m_fon_mat);
            set_array_variable("REKS M_FON META", m_fon_meta);
        }
        set_scalar_variable("REKS N ACTIVE ELECTRONS",
                            static_cast<double>(sa_cassette_.n_electrons()));
        set_scalar_variable("REKS N ACTIVE ORBITALS",
                            static_cast<double>(sa_cassette_.n_active_orbitals()));
        set_scalar_variable("REKS SCHEME",
                            static_cast<double>(sa_cassette_.scheme()));
        set_scalar_variable("REKS G",
                            static_cast<double>(sa_cassette_.n_orbitals_per_geminal()));
        set_scalar_variable("REKS W_PPS",
                            sa_cassette_.w_configs[sa_cassette_.config_index_by_name("PPS1")]);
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
            outfile->Printf("  REKS SAVE: persisted FON vector (n=%d, m=%d) and active-space metadata\n",
                            n_fon, n_mfon);
        }
    }

    if (!si_cassettes_.empty()) {
        {
            // Entry i = the cassette's position in SI_REKS_CONFIGS (0..N-1).
            // Keys the per-state "<BASE> K=<i>" variables; unique by construction,
            // addressable by list position.
            const int N = static_cast<int>(si_cassettes_.size());
            auto list = std::make_shared<Matrix>("SSR SI LIST", 1, N);
            for (int i = 0; i < N; ++i)
                list->set(0, 0, i, static_cast<double>(i));
            set_array_variable("SSR SI LIST", list);
        }

        si_computed_ = false;
        compute_si();  // populates si_results_ for every cassette in si_cassettes_

        bool mo_consistency_printed = false;
        for (size_t i = 0; i < si_cassettes_.size(); ++i) {
            const reks::studio::Cassette& cassette = si_cassettes_[i];
            const reks::SIResult&         sir      = si_results_[i];
            // Cassette position in SI_REKS_CONFIGS; keys the per-state "K=<pos>"
            // wfn variables, unique and addressable by index.
            const int si_cassette_pos = static_cast<int>(i);

            // Diabatic 1-RDM tensor: built once and shared by every PostSCF
            // consumer (properties/adiabatic, wfn variables, natural orbitals).
            std::vector<double> rho_diab;
            if (reks::studio::has_diabatic_rdm(catalog_.variant))
                rho_diab = reks::rdm::diabatic(reel_, cassette);

            SIProperties props = compute_state_properties(cassette, sir, rho_diab);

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

                // Per-cassette pair_eris over all canonical active orbital pairs
                // (k<l). The full set covers any (p,q,s,t) pq printed in the
                // lagrangian/ERI table.
                reks::ActiveEriTiles pair_eris_for_print;
                const int n_act_for_print = static_cast<int>(active_mo_indices_.size());
                if (n_act_for_print >= 2) {
                    std::vector<std::pair<int,int>> full_pairs;
                    full_pairs.reserve(static_cast<size_t>(n_act_for_print) * (n_act_for_print - 1) / 2);
                    for (int p = 0; p < n_act_for_print; ++p)
                        for (int q = p + 1; q < n_act_for_print; ++q) full_pairs.emplace_back(p, q);
                    pair_eris_for_print = compute_active_mo_eri(active_mo_indices_, full_pairs);
                }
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

    int nmo = nsopi_[0];
    int n_active = sa_cassette_.n_active_orbitals();

    if (!F_gen_workspace_ || F_gen_workspace_->rowdim(0) != nmo ||
        F_gen_workspace_->coldim(0) != nmo) {
        F_gen_workspace_ = std::make_shared<Matrix>("Generalized Fock", nmo, nmo);
    }
    // Single-writer workspace: only F_gen_workspace_ and (when GVB-DIIS in form_F
    // has aimed it here) F_gen_ may hold the SharedMatrix; extra refs would be silently overwritten.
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

    // Iterate the SA cassette's active microstates (global L).
    for (int L : sa_cassette_.microstates()) {
        double C_L = reel_.C_L[L];

        if (std::abs(C_L) < 1e-14) continue;

        // Active rows from the compact store (row a_idx = MO active_mo_indices_[a_idx]).
        double** Farows_a = reel_.F_MO_arows_a_L[L]->pointer(0);
        double** Farows_b = reel_.F_MO_arows_b_L[L]->pointer(0);

        // Active rows: occupations depend on microstate L.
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
        // Grid-direct E1: Sum_L C_L (V_xc_a^L + V_xc_b^L) was accumulated as a single
        // AO back-projection by build_microstate_xc (reel_.V_acc_xc_{a,b}), using the same
        // reel_.C_L refreshed at the top of build_sa_focks. No per-L AO V_xc to sum here.
        F_acc_AO->add(reel_.V_acc_xc_a);
        F_acc_AO->add(reel_.V_acc_xc_b);
    }

    // AO -> MO: F_acc_MO = C^T F_acc_AO C (single transform, both spins folded in).
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    const int N  = Ca->rowspi()[0];
    const int Mn = Ca->colspi()[0];
    double** Cp  = Ca->pointer(0);
    double** Tp  = reel_.temp_buffer->pointer(0);
    double** Aap = F_acc_AO->pointer(0);
    double** Amp = reel_.F_acc_MO->pointer(0);
    C_DGEMM('N', 'N', N, N, N, 1.0, Aap[0], N, Cp[0], Mn, 0.0, Tp[0], N);
    C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0, Amp[0], N);

    timer_off("REKS: build_F_acc_MO");
}

double REKS::compute_full_gradient_norm(SharedMatrix F_gen) const {
    double** Fg = F_gen->pointer(0);
    int nmo = nsopi_[0];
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

    // Distinct pairing schemes present in the active n-geminals. Each scheme is a
    // complete geminal partition of the active orbitals, so it defines one
    // occupation per orbital. A single occupation-per-orbital vector is only
    // well-defined when one scheme is active (built in the one-scheme branch
    // below); with several (e.g. PPS1 + PPS2 in the SA pool) an orbital carries a
    // distinct occupation per scheme and the table splits into one column per scheme.
    std::vector<int> schemes;
    for (int g : sa_cassette_.n_geminals_active) {
        const int s = sa_cassette_.n_geminal_templates()[g].scheme;
        if (std::find(schemes.begin(), schemes.end(), s) == schemes.end())
            schemes.push_back(s);
    }
    std::sort(schemes.begin(), schemes.end());
    const int n_scheme = static_cast<int>(schemes.size());

    std::vector<std::pair<double, int>> orb_e(nmo);
    for (int a = 0; a < nmo; ++a) orb_e[a] = std::make_pair(epsilon_a_->get(h, a), a);
    std::sort(orb_e.begin(), orb_e.end());
    std::vector<int> rank(nmo);
    for (int a = 0; a < nmo; ++a) rank[orb_e[a].second] = a;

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
    std::sort(active.begin(), active.end());

    outfile->Printf("    Orbital Energies [Eh]\n    ---------------------\n\n");

    char hdr[80];
    std::snprintf(hdr, sizeof(hdr), "Core Doubly Occupied (%d):", static_cast<int>(core.size()));
    print_orbital_pairs(hdr, core);

    if (!active.empty()) {
        std::snprintf(hdr, sizeof(hdr), "Active Fractionally Occupied (%d):",
                      static_cast<int>(active.size()));
        outfile->Printf("    %-70s\n\n", hdr);

        if (n_scheme > 1) {
            // Multiple pairing schemes: one occupation column per scheme, each
            // column headed by that scheme's geminal pairs. fon_of_active_pos is
            // ill-defined here (shared orbitals collide), so read per scheme.
            std::vector<std::vector<double>> fon_by_scheme(
                n_scheme, std::vector<double>(n_active, std::numeric_limits<double>::quiet_NaN()));
            std::vector<std::string> scheme_pairs(n_scheme);
            for (int g : sa_cassette_.n_geminals_active) {
                const auto& tpl = sa_cassette_.n_geminal_templates()[g];
                const int col = static_cast<int>(
                    std::find(schemes.begin(), schemes.end(), tpl.scheme) - schemes.begin());
                const int p = tpl.orbitals[0];
                const int q = tpl.orbitals[1];
                fon_by_scheme[col][p] = reel_.fon_state.n_fons[g].p;
                fon_by_scheme[col][q] = reel_.fon_state.n_fons[g].q;
                if (!scheme_pairs[col].empty()) scheme_pairs[col] += "&";
                scheme_pairs[col] += "(" + reks::report::orbital_label(p) + ","
                                         + reks::report::orbital_label(q) + ")";
            }

            constexpr int prefix_w = 28;   // "    %4d%-4s%11.6f" (23) + 5-space gap
            constexpr int data_w   = 16;   // "n0_a =  1.942743"
            constexpr int col_gap  = 2;
            std::vector<int> col_w(n_scheme);
            for (int c = 0; c < n_scheme; ++c)
                col_w[c] = std::max<int>(data_w, static_cast<int>(scheme_pairs[c].size()));

            std::string header(prefix_w, ' ');
            for (int c = 0; c < n_scheme; ++c) {
                header += scheme_pairs[c];
                header += std::string(col_w[c] - static_cast<int>(scheme_pairs[c].size()) + col_gap, ' ');
            }
            outfile->Printf("      Geminal Pairs Scheme(s):\n");
            outfile->Printf("%s\n\n", header.c_str());

            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string lbl = reks::report::orbital_label(apos);
                char prefix[64];
                std::snprintf(prefix, sizeof(prefix), "    %4d%-4s%11.6f     ",
                              rk, labels_irrep[h].c_str(), e);
                std::string row = prefix;
                for (int c = 0; c < n_scheme; ++c) {
                    const double v = fon_by_scheme[c][apos];
                    char cell[64];
                    if (std::isnan(v)) {
                        std::snprintf(cell, sizeof(cell), "%-*s", col_w[c] + col_gap, "");
                    } else {
                        char body[48];
                        std::snprintf(body, sizeof(body), "n%d_%s = %9.6f",
                                      schemes[c], lbl.c_str(), v);
                        std::snprintf(cell, sizeof(cell), "%-*s", col_w[c] + col_gap, body);
                    }
                    row += cell;
                }
                outfile->Printf("%s\n", row.c_str());
            }
        } else {
            std::vector<double> fon_of_active_pos(
                n_active, std::numeric_limits<double>::quiet_NaN());
            for (int g : sa_cassette_.n_geminals_active) {
                const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
                fon_of_active_pos[orbs[0]] = reel_.fon_state.n_fons[g].p;
                fon_of_active_pos[orbs[1]] = reel_.fon_state.n_fons[g].q;
            }
            const int n_pairs = static_cast<int>(sa_cassette_.n_geminals_active.size());
            if (n_pairs > 1) {
                std::vector<std::pair<int, int>> pairs;
                pairs.reserve(n_pairs);
                for (int g : sa_cassette_.n_geminals_active) {
                    const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
                    pairs.emplace_back(orbs[0], orbs[1]);
                }
                std::sort(pairs.begin(), pairs.end());

                std::string scheme;
                for (size_t i = 0; i < pairs.size(); ++i) {
                    const int p = pairs[i].first;
                    const int q = pairs[i].second;
                    const std::string lbl_p = reks::report::orbital_label(p);
                    const std::string lbl_q = reks::report::orbital_label(q);
                    if (i > 0) scheme += " & ";
                    scheme += "(" + lbl_p + "," + lbl_q + ")";
                }
                outfile->Printf("      Geminal Pairs Scheme: %s\n\n", scheme.c_str());
            }

            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string lbl = reks::report::orbital_label(apos);
                outfile->Printf("    %4d%-4s%11.6f     n_%s = %9.6f\n",
                                rk, labels_irrep[h].c_str(), e, lbl.c_str(),
                                fon_of_active_pos[apos]);
            }
        }
        outfile->Printf("\n");
    }

    std::snprintf(hdr, sizeof(hdr), "Virtual (%d):", static_cast<int>(vir.size()));
    print_orbital_pairs(hdr, vir);
}

void REKS::combined_step() {
    // TRAH joint orbital + FON step. Called from form_C() before diagonalization.
    timer_on("REKS: combined_step");
    ScopedStage _ss_cs(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "combined_step");

    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    int n_fon = static_cast<int>(sa_cassette_.n_geminals_active.size());

    const int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
    const int N = n_rot + n_fon + n_mfon;

    if (reks_debug_ >= 1 && iteration_ <= 2) {
        int n_sa = n_sa_microstates();
        outfile->Printf("  [COMBINED_STEP] entry iter=%d  n_act=%d n_rot=%d n_fon=%d n_mfon=%d n_sa=%d N=%d\n",
                        iteration_, n_act, n_rot, n_fon, n_mfon, n_sa, N);
        outfile->Printf("  [COMBINED_STEP]   trah_state_.initialized=%d trust_radius=%.6f bfgs_update_count=%d\n",
                        trah_state_.initialized ? 1 : 0, trah_state_.trust_radius, bfgs_update_count_);
        outfile->Printf("  [COMBINED_STEP]   guess_Ca_=%s  diis_start_=%d kappa_disabled=%d gvb_diis_active=%d\n",
                        guess_Ca_ ? "SET" : "nullptr", diis_start_,
                        trah_kappa_disabled_ ? 1 : 0, gvb_diis_active_ ? 1 : 0);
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
        for (int k = 0; k < n_fon; ++k) {
            const int g = sa_cassette_.n_geminals_active[k];
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", k,
                            reel_.fon_state.n_fons[g].p, reel_.fon_state.n_fons[g].q);
        }
        for (int k = 0; k < n_mfon; ++k) {
            const int g = sa_cassette_.m_geminals_active[k];
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", k,
                            reel_.fon_state.m_fons[g].p, reel_.fon_state.m_fons[g].q);
        }
        outfile->Printf("\n");
    }

    // 1. TR update from PREVIOUS step's prediction. Skip when predicted
    //    decrease is negligible (DIIS dominates energy change -> bogus rho).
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
                outfile->Printf("  [TRAH] iter=%d pred_decomp: orb=%+.6f nfon=%+.6f mfon=%+.6f cross_on=%+.6f cross_om=%+.6f\n",
                                iteration_,
                                trah_state_.prev_pred_orb, trah_state_.prev_pred_nfon,
                                trah_state_.prev_pred_mfon, trah_state_.prev_pred_cross_on,
                                trah_state_.prev_pred_cross_om);
            }
            // Never rejects; energy-up accepted with TR *= 0.5.
            reks::TrustRegionSolver::update_trust_radius(E_SA_actual, trah_state_);

            if (actual_decrease >= 0) {
                ahc_rho_smooth_ = (1.0 - AHC_BETA_) * ahc_rho_smooth_ + AHC_BETA_ * rho;
                double pred_total = std::abs(trah_state_.prev_pred_orb)
                                  + std::abs(trah_state_.prev_pred_nfon)
                                  + std::abs(trah_state_.prev_pred_mfon) + 1e-15;
                double orb_frac  = std::abs(trah_state_.prev_pred_orb)  / pred_total;
                double nfon_frac = std::abs(trah_state_.prev_pred_nfon) / pred_total;
                double mfon_frac = std::abs(trah_state_.prev_pred_mfon) / pred_total;
                ahc_pred_orb_frac_smooth_  = (1.0 - AHC_BETA_) * ahc_pred_orb_frac_smooth_  + AHC_BETA_ * orb_frac;
                ahc_pred_nfon_frac_smooth_ = (1.0 - AHC_BETA_) * ahc_pred_nfon_frac_smooth_ + AHC_BETA_ * nfon_frac;
                ahc_pred_mfon_frac_smooth_ = (1.0 - AHC_BETA_) * ahc_pred_mfon_frac_smooth_ + AHC_BETA_ * mfon_frac;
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

    // CI-init: first-call FON seed from CI Hamiltonian diag.
    if (!trah_state_.initialized) {
        // Disable DIIS while TRAH owns orbital optimization; re-applied here each
        // entry because the driver resets diis_start_ from options.
        diis_start_ = 9999;

        if (guess_Ca_ && guess_fon_ && !read_boundary_trap_) {
            // FON was restored by REKS::guess(); keep as-is.
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [TRAH] iter=%d CI-init SKIPPED: FON restored from READ guess, keeping",
                    iteration_);
                for (int k = 0; k < n_fon; ++k) {
                    outfile->Printf(" %.10f", reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]].p);
                }
                outfile->Printf("\n");
            }
        } else if (guess_Ca_ && guess_fon_ && read_boundary_trap_) {
            // READ boundary trap escape: prev step was zero (KKT + g_orb=0).
            // Reset FON to 1.0 so TRAH explores the full landscape.
            for (int k = 0; k < n_fon; ++k) {
                reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]] = {1.0, 2.0 - 1.0};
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
                reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]] = {1.0, 2.0 - 1.0};
            }
            if (reks_debug_ >= 1) {
                auto ci_fon = reks::fon_init_from_ci(sa_cassette_, reel_.E_L, reks_debug_, iteration_);
                outfile->Printf("  [TRAH] iter=%d CI-init FON (raw):", iteration_);
                for (int k = 0; k < n_fon; ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> all set to 1.0 (cold path)\n");
            }
        }
    }

    // 2. Build generalized Fock.
    auto F_gen = build_generalized_fock();

    // 3. Joint gradient + Hessian. n_mfon=0 skips the m-FON block (REKS(2,2)).
    // The last arg fills the raw Hessian spectra only when debug printing is on.
    auto gh = reks::REKSGradientEngine::compute(F_gen, reel_, sa_cassette_,
                                                reel_.F_MO_arows_a_L, reel_.F_MO_arows_b_L,
                                                reel_.E_L, reel_.C_L, active_mo_indices_,
                                                reks_debug_ >= 1);

    // 3a. IPR penalty Hessian (gradient already routed through F_gen).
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
        for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
            int g = sa_cassette_.n_geminals_active[u];
            const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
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

    // x_current = [kappa=0..., n-FON..., m-FON...].
    std::vector<double> x_current(N, 0.0);
    for (int k = 0; k < n_fon; ++k) {
        x_current[n_rot + k] = reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]].p;
    }
    for (int k = 0; k < n_mfon; ++k) {
        x_current[n_rot + n_fon + k] = reel_.fon_state.m_fons[sa_cassette_.m_geminals_active[k]].p;
    }

    // 5. Bounds: kappa in [-max_kappa, max_kappa], FON in [0, 2].
    double max_kappa = 0.3;
    std::vector<double> lower(N), upper(N);
    for (int i = 0; i < n_rot; ++i) {
        lower[i] = -max_kappa;
        upper[i] = max_kappa;
    }
    for (int k = 0; k < n_fon; ++k) {
        lower[n_rot + k] = 0.0;
        upper[n_rot + k] = 2.0;
    }
    double m_fon_lo = (reks_m_fon_lower_ >= 0.0) ? reks_m_fon_lower_ : 0.0;
    for (int g = 0; g < n_mfon; ++g) {
        lower[n_rot + n_fon + g] = m_fon_lo;
        upper[n_rot + n_fon + g] = 2.0;
    }

    // 5b. Boundary stagnation detection (for ODB in 5e). Requires ALL FON
    //     pinned at boundary with gradient pointing further out.
    bool all_at_boundary = (n_fon > 0);
    bool do_odb = false;
    {
        for (int k = 0; k < n_fon && all_at_boundary; ++k) {
            int idx = n_rot + k;
            double fon = reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]].p;
            double g_fon_k = gh.g[idx];
            bool at_upper = (fon >= upper[idx] - 1e-8) && (g_fon_k < 0);
            bool at_lower = (fon <= lower[idx] + 1e-8) && (g_fon_k > 0);
            if (!at_upper && !at_lower) all_at_boundary = false;
        }
        for (int k = 0; k < n_mfon && all_at_boundary; ++k) {
            int idx = n_rot + n_fon + k;
            double mfon = reel_.fon_state.m_fons[sa_cassette_.m_geminals_active[k]].p;
            double g_m = gh.g[idx];
            bool at_upper = (mfon >= upper[idx] - 1e-8) && (g_m < 0);
            bool at_lower = (mfon <= lower[idx] + 1e-8) && (g_m > 0);
            if (!at_upper && !at_lower) all_at_boundary = false;
        }

        if (all_at_boundary) {
            double g_orb_sq = 0.0;
            for (int i = 0; i < n_rot; ++i) g_orb_sq += gh.g[i] * gh.g[i];
            double g_orb_norm = std::sqrt(g_orb_sq);

            if (prev_gorb_at_boundary_ > 0.0) {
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

    // 5c. AHC: PI-controller diagonal Hessian shift from rho feedback.
    //     Per-block lambdas (orb / n-FON / m-FON) because diagonal scales differ
    //     near the boundary; a single lumped mean would over-/under-shift.
    {
        double ahc_p = std::max(0.0, 1.0 / std::max(ahc_rho_smooth_, 0.01) - 1.0);
        double ahc_correction = ahc_p + ahc_integral_;
        if (ahc_correction > 1e-4) {
            double h_oo_mean = 0.0;
            for (int i = 0; i < n_rot; ++i) h_oo_mean += gh.H[i * N + i];
            if (n_rot > 0) h_oo_mean /= n_rot;

            double h_nfon_mean = 0.0;
            for (int k = 0; k < n_fon; ++k) h_nfon_mean += std::abs(gh.H[(n_rot + k) * N + (n_rot + k)]);
            if (n_fon > 0) h_nfon_mean /= n_fon;

            double h_mfon_mean = 0.0;
            for (int g = 0; g < n_mfon; ++g)
                h_mfon_mean += std::abs(gh.H[(n_rot + n_fon + g) * N + (n_rot + n_fon + g)]);
            if (n_mfon > 0) h_mfon_mean /= n_mfon;

            double lambda_orb  = h_oo_mean   * ahc_correction * ahc_pred_orb_frac_smooth_;
            double lambda_nfon = h_nfon_mean * ahc_correction * ahc_pred_nfon_frac_smooth_;
            double lambda_mfon = h_mfon_mean * ahc_correction * ahc_pred_mfon_frac_smooth_;

            for (int i = 0; i < n_rot; ++i) gh.H[i * N + i] += lambda_orb;
            for (int k = 0; k < n_fon; ++k) gh.H[(n_rot + k) * N + (n_rot + k)] += lambda_nfon;
            for (int g = 0; g < n_mfon; ++g)
                gh.H[(n_rot + n_fon + g) * N + (n_rot + n_fon + g)] += lambda_mfon;

            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [AHC] iter=%d rho_s=%.4f P=%.4f I=%.4f corr=%.4f "
                    "lam_orb=%.6f lam_nfon=%.6f lam_mfon=%.6f\n",
                    iteration_, ahc_rho_smooth_, ahc_p, ahc_integral_, ahc_correction,
                    lambda_orb, lambda_nfon, lambda_mfon);
            }
        }
    }

    // 5d. BFGS quasi-Newton update for H_oo only. Activation max|g_orb| < 0.25
    //     (Chaban 1997). Powell-damped rank-2; H_ff / H_of recomputed exactly.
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

    // 5e. Boundary ODB: zero H_of and H_om cross-coupling on the BFGS Hessian.
    if (do_odb && all_at_boundary && (n_fon > 0 || n_mfon > 0)) {
        for (int i = 0; i < n_rot; ++i) {
            for (int k = 0; k < n_fon; ++k) {
                gh.H[i * N + (n_rot + k)] = 0.0;
                gh.H[(n_rot + k) * N + i] = 0.0;
            }
            for (int g = 0; g < n_mfon; ++g) {
                gh.H[i * N + (n_rot + n_fon + g)] = 0.0;
                gh.H[(n_rot + n_fon + g) * N + i] = 0.0;
            }
        }
        if (reks_debug_ >= 1) {
            double g_orb_sq = 0.0;
            for (int i = 0; i < n_rot; ++i) g_orb_sq += gh.g[i] * gh.g[i];
            double g_fon_sq = 0.0;
            for (int k = 0; k < n_fon; ++k) g_fon_sq += gh.g[n_rot + k] * gh.g[n_rot + k];
            double g_mfon_sq = 0.0;
            for (int g = 0; g < n_mfon; ++g) g_mfon_sq += gh.g[n_rot + n_fon + g] * gh.g[n_rot + n_fon + g];
            outfile->Printf("  [AUTOPILOT] iter=%d BOUNDARY ODB: ||g_orb||=%.4e ||g_fon||=%.4e ||g_mfon||=%.4e"
                            " (zeroed H_of%s)\n",
                            iteration_, std::sqrt(g_orb_sq), std::sqrt(g_fon_sq), std::sqrt(g_mfon_sq),
                            n_mfon > 0 ? " + H_om" : "");
        }
    }

    // 5f. KKT elimination: zero gradient/row/col for boundary-locked FON;
    //     prevents phantom leakage through H_of into other variables.
    for (int k = 0; k < n_fon; ++k) {
        int idx = n_rot + k;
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
                outfile->Printf("  [TRAH] iter=%d KKT-eliminate fon%d (f=%.6f, g=%+.6f)\n", iteration_, k, fon_k,
                                g_fon_k);
            }
        }
    }
    // m-FON KKT, mirrors n-FON; honours user floor (REKS_M_FON).
    for (int g = 0; g < n_mfon; ++g) {
        int idx = n_rot + n_fon + g;
        double mfon_g = x_current[idx];
        double g_m_g = gh.g[idx];
        bool locked_upper = (mfon_g >= upper[idx] - 1e-8) && (g_m_g < 0);
        bool locked_lower = (mfon_g <= lower[idx] + 1e-8) && (g_m_g > 0);
        if (locked_upper || locked_lower) {
            gh.g[idx] = 0.0;
            for (int j = 0; j < N; ++j) {
                gh.H[idx * N + j] = 0.0;
                gh.H[j * N + idx] = 0.0;
            }
            gh.H[idx * N + idx] = 1.0;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TRAH] iter=%d KKT-eliminate mfon%d (m=%.6f, g=%+.6f)\n",
                                iteration_, g, mfon_g, g_m_g);
            }
        }
    }

    // 6. Trust-region step.
    auto step_result = reks::TrustRegionSolver::compute_step(gh.g, gh.H, lower, upper, x_current, trah_state_);

    if (reks_debug_ >= 1 && step_result.n_active_bounds > 0) {
        outfile->Printf("  [AUTOPILOT] iter=%d BOUNDS: %d vars clamped.", iteration_, step_result.n_active_bounds);
        for (int k = 0; k < n_fon; ++k) {
            double fon = x_current[n_rot + k];
            double s_fon = step_result.step[n_rot + k];
            double fon_new = fon + s_fon;
            if (std::abs(s_fon) < 1e-12 && (fon >= 2.0 - 1e-8 || fon <= 1e-8)) {
                outfile->Printf(" fon%d=%.4f(clamped,delta=0)", k, fon);
            } else {
                outfile->Printf(" fon%d=%.4f->%.4f(delta=%+.6f)", k, fon, fon_new, s_fon);
            }
        }
        for (int g = 0; g < n_mfon; ++g) {
            double mfon = x_current[n_rot + n_fon + g];
            double s_mfon = step_result.step[n_rot + n_fon + g];
            double mfon_new = mfon + s_mfon;
            if (std::abs(s_mfon) < 1e-12 && (mfon >= 2.0 - 1e-8 || mfon <= 1e-8)) {
                outfile->Printf(" mfon%d=%.4f(clamped,delta=0)", g, mfon);
            } else {
                outfile->Printf(" mfon%d=%.4f->%.4f(delta=%+.6f)", g, mfon, mfon_new, s_mfon);
            }
        }
        double s_orb_sq = 0.0, s_fon_sq = 0.0, s_mfon_sq = 0.0;
        for (int i = 0; i < n_rot; ++i) s_orb_sq += step_result.step[i] * step_result.step[i];
        for (int k = 0; k < n_fon; ++k) s_fon_sq += step_result.step[n_rot + k] * step_result.step[n_rot + k];
        for (int g = 0; g < n_mfon; ++g)
            s_mfon_sq += step_result.step[n_rot + n_fon + g] * step_result.step[n_rot + n_fon + g];
        double s_total = std::sqrt(s_orb_sq + s_fon_sq + s_mfon_sq);
        outfile->Printf(" orb_frac=%.4f\n", s_total > 1e-15 ? std::sqrt(s_orb_sq) / s_total : 0.0);
    }

    // 6a. kDIIS: orbital-gradient DIIS on kappa only at boundary stagnation
    //     (Fischer-Almlof 1992 SO/DIIS, simplified for kappa-reset basis).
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

    // 6a'. Aitken/secant extrapolation of the orbital step along a single soft
    //      mode. In the dissociation tail the TRS step under-shoots one
    //      near-degenerate rotation; the raw step sequence is then ~collinear and
    //      geometric (kappa_n ~ rho*kappa_{n-1}) -- the regime where residual
    //      kDIIS is rank-deficient and cannot help. Sum the remaining geometric
    //      series: kappa_inf = kappa_n / (1 - rho). Gated on tight collinearity so
    //      it only completes a step already heading to the same stationary point.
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
    // Store the RAW (pre-extrapolation) orbital step for the next secant. Reset
    // when kDIIS/DIIS-takeover broke the natural step sequence.
    if (kdiis_used || trah_kappa_disabled_) {
        prev_orb_step_.clear();
    } else if (n_rot > 0) {
        prev_orb_step_ = cur_raw_orb;
    }

    // 6b. trah_kappa_disabled (DIIS takeover): kappa zeroed, FON-only step.
    if (trah_kappa_disabled_) {
        for (int k = 0; k < n_rot; ++k) {
            step_result.step[k] = 0.0;
        }
        step_result.predicted_decrease =
            reks::TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), step_result.step.data(), N);
    }

    // 6c. Damp intra-pair orbital rotations near degeneracy: damp = gap/THR.
    //     Suppresses spontaneous localization at flat-surface directions.
    {
        constexpr double GAP_THRESHOLD = 0.1;
        double* eps = epsilon_a_->pointer(0);
        bool any_damped = false;
        bool is_read = (guess_Ca_ && guess_fon_);

        std::vector<int> mo_to_unit(n_act, -1);
        for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
            int g = sa_cassette_.n_geminals_active[u];
            for (int orb : sa_cassette_.n_geminal_templates()[g].orbitals) mo_to_unit[orb] = u;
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
    // Flag triggers CI-init reset on next call.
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

    // Snapshot predicted decrease + initial energy for next-iter TR update.
    if (!trah_state_.initialized) {
        trah_state_.prev_energy = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
        trah_state_.initialized = true;
    }
    // Aitken-extrapolated step breaks the quadratic model (the model curvature is
    // the over-stiff one that caused the under-shoot); signal "skip TR/AHC update
    // next iter" via sub-threshold predicted decrease, as done for kDIIS-dominated steps.
    if (aitken_fired_step) step_result.predicted_decrease = 0.0;
    trah_state_.prev_predicted = step_result.predicted_decrease;

    // Decompose predicted decrease by subspace blocks (orb, n-FON, m-FON,
    // cross_on, cross_om). H_nm is identically zero (PPS/OSS separability).
    {
        const int nf_begin = n_rot;
        const int nf_end   = n_rot + n_fon;
        const int mf_begin = n_rot + n_fon;
        const int mf_end   = N;

        double pred_orb = 0.0, pred_nfon = 0.0, pred_mfon = 0.0;
        double pred_cross_on = 0.0, pred_cross_om = 0.0;
        const auto& s = step_result.step;
        const auto& g = gh.g;
        const auto& H = gh.H;

        for (int i = 0; i < n_rot; ++i) {
            pred_orb += g[i] * s[i];
            for (int j = 0; j < n_rot; ++j) {
                pred_orb += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }
        for (int i = nf_begin; i < nf_end; ++i) {
            pred_nfon += g[i] * s[i];
            for (int j = nf_begin; j < nf_end; ++j) {
                pred_nfon += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }
        for (int i = mf_begin; i < mf_end; ++i) {
            pred_mfon += g[i] * s[i];
            for (int j = mf_begin; j < mf_end; ++j) {
                pred_mfon += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }
        for (int i = 0; i < n_rot; ++i) {
            for (int j = nf_begin; j < nf_end; ++j) {
                pred_cross_on += s[i] * H[i * N + j] * s[j];
            }
        }
        for (int i = 0; i < n_rot; ++i) {
            for (int j = mf_begin; j < mf_end; ++j) {
                pred_cross_om += s[i] * H[i * N + j] * s[j];
            }
        }

        // Sign flip: positive = decrease.
        step_result.pred_orb       = -pred_orb;
        step_result.pred_nfon      = -pred_nfon;
        step_result.pred_mfon      = -pred_mfon;
        step_result.pred_cross_on  = -pred_cross_on;
        step_result.pred_cross_om  = -pred_cross_om;
        trah_state_.prev_pred_orb      = step_result.pred_orb;
        trah_state_.prev_pred_nfon     = step_result.pred_nfon;
        trah_state_.prev_pred_mfon     = step_result.pred_mfon;
        trah_state_.prev_pred_cross_on = step_result.pred_cross_on;
        trah_state_.prev_pred_cross_om = step_result.pred_cross_om;
        trah_state_.prev_step_on_boundary = step_result.step_on_boundary;
    }

    // 8. Apply FON step. Big-jump guard caps first entry into margin zone;
    //    once inside, small steps reach the exact boundary naturally.
    constexpr double fon_bnd_margin = 1e-8;
    std::vector<double> fon_pre(n_fon), fon_post(n_fon);
    for (int k = 0; k < n_fon; ++k) {
        fon_pre[k] = x_current[n_rot + k];
        double delta_f = step_result.step[n_rot + k];
        double new_fon = fon_pre[k] + delta_f;
        new_fon = std::max(0.0, std::min(2.0, new_fon));

        if (new_fon >= 2.0 - fon_bnd_margin && fon_pre[k] < 2.0 - fon_bnd_margin) {
            new_fon = 2.0 - fon_bnd_margin;
        }
        if (new_fon <= fon_bnd_margin && fon_pre[k] > fon_bnd_margin) {
            new_fon = fon_bnd_margin;
        }

        fon_post[k] = new_fon;
        reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]] = {new_fon, 2.0 - new_fon};
    }

    // m-FON: same margin/clamp policy as n-FON.
    std::vector<double> mfon_pre(n_mfon), mfon_post(n_mfon);
    for (int k = 0; k < n_mfon; ++k) {
        mfon_pre[k] = x_current[n_rot + n_fon + k];
        double delta_m = step_result.step[n_rot + n_fon + k];
        double new_mfon = mfon_pre[k] + delta_m;
        new_mfon = std::max(0.0, std::min(2.0, new_mfon));
        if (new_mfon >= 2.0 - fon_bnd_margin && mfon_pre[k] < 2.0 - fon_bnd_margin) {
            new_mfon = 2.0 - fon_bnd_margin;
        }
        if (new_mfon <= fon_bnd_margin && mfon_pre[k] > fon_bnd_margin) {
            new_mfon = fon_bnd_margin;
        }
        mfon_post[k] = new_mfon;
        reel_.fon_state.m_fons[sa_cassette_.m_geminals_active[k]] = {new_mfon, 2.0 - new_mfon};
    }

    // weighting factors are recomputed by form_D() after form_C().

    // 9. Apply orbital rotation Ca_ <- Ca_ * exp(K) (antisymmetric K).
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

    // Snapshot applied step for next iter's BFGS secant pair.
    {
        bfgs_prev_step_.resize(N);
        for (int i = 0; i < n_rot; ++i) bfgs_prev_step_[i] = step_result.step[i];
        for (int k = 0; k < n_fon; ++k) bfgs_prev_step_[n_rot + k] = fon_post[k] - fon_pre[k];
        for (int g = 0; g < n_mfon; ++g)
            bfgs_prev_step_[n_rot + n_fon + g] = mfon_post[g] - mfon_pre[g];
    }

    kdiis_used_prev_ = kdiis_used;

    if (reks_debug_ >= 1) {
        int it = iteration_;

        bool diis_active = (iteration_ >= diis_start_);
        outfile->Printf("  [TRAH] iter=%d DIIS: %s", it, diis_active ? "active" : "off");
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

        // Step-gradient alignment (cos = -1 means steepest descent, ~0 means TR fighting Newton)
        {
            double dot_orb = 0.0, dot_nfon = 0.0, dot_mfon = 0.0;
            double sn_orb = 0.0, gn_orb = 0.0;
            double sn_nfon = 0.0, gn_nfon = 0.0;
            double sn_mfon = 0.0, gn_mfon = 0.0;
            for (int i = 0; i < n_rot; ++i) {
                dot_orb += step_result.step[i] * gh.g[i];
                sn_orb  += step_result.step[i] * step_result.step[i];
                gn_orb  += gh.g[i] * gh.g[i];
            }
            for (int i = n_rot; i < n_rot + n_fon; ++i) {
                dot_nfon += step_result.step[i] * gh.g[i];
                sn_nfon  += step_result.step[i] * step_result.step[i];
                gn_nfon  += gh.g[i] * gh.g[i];
            }
            for (int i = n_rot + n_fon; i < N; ++i) {
                dot_mfon += step_result.step[i] * gh.g[i];
                sn_mfon  += step_result.step[i] * step_result.step[i];
                gn_mfon  += gh.g[i] * gh.g[i];
            }
            double dot_total  = dot_orb + dot_nfon + dot_mfon;
            double denom_total = step_norm * g_norm;
            double denom_orb  = std::sqrt(sn_orb)  * std::sqrt(gn_orb);
            double denom_nfon = std::sqrt(sn_nfon) * std::sqrt(gn_nfon);
            double denom_mfon = std::sqrt(sn_mfon) * std::sqrt(gn_mfon);
            outfile->Printf("  [TRAH] iter=%d cos(step,g): total=%+.4f orb=%+.4f nfon=%+.4f mfon=%+.4f\n", it,
                            denom_total > 1e-15 ? dot_total  / denom_total  : 0.0,
                            denom_orb   > 1e-15 ? dot_orb    / denom_orb    : 0.0,
                            denom_nfon  > 1e-15 ? dot_nfon   / denom_nfon   : 0.0,
                            denom_mfon  > 1e-15 ? dot_mfon   / denom_mfon   : 0.0);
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
            for (int k = 0; k < n_fon; ++k) {
                const auto& orbs = sa_cassette_.n_geminal_templates()[sa_cassette_.n_geminals_active[k]].orbitals;
                labels[n_rot + k] = "f(" + std::to_string(active_mo_indices_[orbs[0]]) + "," +
                                    std::to_string(active_mo_indices_[orbs[1]]) + ")";
            }
            for (int k = 0; k < n_mfon; ++k) {
                const auto& orbs = sa_cassette_.m_geminal_templates()[sa_cassette_.m_geminals_active[k]].orbitals;
                labels[n_rot + n_fon + k] = "m(" +
                    std::to_string(active_mo_indices_[orbs[0]]) + "," +
                    std::to_string(active_mo_indices_[orbs[1]]) + ")";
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
            const auto& orbs = sa_cassette_.n_geminal_templates()[sa_cassette_.n_geminals_active[k]].orbitals;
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
        for (int k = 0; k < n_fon; ++k) {
            int fon_idx = n_rot + k;
            double max_cross = 0.0;
            for (int r = 0; r < n_rot; ++r) {
                double v = std::abs(gh.H[r * N + fon_idx]);
                if (v > max_cross) max_cross = v;
            }
            outfile->Printf(" fon%d_max=%.6f", k, max_cross);
        }
        outfile->Printf("\n");

        if (n_mfon > 0) {
            outfile->Printf("  [TRAH] iter=%d h_om_cross:", it);
            for (int g = 0; g < n_mfon; ++g) {
                int mfon_idx = n_rot + n_fon + g;
                double max_cross = 0.0;
                for (int r = 0; r < n_rot; ++r) {
                    double v = std::abs(gh.H[r * N + mfon_idx]);
                    if (v > max_cross) max_cross = v;
                }
                outfile->Printf(" mfon%d_max=%.6f", g, max_cross);
            }
            outfile->Printf("\n");
        }

        if (!gh.hff_evals_raw.empty()) {
            outfile->Printf("  [TRAH] iter=%d H_ff evals:", it);
            for (size_t i = 0; i < gh.hff_evals_raw.size(); ++i) {
                outfile->Printf(" %.6f", gh.hff_evals_raw[i]);
            }
            outfile->Printf("\n");
        }

        if (!gh.hoo_evals_raw.empty()) {
            outfile->Printf("  [TRAH] iter=%d H_oo evals:", it);
            for (size_t i = 0; i < gh.hoo_evals_raw.size(); ++i) {
                outfile->Printf(" %.6f", gh.hoo_evals_raw[i]);
            }
            outfile->Printf("\n");
        }

        if (!gh.hff_raw.empty()) {
            int nf = gh.n_fon;
            outfile->Printf("  [TRAH] iter=%d H_ff: %*s", it, lw, "");
            for (int j = 0; j < nf; ++j) {
                outfile->Printf(" %*s", lw, labels[n_rot + j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < nf; ++i) {
                outfile->Printf("  [TRAH] iter=%d H_ff: %*s", it, lw, labels[n_rot + i].c_str());
                for (int j = 0; j < nf; ++j) {
                    outfile->Printf(" %*.6f", lw, gh.hff_raw[i * nf + j]);
                }
                outfile->Printf("\n");
            }
        }

        if (!gh.hmm_full.empty()) {
            int nm = gh.n_mfon;
            outfile->Printf("  [TRAH] iter=%d H_mm: %*s", it, lw, "");
            for (int j = 0; j < nm; ++j) {
                outfile->Printf(" %*s", lw, labels[n_rot + n_fon + j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < nm; ++i) {
                outfile->Printf("  [TRAH] iter=%d H_mm: %*s", it, lw, labels[n_rot + n_fon + i].c_str());
                for (int j = 0; j < nm; ++j) {
                    outfile->Printf(" %*.6f", lw, gh.hmm_full[i * nm + j]);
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

        outfile->Printf("  [TRAH] iter=%d FON:", it);
        for (int k = 0; k < n_fon; ++k) {
            outfile->Printf(" %s=%.6f%+.6f->%.6f", labels[n_rot + k].c_str(), fon_pre[k], step_result.step[n_rot + k],
                            fon_post[k]);
        }
        outfile->Printf("\n");

        if (n_mfon > 0) {
            outfile->Printf("  [TRAH] iter=%d mFON:", it);
            for (int g = 0; g < n_mfon; ++g) {
                outfile->Printf(" %s=%.6f%+.6f->%.6f(delta=%+.6f)",
                                labels[n_rot + n_fon + g].c_str(),
                                mfon_pre[g], step_result.step[n_rot + n_fon + g],
                                mfon_post[g], mfon_post[g] - mfon_pre[g]);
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

    subclass_init();

    name_ = "REKS";

    // REKS_DEBUG takes priority over the global DEBUG option.
    int reks_dbg = options_.get_int("REKS_DEBUG");
    reks_debug_ = (reks_dbg >= 0) ? reks_dbg : options_.get_int("DEBUG");

    si_computed_ = false;

    // FON interpolant delta (process-wide; read by reks::f_interp and derivatives).
    reks::delta_interp = options_.get_double("REKS_FON_INTERP_DELTA");
    if (reks::delta_interp < 0.0)
        throw PSIEXCEPTION("REKS_FON_INTERP_DELTA must be >= 0");

    if (options_["REKS_INITIAL_M_FON"].has_changed()) {
        int n_mfon = options_["REKS_INITIAL_M_FON"].size();
        reks_initial_m_fons_.resize(n_mfon);
        for (int i = 0; i < n_mfon; ++i) {
            reks_initial_m_fons_[i] = options_["REKS_INITIAL_M_FON"][i].to_double();
        }
    }
    reks_m_fon_lower_ = options_.get_double("REKS_M_FON");
    // Tightest valid m-FON upper bound (GVB-DIIS path uses 2.0 - 1e-8).
    constexpr double m_fon_floor_max = 2.0 - 1e-8;
    if (reks_m_fon_lower_ > m_fon_floor_max) {
        outfile->Printf("  [REKS] WARNING: REKS_M_FON=%.8f exceeds maximum valid floor "
                        "%.8f; clamped (m-FON frozen at upper boundary).\n",
                        reks_m_fon_lower_, m_fon_floor_max);
        reks_m_fon_lower_ = m_fon_floor_max;
    }
    if (reks_m_fon_lower_ >= 0.0 && reks_debug_ >= 1) {
        outfile->Printf("  [REKS] m-FON lower bound = %.8f (experimental limiter active)\n",
                        reks_m_fon_lower_);
    }
    // IPR delocalization penalty.
    lambda_ipr_ = options_.get_double("REKS_DELOC_IPR_PENALTY");
    ipr_method_ = options_.get_str   ("REKS_DELOC_IPR_METHOD");
    if (lambda_ipr_ < 0.0)
        throw PSIEXCEPTION("REKS_DELOC_IPR_PENALTY must be >= 0");

    build_ipr_static_data();

    ipr_prev_ = -1.0;
    ipr_prevprev_ = -1.0;
    ipr_guard_streak_ = 0;
    ipr_guard_streak_start_ipr_ = -1.0;
    ipr_guard_disabled_ = false;

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === REKS IPR Penalty ===\n");
        outfile->Printf("  [IPR] init: method=%s lambda=%.3e nso=%d n_atoms=%d\n",
                        ipr_method_.c_str(), lambda_ipr_,
                        static_cast<int>(ao2atom_.size()), n_atoms_ipr_);
    }

    orbital_guard_.set_adaptive(options_.get_bool("LEVEL_SHIFT_ADAPT"));

    if (!options_["REKS"].has_changed()) {
        throw PSIEXCEPTION(
            "REKS: must specify active space via 'set reks [N, M, S, scheme]'.\n"
            "  0=N (active electrons), 1=M (active orbitals),\n"
            "  2=S (2*total spin, 0 = singlet), 3=scheme (method variant).\n"
            "  Example: set reks [4, 4, 0, 0]\n"
            "  Use SA_REKS_CONFIGS, SI_REKS_CONFIGS, SA_REKS_WEIGHTS to shape\n"
            "  the SA pool, SI si_cassettes, and weights.");
    }
    if (options_["REKS"].size() != 4) {
        throw PSIEXCEPTION("REKS: array must have exactly 4 elements [N, M, S, scheme], got " +
                           std::to_string(options_["REKS"].size()));
    }
    const int reks_N      = static_cast<int>(options_["REKS"][0].to_double());
    const int reks_M      = static_cast<int>(options_["REKS"][1].to_double());
    const int reks_S      = static_cast<int>(options_["REKS"][2].to_double());
    const int reks_scheme = static_cast<int>(options_["REKS"][3].to_double());

    if (reks_S + 1 != multiplicity_) {
        throw PSIEXCEPTION("REKS: molecule multiplicity (" + std::to_string(multiplicity_) + ") must match 2S+1 (" +
                           std::to_string(reks_S + 1) + ") from REKS parameter 2S=" + std::to_string(reks_S));
    }

    Ncore_ = (nelectron_ - reks_N) / 2;

    if (!reks::studio::variant_supported(reks_N, reks_M, reks_scheme, reks_S)) {
        throw PSIEXCEPTION(
            "REKS: variant (N=" + std::to_string(reks_N) +
            ", M=" + std::to_string(reks_M) +
            ", scheme=" + std::to_string(reks_scheme) +
            ", spin=" + std::to_string(reks_S) + ") not registered");
    }
    catalog_ = reks::studio::make_catalog(reks_N, reks_M, reks_scheme, reks_S);

    // SA configs: each entry an index or a name (PPS1, ...). Default = name list.
    std::vector<int> sa_Ks;
    if (alias_changed(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS")) {
        Data& src = read_alias(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
        sa_Ks = parse_config_indices(src, catalog_);
    } else {
        for (const std::string& nm : default_sa_config_names(catalog_)) {
            sa_Ks.push_back(reks::studio::config_index_by_name(catalog_, nm));
        }
    }
    {
        std::set<int> seen;
        for (int K : sa_Ks) {
            if (K < 0 || K >= catalog_.data->n_configs) {
                throw PSIEXCEPTION(
                    "SA_REKS_CONFIGS: K=" + std::to_string(K) +
                    " out of range [0, " + std::to_string(catalog_.data->n_configs) + ")");
            }
            if (!seen.insert(K).second) {
                throw PSIEXCEPTION(
                    "SA_REKS_CONFIGS: duplicate K=" + std::to_string(K));
            }
        }
    }

    // SA extra determinants: arbitrary runtime Slater determinants added to the
    // SA ensemble (orbital optimization only; absent from SI). Each is a single
    // microstate with occupation [alpha(M) | beta(M)] and a fixed weight.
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
                throw PSIEXCEPTION(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: expected " +
                    std::to_string(2 * n_active_orb) +
                    " occupation entries [alpha(M)|beta(M)], got " +
                    std::to_string(occ.size()));
            }
            reks::studio::Microstate m{};
            int n_e = 0;
            for (int j = 0; j < 2 * n_active_orb; ++j) {
                const int v = static_cast<int>(occ[j].to_double());
                if (v != 0 && v != 1) {
                    throw PSIEXCEPTION(
                        "SA_REKS_EXTRA[" + std::to_string(i) + "][" + std::to_string(j) +
                        "] = " + std::to_string(v) + " (occupations must be 0 or 1)");
                }
                if (j < n_active_orb) m.alpha[j] = static_cast<int8_t>(v);
                else                  m.beta[j - n_active_orb] = static_cast<int8_t>(v);
                n_e += v;
            }
            if (n_e != n_active_elec) {
                throw PSIEXCEPTION(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: electron count " +
                    std::to_string(n_e) + " != active n_electrons " +
                    std::to_string(n_active_elec));
            }
            extra_microstates.push_back(m);
        }
    }
    const int n_extra = static_cast<int>(extra_microstates.size());

    // SA weights over the full pool: config weights first, then extra-determinant
    // weights. Length = n_configs_selected + n_extra; non-negative, sum to 1.
    const int n_pool = static_cast<int>(sa_Ks.size()) + n_extra;
    if (n_pool == 0) {
        throw PSIEXCEPTION(
            "REKS: the SA ensemble is empty -- SA_REKS_CONFIGS selected no configurations "
            "and SA_REKS_EXTRA supplied no determinants. The SA ensemble needs at least one.");
    }
    std::vector<double> sa_weights;     // config weights (size sa_Ks.size())
    std::vector<double> extra_weights;  // extra weights  (size n_extra)
    if (alias_changed(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if (static_cast<int>(src.size()) != n_pool) {
            throw PSIEXCEPTION(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_pool) +
                " values (SA_REKS_CONFIGS=" + std::to_string(sa_Ks.size()) +
                " + SA_REKS_EXTRA=" + std::to_string(n_extra) +
                "), got " + std::to_string(src.size()));
        }
        std::vector<double> all;
        all.reserve(n_pool);
        for (int i = 0; i < n_pool; ++i) all.push_back(src[i].to_double());
        double sum = 0.0;
        for (int i = 0; i < n_pool; ++i) {
            if (all[i] < 0.0) {
                throw PSIEXCEPTION(
                    "SA_REKS_WEIGHTS[" + std::to_string(i) +
                    "] = " + std::to_string(all[i]) + " < 0 (must be non-negative)");
            }
            sum += all[i];
        }
        if (std::abs(sum - 1.0) > 1.0e-8) {
            throw PSIEXCEPTION(
                "SA_REKS_WEIGHTS: sum = " + std::to_string(sum) +
                " differs from 1.0 by more than 1e-8");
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
                throw PSIEXCEPTION(
                    "SI_REKS_CONFIGS: K=" + std::to_string(K) +
                    " out of range [0, " + std::to_string(catalog_.data->n_configs) + ")");
            }
            if (!seen.insert(K).second) {
                throw PSIEXCEPTION(
                    "SI_REKS_CONFIGS: duplicate K=" + std::to_string(K) +
                    " in one si_cassette");
            }
        }
        si_lists.push_back(std::move(sl));
    }

    // S!=0: override nalphapi/nbetapi so all active MOs appear occupied in
    // the DIIS proxy density (HF would give asymmetric a/b counts).
    if (reks_S > 0) {
        int n_occ_proxy = Ncore_ + catalog_.data->n_active_orbitals;
        for (int h = 0; h < nirrep_; ++h) {
            nalphapi_[h] = (h == 0) ? n_occ_proxy : 0;
            nbetapi_[h] = nalphapi_[h];
        }
    }

    use_trah_ = options_.get_bool("REKS_USE_TRAH");
    if (use_trah_) {
        trah_state_ = reks::TRAHState();
        trah_state_.trust_radius = 0.1;
    }

    // GVB-DIIS (Muller et al., JCP 100, 1226, 1994).
    use_gvb_diis_ = options_.get_bool("REKS_GVB_DIIS");
    if (!use_trah_ && !use_gvb_diis_) {
        throw PSIEXCEPTION(
            "REKS: no FON solver selected. Set REKS_USE_TRAH=true (default) "
            "or REKS_GVB_DIIS=true.");
    }
    if (use_gvb_diis_) {
        if (use_trah_) {
            outfile->Printf("  GVB-DIIS hybrid: TRAH warmup, switching to GVB-DIIS at iteration %d.\n",
                            options_.get_int("REKS_GVB_DIIS_START"));
            gvb_diis_active_ = false;
        } else {
            outfile->Printf("  GVB-DIIS: pure mode (no TRAH warmup).\n");
            gvb_diis_active_ = false;
        }
        diis_start_ = 9999;
        reks::GVBDIISEngine::Config cfg;
        cfg.level_shift = options_.get_double("REKS_GVB_LEVEL_SHIFT");
        gvb_diis_ = reks::GVBDIISEngine(cfg);
        gvb_diis_.reset();
        gvb_diis_start_ = options_.get_int("REKS_GVB_DIIS_START");

        // CFM (Muller default) vs ORBITAL (Sano 1995 / Brorsen 2024).
        std::string diis_form = options_.get_str("REKS_DIIS_FORMULATION");
        diis_formulation_ = (diis_form == "ORBITAL") ? DIISFormulation::ORBITAL
                                                     : DIISFormulation::CFM;
        orbital_runtime_active_ = false;
        orbital_last_err_max_ = -1.0;
        orbital_last_gorb_ = -1.0;
        orbital_stall_count_ = 0;
        orbital_pending_switch_to_cfm_ = false;
        orbital_cap_fired_this_iter_ = false;
        n_fon_ref_.clear();
        m_fon_ref_.clear();
        if (diis_formulation_ == DIISFormulation::ORBITAL) {
            outfile->Printf("  GVB-DIIS formulation: ORBITAL (Sano 1995 / Brorsen 2024) "
                            "with limit-cycle fall-back to CFM\n");
            reks::OrbitalDIISEngine::Config ocfg;
            ocfg.max_vectors = options_.get_int("DIIS_MAX_VECS");
            orbital_diis_ = reks::OrbitalDIISEngine(ocfg);
            orbital_diis_.reset();
            orbital_diis_cum_kappa_.clear();
            orbital_diis_cap_streak_ = 0;
            Ca_ref_.reset();
        }
    }

    active_mo_indices_.resize(catalog_.data->n_active_orbitals);
    for (int i = 0; i < catalog_.data->n_active_orbitals; ++i)
        active_mo_indices_[i] = Ncore_ + i;

    // Catalog dispatch wiring. Variant support already gated above
    // (variant_supported -> make_catalog) before the SA/SI option reads.
    reks::studio::allocate_reel(reel_, catalog_, nsopi_, nso_, n_extra);

    si_cassettes_.clear();

    // SA cassette: SA K-indices from SA_REKS_CONFIGS + per-K weights, plus any
    // runtime extra determinants (SA_REKS_EXTRA) and their fixed weights. The
    // source vectors are not read again, so move them in.
    sa_cassette_ = reks::studio::make_cassette(catalog_, std::move(sa_Ks),
                                          std::move(sa_weights),
                                          reks::studio::CassetteRole::SA,
                                          std::move(extra_microstates),
                                          std::move(extra_weights));

    // Trace how the SA pool resolves to live FON degrees of freedom: each config's
    // per-geminal weight dependencies (DiagDeps) and the unioned active n/m-geminal
    // sets that become the optimized n-FON / m-FON vectors.
    if (reks_debug_ >= 1) {
        const auto* ngt = sa_cassette_.n_geminal_templates();
        const auto* mgt = sa_cassette_.m_geminal_templates();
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
            outfile->Printf("  [POOL]   K=%-2d %-12s n_reads={", K, nm ? nm : "?");
            for (size_t j = 0; j < d.n_geminal_reads.size(); ++j)
                outfile->Printf("%d%s", d.n_geminal_reads[j],
                                j + 1 < d.n_geminal_reads.size() ? "," : "");
            outfile->Printf("} m_reads={");
            for (size_t j = 0; j < d.m_geminal_reads.size(); ++j)
                outfile->Printf("%d%s", d.m_geminal_reads[j],
                                j + 1 < d.m_geminal_reads.size() ? "," : "");
            outfile->Printf("}\n");
        }
        outfile->Printf("  [POOL]   => n-FON (%zu) active = ",
                        sa_cassette_.n_geminals_active.size());
        print_geminal_set(sa_cassette_.n_geminals_active, ngt);
        outfile->Printf("\n  [POOL]   => m-FON (%zu) active = ",
                        sa_cassette_.m_geminals_active.size());
        print_geminal_set(sa_cassette_.m_geminals_active, mgt);
        outfile->Printf("\n");
    }

    // m-FON seeding reads the SA cassette's active m-geminal pool and writes the
    // global FON snapshot, so both must already exist (sa_cassette_ above, reel_
    // from allocate_reel). The boundary entry point also throws on size mismatch.
    if (!reks_initial_m_fons_.empty()) {
        int expected_m = static_cast<int>(sa_cassette_.m_geminals_active.size());
        if (static_cast<int>(reks_initial_m_fons_.size()) != expected_m) {
            throw PSIEXCEPTION("REKS_INITIAL_M_FON: expected " + std::to_string(expected_m) +
                               " values (n_m_geminals), got " +
                               std::to_string(reks_initial_m_fons_.size()));
        }
        set_m_fon_vector(reks_initial_m_fons_);
        outfile->Printf("  REKS: seeded m-FON from REKS_INITIAL_M_FON =");
        for (double v : reks_initial_m_fons_) outfile->Printf(" %.6f", v);
        outfile->Printf("\n");
    }

    // SI cassettes: one per non-empty si_cassette.
    si_cassettes_.reserve(si_lists.size());
    for (const auto& sl : si_lists) {
        std::vector<int> sl_copy(sl);
        si_cassettes_.push_back(
            reks::studio::make_cassette(catalog_, std::move(sl_copy), {},
                                        reks::studio::CassetteRole::SI));
    }

    // Run-wide active set: allocation ceiling + global-L membership, fixed for
    // the run. Storage stays Catalog-sized; active-only allocation consumes
    // call_sheet_ below.
    call_sheet_ = reks::studio::build_call_sheet(sa_cassette_, si_cassettes_);

    // Active-only allocation: the compact per-L MO Fock (diagonal + active rows)
    // and the referenced base densities are allocated here for the si_sa_active
    // ceiling. Per-L contents are filled in stages (SA set during SCF, SI gap at
    // the PostSCF boundary). Inactive entries stay null.
    reks::studio::allocate_active_matrices(reel_, call_sheet_, nsopi_,
                                           catalog_.data->n_active_orbitals, nso_,
                                           functional_->needs_xc());

    if (reks_debug_ >= 1) {
        outfile->Printf("  [REKS_INIT] N=%d M=%d S=%d scheme=%d | "
                        "sa_Ks.size=%zu si_cassettes=%zu G=%d\n",
                        reks_N, reks_M, reks_S, reks_scheme,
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
        if (use_gvb_diis_ && !use_trah_) {
            outfile->Printf("      FON solver:          GVB-DIIS (no TRAH warmup)\n");
        } else if (use_gvb_diis_) {
            outfile->Printf("      FON solver:          TRAH warmup + GVB-DIIS\n");
        } else {
            outfile->Printf("      FON solver:          TRAH (combined orbital+FON)\n");
        }
        outfile->Printf("      Interpolation delta: %.4f\n", reks::delta_interp);
        outfile->Printf("      Initial FONs:       ");
        for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
            int g = sa_cassette_.n_geminals_active[u];
            double f0 = reel_.fon_state.n_fons[g].p;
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
    const int N = nsopi_[0];

    reks::scf::assemble_F_reks_MO(
        reel_, sa_cassette_,
        reel_.C_L, active_mo_indices_, Ncore_, N, reel_.F_reks);
}

void REKS::compute_weighting_factors() {
    timer_on("REKS: compute_weighting_factors");
    ScopedStage _ss_cwf(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "compute_weighting_factors");
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Weighting Factors C_L ===\n");
        for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
            int g = sa_cassette_.n_geminals_active[u];
            double f0 = reel_.fon_state.n_fons[g].p;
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

    // Refresh microstate weights from the current FON BEFORE the XC build, so the
    // C_L the grid-direct E1 accumulator folds into Sum_L C_L V_xc^L matches the C_L
    // build_F_acc_MO consumes (FON is stable until form_F's combined_step).
    // compute_weights is FON-only; compute_weighting_factors recomputes the same C_L later.
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    reks::scf::build_jk_cache(
        sa_cassette_, reel_, Ncore_, active_mo_indices_, Ca_, C_occ_cache_,
        *jk_, *functional_, Da_, Va_, rv_potential_,
        J_, K_, wK_, G_, vv10_E_rv_);

    // Snapshot the Fock-basis Ca once per SCF iter; the grid-direct XC kernel,
    // build_sa_focks_MO, and the post-SCF compute_si() all reuse this basis (form_C
    // may rotate Ca_ later). Snapshotted BEFORE build_microstate_xc so the kernel's
    // chi tensor and the AO->MO transform share one MO basis. Shape stable: copy in place.
    if (!reel_.Ca_fock_transform ||
        reel_.Ca_fock_transform->rowspi() != Ca_->rowspi() ||
        reel_.Ca_fock_transform->colspi() != Ca_->colspi()) {
        reel_.Ca_fock_transform = Ca_->clone();
    } else {
        reel_.Ca_fock_transform->copy(Ca_);
    }

    // The per-L MO diagonal of V_xc is consumed only by the GVB-DIIS multishell Fock;
    // the default TRAH path reads only the active rows. Build the diagonal (and its
    // costly full-MO projection) only when GVB-DIIS is in use.
    reks::scf::build_microstate_xc(
        reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_,
        uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, reel_.C_L,
        /*need_diag=*/use_gvb_diis_);

    reks::scf::build_sa_focks_MO(
        reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_, *jk_, H_);

    timer_off("REKS: build_sa_focks");
}

void REKS::compute_si() {
    if (si_computed_) return;
    timer_on("REKS: compute_si");
    // SCF is finished here; flush the SCF [TIME] summary once.
    if (reks_debug_ >= 1 && !scf_summary_printed_) {
        log_scf_summary_();
        scf_summary_printed_ = true;
        post_scf_times_.clear();
    }
    ScopedStage _ss_csi(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "compute_si");

    si_results_.assign(si_cassettes_.size(), reks::SIResult{});
    const bool needs_xc = functional_->needs_xc();

    // The SI-only gap microstates' compact MO Fock (diagonal + active rows) was
    // allocated at init (allocate_active_matrices, si_sa_active); its contents are
    // filled here from the converged orbitals by fill_missing_si_focks ->
    // build_sa_focks_MO.

    // Base-density gap: SCF form_D built only the SA-referenced patterns. Build the
    // SI-only patterns once here from the live Ca_ -- the SCF loop tail is
    // form_C -> form_D and nothing rotates Ca_ between the converged form_D and this
    // point, so Ca_ is exactly the basis the final form_D used for the SA patterns.
    // The gap densities are therefore bit-identical to a per-iteration form_D build.
    // fill_missing_si_focks below dereferences them.
    if (!call_sheet_.si_only_bitmask.empty()) {
        reks::scf::build_base_densities(sa_cassette_, call_sheet_.si_only_bitmask,
                                        reel_, Ncore_, active_mo_indices_, Ca_);
    }

    // Post-SCF batch fill: SCF only built the per-L Fock cache for the sa_cassette_
    // L set, but each si_cassette's SI Hamiltonian reads SI L's outside it. Fill
    // the gap (each SI cassette's microstates not in the SCF live set, built once),
    // reusing the still-valid SCF JK/RV cache and the SCF-snapshot Ca held in
    // reel_.Ca_fock_transform.
    reks::scf::fill_missing_si_focks(
        reel_, sa_cassette_, si_cassettes_, Ncore_, *functional_,
        uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, *jk_, H_);

    // E_L for the SI L's: populated from the cached SA Fock pipeline scalars over
    // the REAL-cassette union (each cassette's L's outside the SCF live set).
    // E_L[L] is FON-independent and L-keyed, so filling it per real cassette is
    // order- and dedup-safe (a shared L gets the same value from any cassette),
    // and the union FON relaxation below needs every union config's diagonal E_L.
    // Driven by the real cassettes -- never the union cassette, whose
    // cross-cassette off-diagonal pairs reference microstates outside si_sa_active
    // (unallocated per-L Fock).
    for (const reks::studio::Cassette& cassette : si_cassettes_) {
        reks::scf::build_si_microstate_focks(
            reel_, cassette, sa_cassette_,
            H_, nuclearrep_, needs_xc, reel_.E_L);
    }

    // One global SI FON. The union of all SI cassettes' configs forms a single SI
    // cassette (the diabatic-basis authority); its FON is relaxed ONCE so every
    // real cassette assembles its H / overlap / 1-RDM from one global FON. The
    // primary-K attribution is the global min config index (find_primary_K), so
    // the result is order-invariant and independent of how the SI pool is
    // partitioned into cassettes. The relaxation reads only diagonal E_L scalars
    // (config_microstate_writes), all in si_sa_active, so the union cassette's
    // cross-cassette phantom microstates are never dereferenced.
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
        // keep their SA-converged value. Every reader below + the post-loop
        // properties read this one global FON.
        ScopedStage _ss_fr(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "fon_relax");
        auto post = reks::fon_relax::optimize(
            union_cassette, sa_cassette_, reel_.fon_state, reel_.E_L, reks_debug_);
        reel_.fon_state.n_fons = std::move(post.n_fons);
        reel_.fon_state.m_fons = std::move(post.m_fons);
    }

    // FON-independent element pool, built once over the cassette union
    // (call_sheet_ eri_pairs / delta_keys). The active-orbital ERI tiles and the
    // deltas depend only on the converged orbitals, so every SI cassette
    // assembles its Hamiltonian from this single pool; each cassette's
    // compute_H_offdiag reads only its own subset of the union entries.
    reks::ActiveEriTiles active_eri_pool;
    if (!call_sheet_.eri_pairs.empty())
        active_eri_pool = compute_active_mo_eri(active_mo_indices_, call_sheet_.eri_pairs);
    std::vector<double> deltas_pool;
    if (!si_cassettes_.empty())
        deltas_pool = reks::si::build_delta_pool(
            si_cassettes_.front(), call_sheet_.delta_keys,
            reel_.F_MO_arows_a_L, reel_.F_MO_arows_b_L,
            active_mo_indices_, active_eri_pool);

    for (size_t k = 0; k < si_cassettes_.size(); ++k) {
        const reks::studio::Cassette& cassette = si_cassettes_[k];

        // Assemble this cassette's SI Hamiltonian + overlap from the global FON
        // and the shared pool, then diagonalize.
        std::vector<double> H_si, S_si;
        int n_out = 0, n_overlap = 0;
        {
            ScopedStage _ss_cse(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "compute_SI_energies");
            reks::si::build_hamiltonian(
                reel_, cassette, reel_.E_L, deltas_pool,
                reel_.lagrangians, functional_->x_alpha(), H_si, n_out);
            reks::si::build_overlap(
                reel_, cassette, S_si, n_overlap);
            si_results_[k] = reks::si::diagonalize(
                cassette, std::move(H_si), std::move(S_si), n_out);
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
// Universal across JK backends through jk_->compute().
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

    // ERI values (J_ij, K_ij) are supplied by the caller from the compact store.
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
        // FON: n-geminal (fon_p, fon_q) pairs + m-geminal (open-shell) pairs.
        int n_fon = static_cast<int>(sa_cassette_.n_geminals_active.size());
        int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int p = 0; p < n_fon; ++p) {
            const int g = sa_cassette_.n_geminals_active[p];
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", p,
                            reel_.fon_state.n_fons[g].p, reel_.fon_state.n_fons[g].q);
        }
        for (int p = 0; p < n_mfon; ++p) {
            const int g = sa_cassette_.m_geminals_active[p];
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", p,
                            reel_.fon_state.m_fons[g].p, reel_.fon_state.m_fons[g].q);
        }
        outfile->Printf("\n");
    }
    timer_off("REKS: compute_sa_energies");
}

// Diagnostic n-FON landscape dump. Active only when env REKS_LANDSCAPE_DUMP_ITER
// lists the current iteration; writes per-pair 1D scans and a 2D f0-f1 slice to a
// .dat file (env REKS_LANDSCAPE_FILE overrides the name). Off the production path.
void REKS::dump_fon_landscape(const reks::FONObjective&  obj,
                              const std::vector<double>& fon_before, int P) {
    const char* ls_iter_env = std::getenv("REKS_LANDSCAPE_DUMP_ITER");
    if (!ls_iter_env) return;

    bool do_dump = false;
    std::string tok;
    for (char c : std::string(ls_iter_env)) {
        if (c == ',') { if (!tok.empty() && std::stoi(tok) == iteration_) do_dump = true; tok.clear(); }
        else tok.push_back(c);
    }
    if (!tok.empty() && std::stoi(tok) == iteration_) do_dump = true;
    if (!do_dump) return;

    const char* fn_env = std::getenv("REKS_LANDSCAPE_FILE");
    std::string fn = fn_env ? std::string(fn_env)
                            : "reks_landscape_iter" + std::to_string(iteration_) + ".dat";
    FILE* fp = std::fopen(fn.c_str(), "w");
    if (!fp) {
        outfile->Printf("  [LANDSCAPE] iter=%d WARNING: could not open %s\n", iteration_, fn.c_str());
        return;
    }

    std::fprintf(fp, "# REKS FON landscape dump iter=%d P=%d\n", iteration_, P);
    std::fprintf(fp, "# Current FON: ");
    for (int p = 0; p < P; ++p) std::fprintf(fp, "%.8f ", fon_before[p]);
    std::fprintf(fp, "\n# E_L: (Catalog-indexed)");
    for (int Ls : sa_cassette_.microstates()) {
        std::fprintf(fp, " E[%s]=%.10f",
                     reks::report::microstate_label(sa_cassette_, Ls).c_str(),
                     reel_.E_L[Ls]);
    }
    std::fprintf(fp, "\n");

    const int N1 = 101;
    for (int p = 0; p < P; ++p) {
        std::fprintf(fp, "# --- 1D scan pair %d (other pairs fixed at current) ---\n", p);
        std::fprintf(fp, "# f_p  E_SA  grad_p  hess_diag_p\n");
        for (int i = 0; i < N1; ++i) {
            double fp_val = 1e-6 + (2.0 - 2e-6) * double(i) / double(N1 - 1);
            std::vector<double> ftry = fon_before;
            ftry[p] = fp_val;
            double E = obj.energy(ftry);
            auto g = obj.gradient(ftry);
            auto H = obj.hessian(ftry);
            std::fprintf(fp, "%10.6f %20.12f %16.8e %16.8e\n",
                         fp_val, E, g[p], H[p * P + p]);
        }
    }

    if (P >= 2) {
        std::fprintf(fp, "# --- 2D slice f0-f1 (other pairs fixed) ---\n");
        std::fprintf(fp, "# f0  f1  E_SA  g0  g1  h00  h01  h11\n");
        const int N2 = 51;
        for (int i = 0; i < N2; ++i) {
            double f0 = 1e-6 + (2.0 - 2e-6) * double(i) / double(N2 - 1);
            for (int j = 0; j < N2; ++j) {
                double f1 = 1e-6 + (2.0 - 2e-6) * double(j) / double(N2 - 1);
                std::vector<double> ftry = fon_before;
                ftry[0] = f0; ftry[1] = f1;
                double E = obj.energy(ftry);
                auto g = obj.gradient(ftry);
                auto H = obj.hessian(ftry);
                std::fprintf(fp, "%8.4f %8.4f %20.12f %12.4e %12.4e %12.4e %12.4e %12.4e\n",
                             f0, f1, E, g[0], g[1], H[0], H[1], H[P + 1]);
            }
        }
    }
    std::fclose(fp);
    outfile->Printf("  [LANDSCAPE] iter=%d dumped to %s\n", iteration_, fn.c_str());

    set_n_fon_vector(fon_before);
}

// GVB-DIIS FON: NR from the current FON (no CI re-seed). CI-init would push
// delocalized orbitals to the FON~2.0 boundary trap.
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

    int P = static_cast<int>(sa_cassette_.n_geminals_active.size());
    auto fon_before = n_fon_vector();

    if (!gvb_fon_initialized_) {
        // Pre-NR fgap inv-swap: if eps[mo_q] < eps[mo_p] for any pair, swap
        // bonding/antibonding columns in Ca_ (READ guess across state boundary).
        bool any_swap = false;
        if (epsilon_a_) {
            double* eps = epsilon_a_->pointer(0);
            for (int p = 0; p < P; ++p) {
                int g = sa_cassette_.n_geminals_active[p];
                const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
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
        // call LAPACK DSYEV with N=0. Mark initialized and return; the per-geminal
        // m-FON block runs on subsequent iterations.
        if (P == 0) {
            gvb_fon_initialized_ = true;
            compute_weighting_factors();
            timer_off("REKS: gvb_fon_step");
            return;
        }

        // Multi-start NR with boundary rejection. Tries {(1,...,1), CI-init},
        // picks lowest-E_SA *interior* candidate (boundary basins are typically
        // wrong-character traps when orbitals have not yet adapted).
        auto snap_init = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state);
        auto obj_init  = reks::build_n_geminal_objective(sa_cassette_,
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

    auto snap = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state);
    auto obj  = reks::build_n_geminal_objective(sa_cassette_, snap, reel_.E_L);

    dump_fon_landscape(obj, fon_before, P);

    // P==0 (SA pool activates no n-geminals): skip the zero-dimension n-FON solver
    // (DSYEV with N=0); keep the current (empty) FON. The m-FON block below still runs.
    reks::MicroSolverResult result;
    result.fon = fon_before;
    if (P > 0) {
        reks::FONMicroSolver solver(P);
        reks::MicroSolverConfig cfg;
        cfg.max_nr_iter = 20;
        cfg.max_ls_iter = 20;
        cfg.convergence_tol = 1e-12;
        cfg.lower_bound = 1e-8;
        cfg.upper_bound = 2.0 - 1e-8;
        cfg.min_eigenvalue = 1e-8;
        cfg.two_pass_ls = true;
        cfg.debug_level = (reks_debug_ >= 2) ? reks_debug_ : 0;

        result = solver.solve(obj, fon_before, cfg);
    }

    constexpr double fon_bnd_margin = 1e-8;
    for (int p = 0; p < P; ++p) {
        if (result.fon[p] >= 2.0 - fon_bnd_margin && fon_before[p] < 2.0 - fon_bnd_margin) {
            result.fon[p] = 2.0 - fon_bnd_margin;
        }
        if (result.fon[p] <= fon_bnd_margin && fon_before[p] > fon_bnd_margin) {
            result.fon[p] = fon_bnd_margin;
        }
    }

    set_n_fon_vector(result.fon);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [GVB-FON] iter=%d NR_iters=%d FON=(", iteration_, result.nr_iterations);
        for (int p = 0; p < P; ++p)
            outfile->Printf("%.8f%s", result.fon[p], p + 1 < P ? ", " : "");
        outfile->Printf(") prev=(");
        for (int p = 0; p < P; ++p)
            outfile->Printf("%.8f%s", fon_before[p], p + 1 < P ? ", " : "");
        outfile->Printf(")\n");
    }

    // m-FON per-geminal 1D NR mirroring the n-FON block above. Each active m-geminal is an
    // independent 1D solve -- there is no joint optimizer vector here -- so read and write the
    // global FONSnapshot directly by global geminal index g_abs. The frozen m_snap holds the
    // other geminals fixed, so the per-geminal solves are order-independent.
    const std::vector<int>& m_act = sa_cassette_.m_geminals_active;
    if (!m_act.empty()) {
        const double m_fon_lo_gvb =
            (reks_m_fon_lower_ >= 0.0) ? reks_m_fon_lower_ : 1e-8;

        reks::MicroSolverConfig mcfg;
        mcfg.max_nr_iter = 20;
        mcfg.max_ls_iter = 20;
        mcfg.convergence_tol = 1e-12;
        mcfg.lower_bound = m_fon_lo_gvb;
        mcfg.upper_bound = 2.0 - 1e-8;
        mcfg.min_eigenvalue = 1e-8;
        mcfg.two_pass_ls = true;
        mcfg.debug_level = (reks_debug_ >= 2) ? reks_debug_ : 0;

        auto m_snap = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state);
        const bool m_dbg = (reks_debug_ >= 1);
        std::vector<double> m_before, m_after;   // display only
        int m_nr_iters_total = 0;
        for (int g_abs : m_act) {
            const double m_prev = reel_.fon_state.m_fons[g_abs].p;
            auto m_obj = reks::build_m_geminal_objective(sa_cassette_,
                                                          g_abs, m_snap, reel_.E_L);
            reks::FONMicroSolver m_solver(1);
            std::vector<double> m_start{
                std::clamp(m_prev, mcfg.lower_bound, mcfg.upper_bound) };
            auto m_res = m_solver.solve(m_obj, m_start, mcfg);

            double new_m = m_res.fon[0];
            if (new_m >= 2.0 - fon_bnd_margin && m_prev < 2.0 - fon_bnd_margin)
                new_m = 2.0 - fon_bnd_margin;
            if (new_m <= m_fon_lo_gvb && m_prev > m_fon_lo_gvb)
                new_m = m_fon_lo_gvb;
            reel_.fon_state.m_fons[g_abs] = {new_m, 2.0 - new_m};
            m_nr_iters_total += m_res.nr_iterations;
            if (m_dbg) { m_before.push_back(m_prev); m_after.push_back(new_m); }
        }

        if (m_dbg) {
            outfile->Printf("  [GVB-FON] iter=%d m-NR_iters=%d m-FON=(", iteration_, m_nr_iters_total);
            for (size_t i = 0; i < m_after.size(); ++i)
                outfile->Printf("%.8f%s", m_after[i], i + 1 < m_after.size() ? ", " : "");
            outfile->Printf(") m-prev=(");
            for (size_t i = 0; i < m_before.size(); ++i)
                outfile->Printf("%.8f%s", m_before[i], i + 1 < m_before.size() ? ", " : "");
            outfile->Printf(")\n");
        }
    }

    // Orbital swap if n-FON crosses 1.0; sync m-FON on shared orbital pair.
    auto new_fon = result.fon;
    for (int p = 0; p < P; ++p) {
        if ((fon_before[p] > 1.0 && new_fon[p] < 1.0) || (fon_before[p] < 1.0 && new_fon[p] > 1.0)) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [GVB-FON] iter=%d swap pair %d (FON %.6f -> %.6f)\n",
                                iteration_, p, fon_before[p], new_fon[p]);
            }
            const auto& orbs = sa_cassette_.n_geminal_templates()[sa_cassette_.n_geminals_active[p]].orbitals;
            int i_idx = active_mo_indices_[orbs[0]];
            int j_idx = active_mo_indices_[orbs[1]];
            for (int row = 0; row < nso_; ++row) {
                double tmp = Ca_->get(row, i_idx);
                Ca_->set(row, i_idx, Ca_->get(row, j_idx));
                Ca_->set(row, j_idx, tmp);
            }
            new_fon[p] = 2.0 - new_fon[p];
            gvb_diis_had_swaps_ = true;

            // Mirror swap on any m-geminal sharing this pair (OSS asymmetric).
            const int n_mg = static_cast<int>(sa_cassette_.m_geminals_active.size());
            for (int u = 0; u < n_mg; ++u) {
                const int gm = sa_cassette_.m_geminals_active[u];
                const auto& m_orbs = sa_cassette_.m_geminal_templates()[gm].orbitals;
                const int o0 = m_orbs[0];
                const int o1 = m_orbs[1];
                if ((o0 == orbs[0] && o1 == orbs[1]) ||
                    (o0 == orbs[1] && o1 == orbs[0])) {
                    const double m_new = 2.0 - reel_.fon_state.m_fons[gm].p;
                    reel_.fon_state.m_fons[gm] = {m_new, 2.0 - m_new};
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [GVB-FON] iter=%d m-geminal %d synced (m -> %.6f) with pair %d swap\n",
                                        iteration_, gm, m_new, p);
                    }
                }
            }
        }
    }
    set_n_fon_vector(new_fon);

    compute_weighting_factors();
    timer_off("REKS: gvb_fon_step");
}

void REKS::form_D() {
    timer_on("REKS: form_D");
    ScopedStage _ss_form_D(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_D");
    // 1. Build standard density Da_ = C_occ * C_occ^T (needed for DIIS, convergence checks).
    //    Cache C_occ_cache_ here -- build_sa_focks reads it within the same
    //    SCF iter (Ca_ does not change between form_D and build_sa_focks).
    C_occ_cache_ = Ca_subset("SO", "OCC");
    // [READ_DBG] trace OCC subset size vs. expected active space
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

    // 2. Build REKS-specific base densities from current Ca_
    build_base_densities();

    // form_G() owns the FON dispatch and refreshes reel_.C_L each iteration
    // before form_F() reads it; computing weights here would be redundant.

    // 3. Monitor active orbitals
    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === Active Orbitals (after form_D) ===\n");

        // Get active MO indices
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

    // 1. SA microstate Focks (single JK batch).
    build_sa_focks();

    // 2. Microstate energies.
    compute_sa_energies();

    if (reks_debug_ >= 1) {
        print_sa_diagnostics();
    }

    // 3. FON dispatch.
    // GVB-DIIS owns the FON when it has activated, or when configured without
    // a TRAH warmup. Otherwise TRAH optimises FON inside combined_step()
    // (form_C); here we only refresh microstate weights from the current FON.
    const bool gvb_diis_step = use_gvb_diis_ && (gvb_diis_active_ || !use_trah_);
    if (gvb_diis_step) {
        gvb_fon_step();
    } else {
        compute_weighting_factors();
    }

    if (use_gvb_diis_ && reks_debug_ >= 1) {
        auto fon_vec = n_fon_vector();
        auto fon_grad = reks::REKSGradientEngine::compute_n_fon_gradient(
            sa_cassette_, reel_.fon_state, reel_.E_L);
        auto fon_hess = reks::REKSGradientEngine::compute_n_fon_hessian(
            sa_cassette_, reel_.fon_state, reel_.E_L);
        int np = static_cast<int>(sa_cassette_.n_geminals_active.size());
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
        int n_fon = static_cast<int>(sa_cassette_.n_geminals_active.size());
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
        int n_mfon = static_cast<int>(sa_cassette_.m_geminals_active.size());
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int k = 0; k < n_fon; ++k) {
            const int g = sa_cassette_.n_geminals_active[k];
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", k,
                            reel_.fon_state.n_fons[g].p, reel_.fon_state.n_fons[g].q);
        }
        for (int k = 0; k < n_mfon; ++k) {
            const int g = sa_cassette_.m_geminals_active[k];
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", k,
                            reel_.fon_state.m_fons[g].p, reel_.fon_state.m_fons[g].q);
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

    // F_reks is assembled in MO, then transformed back to AO (Fa_). The per-L
    // AO->MO microstate Focks come from scf::build_sa_focks_MO (F_MO_*_L[L]
    // populated, reel_.Ca_fock_transform snapshotted there); assemble_F_reks_MO
    // below zeroes reel_.F_reks, resets the lagrangians, sums the per-L Focks,
    // and symmetrizes.

    int N = nsopi_[0];

    // C_L-weighted accumulated MO Fock for the uniform off-diagonal blocks.
    // Built once here, before any assemble_F_reks_MO / build_generalized_fock in
    // this iteration (and reused by form_C's later build_generalized_fock).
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

        auto g_fon = reks::REKSGradientEngine::compute_n_fon_gradient(
            sa_cassette_, reel_.fon_state, reel_.E_L);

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

    // PGC: KKT boundary stationarity check before form_FDSmSDF.
    if (use_trah_ && iteration_ > 0) {
        int n_fon_pgc = static_cast<int>(sa_cassette_.n_geminals_active.size());
        // Pool-sized engine gradient (same one the optimizer steps on): g_fon_pgc[k]
        // is geminal n_geminals_active[k], so the boundary test at pool position k is
        // consistent with the global-g FON read below.
        auto g_fon_pgc = reks::REKSGradientEngine::compute_n_fon_gradient(
            sa_cassette_, reel_.fon_state, reel_.E_L);
        bool all_boundary = (n_fon_pgc > 0);
        for (int k = 0; k < n_fon_pgc && all_boundary; ++k) {
            double fon = reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[k]].p;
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
        // Suppress PGC boundary convergence on un-validated READ guess
        // (would short-circuit the boundary-trap escape in combined_step).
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

    // Pure-GGA virt-virt: replace F_reks block with RHF Fock to avoid
    // pathological virtual energies from negative microstate weights. Transform
    // only the virtual columns (O(nso^2 n_virt)), not the full MO Fock.
    if (functional_ && functional_->needs_xc() && functional_->is_gga() && functional_->x_alpha() < 0.01) {
        const int first_virt = active_mo_indices_.back() + 1;
        const int n_virt = N - first_virt;
        if (n_virt > 0) {
            const int nso = Ca_->rowspi()[0];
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
            double** Freks = reel_.F_reks->pointer(0);
            for (int v1 = 0; v1 < n_virt; ++v1)
                for (int v2 = 0; v2 < n_virt; ++v2)
                    Freks[first_virt + v1][first_virt + v2] = Fvvp[v1][v2];
        }
    }

    if (!reel_.F_reks_MO || reel_.F_reks_MO->rowdim(0) != reel_.F_reks->rowdim(0) ||
        reel_.F_reks_MO->coldim(0) != reel_.F_reks->coldim(0)) {
        reel_.F_reks_MO = std::make_shared<Matrix>("F_REKS_MO", nsopi_, nsopi_);
    }
    reel_.F_reks_MO->copy(reel_.F_reks);

    // Transform back to AO.
    auto SC = linalg::doublet(S_, Ca_, false, false);

    // GVB-DIIS gating: CFM needs gorb < 1e-3 with TRAH active; ORBITAL (Sano)
    // activates immediately with limit-cycle CFM fall-back.
    if (use_gvb_diis_ && !gvb_diis_active_ && iteration_ >= gvb_diis_start_) {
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
            gvb_diis_active_ = true;
            gvb_diis_.reset();
            gvb_diis_gorb_prev_ = 0.0;
            gvb_diis_stall_count_ = 0;

            if (diis_formulation_ == DIISFormulation::ORBITAL) {
                int nmo_act = Ca_->colspi()[0];
                int n_act = static_cast<int>(active_mo_indices_.size());
                int first_virt = (n_act > 0) ? active_mo_indices_.back() + 1 : Ncore_;
                int n_virt = nmo_act - first_virt;
                Ca_ref_ = Ca_->clone();
                Ca_ref_->set_name("Ca_ref (orbital DIIS)");
                n_fon_ref_ = n_fon_vector();
                m_fon_ref_ = m_fon_vector();
                orbital_diis_.reset();
                orbital_diis_cum_kappa_.assign(
                    reks::OrbitalDIISEngine::n_nonred(Ncore_, n_act, n_virt), 0.0);
                orbital_diis_cap_streak_ = 0;
                orbital_runtime_active_ = true;
                orbital_last_err_max_ = -1.0;
                orbital_last_gorb_ = -1.0;
                orbital_stall_count_ = 0;
                orbital_pending_switch_to_cfm_ = false;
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

    if (gvb_diis_active_) {
        // Reset DIIS history if orbital swaps occurred in previous form_C.
        // Swaps change MO ordering: stored AO/MO error vectors AND cumulative
        // kappa interpretation become inconsistent. ORBITAL mode also re-baselines
        // Ca_ref_ to current Ca_ (otherwise cumulative kappa is interpreted in
        // a stale frame).
        if (gvb_diis_had_swaps_) {
            gvb_diis_.reset();
            if (orbital_runtime_active_) {
                int nmo_loc = Ca_->colspi()[0];
                int n_act_loc = static_cast<int>(active_mo_indices_.size());
                int first_virt_loc = (n_act_loc > 0) ? active_mo_indices_.back() + 1 : Ncore_;
                int n_virt_loc = nmo_loc - first_virt_loc;
                Ca_ref_ = Ca_->clone();
                Ca_ref_->set_name("Ca_ref (orbital DIIS)");
                orbital_diis_.reset();
                orbital_diis_cum_kappa_.assign(
                    reks::OrbitalDIISEngine::n_nonred(Ncore_, n_act_loc, n_virt_loc), 0.0);
                orbital_diis_cap_streak_ = 0;
            }
            gvb_diis_had_swaps_ = false;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [GVB-DIIS] iter=%d RESET: orbital swap detected\n", iteration_);
            }
        }

        // Pending switch ORBITAL -> CFM (set by the limit-cycle detector in the
        // previous iter). Honored here so the rest of form_F runs in CFM mode;
        // rewinds Ca_/FON to Ca_ref_ (the ORBITAL-activation frame) so CFM
        // resumes from the point pure-CFM would, not the rotated state.
        if (orbital_pending_switch_to_cfm_) {
            orbital_runtime_active_ = false;
            orbital_pending_switch_to_cfm_ = false;
            gvb_diis_.reset();
            gvb_diis_gorb_prev_ = 0.0;
            gvb_diis_stall_count_ = 0;
            if (Ca_ref_) {
                Ca_->copy(Ca_ref_);
                Cb_->copy(Ca_ref_);
            }
            if (!n_fon_ref_.empty()) {
                set_n_fon_vector(n_fon_ref_);
            }
            if (!m_fon_ref_.empty()) {
                set_m_fon_vector(m_fon_ref_);
            }
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [ORB-DIIS] iter=%d limit-cycle fall-back: switching to CFM "
                    "(Ca_ + FON rewound to activation snapshot)\n",
                    iteration_);
            }
        }

        // GVB-DIIS body: build F^g, error vector, store, extrapolate.
        F_gen_ = build_generalized_fock();
        int nmo = Ca_->colspi()[0];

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

        // ORBITAL-DIIS path (Sano 1995 / Brorsen 2024): cumulative kappa
        // drives Ca_ via expm(K)*Ca_ref_, bypassing Fock diagonalization.
        if (orbital_runtime_active_) {
            auto pair_eris = compute_pair_eris();
            std::vector<double> gamma_aa, gamma_ca;
            compute_gamma_vectors(pair_eris, gamma_aa, gamma_ca);

            auto error = orbital_diis_.compute_newton_rotation(
                F_gen_, reel_.F_MO_diag_a_L, reel_.F_MO_diag_b_L, reel_.C_L, sa_cassette_,
                active_mo_indices_, Ncore_, nmo, gamma_aa, gamma_ca, reks_debug_, iteration_);

            // Brorsen Eq. 5: cum_trial = previous cumulative + Newton.
            std::vector<double> cum_trial = orbital_diis_cum_kappa_;
            const int n_kappa = static_cast<int>(error.size());
            if (static_cast<int>(cum_trial.size()) != n_kappa) {
                cum_trial.assign(n_kappa, 0.0);
            }
            for (int k = 0; k < n_kappa; ++k) cum_trial[k] += error[k];

            orbital_diis_.store(cum_trial, error);
            std::vector<double> kappa_opt = orbital_diis_.extrapolate();
            bool extrap_ok = !kappa_opt.empty();
            if (!extrap_ok) {
                kappa_opt = cum_trial;
            }

            bool capped = orbital_diis_.apply_step_cap(kappa_opt);
            orbital_cap_fired_this_iter_ = capped;
            if (capped) {
                ++orbital_diis_cap_streak_;
                if (reks_debug_ >= 1) {
                    double max_abs = 0.0;
                    for (double v : kappa_opt) max_abs = std::max(max_abs, std::abs(v));
                    outfile->Printf("  [ORB-DIIS] iter=%d step cap fired (max=%.4f, streak=%d)\n",
                                    iteration_, max_abs, orbital_diis_cap_streak_);
                }
                if (orbital_diis_cap_streak_ >= 3) {
                    orbital_diis_.reset();
                    orbital_diis_cap_streak_ = 0;
                    if (reks_debug_ >= 1) {
                        outfile->Printf(
                            "  [ORB-DIIS] iter=%d streak threshold reached: reset history\n",
                            iteration_);
                    }
                }
            } else {
                orbital_diis_cap_streak_ = 0;
            }

            orbital_diis_cum_kappa_ = kappa_opt;

            gvb_diis_gorb_norm_ = compute_full_gradient_norm(F_gen_);
            double err_max_now = 0.0;
            for (double e : error) err_max_now = std::max(err_max_now, std::abs(e));
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [ORB-DIIS] iter=%d count=%d err_max=%.3e gorb=%.3e extrap=%s |c|^2=%.3e\n",
                    iteration_, orbital_diis_.count(), err_max_now, gvb_diis_gorb_norm_,
                    extrap_ok ? "yes" : "no", orbital_diis_.last_c_norm_sq());
                if (extrap_ok) {
                    auto q = orbital_diis_.last_coefficients();
                    outfile->Printf("  [ORB-DIIS] iter=%d coeffs:", iteration_);
                    for (size_t k = 0; k < q.size(); ++k) outfile->Printf(" %.4f", q[k]);
                    outfile->Printf("\n");
                }
            }

            // Limit-cycle detector -> CFM fall-back when cap fires with flat err_max/gorb.
            if (orbital_cap_fired_this_iter_ && orbital_last_err_max_ >= 0.0
                && std::abs(err_max_now - orbital_last_err_max_) < orbital_stall_tol_
                && std::abs(gvb_diis_gorb_norm_ - orbital_last_gorb_) < orbital_stall_tol_) {
                ++orbital_stall_count_;
                if (orbital_stall_count_ >= orbital_stall_max_) {
                    orbital_pending_switch_to_cfm_ = true;
                    if (reks_debug_ >= 1) {
                        outfile->Printf(
                            "  [ORB-DIIS] iter=%d LIMIT-CYCLE detected (err_max=%.3e gorb=%.3e "
                            "stalled %d iters with cap firing): scheduling fall-back to CFM next iter\n",
                            iteration_, err_max_now, gvb_diis_gorb_norm_, orbital_stall_count_);
                    }
                }
            } else {
                orbital_stall_count_ = 0;
            }
            orbital_last_err_max_ = err_max_now;
            orbital_last_gorb_ = gvb_diis_gorb_norm_;

            // Placeholder Fa_ for SCF monitor; actual orbital update via expm.
            auto F_reks_AO = linalg::triplet(SC, reel_.F_reks, SC, false, false, true);
            reel_.F_reks->copy(F_reks_AO);
            Fa_->copy(reel_.F_reks);
            Fb_->copy(Fa_);
        } else {
        // CFM (Muller) GVB-DIIS: F^g + error vector + history.
        auto pair_eris = compute_pair_eris();
        std::vector<double> gamma_aa, gamma_ca;
        compute_gamma_vectors(pair_eris, gamma_aa, gamma_ca);

        auto F_g_MO =
            gvb_diis_.build_multishell_fock(F_gen_, reel_.F_reks_MO, reel_.F_MO_diag_a_L, reel_.F_MO_diag_b_L, reel_.C_L,
                                            sa_cassette_, active_mo_indices_, Ncore_, nmo, gamma_aa, gamma_ca,
                                            reks_debug_, iteration_);

        // Error matrix: off-diag of occupied rows in MO basis.
        auto E_MO = std::make_shared<Matrix>("Error MO", nmo, nmo);
        E_MO->zero();
        double** Eg = E_MO->pointer(0);
        double** Fg = F_g_MO->pointer(0);
        for (int i = 0; i < Ncore_; ++i)
            for (int j = i + 1; j < nmo; ++j) {
                Eg[i][j] = Fg[i][j];
                Eg[j][i] = Fg[i][j];
            }
        for (int ai : active_mo_indices_)
            for (int j = ai + 1; j < nmo; ++j) {
                Eg[ai][j] = Fg[ai][j];
                Eg[j][ai] = Fg[ai][j];
            }

        auto E_AO = linalg::triplet(SC, E_MO, SC, false, false, true);
        auto error = reks::GVBDIISEngine::flatten_upper_triangle(E_AO, nmo);
        auto F_g_AO = linalg::triplet(SC, F_g_MO, SC, false, false, true);

        if (reks_debug_ >= 1) {
            double err_max = 0.0, err_rms = 0.0;
            int err_max_idx = 0;
            for (int k = 0; k < static_cast<int>(error.size()); ++k) {
                double ae = std::abs(error[k]);
                err_rms += error[k] * error[k];
                if (ae > err_max) { err_max = ae; err_max_idx = k; }
            }
            err_rms = std::sqrt(err_rms / error.size());
            // Decode err_max_idx back to (i,j) pair
            int ei = 0, ej = 1;
            int cnt = 0;
            for (int ii = 0; ii < nmo && cnt <= err_max_idx; ++ii) {
                for (int jj = ii + 1; jj < nmo && cnt <= err_max_idx; ++jj) {
                    if (cnt == err_max_idx) { ei = ii; ej = jj; }
                    ++cnt;
                }
            }
            outfile->Printf("  [GVB-DIIS] iter=%d error: max=%.3e at (%d,%d), rms=%.3e, size=%d\n",
                            iteration_, err_max, ei, ej, err_rms, static_cast<int>(error.size()));

            auto fon_vec = n_fon_vector();
            outfile->Printf("  [GVB-DIIS] iter=%d FON=(", iteration_);
            for (size_t p = 0; p < fon_vec.size(); ++p)
                outfile->Printf("%.6f%s", fon_vec[p], p + 1 < fon_vec.size() ? ", " : "");
            outfile->Printf(")\n");
        }

        // 4. Store and compute gradient norm
        gvb_diis_.store(F_g_AO, error);
        gvb_diis_gorb_norm_ = compute_full_gradient_norm(F_gen_);

        // Gradient breakdown by component type
        if (reks_debug_ >= 2) {
            double** Fgp = F_gen_->pointer(0);
            int first_virt = active_mo_indices_.back() + 1;
            int n_act_loc = static_cast<int>(active_mo_indices_.size());
            double aa_sq = 0, ca_sq = 0, cv_sq = 0, av_sq = 0;
            for (int i = 0; i < n_act_loc; ++i)
                for (int j = i + 1; j < n_act_loc; ++j) {
                    int ai = active_mo_indices_[i], aj = active_mo_indices_[j];
                    double g = -2.0 * (Fgp[ai][aj] - Fgp[aj][ai]);
                    aa_sq += g * g;
                }
            for (int c = 0; c < Ncore_; ++c)
                for (int ai : active_mo_indices_) {
                    double g = -2.0 * (Fgp[c][ai] - Fgp[ai][c]);
                    ca_sq += g * g;
                }
            for (int c = 0; c < Ncore_; ++c)
                for (int v = first_virt; v < nmo; ++v) {
                    double g = -2.0 * Fgp[c][v];
                    cv_sq += g * g;
                }
            for (int ai : active_mo_indices_)
                for (int v = first_virt; v < nmo; ++v) {
                    double g = -2.0 * Fgp[ai][v];
                    av_sq += g * g;
                }
            outfile->Printf("  [GVB-DIIS] iter=%d gorb_components: aa=%.3e ca=%.3e cv=%.3e av=%.3e\n", iteration_,
                            std::sqrt(aa_sq), std::sqrt(ca_sq), std::sqrt(cv_sq), std::sqrt(av_sq));
        }

        // Stall counter only; ring buffer self-corrects (full reset would
        // collapse the next step to raw F^g and diverge).
        double gorb_ratio = (gvb_diis_gorb_prev_ > 1e-15) ? gvb_diis_gorb_norm_ / gvb_diis_gorb_prev_ : 0.0;
        if (gorb_ratio > 0.95 && gvb_diis_.count() >= 3) {
            ++gvb_diis_stall_count_;
        } else {
            gvb_diis_stall_count_ = 0;
        }
        gvb_diis_gorb_prev_ = gvb_diis_gorb_norm_;

        if (reks_debug_ >= 1) {
            outfile->Printf("  [GVB-DIIS] iter=%d count=%d max_err=%.3e gorb=%.3e stall=%d\n", iteration_,
                            gvb_diis_.count(), gvb_diis_.last_max_error(), gvb_diis_gorb_norm_, gvb_diis_stall_count_);
        }

        // IPR aliasing guard: 3 consecutive IPR rises past 60% of the
        // canonical->midpoint distance => DIIS is crossing basin divide.
        bool ipr_guard_fires = false;
        if (lambda_ipr_ > 0.0 && n_atoms_ipr_ > 0 && ipr_prevprev_ > 0.0
            && !ipr_guard_disabled_) {
            int    n_act_g   = static_cast<int>(active_mo_indices_.size());
            double can_ref   = static_cast<double>(n_act_g) / n_atoms_ipr_;
            double loc_ref   = 0.5 * static_cast<double>(n_act_g);
            double midpoint  = 0.5 * (can_ref + loc_ref);
            double drift_lim = can_ref + 0.6 * (midpoint - can_ref);

            bool rising_3 = (ipr_prevprev_ < ipr_prev_) &&
                            (ipr_prev_     < last_ipr_total_);
            bool in_zone  = (last_ipr_total_ > drift_lim);
            ipr_guard_fires = rising_3 && in_zone;
        }

        // Streak fail-safe: if guard fires STREAK_LIMIT iters with no net IPR
        // drop, target basin is unreachable -- disable for the rest of SCF.
        constexpr int STREAK_LIMIT = 10;
        if (ipr_guard_fires) {
            if (ipr_guard_streak_ == 0) {
                ipr_guard_streak_start_ipr_ = last_ipr_total_;
            }
            ipr_guard_streak_++;
            if (ipr_guard_streak_ >= STREAK_LIMIT
                && last_ipr_total_ >= ipr_guard_streak_start_ipr_) {
                ipr_guard_disabled_ = true;
                ipr_guard_fires     = false;
                if (reks_debug_ >= 1) {
                    outfile->Printf(
                        "  [IPR-GUARD] iter=%d DISABLED: fired %d iters, "
                        "IPR %.4f -> %.4f no net decrease. Target basin "
                        "unreachable from this trajectory; letting SCF "
                        "converge on its natural basin.\n",
                        iteration_, ipr_guard_streak_,
                        ipr_guard_streak_start_ipr_, last_ipr_total_);
                }
            }
        } else {
            ipr_guard_streak_           = 0;
            ipr_guard_streak_start_ipr_ = -1.0;
        }

        SharedMatrix F_opt;
        if (ipr_guard_fires) {
            gvb_diis_.reset();
            F_opt = nullptr;
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [IPR-GUARD] iter=%d trigger: IPR rising "
                    "%.4f -> %.4f -> %.4f, in transition zone; "
                    "using raw F^g and resetting DIIS history\n",
                    iteration_, ipr_prevprev_, ipr_prev_, last_ipr_total_);
            }
        } else {
            F_opt = gvb_diis_.extrapolate();
            // Subspace ill-conditioning (Hu-Yang 2010): nullptr when sum c_i^2 > 100;
            // at a fixed point flush history so next iter rebuilds clean.
            if (F_opt == nullptr && gvb_diis_.last_max_error() < 1e-3
                && gvb_diis_.count() > 5) {
                if (reks_debug_ >= 1) {
                    outfile->Printf(
                        "  [GVB-DIIS] iter=%d RESET: ill-conditioned subspace "
                        "(|c|^2=%.2e, max_err=%.3e)\n",
                        iteration_, gvb_diis_.last_c_norm_sq(), gvb_diis_.last_max_error());
                }
                gvb_diis_.reset();
            }
        }
        Fa_->copy(F_opt ? F_opt : F_g_AO);
        Fb_->copy(Fa_);

        ipr_prevprev_ = ipr_prev_;
        ipr_prev_     = last_ipr_total_;

        if (reks_debug_ >= 1) {
            outfile->Printf("  [GVB-DIIS] iter=%d extrapolated=%s\n", iteration_, F_opt ? "yes" : "no");
            if (F_opt) {
                auto q = gvb_diis_.last_coefficients();
                outfile->Printf("  [GVB-DIIS] iter=%d DIIS coefficients:", iteration_);
                for (size_t k = 0; k < q.size(); ++k) outfile->Printf(" %.4f", q[k]);
                outfile->Printf("\n");
            }
        }
        }
    } else {
        auto F_reks_AO = linalg::triplet(SC, reel_.F_reks, SC, false, false, true);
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
        int np_local = static_cast<int>(sa_cassette_.n_geminals_active.size());
        outfile->Printf("  [F_REKS] iter=%d", iteration_);
        for (int p = 0; p < np_local; ++p) {
            int g = sa_cassette_.n_geminals_active[p];
            const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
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

    // W_ac/W_bd hold 3SA weights here; 9SI values are produced by
    // fon_relax::optimize() after SCF convergence.
    timer_off("REKS: form_F");
}

SharedMatrix REKS::form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) {
    auto result = HF::form_FDSmSDF(Fso, Dso);

    // GVB-DIIS: rescale commutator RMS to true orbital-gradient norm so
    // the Python SCF monitor reads the physical gradient.
    if (gvb_diis_active_ && gvb_diis_gorb_norm_ > 0.0) {
        double current_rms = result->rms();
        if (current_rms > 1e-15) {
            result->scale(gvb_diis_gorb_norm_ / current_rms);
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
            int N_guess = nsopi_[0];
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

    // ORBITAL-DIIS path (Sano): cumulative kappa rotates Ca_, bypassing Fock-diag.
    if (gvb_diis_active_ && orbital_runtime_active_) {
        const int N_orb = Ca_->colspi()[0];
        auto Ca_new = orbital_diis_.apply_rotation(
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
    if (use_trah_ && iteration_ > 0 && !gvb_diis_active_) {
        combined_step();
    }

    int N = nsopi_[0];

    // F_MO = Ca^T Fa Ca: diagonalize in current MO basis (numerical stability vs raw Fa).
    auto F_MO_diis = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);

    // Freeze active-active off-diag so Fock diag does not undo TRAH rotations.
    if (use_trah_ && iteration_ > 0 && !trah_kappa_disabled_ && !gvb_diis_active_) {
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
    for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
        int g = sa_cassette_.n_geminals_active[u];
        const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
        gvb_pairs.emplace_back(orbs[0], orbs[1]);
    }
    double applied_shift = orbital_guard_.pre_diag(Fmo_guard, N, Ncore_, active_mo_indices_, gvb_pairs,
                                                   iteration_, reks_debug_, shift);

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
    auto mixing = orbital_guard_.post_diag(Up, eps_raw, N, Ncore_, active_mo_indices_, reks_debug_);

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
    auto C_old = Ca_->clone();
    auto C_new = linalg::doublet(C_old, U, false, false);
    Ca_->copy(C_new);
    Cb_->copy(Ca_);

    // eps already shift-clean (undo above + SwapOrbs reorder in post_diag).
    double* eps_p = eps->pointer();
    double* eps_a = epsilon_a_->pointer(0);
    if (gvb_diis_active_ && diis_formulation_ == DIISFormulation::CFM && reel_.F_reks_MO) {
        // CFM-DIIS Fa_=F^g (artificial diag i*ls); take eps from F_reks projected to
        // new MO basis: F_phys_new = U^T reel_.F_reks_MO U.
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

// REKS::form_C_read_guess_update -- iter<=0 with READ guess: NO-OP on Ca_.
// Joint kappa+FON correction is left to TRAH combined_step at iter>=1.
void REKS::form_C_read_guess_update() {
    timer_on("REKS: form_C_read_guess_update");
    ScopedStage _ss_fcrgu(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "form_C_read_guess_update");
    const int N = nsopi_[0];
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

double REKS::compute_E() {
    // SAD guess iteration: assemble energy from components.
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

    // SA-decomposed components for the "=> Energetics <=" table.
    // Pure 2e (RHF/UHF convention): Two-Electron_L = 0.5*(Da*Fa+Db*Fb-E_1e_L) - 0.5*tr(D_L*V_xc_L).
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

    return E_total;
}

/// Update last_computed_dE_ and energy_oscillation_count_ from current reel_.E_L/reel_.C_L.
void REKS::print_sa_diagnostics() {
    int n_sa = n_sa_microstates();
    if (n_sa < 2) return;
    if (!catalog_.data || reel_.E_L.empty()) return;

    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

    // last_computed_dE_ must be set before prev_E_total_ is overwritten (print_iteration_diagnostics reads it).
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

/// Single-line `[REKS] iter=... E_SA=... dE=... fN=... dfN=... fgapN=... osc=N` for log parsing.
void REKS::print_iteration_diagnostics() {
    int np = static_cast<int>(sa_cassette_.n_geminals_active.size());

    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
    double dE = last_computed_dE_;  // set in print_sa_diagnostics before prev_E_total_ update

    outfile->Printf("  [REKS] iter=%d E_SA=%.14f dE=%+.6e", iteration_, E_SA, dE);

    // FON value + delta vs previous iteration.
    for (int p = 0; p < np; ++p) {
        double fp = reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[p]].p;
        double prev_fp = (p < static_cast<int>(prev_fon_.size())) ? prev_fon_[p] : fp;
        outfile->Printf(" f%d=%.8f df%d=%+.4e", p, fp, p, fp - prev_fp);
    }

    // Per-unit Fock eigenvalue gap eps[q] - eps[p].
    {
        double* eps = epsilon_a_->pointer(0);
        for (int p = 0; p < np; ++p) {
            int g = sa_cassette_.n_geminals_active[p];
            const auto& orbs = sa_cassette_.n_geminal_templates()[g].orbitals;
            int mo_p = active_mo_indices_[orbs[0]];
            int mo_q = active_mo_indices_[orbs[1]];
            outfile->Printf(" fgap%d=%+.6f", p, eps[mo_q] - eps[mo_p]);
        }
    }

    if (energy_oscillation_count_ > 0) outfile->Printf(" osc=%d", energy_oscillation_count_);
    outfile->Printf("\n");

    prev_fon_.resize(np);
    for (int p = 0; p < np; ++p) prev_fon_[p] = reel_.fon_state.n_fons[sa_cassette_.n_geminals_active[p]].p;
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

// Post-SCF state properties: compute -> print -> register pipeline.

REKS::SIProperties REKS::compute_state_properties(
    const reks::studio::Cassette& cassette, const reks::SIResult& sir,
    const std::vector<double>& rho_diab) const {
    timer_on("REKS: compute_state_properties");
    ScopedStage _ss_csp(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "state_properties");
    SIProperties out;

    // RDM-based path requires diabatic-RDM codegen support.
    if (sir.n_states < 1 || sir.coeffs.empty()) {
        timer_off("REKS: compute_state_properties");
        return out;
    }
    // Diabatic-RDM availability is variant-global (Catalog const); all four
    // registered variants expose fill_diabatic_RDM.
    if (!reks::studio::has_diabatic_rdm(catalog_.variant)) {
        timer_off("REKS: compute_state_properties");
        return out;
    }

    const int n_si    = sir.n_states;      // config-space dimension (rho_adiab / coeffs stride)
    const int n_phys  = sir.n_physical;    // physical states; null-space suffix carries no dipole
    const int N_act   = sa_cassette_.n_active_orbitals();
    const int n_pairs = n_phys * (n_phys - 1) / 2;
    const size_t N2   = static_cast<size_t>(N_act) * N_act;

    // --- AO dipole integrals + nuclear dipole ---
    auto mints = std::make_shared<MintsHelper>(basisset_);
    std::vector<SharedMatrix> ao_dip = mints->ao_dipole();  // [0]=x, [1]=y, [2]=z

    std::array<double, 3> mu_nuc = {0.0, 0.0, 0.0};
    for (int A = 0; A < molecule_->natom(); ++A) {
        double Z = molecule_->Z(A);
        mu_nuc[0] += Z * molecule_->x(A);
        mu_nuc[1] += Z * molecule_->y(A);
        mu_nuc[2] += Z * molecule_->z(A);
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

    // Core contribution: 2 * sum_{p<Ncore_} d_pp; active part comes from rho^(II).
    std::array<double, 3> mu_core = {0.0, 0.0, 0.0};
    for (int axis = 0; axis < 3; ++axis)
        for (int p = 0; p < Ncore_; ++p)
            mu_core[axis] += 2.0 * mo_dip[axis]->get(p, p);

    std::vector<double> rho_adiab =
        reks::rdm::adiabatic(rho_diab, cassette, sir);

    // Active-block MO dipole: d_act[axis][p*N+q] = mo_dip[axis](MO_p, MO_q).
    std::array<std::vector<double>, 3> d_act;
    for (int axis = 0; axis < 3; ++axis) {
        d_act[axis].resize(N2);
        for (int p = 0; p < N_act; ++p)
            for (int q = 0; q < N_act; ++q)
                d_act[axis][p * N_act + q] =
                    mo_dip[axis]->get(active_mo_indices_[p],
                                      active_mo_indices_[q]);
    }

    // --- Output buffers (physical states only) ---
    out.perm_dipole.assign(n_phys, {0.0, 0.0, 0.0});
    out.trans_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
    out.osc_str.assign(n_pairs, 0.0);

    auto contract_axis = [&](int I, int J, int axis) -> double {
        const double* blk = &rho_adiab[(static_cast<size_t>(I) * n_si + J) * N2];
        double s = 0.0;
        for (size_t pq = 0; pq < N2; ++pq) s += blk[pq] * d_act[axis][pq];
        return s;
    };

    // Permanent dipoles: mu_nuc + mu_core + Tr[rho^(II) d_active].
    for (int I = 0; I < n_phys; ++I)
        for (int axis = 0; axis < 3; ++axis)
            out.perm_dipole[I][axis] =
                mu_nuc[axis] + mu_core[axis] + contract_axis(I, I, axis);

    // Transition dipoles + oscillator strengths.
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

    // --- SI eigensystem ---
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

    // --- State properties (physical states only) ---
    {
        auto pdm = std::make_shared<Matrix>("SSR PERMANENT DIPOLES" + suf, n_st, 3);
        for (int I = 0; I < n_st; ++I)
            for (int a = 0; a < 3; ++a)
                pdm->set(0, I, a, props.perm_dipole[I][a] * pc_dipmom_au2debye);
        record("SSR PERMANENT DIPOLES", pdm);
    }

    const int n_pairs = n_st * (n_st - 1) / 2;
    if (n_pairs > 0) {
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

    if (n_st > 1) {
        auto ddm = std::make_shared<Matrix>("SSR DIFFERENCE DIPOLES" + suf, n_st - 1, 3);
        for (int I = 1; I < n_st; ++I)
            for (int a = 0; a < 3; ++a)
                ddm->set(0, I - 1, a,
                        (props.perm_dipole[I][a] - props.perm_dipole[0][a]) * pc_dipmom_au2debye);
        record("SSR DIFFERENCE DIPOLES", ddm);
    }

    // Cross-state diabatic 1-RDM rho^(KL): rows K*n_si+L, cols p*N_act+q.
    // Off-diag from codegen fill_diabatic_RDM, diagonal from microstate occupations.
    if (reks::studio::has_diabatic_rdm(catalog_.variant)) {
        const int N_act = sa_cassette_.n_active_orbitals();
        const size_t N2 = static_cast<size_t>(N_act) * N_act;
        auto rho_mat = std::make_shared<Matrix>(
            "SSR ONE-RDM DIABATIC" + suf, n * n, N_act * N_act);
        for (int KL = 0; KL < n * n; ++KL)
            for (size_t pq = 0; pq < N2; ++pq)
                rho_mat->set(0, KL, static_cast<int>(pq),
                             rho_diab[static_cast<size_t>(KL) * N2 + pq]);
        record("SSR ONE-RDM DIABATIC", rho_mat);
    }

    // Path B MOs (reel_.Ca_fock_transform) + Ncore -- exposed for external re-derivation.
    {
        auto C_path_b = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
        record("REKS C PATH B", C_path_b);
        auto ncore_mat = std::make_shared<Matrix>("REKS NCORE" + suf, 1, 1);
        ncore_mat->set(0, 0, 0, static_cast<double>(Ncore_));
        record("REKS NCORE", ncore_mat);
    }

    // PostSCF n-FON/m-FON for this SI module (scheme>0). Bare "REKS FON"/"REKS M_FON"
    // belong to the SA scheme=0 vector; K-suffixed entries carry optimized PostSCF FONs
    // plus META rows (scheme / orb_p / orb_q) for external readers.
    // K-suffixed FON arrays carry the PostSCF-optimized n/m-FON for this SI module's
    // scheme (e.g. REKS44 18SI relaxes scheme-1 pairs beyond the SA pool's subset).
    // The geminal template table is variant-global, so it is read from sa_cassette_
    // (catalog-wide); reel_.fon_state holds the optimized values for both schemes.
    {
        const int n_fon = sa_cassette_.n_n_geminals();
        if (n_fon > 0) {
            auto fon_si = std::make_shared<Matrix>("REKS FON" + suf, 1, n_fon);
            auto fon_si_meta = std::make_shared<Matrix>("REKS FON META" + suf, 3, n_fon);
            for (int g = 0; g < n_fon; ++g) {
                const auto& tpl = sa_cassette_.n_geminal_templates()[g];
                const auto& fon = reel_.fon_state.n_fons[g];
                fon_si->set(0, 0, g, fon.p);
                fon_si_meta->set(0, 0, g, static_cast<double>(tpl.scheme));
                fon_si_meta->set(0, 1, g, static_cast<double>(tpl.orbitals[0]));
                fon_si_meta->set(0, 2, g, static_cast<double>(tpl.orbitals[1]));
            }
            set_array_variable("REKS FON" + suf, fon_si);
            set_array_variable("REKS FON META" + suf, fon_si_meta);
        }
        const int n_mfon = sa_cassette_.n_m_geminals();
        if (n_mfon > 0) {
            auto m_fon_si = std::make_shared<Matrix>("REKS M_FON" + suf, 1, n_mfon);
            auto m_fon_si_meta = std::make_shared<Matrix>("REKS M_FON META" + suf, 3, n_mfon);
            for (int g = 0; g < n_mfon; ++g) {
                const auto& tpl = sa_cassette_.m_geminal_templates()[g];
                const auto& fon = reel_.fon_state.m_fons[g];
                m_fon_si->set(0, 0, g, fon.p);
                m_fon_si_meta->set(0, 0, g, static_cast<double>(tpl.scheme));
                m_fon_si_meta->set(0, 1, g, static_cast<double>(tpl.orbitals[0]));
                m_fon_si_meta->set(0, 2, g, static_cast<double>(tpl.orbitals[1]));
            }
            set_array_variable("REKS M_FON" + suf, m_fon_si);
            set_array_variable("REKS M_FON META" + suf, m_fon_si_meta);
        }
    }
}

// State-resolved natural orbitals: compute -> print -> register, with the same
// compute/print/register split used for SIProperties.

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
    if (!reks::studio::has_diabatic_rdm(catalog_.variant)) {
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
    const int n_st  = nos.n_states;   // physical states (Table A/B rows, integrity)
    const int n_cfg = sir.n_states;   // config-space dimension (Table A columns, coeffs/rho_diab stride)
    const int N    = nos.n_active;
    if (n_st < 1 || N < 1) return;

    const std::string ml = reks::report::method_label(
        sa_cassette_,
        static_cast<int>(cassette.K_indices.size()));

    const std::vector<int>& slice_K = cassette.K_indices;
    auto slice_name = [&](int J) -> std::string {
        const int idx = (static_cast<int>(slice_K.size()) == n_cfg) ? slice_K[J] : J;
        return reks::report::si_config_name(sa_cassette_, idx);
    };

    // Block boundary width tied to widest content row in this section:
    //  Table A row = 31 char label + n_cfg * 14 per coeff cell.
    //  Cap at kSIBlockColumns columns per block so REKS(4,4)-18SI fits and
    //  REKS(6,6)-27SI wraps onto a second block.
    const int ncol_si = std::min(n_cfg, reks::kSIBlockColumns);
    const int frame_w = std::max(60, 31 + ncol_si * 14);
    const std::string heq(static_cast<size_t>(frame_w), '=');
    const std::string hdh(static_cast<size_t>(frame_w), '-');

    outfile->Printf("\n  %s\n", heq.c_str());
    outfile->Printf("    SSR Natural Occupations / Orbitals (unrelaxed)  K=%d  %s\n",
                    K, ml.c_str());
    outfile->Printf("  %s\n", hdh.c_str());

    // Table A: every SI eigenvector coefficient (rows = states, cols = configs).
    if (!sir.coeffs.empty() &&
        static_cast<int>(sir.coeffs.size()) == n_cfg * n_cfg) {
        outfile->Printf("\n    Table A: SI eigenvector composition (full)\n");
        outfile->Printf("    ------------------------------------------\n");

        // Sized so 18SI fits as one block; 27SI wraps to (18 + 9).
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

    // ---- Table B: per-state FONs and natural orbitals ----
    outfile->Printf("\n    Table B: per-state FONs and natural orbitals\n");
    outfile->Printf("    --------------------------------------------\n");
    outfile->Printf("    (u_alpha rows = expansion of NO alpha in active SCF MOs)\n");
    for (int k = 0; k < n_st; ++k) {
        outfile->Printf("\n      SSR state %d:\n", k);

        outfile->Printf("        n_alpha:    ");
        for (int alpha = 0; alpha < N; ++alpha) {
            outfile->Printf("  %10.6f", nos.occupations[k * N + alpha]);
        }
        outfile->Printf("\n");

        for (int alpha = 0; alpha < N; ++alpha) {
            outfile->Printf("        u_alpha[%d]:", alpha);
            for (int p = 0; p < N; ++p) {
                const double cpa = nos.orbitals[k * N * N + p * N + alpha];
                const std::string lab = reks::report::orbital_label(p);
                outfile->Printf("  %+8.4f %-2s", cpa, lab.c_str());
            }
            outfile->Printf("\n");
        }
    }
    outfile->Printf("    --------------------------------------------\n");

    // Pre-diagonalization rho^(k) and diabatic rho^(IJ) dump.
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

    // Closer: outer block boundary for the entire SSR Natural section.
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
            "SSR ONE-RDM ACTIVE" + suf_K + suf_S, N, N);
        for (int p = 0; p < N; ++p)
            for (int q = 0; q < N; ++q)
                rho_k->set(0, p, q, nos.rdm[k * N * N + p * N + q]);
        record("SSR ONE-RDM ACTIVE" + suf_S, rho_k);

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

    // Distinct geminal scheme tags over BOTH the active n- and m-geminal pools of
    // the reported cassette. The n-layer (PPS) is typically one scheme (optimized
    // in SCF); the m-layer (OSS) spans every scheme the cassette's configs read,
    // each relaxed post-SCF into the global FON. A tag is shown if either layer
    // has a geminal in it; n-FON / m-FON rows below are gated per layer.
    auto add_unique = [](std::vector<int>& v, int x) {
        if (std::find(v.begin(), v.end(), x) == v.end()) v.push_back(x);
    };
    std::vector<int> n_tags, m_tags;
    for (int g : cassette.n_geminals_active)
        add_unique(n_tags, cassette.n_geminal_templates()[g].scheme);
    for (int g : cassette.m_geminals_active)
        add_unique(m_tags, cassette.m_geminal_templates()[g].scheme);
    std::vector<int> scheme_tags = n_tags;
    for (int t : m_tags) add_unique(scheme_tags, t);
    std::sort(scheme_tags.begin(), scheme_tags.end());

    auto has_tag = [](const std::vector<int>& v, int tag) {
        return std::find(v.begin(), v.end(), tag) != v.end();
    };

    enum class GeminalLayer { N, M };
    auto orb_letter = [&](int p) { return reks::report::orbital_label(p); };
    // A scheme's pair partition is layer-independent (the same orbital pairing
    // defines both its n- and m-geminals); read it from whichever layer the
    // cassette activates for this tag, n-layer preferred.
    auto pair_partition_label = [&](int tag) {
        std::string out;
        bool first = true;
        const bool from_n = has_tag(n_tags, tag);
        const auto& gems = from_n ? cassette.n_geminals_active
                                  : cassette.m_geminals_active;
        for (int g : gems) {
            const auto& gem = from_n ? cassette.n_geminal_templates()[g]
                                     : cassette.m_geminal_templates()[g];
            if (gem.scheme != tag) continue;
            if (!first) out += " & ";
            out += "(" + orb_letter(gem.orbitals[0]) + "," + orb_letter(gem.orbitals[1]) + ")";
            first = false;
        }
        return out;
    };

    // Geminal -> FONs by orbital position, filtered to the requested scheme tag.
    // `filled[k]` flags orbitals that participate in any pair of the scheme.
    // FONs come from the global reel_.fon_state by catalog geminal index g:
    // SA geminals hold their SCF value, SI-only geminals their post-SCF relaxation.
    auto build_fon = [&](GeminalLayer layer, int tag) {
        std::vector<double> fon(n_active, 0.0);
        std::vector<int> filled(n_active, 0);
        const auto& active_gems = (layer == GeminalLayer::N)
                                      ? cassette.n_geminals_active
                                      : cassette.m_geminals_active;
        for (int g : active_gems) {
            const auto& tmpl = (layer == GeminalLayer::N)
                                   ? cassette.n_geminal_templates()[g]
                                   : cassette.m_geminal_templates()[g];
            if (tmpl.scheme != tag) continue;
            const int p = tmpl.orbitals[0];
            const int q = tmpl.orbitals[1];
            if (p < 0 || p >= n_active || q < 0 || q >= n_active) continue;
            const auto& fon_g = (layer == GeminalLayer::N)
                                    ? reel_.fon_state.n_fons[g]
                                    : reel_.fon_state.m_fons[g];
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

    // One header line per scheme tag spanned by the cassette's geminals.
    for (size_t i = 0; i < scheme_tags.size(); ++i) {
        outfile->Printf("      %-14s Scheme %d: %s\n",
                        i == 0 ? "Geminal Pairs" : "",
                        scheme_tags[i],
                        pair_partition_label(scheme_tags[i]).c_str());
    }
    outfile->Printf("    %s\n", rule.c_str());

    // Row: Orbital (global MO index + irrep label; REKS forces C1 -> always "A").
    outfile->Printf("      %-14s ", "Orbital");
    for (int k = 0; k < n_active; ++k) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%d%s", active_mo_indices_[k] + 1, "A");
        outfile->Printf(" %10s ", buf);
    }
    outfile->Printf("\n");

    // Row: Energy (Ha) from epsilon_a_ (irrep 0; REKS is C1).
    outfile->Printf("      %-14s ", "Energy (Ha)");
    for (int k = 0; k < n_active; ++k) {
        outfile->Printf(" %10.6f ", epsilon_a_->get(0, active_mo_indices_[k]));
    }
    outfile->Printf("\n");

    // Row: REKS orbital letter (a / b / c / ...).
    outfile->Printf("      %-14s ", "REKS label");
    for (int k = 0; k < n_active; ++k) {
        const std::string lab = reks::report::orbital_label(k);
        outfile->Printf(" %10s ", lab.c_str());
    }
    outfile->Printf("\n");

    // Per scheme tag: an n-FON row iff the cassette activates n-geminals in it
    // (the SCF-optimized PPS layer), an m-FON row iff it activates m-geminals
    // (the OSS layer, one row per scheme it spans).
    for (int tag : scheme_tags) {
        if (has_tag(n_tags, tag)) {
            auto [n_fon, filled] = build_fon(GeminalLayer::N, tag);
            char header[32];
            std::snprintf(header, sizeof(header), "n-FON (Scheme%d)", tag);
            outfile->Printf("      %-13s", header);
            for (int k = 0; k < n_active; ++k) {
                if (filled[k]) outfile->Printf(" %10.6f ", n_fon[k]);
                else           outfile->Printf(" %10s ", "--");
            }
            outfile->Printf("\n");
        }
        if (has_tag(m_tags, tag)) {
            auto [m_fon, filled] = build_fon(GeminalLayer::M, tag);
            char header[32];
            std::snprintf(header, sizeof(header), "m-FON (Scheme%d)", tag);
            outfile->Printf("      %-13s", header);
            for (int k = 0; k < n_active; ++k) {
                if (filled[k]) outfile->Printf(" %10.6f ", m_fon[k]);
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

    // Copy persistent REKS/RHF matrices (skip those deleted in finalize()).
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

    // H_ and X_ are reset in HF ctor; restore them.
    auto SO2AO = aotoso()->transpose();
    if (H_) reks_wfn->H_->remove_symmetry(H_, SO2AO);
    if (X_) reks_wfn->X_->remove_symmetry(X_, SO2AO);

    return reks_wfn;
}

// IPR delocalization penalty:
//   E_pen  = lambda * sum_i sum_A p_A(i)^2
//   p_A(i) = sum_{mu in A} Ctil[mu,i]^2,  Ctil = S^{1/2} * Ca[:, active]
// Gradient enters F_gen active-active block; Hessian goes directly into combined_step gh.H.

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

    // W = S^{1/2}*Ca (LOWDIN -> Ctil) or S*Ca (MULLIKEN); below builds p_A and a_A from it.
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
                // MULLIKEN: use symmetric mixed-product form.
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

    // F_IPR_MO[p,q] = 2*lambda * sum_A p_A(p) * a_A(p,q)  (p<q)
    // F_IPR_MO[q,p] = 2*lambda * sum_A p_A(q) * a_A(p,q)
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

    // Pair index for i<j on a flat upper-triangle row-major layout.
    auto pidx = [n_act](int i, int j) {
        return i * n_act - i * (i + 1) / 2 + (j - i - 1);
    };
    // Unified M_A(i,j) accessor: diagonal uses p_A, off-diagonal uses a_A.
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
        for (int u = 0; u < static_cast<int>(sa_cassette_.n_geminals_active.size()); ++u) {
            int g = sa_cassette_.n_geminals_active[u];
            for (int orb : sa_cassette_.n_geminal_templates()[g].orbitals) mo_to_unit[orb] = u;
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

// [TIME] logging helpers (gated by reks_debug_>=1). Sub-stages nest inside
// top-level stages -- breakdown is NOT a disjoint partition.

namespace {

// Fixed key order for SCF-iter and SCF-summary output.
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

// Fixed key order for post-SCF output.
const char* const kPostScfStageOrder[] = {
    "compute_si",        "compute_SI_energies",
    "optimize_m_post",   "optimize_n_post",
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
    double total = 0.0;
    for (const auto& kv : post_scf_times_) total += kv.second;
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

    if (gvb_diis_active_) {
        labels.emplace_back(diis_formulation_ == DIISFormulation::ORBITAL
                                ? "ORB-GVB-DIIS"
                                : "CFM-GVB-DIIS");
    } else if (use_trah_) {
        labels.emplace_back("TRAH");
    }
    if (kdiis_active_) {
        labels.emplace_back("kDIIS");
    }
    return labels;
}

}  // namespace scf
}  // namespace psi
