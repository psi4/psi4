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
#include "psi4/libmints/local.h"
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
#include <cassert>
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

    if (guess_fon_ && active_space_) {
        const int n_fon = active_space_->n_n_geminals();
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
                active_space_->set_n_fon(k, f);
                if (clamped) {
                    outfile->Printf("    f[%d] = %.12f  (clamped from %.12f)\n", k, f, f_raw);
                } else {
                    outfile->Printf("    f[%d] = %.12f\n", k, f);
                }
            }
        } else {
            outfile->Printf(
                "  REKS READ: WARNING -- guess_fon_ size %d does not match n_n_geminals %d; "
                "using default FON=1.0 (active-active freeze in form_C will be DISABLED).\n",
                got, n_fon);
            guess_fon_.reset();
        }
    }

    if (reks_debug_ >= 1) {
        const int n_fon = active_space_ ? active_space_->n_n_geminals() : 0;
        outfile->Printf("  [READ_DBG] REKS::guess() post-restore FON:");
        for (int k = 0; k < n_fon; ++k) {
            outfile->Printf(" f%d=%.15f", k, active_space_->n_geminal(k).fon_p);
        }
        outfile->Printf(" (guess_fon_=%s)\n", guess_fon_ ? "SET" : "nullptr");
    }

    if (guess_m_fon_ && active_space_) {
        const int n_mfon = active_space_->n_m_geminals();
        const int rows = guess_m_fon_->nrow();
        const int cols = guess_m_fon_->ncol();
        const int got = rows * cols;
        if (got == n_mfon) {
            constexpr double fon_bnd_margin = 1e-8;
            double** Gp = guess_m_fon_->pointer(0);
            outfile->Printf("  REKS READ: restoring m-FON from saved wavefunction:\n");
            for (int g = 0; g < n_mfon; ++g) {
                double f_raw = (rows == 1) ? Gp[0][g] : Gp[g][0];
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
                active_space_->set_m_fon(g, f);
                if (clamped) {
                    outfile->Printf("    m[%d] = %.12f  (clamped from %.12f)\n", g, f, f_raw);
                } else {
                    outfile->Printf("    m[%d] = %.12f\n", g, f);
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

    if (reks_debug_ >= 1 && active_space_) {
        const int n_mfon = active_space_->n_m_geminals();
        if (n_mfon > 0) {
            outfile->Printf("  [READ_DBG] REKS::guess() post-restore m-FON:");
            for (int g = 0; g < n_mfon; ++g) {
                outfile->Printf(" m%d=%.15f", g, active_space_->m_geminal(g).fon_p);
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
        const int nso = Ca_->rowspi()[0];
        const int nmo = Ca_->colspi()[0];
        double** Cp = Ca_->pointer(0);
        double** Sp = S_->pointer(0);
        double max_diag_err = 0.0, max_offdiag = 0.0;
        for (int i = 0; i < nmo; ++i) {
            for (int j = 0; j < nmo; ++j) {
                double s = 0.0;
                for (int mu = 0; mu < nso; ++mu)
                    for (int nu = 0; nu < nso; ++nu)
                        s += Cp[mu][i] * Sp[mu][nu] * Cp[nu][j];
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
    print_ipr_final_diagnostic();

    // Persist n/m-FON and active-space metadata for READ-guess restart.
    if (active_space_) {
        const int n_fon = active_space_->n_n_geminals();
        auto fon_mat = std::make_shared<Matrix>("REKS FON", 1, n_fon);
        auto fon_meta = std::make_shared<Matrix>("REKS FON META", 3, n_fon);
        for (int k = 0; k < n_fon; ++k) {
            const auto& gem = active_space_->n_geminal(k);
            fon_mat->set(0, k, gem.fon_p);
            fon_meta->set(0, 0, k, static_cast<double>(gem.scheme));
            fon_meta->set(0, 1, k, static_cast<double>(gem.orbitals[0]));
            fon_meta->set(0, 2, k, static_cast<double>(gem.orbitals[1]));
        }
        set_array_variable("REKS FON", fon_mat);
        set_array_variable("REKS FON META", fon_meta);

        const int n_mfon = active_space_->n_m_geminals();
        if (n_mfon > 0) {
            auto m_fon_mat = std::make_shared<Matrix>("REKS M_FON", 1, n_mfon);
            auto m_fon_meta = std::make_shared<Matrix>("REKS M_FON META", 3, n_mfon);
            for (int g = 0; g < n_mfon; ++g) {
                const auto& gem = active_space_->m_geminal(g);
                m_fon_mat->set(0, g, gem.fon_p);
                m_fon_meta->set(0, 0, g, static_cast<double>(gem.scheme));
                m_fon_meta->set(0, 1, g, static_cast<double>(gem.orbitals[0]));
                m_fon_meta->set(0, 2, g, static_cast<double>(gem.orbitals[1]));
            }
            set_array_variable("REKS M_FON", m_fon_mat);
            set_array_variable("REKS M_FON META", m_fon_meta);
        }
        set_scalar_variable("REKS N ACTIVE ELECTRONS",
                            static_cast<double>(active_space_->n_electrons()));
        set_scalar_variable("REKS N ACTIVE ORBITALS",
                            static_cast<double>(active_space_->n_orbitals()));
        set_scalar_variable("REKS SCHEME",
                            static_cast<double>(active_space_->scheme()));
        set_scalar_variable("REKS G",
                            static_cast<double>(studio_.data->n_orbitals_per_geminal));
        set_scalar_variable("REKS W_PPS", active_space_->w_pps());
        if (!active_space_->sa_weights().empty()) {
            const auto& saw = active_space_->sa_weights();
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

    si_results_.clear();

    if (!si_modules_.empty()) {
        auto sa_module = std::move(active_space_);

        {
            const int N = static_cast<int>(si_modules_.size());
            auto list = std::make_shared<Matrix>("SSR SI LIST", 1, N);
            for (int i = 0; i < N; ++i) {
                list->set(0, 0, i, static_cast<double>(si_module_ids_[i]));
            }
            set_array_variable("SSR SI LIST", list);
        }

        bool mo_consistency_printed = false;
        for (size_t i = 0; i < si_modules_.size(); ++i) {
            si_modules_[i]->import_sa_state(*sa_module);
            si_modules_[i]->set_hf_exchange_fraction(functional_->x_alpha());

            active_space_ = std::move(si_modules_[i]);
            si_computed_ = false;

            current_si_idx_ = static_cast<int>(i);
            compute_si();
            SIProperties props = compute_state_properties();

            if (!E_micro_.empty() &&
                std::abs(E_micro_[0]) >= reks::constants::ENERGY_THRESHOLD) {
                if (reks_debug_ >= 2 && !mo_consistency_printed) {
                    print_mo_consistency();
                    mo_consistency_printed = true;
                }
                if (reks_debug_ >= 2) print_f_reks_mo_debug();

                print_state_properties_header(si_module_ids_[i]);

                active_space_->print_microstate_energies(E_micro_);
                print_fon_table();

                // Lagrangian + pair-pair ERI table; pair_eris built once per K
                // because active_eri depends on the current SI module's pair set.
                reks::ActiveEriTiles pair_eris_for_print;
                const int n_act_for_print = static_cast<int>(active_mo_indices_.size());
                if (n_act_for_print >= 2) {
                    std::vector<std::pair<int,int>> full_pairs;
                    full_pairs.reserve(static_cast<size_t>(n_act_for_print) * (n_act_for_print - 1) / 2);
                    for (int p = 0; p < n_act_for_print; ++p)
                        for (int q = p + 1; q < n_act_for_print; ++q) full_pairs.emplace_back(p, q);
                    pair_eris_for_print = compute_active_mo_eri(active_mo_indices_, full_pairs);
                }
                active_space_->print_lagrangian_eri_table(pair_eris_for_print);

                print_si_hamiltonian_overlap();
                active_space_->print_adiabatic_energies(si_result_);
                active_space_->print_excitation_energies(si_result_);

                print_state_dipoles(props, si_module_ids_[i]);
            }

            register_si_wfn_variables(si_module_ids_[i], si_result_, props,
                                      /*primary_alias=*/ i == 0);

            auto nos = compute_state_natural();
            print_state_natural(nos, si_module_ids_[i]);
            register_natural_wfn_variables(si_module_ids_[i], nos,
                                           /*primary_alias=*/ i == 0);

            si_results_.push_back(si_result_);
            si_modules_[i] = std::move(active_space_);
        }
        current_si_idx_ = -1;

        active_space_ = std::move(si_modules_[0]);
        si_result_ = si_results_[0];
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
    int n_active = active_space_->n_orbitals();
    int n_sa_micro = n_sa_microstates();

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

    // SA microstates only; SI microstates have C_L=0.
    for (int L = 0; L < n_sa_micro; ++L) {
        double C_L = C_micro_[L];

        if (std::abs(C_L) < 1e-14) continue;

        double** Fa = F_MO_alpha_sa_[L]->pointer(0);
        double** Fb = F_MO_beta_sa_[L]->pointer(0);

        // Core rows: n_alpha = n_beta = 1.
        for (int i = 0; i < Ncore_; ++i) {
            for (int q = 0; q < nmo; ++q) {
                Fgp[i][q] += C_L * (Fa[i][q] + Fb[i][q]);
            }
        }

        // Active rows: occupations depend on microstate L.
        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];
            int n_alpha = active_space_->alpha_occ(L, a_idx);
            int n_beta = active_space_->beta_occ(L, a_idx);

            for (int q = 0; q < nmo; ++q) {
                Fgp[a][q] += C_L * (n_alpha * Fa[a][q] + n_beta * Fb[a][q]);
            }
        }

        // Virtual rows: n_alpha = n_beta = 0, no contribution.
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
    if (!active_space_ || Ncore_ < 0) {
        HF::print_orbitals();
        return;
    }

    const int h = 0;
    const int nmo = nmopi_[h];
    const auto labels_irrep = molecule_->irrep_labels();
    const auto orb_lbl = active_space_->get_orbital_labels();
    const int n_active = static_cast<int>(active_mo_indices_.size());

    std::vector<int> mo_to_active(nmo, -1);
    for (int k = 0; k < n_active; ++k) {
        const int mo = active_mo_indices_[k];
        if (mo >= 0 && mo < nmo) mo_to_active[mo] = k;
    }

    std::vector<double> fon_of_active_pos(n_active, std::numeric_limits<double>::quiet_NaN());
    for (int g = 0; g < active_space_->n_n_geminals(); ++g) {
        const auto& gem = active_space_->n_geminal(g);
        const int p = gem.orbitals[0];
        const int q = gem.orbitals[1];
        assert(p >= 0 && p < n_active && q >= 0 && q < n_active);
        fon_of_active_pos[p] = gem.fon_p;
        fon_of_active_pos[q] = gem.fon_q;
    }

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

        const int n_pairs = active_space_->n_n_geminals();
        if (n_pairs > 1) {
            std::vector<std::pair<int, int>> pairs;
            pairs.reserve(n_pairs);
            for (int g = 0; g < n_pairs; ++g) {
                const auto& gem = active_space_->n_geminal(g);
                pairs.emplace_back(gem.orbitals[0], gem.orbitals[1]);
            }
            std::sort(pairs.begin(), pairs.end());

            std::string scheme;
            for (size_t i = 0; i < pairs.size(); ++i) {
                const int p = pairs[i].first;
                const int q = pairs[i].second;
                const std::string lbl_p = (p < static_cast<int>(orb_lbl.size())) ? orb_lbl[p]
                                                                                 : std::to_string(p);
                const std::string lbl_q = (q < static_cast<int>(orb_lbl.size())) ? orb_lbl[q]
                                                                                 : std::to_string(q);
                if (i > 0) scheme += " & ";
                scheme += "(" + lbl_p + "," + lbl_q + ")";
            }
            outfile->Printf("      Geminal Pairs Scheme: %s\n\n", scheme.c_str());
        }

        for (const auto& it : active) {
            const double e = std::get<0>(it);
            const int rk = std::get<1>(it);
            const int apos = std::get<2>(it);
            const std::string lbl = (apos < static_cast<int>(orb_lbl.size())) ? orb_lbl[apos]
                                                                              : std::to_string(apos);
            outfile->Printf("    %4d%-4s%11.6f     n_%s = %9.6f\n",
                            rk, labels_irrep[h].c_str(), e, lbl.c_str(),
                            fon_of_active_pos[apos]);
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
    int n_fon = active_space_->n_n_geminals();
    int n_sa = n_sa_microstates();

    // m-FON included only if at least one m-geminal exposes a non-empty
    // compute_m_weight_derivs() (REKS(2,2) skips it; REKS(4,4)/(6,6) include it).
    int n_mfon_effective = 0;
    {
        int n_mg_phys = active_space_->n_m_geminals();
        for (int g = 0; g < n_mg_phys; ++g) {
            if (!active_space_->compute_m_weight_derivs(g).empty()) {
                n_mfon_effective = n_mg_phys;
                break;
            }
        }
    }
    const int n_mfon = n_mfon_effective;
    const int N = n_rot + n_fon + n_mfon;

    if (reks_debug_ >= 1 && iteration_ <= 2) {
        outfile->Printf("  [READ_DBG] combined_step entry iter=%d  n_act=%d n_rot=%d n_fon=%d n_mfon=%d n_sa=%d N=%d\n",
                        iteration_, n_act, n_rot, n_fon, n_mfon, n_sa, N);
        outfile->Printf("  [READ_DBG]   trah_state_.initialized=%d trust_radius=%.6f bfgs_update_count=%d\n",
                        trah_state_.initialized ? 1 : 0, trah_state_.trust_radius, bfgs_update_count_);
        outfile->Printf("  [READ_DBG]   guess_Ca_=%s  diis_start_=%d kappa_disabled=%d gvb_diis_active=%d\n",
                        guess_Ca_ ? "SET" : "nullptr", diis_start_,
                        trah_kappa_disabled_ ? 1 : 0, gvb_diis_active_ ? 1 : 0);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        for (int L = 0; L < n_sa && L < 8; ++L)
            outfile->Printf(" E[%s]=%.6f", active_space_->microstate_label(L).c_str(), E_micro_[L]);
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        for (int L = 0; L < n_sa && L < 8; ++L)
            outfile->Printf(" C[%s]=%.6f", active_space_->microstate_label(L).c_str(), C_micro_[L]);
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int k = 0; k < n_fon; ++k) {
            const auto& g = active_space_->n_geminal(k);
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", k, g.fon_p, g.fon_q);
        }
        for (int g = 0; g < n_mfon; ++g) {
            const auto& mg = active_space_->m_geminal(g);
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", g, mg.fon_p, mg.fon_q);
        }
        outfile->Printf("\n");
    }

    // 1. TR update from PREVIOUS step's prediction. Skip when predicted
    //    decrease is negligible (DIIS dominates energy change -> bogus rho).
    if (trah_state_.initialized) {
        double E_SA_actual = 0.0;
        for (int L = 0; L < n_sa; ++L) {
            E_SA_actual += C_micro_[L] * E_micro_[L];
        }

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
        // TRAH controls orbital opt initially; Python iterate() overwrites
        // diis_start_ from options on entry, so we must set it inside the loop.
        diis_start_ = 9999;

        if (guess_Ca_ && guess_fon_ && !read_boundary_trap_) {
            // FON was restored by REKS::guess(); keep as-is.
            if (reks_debug_ >= 1) {
                outfile->Printf(
                    "  [TRAH] iter=%d CI-init SKIPPED: FON restored from READ guess, keeping",
                    iteration_);
                for (int k = 0; k < n_fon; ++k) {
                    outfile->Printf(" %.10f", active_space_->n_geminal(k).fon_p);
                }
                outfile->Printf("\n");
            }
        } else if (guess_Ca_ && guess_fon_ && read_boundary_trap_) {
            // READ boundary trap escape: prev step was zero (KKT + g_orb=0).
            // Reset FON to 1.0 so TRAH explores the full landscape.
            auto ci_fon = active_space_->initialize_fon_from_ci(E_micro_, reks_debug_, iteration_);
            for (int k = 0; k < n_fon; ++k) {
                active_space_->set_n_fon(k, 1.0);
            }
            read_boundary_trap_ = false;
            guess_fon_ = nullptr;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TRAH] iter=%d BOUNDARY TRAP ESCAPE: CI-init FON (raw):", iteration_);
                for (int k = 0; k < n_fon; ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> all set to 1.0 (reset to explore full landscape)\n");
            }
        } else {
            // Cold path: CI-init from noisy early E_micro is unreliable;
            // start FON at 1.0 (equal occupancy) and let gradients find it.
            auto ci_fon = active_space_->initialize_fon_from_ci(E_micro_, reks_debug_, iteration_);
            for (int k = 0; k < n_fon; ++k) {
                active_space_->set_n_fon(k, 1.0);
            }
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TRAH] iter=%d CI-init FON (raw):", iteration_);
                for (int k = 0; k < n_fon; ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> all set to 1.0 (cold path)\n");
            }
        }
    }

    // 2. Build generalized Fock.
    auto F_gen = build_generalized_fock();

    // 3. Joint gradient + Hessian. n_mfon=0 skips the m-FON block (REKS(2,2)).
    auto gh = reks::REKSGradientEngine::compute(F_gen, F_MO_alpha_sa_, F_MO_beta_sa_, E_micro_, C_micro_,
                                                active_space_.get(), active_mo_indices_, n_mfon);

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
    if (guess_Ca_ && guess_fon_ && active_space_ && n_rot > 0) {
        std::vector<int> pr_unit(n_act, -1), pr_role(n_act, -1);
        for (int u = 0; u < active_space_->n_units(); ++u) {
            const auto& uu = active_space_->unit(u);
            for (int r = 0; r < static_cast<int>(uu.orbitals.size()); ++r) {
                pr_unit[uu.orbitals[r]] = u;
                pr_role[uu.orbitals[r]] = r;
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
        x_current[n_rot + k] = active_space_->n_geminal(k).fon_p;
    }
    for (int g = 0; g < n_mfon; ++g) {
        x_current[n_rot + n_fon + g] = active_space_->m_geminal(g).fon_p;
    }

    // 5. Bounds: kappa in [-max_kappa, max_kappa], FON in [0, 2].
    double bnd_eps = 0.0;
    double max_kappa = 0.3;
    std::vector<double> lower(N), upper(N);
    for (int i = 0; i < n_rot; ++i) {
        lower[i] = -max_kappa;
        upper[i] = max_kappa;
    }
    for (int k = 0; k < n_fon; ++k) {
        lower[n_rot + k] = bnd_eps;
        upper[n_rot + k] = 2.0 - bnd_eps;
    }
    double m_fon_lo = (reks_m_fon_lower_ >= 0.0) ? reks_m_fon_lower_ : bnd_eps;
    for (int g = 0; g < n_mfon; ++g) {
        lower[n_rot + n_fon + g] = m_fon_lo;
        upper[n_rot + n_fon + g] = 2.0 - bnd_eps;
    }

    // 5b. Boundary stagnation detection (for ODB in 5e). Requires ALL FON
    //     pinned at boundary with gradient pointing further out.
    bool all_at_boundary = (n_fon > 0);
    bool do_odb = false;
    {
        for (int k = 0; k < n_fon && all_at_boundary; ++k) {
            int idx = n_rot + k;
            double fon = active_space_->n_geminal(k).fon_p;
            double g_fon_k = gh.g[idx];
            bool at_upper = (fon >= upper[idx] - 1e-8) && (g_fon_k < 0);
            bool at_lower = (fon <= lower[idx] + 1e-8) && (g_fon_k > 0);
            if (!at_upper && !at_lower) all_at_boundary = false;
        }
        for (int g = 0; g < n_mfon && all_at_boundary; ++g) {
            int idx = n_rot + n_fon + g;
            double mfon = active_space_->m_geminal(g).fon_p;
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

    // 5g. Simplex KKT for multi-orbital units (GVB(2,K>2)). Projects
    //     gradient/Hessian onto sum-FON-conserving hyperplane. No-op for n_dof=1.
    for (int ui = 0; ui < active_space_->n_units(); ++ui) {
        const auto& uu = active_space_->unit(ui);
        if (uu.n_dof <= 1) continue;

        double constraint_fon = uu.n_electrons;
        for (int j = 0; j < uu.n_dof; ++j) constraint_fon -= x_current[n_rot + uu.fon_offset + j];

        if (constraint_fon > 1e-8) continue;

        double g_normal = 0;
        for (int j = 0; j < uu.n_dof; ++j) g_normal += gh.g[n_rot + uu.fon_offset + j];

        if (g_normal <= 0) continue;

        double g_proj = g_normal / uu.n_dof;
        for (int j = 0; j < uu.n_dof; ++j) gh.g[n_rot + uu.fon_offset + j] -= g_proj;

        int K = uu.n_dof;
        std::vector<double> H_ones(K, 0.0);
        for (int j1 = 0; j1 < K; ++j1) {
            for (int j2 = 0; j2 < K; ++j2) {
                H_ones[j1] += gh.H[(n_rot + uu.fon_offset + j1) * N + (n_rot + uu.fon_offset + j2)];
            }
        }
        double ones_H_ones = 0;
        for (int j = 0; j < K; ++j) ones_H_ones += H_ones[j];

        for (int j1 = 0; j1 < K; ++j1) {
            int i1 = n_rot + uu.fon_offset + j1;
            for (int j2 = 0; j2 < K; ++j2) {
                int i2 = n_rot + uu.fon_offset + j2;
                gh.H[i1 * N + i2] += -H_ones[j1] / K - H_ones[j2] / K + ones_H_ones / (K * K) + 1.0 / K;
            }
        }

        if (reks_debug_ >= 1) {
            outfile->Printf(
                "  [TRAH] iter=%d KKT-simplex unit%d "
                "(constraint_fon=%.6f, g_normal=%+.6f)\n",
                iteration_, ui, constraint_fon, g_normal);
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
        for (int u = 0; u < active_space_->n_units(); ++u) {
            const auto& uu = active_space_->unit(u);
            for (int orb : uu.orbitals) mo_to_unit[orb] = u;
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
            double E_SA_current = 0.0;
            int n_sa = n_sa_microstates();
            for (int L = 0; L < n_sa; ++L) {
                E_SA_current += C_micro_[L] * E_micro_[L];
            }
            trah_state_.prev_energy = E_SA_current;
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
        double E_SA_current = 0.0;
        for (int L = 0; L < n_sa; ++L) {
            E_SA_current += C_micro_[L] * E_micro_[L];
        }
        trah_state_.prev_energy = E_SA_current;
        trah_state_.initialized = true;
    }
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
        active_space_->set_n_fon(k, new_fon);
    }

    // m-FON: same margin/clamp policy as n-FON.
    std::vector<double> mfon_pre(n_mfon), mfon_post(n_mfon);
    for (int g = 0; g < n_mfon; ++g) {
        mfon_pre[g] = x_current[n_rot + n_fon + g];
        double delta_m = step_result.step[n_rot + n_fon + g];
        double new_mfon = mfon_pre[g] + delta_m;
        new_mfon = std::max(0.0, std::min(2.0, new_mfon));
        if (new_mfon >= 2.0 - fon_bnd_margin && mfon_pre[g] < 2.0 - fon_bnd_margin) {
            new_mfon = 2.0 - fon_bnd_margin;
        }
        if (new_mfon <= fon_bnd_margin && mfon_pre[g] > fon_bnd_margin) {
            new_mfon = fon_bnd_margin;
        }
        mfon_post[g] = new_mfon;
        active_space_->set_m_fon(g, new_mfon);
    }

    // 8b. Simplex projection for multi-orbital units (no-op for GVB(2,2)).
    for (int ui = 0; ui < active_space_->n_units(); ++ui) {
        const auto& uu = active_space_->unit(ui);
        if (uu.n_dof <= 1) continue;
        double sum = 0;
        for (int j = 0; j < uu.n_dof; ++j) sum += fon_post[uu.fon_offset + j];
        if (sum > uu.n_electrons) {
            double scale = static_cast<double>(uu.n_electrons) / sum;
            for (int j = 0; j < uu.n_dof; ++j) {
                fon_post[uu.fon_offset + j] *= scale;
                active_space_->set_n_fon(uu.fon_offset + j, fon_post[uu.fon_offset + j]);
            }
        }
    }

    // weighting factors are recomputed by form_D() after form_C().

    // 9. Apply orbital rotation Ca_ <- Ca_ * exp(K) (antisymmetric K).
    if (n_rot > 0) {
        int nmo = nsopi_[0];
        auto K = std::make_shared<Matrix>("K rotation", nmo, nmo);
        K->zero();
        double** Kp = K->pointer(0);

        int idx = 0;
        double max_kappa = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double kappa_ij = step_result.step[idx];
                Kp[ai][aj] = kappa_ij;
                Kp[aj][ai] = -kappa_ij;
                if (std::abs(kappa_ij) > max_kappa) max_kappa = std::abs(kappa_ij);
                ++idx;
            }
        }

        K->expm(4, true);

        auto Ca_rotated = linalg::doublet(Ca_, K, false, false);
        Ca_->copy(Ca_rotated);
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
                const auto& uu = active_space_->unit(k);
                labels[n_rot + k] = "f(" + std::to_string(active_mo_indices_[uu.orbitals[0]]) + "," +
                                    std::to_string(active_mo_indices_[uu.orbitals[1]]) + ")";
            }
            for (int g = 0; g < n_mfon; ++g) {
                const auto& mg = active_space_->m_geminal(g);
                labels[n_rot + n_fon + g] = "m(" +
                    std::to_string(active_mo_indices_[mg.orbitals[0]]) + "," +
                    std::to_string(active_mo_indices_[mg.orbitals[1]]) + ")";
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
            const auto& uu = active_space_->unit(k);
            int p = uu.orbitals[0], q = uu.orbitals[1];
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

    localization_type_ = options_.get_str("REKS_LOCALIZATION");
    localization_done_ = false;

    si_computed_ = false;
    if (active_space_) {
        active_space_->reset_lagrangians();
    }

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
    if (lambda_ipr_ > 0.0 && localization_type_ != "NONE")
        throw PSIEXCEPTION(
            "[IPR] REKS_LOCALIZATION=BOYS is incompatible with "
            "REKS_DELOC_IPR_PENALTY>0. Set IPR penalty to 0 to force "
            "localization, or switch localization off.");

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
            "REKS: must specify active space via 'set reks [N, M, S, L, K, G, w_pps, scheme]'.\n"
            "  Positions used: 0=N (active electrons), 1=M (active orbitals),\n"
            "                  2=S (total spin), 7=scheme (method variant).\n"
            "  Positions 3..6 (L, K, G, w_pps) are legacy dead-weight; pass zeros.\n"
            "  Example: set reks [4, 4, 0, 0, 0, 0, 0, 0]\n"
            "  Use SA_REKS_CONFIGS, SI_REKS_CONFIGS, SA_REKS_WEIGHTS,\n"
            "  SA_REKS_EXTRA to shape the SA pool, SI edit_lists, weights, HS.");
    }
    if (options_["REKS"].size() != 8) {
        throw PSIEXCEPTION("REKS: array must have exactly 8 elements [N, M, S, L, K, G, w_pps, scheme], got " +
                           std::to_string(options_["REKS"].size()));
    }
    const int reks_N      = (int)options_["REKS"][0].to_double();
    const int reks_M      = (int)options_["REKS"][1].to_double();
    const int reks_S      = (int)options_["REKS"][2].to_double();
    const int reks_scheme = (int)options_["REKS"][7].to_double();
    // Positions 3..6 are dead weight: read for 8-element parse compatibility,
    // then discarded. Values are irrelevant.
    (void)options_["REKS"][3].to_double();  // legacy L
    (void)options_["REKS"][4].to_double();  // legacy K
    (void)options_["REKS"][5].to_double();  // legacy G
    (void)options_["REKS"][6].to_double();  // legacy w_pps

    if (reks_S + 1 != multiplicity_) {
        throw PSIEXCEPTION("REKS: molecule multiplicity (" + std::to_string(multiplicity_) + ") must match 2S+1 (" +
                           std::to_string(reks_S + 1) + ") from REKS parameter 2S=" + std::to_string(reks_S));
    }

    Ncore_ = (nelectron_ - reks_N) / 2;

    if (!reks::arch::variant_supported(reks_N, reks_M, reks_scheme, reks_S)) {
        throw PSIEXCEPTION(
            "REKS: variant (N=" + std::to_string(reks_N) +
            ", M=" + std::to_string(reks_M) +
            ", scheme=" + std::to_string(reks_scheme) +
            ", spin=" + std::to_string(reks_S) + ") not registered");
    }
    studio_ = reks::arch::make_studio(reks_N, reks_M, reks_scheme, reks_S);

    // SA configurations: K-indices for SA-averaging. Default = canonical
    // semantic-filter pool (CONFIG_KINDS family!=2 && excitation==0 && scheme==0).
    std::vector<int> sa_Ks;
    if (alias_changed(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS")) {
        Data& src = read_alias(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
        const int n = (int)src.size();
        sa_Ks.reserve(n);
        for (int i = 0; i < n; ++i) sa_Ks.push_back((int)src[i].to_double());
    } else {
        sa_Ks = reks::arch::default_sa_indices(studio_);
    }
    {
        std::set<int> seen;
        for (int K : sa_Ks) {
            if (K < 0 || K >= studio_.data->n_configs) {
                throw PSIEXCEPTION(
                    "SA_REKS_CONFIGS: K=" + std::to_string(K) +
                    " out of range [0, " + std::to_string(studio_.data->n_configs) + ")");
            }
            if (!seen.insert(K).second) {
                throw PSIEXCEPTION(
                    "SA_REKS_CONFIGS: duplicate K=" + std::to_string(K));
            }
        }
    }

    // SA extras (HS overlay hook).
    std::vector<std::vector<int>> sa_extras;
    if (alias_changed(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA")) {
        Data& src = read_alias(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
        const int n = (int)src.size();
        sa_extras.reserve(n);
        for (int i = 0; i < n; ++i) {
            Data& row = src[i];
            const int m = (int)row.size();
            std::vector<int> e(m);
            for (int j = 0; j < m; ++j) e[j] = (int)row[j].to_double();
            sa_extras.push_back(std::move(e));
        }
    }
    const int hs_flag = reks::arch::validate_extras_for_hs(studio_, sa_extras);
    const bool include_hs = (hs_flag == 1);

    // SA weights (combined: configs first, then extras).
    const int n_total_sa = (int)sa_Ks.size() + (int)sa_extras.size();
    std::vector<double> sa_weights;
    if (alias_changed(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if ((int)src.size() != n_total_sa) {
            throw PSIEXCEPTION(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_total_sa) +
                " values (SA_REKS_CONFIGS=" + std::to_string(sa_Ks.size()) +
                ", SA_REKS_EXTRA=" + std::to_string(sa_extras.size()) +
                "), got " + std::to_string(src.size()));
        }
        sa_weights.reserve(n_total_sa);
        for (int i = 0; i < n_total_sa; ++i) sa_weights.push_back(src[i].to_double());
        double sum = 0.0;
        for (int i = 0; i < n_total_sa; ++i) {
            if (sa_weights[i] < 0.0) {
                throw PSIEXCEPTION(
                    "SA_REKS_WEIGHTS[" + std::to_string(i) +
                    "] = " + std::to_string(sa_weights[i]) + " < 0 (must be non-negative)");
            }
            sum += sa_weights[i];
        }
        if (std::abs(sum - 1.0) > 1.0e-8) {
            throw PSIEXCEPTION(
                "SA_REKS_WEIGHTS: sum = " + std::to_string(sum) +
                " differs from 1.0 by more than 1e-8");
        }
    } else {
        sa_weights = reks::arch::uniform_weights(n_total_sa);
    }

    // SI edit_lists: list-of-lists of K-indices. Empty inner lists silently dropped.
    std::vector<std::vector<int>> si_lists_raw;
    if (alias_changed(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS")) {
        Data& src = read_alias(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
        const int n = (int)src.size();
        si_lists_raw.reserve(n);
        for (int i = 0; i < n; ++i) {
            Data& row = src[i];
            const int m = (int)row.size();
            std::vector<int> sl(m);
            for (int j = 0; j < m; ++j) sl[j] = (int)row[j].to_double();
            si_lists_raw.push_back(std::move(sl));
        }
    } else {
        si_lists_raw = reks::arch::default_si_indices(studio_);
    }
    std::vector<std::vector<int>> si_lists;
    si_lists.reserve(si_lists_raw.size());
    for (auto& sl : si_lists_raw) {
        if (sl.empty()) continue;
        std::set<int> seen;
        for (int K : sl) {
            if (K < 0 || K >= studio_.data->n_configs) {
                throw PSIEXCEPTION(
                    "SI_REKS_CONFIGS: K=" + std::to_string(K) +
                    " out of range [0, " + std::to_string(studio_.data->n_configs) + ")");
            }
            if (!seen.insert(K).second) {
                throw PSIEXCEPTION(
                    "SI_REKS_CONFIGS: duplicate K=" + std::to_string(K) +
                    " in one edit_list");
            }
        }
        si_lists.push_back(std::move(sl));
    }

    // Legacy storage backing (active_space_ sized from canonical defaults).
    const int L_legacy = (int)reks::arch::default_sa_indices(studio_).size();
    const double w_pps_legacy = sa_weights.empty()
                                    ? (L_legacy > 0 ? 1.0 / L_legacy : 1.0)
                                    : sa_weights[0];
    active_space_ = reks::REKSActiveSpace::create_sa(
        reks_N, reks_M, reks_S, L_legacy,
        w_pps_legacy, reks_scheme, include_hs);
    active_space_->set_hf_exchange_fraction(functional_->x_alpha());

    // Apply explicit weights to legacy backing only when the user-supplied
    // shape matches legacy's canonical (n_sa_configs + has_hs) slot count.
    // Off-canonical pools route through cassette directly; legacy keeps its
    // canonical w_pps-derived weights for storage purposes (asymmetry closes
    // when R6 storage cleanup lands).
    const int n_sa_total_legacy =
        active_space_->n_sa_configs() + (active_space_->has_hs() ? 1 : 0);
    if ((int)sa_weights.size() == n_sa_total_legacy) {
        active_space_->set_sa_weights(sa_weights);
    }

    // SI modules backing — one per non-empty edit_list, full-canonical shape.
    const int G_legacy = studio_.data->n_orbitals_per_geminal;
    si_modules_.clear();
    si_module_ids_.clear();
    for (const auto& sl : si_lists) {
        si_modules_.push_back(reks::REKSActiveSpace::create(
            reks_N, reks_M, reks_S, L_legacy,
            studio_.data->n_configs, G_legacy,
            w_pps_legacy, reks_scheme, include_hs));
        si_modules_.back()->set_hf_exchange_fraction(functional_->x_alpha());
        if ((int)sa_weights.size() == n_sa_total_legacy) {
            si_modules_.back()->set_sa_weights(sa_weights);
        }
        si_module_ids_.push_back((int)sl.size());
    }

    // S!=0: override nalphapi/nbetapi so all active MOs appear occupied in
    // the DIIS proxy density (HF would give asymmetric a/b counts).
    if (reks_S > 0) {
        int n_occ_proxy = Ncore_ + active_space_->n_orbitals();
        for (int h = 0; h < nirrep_; ++h) {
            nalphapi_[h] = (h == 0) ? n_occ_proxy : 0;
            nbetapi_[h] = nalphapi_[h];
        }
    }

    if (!reks_initial_m_fons_.empty()) {
        int expected_m = active_space_->n_m_geminals();
        if (static_cast<int>(reks_initial_m_fons_.size()) != expected_m) {
            throw PSIEXCEPTION("REKS_INITIAL_M_FON: expected " + std::to_string(expected_m) +
                               " values (n_m_geminals), got " +
                               std::to_string(reks_initial_m_fons_.size()));
        }
        active_space_->set_m_fon_vector(reks_initial_m_fons_);
        outfile->Printf("  REKS: seeded m-FON from REKS_INITIAL_M_FON =");
        for (double v : reks_initial_m_fons_) outfile->Printf(" %.6f", v);
        outfile->Printf("\n");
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

    active_mo_indices_ = active_space_->get_active_mo_indices(Ncore_);

    int n_micro = n_microstates();
    E_micro_.assign(n_micro, 0.0);
    C_micro_.assign(n_micro, 0.0);

    // Studio dispatch wiring. Variant support already gated above
    // (variant_supported -> make_studio) before the SA/SI option reads.
    reks::arch::allocate_reel(reel_, studio_, nsopi_, nso_);
    edit_lists_.clear();

    // Program cassette: SA K-indices from SA_REKS_CONFIGS, with the first
    // sa_Ks.size() weights from sa_weights (extras live in SCFExtras, not in
    // the cassette).
    std::vector<int>    program_Ks(sa_Ks);
    std::vector<double> program_weights(
        sa_weights.begin(),
        sa_weights.begin() + sa_Ks.size());
    program_ = reks::arch::make_cassette(studio_, std::move(program_Ks),
                                          std::move(program_weights));

    // SI cassettes: one per non-empty edit_list.
    edit_lists_.reserve(si_lists.size());
    for (const auto& sl : si_lists) {
        std::vector<int> sl_copy(sl);
        edit_lists_.push_back(
            reks::arch::make_cassette(studio_, std::move(sl_copy), {}));
    }

    // SCFExtras: HS overlay state for Director / weight consumers.
    // Per architecture (_VIEW_of-reks-final.md §4.1) HS is Theater-local and
    // never enters a cassette K; it is merged additively into C_L and E_SA.
    // hs_weight comes from sa_weights at the slot following SA configs (the
    // single extra in this release is canonical HS).
    scf_extras_                 = reks::arch::SCFExtras{};
    scf_extras_.hs_active       = include_hs;
    scf_extras_.hs_weight       = include_hs ? sa_weights[sa_Ks.size()] : 0.0;
    scf_extras_.hs_microstate_L =
        include_hs ? active_space_->n_sa_microstates() - 1 : -1;

    studio_active_ = true;
    if (reks_debug_ >= 1) {
        outfile->Printf("  [REKS_INIT] N=%d M=%d S=%d scheme=%d | "
                        "sa_Ks.size=%zu si_edit_lists=%zu HS=%s G=%d\n",
                        reks_N, reks_M, reks_S, reks_scheme,
                        sa_Ks.size(), edit_lists_.size(),
                        include_hs ? "on" : "off", G_legacy);
    }

    allocate_reks_matrices();
    if (reks_debug_ >= 1) print_memory_footprint("after allocate_reks_matrices");

    if (functional_->needs_xc()) {
        Vb_ = SharedMatrix(factory_->create_matrix("V beta"));
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ==> REKS(%d,%d) Initialization <==\n\n",
                        active_space_->n_electrons(), active_space_->n_orbitals());

        outfile->Printf("    Method\n");
        outfile->Printf("    ------\n");
        outfile->Printf("      REKS(%d,%d) Spin=%d, %zu SI edit_list(s), GVB(2,%d)\n",
                        reks_N, reks_M, reks_S, edit_lists_.size(), G_legacy);
        outfile->Printf("      Active space:        %d electrons in %d orbitals\n",
                        active_space_->n_electrons(), active_space_->n_orbitals());
        outfile->Printf("      GVB units:           %d\n", active_space_->n_units());
        outfile->Printf("      Microstates:         %d\n", n_micro);
        outfile->Printf("      Base densities:      %d\n", active_space_->n_base_densities());
        outfile->Printf("      Core orbitals:       %d\n", Ncore_);
        outfile->Printf("      Active MO indices:   ");
        for (int idx : active_mo_indices_) {
            outfile->Printf("%d ", idx);
        }
        outfile->Printf("\n");

        outfile->Printf("\n    Initial State\n");
        outfile->Printf("    -------------\n");
        outfile->Printf("      Initial FONs:       ");
        for (int u = 0; u < active_space_->n_units(); ++u) {
            const auto& uu = active_space_->unit(u);
            if (uu.is_somo()) {
                outfile->Printf("  unit %d: SOMO (1.0)", u);
                continue;
            }
            double f0 = active_space_->n_geminal(uu.fon_offset).fon_p;
            outfile->Printf("  unit %d: (%.6f, %.6f)", u, f0, uu.n_electrons - f0);
        }
        outfile->Printf("\n");
        outfile->Printf("      SA weight w_PPS:     %.4f\n", active_space_->sa_config_weight(0));
        outfile->Printf("      Scheme:              %d\n", active_space_->scheme());
        outfile->Printf("      Interpolation delta: %.4f\n", reks::DELTA);
        if (use_gvb_diis_ && !use_trah_) {
            outfile->Printf("      FON solver:          GVB-DIIS (no TRAH warmup)\n");
        } else if (use_gvb_diis_) {
            outfile->Printf("      FON solver:          TRAH warmup + GVB-DIIS\n");
        } else {
            outfile->Printf("      FON solver:          TRAH (combined orbital+FON)\n");
        }
        if (reks_debug_ > 0) {
            outfile->Printf("      Debug level:         %d\n", reks_debug_);
        }
        outfile->Printf("      f_interp sanity:     f(0)=%.4f f(0.25)=%.4f f(0.5)=%.4f f(1)=%.4f\n",
                        reks::f_interp(0.0), reks::f_interp(0.25), reks::f_interp(0.5), reks::f_interp(1.0));
        outfile->Printf("\n");
    }

}

void REKS::allocate_reks_matrices() {
    int nso = nsopi_[0];
    int n_sa = n_sa_microstates();
    int n_base = active_space_->n_base_densities();
    int n_active = active_space_->n_orbitals();

    if (studio_active_) {
        // Studio path: alias the legacy SharedMatrix containers to reel
        // storage. allocate_reel already created reel_.base_densities (sized
        // 2^n_active), reel_.F_MO_alpha/.F_MO_beta (sized n_microstates),
        // reel_.F_alpha_AO_buffer, reel_.F_beta_AO_buffer, reel_.F_reks,
        // reel_.J_work, reel_.Temp_work with the proper shapes. Aliasing is
        // shared_ptr-cheap and lets director helpers write through reel.*
        // while downstream readers (assemble_K_pattern, compute_si,
        // compute_sa_energies) see the writes via the legacy member name.
        if (static_cast<int>(reel_.base_densities.size()) != n_base) {
            throw PSIEXCEPTION(
                "REKS Studio aliasing: reel_.base_densities size " +
                std::to_string(reel_.base_densities.size()) +
                " != legacy n_base " + std::to_string(n_base));
        }
        // Studio reel sizes F_MO_alpha to studio.data->n_microstates (total
        // microstates of the variant, including SI rows for REKS44/66). Legacy
        // backing's n_sa_microstates is the SA-only count. Aliasing is valid
        // because downstream readers index by L < n_sa_microstates for SA work
        // and L in [si_base_, n_microstates) for SI rows. Require studio to
        // hold at least as many slots as legacy SA needs.
        if (static_cast<int>(reel_.F_MO_alpha.size()) < n_sa) {
            throw PSIEXCEPTION(
                "REKS Studio aliasing: reel_.F_MO_alpha size " +
                std::to_string(reel_.F_MO_alpha.size()) +
                " < legacy n_sa_microstates " + std::to_string(n_sa));
        }
        base_densities_    = reel_.base_densities;
        F_MO_alpha_sa_     = reel_.F_MO_alpha;
        F_MO_beta_sa_      = reel_.F_MO_beta;
        F_alpha_AO_buffer_ = reel_.F_alpha_AO_buffer;
        F_beta_AO_buffer_  = reel_.F_beta_AO_buffer;
        F_reks_            = reel_.F_reks;
        J_work_            = reel_.J_work;
        Temp_work_         = reel_.Temp_work;
    } else {
        base_densities_.resize(n_base);
        for (int p = 0; p < n_base; ++p) {
            std::string name = "D_base_" + std::to_string(p);
            base_densities_[p] = std::make_shared<Matrix>(name, nsopi_, nsopi_);
        }

        F_alpha_AO_buffer_ = std::make_shared<Matrix>("F_alpha_AO_buffer", nsopi_, nsopi_);
        F_beta_AO_buffer_  = std::make_shared<Matrix>("F_beta_AO_buffer",  nsopi_, nsopi_);

        F_reks_ = std::make_shared<Matrix>("F_REKS (coupling)", nsopi_, nsopi_);

        J_work_ = std::make_shared<Matrix>("J_work", nsopi_, nsopi_);

        Temp_work_ = std::make_shared<Matrix>("Temp_work", nso, nso);
        F_MO_alpha_sa_.resize(n_sa);
        F_MO_beta_sa_.resize(n_sa);

        for (int L = 0; L < n_sa; ++L) {
            std::string suffix = " L=" + std::to_string(L);
            F_MO_alpha_sa_[L] = std::make_shared<Matrix>("F_alpha_MO" + suffix, nso, nso);
            F_MO_beta_sa_[L] = std::make_shared<Matrix>("F_beta_MO" + suffix, nso, nso);
        }
    }

    // Vector<double> per-L caches: separate from reel (vector aliasing isn't
    // possible). Sized to n_sa (legacy SA count, possibly +HS slot for
    // (4,4)+/(6,6); reel.E_F*_per_L is sized to studio n_microstates which may
    // omit the HS slot). Dispatch wrappers copy reel.E_F*_per_L into these
    // legacy vectors after director runs.
    E_Fa_per_L_.assign(n_sa, 0.0);
    E_Fb_per_L_.assign(n_sa, 0.0);
    tr_D_Vxc_a_per_L_.assign(n_sa, 0.0);
    tr_D_Vxc_b_per_L_.assign(n_sa, 0.0);
    E_xc_sa_.assign(n_sa, 0.0);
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
    const int n_micro = n_microstates();
    const int n_active = active_space_ ? active_space_->n_orbitals() : 0;
    const int n_base = active_space_ ? active_space_->n_base_densities() : 0;

    const std::size_t e_F_AO_a = mat_elems(F_alpha_AO_buffer_);
    const std::size_t e_F_AO_b = mat_elems(F_beta_AO_buffer_);
    const std::size_t e_F_MO_a = vec_elems(F_MO_alpha_sa_);
    const std::size_t e_F_MO_b = vec_elems(F_MO_beta_sa_);
    const std::size_t e_Vxc_a  = vec_elems(V_xc_alpha_sa_);
    const std::size_t e_Vxc_b  = vec_elems(V_xc_beta_sa_);
    const std::size_t e_Dbase  = vec_elems(base_densities_);
    const std::size_t e_J_act  = vec_elems(J_act_);
    const std::size_t e_K_act  = vec_elems(K_act_);
    const std::size_t e_wK_act = vec_elems(wK_act_);
    const std::size_t e_J_core = mat_elems(J_core_);
    const std::size_t e_K_core = mat_elems(K_core_);
    const std::size_t e_wK_core= mat_elems(wK_core_);
    const std::size_t e_Freks  = mat_elems(F_reks_);
    const std::size_t e_Jwork  = mat_elems(J_work_);
    const std::size_t e_Twork  = mat_elems(Temp_work_);
    const std::size_t e_Ca     = mat_elems(Ca_);
    const std::size_t e_Cb     = mat_elems(Cb_);
    const std::size_t e_Da     = mat_elems(Da_);
    const std::size_t e_Db     = mat_elems(Db_);
    const std::size_t e_H      = mat_elems(H_);
    const std::size_t e_S      = mat_elems(S_);

    const std::size_t e_total =
        e_F_AO_a + e_F_AO_b + e_F_MO_a + e_F_MO_b +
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

    row_mat("F_alpha_AO_buffer_",  F_alpha_AO_buffer_, e_F_AO_a);
    row_mat("F_beta_AO_buffer_",   F_beta_AO_buffer_,  e_F_AO_b);
    row_vec("F_MO_alpha_sa_ (MO)", F_MO_alpha_sa_, e_F_MO_a);
    row_vec("F_MO_beta_sa_  (MO)", F_MO_beta_sa_,  e_F_MO_b);
    row_vec("V_xc_alpha_sa_",      V_xc_alpha_sa_, e_Vxc_a);
    row_vec("V_xc_beta_sa_",       V_xc_beta_sa_,  e_Vxc_b);
    row_vec("base_densities_",    base_densities_, e_Dbase);
    row_vec("J_act_",              J_act_,  e_J_act);
    row_vec("K_act_",              K_act_,  e_K_act);
    row_vec("wK_act_",             wK_act_, e_wK_act);
    row_mat("J_core_",             J_core_,  e_J_core);
    row_mat("K_core_",             K_core_,  e_K_core);
    row_mat("wK_core_",            wK_core_, e_wK_core);
    row_mat("F_reks_",             F_reks_,  e_Freks);
    row_mat("J_work_",             J_work_,  e_Jwork);
    row_mat("Temp_work_",          Temp_work_, e_Twork);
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
    ScopedStage _ss_bbd(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "build_base_densities");
    // Pattern bitmask: bit i set = active orbital i occupied.

    if (iteration_ == 1 && reks_debug_ >= 2) {
        outfile->Printf("\n  === GUESS C Matrix (Psi4) ===\n");
        outfile->Printf("  First 5 orbitals, first 5 basis functions:\n");
        double** Cp = Ca_->pointer(0);
        int nprint = std::min(5, nsopi_[0]);
        int nmo_print = std::min(5, nsopi_[0]);
        for (int mu = 0; mu < nprint; ++mu) {
            outfile->Printf("  mu=%d:", mu);
            for (int i = 0; i < nmo_print; ++i) {
                outfile->Printf(" %12.8f", Cp[mu][i]);
            }
            outfile->Printf("\n");
        }
        outfile->Printf("  ======================================\n");
    }

    int nso = nsopi_[0];
    int nmo = Ca_->colspi()[0];
    double** Cp = Ca_->pointer(0);
    int n_active = active_space_->n_orbitals();
    int n_base = active_space_->n_base_densities();

    // Pattern 0 = core only.
    base_densities_[0]->zero();
    if (Ncore_ > 0) {
        double** Dp = base_densities_[0]->pointer(0);
        C_DGEMM('N', 'T', nso, nso, Ncore_, 1.0, Cp[0], nmo, Cp[0], nmo, 0.0, Dp[0], nso);
    }

    for (int p = 1; p < n_base; ++p) {
        base_densities_[p]->copy(base_densities_[0]);
        double** Dp = base_densities_[p]->pointer(0);

        for (int i = 0; i < n_active; ++i) {
            if (p & (1 << i)) {
                int mo_idx = active_mo_indices_[i];
                C_DGER(nso, nso, 1.0, &Cp[0][mo_idx], nmo, &Cp[0][mo_idx], nmo, Dp[0], nso);
            }
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Base Densities (Generalized) ===\n");
        for (int p = 0; p < n_base; ++p) {
            int n_occ = Ncore_ + __builtin_popcount(p);
            outfile->Printf("  Pattern %d (n_occ=%d): tr(D*S) = %8.4f\n", p, n_occ, base_densities_[p]->vector_dot(S_));
        }
    }
    timer_off("REKS: build_base_densities");
}

namespace {
constexpr double kStudioBaseDensityTol = 1e-12;
}

void REKS::dispatch_build_base_densities() {
    if (!studio_active_) {
        build_base_densities();
        return;
    }

    // Studio path: director writes through reel_.base_densities, which is
    // aliased to legacy base_densities_ in allocate_reks_matrices.
    timer_on("REKS: build_base_densities");
    ScopedStage _ss(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr,
                    "build_base_densities");
    reks::director::build_base_densities(studio_, reel_, Ncore_,
                                         active_mo_indices_, Ca_);
    timer_off("REKS: build_base_densities");

#ifdef REKS_STUDIO_SELFCHECK
    // Snapshot studio output (clone to independent matrices).
    const size_t n_base = reel_.base_densities.size();
    std::vector<SharedMatrix> studio_snap(n_base);
    for (size_t p = 0; p < n_base; ++p) {
        studio_snap[p] = reel_.base_densities[p]->clone();
    }
    // Re-run legacy on top; writes propagate via aliased base_densities_.
    build_base_densities();
    // Compare studio snapshot against current (legacy) state.
    for (size_t p = 0; p < n_base; ++p) {
        const int rows = base_densities_[p]->rowspi()[0];
        const int cols = base_densities_[p]->colspi()[0];
        double** S_p = studio_snap[p]->pointer(0);
        double** L_p = base_densities_[p]->pointer(0);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                const double diff = std::fabs(S_p[i][j] - L_p[i][j]);
                if (diff > kStudioBaseDensityTol) {
                    throw PSIEXCEPTION(
                        "REKS Studio selfcheck: base_density mismatch at p=" +
                        std::to_string(p) + " (" + std::to_string(i) + "," +
                        std::to_string(j) + ") studio=" +
                        std::to_string(S_p[i][j]) + " legacy=" +
                        std::to_string(L_p[i][j]) + " diff=" +
                        std::to_string(diff));
                }
            }
        }
    }
#endif
}

void REKS::sync_fons_to_reel() {
    if (!studio_active_) return;
    const int n_n = studio_.data->n_n_geminals;
    const int n_m = studio_.data->n_m_geminals;
    for (int g = 0; g < n_n; ++g) {
        const auto& gem = active_space_->n_geminal(g);
        reel_.fon_state.n_fons[g] = {gem.fon_p, gem.fon_q};
    }
    for (int g = 0; g < n_m; ++g) {
        const auto& gem = active_space_->m_geminal(g);
        reel_.fon_state.m_fons[g] = {gem.fon_p, gem.fon_q};
    }
}

int REKS::dispatch_base_idx(int L, bool alpha) const {
    if (!studio_active_) {
        return alpha ? active_space_->get_alpha_base_idx(L)
                     : active_space_->get_beta_base_idx(L);
    }
    const auto& micro = studio_.data->microstates[L];
    const int n_orb = studio_.data->n_active_orbitals;
    int idx = 0;
    for (int i = 0; i < n_orb; ++i) {
        idx += (alpha ? micro.alpha[i] : micro.beta[i]) << i;
    }
    return idx;
}

namespace {
constexpr double kStudioWeightTol = 1e-12;
constexpr double kStudioGradTol   = 1e-10;
}

std::vector<double> REKS::dispatch_target_gradient(const std::vector<double>& E_micro) {
    if (!studio_active_) return active_space_->compute_target_gradient(E_micro);
    sync_fons_to_reel();
    std::vector<double> g;
    reks::director::compute_n_target_gradient(studio_, reel_, program_, E_micro, g);
#ifdef REKS_STUDIO_SELFCHECK
    if (legacy_compute_comparable()) {
        auto g_legacy = active_space_->compute_target_gradient(E_micro);
        if (g_legacy.size() != g.size()) {
            throw PSIEXCEPTION("REKS Studio selfcheck: target_gradient size mismatch");
        }
        for (size_t p = 0; p < g.size(); ++p) {
            const double diff = std::fabs(g[p] - g_legacy[p]);
            if (diff > kStudioGradTol) {
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: target_gradient mismatch at p=" +
                    std::to_string(p) + " studio=" + std::to_string(g[p]) +
                    " legacy=" + std::to_string(g_legacy[p]) +
                    " diff=" + std::to_string(diff));
            }
        }
    }
#endif
    return g;
}

std::vector<double> REKS::dispatch_target_hessian(const std::vector<double>& E_micro) {
    if (!studio_active_) return active_space_->compute_target_hessian(E_micro);
    sync_fons_to_reel();
    std::vector<double> H;
    reks::director::compute_n_target_hessian(studio_, reel_, program_, E_micro, H);
#ifdef REKS_STUDIO_SELFCHECK
    if (legacy_compute_comparable()) {
        auto H_legacy = active_space_->compute_target_hessian(E_micro);
        if (H_legacy.size() != H.size()) {
            throw PSIEXCEPTION("REKS Studio selfcheck: target_hessian size mismatch");
        }
        for (size_t i = 0; i < H.size(); ++i) {
            const double diff = std::fabs(H[i] - H_legacy[i]);
            if (diff > kStudioGradTol) {
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: target_hessian mismatch at flat-index " +
                    std::to_string(i) + " studio=" + std::to_string(H[i]) +
                    " legacy=" + std::to_string(H_legacy[i]) +
                    " diff=" + std::to_string(diff));
            }
        }
    }
#endif
    return H;
}

namespace {
constexpr double kStudioSIHamiltonianTol = 1e-10;
constexpr double kStudioSIOverlapTol     = 1e-12;
constexpr double kStudioSIEnergyTol      = 1e-8;
constexpr double kStudioFreksTol         = 1e-12;
constexpr double kStudioLagrangianTol    = 1e-10;
constexpr double kStudioESATol           = 1e-10;
}

reks::REKSActiveSpace::SIResult REKS::dispatch_compute_SI_energies(
    int el_idx,
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const reks::ActiveEriTiles& active_eri) {
    if (!studio_active_) {
        return active_space_->compute_SI_energies(
            E_micro, F_alpha_MO, F_beta_MO, lagrangians,
            active_mo_indices, active_eri);
    }
    if (el_idx < 0 || el_idx >= static_cast<int>(edit_lists_.size())) {
        throw PSIEXCEPTION(
            "REKS Studio dispatch_compute_SI_energies: el_idx out of range (" +
            std::to_string(el_idx) + " vs " +
            std::to_string(edit_lists_.size()) + ")");
    }

    sync_fons_to_reel();
    std::vector<double> H_studio;
    std::vector<double> S_studio;
    int n_studio = 0;
    reks::editor::compute_SI_hamiltonian(studio_, reel_, edit_lists_[el_idx],
                                         E_micro,
                                         F_alpha_MO, F_beta_MO,
                                         lagrangians,
                                         active_mo_indices, active_eri,
                                         functional_->x_alpha(),
                                         H_studio, n_studio);
    reks::editor::compute_SI_overlap(studio_, reel_, S_studio, n_studio);

#ifdef REKS_STUDIO_SELFCHECK
    if (legacy_compute_comparable()) {
        auto sir_legacy = active_space_->compute_SI_energies(
            E_micro, F_alpha_MO, F_beta_MO, lagrangians,
            active_mo_indices, active_eri);
        if (sir_legacy.n_states != n_studio) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: SI dimension mismatch (studio=" +
                std::to_string(n_studio) + " legacy=" +
                std::to_string(sir_legacy.n_states) + ")");
        }
        if (sir_legacy.hamiltonian.size() != H_studio.size()) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: SI H size mismatch");
        }
        for (size_t k = 0; k < H_studio.size(); ++k) {
            const double diff = std::fabs(H_studio[k] - sir_legacy.hamiltonian[k]);
            if (diff > kStudioSIHamiltonianTol) {
                const int i = static_cast<int>(k) / n_studio;
                const int j = static_cast<int>(k) % n_studio;
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: SI H mismatch at [" +
                    std::to_string(i) + "," + std::to_string(j) +
                    "] studio=" + std::to_string(H_studio[k]) +
                    " legacy=" + std::to_string(sir_legacy.hamiltonian[k]) +
                    " diff=" + std::to_string(diff));
            }
        }
        for (size_t k = 0; k < S_studio.size(); ++k) {
            const double diff = std::fabs(S_studio[k] - sir_legacy.overlap[k]);
            if (diff > kStudioSIOverlapTol) {
                const int i = static_cast<int>(k) / n_studio;
                const int j = static_cast<int>(k) % n_studio;
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: SI S mismatch at [" +
                    std::to_string(i) + "," + std::to_string(j) +
                    "] studio=" + std::to_string(S_studio[k]) +
                    " legacy=" + std::to_string(sir_legacy.overlap[k]) +
                    " diff=" + std::to_string(diff));
            }
        }
        // Rank-revealing solver (canonical Lowdin + null truncation, see
        // reks_math.h::generalized_diagonalize): physical eigvals are stable
        // to FP precision under O(eps) H,S perturbations, so two diagonalize
        // calls on identical-to-machine-precision inputs match to ~1e-10.
        // Null-mode states carry sentinel = mu/sigma; skip them via is_physical.
        auto sir_studio_pre = active_space_->diagonalize_hamiltonian(
            H_studio, S_studio, n_studio);
        for (int s = 0; s < n_studio; ++s) {
            if (!sir_studio_pre.is_physical(s) || !sir_legacy.is_physical(s)) continue;
            const double diff = std::fabs(
                sir_studio_pre.energies[s] - sir_legacy.energies[s]);
            if (diff > kStudioSIEnergyTol) {
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: SI energy mismatch at state " +
                    std::to_string(s) + " studio=" +
                    std::to_string(sir_studio_pre.energies[s]) +
                    " legacy=" + std::to_string(sir_legacy.energies[s]) +
                    " diff=" + std::to_string(diff));
            }
        }
        return sir_studio_pre;
    }
    return active_space_->diagonalize_hamiltonian(
        std::move(H_studio), std::move(S_studio), n_studio);
#else
    return active_space_->diagonalize_hamiltonian(
        std::move(H_studio), std::move(S_studio), n_studio);
#endif
}

void REKS::dispatch_assemble_F_reks_MO() {
    const int N = nsopi_[0];

    if (!studio_active_) {
        F_reks_->zero();
        active_space_->reset_lagrangians();
        const int n_sa_micro = n_sa_microstates();
        for (int L = 0; L < n_sa_micro; ++L) {
            active_space_->fock_sa_to_macro(
                L, C_micro_[L],
                F_MO_alpha_sa_[L]->pointer(0),
                F_MO_beta_sa_[L]->pointer(0),
                F_reks_->pointer(0),
                active_mo_indices_, Ncore_, N);
        }
        double** Freks = F_reks_->pointer(0);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                Freks[j][i] = Freks[i][j];
            }
        }
        return;
    }

    // Studio path: director writes to reel_.lagrangians; we then mirror to
    // active_space_->lagrangians_ for downstream consumers (compute_si Stage
    // III, REKS::get_lagrangian accessor, postscf import_sa_state).
    active_space_->reset_lagrangians();   // clears m_/n_post_scf_optimized_
    sync_fons_to_reel();
    reks::director::assemble_F_reks_MO(
        studio_, reel_, program_, scf_extras_,
        C_micro_, F_MO_alpha_sa_, F_MO_beta_sa_,
        active_mo_indices_, Ncore_, N, F_reks_);
    active_space_->set_lagrangians(reel_.lagrangians);

#ifdef REKS_STUDIO_SELFCHECK
    if (!legacy_compute_comparable()) return;
    auto F_studio = F_reks_->clone();
    auto lag_studio = reel_.lagrangians;

    F_reks_->zero();
    active_space_->reset_lagrangians();
    const int n_sa_micro = n_sa_microstates();
    for (int L = 0; L < n_sa_micro; ++L) {
        active_space_->fock_sa_to_macro(
            L, C_micro_[L],
            F_MO_alpha_sa_[L]->pointer(0),
            F_MO_beta_sa_[L]->pointer(0),
            F_reks_->pointer(0),
            active_mo_indices_, Ncore_, N);
    }
    {
        double** F_l = F_reks_->pointer(0);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                F_l[j][i] = F_l[i][j];
            }
        }
    }

    double** Fs = F_studio->pointer(0);
    double** Fl = F_reks_->pointer(0);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            const double diff = std::fabs(Fs[i][j] - Fl[i][j]);
            if (diff > kStudioFreksTol) {
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: F_reks mismatch at (" +
                    std::to_string(i) + "," + std::to_string(j) +
                    ") studio=" + std::to_string(Fs[i][j]) +
                    " legacy=" + std::to_string(Fl[i][j]) +
                    " diff=" + std::to_string(diff));
            }
        }
    }

    const auto& lag_legacy = active_space_->get_lagrangians();
    if (lag_studio.size() != lag_legacy.size()) {
        throw PSIEXCEPTION(
            "REKS Studio selfcheck: lagrangians size mismatch studio=" +
            std::to_string(lag_studio.size()) + " legacy=" +
            std::to_string(lag_legacy.size()));
    }
    for (size_t p = 0; p < lag_studio.size(); ++p) {
        const double diff = std::fabs(lag_studio[p] - lag_legacy[p]);
        if (diff > kStudioLagrangianTol) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: lagrangian mismatch at p=" +
                std::to_string(p) + " studio=" +
                std::to_string(lag_studio[p]) + " legacy=" +
                std::to_string(lag_legacy[p]) + " diff=" +
                std::to_string(diff));
        }
    }

    F_reks_->copy(F_studio);
    active_space_->set_lagrangians(lag_studio);
#endif
}

bool REKS::legacy_compute_comparable() const noexcept {
    return studio_active_ &&
           active_space_ &&
           studio_.data &&
           studio_.data->n_microstates == active_space_->n_microstates();
}

void REKS::compute_weighting_factors() {
    timer_on("REKS: compute_weighting_factors");
    ScopedStage _ss_cwf(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "compute_weighting_factors");
    if (studio_active_) {
        sync_fons_to_reel();
        reks::director::compute_weights(studio_, reel_, program_, scf_extras_, C_micro_);
#ifdef REKS_STUDIO_SELFCHECK
        if (legacy_compute_comparable()) {
            std::vector<double> C_legacy;
            active_space_->compute_weights(C_legacy);
            const int n_micro = static_cast<int>(C_micro_.size());
            if (static_cast<int>(C_legacy.size()) != n_micro) {
                throw PSIEXCEPTION("REKS Studio selfcheck: compute_weights size mismatch");
            }
            for (int L = 0; L < n_micro; ++L) {
                const double diff = std::fabs(C_micro_[L] - C_legacy[L]);
                if (diff > kStudioWeightTol) {
                    throw PSIEXCEPTION(
                        "REKS Studio selfcheck: compute_weights mismatch at L=" +
                        std::to_string(L) + " studio=" +
                        std::to_string(C_micro_[L]) + " legacy=" +
                        std::to_string(C_legacy[L]) + " diff=" +
                        std::to_string(diff));
                }
            }
        }
#endif
    } else {
        active_space_->compute_weights(C_micro_);
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Weighting Factors C_L ===\n");
        for (int u = 0; u < active_space_->n_units(); ++u) {
            const auto& uu = active_space_->unit(u);
            if (uu.is_somo()) {
                outfile->Printf("  unit %d: SOMO fon = 1.0\n", u);
                continue;
            }
            double f0 = active_space_->n_geminal(uu.fon_offset).fon_p;
            double f1 = uu.n_electrons - f0;
            outfile->Printf("  unit %d: fon_p = %.6f, fon_q = %.6f, f = %.6f\n", u, f0, f1, reks::f_interp(f0 * f1));
        }
        outfile->Printf("  SA config weights:");
        for (int K = 0; K < active_space_->n_sa_configs(); ++K) {
            outfile->Printf(" w[%d]=%.4f", K, active_space_->sa_config_weight(K));
        }
        outfile->Printf("\n");

        int n_micro = n_microstates();
        double sum = 0.0;
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf("  C_L[%d] = %12.8f\n", L, C_micro_[L]);
            sum += C_micro_[L];
        }
        outfile->Printf("  Sum C_L = %12.8f (should be ~1.0)\n", sum);
    }
    timer_off("REKS: compute_weighting_factors");
}

void REKS::assemble_J_pattern(int p, SharedMatrix out) const {
    if (Ncore_ > 0 && J_core_) {
        out->copy(J_core_);
    } else {
        out->zero();
    }
    const int n_active = static_cast<int>(J_act_.size());
    for (int i = 0; i < n_active; ++i) {
        if (p & (1 << i)) out->add(J_act_[i]);
    }
}

void REKS::assemble_K_pattern(int p, SharedMatrix out) const {
    if (Ncore_ > 0 && K_core_) {
        out->copy(K_core_);
    } else {
        out->zero();
    }
    const int n_active = static_cast<int>(K_act_.size());
    for (int i = 0; i < n_active; ++i) {
        if (p & (1 << i)) out->add(K_act_[i]);
    }
}

void REKS::assemble_wK_pattern(int p, SharedMatrix out) const {
    if (Ncore_ > 0 && wK_core_) {
        out->copy(wK_core_);
    } else {
        out->zero();
    }
    const int n_active = static_cast<int>(wK_act_.size());
    for (int i = 0; i < n_active; ++i) {
        if (p & (1 << i)) out->add(wK_act_[i]);
    }
}

void REKS::fill_C_core_active() {
    const int nso = nsopi_[0];
    const int n_active = active_space_->n_orbitals();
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

namespace {
constexpr double kStudioBuildSaJKTol      = 1e-12;
constexpr double kStudioBuildSaXCTol      = 1e-10;
constexpr double kStudioBuildSaFMOTol     = 1e-10;
constexpr double kStudioBuildSaScalarTol  = 1e-12;
}

void REKS::dispatch_build_sa_focks() {
    if (!studio_active_) {
        build_sa_focks();
        return;
    }

    timer_on("REKS: build_sa_focks");
    ScopedStage _ss(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr,
                    "build_sa_focks");

    if (!C_occ_cache_) {
        throw PSIEXCEPTION(
            "dispatch_build_sa_focks: C_occ_cache_ not populated; form_D() "
            "must run first");
    }
    fill_C_core_active();

    reks::director::build_microstate_focks_AO(
        studio_, reel_, Ncore_, active_mo_indices_, Ca_, C_occ_cache_,
        *jk_, *functional_, Da_, Va_,
        rv_potential_, uv_potential_,
        C_core_active_buffer_, nsopi_,
        V_xc_alpha_sa_, V_xc_beta_sa_, E_xc_sa_,
        J_, K_, wK_, G_,
        xc_E_rv_, vv10_E_rv_);

    // Alias JK cache: legacy J_core_/K_core_/etc. now share storage with reel.
    J_core_  = reel_.J_core;
    K_core_  = reel_.K_core;
    wK_core_ = reel_.wK_core;
    J_act_   = reel_.J_act;
    K_act_   = reel_.K_act;
    wK_act_  = reel_.wK_act;

    // Mirror tr_D_Vxc to legacy vector (separate storage; cheap copy).
    if (tr_D_Vxc_a_per_L_.size() != reel_.tr_D_Vxc_a_per_L.size()) {
        tr_D_Vxc_a_per_L_.resize(reel_.tr_D_Vxc_a_per_L.size());
        tr_D_Vxc_b_per_L_.resize(reel_.tr_D_Vxc_b_per_L.size());
    }
    std::copy(reel_.tr_D_Vxc_a_per_L.begin(),
              reel_.tr_D_Vxc_a_per_L.end(), tr_D_Vxc_a_per_L_.begin());
    std::copy(reel_.tr_D_Vxc_b_per_L.begin(),
              reel_.tr_D_Vxc_b_per_L.end(), tr_D_Vxc_b_per_L_.begin());

    reks::director::build_sa_focks_MO(
        studio_, reel_, Ncore_, active_mo_indices_, Ca_,
        Ca_fock_transform_, *functional_, *jk_, H_,
        V_xc_alpha_sa_, V_xc_beta_sa_);

    // Mirror per-L energies to legacy vector.
    if (E_Fa_per_L_.size() != reel_.E_Fa_per_L.size()) {
        E_Fa_per_L_.resize(reel_.E_Fa_per_L.size());
        E_Fb_per_L_.resize(reel_.E_Fb_per_L.size());
    }
    std::copy(reel_.E_Fa_per_L.begin(), reel_.E_Fa_per_L.end(),
              E_Fa_per_L_.begin());
    std::copy(reel_.E_Fb_per_L.begin(), reel_.E_Fb_per_L.end(),
              E_Fb_per_L_.begin());

    timer_off("REKS: build_sa_focks");

#ifdef REKS_STUDIO_SELFCHECK
    // Architectural gate: legacy build_sa_focks operates on n_sa_micro (truncated
    // for REKS44/66), Studio Director operates on full n_microstates. When
    // cardinality differs, elementwise comparison is structurally invalid -- skip.
    if (!legacy_compute_comparable()) return;

    // Snapshot studio outputs (clone into independent storage so re-running
    // legacy build_sa_focks below cannot corrupt the comparison reference).
    auto clone_or_null = [](const SharedMatrix& m) -> SharedMatrix {
        return m ? m->clone() : SharedMatrix{};
    };
    auto clone_vec = [&clone_or_null](const std::vector<SharedMatrix>& v) {
        std::vector<SharedMatrix> out;
        out.reserve(v.size());
        for (const auto& m : v) out.push_back(clone_or_null(m));
        return out;
    };

    auto J_core_snap  = clone_or_null(reel_.J_core);
    auto K_core_snap  = clone_or_null(reel_.K_core);
    auto wK_core_snap = clone_or_null(reel_.wK_core);
    auto J_act_snap   = clone_vec(reel_.J_act);
    auto K_act_snap   = clone_vec(reel_.K_act);
    auto wK_act_snap  = clone_vec(reel_.wK_act);
    auto base_snap    = clone_vec(reel_.base_densities);
    auto F_MO_a_snap  = clone_vec(reel_.F_MO_alpha);
    auto F_MO_b_snap  = clone_vec(reel_.F_MO_beta);
    auto V_xc_a_snap  = clone_vec(V_xc_alpha_sa_);
    auto V_xc_b_snap  = clone_vec(V_xc_beta_sa_);
    auto E_Fa_snap    = reel_.E_Fa_per_L;
    auto E_Fb_snap    = reel_.E_Fb_per_L;
    auto trVa_snap    = reel_.tr_D_Vxc_a_per_L;
    auto trVb_snap    = reel_.tr_D_Vxc_b_per_L;
    auto E_xc_snap    = E_xc_sa_;
    const double xc_E_rv_snap   = xc_E_rv_;
    const double vv10_E_rv_snap = vv10_E_rv_;
    auto G_snap   = G_->clone();
    auto J_snap   = J_->clone();
    auto K_snap   = K_  ? K_ ->clone() : SharedMatrix{};
    auto wK_snap  = wK_ ? wK_->clone() : SharedMatrix{};
    auto Caft_snap = Ca_fock_transform_->clone();

    // Re-run legacy build_sa_focks. The aliased SharedMatrix containers
    // (base_densities_, F_MO_alpha_sa_, F_MO_beta_sa_, F_alpha/beta_AO_buffer_,
    // J_work_, Temp_work_) are overwritten in place; J_core_/K_core_/etc.
    // are reassigned to fresh JK clones (which our snapshots capture).
    build_sa_focks();

    // Comparison helpers.
    auto fail_at = [](const char* what, int p, int i, int j,
                      double s, double l, double tol) {
        const double diff = std::fabs(s - l);
        if (diff > tol) {
            throw PSIEXCEPTION(
                std::string("REKS Studio selfcheck: ") + what +
                " mismatch p=" + std::to_string(p) +
                " (" + std::to_string(i) + "," + std::to_string(j) +
                ") studio=" + std::to_string(s) +
                " legacy=" + std::to_string(l) +
                " diff=" + std::to_string(diff));
        }
    };
    auto cmp_mat = [&](const char* name, int p, const SharedMatrix& s,
                       const SharedMatrix& l, double tol) {
        if (static_cast<bool>(s) != static_cast<bool>(l)) {
            throw PSIEXCEPTION(
                std::string("REKS Studio selfcheck: ") + name +
                " null/non-null mismatch at p=" + std::to_string(p));
        }
        if (!s) return;
        const int rows = s->rowspi()[0];
        const int cols = s->colspi()[0];
        double** Sp = s->pointer(0);
        double** Lp = l->pointer(0);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                fail_at(name, p, i, j, Sp[i][j], Lp[i][j], tol);
            }
        }
    };
    auto cmp_vec_mat = [&](const char* name,
                           const std::vector<SharedMatrix>& sv,
                           const std::vector<SharedMatrix>& lv, double tol) {
        if (sv.size() != lv.size()) {
            throw PSIEXCEPTION(
                std::string("REKS Studio selfcheck: ") + name +
                " size mismatch studio=" + std::to_string(sv.size()) +
                " legacy=" + std::to_string(lv.size()));
        }
        for (size_t p = 0; p < sv.size(); ++p) {
            cmp_mat(name, static_cast<int>(p), sv[p], lv[p], tol);
        }
    };
    auto cmp_vec_dbl = [](const char* name, const std::vector<double>& sv,
                          const std::vector<double>& lv, double tol) {
        if (sv.size() != lv.size()) {
            throw PSIEXCEPTION(
                std::string("REKS Studio selfcheck: ") + name +
                " size mismatch studio=" + std::to_string(sv.size()) +
                " legacy=" + std::to_string(lv.size()));
        }
        for (size_t i = 0; i < sv.size(); ++i) {
            const double diff = std::fabs(sv[i] - lv[i]);
            if (diff > tol) {
                throw PSIEXCEPTION(
                    std::string("REKS Studio selfcheck: ") + name +
                    " mismatch at i=" + std::to_string(i) +
                    " studio=" + std::to_string(sv[i]) +
                    " legacy=" + std::to_string(lv[i]) +
                    " diff=" + std::to_string(diff));
            }
        }
    };
    auto cmp_scalar = [](const char* name, double s, double l, double tol) {
        const double diff = std::fabs(s - l);
        if (diff > tol) {
            throw PSIEXCEPTION(
                std::string("REKS Studio selfcheck: ") + name +
                " mismatch studio=" + std::to_string(s) +
                " legacy=" + std::to_string(l) +
                " diff=" + std::to_string(diff));
        }
    };

    cmp_mat("J_core",  -1, J_core_snap,  J_core_,  kStudioBuildSaJKTol);
    cmp_mat("K_core",  -1, K_core_snap,  K_core_,  kStudioBuildSaJKTol);
    cmp_mat("wK_core", -1, wK_core_snap, wK_core_, kStudioBuildSaJKTol);
    cmp_vec_mat("J_act",  J_act_snap,  J_act_,  kStudioBuildSaJKTol);
    cmp_vec_mat("K_act",  K_act_snap,  K_act_,  kStudioBuildSaJKTol);
    cmp_vec_mat("wK_act", wK_act_snap, wK_act_, kStudioBuildSaJKTol);

    cmp_vec_mat("base_densities", base_snap,    base_densities_,
                kStudioBuildSaJKTol);
    cmp_vec_mat("F_MO_alpha_sa",  F_MO_a_snap,  F_MO_alpha_sa_,
                kStudioBuildSaFMOTol);
    cmp_vec_mat("F_MO_beta_sa",   F_MO_b_snap,  F_MO_beta_sa_,
                kStudioBuildSaFMOTol);
    cmp_vec_mat("V_xc_alpha_sa",  V_xc_a_snap,  V_xc_alpha_sa_,
                kStudioBuildSaXCTol);
    cmp_vec_mat("V_xc_beta_sa",   V_xc_b_snap,  V_xc_beta_sa_,
                kStudioBuildSaXCTol);

    cmp_vec_dbl("E_Fa_per_L",       E_Fa_snap, E_Fa_per_L_,
                kStudioBuildSaScalarTol);
    cmp_vec_dbl("E_Fb_per_L",       E_Fb_snap, E_Fb_per_L_,
                kStudioBuildSaScalarTol);
    cmp_vec_dbl("tr_D_Vxc_a_per_L", trVa_snap, tr_D_Vxc_a_per_L_,
                kStudioBuildSaScalarTol);
    cmp_vec_dbl("tr_D_Vxc_b_per_L", trVb_snap, tr_D_Vxc_b_per_L_,
                kStudioBuildSaScalarTol);
    cmp_vec_dbl("E_xc_sa",          E_xc_snap, E_xc_sa_,
                kStudioBuildSaXCTol);
    cmp_scalar("xc_E_rv",   xc_E_rv_snap,   xc_E_rv_,   kStudioBuildSaXCTol);
    cmp_scalar("vv10_E_rv", vv10_E_rv_snap, vv10_E_rv_, kStudioBuildSaXCTol);

    cmp_mat("G_RHF",             -1, G_snap,    G_,    kStudioBuildSaJKTol);
    cmp_mat("J_RHF",             -1, J_snap,    J_,    kStudioBuildSaJKTol);
    cmp_mat("K_RHF",             -1, K_snap,    K_,    kStudioBuildSaJKTol);
    cmp_mat("wK_RHF",            -1, wK_snap,   wK_,   kStudioBuildSaJKTol);
    cmp_mat("Ca_fock_transform", -1, Caft_snap, Ca_fock_transform_,
            kStudioBuildSaJKTol);

    // After legacy re-run, the aliased per-L caches may have been re-mirrored
    // through reel; ensure dispatch wrapper's invariant (legacy and reel point
    // to same storage) is restored. Legacy build_sa_focks reassigns
    // J_core_/J_act_/etc. and Ca_fock_transform_ to fresh clones, breaking
    // their reel aliases; we re-point them at reel storage so the studio
    // result remains the canonical version.
    J_core_  = reel_.J_core;   K_core_  = reel_.K_core;   wK_core_ = reel_.wK_core;
    J_act_   = reel_.J_act;    K_act_   = reel_.K_act;    wK_act_  = reel_.wK_act;
    Ca_fock_transform_ = reel_.Ca_fock_transform;
    std::copy(reel_.tr_D_Vxc_a_per_L.begin(),
              reel_.tr_D_Vxc_a_per_L.end(), tr_D_Vxc_a_per_L_.begin());
    std::copy(reel_.tr_D_Vxc_b_per_L.begin(),
              reel_.tr_D_Vxc_b_per_L.end(), tr_D_Vxc_b_per_L_.begin());
    std::copy(reel_.E_Fa_per_L.begin(), reel_.E_Fa_per_L.end(),
              E_Fa_per_L_.begin());
    std::copy(reel_.E_Fb_per_L.begin(), reel_.E_Fb_per_L.end(),
              E_Fb_per_L_.begin());
#endif
}

void REKS::build_sa_focks() {
    timer_on("REKS: build_sa_focks");
    ScopedStage _ss_bsf(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "build_sa_focks");
    // SA microstates only (SI uses local arrays in compute_si). JK batch
    // covers all base patterns since SI Delta integrals reuse them.

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  build_sa_focks: starting...\n");
    }

    int nso = nsopi_[0];
    int nmo = Ca_->colspi()[0];
    int n_base = active_space_->n_base_densities();
    int n_active = active_space_->n_orbitals();
    int n_sa_micro = n_sa_microstates();
    E_xc_sa_.assign(n_sa_micro, 0.0);

    if (reks_debug_ >= 2) {
        outfile->Printf("  SA microstates: %d of %d, base patterns: %d\n", n_sa_micro, n_microstates(), n_base);
    }

    if (!C_occ_cache_) {
        throw PSIEXCEPTION("build_sa_focks: C_occ_cache_ not populated; form_D() must run first");
    }
    const SharedMatrix& C_occ = C_occ_cache_;

    double** Cp = Ca_->pointer(0);

    // Ncore_=0: skip C_core push; J_core_/K_core_/wK_core_ stay null.
    SharedMatrix C_core;
    if (Ncore_ > 0) {
        C_core = std::make_shared<Matrix>("C_core", nso, Ncore_);
        double** Ccp = C_core->pointer(0);
        for (int mu = 0; mu < nso; ++mu) {
            for (int k = 0; k < Ncore_; ++k) {
                Ccp[mu][k] = Cp[mu][k];
            }
        }
    }
    std::vector<SharedMatrix> c_act(n_active);
    for (int i = 0; i < n_active; ++i) {
        c_act[i] = std::make_shared<Matrix>("c_act_" + std::to_string(i), nso, 1);
        const int mo_idx = active_mo_indices_[i];
        double** Cap = c_act[i]->pointer(0);
        for (int mu = 0; mu < nso; ++mu) {
            Cap[mu][0] = Cp[mu][mo_idx];
        }
    }

    const int core_present = (Ncore_ > 0) ? 1 : 0;
    const int c_occ_slot = core_present + n_active;  // last-slot index after push

    // JK batch: [C_core?, c_act_0..N-1, C_occ]. C_occ slot drives DIIS J_/K_/wK.
    std::vector<SharedMatrix>& C_left = jk_->C_left();
    std::vector<SharedMatrix>& C_right = jk_->C_right();
    C_left.clear();
    C_right.clear();

    if (Ncore_ > 0) C_left.push_back(C_core);
    for (int i = 0; i < n_active; ++i) C_left.push_back(c_act[i]);
    C_left.push_back(C_occ);

    {
        timer_on("REKS: jk_compute (sa_focks)");
        ScopedStage _ss_jk(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "jk_compute_sa");
        jk_->compute();
        timer_off("REKS: jk_compute (sa_focks)");
    }

    bool needs_K = functional_->is_x_hybrid() || functional_->is_x_lrc();
    const std::vector<SharedMatrix>& J_ref = jk_->J();
    if (static_cast<int>(J_ref.size()) != c_occ_slot + 1) {
        throw PSIEXCEPTION("build_sa_focks: jk_->J().size() != core_present + n_active + 1");
    }

    // Per-orbital cache (clone, since JK buffers are reused on next compute()).
    if (Ncore_ > 0) {
        J_core_ = J_ref[0]->clone();
    } else {
        J_core_.reset();
    }
    J_act_.resize(n_active);
    for (int i = 0; i < n_active; ++i) {
        J_act_[i] = J_ref[core_present + i]->clone();
    }

    if (needs_K) {
        const std::vector<SharedMatrix>& K_ref = jk_->K();
        if (Ncore_ > 0) {
            K_core_ = K_ref[0]->clone();
        } else {
            K_core_.reset();
        }
        K_act_.resize(n_active);
        for (int i = 0; i < n_active; ++i) {
            K_act_[i] = K_ref[core_present + i]->clone();
        }
    } else {
        K_core_.reset();
        K_act_.clear();
    }

    if (functional_->is_x_lrc()) {
        const std::vector<SharedMatrix>& wK_ref = jk_->wK();
        if (Ncore_ > 0) {
            wK_core_ = wK_ref[0]->clone();
        } else {
            wK_core_.reset();
        }
        wK_act_.resize(n_active);
        for (int i = 0; i < n_active; ++i) {
            wK_act_[i] = wK_ref[core_present + i]->clone();
        }
    } else {
        wK_core_.reset();
        wK_act_.clear();
    }

    if (iteration_ == 1 && reks_debug_ >= 1) {
        print_memory_footprint("after first JK populate (J_act_/K_act_/J_core_/K_core_)");
    }

    double alpha = functional_->x_alpha();

    // RHF J_, K_, G_ for DIIS and compute_E() (C_occ slot).
    J_ = J_ref[c_occ_slot];
    if (needs_K) {
        const std::vector<SharedMatrix>& K_ref = jk_->K();
        K_ = K_ref[c_occ_slot];
    }

    G_->zero();
    G_->axpy(2.0, J_);

    // wcombine: alpha*K is merged into wK; skip the separate K term.
    if (functional_->is_x_hybrid() && !(functional_->is_x_lrc() && jk_->get_wcombine())) {
        G_->axpy(-alpha, K_);
    }

    if (functional_->is_x_lrc()) {
        const std::vector<SharedMatrix>& wK_ref = jk_->wK();
        double beta = functional_->x_beta();
        if (jk_->get_wcombine()) {
            G_->axpy(-1.0, wK_ref[c_occ_slot]);
        } else {
            G_->axpy(-beta, wK_ref[c_occ_slot]);
        }
    }

    bool needs_xc = functional_->needs_xc();

    if (needs_xc && rv_potential_) {
        if (reks_debug_ >= 2) {
            outfile->Printf("  Computing closed-shell XC on Da_ via RV; %d SA microstates via UV.\n",
                            n_sa_micro);
        }

        rv_potential_->set_D({Da_});
        {
            timer_on("REKS: xc_compute (sa_focks rv)");
            ScopedStage _ss_xrv(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "xc_compute_sa_rv");
            rv_potential_->compute_V({Va_});  // Vb_ aliases Va_
            timer_off("REKS: xc_compute (sa_focks rv)");
        }

        xc_E_rv_   = rv_potential_->quadrature_values()["FUNCTIONAL"];
        vv10_E_rv_ = functional_->needs_vv10()
                         ? rv_potential_->quadrature_values()["VV10"]
                         : 0.0;

        G_->add(Va_);

        const int n_active = active_space_->n_orbitals();
        const int n_p = Ncore_ + n_active;
        fill_C_core_active();
        SharedMatrix C_subset = C_core_active_buffer_;

        std::vector<std::vector<double>> occ_alpha(n_sa_micro, std::vector<double>(n_p, 0.0));
        std::vector<std::vector<double>> occ_beta(n_sa_micro, std::vector<double>(n_p, 0.0));
        for (int L = 0; L < n_sa_micro; ++L) {
            const int alpha_idx = active_space_->get_alpha_base_idx(L);
            const int beta_idx = active_space_->get_beta_base_idx(L);
            for (int i = 0; i < Ncore_; ++i) {
                occ_alpha[L][i] = 1.0;
                occ_beta[L][i] = 1.0;
            }
            for (int i = 0; i < n_active; ++i) {
                occ_alpha[L][Ncore_ + i] = ((alpha_idx >> i) & 1) ? 1.0 : 0.0;
                occ_beta[L][Ncore_ + i] = ((beta_idx >> i) & 1) ? 1.0 : 0.0;
            }
        }

        if (static_cast<int>(V_xc_alpha_sa_.size()) != n_sa_micro) {
            V_xc_alpha_sa_.resize(n_sa_micro);
            V_xc_beta_sa_.resize(n_sa_micro);
        }
        for (int L = 0; L < n_sa_micro; ++L) {
            if (!V_xc_alpha_sa_[L]) {
                std::string suffix = " L=" + std::to_string(L);
                V_xc_alpha_sa_[L] = std::make_shared<Matrix>("V_xc_alpha" + suffix, nsopi_, nsopi_);
                V_xc_beta_sa_[L]  = std::make_shared<Matrix>("V_xc_beta"  + suffix, nsopi_, nsopi_);
            } else {
                V_xc_alpha_sa_[L]->zero();
                V_xc_beta_sa_[L]->zero();
            }
        }

        {
            timer_on("REKS: xc_compute (sa_focks uv)");
            ScopedStage _ss_xuv(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "xc_compute_sa_uv");
            uv_potential_->compute_V_microstates(C_subset, occ_alpha, occ_beta, V_xc_alpha_sa_, V_xc_beta_sa_, E_xc_sa_);
            timer_off("REKS: xc_compute (sa_focks uv)");
        }

        if (reks_debug_ >= 2) {
            for (int L = 0; L < n_sa_micro; ++L) {
                const int alpha_idx = active_space_->get_alpha_base_idx(L);
                const int beta_idx = active_space_->get_beta_base_idx(L);
                outfile->Printf("    L=%d: tr(D_alpha)=%.6f, tr(D_beta)=%.6f, E_xc=%.10f\n", L,
                                base_densities_[alpha_idx]->trace(), base_densities_[beta_idx]->trace(), E_xc_sa_[L]);
            }
        }

        // [Form G D1 verify] env-gated diagnostic: stock per-L V_xc vs helper.
        const char* form_g_verify = std::getenv("REKS_FORM_G_VERIFY");
        if (form_g_verify && form_g_verify[0] == '1') {
            const char* use_stock = std::getenv("REKS_FORM_G_USE_STOCK");
            const bool overwrite_with_stock = (use_stock && use_stock[0] == '1');
            const double saved_functional = uv_potential_->quadrature_values()["FUNCTIONAL"];
            outfile->Printf("\n  [Form G D1] stock-vs-helper V_xc verification (n_sa_micro=%d, "
                            "use_stock=%d):\n", n_sa_micro, overwrite_with_stock ? 1 : 0);
            for (int L = 0; L < n_sa_micro; ++L) {
                const int alpha_idx = active_space_->get_alpha_base_idx(L);
                const int beta_idx = active_space_->get_beta_base_idx(L);
                auto Va_stk = std::make_shared<Matrix>("Va stock verify", nsopi_, nsopi_);
                auto Vb_stk = std::make_shared<Matrix>("Vb stock verify", nsopi_, nsopi_);
                uv_potential_->set_D({base_densities_[alpha_idx], base_densities_[beta_idx]});
                uv_potential_->compute_V({Va_stk, Vb_stk});
                const double E_xc_stk = uv_potential_->quadrature_values()["FUNCTIONAL"];

                double max_dva = 0.0, max_dvb = 0.0;
                const int n_irrep = nsopi_.n();
                for (int h = 0; h < n_irrep; ++h) {
                    const int n = nsopi_[h];
                    if (n == 0) continue;
                    double** ah = V_xc_alpha_sa_[L]->pointer(h);
                    double** as = Va_stk->pointer(h);
                    double** bh = V_xc_beta_sa_[L]->pointer(h);
                    double** bs = Vb_stk->pointer(h);
                    for (int i = 0; i < n; ++i) {
                        for (int j = 0; j < n; ++j) {
                            const double da = std::abs(ah[i][j] - as[i][j]);
                            const double db = std::abs(bh[i][j] - bs[i][j]);
                            if (da > max_dva) max_dva = da;
                            if (db > max_dvb) max_dvb = db;
                        }
                    }
                }
                outfile->Printf("    L=%d: max|dVa|=%.3e  max|dVb|=%.3e  |dE_xc|=%.3e  "
                                "(E_xc_helper=%.10f, E_xc_stock=%.10f)\n",
                                L, max_dva, max_dvb, std::abs(E_xc_sa_[L] - E_xc_stk),
                                E_xc_sa_[L], E_xc_stk);
                if (overwrite_with_stock) {
                    V_xc_alpha_sa_[L]->copy(Va_stk);
                    V_xc_beta_sa_[L]->copy(Vb_stk);
                    E_xc_sa_[L] = E_xc_stk;
                }
            }
            uv_potential_->set_D({Da_, Da_});
            uv_potential_->quadrature_values()["FUNCTIONAL"] = saved_functional;
        }

        // Cache tr(D . V_xc) per L (read later in compute_sa_energies / compute_E).
        for (int L = 0; L < n_sa_micro; ++L) {
            const int alpha_idx = active_space_->get_alpha_base_idx(L);
            const int beta_idx = active_space_->get_beta_base_idx(L);
            tr_D_Vxc_a_per_L_[L] = base_densities_[alpha_idx]->vector_dot(V_xc_alpha_sa_[L]);
            tr_D_Vxc_b_per_L_[L] = base_densities_[beta_idx]->vector_dot(V_xc_beta_sa_[L]);
        }
    } else {
        std::fill(tr_D_Vxc_a_per_L_.begin(), tr_D_Vxc_a_per_L_.end(), 0.0);
        std::fill(tr_D_Vxc_b_per_L_.begin(), tr_D_Vxc_b_per_L_.end(), 0.0);
    }

    auto K_tmp_alpha = std::make_shared<Matrix>("K_alpha tmp", nsopi_, nsopi_);
    auto K_tmp_beta  = std::make_shared<Matrix>("K_beta tmp",  nsopi_, nsopi_);

    // Snapshot Ca_ here: the per-L AO->MO transform inside this loop uses Ca_,
    // and compute_si() later requires the same Ca_ (form_C may rotate Ca_).
    Ca_fock_transform_ = Ca_->clone();

    double** Tp = Temp_work_->pointer(0);
    const int N  = nsopi_[0];
    const int Mn = Ca_->colspi()[0];

    std::vector<double> dbg_tr_alpha, dbg_tr_beta;
    if (reks_debug_ >= 2) {
        dbg_tr_alpha.assign(n_sa_micro, 0.0);
        dbg_tr_beta.assign(n_sa_micro, 0.0);
    }

    for (int L = 0; L < n_sa_micro; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);

        J_work_->zero();
        if (Ncore_ > 0 && J_core_) J_work_->axpy(2.0, J_core_);
        for (int i = 0; i < n_active; ++i) {
            if (alpha_idx & (1 << i)) J_work_->add(J_act_[i]);
            if (beta_idx  & (1 << i)) J_work_->add(J_act_[i]);
        }

        F_alpha_AO_buffer_->copy(H_);
        F_alpha_AO_buffer_->add(J_work_);
        F_beta_AO_buffer_->copy(H_);
        F_beta_AO_buffer_->add(J_work_);

        // wcombine: K is already merged into wK; skip separate K term.
        if (functional_->is_x_hybrid() && !K_act_.empty()) {
            if (!(functional_->is_x_lrc() && jk_->get_wcombine())) {
                assemble_K_pattern(alpha_idx, K_tmp_alpha);
                assemble_K_pattern(beta_idx,  K_tmp_beta);
                F_alpha_AO_buffer_->axpy(-alpha, K_tmp_alpha);
                F_beta_AO_buffer_->axpy(-alpha, K_tmp_beta);
            }
        }

        if (functional_->is_x_lrc() && !wK_act_.empty()) {
            double beta = functional_->x_beta();
            assemble_wK_pattern(alpha_idx, K_tmp_alpha);
            assemble_wK_pattern(beta_idx,  K_tmp_beta);
            if (jk_->get_wcombine()) {
                F_alpha_AO_buffer_->axpy(-1.0, K_tmp_alpha);
                F_beta_AO_buffer_->axpy(-1.0, K_tmp_beta);
            } else {
                F_alpha_AO_buffer_->axpy(-beta, K_tmp_alpha);
                F_beta_AO_buffer_->axpy(-beta, K_tmp_beta);
            }
        }

        if (needs_xc && uv_potential_) {
            F_alpha_AO_buffer_->add(V_xc_alpha_sa_[L]);
            F_beta_AO_buffer_->add(V_xc_beta_sa_[L]);
        }

        // Cache tr(D . F_AO) before buffer is overwritten on the next L.
        E_Fa_per_L_[L] = base_densities_[alpha_idx]->vector_dot(F_alpha_AO_buffer_);
        E_Fb_per_L_[L] = base_densities_[beta_idx]->vector_dot(F_beta_AO_buffer_);

        // AO -> MO: F_MO[L] = C^T F_AO C.
        {
            double** Fa_AO = F_alpha_AO_buffer_->pointer(0);
            double** Fa_MO = F_MO_alpha_sa_[L]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fa_AO[0], N, Cp[0], Mn, 0.0, Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0, Fa_MO[0], N);
        }
        {
            double** Fb_AO = F_beta_AO_buffer_->pointer(0);
            double** Fb_MO = F_MO_beta_sa_[L]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fb_AO[0], N, Cp[0], Mn, 0.0, Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0, Fb_MO[0], N);
        }

        if (reks_debug_ >= 2) {
            dbg_tr_alpha[L] = F_alpha_AO_buffer_->trace();
            dbg_tr_beta[L]  = F_beta_AO_buffer_->trace();
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Microstate Fock Matrices (SA only) ===\n");
        outfile->Printf("  Exchange scaling alpha = %.4f\n", alpha);
        outfile->Printf("  Number of base densities in JK batch: %d\n", n_base);

        Fa_->copy(H_);
        Fa_->add(G_);
        double tr_rhf = Fa_->trace();
        outfile->Printf("  RHF Fock: tr(Fa_RHF) = %15.10f\n", tr_rhf);

        for (int L = 0; L < n_sa_micro; ++L) {
            int alpha_idx = active_space_->get_alpha_base_idx(L);
            int beta_idx = active_space_->get_beta_base_idx(L);

            outfile->Printf("  L=%d: base_idx(alpha=%d, beta=%d), tr(F^alpha)=%15.10f, tr(F^beta)=%15.10f\n", L,
                            alpha_idx, beta_idx, dbg_tr_alpha[L], dbg_tr_beta[L]);
        }
    }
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

    int n_sa = active_space_->n_sa_microstates();
    int n_total = active_space_->n_microstates();
    int n_si = n_total - n_sa;

    // SI module may add SI-only microstates beyond the SA-sized E_micro_.
    if (n_total > static_cast<int>(E_micro_.size())) {
        E_micro_.resize(n_total, 0.0);
    }

    std::vector<SharedMatrix> F_MO_alpha_full, F_MO_beta_full;

    if (n_si > 0) {
        outfile->Printf("\n  Computing SI-only microstates (L=%d-%d) post-SCF...\n", n_sa, n_total - 1);

        int nso = nsopi_[0];
        int nmo = Ca_->colspi()[0];

        const int n_active = active_space_->n_orbitals();
        if (static_cast<int>(J_act_.size()) != n_active || (Ncore_ > 0 && !J_core_)) {
            throw PSIEXCEPTION(
                "compute_si: per-orbital J cache not populated. "
                "build_sa_focks() must run before this.");
        }

        bool needs_K = functional_->is_x_hybrid() || functional_->is_x_lrc();
        bool needs_xc = functional_->needs_xc();
        double alpha_hfx = functional_->x_alpha();

        std::vector<SharedMatrix> F_alpha_si(n_si), F_beta_si(n_si);
        std::vector<SharedMatrix> F_MO_alpha_si(n_si), F_MO_beta_si(n_si);
        std::vector<SharedMatrix> V_xc_alpha_si(n_si), V_xc_beta_si(n_si);
        std::vector<double> E_xc_si(n_si, 0.0);

        for (int i = 0; i < n_si; ++i) {
            std::string suffix = " SI=" + std::to_string(i);
            F_alpha_si[i] = std::make_shared<Matrix>("F_alpha" + suffix, nsopi_, nsopi_);
            F_beta_si[i] = std::make_shared<Matrix>("F_beta" + suffix, nsopi_, nsopi_);
            F_MO_alpha_si[i] = std::make_shared<Matrix>("F_alpha_MO" + suffix, nso, nso);
            F_MO_beta_si[i] = std::make_shared<Matrix>("F_beta_MO" + suffix, nso, nso);
            V_xc_alpha_si[i] = std::make_shared<Matrix>("V_xc_alpha" + suffix, nsopi_, nsopi_);
            V_xc_beta_si[i] = std::make_shared<Matrix>("V_xc_beta" + suffix, nsopi_, nsopi_);
        }

        if (needs_xc && uv_potential_) {
            const int n_p = Ncore_ + n_active;
            fill_C_core_active();
            SharedMatrix C_subset = C_core_active_buffer_;

            std::vector<std::vector<double>> occ_alpha_si(n_si, std::vector<double>(n_p, 0.0));
            std::vector<std::vector<double>> occ_beta_si(n_si, std::vector<double>(n_p, 0.0));
            for (int i = 0; i < n_si; ++i) {
                const int L = n_sa + i;
                const int alpha_idx = active_space_->get_alpha_base_idx(L);
                const int beta_idx = active_space_->get_beta_base_idx(L);
                for (int p = 0; p < Ncore_; ++p) {
                    occ_alpha_si[i][p] = 1.0;
                    occ_beta_si[i][p] = 1.0;
                }
                for (int p = 0; p < n_active; ++p) {
                    occ_alpha_si[i][Ncore_ + p] = ((alpha_idx >> p) & 1) ? 1.0 : 0.0;
                    occ_beta_si[i][Ncore_ + p] = ((beta_idx >> p) & 1) ? 1.0 : 0.0;
                }
            }

            {
                timer_on("REKS: xc_compute (compute_si)");
                ScopedStage _ss_xsi(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "xc_compute_si");
                uv_potential_->compute_V_microstates(C_subset, occ_alpha_si, occ_beta_si,
                                                     V_xc_alpha_si, V_xc_beta_si, E_xc_si);
                timer_off("REKS: xc_compute (compute_si)");
            }

            if (reks_debug_ >= 2) {
                for (int i = 0; i < n_si; ++i) {
                    const int L = n_sa + i;
                    const int alpha_idx = active_space_->get_alpha_base_idx(L);
                    const int beta_idx = active_space_->get_beta_base_idx(L);
                    outfile->Printf("    SI L=%d: tr(D_alpha)=%.6f, tr(D_beta)=%.6f, E_xc=%.10f\n", L,
                                    base_densities_[alpha_idx]->trace(), base_densities_[beta_idx]->trace(),
                                    E_xc_si[i]);
                }
            }
        }

        auto K_tmp_alpha = std::make_shared<Matrix>("K_alpha tmp (SI)", nsopi_, nsopi_);
        auto K_tmp_beta  = std::make_shared<Matrix>("K_beta tmp (SI)",  nsopi_, nsopi_);
        for (int i = 0; i < n_si; ++i) {
            int L = n_sa + i;
            int alpha_idx = active_space_->get_alpha_base_idx(L);
            int beta_idx = active_space_->get_beta_base_idx(L);

            J_work_->zero();
            if (Ncore_ > 0 && J_core_) J_work_->axpy(2.0, J_core_);
            for (int j = 0; j < n_active; ++j) {
                if (alpha_idx & (1 << j)) J_work_->add(J_act_[j]);
                if (beta_idx  & (1 << j)) J_work_->add(J_act_[j]);
            }

            F_alpha_si[i]->copy(H_);
            F_alpha_si[i]->add(J_work_);
            F_beta_si[i]->copy(H_);
            F_beta_si[i]->add(J_work_);

            if (needs_K && !K_act_.empty()) {
                if (!(functional_->is_x_lrc() && jk_->get_wcombine())) {
                    assemble_K_pattern(alpha_idx, K_tmp_alpha);
                    assemble_K_pattern(beta_idx,  K_tmp_beta);
                    F_alpha_si[i]->axpy(-alpha_hfx, K_tmp_alpha);
                    F_beta_si[i]->axpy(-alpha_hfx, K_tmp_beta);
                }
            }

            if (functional_->is_x_lrc() && !wK_act_.empty()) {
                double beta_lrc = functional_->x_beta();
                assemble_wK_pattern(alpha_idx, K_tmp_alpha);
                assemble_wK_pattern(beta_idx,  K_tmp_beta);
                if (jk_->get_wcombine()) {
                    F_alpha_si[i]->axpy(-1.0, K_tmp_alpha);
                    F_beta_si[i]->axpy(-1.0, K_tmp_beta);
                } else {
                    F_alpha_si[i]->axpy(-beta_lrc, K_tmp_alpha);
                    F_beta_si[i]->axpy(-beta_lrc, K_tmp_beta);
                }
            }

            if (needs_xc && uv_potential_) {
                F_alpha_si[i]->add(V_xc_alpha_si[i]);
                F_beta_si[i]->add(V_xc_beta_si[i]);
            }
        }

        double E_nuc = nuclearrep_;
        for (int i = 0; i < n_si; ++i) {
            int L = n_sa + i;
            int alpha_idx = active_space_->get_alpha_base_idx(L);
            int beta_idx = active_space_->get_beta_base_idx(L);
            SharedMatrix Da = base_densities_[alpha_idx];
            SharedMatrix Db = base_densities_[beta_idx];

            double E_1e = Da->vector_dot(H_) + Db->vector_dot(H_);
            double E_Fa = Da->vector_dot(F_alpha_si[i]);
            double E_Fb = Db->vector_dot(F_beta_si[i]);
            double E_2e = 0.5 * (E_Fa + E_Fb - E_1e);
            E_micro_[L] = E_1e + E_2e + E_nuc;

            if (needs_xc && uv_potential_) {
                double tr_D_Vxc = Da->vector_dot(V_xc_alpha_si[i]) + Db->vector_dot(V_xc_beta_si[i]);
                double xc_correction = E_xc_si[i] - 0.5 * tr_D_Vxc;
                E_micro_[L] += xc_correction;
            }

            if (reks_debug_ >= 1) {
                outfile->Printf("    SI E[%s] = %20.12f\n",
                                active_space_->microstate_label(L).c_str(), E_micro_[L]);
            }
        }

        if (reks_debug_ >= 1) {
            // SI-range summary.
            outfile->Printf("  [E_MICRO] iter=%d (SI range L=%d..%d)", iteration_, n_sa, n_total - 1);
            for (int L = n_sa; L < n_total; ++L)
                outfile->Printf(" E[%s]=%.10f", active_space_->microstate_label(L).c_str(), E_micro_[L]);
            outfile->Printf("\n");
            int n_cm = static_cast<int>(C_micro_.size());
            outfile->Printf("  [C_MICRO] iter=%d (SI range L=%d..%d)", iteration_, n_sa, n_total - 1);
            for (int L = n_sa; L < n_total && L < n_cm; ++L)
                outfile->Printf(" C[%s]=%.10f", active_space_->microstate_label(L).c_str(), C_micro_[L]);
            outfile->Printf("\n");
            int n_fon = active_space_->n_n_geminals();
            int n_mfon = active_space_->n_m_geminals();
            outfile->Printf("  [FON] iter=%d", iteration_);
            for (int p = 0; p < n_fon; ++p) {
                const auto& g = active_space_->n_geminal(p);
                outfile->Printf(" n-FON%d=(%.8f, %.8f)", p, g.fon_p, g.fon_q);
            }
            for (int g = 0; g < n_mfon; ++g) {
                const auto& mg = active_space_->m_geminal(g);
                outfile->Printf(" m-FON%d=(%.8f, %.8f)", g, mg.fon_p, mg.fon_q);
            }
            outfile->Printf("\n");
        }

        if (!Ca_fock_transform_) {
            throw PSIEXCEPTION(
                "compute_si: Ca_fock_transform_ not set. "
                "form_F() must run before this.");
        }
        double** Cp_mo = Ca_fock_transform_->pointer(0);
        double** Tp = Temp_work_->pointer(0);
        int N = nso;

        for (int i = 0; i < n_si; ++i) {
            double** Fa_AO = F_alpha_si[i]->pointer(0);
            double** Fa_MO = F_MO_alpha_si[i]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fa_AO[0], N, Cp_mo[0], nmo, 0.0, Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp_mo[0], nmo, Tp[0], N, 0.0, Fa_MO[0], N);

            double** Fb_AO = F_beta_si[i]->pointer(0);
            double** Fb_MO = F_MO_beta_si[i]->pointer(0);
            C_DGEMM('N', 'N', N, N, N, 1.0, Fb_AO[0], N, Cp_mo[0], nmo, 0.0, Tp[0], N);
            C_DGEMM('T', 'N', N, N, N, 1.0, Cp_mo[0], nmo, Tp[0], N, 0.0, Fb_MO[0], N);
        }

        outfile->Printf("  SI microstates computed: %d microstates, using saved JK\n", n_si);

        F_MO_alpha_full.resize(n_total);
        F_MO_beta_full.resize(n_total);
        for (int L = 0; L < n_sa; ++L) {
            F_MO_alpha_full[L] = F_MO_alpha_sa_[L];
            F_MO_beta_full[L] = F_MO_beta_sa_[L];
        }
        for (int i = 0; i < n_si; ++i) {
            F_MO_alpha_full[n_sa + i] = F_MO_alpha_si[i];
            F_MO_beta_full[n_sa + i] = F_MO_beta_si[i];
        }
    }

    // Stage II FON optimization (non-SA geminals): scheme==0 untouched,
    // scheme>0 minimize sum_K E_K via per-geminal NR.
    outfile->Printf("  Stage II: optimize_n_geminals_post_scf (non-SA only)...\n");
    outfile->Flush();
    {
        ScopedStage _ss_onp(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "optimize_n_post");
        active_space_->optimize_n_geminals_post_scf(E_micro_, reks_debug_);
    }

    outfile->Printf("  Stage II: optimize_m_geminals_post_scf (non-SA only)...\n");
    outfile->Flush();
    {
        ScopedStage _ss_omp(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "optimize_m_post");
        active_space_->optimize_m_geminals_post_scf(E_micro_, reks_debug_);
    }

    if (reks_debug_ >= 1) {
        int n_fon = active_space_->n_n_geminals();
        int n_mfon = active_space_->n_m_geminals();
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int p = 0; p < n_fon; ++p) {
            const auto& g = active_space_->n_geminal(p);
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", p, g.fon_p, g.fon_q);
        }
        for (int g = 0; g < n_mfon; ++g) {
            const auto& mg = active_space_->m_geminal(g);
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", g, mg.fon_p, mg.fon_q);
        }
        outfile->Printf("\n");
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  --- Stage II FON Summary ---\n");
        const int n_ng = active_space_->n_n_geminals();
        for (int i = 0; i < n_ng; ++i) {
            const auto& gm = active_space_->n_geminal(i);
            outfile->Printf("    n-geminal %d (sch=%d, orb=[%d,%d])  n_p = %.10f  n_q = %.10f\n",
                            i, gm.scheme, gm.orbitals[0], gm.orbitals[1],
                            gm.fon_p, gm.fon_q);
        }
        const int n_mg = active_space_->n_m_geminals();
        for (int g = 0; g < n_mg; ++g) {
            const auto& gm = active_space_->m_geminal(g);
            outfile->Printf("    m-geminal %d (sch=%d, orb=[%d,%d])  m_p = %.10f  m_q = %.10f\n",
                            g, gm.scheme, gm.orbitals[0], gm.orbitals[1],
                            gm.fon_p, gm.fon_q);
        }
        outfile->Printf("  ---\n\n");
    }

    // Stage III/IV: SI Hamiltonian ingredients + diagonalization.
    outfile->Printf("  Stage III: get_lagrangians...\n");
    outfile->Flush();
    const auto& lagr = active_space_->get_lagrangians();

    outfile->Printf("  Stage III: compute_active_mo_eri...\n");
    outfile->Flush();
    auto eri_pairs = active_space_->get_active_eri_pairs();
    reks::ActiveEriTiles active_eri;
    if (!eri_pairs.empty()) {
        active_eri = compute_active_mo_eri(active_mo_indices_, eri_pairs);
    }

    outfile->Printf("  Stage IV: compute_SI_energies (final)...\n");
    outfile->Flush();
    {
        ScopedStage _ss_cse(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "compute_SI_energies");
        si_result_ = dispatch_compute_SI_energies(
            current_si_idx_, E_micro_, F_MO_alpha_full, F_MO_beta_full,
            lagr, active_mo_indices_, active_eri);
    }

    outfile->Printf("  Stage IV: done.\n");
    outfile->Flush();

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
    auto C_source = Ca_fock_transform_ ? Ca_fock_transform_ : Ca_;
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

std::vector<double> REKS::compute_pair_eris() const {
    int n_act = static_cast<int>(active_mo_indices_.size());
    int M = Ncore_ + n_act;
    int nso = Ca_->rowspi()[0];

    auto C_source = Ca_fock_transform_ ? Ca_fock_transform_ : Ca_;
    auto C_ext = std::make_shared<Matrix>("C_ext", nso, M);
    for (int c = 0; c < Ncore_; ++c) {
        for (int mu = 0; mu < nso; ++mu) {
            C_ext->set(mu, c, C_source->get(mu, c));
        }
    }
    for (int k = 0; k < n_act; ++k) {
        int mo = active_mo_indices_[k];
        for (int mu = 0; mu < nso; ++mu) {
            C_ext->set(mu, Ncore_ + k, C_source->get(mu, mo));
        }
    }
    double** Cext_p = C_ext->pointer();

    // c_p single-column matrices; JK builds D_p = c_p c_p^T.
    std::vector<SharedMatrix> col_p(M);
    for (int p = 0; p < M; ++p) {
        auto col = std::make_shared<Matrix>("c_p", nso, 1);
        for (int mu = 0; mu < nso; ++mu) col->set(mu, 0, Cext_p[mu][p]);
        col_p[p] = col;
    }

    bool prev_do_K = functional_->is_x_hybrid() || functional_->is_x_lrc();

    auto& C_left = jk_->C_left();
    auto& C_right = jk_->C_right();
    C_left.clear();
    C_right.clear();
    for (int p = 0; p < M; ++p) {
        C_left.push_back(col_p[p]);
        C_right.push_back(col_p[p]);
    }

    jk_->set_do_J(true);
    jk_->set_do_K(true);
    jk_->compute();

    const std::vector<SharedMatrix>& Jvec = jk_->J();
    const std::vector<SharedMatrix>& Kvec = jk_->K();

    // J[p,q] = (pp|qq), K[p,q] = (pq|pq).
    std::vector<double> result(static_cast<size_t>(2) * M * M);
    double* Jout = result.data();
    double* Kout = result.data() + static_cast<size_t>(M) * M;

    for (int p = 0; p < M; ++p) {
        double** Jp = Jvec[p]->pointer();
        double** Kp = Kvec[p]->pointer();
        for (int q = 0; q < M; ++q) {
            double j_pq = 0.0;
            double k_pq = 0.0;
            for (int mu = 0; mu < nso; ++mu) {
                double cmuq = Cext_p[mu][q];
                double j_row = 0.0;
                double k_row = 0.0;
                for (int nu = 0; nu < nso; ++nu) {
                    double cnuq = Cext_p[nu][q];
                    j_row += Jp[mu][nu] * cnuq;
                    k_row += Kp[mu][nu] * cnuq;
                }
                j_pq += cmuq * j_row;
                k_pq += cmuq * k_row;
            }
            Jout[p * M + q] = j_pq;
            Kout[p * M + q] = k_pq;
        }
    }

    C_left.clear();
    C_right.clear();
    jk_->set_do_K(prev_do_K);

    return result;
}

void REKS::compute_gamma_vectors(const std::vector<double>& pair_eris, int M, std::vector<double>& gamma_aa,
                                 std::vector<double>& gamma_ca) const {
    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_sa = n_sa_microstates();
    const int M2 = M * M;

    // loc < Ncore -> core (1,1); else active occupations.
    auto get_occ = [&](int L, int loc) -> std::pair<int, int> {
        if (loc < Ncore_) return {1, 1};
        int act = loc - Ncore_;
        return {active_space_->alpha_occ(L, act), active_space_->beta_occ(L, act)};
    };

    auto compute_gamma = [&](int i_loc, int j_loc) -> double {
        double J_ij = pair_eris[i_loc * M + j_loc];
        double K_ij = pair_eris[M2 + i_loc * M + j_loc];

        double a_ii = 0, a_jj = 0, a_ij = 0;
        double b_ii = 0, b_jj = 0, b_ij = 0;

        for (int L = 0; L < n_sa; ++L) {
            double CL = C_micro_[L];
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
                gamma_aa[idx++] = compute_gamma(Ncore_ + i, Ncore_ + j);
            }
        }
    }

    gamma_ca.resize(Ncore_ * n_act);
    for (int c = 0; c < Ncore_; ++c) {
        for (int k = 0; k < n_act; ++k) {
            gamma_ca[c * n_act + k] = compute_gamma(c, Ncore_ + k);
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

    int n_micro = n_sa_microstates();
    for (int L = 0; L < n_micro; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);
        SharedMatrix Da = base_densities_[alpha_idx];
        SharedMatrix Db = base_densities_[beta_idx];

        double E_1e = Da->vector_dot(H_) + Db->vector_dot(H_);

        double E_Fa = E_Fa_per_L_[L];
        double E_Fb = E_Fb_per_L_[L];
        double E_2e = 0.5 * (E_Fa + E_Fb - E_1e);

        E_micro_[L] = E_1e + E_2e + E_nuc;

        if (needs_xc && uv_potential_) {
            double tr_D_Vxc = tr_D_Vxc_a_per_L_[L] + tr_D_Vxc_b_per_L_[L];
            double xc_correction = E_xc_sa_[L] - 0.5 * tr_D_Vxc;

            if (reks_debug_ >= 2) {
                outfile->Printf("  L=%d: E_1e=%.10f, E_2e=%.10f, E_nuc=%.10f\n", L, E_1e, E_2e, E_nuc);
                outfile->Printf("        E_micro(before XC)=%.10f\n", E_micro_[L]);
                outfile->Printf("        E_xc=%.10f, tr(D*Vxc)=%.10f, 0.5*tr=%.10f\n", E_xc_sa_[L], tr_D_Vxc,
                                0.5 * tr_D_Vxc);
                outfile->Printf("        xc_correction=%.10f\n", xc_correction);
            }

            E_micro_[L] += xc_correction;

            if (reks_debug_ >= 2) {
                outfile->Printf("        E_micro(after XC)=%.10f\n", E_micro_[L]);
            }
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("  Microstate energies:");
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf(" E[%s]=%.10f", active_space_->microstate_label(L).c_str(), E_micro_[L]);
        }
        outfile->Printf("\n");
        outfile->Printf("  Microstate weights: ");
        int n_cm = static_cast<int>(C_micro_.size());
        for (int L = 0; L < n_micro && L < n_cm; ++L) {
            outfile->Printf(" C[%s]=%.10f", active_space_->microstate_label(L).c_str(), C_micro_[L]);
        }
        outfile->Printf("\n");
    }

    if (reks_debug_ >= 1) {
        int n_sa_local = n_sa_microstates();
        // E_micro: per-microstate energies E_L (sums to E_SA via C weights).
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        for (int L = 0; L < n_sa_local; ++L) {
            outfile->Printf(" E[%s]=%.10f", active_space_->microstate_label(L).c_str(), E_micro_[L]);
        }
        outfile->Printf("\n");
        // C_micro: SA weight * FON-coefficient product. E_SA = sum_L C_L * E_L.
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        int n_cm = static_cast<int>(C_micro_.size());
        for (int L = 0; L < n_sa_local && L < n_cm; ++L) {
            outfile->Printf(" C[%s]=%.10f", active_space_->microstate_label(L).c_str(), C_micro_[L]);
        }
        outfile->Printf("\n");
        // FON: n-geminal (fon_p, fon_q) pairs + m-geminal (open-shell) pairs.
        int n_fon = active_space_->n_n_geminals();
        int n_mfon = active_space_->n_m_geminals();
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int p = 0; p < n_fon; ++p) {
            const auto& g = active_space_->n_geminal(p);
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", p, g.fon_p, g.fon_q);
        }
        for (int g = 0; g < n_mfon; ++g) {
            const auto& mg = active_space_->m_geminal(g);
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", g, mg.fon_p, mg.fon_q);
        }
        outfile->Printf("\n");
    }
    timer_off("REKS: compute_sa_energies");
}

// GVB-DIIS FON: NR from the current FON (no CI re-seed). CI-init would push
// delocalized orbitals to the FON~2.0 boundary trap.
void REKS::gvb_fon_step() {
    timer_on("REKS: gvb_fon_step");
    ScopedStage _ss_gfs(reks_debug_ >= 1 ? &scf_iter_times_ : nullptr, "gvb_fon_step");

    // Skip if E_micro_ not yet computed
    if (std::abs(E_micro_[0]) < reks::constants::ENERGY_THRESHOLD &&
        std::abs(E_micro_[1]) < reks::constants::ENERGY_THRESHOLD) {
        timer_off("REKS: gvb_fon_step");
        return;
    }

    int P = active_space_->n_n_geminals();
    auto fon_before = active_space_->get_n_fon_vector();

    if (!gvb_fon_initialized_) {
        // Pre-NR fgap inv-swap: if eps[mo_q] < eps[mo_p] for any pair, swap
        // bonding/antibonding columns in Ca_ (READ guess across state boundary).
        bool any_swap = false;
        if (epsilon_a_) {
            double* eps = epsilon_a_->pointer(0);
            for (int p = 0; p < P; ++p) {
                const auto& uu = active_space_->unit(p);
                int i_idx = active_mo_indices_[uu.orbitals[0]];
                int j_idx = active_mo_indices_[uu.orbitals[1]];
                double gap = eps[j_idx] - eps[i_idx];
                if (gap < 0.0) {
                    if (reks_debug_ >= 0) {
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

        // Multi-start NR with boundary rejection. Tries {(1,...,1), CI-init},
        // picks lowest-E_SA *interior* candidate (boundary basins are typically
        // wrong-character traps when orbitals have not yet adapted).
        auto obj_init = active_space_->build_fon_objective(E_micro_);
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
        try {
            auto fon_ci = active_space_->initialize_fon_from_ci(E_micro_, 0, iteration_);
            if (static_cast<int>(fon_ci.size()) == P) {
                bool different = false;
                for (int p = 0; p < P; ++p)
                    if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
                if (different) starts.push_back(fon_ci);
            }
        } catch (...) {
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
            if (reks_debug_ >= 0) {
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
        if (reks_debug_ >= 0 && starts.size() > 1) {
            outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                            iteration_, best_idx, best_E,
                            best_interior_fon.empty() ? "no interior found, using best E" : "interior preferred");
        }

        active_space_->set_n_fon_vector(best_fon);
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

    auto obj = active_space_->build_fon_objective(E_micro_);

    // Landscape dump diagnostic: env REKS_LANDSCAPE_DUMP_ITER=iter-list.
    const char* ls_iter_env = std::getenv("REKS_LANDSCAPE_DUMP_ITER");
    if (ls_iter_env) {
        bool do_dump = false;
        std::string iters_str(ls_iter_env);
        std::string tok;
        for (char c : iters_str) {
            if (c == ',') { if (!tok.empty() && std::stoi(tok) == iteration_) do_dump = true; tok.clear(); }
            else tok.push_back(c);
        }
        if (!tok.empty() && std::stoi(tok) == iteration_) do_dump = true;

        if (do_dump) {
            const char* fn_env = std::getenv("REKS_LANDSCAPE_FILE");
            std::string fn = fn_env ? std::string(fn_env)
                                    : "reks_landscape_iter" + std::to_string(iteration_) + ".dat";
            FILE* fp = std::fopen(fn.c_str(), "w");
            if (fp) {
                std::fprintf(fp, "# REKS FON landscape dump iter=%d P=%d\n", iteration_, P);
                std::fprintf(fp, "# Current FON: ");
                for (int p = 0; p < P; ++p) std::fprintf(fp, "%.8f ", fon_before[p]);
                std::fprintf(fp, "\n# E_micro:");
                for (size_t L = 0; L < E_micro_.size(); ++L)
                    std::fprintf(fp, " E[%s]=%.10f", active_space_->microstate_label(L).c_str(), E_micro_[L]);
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

                active_space_->set_n_fon_vector(fon_before);
            } else {
                outfile->Printf("  [LANDSCAPE] iter=%d WARNING: could not open %s\n", iteration_, fn.c_str());
            }
        }
    }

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

    auto result = solver.solve(obj, fon_before, cfg);

    constexpr double fon_bnd_margin = 1e-8;
    for (int p = 0; p < P; ++p) {
        if (result.fon[p] >= 2.0 - fon_bnd_margin && fon_before[p] < 2.0 - fon_bnd_margin) {
            result.fon[p] = 2.0 - fon_bnd_margin;
        }
        if (result.fon[p] <= fon_bnd_margin && fon_before[p] > fon_bnd_margin) {
            result.fon[p] = fon_bnd_margin;
        }
    }

    active_space_->set_n_fon_vector(result.fon);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [GVB-FON] iter=%d NR_iters=%d FON=(", iteration_, result.nr_iterations);
        for (int p = 0; p < P; ++p)
            outfile->Printf("%.8f%s", result.fon[p], p + 1 < P ? ", " : "");
        outfile->Printf(") prev=(");
        for (int p = 0; p < P; ++p)
            outfile->Printf("%.8f%s", fon_before[p], p + 1 < P ? ", " : "");
        outfile->Printf(")\n");
    }

    // m-FON per-geminal 1D NR mirroring the n-FON block above.
    const int Pm = active_space_->n_m_geminals();
    std::vector<double> m_before(Pm), m_after(Pm);
    if (Pm > 0) {
        // Honor user m-FON floor only when m-geminals actually carry weight
        // (compute_m_weight_derivs non-empty). Mirrors n_mfon_effective in TRAH.
        bool m_fon_effective_gvb = false;
        for (int g = 0; g < Pm; ++g) {
            if (!active_space_->compute_m_weight_derivs(g).empty()) {
                m_fon_effective_gvb = true;
                break;
            }
        }
        const double m_fon_lo_gvb =
            (reks_m_fon_lower_ >= 0.0 && m_fon_effective_gvb) ? reks_m_fon_lower_ : 1e-8;

        std::vector<double> w_configs(active_space_->n_configs(), 0.0);
        for (int K = 0; K < active_space_->n_sa_configs(); ++K)
            w_configs[K] = active_space_->sa_config_weight(K);
        if (active_space_->has_hs())
            w_configs[active_space_->hs_config_index()] = active_space_->hs_weight();

        reks::MicroSolverConfig mcfg;
        mcfg.max_nr_iter = 20;
        mcfg.max_ls_iter = 20;
        mcfg.convergence_tol = 1e-12;
        mcfg.lower_bound = m_fon_lo_gvb;
        mcfg.upper_bound = 2.0 - 1e-8;
        mcfg.min_eigenvalue = 1e-8;
        mcfg.two_pass_ls = true;
        mcfg.debug_level = (reks_debug_ >= 2) ? reks_debug_ : 0;

        m_before = active_space_->get_m_fon_vector();
        std::vector<double> m_next(Pm);
        int m_nr_iters_total = 0;
        for (int g = 0; g < Pm; ++g) {
            auto m_obj = active_space_->build_m_geminal_objective(g, E_micro_, w_configs);
            reks::FONMicroSolver m_solver(1);
            std::vector<double> m_start{
                std::clamp(m_before[g], mcfg.lower_bound, mcfg.upper_bound) };
            auto m_res = m_solver.solve(m_obj, m_start, mcfg);

            double new_m = m_res.fon[0];
            if (new_m >= 2.0 - fon_bnd_margin && m_before[g] < 2.0 - fon_bnd_margin)
                new_m = 2.0 - fon_bnd_margin;
            if (new_m <= m_fon_lo_gvb && m_before[g] > m_fon_lo_gvb)
                new_m = m_fon_lo_gvb;
            m_next[g] = new_m;
            m_nr_iters_total += m_res.nr_iterations;

            // build_m_geminal_objective mutates m_geminals_[g].fon_p; sync.
            active_space_->set_m_fon(g, new_m);
        }
        active_space_->set_m_fon_vector(m_next);
        m_after = m_next;

        if (reks_debug_ >= 1) {
            outfile->Printf("  [GVB-FON] iter=%d m-NR_iters=%d m-FON=(", iteration_, m_nr_iters_total);
            for (int g = 0; g < Pm; ++g)
                outfile->Printf("%.8f%s", m_after[g], g + 1 < Pm ? ", " : "");
            outfile->Printf(") m-prev=(");
            for (int g = 0; g < Pm; ++g)
                outfile->Printf("%.8f%s", m_before[g], g + 1 < Pm ? ", " : "");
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
            const auto& uu = active_space_->unit(p);
            int i_idx = active_mo_indices_[uu.orbitals[0]];
            int j_idx = active_mo_indices_[uu.orbitals[1]];
            for (int row = 0; row < nso_; ++row) {
                double tmp = Ca_->get(row, i_idx);
                Ca_->set(row, i_idx, Ca_->get(row, j_idx));
                Ca_->set(row, j_idx, tmp);
            }
            new_fon[p] = 2.0 - new_fon[p];
            gvb_diis_had_swaps_ = true;

            // Mirror swap on any m-geminal sharing this pair (OSS asymmetric).
            const int n_mg = active_space_->n_m_geminals();
            for (int g = 0; g < n_mg; ++g) {
                const auto& mg = active_space_->m_geminal(g);
                const int o0 = mg.orbitals[0];
                const int o1 = mg.orbitals[1];
                if ((o0 == uu.orbitals[0] && o1 == uu.orbitals[1]) ||
                    (o0 == uu.orbitals[1] && o1 == uu.orbitals[0])) {
                    const double m_new = 2.0 - mg.fon_p;
                    active_space_->set_m_fon(g, m_new);
                    if (reks_debug_ >= 1) {
                        outfile->Printf("  [GVB-FON] iter=%d m-geminal %d synced (m -> %.6f) with pair %d swap\n",
                                        iteration_, g, m_new, p);
                    }
                }
            }
        }
    }
    active_space_->set_n_fon_vector(new_fon);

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
    if (iteration_ <= 1) {
        outfile->Printf("  [READ_DBG] form_D iter=%d: C_occ cols=%d  nalphapi_[0]=%d  Ncore+n_active=%d\n",
                        iteration_, C_occ_cache_->colspi()[0], nalphapi_[0],
                        Ncore_ + active_space_->n_orbitals());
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

    // 1.5. Apply orbital localization (once only)
    //      Localize on first iteration to establish GVB pair structure.
    //      Coupling operator F_pq maintains orbital identity during subsequent SCF.
    if (localization_type_ != "NONE" && !localization_done_) {
        localize_active_space();
    }

    // 2. Build REKS-specific base densities from current Ca_
    dispatch_build_base_densities();

    // form_G() owns the FON dispatch and refreshes C_micro_ each iteration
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
    dispatch_build_sa_focks();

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
        auto fon_vec = active_space_->get_n_fon_vector();
        auto fon_grad = dispatch_target_gradient(E_micro_);
        auto fon_hess = dispatch_target_hessian(E_micro_);
        int np = active_space_->n_n_geminals();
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

    populate_convergence_state();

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
        int n_fon = active_space_->n_n_geminals();
        outfile->Printf("  [READ_DBG] form_F entry: iter=%d sad_=%d guess_Ca_=%s\n",
                        iteration_, sad_ ? 1 : 0, guess_Ca_ ? "SET" : "nullptr");
        outfile->Printf("  [READ_DBG]   nalphapi_[0]=%d nbetapi_[0]=%d\n", nalphapi_[0], nbetapi_[0]);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        for (size_t i = 0; i < E_micro_.size() && i < 8; ++i)
            outfile->Printf(" E[%s]=%.6f", active_space_->microstate_label(i).c_str(), E_micro_[i]);
        if (E_micro_.size() > 8) outfile->Printf(" ...");
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        for (size_t i = 0; i < C_micro_.size() && i < 8; ++i)
            outfile->Printf(" C[%s]=%.6f", active_space_->microstate_label(i).c_str(), C_micro_[i]);
        if (C_micro_.size() > 8) outfile->Printf(" ...");
        outfile->Printf("\n");
        int n_mfon = active_space_->n_m_geminals();
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int k = 0; k < n_fon; ++k) {
            const auto& g = active_space_->n_geminal(k);
            outfile->Printf(" n-FON%d=(%.8f, %.8f)", k, g.fon_p, g.fon_q);
        }
        for (int g = 0; g < n_mfon; ++g) {
            const auto& mg = active_space_->m_geminal(g);
            outfile->Printf(" m-FON%d=(%.8f, %.8f)", g, mg.fon_p, mg.fon_q);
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

    // F_reks: fock_sa_to_macro in MO -> back to AO. The per-L AO->MO Fock
    // transform was folded into build_sa_focks; F_MO_*_sa_[L] is already
    // populated and Ca_fock_transform_ was snapshotted there. F_reks_ zero +
    // lagrangian reset + per-L assembly + symmetrize live in the dispatcher.

    int N = nsopi_[0];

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

        auto g_fon = dispatch_target_gradient(E_micro_);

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
        int n_fon_pgc = active_space_->n_n_geminals();
        auto g_fon_pgc = dispatch_target_gradient(E_micro_);
        bool all_boundary = (n_fon_pgc > 0);
        for (int k = 0; k < n_fon_pgc && all_boundary; ++k) {
            double fon = active_space_->n_geminal(k).fon_p;
            bool at_upper = (fon >= 2.0 - 1e-8) && (g_fon_pgc[k] < 0);
            bool at_lower = (fon <= 1e-8) && (g_fon_pgc[k] > 0);
            if (!at_upper && !at_lower) all_boundary = false;
        }
        for (int ui = 0; ui < active_space_->n_units() && !all_boundary; ++ui) {
            const auto& uu = active_space_->unit(ui);
            if (uu.n_dof <= 1) continue;
            double constraint_fon = uu.n_electrons;
            for (int j = 0; j < uu.n_dof; ++j) constraint_fon -= active_space_->n_geminal(uu.fon_offset + j).fon_p;
            if (constraint_fon <= 1e-8) {
                double g_sum = 0;
                for (int j = 0; j < uu.n_dof; ++j) g_sum += g_fon_pgc[uu.fon_offset + j];
                if (g_sum > 0) all_boundary = true;
            }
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

    // Assemble F_reks_ in MO basis (SA microstates only; SI have C_L=0) and
    // accumulate Lagrange multipliers. Studio path -> director::assemble_F_reks_MO
    // (writes reel_.lagrangians, mirrored to active_space_->lagrangians_).
    // Legacy path -> per-L active_space_->fock_sa_to_macro (writes
    // active_space_->lagrangians_ directly). Symmetrize is inside the dispatch.
    dispatch_assemble_F_reks_MO();

    // Pure-GGA virt-virt: replace F_reks block with RHF Fock to avoid
    // pathological virtual energies from negative microstate weights.
    if (functional_ && functional_->needs_xc() && functional_->is_gga() && functional_->x_alpha() < 0.01) {
        auto F_rhf_AO = std::make_shared<Matrix>("F_rhf_AO", nsopi_, nsopi_);
        F_rhf_AO->copy(H_);
        F_rhf_AO->add(G_);
        auto F_rhf_MO = linalg::triplet(Ca_, F_rhf_AO, Ca_, true, false, false);
        double** Frhf_MO = F_rhf_MO->pointer(0);
        double** Freks = F_reks_->pointer(0);

        int first_virt = active_mo_indices_.back() + 1;
        for (int v1 = first_virt; v1 < N; ++v1) {
            for (int v2 = first_virt; v2 < N; ++v2) {
                Freks[v1][v2] = Frhf_MO[v1][v2];
            }
        }
    }

    if (!F_reks_MO_ || F_reks_MO_->rowdim(0) != F_reks_->rowdim(0) ||
        F_reks_MO_->coldim(0) != F_reks_->coldim(0)) {
        F_reks_MO_ = std::make_shared<Matrix>("F_REKS_MO", nsopi_, nsopi_);
    }
    F_reks_MO_->copy(F_reks_);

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
                n_fon_ref_ = active_space_->get_n_fon_vector();
                m_fon_ref_ = active_space_->get_m_fon_vector();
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
                if (reks_debug_ >= 0) {
                    outfile->Printf(
                        "  [GVB-DIIS] iter=%d SWITCH: %s -> ORBITAL-DIIS (n_kappa=%d)\n",
                        iteration_, use_trah_ ? "TRAH" : "burn-in",
                        static_cast<int>(orbital_diis_cum_kappa_.size()));
                }
            } else if (reks_debug_ >= 0) {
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

        // Pending switch ORBITAL -> CFM (set by limit-cycle detector at the
        // end of the previous iter's ORBITAL form_F branch). Honored at the
        // top of this iter so the rest of form_F runs in CFM mode with a
        // clean DIIS engine. Also rewinds Ca_ to Ca_ref_ (the orbital frame
        // at ORBITAL activation), so CFM resumes from the same starting
        // point pure-CFM would have used at this iter -- otherwise CFM
        // would inherit the cap-saturated rotated state and converge to a
        // different basin.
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
                active_space_->set_n_fon_vector(n_fon_ref_);
            }
            if (!m_fon_ref_.empty()) {
                active_space_->set_m_fon_vector(m_fon_ref_);
            }
            if (reks_debug_ >= 0) {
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
            int M = Ncore_ + static_cast<int>(active_mo_indices_.size());
            auto pair_eris = compute_pair_eris();
            std::vector<double> gamma_aa, gamma_ca;
            compute_gamma_vectors(pair_eris, M, gamma_aa, gamma_ca);

            auto error = orbital_diis_.compute_newton_rotation(
                F_gen_, F_MO_alpha_sa_, F_MO_beta_sa_, C_micro_, active_space_.get(),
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
                if (reks_debug_ >= 0) {
                    double max_abs = 0.0;
                    for (double v : kappa_opt) max_abs = std::max(max_abs, std::abs(v));
                    outfile->Printf("  [ORB-DIIS] iter=%d step cap fired (max=%.4f, streak=%d)\n",
                                    iteration_, max_abs, orbital_diis_cap_streak_);
                }
                if (orbital_diis_cap_streak_ >= 3) {
                    orbital_diis_.reset();
                    orbital_diis_cap_streak_ = 0;
                    if (reks_debug_ >= 0) {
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
                    if (reks_debug_ >= 0) {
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
            auto F_reks_AO = linalg::triplet(SC, F_reks_, SC, false, false, true);
            F_reks_->copy(F_reks_AO);
            Fa_->copy(F_reks_);
            Fb_->copy(Fa_);
        } else {
        // CFM (Muller) GVB-DIIS: F^g + error vector + history.
        int M = Ncore_ + static_cast<int>(active_mo_indices_.size());
        auto pair_eris = compute_pair_eris();
        std::vector<double> gamma_aa, gamma_ca;
        compute_gamma_vectors(pair_eris, M, gamma_aa, gamma_ca);

        auto F_g_MO =
            gvb_diis_.build_multishell_fock(F_gen_, F_reks_MO_, F_MO_alpha_sa_, F_MO_beta_sa_, C_micro_,
                                            active_space_.get(), active_mo_indices_, Ncore_, nmo, gamma_aa, gamma_ca,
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

            auto fon_vec = active_space_->get_n_fon_vector();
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
                if (reks_debug_ >= 0) {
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
        auto F_reks_AO = linalg::triplet(SC, F_reks_, SC, false, false, true);
        F_reks_->copy(F_reks_AO);
        Fa_->copy(F_reks_);
        Fb_->copy(Fa_);
    }

    if (reks_debug_ >= 1) {
        double** Fmo = F_reks_MO_->pointer(0);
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
        int np_local = active_space_->n_units();
        outfile->Printf("  [F_REKS] iter=%d", iteration_);
        for (int p = 0; p < np_local; ++p) {
            const auto& uu = active_space_->unit(p);
            int pp = uu.orbitals[0];
            int qq = uu.orbitals[1];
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
        outfile->Printf("  tr(F_reks_AO) = %15.10f\n", F_reks_->trace());
        outfile->Printf("  tr(F_reks_MO) = %15.10f\n", F_reks_MO_->trace());
        const auto& lagr = active_space_->get_lagrangians();
        for (size_t i = 0; i < lagr.size(); ++i) {
            outfile->Printf("  lagrangian[%zu] = %15.10f\n", i, lagr[i]);
        }

        double** Fmo = F_reks_MO_->pointer(0);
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
    // optimize_m_geminals_post_scf() after SCF convergence.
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
    // when FON is pinned). Safe — DIIS is disabled for REKS.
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
    for (int u = 0; u < active_space_->n_units(); ++u) {
        const auto& uu = active_space_->unit(u);
        if (uu.n_orbitals() >= 2) gvb_pairs.emplace_back(uu.orbitals[0], uu.orbitals[1]);
    }
    double applied_shift = orbital_guard_.pre_diag(Fmo_guard, N, Ncore_, active_mo_indices_, gvb_pairs,
                                                   convergence_state_, reks_debug_, shift);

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
    auto mixing = orbital_guard_.post_diag(Up, eps_raw, N, Ncore_, active_mo_indices_, convergence_state_, reks_debug_);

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

    last_max_active_mixing_ = mixing.max_active_mixing;
    last_max_mixing_target_ = mixing.max_mixing_target;
    last_mixing_is_virtual_ = mixing.mixing_is_virtual;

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
    if (gvb_diis_active_ && diis_formulation_ == DIISFormulation::CFM && F_reks_MO_) {
        // CFM-DIIS Fa_=F^g (artificial diag i*ls); take eps from F_reks projected to
        // new MO basis: F_phys_new = U^T F_reks_MO_ U.
        auto F_phys_new = linalg::triplet(U, F_reks_MO_, U, true, false, false);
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

    // E_SA = sum_L C_L * E_L (C_L = 0 for SI-only microstates).
    int n_sa_micro = n_sa_microstates();
    double E_SA;
    if (studio_active_) {
        sync_fons_to_reel();
        E_SA = reks::director::compute_E_SA(
            studio_, reel_, program_, scf_extras_, E_micro_, C_micro_);
#ifdef REKS_STUDIO_SELFCHECK
        double E_SA_legacy = 0.0;
        for (int L = 0; L < n_sa_micro; ++L) E_SA_legacy += C_micro_[L] * E_micro_[L];
        const double diff = std::fabs(E_SA - E_SA_legacy);
        if (diff > kStudioESATol) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: compute_E_SA mismatch studio=" +
                std::to_string(E_SA) + " legacy=" +
                std::to_string(E_SA_legacy) + " diff=" +
                std::to_string(diff));
        }
#endif
    } else {
        E_SA = 0.0;
        for (int L = 0; L < n_sa_micro; ++L) {
            E_SA += C_micro_[L] * E_micro_[L];
        }
    }

    // SA-decomposed components for the "=> Energetics <=" table.
    // Pure 2e (RHF/UHF convention): Two-Electron_L = 0.5*(Da*Fa+Db*Fb-E_1e_L) - 0.5*tr(D_L*V_xc_L).
    const bool needs_xc = functional_->needs_xc();
    double one_electron_E = 0.0;
    double two_electron_E = 0.0;
    double xc_E = 0.0;
    for (int L = 0; L < n_sa_micro; ++L) {
        double C_L = C_micro_[L];
        if (C_L == 0.0) continue;
        int alpha_idx = dispatch_base_idx(L, /*alpha=*/true);
        int beta_idx  = dispatch_base_idx(L, /*alpha=*/false);
        SharedMatrix Da = base_densities_[alpha_idx];
        SharedMatrix Db = base_densities_[beta_idx];

        double E_1e_L = Da->vector_dot(H_) + Db->vector_dot(H_);
        double E_Fa   = E_Fa_per_L_[L];
        double E_Fb   = E_Fb_per_L_[L];
        double E_2e_L_code = 0.5 * (E_Fa + E_Fb - E_1e_L);

        double tr_D_Vxc = 0.0;
        if (needs_xc && uv_potential_) {
            tr_D_Vxc = tr_D_Vxc_a_per_L_[L] + tr_D_Vxc_b_per_L_[L];
        }
        double E_2e_pure_L = E_2e_L_code - 0.5 * tr_D_Vxc;

        one_electron_E += C_L * E_1e_L;
        two_electron_E += C_L * E_2e_pure_L;
        if (needs_xc) {
            xc_E += C_L * E_xc_sa_[L];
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

/// Update last_computed_dE_ and energy_oscillation_count_ from current E_micro_/C_micro_.
void REKS::print_sa_diagnostics() {
    int n_sa = n_sa_microstates();
    if (n_sa < 2) return;
    if (!active_space_ || E_micro_.empty()) return;

    double E_SA = 0.0;
    for (int L = 0; L < n_sa; ++L) E_SA += C_micro_[L] * E_micro_[L];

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

/// Refresh convergence_state_ for OrbitalGuard from current SCF iteration data.
void REKS::populate_convergence_state() {
    auto& s = convergence_state_;
    int n_sa = n_sa_microstates();

    s.iteration = iteration_;

    s.E_SA = 0.0;
    for (int L = 0; L < n_sa; ++L) s.E_SA += C_micro_[L] * E_micro_[L];
    s.dE = last_computed_dE_;

    // Min pairwise microstate gap.
    s.min_microstate_gap = 1e10;
    for (int i = 0; i < n_sa; ++i) {
        for (int j = i + 1; j < n_sa; ++j) {
            double g = std::abs(E_micro_[i] - E_micro_[j]);
            if (g < s.min_microstate_gap) s.min_microstate_gap = g;
        }
    }

    // eps[first_virt] - eps[last_active] for intrusion check.
    s.active_virtual_gap = 0.0;
    if (epsilon_a_ && !active_mo_indices_.empty()) {
        double* eps = epsilon_a_->pointer(0);
        int nmo = epsilon_a_->dim(0);
        int last_active = active_mo_indices_.back();
        int first_virtual = last_active + 1;
        if (first_virtual < nmo) s.active_virtual_gap = eps[first_virtual] - eps[last_active];
    }

    s.energy_oscillation_count = energy_oscillation_count_;
    s.max_active_mixing = last_max_active_mixing_;
    s.max_mixing_target = last_max_mixing_target_;
    s.mixing_is_virtual = last_mixing_is_virtual_;
}

/// Single-line `[REKS] iter=... E_SA=... dE=... fN=... dfN=... fgapN=... osc=N` for log parsing.
void REKS::print_iteration_diagnostics() {
    int np = active_space_->n_n_geminals();
    int n_sa = n_sa_microstates();

    double E_SA = 0.0;
    for (int L = 0; L < n_sa; ++L) E_SA += C_micro_[L] * E_micro_[L];
    double dE = last_computed_dE_;  // set in print_sa_diagnostics before prev_E_total_ update

    outfile->Printf("  [REKS] iter=%d E_SA=%.14f dE=%+.6e", iteration_, E_SA, dE);

    // FON value + delta vs previous iteration.
    for (int p = 0; p < np; ++p) {
        double fp = active_space_->n_geminal(p).fon_p;
        double prev_fp = (p < static_cast<int>(prev_fon_.size())) ? prev_fon_[p] : fp;
        outfile->Printf(" f%d=%.8f df%d=%+.4e", p, fp, p, fp - prev_fp);
    }

    // Per-unit Fock eigenvalue gap eps[q] - eps[p].
    {
        double* eps = epsilon_a_->pointer(0);
        for (int p = 0; p < np; ++p) {
            const auto& uu = active_space_->unit(p);
            int mo_p = active_mo_indices_[uu.orbitals[0]];
            int mo_q = active_mo_indices_[uu.orbitals[1]];
            outfile->Printf(" fgap%d=%+.6f", p, eps[mo_q] - eps[mo_p]);
        }
    }

    if (energy_oscillation_count_ > 0) outfile->Printf(" osc=%d", energy_oscillation_count_);
    outfile->Printf("\n");

    prev_fon_.resize(np);
    for (int p = 0; p < np; ++p) prev_fon_[p] = active_space_->n_geminal(p).fon_p;
}

SharedMatrix REKS::SI_hamiltonian() const {
    int n = si_result_.n_states;
    auto H = std::make_shared<Matrix>("SI Hamiltonian", n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) H->set(0, i, j, si_result_.hamiltonian[i * n + j]);
    return H;
}

SharedVector REKS::SI_energies() const {
    int n = si_result_.n_states;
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

namespace {
constexpr double kStudioRdmTol            = 1e-12;
constexpr double kStudioNaturalRdmTol     = 1e-12;
constexpr double kStudioNaturalOccTol     = 1e-10;
constexpr double kStudioNaturalOrbitalTol = 1e-10;
}  // namespace

std::vector<double> REKS::dispatch_build_diabatic_RDM(int n_si) const {
    if (!studio_active_) {
        return active_space_->build_diabatic_RDM_tensor(n_si);
    }
    if (current_si_idx_ < 0 ||
        current_si_idx_ >= static_cast<int>(edit_lists_.size())) {
        throw PSIEXCEPTION(
            "REKS Studio dispatch_build_diabatic_RDM: current_si_idx_ out of range (" +
            std::to_string(current_si_idx_) + " vs " +
            std::to_string(edit_lists_.size()) + ")");
    }
    const auto& edit_list = edit_lists_[current_si_idx_];
    if (static_cast<int>(edit_list.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "REKS Studio dispatch_build_diabatic_RDM: edit_list size " +
            std::to_string(edit_list.K_indices.size()) +
            " != n_si " + std::to_string(n_si));
    }

    const_cast<REKS*>(this)->sync_fons_to_reel();
    std::vector<double> rho_studio =
        reks::colorist::diabatic_rdm(studio_, reel_, edit_list);

#ifdef REKS_STUDIO_SELFCHECK
    {
        auto rho_legacy = active_space_->build_diabatic_RDM_tensor(n_si);
        if (rho_legacy.size() != rho_studio.size()) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: diabatic_rdm size mismatch (studio=" +
                std::to_string(rho_studio.size()) + " legacy=" +
                std::to_string(rho_legacy.size()) + ")");
        }
        for (size_t k = 0; k < rho_studio.size(); ++k) {
            const double diff = std::fabs(rho_studio[k] - rho_legacy[k]);
            if (diff > kStudioRdmTol) {
                throw PSIEXCEPTION(
                    "REKS Studio selfcheck: diabatic_rdm mismatch at flat-index " +
                    std::to_string(k) + " studio=" +
                    std::to_string(rho_studio[k]) + " legacy=" +
                    std::to_string(rho_legacy[k]) + " diff=" +
                    std::to_string(diff));
            }
        }
    }
#endif
    return rho_studio;
}

std::vector<double> REKS::dispatch_compute_cross_state_RDM(
    const reks::REKSActiveSpace::SIResult& sir) const {
    if (!studio_active_) {
        return active_space_->compute_cross_state_RDM(sir);
    }
    if (sir.n_states < 1) return {};
    if (current_si_idx_ < 0 ||
        current_si_idx_ >= static_cast<int>(edit_lists_.size())) {
        throw PSIEXCEPTION(
            "REKS Studio dispatch_compute_cross_state_RDM: current_si_idx_ out of range");
    }
    const auto& edit_list = edit_lists_[current_si_idx_];

    const_cast<REKS*>(this)->sync_fons_to_reel();
    std::vector<double> rho_studio =
        reks::colorist::adiabatic_rdm(studio_, reel_, edit_list, sir);

#ifdef REKS_STUDIO_SELFCHECK
    {
        // Isolate codegen drift: compare diabatic tensors first. If they agree,
        // any adiabatic mismatch is from sir.coeffs noise (null-space, near
        // degeneracies). If diabatic disagrees, this is a formula divergence
        // between Studio's compute_RDM_block and legacy's fill_diabatic_RDM.
        const int n_si = sir.n_states;
        const int N_act = studio_.data->n_active_orbitals;
        const size_t N2 = static_cast<size_t>(N_act) * N_act;

        auto rho_diab_studio =
            reks::colorist::diabatic_rdm(studio_, reel_, edit_list);
        auto rho_diab_legacy = active_space_->build_diabatic_RDM_tensor(n_si);
        double max_diab_diff = 0.0;
        size_t max_diab_k = 0;
        for (size_t k = 0; k < rho_diab_studio.size(); ++k) {
            const double diff = std::fabs(rho_diab_studio[k] - rho_diab_legacy[k]);
            if (diff > max_diab_diff) { max_diab_diff = diff; max_diab_k = k; }
        }
        if (max_diab_diff > kStudioRdmTol) {
            const size_t KL = max_diab_k / N2;
            const size_t pq = max_diab_k % N2;
            char buf[320];
            std::snprintf(buf, sizeof(buf),
                "REKS Studio selfcheck: diabatic_rdm mismatch (K,L)=(%zu,%zu) "
                "(p,q)=(%zu,%zu) studio=%.16g legacy=%.16g diff=%.3e",
                KL / n_si, KL % n_si, pq / N_act, pq % N_act,
                rho_diab_studio[max_diab_k], rho_diab_legacy[max_diab_k],
                max_diab_diff);
            throw PSIEXCEPTION(std::string(buf));
        }

        auto rho_legacy = active_space_->compute_cross_state_RDM(sir);
        if (rho_legacy.size() != rho_studio.size()) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: adiabatic_rdm size mismatch (studio=" +
                std::to_string(rho_studio.size()) + " legacy=" +
                std::to_string(rho_legacy.size()) + ")");
        }
        // Skip rho_adiab[I, J] blocks where I or J is a null-space artifact:
        // their eigenvectors are noise from the Tikhonov regularization, so
        // the contraction sum c_I^K c_J^L * rho_diab[K, L] amplifies tiny H
        // perturbations to O(1) noise that is not physically meaningful.
        double max_diff = 0.0;
        size_t max_k = 0;
        for (size_t k = 0; k < rho_studio.size(); ++k) {
            const size_t IJ = k / N2;
            const int I = static_cast<int>(IJ / n_si);
            const int J = static_cast<int>(IJ % n_si);
            if (!sir.is_physical(I) || !sir.is_physical(J)) continue;
            const double diff = std::fabs(rho_studio[k] - rho_legacy[k]);
            if (diff > max_diff) { max_diff = diff; max_k = k; }
        }
        if (max_diff > kStudioRdmTol) {
            char buf[320];
            const size_t IJ = max_k / N2;
            const size_t pq = max_k % N2;
            std::snprintf(buf, sizeof(buf),
                "REKS Studio selfcheck: adiabatic_rdm mismatch (I,J)=(%zu,%zu)"
                " (p,q)=(%zu,%zu) studio=%.16g legacy=%.16g diff=%.3e",
                IJ / n_si, IJ % n_si, pq / N_act, pq % N_act,
                rho_studio[max_k], rho_legacy[max_k], max_diff);
            throw PSIEXCEPTION(std::string(buf));
        }
    }
#endif
    return rho_studio;
}

reks::REKSActiveSpace::StateNaturalOrbitals
REKS::dispatch_compute_state_natural_orbitals(
    const reks::REKSActiveSpace::SIResult& sir) const {
    if (!studio_active_) {
        return active_space_->compute_state_natural_orbitals(sir);
    }
    if (sir.n_states < 1) return {};
    if (current_si_idx_ < 0 ||
        current_si_idx_ >= static_cast<int>(edit_lists_.size())) {
        throw PSIEXCEPTION(
            "REKS Studio dispatch_compute_state_natural_orbitals: "
            "current_si_idx_ out of range");
    }
    const auto& edit_list = edit_lists_[current_si_idx_];

    const_cast<REKS*>(this)->sync_fons_to_reel();
    auto nos_studio =
        reks::lab_tech::naturals(studio_, reel_, edit_list, sir);

#ifdef REKS_STUDIO_SELFCHECK
    {
        auto nos_legacy = active_space_->compute_state_natural_orbitals(sir);
        if (nos_legacy.n_states != nos_studio.n_states ||
            nos_legacy.n_active != nos_studio.n_active) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: state_natural_orbitals shape mismatch");
        }
        if (nos_legacy.rdm.size() != nos_studio.rdm.size()) {
            throw PSIEXCEPTION(
                "REKS Studio selfcheck: state_natural_orbitals rdm size mismatch");
        }
        // Per-state quantities for null-space adiabatic states are noise from
        // the Tikhonov regularization (eigenvectors are random in null-space);
        // compare only physical states.
        const int n_si = nos_studio.n_states;
        const int N    = nos_studio.n_active;
        const size_t N2 = static_cast<size_t>(N) * N;
        for (int k = 0; k < n_si; ++k) {
            if (!sir.is_physical(k)) continue;
            const size_t rdm_off = static_cast<size_t>(k) * N2;
            for (size_t pq = 0; pq < N2; ++pq) {
                const size_t idx = rdm_off + pq;
                const double diff = std::fabs(nos_studio.rdm[idx] - nos_legacy.rdm[idx]);
                if (diff > kStudioNaturalRdmTol) {
                    throw PSIEXCEPTION(
                        "REKS Studio selfcheck: state_natural rho mismatch state=" +
                        std::to_string(k) + " (p,q)=(" +
                        std::to_string(pq / N) + "," + std::to_string(pq % N) + ") studio=" +
                        std::to_string(nos_studio.rdm[idx]) + " legacy=" +
                        std::to_string(nos_legacy.rdm[idx]) + " diff=" +
                        std::to_string(diff));
                }
            }
            const size_t occ_off = static_cast<size_t>(k) * N;
            for (int alpha = 0; alpha < N; ++alpha) {
                const size_t idx = occ_off + alpha;
                const double diff =
                    std::fabs(nos_studio.occupations[idx] - nos_legacy.occupations[idx]);
                if (diff > kStudioNaturalOccTol) {
                    throw PSIEXCEPTION(
                        "REKS Studio selfcheck: state_natural occupations mismatch state=" +
                        std::to_string(k) + " alpha=" + std::to_string(alpha) + " studio=" +
                        std::to_string(nos_studio.occupations[idx]) + " legacy=" +
                        std::to_string(nos_legacy.occupations[idx]) + " diff=" +
                        std::to_string(diff));
                }
            }
            // Eigenvector signs are arbitrary; compare per-column magnitudes.
            for (int alpha = 0; alpha < N; ++alpha) {
                double dot = 0.0;
                for (int p = 0; p < N; ++p) {
                    const double s = nos_studio.orbitals[
                        static_cast<size_t>(k) * N2 + p * N + alpha];
                    const double l = nos_legacy.orbitals[
                        static_cast<size_t>(k) * N2 + p * N + alpha];
                    dot += s * l;
                }
                const double diff = std::fabs(1.0 - std::fabs(dot));
                if (diff > kStudioNaturalOrbitalTol) {
                    throw PSIEXCEPTION(
                        "REKS Studio selfcheck: state_natural orbital column k=" +
                        std::to_string(k) + " alpha=" +
                        std::to_string(alpha) + " |dot|=" +
                        std::to_string(std::fabs(dot)) + " (expect 1)");
                }
            }
        }
    }
#endif
    return nos_studio;
}

REKS::SIProperties REKS::compute_state_properties() const {
    timer_on("REKS: compute_state_properties");
    ScopedStage _ss_csp(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "state_properties");
    SIProperties out;

    // RDM-based path requires diabatic-RDM codegen support.
    if (si_result_.n_states < 1 || si_result_.coeffs.empty()) {
        timer_off("REKS: compute_state_properties");
        return out;
    }
    if (!active_space_->has_diabatic_rdm()) {
        timer_off("REKS: compute_state_properties");
        return out;
    }

    const int n_si    = si_result_.n_states;
    const int N_act   = active_space_->n_orbitals();
    const int n_pairs = n_si * (n_si - 1) / 2;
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

    // AO -> MO dipole. Must use Ca_fock_transform_ (same MOs as F_MO / active_mo_indices_).
    auto C = Ca_fock_transform_ ? Ca_fock_transform_ : Ca_;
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
        dispatch_compute_cross_state_RDM(si_result_);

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

    // c^T S c per state -- null-space gate (~0 = Tikhonov artifact, ~1 = physical).
    std::vector<double> cTSc(n_si, 0.0);
    {
        const auto& S = si_result_.overlap;
        const auto& c = si_result_.coeffs;
        std::vector<double> Sc(n_si);
        for (int I = 0; I < n_si; ++I) {
            std::fill(Sc.begin(), Sc.end(), 0.0);
            for (int K = 0; K < n_si; ++K)
                for (int L = 0; L < n_si; ++L)
                    Sc[K] += S[K * n_si + L] * c[I * n_si + L];
            for (int K = 0; K < n_si; ++K)
                cTSc[I] += c[I * n_si + K] * Sc[K];
        }
    }

    // --- Output buffers ---
    out.perm_dipole.assign(n_si, {0.0, 0.0, 0.0});
    out.trans_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
    out.osc_str.assign(n_pairs, 0.0);

    auto contract_axis = [&](int I, int J, int axis) -> double {
        const double* blk = &rho_adiab[(static_cast<size_t>(I) * n_si + J) * N2];
        double s = 0.0;
        for (size_t pq = 0; pq < N2; ++pq) s += blk[pq] * d_act[axis][pq];
        return s;
    };

    constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

    // Permanent dipoles: mu_nuc + mu_core + Tr[rho^(II) d_active]; null-space rows -> NaN.
    for (int I = 0; I < n_si; ++I) {
        if (std::abs(cTSc[I]) < 0.5) {
            out.perm_dipole[I] = {NaN, NaN, NaN};
            continue;
        }
        for (int axis = 0; axis < 3; ++axis)
            out.perm_dipole[I][axis] =
                mu_nuc[axis] + mu_core[axis] + contract_axis(I, I, axis);
    }

    // Transition dipoles + oscillator strengths.
    int idx = 0;
    for (int I = 0; I < n_si; ++I) {
        for (int J = I + 1; J < n_si; ++J) {
            if (std::abs(cTSc[I]) < 0.5 || std::abs(cTSc[J]) < 0.5) {
                out.trans_dipole[idx] = {NaN, NaN, NaN};
                out.osc_str[idx]      = NaN;
            } else {
                for (int axis = 0; axis < 3; ++axis)
                    out.trans_dipole[idx][axis] = contract_axis(I, J, axis);
                double dE  = si_result_.energies[J] - si_result_.energies[I];
                double mu2 = 0.0;
                for (int a = 0; a < 3; ++a)
                    mu2 += out.trans_dipole[idx][a] * out.trans_dipole[idx][a];
                out.osc_str[idx] = (2.0 / 3.0) * dE * mu2;
            }
            ++idx;
        }
    }

    timer_off("REKS: compute_state_properties");
    _ss_csp.release();
    if (reks_debug_ >= 1) log_post_scf_summary_("state_properties");
    return out;
}

void REKS::print_state_properties_header(int K) const {
    const std::string method_label = active_space_->get_method_label();
    outfile->Printf("\n  ==> %s State Properties (K=%d) <==\n\n",
                    method_label.c_str(), K);
}

void REKS::print_state_dipoles(const SIProperties& props, int K) const {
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
            double dE = si_result_.energies[J] - si_result_.energies[I];
            outfile->Printf("      S%d -> S%-6d %12.5f %12.4f\n", I, J, props.osc_str[idx],
                            dE * pc_hartree2ev);
            idx++;
        }
    }
    outfile->Printf("    --------------------\n");
    outfile->Printf("\n");
}

void REKS::register_si_wfn_variables(int K,
                                     const reks::REKSActiveSpace::SIResult& sir,
                                     const SIProperties& props,
                                     bool primary_alias) {
    // Per-module key "<BASE> K=<K>"; primary_alias also aliases the bare base name.
    // Names must not end with "DIPOLE" (Psi4 reshapes to (3,)) -- use "DIPOLES".
    const std::string suf = " K=" + std::to_string(K);
    const int n = sir.n_states;
    if (n < 1) return;

    auto record = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(base + suf, M);
        if (primary_alias) set_array_variable(base, M);
    };

    // --- SI eigensystem ---
    auto E = std::make_shared<Matrix>("SSR ENERGIES" + suf, 1, n);
    for (int i = 0; i < n; ++i) E->set(0, 0, i, sir.energies[i]);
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

    // --- State properties ---
    {
        auto pdm = std::make_shared<Matrix>("SSR PERMANENT DIPOLES" + suf, n, 3);
        for (int I = 0; I < n; ++I)
            for (int a = 0; a < 3; ++a)
                pdm->set(0, I, a, props.perm_dipole[I][a] * pc_dipmom_au2debye);
        record("SSR PERMANENT DIPOLES", pdm);
    }

    const int n_pairs = n * (n - 1) / 2;
    if (n_pairs > 0) {
        auto tdm = std::make_shared<Matrix>("SSR TRANSITION DIPOLES" + suf, n_pairs, 3);
        for (int idx = 0; idx < n_pairs; ++idx)
            for (int a = 0; a < 3; ++a) tdm->set(0, idx, a, props.trans_dipole[idx][a]);
        record("SSR TRANSITION DIPOLES", tdm);

        auto osc = std::make_shared<Matrix>("SSR OSCILLATOR STRENGTHS" + suf, n, n);
        int idx = 0;
        for (int I = 0; I < n; ++I)
            for (int J = I + 1; J < n; ++J) {
                osc->set(0, I, J, props.osc_str[idx]);
                osc->set(0, J, I, props.osc_str[idx]);
                ++idx;
            }
        record("SSR OSCILLATOR STRENGTHS", osc);
    }

    if (n > 1) {
        auto ddm = std::make_shared<Matrix>("SSR DIFFERENCE DIPOLES" + suf, n - 1, 3);
        for (int I = 1; I < n; ++I)
            for (int a = 0; a < 3; ++a)
                ddm->set(0, I - 1, a,
                        (props.perm_dipole[I][a] - props.perm_dipole[0][a]) * pc_dipmom_au2debye);
        record("SSR DIFFERENCE DIPOLES", ddm);
    }

    // Cross-state diabatic 1-RDM rho^(KL): rows K*n_si+L, cols p*N_act+q.
    // Off-diag from codegen fill_diabatic_RDM, diagonal from microstate occupations.
    if (active_space_->has_diabatic_rdm()) {
        const int N_act = active_space_->n_orbitals();
        ScopedStage _ss_bdr(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "build_diabatic_rdm");
        std::vector<double> rho_diab =
            dispatch_build_diabatic_RDM(n);
        const size_t N2 = static_cast<size_t>(N_act) * N_act;
        auto rho_mat = std::make_shared<Matrix>(
            "SSR ONE-RDM DIABATIC" + suf, n * n, N_act * N_act);
        for (int KL = 0; KL < n * n; ++KL)
            for (size_t pq = 0; pq < N2; ++pq)
                rho_mat->set(0, KL, static_cast<int>(pq),
                             rho_diab[static_cast<size_t>(KL) * N2 + pq]);
        record("SSR ONE-RDM DIABATIC", rho_mat);
    }

    // Path B MOs (Ca_fock_transform_) + Ncore -- exposed for external re-derivation.
    {
        auto C_path_b = Ca_fock_transform_ ? Ca_fock_transform_ : Ca_;
        record("REKS C PATH B", C_path_b);
        auto ncore_mat = std::make_shared<Matrix>("REKS NCORE" + suf, 1, 1);
        ncore_mat->set(0, 0, 0, static_cast<double>(Ncore_));
        record("REKS NCORE", ncore_mat);
    }

    // PostSCF n-FON/m-FON for this SI module (scheme>0). Bare "REKS FON"/"REKS M_FON"
    // belong to the SA scheme=0 vector; K-suffixed entries carry optimized PostSCF FONs
    // plus META rows (scheme / orb_p / orb_q) for external readers.
    if (active_space_) {
        const int n_fon = active_space_->n_n_geminals();
        if (n_fon > 0) {
            auto fon_si = std::make_shared<Matrix>("REKS FON" + suf, 1, n_fon);
            auto fon_si_meta = std::make_shared<Matrix>("REKS FON META" + suf, 3, n_fon);
            for (int g = 0; g < n_fon; ++g) {
                const auto& gem = active_space_->n_geminal(g);
                fon_si->set(0, 0, g, gem.fon_p);
                fon_si_meta->set(0, 0, g, static_cast<double>(gem.scheme));
                fon_si_meta->set(0, 1, g, static_cast<double>(gem.orbitals[0]));
                fon_si_meta->set(0, 2, g, static_cast<double>(gem.orbitals[1]));
            }
            set_array_variable("REKS FON" + suf, fon_si);
            set_array_variable("REKS FON META" + suf, fon_si_meta);
        }
        const int n_mfon = active_space_->n_m_geminals();
        if (n_mfon > 0) {
            auto m_fon_si = std::make_shared<Matrix>("REKS M_FON" + suf, 1, n_mfon);
            auto m_fon_si_meta = std::make_shared<Matrix>("REKS M_FON META" + suf, 3, n_mfon);
            for (int g = 0; g < n_mfon; ++g) {
                const auto& gem = active_space_->m_geminal(g);
                m_fon_si->set(0, 0, g, gem.fon_p);
                m_fon_si_meta->set(0, 0, g, static_cast<double>(gem.scheme));
                m_fon_si_meta->set(0, 1, g, static_cast<double>(gem.orbitals[0]));
                m_fon_si_meta->set(0, 2, g, static_cast<double>(gem.orbitals[1]));
            }
            set_array_variable("REKS M_FON" + suf, m_fon_si);
            set_array_variable("REKS M_FON META" + suf, m_fon_si_meta);
        }
    }
}

// State-resolved natural orbitals: compute -> print -> register (mirrors SIProperties).

reks::REKSActiveSpace::StateNaturalOrbitals
REKS::compute_state_natural() const {
    timer_on("REKS: compute_state_natural");
    ScopedStage _ss_csn(reks_debug_ >= 1 ? &post_scf_times_ : nullptr, "state_natural");
    if (si_result_.n_states < 1 || !active_space_) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    if (!active_space_->has_diabatic_rdm()) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    auto result = dispatch_compute_state_natural_orbitals(si_result_);
    timer_off("REKS: compute_state_natural");
    _ss_csn.release();
    if (reks_debug_ >= 1) log_post_scf_summary_("state_natural");
    return result;
}

void REKS::print_state_natural(
    const reks::REKSActiveSpace::StateNaturalOrbitals& nos, int K) const {
    const int n_si = nos.n_states;
    const int N    = nos.n_active;
    if (n_si < 1 || N < 1) return;

    auto labels = active_space_->get_orbital_labels();
    auto names  = active_space_->get_si_config_names();
    const std::string method_label = active_space_->get_method_label();

    // Block boundary width tied to widest content row in this section:
    //  Table A row = 31 char label + n_si * 14 per coeff cell.
    //  Cap at kSIBlockColumns columns per block so REKS(4,4)-18SI fits and
    //  REKS(6,6)-27SI wraps onto a second block.
    const int ncol_si = std::min(n_si, reks::REKSActiveSpace::kSIBlockColumns);
    const int frame_w = std::max(60, 31 + ncol_si * 14);
    const std::string heq(static_cast<size_t>(frame_w), '=');
    const std::string hdh(static_cast<size_t>(frame_w), '-');

    outfile->Printf("\n  %s\n", heq.c_str());
    outfile->Printf("    SSR Natural Occupations / Orbitals (unrelaxed)  K=%d  %s\n",
                    K, method_label.c_str());
    outfile->Printf("  %s\n", hdh.c_str());

    // Table A: full SI eigenvector composition (full audit trail; the >5% subset
    // is already printed by diagonalize_hamiltonian).
    if (!si_result_.coeffs.empty() &&
        static_cast<int>(si_result_.coeffs.size()) == n_si * n_si) {
        outfile->Printf("\n    Table A: SI eigenvector composition (full)\n");
        outfile->Printf("    ------------------------------------------\n");

        // Sized so 18SI fits as one block; 27SI wraps to (18 + 9).
        const int ncol = std::max(1, reks::REKSActiveSpace::kSIBlockColumns);
        const int nblocks = (n_si + ncol - 1) / ncol;
        for (int b = 0; b < nblocks; ++b) {
            const int j0 = b * ncol;
            const int j1 = std::min(j0 + ncol, n_si);
            outfile->Printf("      %-3s  %-20s", "k", "E_k (Ha)");
            for (int J = j0; J < j1; ++J) {
                const std::string nm =
                    (J < static_cast<int>(names.size())) ? names[J] : "cfg" + std::to_string(J);
                outfile->Printf("  %12s", nm.c_str());
            }
            outfile->Printf("\n");
            for (int k = 0; k < n_si; ++k) {
                const double E_k =
                    (k < static_cast<int>(si_result_.energies.size())) ? si_result_.energies[k] : 0.0;
                outfile->Printf("      %-3d  %+20.12f", k, E_k);
                for (int J = j0; J < j1; ++J) {
                    outfile->Printf("  %+12.6f", si_result_.coeffs[k * n_si + J]);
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
    for (int k = 0; k < n_si; ++k) {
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
                const std::string lab =
                    (p < static_cast<int>(labels.size())) ? labels[p] : "?";
                outfile->Printf("  %+8.4f %-2s", cpa, lab.c_str());
            }
            outfile->Printf("\n");
        }
    }
    outfile->Printf("    --------------------------------------------\n");

    // Pre-diagonalization rho^(k) and diabatic rho^(IJ) dump.
    if (reks_debug_ >= 2) {
        outfile->Printf("\n  [DEBUG rho^(k) before diag, K=%d]\n", K);
        for (int k = 0; k < n_si; ++k) {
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
        std::vector<double> rho_diab =
            dispatch_build_diabatic_RDM(n_si);
        const size_t N2 = static_cast<size_t>(N) * N;
        for (int I = 0; I < n_si; ++I) {
            for (int J = 0; J < n_si; ++J) {
                const double* blk =
                    &rho_diab[(static_cast<size_t>(I) * n_si + J) * N2];
                double bmax = 0.0;
                for (size_t pq = 0; pq < N2; ++pq)
                    bmax = std::max(bmax, std::abs(blk[pq]));
                if (bmax < 1.0e-14) continue;
                const std::string nI =
                    (I < static_cast<int>(names.size())) ? names[I] : "cfg" + std::to_string(I);
                const std::string nJ =
                    (J < static_cast<int>(names.size())) ? names[J] : "cfg" + std::to_string(J);
                outfile->Printf("    rho^[%s,%s]:\n", nI.c_str(), nJ.c_str());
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
    const double n_act_e = static_cast<double>(active_space_->n_electrons());
    for (int k = 0; k < n_si; ++k) {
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
    outfile->Printf("  End of %s SSR output.\n", method_label.c_str());
    outfile->Printf("  %s\n\n", heq.c_str());
}

void REKS::register_natural_wfn_variables(
    int K,
    const reks::REKSActiveSpace::StateNaturalOrbitals& nos,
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
    auto C_full = Ca_fock_transform_ ? Ca_fock_transform_ : Ca_;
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
    if (!Ca_fock_transform_) return;

    const int nao = Ca_->nrow();
    const int nmo = Ca_->ncol();
    double** Cp = Ca_->pointer(0);
    double** Cp_fock = Ca_fock_transform_->pointer(0);

    int act_min = active_mo_indices_[0], act_max = active_mo_indices_[0];
    for (int idx : active_mo_indices_) {
        act_min = std::min(act_min, idx);
        act_max = std::max(act_max, idx);
    }
    const int mo_lo = std::max(0, act_min - 4);
    const int mo_hi = std::min(nmo - 1, act_max + 4);
    const int nshow = mo_hi - mo_lo + 1;

    outfile->Printf("\n  [MO-CONSISTENCY] Ca_ (post form_C) vs Ca_fock_transform_ (used for F_MO / SI):\n");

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
    if (!F_reks_MO_) return;

    const int nmo = F_reks_MO_->ncol();
    double** Fp = F_reks_MO_->pointer(0);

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

void REKS::print_si_hamiltonian_overlap() const {
    if (si_result_.hamiltonian.empty()) return;
    const int nsi = si_result_.n_states;
    if (nsi <= 0) return;

    active_space_->print_si_matrix("Pre-diagonalization SI Hamiltonian",
                                   si_result_.hamiltonian, nsi);
    if (!si_result_.overlap.empty()) {
        active_space_->print_si_matrix("SI Overlap S", si_result_.overlap, nsi);
    }
}

void REKS::print_fon_table() const {
    const int n_active = static_cast<int>(active_mo_indices_.size());
    if (n_active <= 0 || !epsilon_a_) return;

    const auto orb_letters = active_space_->get_orbital_labels();

    // Distinct Geminal::scheme tags in n_geminals_, in first-seen order. Each
    // tag is one scheme to display; pairs and FONs come from n_geminals_ /
    // m_geminals_ filtered on the tag.
    std::vector<int> scheme_tags;
    for (int g = 0; g < active_space_->n_n_geminals(); ++g) {
        const int tag = active_space_->n_geminal(g).scheme;
        if (std::find(scheme_tags.begin(), scheme_tags.end(), tag) == scheme_tags.end()) {
            scheme_tags.push_back(tag);
        }
    }

    auto orb_letter = [&](int p) {
        return (p >= 0 && p < static_cast<int>(orb_letters.size()))
                   ? orb_letters[p]
                   : std::string(1, static_cast<char>('a' + p));
    };
    auto pair_partition_label = [&](int tag) {
        std::string out;
        bool first = true;
        for (int g = 0; g < active_space_->n_n_geminals(); ++g) {
            const auto& gem = active_space_->n_geminal(g);
            if (gem.scheme != tag) continue;
            if (!first) out += " & ";
            out += "(" + orb_letter(gem.orbitals[0]) + "," + orb_letter(gem.orbitals[1]) + ")";
            first = false;
        }
        return out;
    };

    // Geminal -> FONs by orbital position, filtered to the requested scheme tag.
    // `filled[k]` flags orbitals that participate in any pair of the scheme.
    enum class GeminalLayer { N, M };
    auto build_fon = [&](GeminalLayer layer, int tag) {
        std::vector<double> fon(n_active, 0.0);
        std::vector<int> filled(n_active, 0);
        const int n_gem = (layer == GeminalLayer::N)
                              ? active_space_->n_n_geminals()
                              : active_space_->n_m_geminals();
        for (int g = 0; g < n_gem; ++g) {
            const auto& gem = (layer == GeminalLayer::N)
                                  ? active_space_->n_geminal(g)
                                  : active_space_->m_geminal(g);
            if (gem.scheme != tag) continue;
            const int p = gem.orbitals[0];
            const int q = gem.orbitals[1];
            if (p < 0 || p >= n_active || q < 0 || q >= n_active) continue;
            fon[p] = gem.fon_p;
            fon[q] = gem.fon_q;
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

    // One header line per scheme tag present in n_geminals_.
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
        const std::string& lab = (k < static_cast<int>(orb_letters.size()))
                                     ? orb_letters[k]
                                     : std::string(1, static_cast<char>('a' + k));
        outfile->Printf(" %10s ", lab.c_str());
    }
    outfile->Printf("\n");

    // One n-FON / m-FON pair of rows per scheme tag.
    const bool have_m = active_space_->n_m_geminals() > 0;
    for (int tag : scheme_tags) {
        {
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
        if (have_m) {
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

void REKS::localize_active_space() {
    if (localization_type_ == "NONE") return;

    // Single unit: no pair-assignment ambiguity, localization is meaningless.
    if (active_space_->n_units() < 2) return;

    int n_active = active_space_->n_orbitals();
    int nso = Ca_->rowspi()[0];

    if (!localization_header_printed_) {
        outfile->Printf("\n  === REKS Active Space Localization ===\n");
        outfile->Printf("  Method: %s\n", localization_type_.c_str());
        outfile->Printf("  Active orbitals: %d (indices:", n_active);
        for (int i = 0; i < n_active; i++) {
            outfile->Printf(" %d", active_mo_indices_[i]);
        }
        outfile->Printf(")\n");
        localization_header_printed_ = true;
    }

    auto C_active = std::make_shared<Matrix>("C_active", nso, n_active);
    double** Cp = Ca_->pointer();
    double** Cap = C_active->pointer();
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        for (int mu = 0; mu < nso; mu++) {
            Cap[mu][i] = Cp[mu][mo_idx];
        }
    }

    int n_units_loc = active_space_->n_units();

    if (n_units_loc >= 2) {
        // Localize occ and virt separately, then pair by spatial proximity.
        // active_mo_indices_: first n_units = occupied, last n_units = virtual.
        auto C_occ = std::make_shared<Matrix>("C_occ", nso, n_units_loc);
        auto C_vir = std::make_shared<Matrix>("C_vir", nso, n_units_loc);
        double** Cocc = C_occ->pointer();
        double** Cvir = C_vir->pointer();

        for (int mu = 0; mu < nso; mu++) {
            for (int i = 0; i < n_units_loc; i++) {
                Cocc[mu][i] = Cap[mu][i];
                Cvir[mu][i] = Cap[mu][n_units_loc + i];
            }
        }

        // Localize occupied
        auto loc_occ = Localizer::build(localization_type_, basisset_, C_occ);
        loc_occ->set_convergence(1e-8);
        loc_occ->set_maxiter(50);
        loc_occ->set_print(0);
        loc_occ->localize();
        auto L_occ = loc_occ->L();
        double** Locc = L_occ->pointer();

        // Localize virtual
        auto loc_vir = Localizer::build(localization_type_, basisset_, C_vir);
        loc_vir->set_convergence(1e-8);
        loc_vir->set_maxiter(50);
        loc_vir->set_print(0);
        loc_vir->localize();
        auto L_vir = loc_vir->L();
        double** Lvir = L_vir->pointer();

        // Compute 3D centroids for each localized orbital
        auto mints = std::make_shared<MintsHelper>(basisset_);
        std::vector<SharedMatrix> dipole = mints->ao_dipole();

        std::vector<std::array<double, 3>> occ_cents(n_units_loc, {0.0, 0.0, 0.0});
        std::vector<std::array<double, 3>> vir_cents(n_units_loc, {0.0, 0.0, 0.0});
        for (int i = 0; i < n_units_loc; i++) {
            for (int mu = 0; mu < nso; mu++) {
                for (int nu = 0; nu < nso; nu++) {
                    for (int axis = 0; axis < 3; axis++) {
                        double d = dipole[axis]->get(mu, nu);
                        occ_cents[i][axis] += Locc[mu][i] * d * Locc[nu][i];
                        vir_cents[i][axis] += Lvir[mu][i] * d * Lvir[nu][i];
                    }
                }
            }
        }

        // Find principal axis: axis with largest total spread
        int sort_axis = 0;
        double max_spread = 0.0;
        for (int axis = 0; axis < 3; axis++) {
            double occ_min = occ_cents[0][axis], occ_max = occ_cents[0][axis];
            double vir_min = vir_cents[0][axis], vir_max = vir_cents[0][axis];
            for (int i = 1; i < n_units_loc; i++) {
                occ_min = std::min(occ_min, occ_cents[i][axis]);
                occ_max = std::max(occ_max, occ_cents[i][axis]);
                vir_min = std::min(vir_min, vir_cents[i][axis]);
                vir_max = std::max(vir_max, vir_cents[i][axis]);
            }
            double spread = (occ_max - occ_min) + (vir_max - vir_min);
            if (spread > max_spread) {
                max_spread = spread;
                sort_axis = axis;
            }
        }

        // Argsort occupied and virtual by centroid coordinate on sort_axis
        auto argsort = [](const std::vector<std::array<double, 3>>& cents, int axis) {
            int n = static_cast<int>(cents.size());
            std::vector<int> order(n);
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return (cents[a][axis] != cents[b][axis]) ? cents[a][axis] < cents[b][axis] : a < b;
            });
            return order;
        };
        auto occ_order = argsort(occ_cents, sort_axis);
        auto vir_order = argsort(vir_cents, sort_axis);

        // Reorder L_occ columns and centroids according to sort order
        auto L_occ_sorted = std::make_shared<Matrix>("L_occ_sorted", nso, n_units_loc);
        double** Locc_s = L_occ_sorted->pointer();
        std::vector<std::array<double, 3>> occ_cents_sorted(n_units_loc);
        for (int i = 0; i < n_units_loc; i++) {
            occ_cents_sorted[i] = occ_cents[occ_order[i]];
            for (int mu = 0; mu < nso; mu++) {
                Locc_s[mu][i] = Locc[mu][occ_order[i]];
            }
        }

        // Reorder L_vir columns and centroids
        auto L_vir_sorted = std::make_shared<Matrix>("L_vir_sorted", nso, n_units_loc);
        double** Lvir_s = L_vir_sorted->pointer();
        std::vector<std::array<double, 3>> vir_cents_sorted(n_units_loc);
        for (int i = 0; i < n_units_loc; i++) {
            vir_cents_sorted[i] = vir_cents[vir_order[i]];
            for (int mu = 0; mu < nso; mu++) {
                Lvir_s[mu][i] = Lvir[mu][vir_order[i]];
            }
        }

        if (reks_debug_ >= 2) {
            outfile->Printf("  Localization centroids (sorted, axis=%d):\n", sort_axis);
            for (int i = 0; i < n_units_loc; i++) {
                outfile->Printf("    Occ %d: (%.4f, %.4f, %.4f)\n", i, occ_cents_sorted[i][0], occ_cents_sorted[i][1],
                                occ_cents_sorted[i][2]);
            }
            for (int i = 0; i < n_units_loc; i++) {
                outfile->Printf("    Vir %d: (%.4f, %.4f, %.4f)\n", i, vir_cents_sorted[i][0], vir_cents_sorted[i][1],
                                vir_cents_sorted[i][2]);
            }
        }

        // Compute n_units_loc x n_units_loc distance matrix (occ -> vir)
        std::vector<std::vector<double>> dist(n_units_loc, std::vector<double>(n_units_loc));
        for (int i = 0; i < n_units_loc; i++) {
            for (int j = 0; j < n_units_loc; j++) {
                double d2 = 0.0;
                for (int k = 0; k < 3; k++) {
                    double diff = occ_cents_sorted[i][k] - vir_cents_sorted[j][k];
                    d2 += diff * diff;
                }
                dist[i][j] = std::sqrt(d2);
            }
        }

        if (reks_debug_ >= 2) {
            outfile->Printf("  Distance matrix (occ->vir):\n");
            for (int i = 0; i < n_units_loc; i++) {
                outfile->Printf("   ");
                for (int j = 0; j < n_units_loc; j++) {
                    outfile->Printf(" occ%d->vir%d: %.4f", i, j, dist[i][j]);
                }
                outfile->Printf("\n");
            }
        }

        // Brute-force minimum-distance pairing over all n_units_loc! permutations.
        std::vector<int> matching(n_units_loc);
        std::iota(matching.begin(), matching.end(), 0);
        std::vector<int> best_matching = matching;
        double best_total = 0.0;
        for (int i = 0; i < n_units_loc; i++) best_total += dist[i][i];

        do {
            double total = 0.0;
            for (int i = 0; i < n_units_loc; i++) total += dist[i][matching[i]];
            if (total < best_total) {
                best_total = total;
                best_matching = matching;
            }
        } while (std::next_permutation(matching.begin(), matching.end()));

        if (reks_debug_ >= 2) {
            outfile->Printf("  Optimal pairing (total dist=%.4f):", best_total);
            for (int i = 0; i < n_units_loc; i++) {
                outfile->Printf(" (occ%d,vir%d)", i, best_matching[i]);
            }
            outfile->Printf("\n");
        }

        // Insert into Ca_: unit i gets sorted occ[i] as primary, sorted vir[match[i]] as secondary
        for (int i = 0; i < n_units_loc; i++) {
            const auto& uu = active_space_->unit(i);
            int mo_p = active_mo_indices_[uu.orbitals[0]];
            int mo_q = active_mo_indices_[uu.orbitals[1]];
            for (int mu = 0; mu < nso; mu++) {
                Cp[mu][mo_p] = Locc_s[mu][i];
                Cp[mu][mo_q] = Lvir_s[mu][best_matching[i]];
            }
        }
    } else {
        // n_units_loc == 1: localize the whole active block at once.
        auto localizer = Localizer::build(localization_type_, basisset_, C_active);
        localizer->set_convergence(1e-8);
        localizer->set_maxiter(50);
        localizer->set_print(0);
        localizer->localize();

        auto L_active = localizer->L();
        double** Lp = L_active->pointer();
        for (int i = 0; i < n_active; i++) {
            int mo_idx = active_mo_indices_[i];
            for (int mu = 0; mu < nso; mu++) {
                Cp[mu][mo_idx] = Lp[mu][i];
            }
        }
    }

    localization_done_ = true;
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

    int nso    = basisset_->nbf();
    int n_act  = static_cast<int>(active_mo_indices_.size());
    int npairs = n_act * (n_act - 1) / 2;

    auto Ca_act = std::make_shared<Matrix>("Ca_active", nso, n_act);
    double** Cap      = Ca_->pointer(0);
    double** Ca_act_p = Ca_act->pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int i = 0; i < n_act; ++i)
            Ca_act_p[mu][i] = Cap[mu][active_mo_indices_[i]];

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
        if (std::abs(s - 1.0) > 1.0e-6)
            throw PSIEXCEPTION(
                "[IPR] population closure failed for active MO; "
                "basis or S_half_ is corrupt");
    }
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
                        double sign =
                            (double)((p == r) - (p == s) + (q == s) - (q == r));
                        H1 += 8.0 * apq * ars * sign;

                        // G_rs(A)_pq = d_ps*M(r,q) - d_pr*M(s,q)
                        //            + d_qs*M(p,r) - d_qr*M(p,s)
                        double G = 0.0;
                        if (p == s) G += Mget(A, r, q);
                        if (p == r) G -= Mget(A, s, q);
                        if (q == s) G += Mget(A, p, r);
                        if (q == r) G -= Mget(A, p, s);

                        // H^{(2)} = 4 * G * (p_A(q) - p_A(p))
                        H2 += 4.0 * G * (p_A[q][A] - p_A[p][A]);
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

    if (active_space_) {
        auto n_fon_vec = active_space_->get_n_fon_vector();
        auto m_fon_vec = active_space_->get_m_fon_vector();
        outfile->Printf("  [IPR] iter=%d n-FON=(", iter);
        for (size_t k = 0; k < n_fon_vec.size(); ++k)
            outfile->Printf("%.6f%s", n_fon_vec[k],
                            k + 1 < n_fon_vec.size() ? ", " : "");
        outfile->Printf(") m-FON=(");
        for (size_t g = 0; g < m_fon_vec.size(); ++g)
            outfile->Printf("%.6f%s", m_fon_vec[g],
                            g + 1 < m_fon_vec.size() ? ", " : "");
        outfile->Printf(")\n");
    }

    if (reks_debug_ >= 2 && active_space_) {
        std::vector<int> mo_to_unit(n_act, -1);
        for (int u = 0; u < active_space_->n_units(); ++u) {
            const auto& uu = active_space_->unit(u);
            for (int orb : uu.orbitals) mo_to_unit[orb] = u;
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
