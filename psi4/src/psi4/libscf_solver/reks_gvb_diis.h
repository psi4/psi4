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

#ifndef REKS_GVB_DIIS_H
#define REKS_GVB_DIIS_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_math.h"
#include "reks_diis_config.h"
#include "reks_diis_core.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>
#include <numeric>

/// Forward-declare LAPACK wrapper (defined in libqt/lapack_intfc.h, cannot include
/// because it contains non-inline function definitions that cause ODR violations).
namespace psi {
int C_DGESV(int n, int nrhs, double* a, int lda, int* ipiv, double* b, int ldb);
}

namespace psi {
namespace reks {

/// @class GVBDIISEngine
/// @brief GVB-DIIS convergence accelerator for REKS SCF.
///
/// Implements the multishell Fock operator F^g and DIIS extrapolation
/// from Muller et al., J. Chem. Phys. 100, 1226 (1994).
///
/// Each active orbital is its own shell. Core = 1 shell, virtual = 1 shell.
/// The artificial diagonal F^D_ii = i * level_shift ensures well-conditioned
/// denominators (adjacent shells gap by level_shift).
///
/// gamma = 0: one-electron Hessian only. gamma != 0: adds the two-electron gamma
/// correction to the Hessian.
class GVBDIISEngine {
   public:
    GVBDIISEngine() : GVBDIISEngine(DiisConfig{}) {}
    explicit GVBDIISEngine(DiisConfig cfg)
        : config_(cfg),
          core_(cfg.max_vectors, cfg.e_max),
          chain_(assemble_conditioning_chain(cfg)) {}

    /// Build multishell Fock F^g in MO basis.
    ///
    /// Diagonal: F^g[i][i] = i * level_shift (artificial, 0-based MO index).
    /// Same-shell off-diag: 0.
    /// Off-diag pair (i,j), Eq 3.15b': F^g[i][j] = (A_ij / denom_ij) * gap_ij,
    ///   A_ij = F_gen[j][i] - F_gen[i][j], denom_ij = -|B^{1e}_ij + gamma_ij + ipr_ij|,
    ///   gap_ij = (j - i) * level_shift. For occupied-virtual F_gen[v][.] = 0 so
    ///   A = -F_gen[i][v]; B^{1e} from per-microstate Fock diagonals throughout.
    ///
    /// @param F_gen           Asymmetric generalized Fock (nmo x nmo)
    /// @param F_MO_diag_a_L  Per-microstate alpha MO Fock diagonal (length nmo)
    /// @param F_MO_diag_b_L  Per-microstate beta  MO Fock diagonal (length nmo)
    /// @param C_L         SA microstate weights
    /// @param sa_cassette     Active cassette (microstate occupations and weights)
    /// @param active_mo_indices Active orbital MO indices
    /// @param Ncore           Number of core orbitals
    /// @param nmo             Total MO count
    /// @param gamma_aa        Two-electron gamma for active-active pairs (0 = off)
    /// @param gamma_ca        Two-electron gamma for core-active pairs (0 = off)
    /// @param debug_level     Print diagnostic info (0=none, 1=summary, 2=detailed)
    /// @param iteration       SCF iteration number for tagging output
    /// @param ipr_diag_aa     IPR Hessian diagonal, active-active pairs (0 = off)
    /// @return F^g in MO basis (nmo x nmo, symmetric)
    SharedMatrix build_multishell_fock(
        SharedMatrix F_gen,
        const std::vector<std::vector<double>>& F_MO_diag_a_L,
        const std::vector<std::vector<double>>& F_MO_diag_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int debug_level = 0,
        int iteration = -1,
        const std::vector<double>& ipr_diag_aa = {}) const {

        auto F_g = std::make_shared<Matrix>("F^g MO", nmo, nmo);
        F_g->zero();
        double** Fg = F_g->pointer(0);
        double** Fgen = F_gen->pointer(0);

        int n_act = static_cast<int>(active_mo_indices.size());

        double ls = config_.level_shift;
        for (int i = 0; i < nmo; ++i) {
            Fg[i][i] = static_cast<double>(i) * ls;
        }

        // Active-active orbital Hessian diagonal (B^{1e}):
        // H_diag[idx] = 2*sum_L C_L*[(na_i-na_j)*(Fa[ai][ai]-Fa[aj][aj])
        //                            +(nb_i-nb_j)*(Fb[ai][ai]-Fb[aj][aj])]
        // B^{1e} = -H_diag/2
        int n_rot_aa = n_act * (n_act - 1) / 2;
        std::vector<double> H_diag_aa(n_rot_aa, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double* Fdiag_a = F_MO_diag_a_L[L].data();
            const double* Fdiag_b = F_MO_diag_b_L[L].data();
            const auto& m = sa_cassette.microstate(L);

            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];
                    int na_i = m.alpha[i];
                    int nb_i = m.beta[i];
                    int na_j = m.alpha[j];
                    int nb_j = m.beta[j];

                    double d_na = na_i - na_j;
                    double d_nb = nb_i - nb_j;
                    double d_ea = Fdiag_a[ai] - Fdiag_a[aj];
                    double d_eb = Fdiag_b[ai] - Fdiag_b[aj];

                    H_diag_aa[idx] += 2.0 * C_L[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx;
                }
            }
        }

        // Active-active off-diag (Eq 3.15b').
        {
            if (debug_level >= 1) {
                outfile->Printf("  [Fg-DBG] iter=%d active-active rotations:\n", iteration);
                outfile->Printf("  %4s %4s  %12s  %12s  %12s  %12s  %12s  %12s  %12s  %s\n",
                                "i", "j", "F_gen[j,i]", "F_gen[i,j]", "A_ij",
                                "B_1e", "gamma", "B_total", "denom", "clamped?");
            }
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];

                    double A = Fgen[aj][ai] - Fgen[ai][aj];

                    double B_1e = -H_diag_aa[idx] / 2.0;
                    double gamma = (!gamma_aa.empty() && idx < static_cast<int>(gamma_aa.size()))
                                       ? gamma_aa[idx] : 0.0;
                    // B = -H_total/2 convention -> IPR diagonal enters as -H_ipr/2.
                    double ipr = (!ipr_diag_aa.empty() && idx < static_cast<int>(ipr_diag_aa.size()))
                                     ? -0.5 * ipr_diag_aa[idx] : 0.0;
                    double B = B_1e + gamma + ipr;

                    // -|B| keeps the Newton direction correct for either sign of B.
                    double denom = -std::abs(B);
                    bool clamped = (std::abs(denom) < config_.B_floor);
                    if (clamped) {
                        denom = -config_.B_floor;
                    }

                    double gap = static_cast<double>(aj - ai) * ls;
                    Fg[ai][aj] = (A / denom) * gap;
                    Fg[aj][ai] = Fg[ai][aj];

                    if (debug_level >= 1) {
                        outfile->Printf("  %4d %4d  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %s\n",
                                        ai, aj, Fgen[aj][ai], Fgen[ai][aj], A,
                                        B_1e, gamma, B, denom, clamped ? "YES" : "no");
                        outfile->Printf("           gap=%.4f  Fg[%d,%d]=%.6e\n", gap, ai, aj, Fg[ai][aj]);
                    }

                    ++idx;
                }
            }
        }

        // Core-active off-diag (Eq 3.15b').
        if (debug_level >= 2) {
            outfile->Printf("  [Fg-DBG] iter=%d core-active rotations:\n", iteration);
        }
        // B^{1e}_{ca} from microstate Fock diagonals:
        // H^{ca}_diag = 2*sum_L C_L*[(1-na_L[k])*(Fa_L[c][c]-Fa_L[a][a])
        //                           +(1-nb_L[k])*(Fb_L[c][c]-Fb_L[a][a])]
        std::vector<double> H_diag_ca(Ncore * n_act, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double* Fdiag_a = F_MO_diag_a_L[L].data();
            const double* Fdiag_b = F_MO_diag_b_L[L].data();
            const auto& m = sa_cassette.microstate(L);
            int idx_ca = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int k = 0; k < n_act; ++k) {
                    int a = active_mo_indices[k];
                    int na_k = m.alpha[k];
                    int nb_k = m.beta[k];
                    double d_na = 1 - na_k;  // core occ (1) - active occ
                    double d_nb = 1 - nb_k;
                    double d_ea = Fdiag_a[c] - Fdiag_a[a];
                    double d_eb = Fdiag_b[c] - Fdiag_b[a];
                    H_diag_ca[idx_ca] += 2.0 * C_L[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx_ca;
                }
            }
        }

        for (int c = 0; c < Ncore; ++c) {
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];

                double A = Fgen[a][c] - Fgen[c][a];

                double B_1e = -H_diag_ca[c * n_act + k] / 2.0;
                double gamma = (!gamma_ca.empty()) ? gamma_ca[c * n_act + k] : 0.0;
                double B = B_1e + gamma;

                double denom = -std::abs(B);
                bool clamped = (std::abs(denom) < config_.B_floor);
                if (clamped) {
                    denom = -config_.B_floor;
                }

                double gap = static_cast<double>(a - c) * ls;
                Fg[c][a] = (A / denom) * gap;
                Fg[a][c] = Fg[c][a];

                if (debug_level >= 2) {
                    outfile->Printf("    c=%d a=%d: A=%.6e B_1e=%.6e gamma=%.6e B=%.6e denom=%.6e Fg=%.6e %s\n",
                                    c, a, A, B_1e, gamma, B, denom, Fg[c][a], clamped ? "CLAMPED" : "");
                }
            }
        }

        // Occupied-virtual orbital Hessian diagonals (B^{1e}) from microstate
        // Fock diagonals; in the REKS generalized Fock F_gen[i][i] is not an
        // orbital energy.
        int first_virt = (n_act > 0) ? active_mo_indices.back() + 1 : Ncore;
        int n_virt = nmo - first_virt;

        int n_rot_cv = Ncore * n_virt;
        std::vector<double> H_diag_cv(n_rot_cv, 0.0);
        int n_rot_av = n_act * n_virt;
        std::vector<double> H_diag_av(n_rot_av, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double* Fdiag_a = F_MO_diag_a_L[L].data();
            const double* Fdiag_b = F_MO_diag_b_L[L].data();
            const auto& m = sa_cassette.microstate(L);

            // Core-virtual: d_na = 1, d_nb = 1 (core occ 1, virt occ 0)
            int idx_cv = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fdiag_a[c] - Fdiag_a[v];
                    double d_eb = Fdiag_b[c] - Fdiag_b[v];
                    H_diag_cv[idx_cv] += 2.0 * C_L[L] * (d_ea + d_eb);
                    ++idx_cv;
                }
            }

            // Active-virtual: d_na = na_L[k], d_nb = nb_L[k] (virt occ 0)
            int idx_av = 0;
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                int na_k = m.alpha[k];
                int nb_k = m.beta[k];
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fdiag_a[a] - Fdiag_a[v];
                    double d_eb = Fdiag_b[a] - Fdiag_b[v];
                    H_diag_av[idx_av] += 2.0 * C_L[L] * (na_k * d_ea + nb_k * d_eb);
                    ++idx_av;
                }
            }
        }

        // Core-virtual off-diag (Eq 3.15b', Hessian-based).
        {
            if (debug_level >= 2) {
                outfile->Printf("  [Fg-DBG] iter=%d core-virtual rotations:\n", iteration);
            }
            int idx = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int v = first_virt; v < nmo; ++v) {
                    // A_cv = F_gen[v][c] - F_gen[c][v]; F_gen[v][c] = 0 for virtual rows
                    double A = -Fgen[c][v];

                    double B_1e = -H_diag_cv[idx] / 2.0;
                    double B = B_1e;

                    double denom = -std::abs(B);
                    bool clamped = (std::abs(denom) < config_.B_floor);
                    if (clamped) {
                        denom = -config_.B_floor;
                    }

                    double gap = static_cast<double>(v - c) * ls;
                    Fg[c][v] = (A / denom) * gap;
                    Fg[v][c] = Fg[c][v];

                    if (debug_level >= 2) {
                        outfile->Printf("    c=%d v=%d: A=%.6e B_1e=%.6e denom=%.6e Fg=%.6e %s\n",
                                        c, v, A, B_1e, denom, Fg[c][v], clamped ? "CLAMPED" : "");
                    }
                    ++idx;
                }
            }
        }

        // Active-virtual off-diag (Eq 3.15b', Hessian-based).
        {
            if (debug_level >= 2) {
                outfile->Printf("  [Fg-DBG] iter=%d active-virtual rotations:\n", iteration);
            }
            int idx = 0;
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                for (int v = first_virt; v < nmo; ++v) {
                    // A_av = F_gen[v][a] - F_gen[a][v]; F_gen[v][a] = 0 for virtual rows
                    double A = -Fgen[a][v];

                    double B_1e = -H_diag_av[idx] / 2.0;
                    double B = B_1e;

                    double denom = -std::abs(B);
                    bool clamped = (std::abs(denom) < config_.B_floor);
                    if (clamped) {
                        denom = -config_.B_floor;
                    }

                    double gap = static_cast<double>(v - a) * ls;
                    Fg[a][v] = (A / denom) * gap;
                    Fg[v][a] = Fg[a][v];

                    if (debug_level >= 2) {
                        outfile->Printf("    a=%d v=%d: A=%.6e B_1e=%.6e denom=%.6e Fg=%.6e %s\n",
                                        a, v, A, B_1e, denom, Fg[a][v], clamped ? "CLAMPED" : "");
                    }
                    ++idx;
                }
            }
        }

        if (debug_level >= 1) {
            outfile->Printf("  [Fg-DBG] iter=%d F_gen active block (asymmetric):\n", iteration);
            for (int i = 0; i < n_act; ++i) {
                int ai = active_mo_indices[i];
                outfile->Printf("    row %d:", ai);
                for (int j = 0; j < n_act; ++j) {
                    int aj = active_mo_indices[j];
                    outfile->Printf(" %12.6e", Fgen[ai][aj]);
                }
                outfile->Printf("\n");
            }

            outfile->Printf("  [Fg-DBG] iter=%d F^g active block (symmetric):\n", iteration);
            for (int i = 0; i < n_act; ++i) {
                int ai = active_mo_indices[i];
                outfile->Printf("    row %d:", ai);
                for (int j = 0; j < n_act; ++j) {
                    int aj = active_mo_indices[j];
                    outfile->Printf(" %12.6e", Fg[ai][aj]);
                }
                outfile->Printf("\n");
            }

            // Print F^g norms by block type
            double fg_core_act = 0, fg_act_virt = 0, fg_core_virt = 0;
            for (int c = 0; c < Ncore; ++c)
                for (int k = 0; k < n_act; ++k) {
                    double v = Fg[c][active_mo_indices[k]];
                    fg_core_act += v * v;
                }
            for (int k = 0; k < n_act; ++k)
                for (int v = first_virt; v < nmo; ++v) {
                    double val = Fg[active_mo_indices[k]][v];
                    fg_act_virt += val * val;
                }
            for (int c = 0; c < Ncore; ++c)
                for (int v = first_virt; v < nmo; ++v) {
                    double val = Fg[c][v];
                    fg_core_virt += val * val;
                }
            outfile->Printf("  [Fg-DBG] iter=%d ||Fg|| by block: core-act=%.3e act-virt=%.3e core-virt=%.3e\n",
                            iteration, std::sqrt(fg_core_act), std::sqrt(fg_act_virt), std::sqrt(fg_core_virt));
        }

        return F_g;
    }

    /// Flatten STRICT upper triangle (i < j, NO diagonal) of symmetric matrix.
    /// Size: nmo*(nmo-1)/2.
    static std::vector<double> flatten_upper_triangle(SharedMatrix M, int nmo) {
        int size = nmo * (nmo - 1) / 2;
        std::vector<double> v(size);
        double** Mp = M->pointer(0);
        int idx = 0;
        for (int i = 0; i < nmo; ++i) {
            for (int j = i + 1; j < nmo; ++j) {
                v[idx++] = Mp[i][j];
            }
        }
        return v;
    }

    /// Store F^g (AO) payload with its error vector. The core owns error/seq/q; the F_AO
    /// payload mirrors the core ring on the slot the store wrote (append or in-place overwrite).
    void store(SharedMatrix F_g_AO, const std::vector<double>& error_AO) {
        DiisCore::StoreResult sr = core_.store(error_AO);
        if (sr.wrote == static_cast<int>(F_AO_.size()))
            F_AO_.push_back(F_g_AO->clone());
        else
            F_AO_[sr.wrote] = F_g_AO->clone();
    }

    /// Remove the most recently stored entry (the one written by the last store()).
    /// Exact under smallest-|q| eviction; no-op if nothing tracked.
    void drop_newest() {
        int dropped = core_.drop_newest();
        if (dropped >= 0 && dropped < static_cast<int>(F_AO_.size()))
            F_AO_.erase(F_AO_.begin() + dropped);
    }

    /// DIIS extrapolation. Returns nullptr if < 2 vectors or max error > e_max.
    ///
    /// The core solves through the Axis-A ConditioningChain (bypass -> bordered_B on a healthy
    /// Gram; engaged -> SVD-on-F otherwise) and dispatches the CFM combine
    /// F^opt = sum c_i F^g_AO_i (dropped vectors have c_i = 0).
    SharedMatrix extrapolate() {
        auto combine = [this](const std::vector<double>& c) -> SharedMatrix {
            const int n = core_.count();
            auto F_opt = F_AO_[0]->clone();
            F_opt->zero();
            for (int i = 0; i < n; ++i)
                if (c[i] != 0.0) F_opt->axpy(c[i], F_AO_[i]);
            return F_opt;
        };
        return core_.extrapolate(chain_, "GVB-DIIS", combine);
    }

    /// Clear DIIS history and the payload ring.
    void reset() {
        core_.reset();
        F_AO_.clear();
    }

    int count() const { return core_.count(); }
    double last_max_error() const { return core_.last_max_error(); }
    double last_c_norm_sq() const { return core_.last_c_norm_sq(); }

    /// DIIS coefficients q_i from the last extrapolate() call, in history order.
    std::vector<double> last_coefficients() const { return core_.last_coefficients(); }

   private:
    DiisConfig config_;
    DiisCore core_;                        ///< payload-free error/seq/q history + solve
    ConditioningChain chain_;              ///< Axis-A conditioning chain (default solve path)
    std::vector<SharedMatrix> F_AO_;       ///< F^g (AO) payload, keyed by core slot
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GVB_DIIS_H
