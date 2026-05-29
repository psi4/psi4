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
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>
#include <numeric>

// Forward-declare LAPACK wrapper (defined in libqt/lapack_intfc.h, cannot include
// because it contains non-inline function definitions that cause ODR violations).
namespace psi {
int C_DGESV(int n, int nrhs, double* a, int lda, int* ipiv, double* b, int ldb);
}

namespace psi {
namespace reks {

/**
 * @class GVBDIISEngine
 * @brief GVB-DIIS convergence accelerator for REKS SCF.
 *
 * Implements the multishell Fock operator F^g and DIIS extrapolation
 * from Muller et al., J. Chem. Phys. 100, 1226 (1994).
 *
 * Each active orbital is its own shell. Core = 1 shell, virtual = 1 shell.
 * The artificial diagonal F^D_ii = i ensures well-conditioned denominators
 * (all orbital pairs have gap >= 1.0).
 *
 * Phase A: one-electron Hessian only (gamma = 0).
 * Phase B: full Hessian with two-electron gamma correction.
 */
class GVBDIISEngine {
   public:
    struct Config {
        int max_vectors = 10;    ///< Ring buffer capacity
        double e_max = 1e10;     ///< Skip DIIS if max|error| > e_max (effectively disabled)
        double B_floor = 0.1;    ///< Min |B_ij,ij| to prevent divergence
        double level_shift = 1.0; ///< Gap between adjacent shells in F^D diagonal
    };

    GVBDIISEngine() = default;
    explicit GVBDIISEngine(Config cfg) : config_(cfg) {}

    // ====================================================================
    // F^g construction (Eq 3.15a-c)
    // ====================================================================

    /// Build multishell Fock F^g in MO basis.
    ///
    /// Diagonal: F^g[i][i] = i (artificial, 0-based MO index).
    /// Same-shell off-diag: 0.
    /// Different occupied shells: Eq 3.15b' with A/B scaling.
    /// Occupied-virtual: Eq 3.15c with F_reks ratio.
    ///
    /// @param F_gen           Asymmetric generalized Fock (nmo x nmo)
    /// @param F_reks_MO       Symmetrized coupling Fock in MO basis
    /// @param F_MO_diag_a_L  Per-microstate alpha MO Fock diagonal (length nmo)
    /// @param F_MO_diag_b_L  Per-microstate beta  MO Fock diagonal (length nmo)
    /// @param C_L         SA microstate weights
    /// @param sa_cassette         Active cassette (microstate occupations, iterates microstates_active)
    /// @param active_mo_indices Active orbital MO indices
    /// @param Ncore           Number of core orbitals
    /// @param nmo             Total MO count
    /// @param gamma_aa        Two-electron gamma for active-active pairs (Phase B)
    /// @param gamma_ca        Two-electron gamma for core-active pairs (Phase B)
    /// @param debug_level     Print diagnostic info (0=none, 1=summary, 2=detailed)
    /// @param iteration       SCF iteration number for tagging output
    /// @return F^g in MO basis (nmo x nmo, symmetric)
    SharedMatrix build_multishell_fock(
        SharedMatrix F_gen,
        SharedMatrix F_reks_MO,
        const std::vector<std::vector<double>>& F_MO_diag_a_L,
        const std::vector<std::vector<double>>& F_MO_diag_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int debug_level = 0,
        int iteration = -1) const {

        auto F_g = std::make_shared<Matrix>("F^g MO", nmo, nmo);
        F_g->zero();
        double** Fg = F_g->pointer(0);
        double** Fgen = F_gen->pointer(0);
        double** Freks = F_reks_MO->pointer(0);

        int n_act = static_cast<int>(active_mo_indices.size());

        // ---- Diagonal: F^g[i][i] = i * level_shift (artificial F^D) ----
        double ls = config_.level_shift;
        for (int i = 0; i < nmo; ++i) {
            Fg[i][i] = static_cast<double>(i) * ls;
        }

        // ---- Compute active-active orbital Hessian diagonal (B^{1e}) ----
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

        // ---- Active-active off-diag (Eq 3.15b') ----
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

                    // A_ij = F_gen[aj][ai] - F_gen[ai][aj]
                    double A = Fgen[aj][ai] - Fgen[ai][aj];

                    // B = B^{1e} + gamma
                    double B_1e = -H_diag_aa[idx] / 2.0;
                    double gamma = (!gamma_aa.empty() && idx < static_cast<int>(gamma_aa.size()))
                                       ? gamma_aa[idx] : 0.0;
                    double B = B_1e + gamma;

                    // denom = -|B| (correct Newton direction for both signs)
                    double denom = -std::abs(B);
                    bool clamped = (std::abs(denom) < config_.B_floor);
                    if (clamped) {
                        denom = -config_.B_floor;
                    }

                    // F^g[ai][aj] = (A / denom) * gap
                    double gap = static_cast<double>(aj - ai) * ls;
                    Fg[ai][aj] = (A / denom) * gap;
                    Fg[aj][ai] = Fg[ai][aj];  // symmetric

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

        // ---- Core-active off-diag (Eq 3.15b') ----
        if (debug_level >= 2) {
            outfile->Printf("  [Fg-DBG] iter=%d core-active rotations:\n", iteration);
        }
        // B^{1e}_{ca}: compute from microstate Fock diagonals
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

                // A_ca = F_gen[a][c] - F_gen[c][a]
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
                Fg[a][c] = Fg[c][a];  // symmetric

                if (debug_level >= 2) {
                    outfile->Printf("    c=%d a=%d: A=%.6e B_1e=%.6e gamma=%.6e B=%.6e denom=%.6e Fg=%.6e %s\n",
                                    c, a, A, B_1e, gamma, B, denom, Fg[c][a], clamped ? "CLAMPED" : "");
                }
            }
        }

        // ---- Compute occupied-virtual orbital Hessian diagonals (B^{1e}) ----
        // Built from microstate Fock diagonals (same source as active-active),
        // valid for the REKS generalized Fock where F_gen[i][i] is not an
        // orbital energy.
        int first_virt = (n_act > 0) ? active_mo_indices.back() + 1 : Ncore;
        int n_virt = nmo - first_virt;

        // Core-virtual Hessian: core occupation = (1,1) in all microstates
        int n_rot_cv = Ncore * n_virt;
        std::vector<double> H_diag_cv(n_rot_cv, 0.0);
        // Active-virtual Hessian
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

        // ---- Core-virtual off-diag (Eq 3.15b', Hessian-based) ----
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

        // ---- Active-virtual off-diag (Eq 3.15b', Hessian-based) ----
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

        // ---- Debug: print F^g active block and F_gen active block ----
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

    // ====================================================================
    // Error vector and DIIS storage
    // ====================================================================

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

    /// Store F^g (AO) and error vector. Computes last_max_error_.
    void store(SharedMatrix F_g_AO, const std::vector<double>& error_AO) {
        // Compute max absolute error
        last_max_error_ = 0.0;
        for (double e : error_AO) {
            double ae = std::abs(e);
            if (ae > last_max_error_) last_max_error_ = ae;
        }

        Entry entry;
        entry.F_AO = F_g_AO->clone();
        entry.error = error_AO;
        entry.q = 0.0;

        if (count_ < config_.max_vectors) {
            history_.push_back(std::move(entry));
        } else {
            // Overwrite entry with smallest |q| from previous DIIS solve
            int min_idx = 0;
            double min_q = std::abs(history_[0].q);
            for (int i = 1; i < static_cast<int>(history_.size()); ++i) {
                double qi = std::abs(history_[i].q);
                if (qi < min_q) {
                    min_q = qi;
                    min_idx = i;
                }
            }
            history_[min_idx] = std::move(entry);
        }
        ++count_;
    }

    // ====================================================================
    // DIIS extrapolation (Pulay B-matrix)
    // ====================================================================

    /// DIIS extrapolation. Returns nullptr if < 2 vectors or max error > e_max.
    SharedMatrix extrapolate() {
        int n = static_cast<int>(history_.size());

        // Need at least 2 vectors for meaningful extrapolation
        if (n < 2) return nullptr;

        // Skip DIIS if error is too large (outside convergence radius)
        if (last_max_error_ > config_.e_max) return nullptr;

        // Build bordered B-matrix (Pulay equations)
        // Size (n+1) x (n+1):
        //   B[0][0] = 0,    B[0][i] = B[i][0] = -1  for i=1..n
        //   B[i][j] = dot(error_i, error_j)          for i,j=1..n
        int dim = n + 1;
        std::vector<double> B(dim * dim, 0.0);
        std::vector<double> rhs(dim, 0.0);
        std::vector<int> ipiv(dim);

        // Bordered row/col
        for (int i = 1; i <= n; ++i) {
            B[0 * dim + i] = -1.0;
            B[i * dim + 0] = -1.0;
        }
        rhs[0] = -1.0;

        // Error dot products
        int err_size = static_cast<int>(history_[0].error.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                double dot = 0.0;
                for (int k = 0; k < err_size; ++k) {
                    dot += history_[i].error[k] * history_[j].error[k];
                }
                B[(i + 1) * dim + (j + 1)] = dot;
                B[(j + 1) * dim + (i + 1)] = dot;
            }
        }

        // Solve B * q = rhs
        int info = C_DGESV(dim, 1, B.data(), dim, ipiv.data(), rhs.data(), dim);
        if (info != 0) {
            // Singular matrix: fall back to non-extrapolated
            return nullptr;
        }

        // Hu-Yang 2010 (JCP 132, 054109) ill-conditioning guard:
        // when error vectors collapse to integral/quadrature noise, B-matrix
        // becomes near-rank-deficient, DGESV passes but pseudo-inverse
        // amplifies noise into giant cancelling coefficients. Reject when
        // sum c_i^2 exceeds the literature threshold of 100. Caller is
        // responsible for resetting history if this fires.
        double c_norm_sq = 0.0;
        for (int i = 0; i < n; ++i) c_norm_sq += rhs[i + 1] * rhs[i + 1];
        last_c_norm_sq_ = c_norm_sq;
        if (c_norm_sq > 100.0) {
            return nullptr;
        }

        // rhs[1..n] = DIIS coefficients q_i
        // Store q values for ring buffer replacement policy
        for (int i = 0; i < n; ++i) {
            history_[i].q = rhs[i + 1];
        }

        // F^opt = sum q_i * F^g_AO_i
        auto F_opt = history_[0].F_AO->clone();
        F_opt->zero();
        for (int i = 0; i < n; ++i) {
            F_opt->axpy(rhs[i + 1], history_[i].F_AO);
        }

        return F_opt;
    }

    /// Reset DIIS history (call at start of each SCF run).
    void reset() {
        history_.clear();
        count_ = 0;
        last_max_error_ = 0.0;
    }

    int count() const { return count_; }
    double last_max_error() const { return last_max_error_; }
    double last_c_norm_sq() const { return last_c_norm_sq_; }

    /// Get DIIS coefficients from last extrapolation (for debug output)
    std::vector<double> last_coefficients() const {
        std::vector<double> q;
        q.reserve(history_.size());
        for (const auto& e : history_) q.push_back(e.q);
        return q;
    }

   private:
    struct Entry {
        SharedMatrix F_AO;
        std::vector<double> error;
        double q = 0.0;
    };

    Config config_;
    std::vector<Entry> history_;
    int count_ = 0;
    double last_max_error_ = 0.0;
    double last_c_norm_sq_ = 0.0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GVB_DIIS_H
