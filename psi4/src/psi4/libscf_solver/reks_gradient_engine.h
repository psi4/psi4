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

#ifndef REKS_GRADIENT_ENGINE_H
#define REKS_GRADIENT_ENGINE_H

/**
 * @file reks_gradient_engine.h
 * @brief Assemble combined gradient g(N) and Hessian H(NxN) for TRAH solver
 *
 * N = n_rot + n_fon + n_mfon, where:
 *   n_rot  = n_act*(n_act-1)/2
 *   n_fon  = program.n_geminals_active.size()   (n-side FONs in active cassette)
 *   n_mfon = program.m_geminals_active.size()   (m-side FONs in active cassette)
 *
 * Combined vector layout: [kappa_01, ..., kappa_{n-1,n}, f_n0, f_n1, ..., m_g0, ...]
 *
 * Components:
 *   g = [g_orb; g_fon; g_mfon]
 *   H block layout:
 *       [ H_oo  H_of  H_om ]
 *       [ H_fo  H_ff  0    ]   (H_nm == 0 by separability invariant)
 *       [ H_mo  0     H_mm ]
 *
 * - g_orb:  orbital gradient from generalized Fock asymmetry
 * - g_fon:  n-FON gradient via studio.fns->compute_n_weight_derivs accumulated
 * - g_mfon: m-FON gradient via studio.fns->compute_m_weight_derivs accumulated
 * - H_oo:   orbital-orbital Hessian (diagonal regularized; full A^{1e} used for diagnostics)
 * - H_ff:   n-FON x n-FON Hessian (diagonal via d2C, off-diag via mixed derivs)
 * - H_mm:   m-FON x m-FON Hessian (same pattern, includes off-diag from mixed derivs)
 * - H_of:   orbital-n-FON cross-coupling (critical for quadratic convergence)
 * - H_om:   orbital-m-FON cross-coupling
 */

#include <algorithm>
#include <cmath>
#include <vector>

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_math.h"
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"

namespace psi {
namespace reks {

/// Result of combined gradient+Hessian computation.
///
/// Layout of g (size N = n_rot + n_fon + n_mfon):
///   [0 .. n_rot)                          kappa orbital rotations
///   [n_rot .. n_rot + n_fon)              n-FON (Psi_0 occupations)
///   [n_rot + n_fon .. N)                  m-FON (Psi_1 occupations)
///
/// Same layout for H (row-major NxN). The H_nm block (n-FON x m-FON) is
/// identically zero: every SA microstate factorises into pure-n (PPS) or
/// pure-m (OSSx), so d2C^K / (dn dm) = 0 for every config. [KKK]
struct CombinedGradient {
    int n_rot;                  ///< Number of orbital rotation parameters
    int n_fon;                  ///< Number of n-FON parameters
    int n_mfon = 0;             ///< Number of m-FON parameters (0 when inactive)
    std::vector<double> g;      ///< Combined gradient (size n_rot + n_fon + n_mfon)
    std::vector<double> H;      ///< Combined Hessian (size N*N, row-major)
    std::vector<double> hff_evals_raw;  ///< H_ff eigenvalues (diagnostics)
    std::vector<double> hff_raw;        ///< Raw H_ff matrix (n_fon x n_fon)
    std::vector<double> hoo_evals_raw;  ///< H_oo eigenvalues (diagnostics)
    std::vector<double> hmm_full;       ///< Full H_mm (size n_mfon*n_mfon) incl off-diag
};

/// Static methods assembling gradient and Hessian for TRAH from REKS quantities.
class REKSGradientEngine {
   public:
    // ========================================================================
    // Orbital gradient from generalized Fock matrix
    // ========================================================================

    /// Extract active-active orbital gradient from generalized Fock matrix.
    ///
    /// g_orb(i,j) = -2 * (F_gen[ai][aj] - F_gen[aj][ai])
    ///
    /// At convergence F_gen is symmetric (generalized Brillouin condition),
    /// so g_orb -> 0. The negative sign matches dE/d(kappa_{ij}).
    static std::vector<double> extract_orbital_gradient(SharedMatrix F_gen,
                                                        const std::vector<int>& active) {
        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        std::vector<double> g_orb(n_rot);
        double** Fg = F_gen->pointer(0);

        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int ai = active[i];
                int aj = active[j];
                g_orb[idx] = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
                ++idx;
            }
        }
        return g_orb;
    }

    // ========================================================================
    // Orbital-FON cross-Hessian (the critical coupling piece)
    // ========================================================================

    /// Compute orbital-n-FON cross-Hessian H_of.
    ///
    /// H_{(p,q), i} = -2 * sum_L (dC_L / df_{g_i}) * G_L(p,q)
    ///   where g_i = program.n_geminals_active[i] (joint position -> absolute geminal)
    ///   and   dC_L = sum_{K in program.K_indices} w_K * dC_L^K
    ///   and   G_L(p,q) = n_alpha_Lp * Fa_L[p][q] + n_beta_Lp * Fb_L[p][q]
    ///                  - n_alpha_Lq * Fa_L[q][p] - n_beta_Lq * Fb_L[q][p]
    ///
    /// @return H_of as flat vector (n_rot * n_fon), row-major:
    ///         H_of[rot_idx * n_fon + fon_idx]
    static std::vector<double> compute_cross_hessian(const std::vector<SharedMatrix>& F_MO_alpha_sa,
                                                     const std::vector<SharedMatrix>& F_MO_beta_sa,
                                                     const arch::StudioRef& studio,
                                                     const arch::Cassette& program,
                                                     const arch::FONSnapshot& fons,
                                                     const std::vector<int>& active) {
        const int n_act   = static_cast<int>(active.size());
        const int n_rot   = n_act * (n_act - 1) / 2;
        const int n_fon   = static_cast<int>(program.n_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = studio.data->n_microstates;
        const auto* microstates = studio.data->microstates;

        std::vector<double> H_of(n_rot * n_fon, 0.0);
        thread_local std::vector<double> dC_acc, dC_K, d2C_K;
        if (static_cast<int>(dC_acc.size()) < n_micro) dC_acc.resize(n_micro);
        if (static_cast<int>(dC_K.size())   < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())  < n_micro) d2C_K.resize(n_micro);

        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = program.n_geminals_active[fi];
            for (int L : program.microstates_to_build_F_MO) dC_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = program.K_indices[k];
                const double w_K = program.K_weights[k];
                studio.fns->compute_n_weight_derivs(K, g, fons, dC_K, d2C_K);
                for (int L : studio.data->diag_deps[K].microstate_writes)
                    dC_acc[L] += w_K * dC_K[L];
            }

            for (int L : program.microstates_to_build_F_MO) {
                if (std::abs(dC_acc[L]) < 1e-14) continue;
                double** Fa = F_MO_alpha_sa[L]->pointer(0);
                double** Fb = F_MO_beta_sa[L]->pointer(0);
                const auto& alpha = microstates[L].alpha;
                const auto& beta  = microstates[L].beta;

                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j) {
                        const int ai = active[i];
                        const int aj = active[j];
                        const int na_i = alpha[i];
                        const int nb_i = beta[i];
                        const int na_j = alpha[j];
                        const int nb_j = beta[j];

                        const double G_L = na_i * Fa[ai][aj] + nb_i * Fb[ai][aj]
                                         - na_j * Fa[aj][ai] - nb_j * Fb[aj][ai];

                        H_of[idx * n_fon + fi] += -2.0 * dC_acc[L] * G_L;
                        ++idx;
                    }
                }
            }
        }
        return H_of;
    }

    // ========================================================================
    // Orbital-orbital Hessian (diagonal approximation)
    // ========================================================================

    /// Diagonal approximation to active-active orbital Hessian.
    ///
    /// H_oo[(i,j),(i,j)] ~ 2 * sum_L C_L *
    ///     [ (n_alpha_Li - n_alpha_Lj) * (Fa_L[ai][ai] - Fa_L[aj][aj])
    ///     + (n_beta_Li  - n_beta_Lj)  * (Fb_L[ai][ai] - Fb_L[aj][aj]) ]
    static std::vector<double> compute_orbital_hessian_diag(const std::vector<SharedMatrix>& F_MO_alpha_sa,
                                                            const std::vector<SharedMatrix>& F_MO_beta_sa,
                                                            const std::vector<double>& C_micro,
                                                            const arch::StudioRef& studio,
                                                            const arch::Cassette& program,
                                                            const std::vector<int>& active) {
        const int n_act = static_cast<int>(active.size());
        const int n_rot = n_act * (n_act - 1) / 2;
        const auto* microstates = studio.data->microstates;

        std::vector<double> H_diag(n_rot, 0.0);

        for (int L : program.microstates_to_build_F_MO) {
            if (std::abs(C_micro[L]) < 1e-14) continue;

            double** Fa = F_MO_alpha_sa[L]->pointer(0);
            double** Fb = F_MO_beta_sa[L]->pointer(0);
            const auto& alpha = microstates[L].alpha;
            const auto& beta  = microstates[L].beta;

            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    const int ai = active[i];
                    const int aj = active[j];
                    const int na_i = alpha[i];
                    const int nb_i = beta[i];
                    const int na_j = alpha[j];
                    const int nb_j = beta[j];

                    const double d_na = na_i - na_j;
                    const double d_nb = nb_i - nb_j;
                    const double d_ea = Fa[ai][ai] - Fa[aj][aj];
                    const double d_eb = Fb[ai][ai] - Fb[aj][aj];

                    H_diag[idx] += 2.0 * C_micro[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx;
                }
            }
        }
        return H_diag;
    }

    // ========================================================================
    // Full orbital-orbital Hessian matrix
    // ========================================================================

    /// Full active-active orbital Hessian matrix.
    ///
    /// H_oo[idx_ij, idx_pq] = d(g_orb_ij) / d(kappa_pq)
    ///   = -2 * sum_L C_L * sum_sigma (n_sigma_iL - n_sigma_jL) *
    ///     (delta_ip * F_sigma_L[aq][aj] - delta_iq * F_sigma_L[ap][aj]
    ///     - delta_jq * F_sigma_L[ai][ap] + delta_jp * F_sigma_L[ai][aq])
    static std::vector<double> compute_orbital_hessian_full(
        const std::vector<SharedMatrix>& F_MO_alpha_sa,
        const std::vector<SharedMatrix>& F_MO_beta_sa,
        const std::vector<double>& C_L,
        const arch::StudioRef& studio,
        const arch::Cassette& program,
        const std::vector<int>& active) {

        const int n_act = static_cast<int>(active.size());
        const int n_rot = n_act * (n_act - 1) / 2;
        const auto* microstates = studio.data->microstates;

        std::vector<double> H_oo(n_rot * n_rot, 0.0);

        std::vector<std::pair<int, int>> rot_pairs(n_rot);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j)
                    rot_pairs[idx++] = {i, j};
        }

        for (int L : program.microstates_to_build_F_MO) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double CL   = C_L[L];
            double** Fa       = F_MO_alpha_sa[L]->pointer(0);
            double** Fb       = F_MO_beta_sa[L]->pointer(0);
            const auto& alpha = microstates[L].alpha;
            const auto& beta  = microstates[L].beta;

            for (int r1 = 0; r1 < n_rot; ++r1) {
                auto [i, j] = rot_pairs[r1];
                const int ai = active[i], aj = active[j];
                const int dna = static_cast<int>(alpha[i]) - static_cast<int>(alpha[j]);
                const int dnb = static_cast<int>(beta[i])  - static_cast<int>(beta[j]);

                for (int r2 = r1; r2 < n_rot; ++r2) {
                    auto [p, q] = rot_pairs[r2];
                    const int ap = active[p], aq = active[q];

                    double val = 0.0;

                    if (dna != 0) {
                        double fa = 0.0;
                        if (i == p) fa += Fa[aq][aj];
                        if (i == q) fa -= Fa[ap][aj];
                        if (j == q) fa -= Fa[ai][ap];
                        if (j == p) fa += Fa[ai][aq];
                        val += dna * fa;
                    }

                    if (dnb != 0) {
                        double fb = 0.0;
                        if (i == p) fb += Fb[aq][aj];
                        if (i == q) fb -= Fb[ap][aj];
                        if (j == q) fb -= Fb[ai][ap];
                        if (j == p) fb += Fb[ai][aq];
                        val += dnb * fb;
                    }

                    const double h = -2.0 * CL * val;
                    H_oo[r1 * n_rot + r2] += h;
                    if (r1 != r2) H_oo[r2 * n_rot + r1] += h;
                }
            }
        }

        return H_oo;
    }

    // ========================================================================
    // Orbital-m-FON cross-Hessian
    // ========================================================================

    /// Compute orbital-m-FON cross-Hessian H_om.
    ///
    /// H_{(p,q), gi} = -2 * sum_{K in K_indices} w_K *
    ///                  sum_L (dC_L^K / dm_{g_gi}) * G_L(p,q)
    ///   where g_gi = program.m_geminals_active[gi].
    ///
    /// @return H_om as flat vector (n_rot * n_mfon), row-major.
    static std::vector<double> compute_m_cross_hessian(
        const std::vector<SharedMatrix>& F_MO_alpha_sa,
        const std::vector<SharedMatrix>& F_MO_beta_sa,
        const arch::StudioRef& studio,
        const arch::Cassette& program,
        const arch::FONSnapshot& fons,
        const std::vector<int>& active) {

        const int n_act   = static_cast<int>(active.size());
        const int n_rot   = n_act * (n_act - 1) / 2;
        const int n_mfon  = static_cast<int>(program.m_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = studio.data->n_microstates;
        const auto* microstates = studio.data->microstates;

        std::vector<double> H_om(n_rot * n_mfon, 0.0);
        thread_local std::vector<double> dC_K, d2C_K;
        if (static_cast<int>(dC_K.size())  < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size()) < n_micro) d2C_K.resize(n_micro);

        for (int gi = 0; gi < n_mfon; ++gi) {
            const int g_abs = program.m_geminals_active[gi];
            for (int k = 0; k < n_K; ++k) {
                const int    K   = program.K_indices[k];
                const double w_K = program.K_weights[k];
                studio.fns->compute_m_weight_derivs(K, g_abs, fons, dC_K, d2C_K);

                for (int L : program.microstates_to_build_F_MO) {
                    if (std::abs(dC_K[L]) < 1e-14) continue;
                    double** Fa = F_MO_alpha_sa[L]->pointer(0);
                    double** Fb = F_MO_beta_sa[L]->pointer(0);
                    const auto& alpha = microstates[L].alpha;
                    const auto& beta  = microstates[L].beta;

                    int idx = 0;
                    for (int i = 0; i < n_act; ++i) {
                        for (int j = i + 1; j < n_act; ++j) {
                            const int ai = active[i];
                            const int aj = active[j];
                            const int na_i = alpha[i];
                            const int nb_i = beta[i];
                            const int na_j = alpha[j];
                            const int nb_j = beta[j];

                            const double G_L = na_i * Fa[ai][aj] + nb_i * Fb[ai][aj]
                                             - na_j * Fa[aj][ai] - nb_j * Fb[aj][ai];

                            H_om[idx * n_mfon + gi] += -2.0 * w_K * dC_K[L] * G_L;
                            ++idx;
                        }
                    }
                }
            }
        }
        return H_om;
    }

    // ========================================================================
    // n-FON gradient and Hessian (active subset)
    // ========================================================================

    /// g_fon[i] = sum_L (sum_K w_K * dC_L^K / df_g_i) * E_micro[L]
    ///   where g_i = program.n_geminals_active[i] and K runs over program.K_indices.
    ///   The K loop accumulates dC[L] before dotting against E_micro.
    static std::vector<double> compute_n_fon_gradient(const arch::StudioRef& studio,
                                                      const arch::Cassette& program,
                                                      const arch::FONSnapshot& fons,
                                                      const std::vector<double>& E_micro) {
        const int n_fon   = static_cast<int>(program.n_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = static_cast<int>(E_micro.size());
        assert(n_micro == studio.data->n_microstates);

        // Thread-local scratch -- one allocation per thread, reused across calls.
        thread_local std::vector<double> dC_K, d2C_K, dC_acc;
        if (static_cast<int>(dC_K.size())   < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())  < n_micro) d2C_K.resize(n_micro);
        if (static_cast<int>(dC_acc.size()) < n_micro) dC_acc.resize(n_micro);

        std::vector<double> g_fon(n_fon, 0.0);
        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = program.n_geminals_active[fi];
            for (int L : program.microstates_to_build_F_MO) dC_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = program.K_indices[k];
                const double w_K = program.K_weights[k];
                studio.fns->compute_n_weight_derivs(K, g, fons, dC_K, d2C_K);
                for (int L : studio.data->diag_deps[K].microstate_writes)
                    dC_acc[L] += w_K * dC_K[L];
            }
            double acc = 0.0;
            for (int L : program.microstates_to_build_F_MO)
                acc += dC_acc[L] * E_micro[L];
            g_fon[fi] = acc;
        }
        return g_fon;
    }

    /// H_ff (n_fon x n_fon, row-major).
    /// H[i,i] = sum_K w_K * sum_L (d2C^K / df_g_i^2) * E_micro[L].
    /// H[i,j] (i!=j) = sum_K w_K * sum_L (d2C^K / df_g_i df_g_j) * E_micro[L]
    ///   via studio.fns->compute_n_mixed_weight_derivs.
    static std::vector<double> compute_n_fon_hessian(const arch::StudioRef& studio,
                                                     const arch::Cassette& program,
                                                     const arch::FONSnapshot& fons,
                                                     const std::vector<double>& E_micro) {
        const int n_fon   = static_cast<int>(program.n_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = static_cast<int>(E_micro.size());
        assert(n_micro == studio.data->n_microstates);

        thread_local std::vector<double> dC_K, d2C_K, d2C_acc, d2C_mix;
        if (static_cast<int>(dC_K.size())    < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())   < n_micro) d2C_K.resize(n_micro);
        if (static_cast<int>(d2C_acc.size()) < n_micro) d2C_acc.resize(n_micro);
        if (static_cast<int>(d2C_mix.size()) < n_micro) d2C_mix.resize(n_micro);

        std::vector<double> H_ff(n_fon * n_fon, 0.0);
        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = program.n_geminals_active[fi];
            for (int L : program.microstates_to_build_F_MO) d2C_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = program.K_indices[k];
                const double w_K = program.K_weights[k];
                studio.fns->compute_n_weight_derivs(K, g, fons, dC_K, d2C_K);
                for (int L : studio.data->diag_deps[K].microstate_writes)
                    d2C_acc[L] += w_K * d2C_K[L];
            }
            double acc = 0.0;
            for (int L : program.microstates_to_build_F_MO)
                acc += d2C_acc[L] * E_micro[L];
            H_ff[fi * n_fon + fi] = acc;
        }

        for (int fi = 0; fi < n_fon; ++fi) {
            const int g_i = program.n_geminals_active[fi];
            for (int fj = fi + 1; fj < n_fon; ++fj) {
                const int g_j = program.n_geminals_active[fj];
                double acc = 0.0;
                for (int k = 0; k < n_K; ++k) {
                    const int    K   = program.K_indices[k];
                    const double w_K = program.K_weights[k];
                    studio.fns->compute_n_mixed_weight_derivs(K, g_i, g_j, fons, d2C_mix);
                    for (int L : studio.data->diag_deps[K].microstate_writes)
                        acc += w_K * d2C_mix[L] * E_micro[L];
                }
                H_ff[fi * n_fon + fj] = acc;
                H_ff[fj * n_fon + fi] = acc;
            }
        }
        return H_ff;
    }

    // ========================================================================
    // m-FON gradient and Hessian (active subset)
    // ========================================================================

    /// g_mfon[gi]    = sum_K w_K * sum_L (dC_L^K  / dm_g_gi) * E_micro[L]
    /// H_mm_diag[gi] = sum_K w_K * sum_L (d2C_L^K / dm_g_gi^2) * E_micro[L]
    ///   where g_gi = program.m_geminals_active[gi]. dE and d2E accumulate
    ///   inline over (K, L); no per-L staging.
    static void compute_m_fon_gradient_diag_hessian(const arch::StudioRef& studio,
                                                    const arch::Cassette& program,
                                                    const arch::FONSnapshot& fons,
                                                    const std::vector<double>& E_micro,
                                                    std::vector<double>& g_mfon,
                                                    std::vector<double>& Hmm_diag) {
        const int n_mfon  = static_cast<int>(program.m_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = static_cast<int>(E_micro.size());
        assert(n_micro == studio.data->n_microstates);

        g_mfon.assign(n_mfon, 0.0);
        Hmm_diag.assign(n_mfon, 0.0);
        thread_local std::vector<double> dC_K, d2C_K;
        if (static_cast<int>(dC_K.size())  < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size()) < n_micro) d2C_K.resize(n_micro);

        for (int gi = 0; gi < n_mfon; ++gi) {
            const int g_abs = program.m_geminals_active[gi];
            double dE = 0.0, d2E = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = program.K_indices[k];
                const double w_K = program.K_weights[k];
                studio.fns->compute_m_weight_derivs(K, g_abs, fons, dC_K, d2C_K);
                for (int L : studio.data->diag_deps[K].microstate_writes) {
                    dE  += w_K * dC_K[L]  * E_micro[L];
                    d2E += w_K * d2C_K[L] * E_micro[L];
                }
            }
            g_mfon[gi]   = dE;
            Hmm_diag[gi] = d2E;
        }
    }

    /// H_mm off-diagonal block via mixed m-weight derivs.
    static std::vector<double> compute_m_fon_offdiag(const arch::StudioRef& studio,
                                                     const arch::Cassette& program,
                                                     const arch::FONSnapshot& fons,
                                                     const std::vector<double>& E_micro) {
        const int n_mfon  = static_cast<int>(program.m_geminals_active.size());
        const int n_K     = static_cast<int>(program.K_indices.size());
        const int n_micro = static_cast<int>(E_micro.size());
        assert(n_micro == studio.data->n_microstates);

        std::vector<double> Hmm_off(n_mfon * n_mfon, 0.0);
        thread_local std::vector<double> d2C_mix;
        if (static_cast<int>(d2C_mix.size()) < n_micro) d2C_mix.resize(n_micro);

        for (int gi = 0; gi < n_mfon; ++gi) {
            const int g_i = program.m_geminals_active[gi];
            for (int gj = gi + 1; gj < n_mfon; ++gj) {
                const int g_j = program.m_geminals_active[gj];
                double acc = 0.0;
                for (int k = 0; k < n_K; ++k) {
                    const int    K   = program.K_indices[k];
                    const double w_K = program.K_weights[k];
                    studio.fns->compute_m_mixed_weight_derivs(K, g_i, g_j, fons, d2C_mix);
                    for (int L : studio.data->diag_deps[K].microstate_writes)
                        acc += w_K * d2C_mix[L] * E_micro[L];
                }
                Hmm_off[gi * n_mfon + gj] = acc;
                Hmm_off[gj * n_mfon + gi] = acc;
            }
        }
        return Hmm_off;
    }

    // ========================================================================
    // Assembly -- combined gradient g(N) and Hessian H(NxN)
    // ========================================================================

    /// Assemble combined gradient and Hessian for the TRAH solver.
    ///
    /// Layout: first n_rot orbital rotations, then n_fon n-FON, then n_mfon m-FON.
    /// All FON counts come from the active cassette subset:
    ///   n_fon  = program.n_geminals_active.size()
    ///   n_mfon = program.m_geminals_active.size()
    ///
    /// @param F_gen             Generalized Fock matrix from build_generalized_fock()
    /// @param studio            Studio reference (dispatch tables and microstates)
    /// @param reel              Reel (provides FON snapshot)
    /// @param program           Active cassette (K_indices, K_weights, active subsets)
    /// @param F_MO_alpha_sa     Per-microstate alpha MO Fock matrices
    /// @param F_MO_beta_sa      Per-microstate beta MO Fock matrices
    /// @param E_micro           Microstate energies
    /// @param C_micro           Microstate weights
    /// @param active            Active MO indices (absolute, 0-based)
    static CombinedGradient compute(SharedMatrix                       F_gen,
                                    const arch::StudioRef&             studio,
                                    arch::Reel&                        reel,
                                    const arch::Cassette&              program,
                                    const std::vector<SharedMatrix>&   F_MO_alpha_sa,
                                    const std::vector<SharedMatrix>&   F_MO_beta_sa,
                                    const std::vector<double>&         E_micro,
                                    const std::vector<double>&         C_micro,
                                    const std::vector<int>&            active) {
        const int n_act  = static_cast<int>(active.size());
        const int n_rot  = n_act * (n_act - 1) / 2;
        const int n_fon  = static_cast<int>(program.n_geminals_active.size());
        const int n_mfon = static_cast<int>(program.m_geminals_active.size());
        const int N      = n_rot + n_fon + n_mfon;

        CombinedGradient result;
        result.n_rot  = n_rot;
        result.n_fon  = n_fon;
        result.n_mfon = n_mfon;
        result.g.resize(N);
        result.H.assign(N * N, 0.0);

        const arch::FONSnapshot& fons = reel.fon_state;

        // --- Gradient ---

        auto g_orb = extract_orbital_gradient(F_gen, active);
        for (int i = 0; i < n_rot; ++i) result.g[i] = g_orb[i];

        auto g_fon = compute_n_fon_gradient(studio, program, fons, E_micro);
        for (int k = 0; k < n_fon; ++k) result.g[n_rot + k] = g_fon[k];

        // --- Hessian ---

        // H_oo diagonal (regularized): max(|h|, H_oo_min) to flip sign of the
        // frozen-Fock 1e Hessian for bonding-antibonding pairs and provide a
        // lower bound on curvature magnitude.
        auto H_oo_diag = compute_orbital_hessian_diag(F_MO_alpha_sa, F_MO_beta_sa,
                                                      C_micro, studio, program, active);
        constexpr double H_oo_min = 0.1;
        for (int i = 0; i < n_rot; ++i) {
            const double h = H_oo_diag[i];
            result.H[i * N + i] = std::max(std::abs(h), H_oo_min);
        }
        if (n_rot > 1) {
            auto H_oo_full = compute_orbital_hessian_full(F_MO_alpha_sa, F_MO_beta_sa,
                                                          C_micro, studio, program, active);
            std::vector<double> evals, evecs;
            jacobi_diagonalize(H_oo_full.data(), n_rot, evals, evecs);
            result.hoo_evals_raw = std::move(evals);
        } else if (n_rot == 1) {
            result.hoo_evals_raw = {H_oo_diag[0]};
        }

        // H_ff (n-FON x n-FON) over active subset.
        auto H_ff = compute_n_fon_hessian(studio, program, fons, E_micro);
        if (n_fon > 0) {
            std::vector<double> H_work(H_ff);
            std::vector<double> evals, evecs;
            jacobi_diagonalize(H_work.data(), n_fon, evals, evecs);
            result.hff_evals_raw = std::move(evals);
            result.hff_raw = H_ff;
        }
        for (int i = 0; i < n_fon; ++i) {
            for (int j = 0; j < n_fon; ++j) {
                result.H[(n_rot + i) * N + (n_rot + j)] = H_ff[i * n_fon + j];
            }
        }

        // H_of: orbital-n-FON cross-coupling (symmetric: H_of^T in lower-left).
        auto H_of = compute_cross_hessian(F_MO_alpha_sa, F_MO_beta_sa,
                                          studio, program, fons, active);
        for (int i = 0; i < n_rot; ++i) {
            for (int k = 0; k < n_fon; ++k) {
                const double v = H_of[i * n_fon + k];
                result.H[i * N + (n_rot + k)] = v;
                result.H[(n_rot + k) * N + i] = v;
            }
        }

        // --- m-FON blocks (g_mfon, H_mm, H_om) ---
        if (n_mfon > 0) {
            std::vector<double> g_mfon, Hmm_diag;
            compute_m_fon_gradient_diag_hessian(studio, program, fons, E_micro,
                                                g_mfon, Hmm_diag);
            for (int g = 0; g < n_mfon; ++g) result.g[n_rot + n_fon + g] = g_mfon[g];

            // H_mm full = diagonal + off-diagonal block. Off-diagonal is zero
            // when m-weights are separable per geminal, non-zero otherwise.
            result.hmm_full = compute_m_fon_offdiag(studio, program, fons, E_micro);
            for (int g = 0; g < n_mfon; ++g) {
                result.hmm_full[g * n_mfon + g] = Hmm_diag[g];
            }

            for (int gi = 0; gi < n_mfon; ++gi) {
                for (int gj = 0; gj < n_mfon; ++gj) {
                    result.H[(n_rot + n_fon + gi) * N + (n_rot + n_fon + gj)]
                        = result.hmm_full[gi * n_mfon + gj];
                }
            }

            auto H_om = compute_m_cross_hessian(F_MO_alpha_sa, F_MO_beta_sa,
                                                studio, program, fons, active);
            for (int i = 0; i < n_rot; ++i) {
                for (int g = 0; g < n_mfon; ++g) {
                    const double v = H_om[i * n_mfon + g];
                    result.H[i * N + (n_rot + n_fon + g)] = v;
                    result.H[(n_rot + n_fon + g) * N + i] = v;
                }
            }

            // H_nm == 0 by separability of SA configs into pure-n / pure-m. [KKK]
        }

        return result;
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GRADIENT_ENGINE_H
