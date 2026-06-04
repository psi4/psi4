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
 * N = n_rot + sum_gen n_fon_gen[gen], where:
 *   n_rot         = n_act*(n_act-1)/2
 *   n_fon_gen[gen]= sa_cassette.geminals_active_gen(gen).size()  (FONs of generation
 *                   gen in the active cassette; gen in [0, n_generations))
 *
 * Combined vector layout: [kappa_01, ..., kappa_{n-1,n}, gen0 FONs, gen1 FONs, ...]
 *   fon_offset[gen] = n_rot + sum_{g<gen} n_fon_gen[g] is the start of gen's block.
 *
 * Components:
 *   g = [g_orb; g_fon[0]; g_fon[1]; ...]
 *   H block layout (block-diagonal across generations):
 *       [ H_oo    H_of[0]  H_of[1] ... ]
 *       [ H_fo[0] H_ff[0]  0       ... ]   (cross-generation FON x FON == 0
 *       [ H_fo[1] 0        H_ff[1] ... ]    by the separability invariant)
 *
 * - g_orb:    orbital gradient from generalized Fock asymmetry
 * - g_fon[g]: generation-g FON gradient via compute_weight_derivs[g] accumulated
 * - H_oo:     orbital-orbital Hessian (diagonal regularized; full A^{1e} for diagnostics)
 * - H_ff[g]:  generation-g FON x FON Hessian (diagonal via d2C, off-diag via mixed derivs)
 * - H_of[g]:  orbital x generation-g-FON cross-coupling (critical for quadratic convergence)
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
/// Layout of g (size N = n_rot + sum_gen n_fon_gen[gen]):
///   [0 .. n_rot)                          kappa orbital rotations
///   [fon_offset[gen] .. +n_fon_gen[gen])  generation-gen FON occupations
///
/// Same layout for H (row-major NxN). Cross-generation FON x FON blocks are
/// identically zero: every config reads geminals of a single generation, so
/// d2C^K / (dx_a dx_b) = 0 across generations a != b (block-diagonal Hessian).
struct CombinedGradient {
    int n_rot = 0;                              ///< Number of orbital rotation parameters
    int n_generations = 0;                      ///< Number of FON generations (gen in [0, n_generations))
    std::array<int, studio::kMaxGen> n_fon_gen{};   ///< FON count per generation
    std::array<int, studio::kMaxGen> fon_offset{};  ///< Joint-vector offset of each generation's block
    int n_fon_total = 0;                        ///< sum_gen n_fon_gen[gen]
    int N = 0;                                  ///< n_rot + n_fon_total
    std::vector<double> g;      ///< Combined gradient (size N)
    std::vector<double> H;      ///< Combined Hessian (size N*N, row-major)
    // Diagnostics (filled only when want_diagnostics), one slot per generation.
    std::vector<double> hoo_evals_raw;  ///< H_oo eigenvalues
    std::array<std::vector<double>, studio::kMaxGen> fon_hess_evals;  ///< [gen] FON-Hessian eigenvalues
    std::array<std::vector<double>, studio::kMaxGen> fon_hess_block;  ///< [gen] FON-Hessian block (n_fon_gen[gen]^2)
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

    /// Compute orbital x generation-gen-FON cross-Hessian H_of[gen].
    ///
    /// H_{(p,q), i} = -2 * sum_L (dC_L / dx_{g_i}) * G_L(p,q)
    ///   where g_i = sa_cassette.geminals_active_gen(gen)[i] (joint position -> absolute geminal)
    ///   and   dC_L = sum_{K in sa_cassette.K_indices} w_K * dC_L^K
    ///   and   G_L(p,q) = n_alpha_Lp * Fa_L[p][q] + n_beta_Lp * Fb_L[p][q]
    ///                  - n_alpha_Lq * Fa_L[q][p] - n_beta_Lq * Fb_L[q][p]
    ///
    /// @return H_of as flat vector (n_rot * n_fon_gen), row-major:
    ///         H_of[rot_idx * n_fon_gen + fon_idx]
    // F_MO_arows_*_L hold the active rows of the per-L MO Fock (row a_idx = MO
    // active[a_idx]); only active x active elements are read here.
    static std::vector<double> compute_cross_hessian(int gen,
                                                     const std::vector<SharedMatrix>& F_MO_arows_a_L,
                                                     const std::vector<SharedMatrix>& F_MO_arows_b_L,
                                                     const studio::Cassette& sa_cassette,
                                                     const studio::FONSnapshot& fons,
                                                     const std::vector<int>& active) {
        const int n_act   = static_cast<int>(active.size());
        const int n_rot   = n_act * (n_act - 1) / 2;
        const auto& gem_active = sa_cassette.geminals_active_gen(gen);
        const int n_fon   = static_cast<int>(gem_active.size());
        const int n_K     = static_cast<int>(sa_cassette.K_indices.size());
        const int n_micro = sa_cassette.n_catalog_microstates();
        const int n_micro_total = sa_cassette.n_total_microstates();

        std::vector<double> H_of(n_rot * n_fon, 0.0);
        // dC_acc is indexed over microstates_active (catalog + extra); dC_K/d2C_K
        // are reset to the catalog count by compute_weight_derivs each call.
        thread_local std::vector<double> dC_acc, dC_K, d2C_K;
        if (static_cast<int>(dC_acc.size()) < n_micro_total) dC_acc.resize(n_micro_total);
        if (static_cast<int>(dC_K.size())   < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())  < n_micro) d2C_K.resize(n_micro);

        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = gem_active[fi];
            for (int L : sa_cassette.microstates_active) dC_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = sa_cassette.K_indices[k];
                const double w_K = sa_cassette.K_weights[k];
                sa_cassette.compute_weight_derivs(gen, K, g, fons, dC_K, d2C_K);
                for (int L : sa_cassette.diag_deps(K).microstate_writes)
                    dC_acc[L] += w_K * dC_K[L];
            }

            for (int L : sa_cassette.microstates_active) {
                if (std::abs(dC_acc[L]) < 1e-14) continue;
                double** Farows_a = F_MO_arows_a_L[L]->pointer(0);
                double** Farows_b = F_MO_arows_b_L[L]->pointer(0);
                const auto& m     = sa_cassette.microstate(L);
                const auto& alpha = m.alpha;
                const auto& beta  = m.beta;

                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j) {
                        const int ai = active[i];
                        const int aj = active[j];
                        const int na_i = alpha[i];
                        const int nb_i = beta[i];
                        const int na_j = alpha[j];
                        const int nb_j = beta[j];

                        const double G_L = na_i * Farows_a[i][aj] + nb_i * Farows_b[i][aj]
                                         - na_j * Farows_a[j][ai] - nb_j * Farows_b[j][ai];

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
    static std::vector<double> compute_orbital_hessian_diag(const std::vector<SharedMatrix>& F_MO_arows_a_L,
                                                            const std::vector<SharedMatrix>& F_MO_arows_b_L,
                                                            const std::vector<double>& C_L,
                                                            const studio::Cassette& sa_cassette,
                                                            const std::vector<int>& active) {
        const int n_act = static_cast<int>(active.size());
        const int n_rot = n_act * (n_act - 1) / 2;

        std::vector<double> H_diag(n_rot, 0.0);

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;

            double** Farows_a = F_MO_arows_a_L[L]->pointer(0);
            double** Farows_b = F_MO_arows_b_L[L]->pointer(0);
            const auto& m     = sa_cassette.microstate(L);
            const auto& alpha = m.alpha;
            const auto& beta  = m.beta;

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
                    const double d_ea = Farows_a[i][ai] - Farows_a[j][aj];
                    const double d_eb = Farows_b[i][ai] - Farows_b[j][aj];

                    H_diag[idx] += 2.0 * C_L[L] * (d_na * d_ea + d_nb * d_eb);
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
        const std::vector<SharedMatrix>& F_MO_arows_a_L,
        const std::vector<SharedMatrix>& F_MO_arows_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active) {

        const int n_act = static_cast<int>(active.size());
        const int n_rot = n_act * (n_act - 1) / 2;

        std::vector<double> H_oo(n_rot * n_rot, 0.0);

        std::vector<std::pair<int, int>> rot_pairs(n_rot);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j)
                    rot_pairs[idx++] = {i, j};
        }

        for (int L : sa_cassette.microstates_active) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            const double CL   = C_L[L];
            double** Farows_a = F_MO_arows_a_L[L]->pointer(0);
            double** Farows_b = F_MO_arows_b_L[L]->pointer(0);
            const auto& m     = sa_cassette.microstate(L);
            const auto& alpha = m.alpha;
            const auto& beta  = m.beta;

            for (int r1 = 0; r1 < n_rot; ++r1) {
                auto [i, j] = rot_pairs[r1];
                const int aj = active[j];
                const int dna = static_cast<int>(alpha[i]) - static_cast<int>(alpha[j]);
                const int dnb = static_cast<int>(beta[i])  - static_cast<int>(beta[j]);

                for (int r2 = r1; r2 < n_rot; ++r2) {
                    auto [p, q] = rot_pairs[r2];
                    const int ap = active[p], aq = active[q];

                    double val = 0.0;

                    // arows row index = active order; first MO index -> its active order.
                    if (dna != 0) {
                        double fa = 0.0;
                        if (i == p) fa += Farows_a[q][aj];
                        if (i == q) fa -= Farows_a[p][aj];
                        if (j == q) fa -= Farows_a[i][ap];
                        if (j == p) fa += Farows_a[i][aq];
                        val += dna * fa;
                    }

                    if (dnb != 0) {
                        double fb = 0.0;
                        if (i == p) fb += Farows_b[q][aj];
                        if (i == q) fb -= Farows_b[p][aj];
                        if (j == q) fb -= Farows_b[i][ap];
                        if (j == p) fb += Farows_b[i][aq];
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
    // Generation-gen FON gradient and Hessian (active subset)
    // ========================================================================

    /// g_fon[i] = sum_L (sum_K w_K * dC_L^K / dx_g_i) * E_L[L]
    ///   where g_i = sa_cassette.geminals_active_gen(gen)[i], x is generation gen's
    ///   FON, and K runs over sa_cassette.K_indices. The K loop accumulates dC[L]
    ///   before dotting against E_L.
    static std::vector<double> compute_fon_gradient(int gen,
                                                    const studio::Cassette& sa_cassette,
                                                    const studio::FONSnapshot& fons,
                                                    const std::vector<double>& E_L) {
        const auto& gem_active = sa_cassette.geminals_active_gen(gen);
        const int n_fon   = static_cast<int>(gem_active.size());
        const int n_K     = static_cast<int>(sa_cassette.K_indices.size());
        const int n_micro = static_cast<int>(E_L.size());

        // Thread-local scratch -- one allocation per thread, reused across calls.
        thread_local std::vector<double> dC_K, d2C_K, dC_acc;
        if (static_cast<int>(dC_K.size())   < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())  < n_micro) d2C_K.resize(n_micro);
        if (static_cast<int>(dC_acc.size()) < n_micro) dC_acc.resize(n_micro);

        std::vector<double> g_fon(n_fon, 0.0);
        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = gem_active[fi];
            for (int L : sa_cassette.microstates_active) dC_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = sa_cassette.K_indices[k];
                const double w_K = sa_cassette.K_weights[k];
                sa_cassette.compute_weight_derivs(gen, K, g, fons, dC_K, d2C_K);
                for (int L : sa_cassette.diag_deps(K).microstate_writes)
                    dC_acc[L] += w_K * dC_K[L];
            }
            double acc = 0.0;
            for (int L : sa_cassette.microstates_active)
                acc += dC_acc[L] * E_L[L];
            g_fon[fi] = acc;
        }
        return g_fon;
    }

    /// H_ff[gen] (n_fon x n_fon, row-major) for generation gen.
    /// H[i,i] = sum_K w_K * sum_L (d2C^K / dx_g_i^2) * E_L[L].
    /// H[i,j] (i!=j) = sum_K w_K * sum_L (d2C^K / dx_g_i dx_g_j) * E_L[L]
    ///   via sa_cassette.compute_mixed_weight_derivs(gen, ...).
    static std::vector<double> compute_fon_hessian(int gen,
                                                   const studio::Cassette& sa_cassette,
                                                   const studio::FONSnapshot& fons,
                                                   const std::vector<double>& E_L) {
        const auto& gem_active = sa_cassette.geminals_active_gen(gen);
        const int n_fon   = static_cast<int>(gem_active.size());
        const int n_K     = static_cast<int>(sa_cassette.K_indices.size());
        const int n_micro = static_cast<int>(E_L.size());

        thread_local std::vector<double> dC_K, d2C_K, d2C_acc, d2C_mix;
        if (static_cast<int>(dC_K.size())    < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size())   < n_micro) d2C_K.resize(n_micro);
        if (static_cast<int>(d2C_acc.size()) < n_micro) d2C_acc.resize(n_micro);
        if (static_cast<int>(d2C_mix.size()) < n_micro) d2C_mix.resize(n_micro);

        std::vector<double> H_ff(n_fon * n_fon, 0.0);
        for (int fi = 0; fi < n_fon; ++fi) {
            const int g = gem_active[fi];
            for (int L : sa_cassette.microstates_active) d2C_acc[L] = 0.0;
            for (int k = 0; k < n_K; ++k) {
                const int    K   = sa_cassette.K_indices[k];
                const double w_K = sa_cassette.K_weights[k];
                sa_cassette.compute_weight_derivs(gen, K, g, fons, dC_K, d2C_K);
                for (int L : sa_cassette.diag_deps(K).microstate_writes)
                    d2C_acc[L] += w_K * d2C_K[L];
            }
            double acc = 0.0;
            for (int L : sa_cassette.microstates_active)
                acc += d2C_acc[L] * E_L[L];
            H_ff[fi * n_fon + fi] = acc;
        }

        for (int fi = 0; fi < n_fon; ++fi) {
            const int g_i = gem_active[fi];
            for (int fj = fi + 1; fj < n_fon; ++fj) {
                const int g_j = gem_active[fj];
                double acc = 0.0;
                for (int k = 0; k < n_K; ++k) {
                    const int    K   = sa_cassette.K_indices[k];
                    const double w_K = sa_cassette.K_weights[k];
                    sa_cassette.compute_mixed_weight_derivs(gen, K, g_i, g_j, fons, d2C_mix);
                    for (int L : sa_cassette.diag_deps(K).microstate_writes)
                        acc += w_K * d2C_mix[L] * E_L[L];
                }
                H_ff[fi * n_fon + fj] = acc;
                H_ff[fj * n_fon + fi] = acc;
            }
        }
        return H_ff;
    }

    // ========================================================================
    // Assembly -- combined gradient g(N) and Hessian H(NxN)
    // ========================================================================

    /// Assemble combined gradient and Hessian for the TRAH solver.
    ///
    /// Layout: first n_rot orbital rotations, then one FON block per generation
    /// (generation gen starts at result.fon_offset[gen], length result.n_fon_gen[gen]
    /// = sa_cassette.geminals_active_gen(gen).size()).
    ///
    /// @param F_gen             Generalized Fock matrix from build_generalized_fock()
    /// @param reel              Reel (provides FON snapshot)
    /// @param sa_cassette           Active cassette (K_indices, K_weights, active subsets;
    ///                              sole holder of catalog tables and stateless formulas)
    /// @param F_MO_arows_a_L   Per-microstate alpha MO Fock active rows
    /// @param F_MO_arows_b_L   Per-microstate beta MO Fock active rows
    /// @param E_L           Microstate energies
    /// @param C_L           Microstate weights
    /// @param active            Active MO indices (absolute, 0-based)
    /// @param want_diagnostics  Fill the raw Hessian arrays (hoo_evals_raw and the
    ///                          per-generation fon_hess_evals/fon_hess_block) read by the
    ///                          debug prints. Off by default; the step never reads them.
    static CombinedGradient compute(SharedMatrix                       F_gen,
                                    studio::Reel&                        reel,
                                    const studio::Cassette&              sa_cassette,
                                    const std::vector<SharedMatrix>&   F_MO_arows_a_L,
                                    const std::vector<SharedMatrix>&   F_MO_arows_b_L,
                                    const std::vector<double>&         E_L,
                                    const std::vector<double>&         C_L,
                                    const std::vector<int>&            active,
                                    bool                               want_diagnostics = false) {
        const int n_act  = static_cast<int>(active.size());
        const int n_rot  = n_act * (n_act - 1) / 2;
        const int n_gen  = sa_cassette.n_generations();

        CombinedGradient result;
        result.n_rot = n_rot;
        result.n_generations = n_gen;
        int acc_off = n_rot;
        for (int gen = 0; gen < n_gen; ++gen) {
            result.n_fon_gen[gen] =
                static_cast<int>(sa_cassette.geminals_active_gen(gen).size());
            result.fon_offset[gen] = acc_off;
            acc_off += result.n_fon_gen[gen];
        }
        result.n_fon_total = acc_off - n_rot;
        const int N = acc_off;
        result.N = N;
        result.g.assign(N, 0.0);
        result.H.assign(N * N, 0.0);

        const studio::FONSnapshot& fons = reel.fon_state;

        // --- Gradient (orbital) ---
        auto g_orb = extract_orbital_gradient(F_gen, active);
        for (int i = 0; i < n_rot; ++i) result.g[i] = g_orb[i];

        // --- Hessian: H_oo diagonal (regularized) ---
        // max(|h|, H_oo_min) flips the sign of the frozen-Fock 1e Hessian for
        // bonding-antibonding pairs and bounds curvature magnitude below.
        auto H_oo_diag = compute_orbital_hessian_diag(F_MO_arows_a_L, F_MO_arows_b_L,
                                                      C_L, sa_cassette, active);
        constexpr double H_oo_min = 0.1;
        for (int i = 0; i < n_rot; ++i) {
            const double h = H_oo_diag[i];
            result.H[i * N + i] = std::max(std::abs(h), H_oo_min);
        }
        // Orbital-Hessian spectrum for diagnostics; the step uses the diagonal above.
        if (want_diagnostics) {
            if (n_rot > 1) {
                auto H_oo_full = compute_orbital_hessian_full(F_MO_arows_a_L, F_MO_arows_b_L,
                                                              C_L, sa_cassette, active);
                std::vector<double> evals, evecs;
                lapack_diagonalize(H_oo_full.data(), n_rot, evals, evecs);
                result.hoo_evals_raw = std::move(evals);
            } else if (n_rot == 1) {
                result.hoo_evals_raw = {H_oo_diag[0]};
            }
        }

        // --- Per-generation FON blocks: g_fon[gen], H_ff[gen] diagonal block,
        //     H_of[gen] orbital cross-coupling. Cross-generation FON x FON blocks
        //     are identically zero (block-diagonal Hessian) and never written. ---
        for (int gen = 0; gen < n_gen; ++gen) {
            const int nf  = result.n_fon_gen[gen];
            if (nf == 0) continue;
            const int off = result.fon_offset[gen];

            auto g_fon = compute_fon_gradient(gen, sa_cassette, fons, E_L);
            for (int k = 0; k < nf; ++k) result.g[off + k] = g_fon[k];

            auto H_ff = compute_fon_hessian(gen, sa_cassette, fons, E_L);
            for (int i = 0; i < nf; ++i)
                for (int j = 0; j < nf; ++j)
                    result.H[(off + i) * N + (off + j)] = H_ff[i * nf + j];

            // H_of[gen]: orbital x gen-FON cross-coupling (symmetric across diagonal).
            auto H_of = compute_cross_hessian(gen, F_MO_arows_a_L, F_MO_arows_b_L,
                                              sa_cassette, fons, active);
            for (int i = 0; i < n_rot; ++i)
                for (int k = 0; k < nf; ++k) {
                    const double v = H_of[i * nf + k];
                    result.H[i * N + (off + k)] = v;
                    result.H[(off + k) * N + i] = v;
                }

            // Diagnostics: per-generation FON-Hessian spectrum + block.
            if (want_diagnostics) {
                std::vector<double> H_work(H_ff);
                std::vector<double> evals, evecs;
                lapack_diagonalize(H_work.data(), nf, evals, evecs);
                result.fon_hess_evals[gen] = std::move(evals);
                result.fon_hess_block[gen] = std::move(H_ff);
            }
        }

        return result;
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GRADIENT_ENGINE_H
