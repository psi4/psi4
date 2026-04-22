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
 * N = n_rot + n_fon, where:
 *   n_rot = n_act*(n_act-1)/2 = 6 for REKS(4,4), 1 for REKS(2,2)
 *   n_fon = n_n_geminals     = 2 for REKS(4,4), 1 for REKS(2,2)
 *
 * Combined vector layout: [kappa_01, kappa_02, ..., kappa_{n-1,n}, f_0, f_1, ...]
 *
 * Components:
 *   g = [g_orb; g_fon]                    -- gradient
 *   H = [H_oo  H_of]                     -- Hessian
 *       [H_of^T H_ff]
 *
 * - g_orb:  orbital gradient from generalized Fock asymmetry
 * - g_fon:  FON gradient from weight derivatives * microstate energies
 * - H_oo:   orbital-orbital Hessian (diagonal, regularized; full A^{1e} available)
 * - H_ff:   FON-FON Hessian (exact, from compute_target_hessian)
 * - H_of:   orbital-FON cross-coupling (the critical piece for quadratic convergence)
 */

#include <vector>
#include <cmath>

#include "reks_active_space.h"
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
/// Same layout for H as a row-major NxN block matrix. The H_nm block (n-FON
/// x m-FON) is identically zero because every SA microstate separates into
/// pure-n (PPS) or pure-m (OSSx) factors, giving d2C^K / (dn dm) = 0 per
/// config. The invariant is re-checked at build time by
/// cmake/scripts/validate_reks_separability.py.
struct CombinedGradient {
    int n_rot;                  ///< Number of orbital rotation parameters
    int n_fon;                  ///< Number of n-FON parameters
    int n_mfon = 0;             ///< Number of m-FON parameters (0 when inactive)
    std::vector<double> g;      ///< Combined gradient (size n_rot + n_fon + n_mfon)
    std::vector<double> H;      ///< Combined Hessian (size N*N, row-major)
    int n_hff_clipped = 0;              ///< Number of H_ff eigenvalues clipped (diagnostics)
    std::vector<double> hff_evals_raw;  ///< H_ff eigenvalues before clipping
    std::vector<double> hff_raw;        ///< Raw H_ff matrix (n_fon x n_fon) before clipping
    std::vector<double> hoo_evals_raw;  ///< H_oo eigenvalues (diagnostics)
    std::vector<double> hoo_full;       ///< Full A^{1e} matrix (n_rot x n_rot, raw, for SR1 init)
    std::vector<double> hmm_diag;       ///< H_mm diagonal (size n_mfon) (diagnostics)
    std::vector<double> hmm_full;       ///< Full H_mm (size n_mfon*n_mfon) incl off-diag
    std::vector<double> hom_raw;        ///< Raw H_om (size n_rot*n_mfon) cross block
};

/// Static methods assembling gradient and Hessian for TRAH from REKS quantities.
class REKSGradientEngine {
   public:
    // ========================================================================
    // Step 2: Orbital gradient from generalized Fock matrix
    // ========================================================================

    /// Extract active-active orbital gradient from generalized Fock matrix.
    ///
    /// g_orb(i,j) = -2 * (F_gen[ai][aj] - F_gen[aj][ai])
    ///
    /// The generalized Fock asymmetry F_gen[i][j] - F_gen[j][i] equals
    /// -dE/d(kappa_{ij}) for the rotation C_new = C * exp(K) with
    /// K[i][j] = +kappa, K[j][i] = -kappa. The negative sign converts
    /// this to the true energy gradient dE/d(kappa_{ij}).
    ///
    /// At convergence F_gen is symmetric (generalized Brillouin condition),
    /// so g_orb -> 0. The asymmetry measures how far orbitals are from optimal.
    ///
    /// @param F_gen   Asymmetric generalized Fock matrix [nmo x nmo]
    /// @param active  Active MO indices (size n_act), absolute indices in F_gen
    /// @return Orbital gradient vector (size n_act*(n_act-1)/2)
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
    // Step 3: Orbital-FON cross-Hessian (the critical coupling piece)
    // ========================================================================

    /// Compute orbital-FON cross-Hessian H_of.
    ///
    /// H_{(p,q), k} = -2 * sum_L (dC_L/df_k) * G_L(p,q)
    ///
    /// where G_L(p,q) is the per-microstate contribution to Fock asymmetry:
    ///   G_L(p,q) = n_alpha_Lp * Fa_L[p][q] + n_beta_Lp * Fb_L[p][q]
    ///            - n_alpha_Lq * Fa_L[q][p] - n_beta_Lq * Fb_L[q][p]
    ///
    /// The negative sign matches the orbital gradient convention:
    ///   g_orb = -2*(F_gen[i][j] - F_gen[j][i]) = dE/d(kappa)
    ///   H_of = d(g_orb)/d(f) = -d(G)/d(f)
    ///
    /// Without H_of: alternating optimization, linear convergence.
    /// With H_of: coupled optimization, quadratic convergence.
    /// Cost: O(n_n_geminals * n_sa_micro * n_act^2), negligible.
    ///
    /// @return H_of as flat vector (n_rot * n_n_geminals), row-major:
    ///         H_of[rot_idx * n_n_geminals + fon_idx]
    static std::vector<double> compute_cross_hessian(const std::vector<SharedMatrix>& F_MO_alpha_sa,
                                                     const std::vector<SharedMatrix>& F_MO_beta_sa,
                                                     const REKSActiveSpace* active_space,
                                                     const std::vector<int>& active) {
        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        int n_fon = active_space->n_n_geminals();
        int n_sa_micro = active_space->n_sa_microstates();

        std::vector<double> H_of(n_rot * n_fon, 0.0);

        for (int k = 0; k < n_fon; ++k) {
            // dC_L/df_k for all microstates
            std::vector<double> dC(active_space->n_microstates(), 0.0);
            std::vector<double> d2C(active_space->n_microstates(), 0.0);
            active_space->compute_weight_derivs(dC, d2C, k);

            for (int L = 0; L < n_sa_micro; ++L) {
                if (std::abs(dC[L]) < 1e-14) continue;

                double** Fa = F_MO_alpha_sa[L]->pointer(0);
                double** Fb = F_MO_beta_sa[L]->pointer(0);

                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j) {
                        int ai = active[i];
                        int aj = active[j];
                        int na_i = active_space->alpha_occ(L, i);
                        int nb_i = active_space->beta_occ(L, i);
                        int na_j = active_space->alpha_occ(L, j);
                        int nb_j = active_space->beta_occ(L, j);

                        // Per-microstate orbital gradient contribution
                        double G_L = na_i * Fa[ai][aj] + nb_i * Fb[ai][aj]
                                   - na_j * Fa[aj][ai] - nb_j * Fb[aj][ai];

                        H_of[idx * n_fon + k] += -2.0 * dC[L] * G_L;
                        ++idx;
                    }
                }
            }
        }
        return H_of;
    }

    // ========================================================================
    // Step 4: Orbital-orbital Hessian (diagonal approximation)
    // ========================================================================

    /// Compute diagonal approximation to active-active orbital Hessian.
    ///
    /// H_oo[(i,j),(i,j)] ~ 2 * sum_L C_L * sum_sigma
    ///     (n_sigma_Li - n_sigma_Lj) * (F_sigma_L[ai][ai] - F_sigma_L[aj][aj])
    ///
    /// This captures the orbital energy difference weighted by occupation difference.
    /// Can be negative (bonding-antibonding pair). AH handles indefinite H correctly.
    ///
    /// @return H_oo diagonal vector (size n_rot)
    static std::vector<double> compute_orbital_hessian_diag(const std::vector<SharedMatrix>& F_MO_alpha_sa,
                                                            const std::vector<SharedMatrix>& F_MO_beta_sa,
                                                            const std::vector<double>& C_micro,
                                                            const REKSActiveSpace* active_space,
                                                            const std::vector<int>& active) {
        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        int n_sa_micro = active_space->n_sa_microstates();

        std::vector<double> H_diag(n_rot, 0.0);

        for (int L = 0; L < n_sa_micro; ++L) {
            if (std::abs(C_micro[L]) < 1e-14) continue;

            double** Fa = F_MO_alpha_sa[L]->pointer(0);
            double** Fb = F_MO_beta_sa[L]->pointer(0);

            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active[i];
                    int aj = active[j];
                    int na_i = active_space->alpha_occ(L, i);
                    int nb_i = active_space->beta_occ(L, i);
                    int na_j = active_space->alpha_occ(L, j);
                    int nb_j = active_space->beta_occ(L, j);

                    double d_na = na_i - na_j;
                    double d_nb = nb_i - nb_j;
                    double d_ea = Fa[ai][ai] - Fa[aj][aj];
                    double d_eb = Fb[ai][ai] - Fb[aj][aj];

                    H_diag[idx] += 2.0 * C_micro[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx;
                }
            }
        }
        return H_diag;
    }

    // ========================================================================
    // Step 4b: Full orbital-orbital Hessian matrix
    // ========================================================================

    /// Compute full active-active orbital Hessian matrix.
    ///
    /// H_oo[idx_ij, idx_pq] = d(g_orb_ij) / d(kappa_pq)
    ///   = -2 * sum_L C_L * sum_sigma (n_sigma_iL - n_sigma_jL) *
    ///     (delta_ip * F_sigma_L[aq][aj] - delta_iq * F_sigma_L[ap][aj]
    ///     - delta_jq * F_sigma_L[ai][ap] + delta_jp * F_sigma_L[ai][aq])
    ///
    /// This is -4 * A_{ij,pq} from Filatov 2024, Eq. 27.
    /// Weight C_L is a parameter for reuse in CP-REKS gradient (different weights).
    ///
    /// @return H_oo as flat vector (n_rot * n_rot), row-major, symmetric
    static std::vector<double> compute_orbital_hessian_full(
        const std::vector<SharedMatrix>& F_MO_alpha_sa,
        const std::vector<SharedMatrix>& F_MO_beta_sa,
        const std::vector<double>& C_L,
        const REKSActiveSpace* active_space,
        const std::vector<int>& active) {

        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        int n_sa = active_space->n_sa_microstates();

        std::vector<double> H_oo(n_rot * n_rot, 0.0);

        // Build rotation pair table: idx -> (i_loc, j_loc)
        std::vector<std::pair<int, int>> rot_pairs(n_rot);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j)
                    rot_pairs[idx++] = {i, j};
        }

        for (int L = 0; L < n_sa; ++L) {
            if (std::abs(C_L[L]) < 1e-14) continue;
            double CL = C_L[L];
            double** Fa = F_MO_alpha_sa[L]->pointer(0);
            double** Fb = F_MO_beta_sa[L]->pointer(0);

            for (int r1 = 0; r1 < n_rot; ++r1) {
                auto [i, j] = rot_pairs[r1];
                int ai = active[i], aj = active[j];
                int dna = active_space->alpha_occ(L, i) - active_space->alpha_occ(L, j);
                int dnb = active_space->beta_occ(L, i) - active_space->beta_occ(L, j);

                for (int r2 = r1; r2 < n_rot; ++r2) {
                    auto [p, q] = rot_pairs[r2];
                    int ap = active[p], aq = active[q];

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

                    double h = -2.0 * CL * val;
                    H_oo[r1 * n_rot + r2] += h;
                    if (r1 != r2) H_oo[r2 * n_rot + r1] += h;
                }
            }
        }

        return H_oo;
    }

    // ========================================================================
    // Step 4c: Orbital-m-FON cross-Hessian
    // ========================================================================

    /// Compute orbital-m-FON cross-Hessian H_om (parallel to compute_cross_hessian).
    ///
    /// H_{(p,q), g} = -2 * sum_K w_K * sum_L (dC_L^K / dm_g) * G_L(p,q)
    ///
    /// where the outer sum runs over every MWeightContribution {K, dC, d2C}
    /// produced by active_space->compute_m_weight_derivs(g). REKS(4,4)
    /// returns one contribution per g; REKS(6,6) returns two per g because
    /// each m-geminal drives two distinct configs with distinct SA weights,
    /// so a singular-K API would silently drop ~half of H_om.
    ///
    /// Weight snapshot w_configs_sa is built by the caller in the same form
    /// used by REKSActiveSpace::optimize_m_geminals (reks_active_space.cc:1438-1445).
    ///
    /// @return H_om as flat vector (n_rot * n_mfon), row-major:
    ///         H_om[rot_idx * n_mfon + g]
    static std::vector<double> compute_m_cross_hessian(
        const std::vector<SharedMatrix>& F_MO_alpha_sa,
        const std::vector<SharedMatrix>& F_MO_beta_sa,
        REKSActiveSpace* active_space,
        const std::vector<double>& w_configs_sa,
        const std::vector<int>& active) {

        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        int n_mfon = active_space->n_m_geminals();
        int n_sa_micro = active_space->n_sa_microstates();

        std::vector<double> H_om(n_rot * n_mfon, 0.0);

        for (int g = 0; g < n_mfon; ++g) {
            auto contribs = active_space->compute_m_weight_derivs(g);
            for (const auto& c : contribs) {
                const double wK = w_configs_sa[c.config_K];

                for (int L = 0; L < n_sa_micro; ++L) {
                    if (std::abs(c.dC[L]) < 1e-14) continue;

                    double** Fa = F_MO_alpha_sa[L]->pointer(0);
                    double** Fb = F_MO_beta_sa[L]->pointer(0);

                    int idx = 0;
                    for (int i = 0; i < n_act; ++i) {
                        for (int j = i + 1; j < n_act; ++j) {
                            int ai = active[i];
                            int aj = active[j];
                            int na_i = active_space->alpha_occ(L, i);
                            int nb_i = active_space->beta_occ(L, i);
                            int na_j = active_space->alpha_occ(L, j);
                            int nb_j = active_space->beta_occ(L, j);

                            double G_L = na_i * Fa[ai][aj] + nb_i * Fb[ai][aj]
                                       - na_j * Fa[aj][ai] - nb_j * Fb[aj][ai];

                            H_om[idx * n_mfon + g] += -2.0 * wK * c.dC[L] * G_L;
                            ++idx;
                        }
                    }
                }
            }
        }
        return H_om;
    }

    // ========================================================================
    // Step 5: Assembly -- combined gradient g(N) and Hessian H(NxN)
    // ========================================================================

    /// Assemble combined gradient and Hessian for the TRAH solver.
    ///
    /// Layout: first n_rot orbital rotations, then n_fon n-FON, then n_mfon m-FON.
    ///
    /// @param F_gen             Generalized Fock matrix from build_generalized_fock()
    /// @param F_MO_alpha_sa     Per-microstate alpha MO Fock matrices
    /// @param F_MO_beta_sa      Per-microstate beta MO Fock matrices
    /// @param E_micro           Microstate energies
    /// @param C_micro           Microstate weights
    /// @param active_space      Active space object (for occupations, derivatives)
    /// @param active            Active MO indices (absolute, 0-based)
    /// @param n_mfon_effective  Number of m-FON variables to include. Negative:
    ///                          use active_space->n_m_geminals() (physical).
    ///                          Zero: skip m-FON entirely (REKS(2,2) path that
    ///                          preserves pre-m-FON baseline bitwise).
    static CombinedGradient compute(SharedMatrix F_gen, const std::vector<SharedMatrix>& F_MO_alpha_sa,
                                    const std::vector<SharedMatrix>& F_MO_beta_sa,
                                    const std::vector<double>& E_micro, const std::vector<double>& C_micro,
                                    REKSActiveSpace* active_space, const std::vector<int>& active,
                                    int n_mfon_effective = -1) {
        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        int n_fon = active_space->n_n_geminals();
        int n_mfon = (n_mfon_effective < 0) ? active_space->n_m_geminals()
                                            : n_mfon_effective;
        int N = n_rot + n_fon + n_mfon;

        CombinedGradient result;
        result.n_rot = n_rot;
        result.n_fon = n_fon;
        result.n_mfon = n_mfon;
        result.g.resize(N);
        result.H.assign(N * N, 0.0);

        // SA-phase config weight snapshot (parallel to reks_active_space.cc:1438-1445
        // optimize_m_geminals call site). Caller-built because the engine runs in SCF
        // phase: sa_config_weight + hs_weight.
        std::vector<double> w_configs_sa;
        if (n_mfon > 0) {
            w_configs_sa.assign(active_space->n_configs(), 0.0);
            for (int K = 0; K < active_space->n_sa_configs(); ++K)
                w_configs_sa[K] = active_space->sa_config_weight(K);
            if (active_space->has_hs())
                w_configs_sa[active_space->hs_config_index()] = active_space->hs_weight();
        }

        // --- Gradient ---

        // g_orb: orbital gradient from generalized Fock asymmetry
        auto g_orb = extract_orbital_gradient(F_gen, active);
        for (int i = 0; i < n_rot; ++i) {
            result.g[i] = g_orb[i];
        }

        // g_fon: FON gradient from weight derivatives * microstate energies
        auto g_fon = active_space->compute_target_gradient(E_micro);
        for (int k = 0; k < n_fon; ++k) {
            result.g[n_rot + k] = g_fon[k];
        }

        // --- Hessian ---

        // H_oo: diagonal approximation with regularization.
        //
        // The frozen-Fock Hessian A^{1e} is negative definite for bonding-antibonding
        // pairs because (n_i - n_j)(eps_i - eps_j) < 0. The true Hessian A^{1e} + A^{2e}
        // is positive definite at the minimum, but A^{2e} (2-electron Fock response)
        // requires JK builds and is not available here.
        //
        // Regularization: use max(|h|, H_oo_min) to flip sign and provide a lower bound.
        // This overestimates curvature (conservative steps) but gives correct direction.
        auto H_oo_diag = compute_orbital_hessian_diag(F_MO_alpha_sa, F_MO_beta_sa, C_micro, active_space, active);
        constexpr double H_oo_min = 0.1;  // minimum orbital Hessian magnitude
        for (int i = 0; i < n_rot; ++i) {
            double h = H_oo_diag[i];
            result.H[i * N + i] = std::max(std::abs(h), H_oo_min);
        }
        // Compute and store full A^{1e} for SR1 initialization and diagnostics
        if (n_rot > 1) {
            auto H_oo_full = compute_orbital_hessian_full(
                F_MO_alpha_sa, F_MO_beta_sa, C_micro, active_space, active);
            result.hoo_full = std::move(H_oo_full);

            // Eigenvalue diagnostics
            std::vector<double> H_work(result.hoo_full.begin(), result.hoo_full.end());
            std::vector<double> evals, evecs;
            jacobi_diagonalize(H_work.data(), n_rot, evals, evecs);
            result.hoo_evals_raw = std::move(evals);
        } else if (n_rot == 1) {
            result.hoo_evals_raw = {H_oo_diag[0]};
        }

        // H_ff: FON-FON (exact, already implemented in active_space)
        auto H_ff = active_space->compute_target_hessian(E_micro);
        // Save raw eigenvalues (diagnostics)
        if (n_fon > 0) {
            std::vector<double> H_work(H_ff.begin(), H_ff.end());
            std::vector<double> evals, evecs;
            jacobi_diagonalize(H_work.data(), n_fon, evals, evecs);
            result.hff_evals_raw = std::move(evals);
            result.hff_raw = H_ff;  // raw H_ff matrix for printing
        }
        // Clipping disabled — raw H_ff used directly
        // result.n_hff_clipped = clip_negative_eigenvalues(
        //     H_ff.data(), n_fon, constants::H_FF_EIGENVALUE_FLOOR);
        result.n_hff_clipped = 0;
        for (int i = 0; i < n_fon; ++i) {
            for (int j = 0; j < n_fon; ++j) {
                result.H[(n_rot + i) * N + (n_rot + j)] = H_ff[i * n_fon + j];
            }
        }

        // H_of: orbital-n-FON cross-coupling (symmetric: H_of^T in lower-left)
        auto H_of = compute_cross_hessian(F_MO_alpha_sa, F_MO_beta_sa, active_space, active);
        for (int i = 0; i < n_rot; ++i) {
            for (int k = 0; k < n_fon; ++k) {
                result.H[i * N + (n_rot + k)] = H_of[i * n_fon + k];
                result.H[(n_rot + k) * N + i] = H_of[i * n_fon + k];
            }
        }

        // --- m-FON blocks (g_mfon, H_mm, H_om) ---
        // Skipped entirely when n_mfon == 0 (REKS(2,2) path or variants whose
        // compute_m_weight_derivs returns empty for every geminal).
        if (n_mfon > 0) {
            // g_mfon and H_mm diagonal via existing per-geminal energy derivs
            // (internally sums across multi-contribution per g for REKS(6,6)).
            result.hmm_diag.assign(n_mfon, 0.0);
            result.hmm_full.assign(n_mfon * n_mfon, 0.0);
            for (int g = 0; g < n_mfon; ++g) {
                double dE = 0.0, d2E = 0.0;
                active_space->compute_m_geminal_energy_derivs(
                    g, w_configs_sa, E_micro, dE, d2E);
                result.g[n_rot + n_fon + g] = dE;
                result.hmm_diag[g] = d2E;
                result.hmm_full[g * n_mfon + g] = d2E;
            }

            // H_mm off-diagonal: REKS(6,6) mixed helpers carry unconditional
            // non-zero constants that do not vanish at m=1, so H_mm is
            // structurally non-diagonal there. Other variants return empty
            // (diagonal H_mm).
            int n_sa_micro = active_space->n_sa_microstates();
            for (int gi = 0; gi < n_mfon; ++gi) {
                for (int gj = gi + 1; gj < n_mfon; ++gj) {
                    double Hmm_ij = 0.0;
                    for (const auto& c : active_space->compute_m_mixed_weight_derivs(gi, gj)) {
                        const double wK = w_configs_sa[c.config_K];
                        for (int L = 0; L < n_sa_micro; ++L) {
                            Hmm_ij += wK * c.d2C_mixed[L] * E_micro[L];
                        }
                    }
                    result.hmm_full[gi * n_mfon + gj] = Hmm_ij;
                    result.hmm_full[gj * n_mfon + gi] = Hmm_ij;
                }
            }

            // Assemble H_mm block into N-layout.
            for (int gi = 0; gi < n_mfon; ++gi) {
                for (int gj = 0; gj < n_mfon; ++gj) {
                    result.H[(n_rot + n_fon + gi) * N + (n_rot + n_fon + gj)]
                        = result.hmm_full[gi * n_mfon + gj];
                }
            }

            // H_om: orbital x m-FON cross-coupling.
            auto H_om = compute_m_cross_hessian(
                F_MO_alpha_sa, F_MO_beta_sa, active_space, w_configs_sa, active);
            result.hom_raw = H_om;
            for (int i = 0; i < n_rot; ++i) {
                for (int g = 0; g < n_mfon; ++g) {
                    result.H[i * N + (n_rot + n_fon + g)] = H_om[i * n_mfon + g];
                    result.H[(n_rot + n_fon + g) * N + i] = H_om[i * n_mfon + g];
                }
            }

            // H_nm = 0 identically across all current SA variants: every SA
            // config is separable into pure-n (PPS) or pure-m (OSSx) dependency,
            // so d2C/(dn dm) = 0 for each config -> H_nm = 0. The invariant
            // is re-checked at build time by
            // cmake/scripts/validate_reks_separability.py. The
            // (n_rot..n_rot+n_fon) x (n_rot+n_fon..N) block stays at the zero
            // initialisation above.
        }

        return result;
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GRADIENT_ENGINE_H
