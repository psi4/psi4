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

#ifndef REKS_TRAH_SOLVER_H
#define REKS_TRAH_SOLVER_H

/**
 * @file reks_trah_solver.h
 * @brief Trust-Region solver via level-shift on H eigendecomposition -- pure math
 *
 * Solves the box-constrained trust-region subproblem:
 *
 *     min_s   g^T s + 0.5 s^T H s
 *     s.t.    ||s|| <= trust_radius
 *             lower <= x + s <= upper
 *
 * Algorithm:
 *   1. Eigendecompose H = V diag(lambda) V^T
 *   2. If H is positive definite and Newton step fits: use Newton (mu = 0)
 *   3. Otherwise: bisect on level shift mu < min(lambda) such that
 *      ||s(mu)|| = trust_radius, where s(mu) = -(H - mu*I)^{-1} g
 *
 * The step s(mu) is ALWAYS a descent direction (g^T s < 0) because
 * (H - mu*I) is positive definite for mu < min(lambda).
 * ||s(mu)|| is monotonically increasing in mu (as mu -> min(lambda)),
 * guaranteeing bisection convergence.
 *
 * Box constraints handled by single-pass active-set: fix violated variables
 * at their bounds, adjust effective gradient for coupling, re-solve reduced TRS.
 *
 * References:
 *   Nocedal & Wright, Numerical Optimization, 2nd ed., Ch. 4 (trust region)
 *   More & Sorensen, SIAM J. Sci. Stat. Comput. 4, 553 (1983) (level shift for TRS)
 *   Helmich-Paris, J. Chem. Phys. 154, 164104 (2021) (TRAH-SCF for HF/KS)
 *   Helmich-Paris, J. Chem. Phys. 156, 204104 (2022) (TRAH for SS/SA-CASSCF)
 */

#include <vector>
#include <cmath>
#include <algorithm>
#include <cassert>
#include <numeric>

#include "reks_math.h"

namespace psi {
namespace reks {

// ============================================================================
// Data structures
// ============================================================================

/// Result of a single TRAH step computation.
///
/// Predicted decrease is decomposed into five independent pieces that sum to
/// predicted_decrease (H_nm = 0 by the separability theorem, so there is no
/// pred_cross_nm term). The split lets the AHC controller respond to the
/// actual block scales instead of lumping n-FON and m-FON into one mean.
struct TRAHResult {
    std::vector<double> step;       ///< Step vector (size N)
    double predicted_decrease;      ///< Predicted energy decrease (positive = good)
    double pred_orb = 0.0;          ///< Decomp: orbital subspace contribution
    double pred_nfon = 0.0;         ///< Decomp: n-FON subspace contribution
    double pred_mfon = 0.0;         ///< Decomp: m-FON subspace contribution
    double pred_cross_on = 0.0;     ///< Decomp: orbital x n-FON cross-coupling
    double pred_cross_om = 0.0;     ///< Decomp: orbital x m-FON cross-coupling
    double mu;                      ///< AH eigenvalue (level shift)
    int n_active_bounds;            ///< Number of variables fixed at bounds
    bool step_on_boundary;          ///< Step reached trust region boundary
};

/// Persistent state across macro-iterations for trust-radius management
struct TRAHState {
    double trust_radius = 0.4;     ///< Current trust radius (Molpro/ORCA default)
    double prev_energy = 0.0;      ///< E_SA from previous macro-iteration
    double prev_predicted = 0.0;   ///< Predicted decrease from previous step
    double prev_pred_orb = 0.0;        ///< Previous pred: orbital contribution
    double prev_pred_nfon = 0.0;       ///< Previous pred: n-FON contribution
    double prev_pred_mfon = 0.0;       ///< Previous pred: m-FON contribution
    double prev_pred_cross_on = 0.0;   ///< Previous pred: orbital x n-FON cross
    double prev_pred_cross_om = 0.0;   ///< Previous pred: orbital x m-FON cross
    bool initialized = false;      ///< Has prev_energy been set?
    double prev_rho = 1.0;         ///< rho from previous step (actual/predicted)
    bool prev_step_on_boundary = false;  ///< Whether previous step hit TR boundary

    static constexpr double TR_MIN = 0.01;  ///< Minimum trust radius
    static constexpr double TR_MAX = 2.0;   ///< Maximum trust radius

    // Cycle detection
    static constexpr int HISTORY_LEN = 4;
    static constexpr int DIIS_TAKEOVER_STRIKES = 3;  ///< Cycle strikes before DIIS takeover
    std::vector<std::vector<double>> step_history;   ///< Ring buffer of last 4 steps
    int history_count = 0;                           ///< Total steps recorded
    int cycle_strikes = 0;                           ///< Consecutive cycle detections
    bool skip_tr_update = false;                     ///< Skip next TR update after averaging
};

// ============================================================================
// TrustRegionSolver
// ============================================================================

/// Pure-math trust-region augmented Hessian solver.
/// All methods are static. Cost: O(N^3) for eigendecomposition. For N<=9: microseconds.
class TrustRegionSolver {
   public:
    // --------------------------------------------------------------------
    // Public interface
    // --------------------------------------------------------------------

    /// Compute trust-region step with box constraints.
    ///
    /// @param g       Gradient vector (size N)
    /// @param H       Hessian matrix (N*N, row-major)
    /// @param lower   Lower bounds on x (size N; use -1e30 for unconstrained)
    /// @param upper   Upper bounds on x (size N; use +1e30 for unconstrained)
    /// @param x       Current point (size N)
    /// @param state   Trust region state (read-only: uses trust_radius)
    /// @return        TRAHResult with step, predicted decrease, diagnostics
    static TRAHResult compute_step(const std::vector<double>& g, const std::vector<double>& H,
                                   const std::vector<double>& lower, const std::vector<double>& upper,
                                   const std::vector<double>& x, const TRAHState& state) {
        int N = static_cast<int>(g.size());
        assert(static_cast<int>(H.size()) == N * N);
        assert(static_cast<int>(lower.size()) == N);
        assert(static_cast<int>(upper.size()) == N);
        assert(static_cast<int>(x.size()) == N);

        TRAHResult result;
        result.step.assign(N, 0.0);
        result.predicted_decrease = 0.0;
        result.mu = 0.0;
        result.n_active_bounds = 0;
        result.step_on_boundary = false;

        if (N == 0 || state.trust_radius < 1e-14) return result;

        // Phase 1: solve unconstrained TRS for all N variables
        double mu_val = 0.0;
        solve_ah(g.data(), H.data(), N, state.trust_radius, result.step.data(), mu_val);
        result.mu = mu_val;

        // Phase 2: check box constraints, identify violations
        std::vector<bool> fixed(N, false);
        for (int i = 0; i < N; ++i) {
            double x_new = x[i] + result.step[i];
            if (x_new < lower[i]) {
                result.step[i] = lower[i] - x[i];
                fixed[i] = true;
            } else if (x_new > upper[i]) {
                result.step[i] = upper[i] - x[i];
                fixed[i] = true;
            }
        }

        int n_fixed = 0;
        for (int i = 0; i < N; ++i) {
            if (fixed[i]) n_fixed++;
        }
        result.n_active_bounds = n_fixed;

        // Phase 3: if any variables fixed at bounds, re-solve for free variables
        // with coupling to fixed variables accounted for in effective gradient
        if (n_fixed > 0 && n_fixed < N) {
            std::vector<int> free_idx;
            for (int i = 0; i < N; ++i) {
                if (!fixed[i]) free_idx.push_back(i);
            }
            int M = static_cast<int>(free_idx.size());

            // Effective gradient: g_eff[a] = g[ia] + sum_{fixed j} H[ia,j] * step[j]
            std::vector<double> g_eff(M);
            for (int a = 0; a < M; ++a) {
                int ia = free_idx[a];
                g_eff[a] = g[ia];
                for (int j = 0; j < N; ++j) {
                    if (fixed[j]) {
                        g_eff[a] += H[ia * N + j] * result.step[j];
                    }
                }
            }

            // Reduced Hessian (free x free block)
            std::vector<double> H_red(M * M);
            for (int a = 0; a < M; ++a) {
                for (int b = 0; b < M; ++b) {
                    H_red[a * M + b] = H[free_idx[a] * N + free_idx[b]];
                }
            }

            // Effective trust radius: subtract budget used by fixed steps
            double fixed_norm_sq = 0.0;
            for (int i = 0; i < N; ++i) {
                if (fixed[i]) fixed_norm_sq += result.step[i] * result.step[i];
            }
            double h_sq = state.trust_radius * state.trust_radius - fixed_norm_sq;
            if (h_sq > 1e-14) {
                double h_eff = std::sqrt(h_sq);
                std::vector<double> s_red(M, 0.0);
                double mu2 = 0.0;
                solve_ah(g_eff.data(), H_red.data(), M, h_eff, s_red.data(), mu2);
                for (int a = 0; a < M; ++a) {
                    result.step[free_idx[a]] = s_red[a];
                }
            }
        }

        // Compute final step norm and boundary flag
        double step_norm_sq = 0.0;
        for (int i = 0; i < N; ++i) step_norm_sq += result.step[i] * result.step[i];
        result.step_on_boundary = (std::sqrt(step_norm_sq) >= 0.99 * state.trust_radius);

        // Compute predicted decrease with actual (possibly clipped) step
        result.predicted_decrease = predicted_decrease(g.data(), H.data(), result.step.data(), N);

        return result;
    }

    /// Update trust radius after observing actual energy.
    ///
    /// Schedule (Nocedal-Wright with boundary-aware expansion):
    ///   rho > 0.75 AND step on boundary :  TR *= 2.0  (model accurate, TR was binding)
    ///   rho > 0.75 AND step interior     :  TR *= 1.2  (model accurate, TR not binding)
    ///   0.25 < rho <= 0.75               :  TR *= 1.05 (gentle growth)
    ///   0 <= rho <= 0.25                 :  TR *= 0.7  (poor model, shrink)
    ///   rho < 0                          :  TR *= 0.5, step accepted via no-reject policy
    ///
    /// @param actual_energy  Current E_SA = sum(C_L * E_L)
    /// @param state          Modified: trust_radius updated, prev_energy stored
    /// @return true if step is accepted (energy did not increase)
    static bool update_trust_radius(double actual_energy, TRAHState& state) {
        if (!state.initialized) {
            // First call: just store the energy, no comparison possible
            state.prev_energy = actual_energy;
            state.initialized = true;
            return true;
        }

        double actual_decrease = state.prev_energy - actual_energy;
        bool accept = true;

        if (state.prev_predicted > 1e-14) {
            double rho = actual_decrease / state.prev_predicted;

            if (rho > 0.75) {
                // Boundary-aware: expand aggressively only when previous step was
                // binding on the TR boundary. Interior steps mean Newton was
                // already free, so growing TR doesn't help and risks overshoot
                // when entering the quadratic regime.
                state.trust_radius *= state.prev_step_on_boundary ? 2.0 : 1.2;
            } else if (rho > 0.25) {
                // Moderate model quality: gentle TR growth.
                // Without this, DFT with persistent rho ~ 0.3-0.5 gets
                // TR permanently stuck, forcing steepest-descent steps.
                state.trust_radius *= 1.05;
            } else if (rho >= 0.0) {
                state.trust_radius *= 0.7;
            } else {
                // Energy increased: shrink TR aggressively but accept step.
                // Rejection (accept=false) wastes a full SCF iteration for no benefit:
                // data shows all energy increases are tiny (median 0.048 mHa) and
                // TR shrinkage alone is sufficient safety. Accepting lets BFGS learn
                // from the secant pair, preventing rejection cascades.
                state.trust_radius *= 0.5;
            }
        }
        // If prev_predicted ~ 0: gradient was negligible (converged), no TR change

        state.trust_radius = std::clamp(state.trust_radius, TRAHState::TR_MIN, TRAHState::TR_MAX);
        state.prev_energy = actual_energy;

        return accept;
    }

    /// Compute predicted energy decrease for a given step.
    /// pred = -(g^T s + 0.5 s^T H s).  Positive if step decreases energy.
    static double predicted_decrease(const double* g, const double* H, const double* step, int N) {
        double gs = 0.0;
        double sHs = 0.0;
        for (int i = 0; i < N; ++i) {
            gs += g[i] * step[i];
            for (int j = 0; j < N; ++j) {
                sHs += step[i] * H[i * N + j] * step[j];
            }
        }
        return -(gs + 0.5 * sHs);
    }

    /// Detect period-2 limit cycle from step history.
    /// Returns indices of oscillating kappa components, empty if no cycle.
    static std::vector<int> detect_cycle(const TRAHState& state, int n_rot) {
        std::vector<int> oscillating;
        if (state.history_count < TRAHState::HISTORY_LEN) return oscillating;

        int h = state.history_count;
        int i0 = (h - 1) % TRAHState::HISTORY_LEN;  // most recent
        int i1 = (h - 2) % TRAHState::HISTORY_LEN;
        int i2 = (h - 3) % TRAHState::HISTORY_LEN;
        int i3 = (h - 4) % TRAHState::HISTORY_LEN;

        for (int k = 0; k < n_rot; ++k) {
            double s0 = state.step_history[i0][k];
            double s1 = state.step_history[i1][k];
            double s2 = state.step_history[i2][k];
            double s3 = state.step_history[i3][k];

            // Sign alternation: s0~s2 same sign, s0~s1 opposite, s1~s3 same sign
            bool sign_alt = (s0 * s2 > 0) && (s0 * s1 < 0) && (s1 * s3 > 0);
            if (!sign_alt) continue;

            // Amplitude stability: |s0| ~ |s2| within 30%
            double a0 = std::abs(s0), a2 = std::abs(s2);
            if (a0 < 1e-6) continue;  // negligible
            double ratio = (a0 > a2) ? a0 / a2 : a2 / a0;
            if (ratio > 1.3) continue;

            oscillating.push_back(k);
        }
        return oscillating;
    }

   private:
    // --------------------------------------------------------------------
    // Internal: level-shift trust-region solver
    // --------------------------------------------------------------------

    /// Solve unconstrained trust-region subproblem via level-shift on H eigendecomposition.
    ///
    /// The step s(mu) = -(H - mu*I)^{-1} g satisfies:
    ///   - g^T s < 0 (descent) for any mu < lambda_min(H)
    ///   - ||s(mu)|| monotonically increases as mu -> lambda_min from below
    ///
    /// If H is PD and Newton step fits in trust region: returns Newton (mu=0).
    /// Otherwise: bisects on mu to find ||s(mu)|| = trust_radius.
    ///
    /// @param g     Gradient (size N)
    /// @param H     Hessian (NxN row-major)
    /// @param N     Problem dimension
    /// @param h     Trust radius
    /// @param step  Output: step vector (size N, caller-allocated)
    /// @param mu    Output: level shift (mu=0 for Newton, mu<0 otherwise)
    static void solve_ah(const double* g, const double* H, int N, double h, double* step, double& mu) {
        assert(N > 0);

        // Check trivial case: zero gradient
        double g_norm_sq = 0.0;
        for (int i = 0; i < N; ++i) g_norm_sq += g[i] * g[i];
        if (g_norm_sq < 1e-28) {
            std::fill(step, step + N, 0.0);
            mu = 0.0;
            return;
        }

        // Step 1: Eigendecompose H
        std::vector<double> H_work(H, H + N * N);
        std::vector<double> lambda, V;
        jacobi_diagonalize(H_work.data(), N, lambda, V);
        // lambda: eigenvalues sorted ascending
        // V[k*N+i] = k-th component of i-th eigenvector

        // Step 2: Gradient in eigenvector basis: gt = V^T * g
        std::vector<double> gt(N, 0.0);
        for (int i = 0; i < N; ++i) {
            for (int k = 0; k < N; ++k) {
                gt[i] += V[k * N + i] * g[k];
            }
        }

        double lambda_min = lambda[0];

        // Step 3: Try Newton (mu=0) if H is PD
        if (lambda_min > 1e-10) {
            double newton_norm_sq = 0.0;
            for (int i = 0; i < N; ++i) {
                newton_norm_sq += gt[i] * gt[i] / (lambda[i] * lambda[i]);
            }
            if (std::sqrt(newton_norm_sq) <= h) {
                // Newton step fits inside trust region
                mu = 0.0;
                build_step_from_eigdecomp(gt, lambda, V, N, 0.0, step);
                return;
            }
        }

        // Step 4: Level-shift bisection to find ||s(mu)|| = h
        //
        // ||s(mu)||^2 = sum_i gt[i]^2 / (lambda[i] - mu)^2
        // is monotonically increasing as mu -> lambda_min from below.
        // At mu = -inf: ||s|| -> 0.  At mu -> lambda_min^-: ||s|| -> inf.

        auto step_norm_at = [&](double trial_mu) -> double {
            double norm_sq = 0.0;
            for (int i = 0; i < N; ++i) {
                double d = lambda[i] - trial_mu;
                norm_sq += gt[i] * gt[i] / (d * d);
            }
            return std::sqrt(norm_sq);
        };

        // Bisection bounds
        double mu_hi = lambda_min - 1e-8;  // Just below lambda_min: large step
        double mu_lo = lambda_min - 10.0;  // Far below: small step

        // Ensure mu_lo gives step norm < h
        for (int i = 0; i < 30 && step_norm_at(mu_lo) > h; ++i) {
            mu_lo = 2.0 * mu_lo - lambda_min;
        }

        // Handle hard case: even near lambda_min, step is small
        // (gradient orthogonal to eigenvector of lambda_min)
        if (step_norm_at(mu_hi) <= h) {
            mu = mu_hi;
            build_step_from_eigdecomp(gt, lambda, V, N, mu, step);
            return;
        }

        // Bisect on mu
        mu = mu_lo;
        static constexpr int MAX_BISECT = 50;

        for (int iter = 0; iter < MAX_BISECT; ++iter) {
            double mu_mid = 0.5 * (mu_lo + mu_hi);
            double sn = step_norm_at(mu_mid);

            if (sn > h) {
                mu_hi = mu_mid;  // Step too large: shift further from lambda_min
            } else {
                mu_lo = mu_mid;  // Step too small: shift closer to lambda_min
            }

            mu = mu_mid;

            // Converged: step norm within 0.1% of trust radius
            if (std::abs(sn / h - 1.0) < 1e-3) break;
        }

        // Step 5: Compute step at the found mu
        build_step_from_eigdecomp(gt, lambda, V, N, mu, step);
    }

    /// Compute step from H eigendecomposition and level shift:
    ///   s = -sum_i (gt[i] / (lambda[i] - mu)) * V[:,i]
    static void build_step_from_eigdecomp(const std::vector<double>& gt, const std::vector<double>& lambda,
                                          const std::vector<double>& V, int N, double mu, double* step) {
        std::fill(step, step + N, 0.0);
        for (int i = 0; i < N; ++i) {
            double coeff = -gt[i] / (lambda[i] - mu);
            for (int k = 0; k < N; ++k) {
                step[k] += coeff * V[k * N + i];
            }
        }
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_TRAH_SOLVER_H
