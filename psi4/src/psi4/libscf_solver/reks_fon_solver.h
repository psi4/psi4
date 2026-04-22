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

#ifndef REKS_FON_SOLVER_H
#define REKS_FON_SOLVER_H

/**
 * @file reks_fon_solver.h
 * @brief Level 1.5: Generic N-dimensional Trust-Region FON solver
 *
 * Depends on: reks_math.h (constants), psi4/libqt/qt.h (C_DSYEV)
 * NO dependency on reks_active_space.h
 *
 * The solver operates through std::function callbacks, decoupling it
 * from the active space class hierarchy. Each callback must internally
 * call set_n_fon_vector() before evaluating energy/gradient/hessian.
 */

#include "reks_math.h"
#include "psi4/libqt/qt.h"

#include <functional>
#include <cmath>
#include <algorithm>
#include <vector>
#include <numeric>
#include <cassert>

namespace psi {
namespace reks {

// ============================================================================
// Objective and Result Structs
// ============================================================================

/**
 * @brief Defines the objective function for FON optimization
 *
 * Each callback receives a trial FON vector and returns the corresponding
 * quantity. IMPORTANT: each callback MUST call set_n_fon_vector(fon) internally
 * before computing energy/gradient/hessian. The solver does NOT manage FON
 * state -- it just passes trial points.
 */
struct FONObjective {
    int ndim;
    std::function<double(const std::vector<double>&)> energy;
    std::function<std::vector<double>(const std::vector<double>&)> gradient;
    std::function<std::vector<double>(const std::vector<double>&)> hessian;
};

/**
 * @brief Result of a single FON optimization run
 *
 * Vector-based replacement for FONSolution{n_a, n_b}.
 */
struct FONOptResult {
    std::vector<double> fon;
    double energy = 0.0;
    bool converged = false;
    int iterations = 0;
    int start_id = -1;

    double distance_to(const std::vector<double>& ref) const {
        double d2 = 0.0;
        for (size_t i = 0; i < fon.size() && i < ref.size(); ++i) {
            double diff = fon[i] - ref[i];
            d2 += diff * diff;
        }
        return std::sqrt(d2);
    }

    bool is_duplicate_of(const FONOptResult& other, double tol = 0.01) const {
        if (fon.size() != other.fon.size()) return false;
        for (size_t i = 0; i < fon.size(); ++i) {
            if (std::abs(fon[i] - other.fon[i]) > tol) return false;
        }
        return true;
    }
};

/**
 * @brief Configuration for the Trust-Region FON solver
 */
struct TRSolverConfig {
    int max_iter = constants::FON_MAX_ITER;
    double gradient_tol = constants::FON_TOL;
    double step_tol = constants::FON_TOL;
    double initial_trust_radius = constants::TR_DELTA_INIT;
    double max_trust_radius = constants::TR_DELTA_MAX;
    double min_trust_radius = constants::TR_DELTA_MIN;
    double eta_accept = constants::TR_ETA_ACCEPT;
    double eta_good = constants::TR_ETA_GOOD;
    double eta_very_good = constants::TR_ETA_VERY_GOOD;
    double lower_bound = 0.0;
    double upper_bound = 2.0;
    int debug_level = 0;
};

// ============================================================================
// Trust-Region FON Solver
// ============================================================================

/**
 * @brief Generic N-dimensional Trust-Region solver for FON optimization
 *
 * For N=1: scalar Newton step (no LAPACK).
 * For N>=2: LAPACK C_DSYEV eigendecomposition + secular equation.
 *
 * The solver maintains a trust radius that persists across calls (for use
 * within a single SCF iteration's multi-start, or across SCF iterations
 * if the caller preserves the solver object).
 */
class TrustRegionFONSolver {
public:
    explicit TrustRegionFONSolver(int ndim)
        : ndim_(ndim), trust_radius_(constants::TR_DELTA_INIT) {}

    /**
     * @brief Single-start Trust-Region optimization
     *
     * @param obj Objective function (energy, gradient, hessian callbacks)
     * @param start Starting FON vector (length = ndim)
     * @param config Solver configuration
     * @return Optimization result
     */
    FONOptResult optimize(const FONObjective& obj,
                          const std::vector<double>& start,
                          const TRSolverConfig& config) {
        assert(static_cast<int>(start.size()) == ndim_);

        FONOptResult result;
        result.fon = start;
        result.converged = false;

        // Clamp starting point
        clamp(result.fon, config.lower_bound, config.upper_bound);

        double E_old = obj.energy(result.fon);
        trust_radius_ = config.initial_trust_radius;

        for (int iter = 0; iter < config.max_iter; ++iter) {
            // Compute gradient and effective gradient (boundary-aware)
            std::vector<double> grad = obj.gradient(result.fon);
            std::vector<double> eff_grad = effective_gradient(
                result.fon, grad, config.lower_bound, config.upper_bound);

            // Check convergence
            double grad_norm = norm(eff_grad);
            if (grad_norm < config.gradient_tol) {
                result.energy = E_old;
                result.converged = true;
                result.iterations = iter;
                return result;
            }

            // Compute Hessian and solve TR subproblem
            std::vector<double> hess = obj.hessian(result.fon);
            std::vector<double> step = solve_tr_subproblem(eff_grad, hess, trust_radius_);

            // Trial point with clamping
            std::vector<double> trial(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                trial[i] = result.fon[i] + step[i];
            }
            clamp(trial, config.lower_bound, config.upper_bound);

            // Recompute actual step after clamping
            for (int i = 0; i < ndim_; ++i) {
                step[i] = trial[i] - result.fon[i];
            }

            // Actual vs predicted reduction
            double E_new = obj.energy(trial);
            double actual = E_old - E_new;

            // predicted = -(g.step + 0.5 * step.H.step)
            double predicted = 0.0;
            for (int i = 0; i < ndim_; ++i) {
                predicted -= eff_grad[i] * step[i];
            }
            for (int i = 0; i < ndim_; ++i) {
                for (int j = 0; j < ndim_; ++j) {
                    predicted -= 0.5 * step[i] * hess[i * ndim_ + j] * step[j];
                }
            }

            double rho = (std::abs(predicted) > 1e-15) ? actual / predicted : 0.0;

            // Accept/reject and update trust radius
            double step_norm = norm(step);

            if (rho > config.eta_very_good) {
                result.fon = trial;
                E_old = E_new;
                trust_radius_ = std::min(2.0 * trust_radius_, config.max_trust_radius);
            } else if (rho > config.eta_good) {
                result.fon = trial;
                E_old = E_new;
                // trust radius unchanged
            } else if (rho > config.eta_accept) {
                result.fon = trial;
                E_old = E_new;
                trust_radius_ = std::max(0.5 * step_norm, config.min_trust_radius);
            } else {
                // Reject step, shrink trust radius
                trust_radius_ = std::max(0.25 * step_norm, config.min_trust_radius);
            }

            // Trust radius collapse + small step -> converged
            if (trust_radius_ < config.min_trust_radius * 10.0 && step_norm < config.gradient_tol) {
                result.energy = E_old;
                result.converged = true;
                result.iterations = iter + 1;
                return result;
            }
        }

        // Max iterations reached -- accept current point
        result.energy = E_old;
        result.converged = true;
        result.iterations = config.max_iter;
        return result;
    }

    /**
     * @brief Multi-start optimization with deduplication
     *
     * Runs optimize() from each starting point, deduplicates converged
     * solutions, and returns unique results sorted by energy (ascending).
     *
     * @param obj Objective function
     * @param starts Vector of starting points
     * @param config Solver configuration
     * @param dedup_tol Tolerance for considering two solutions identical
     * @return Vector of unique converged solutions, sorted by energy
     */
    std::vector<FONOptResult> optimize_multi_start(
        const FONObjective& obj,
        const std::vector<std::vector<double>>& starts,
        const TRSolverConfig& config,
        double dedup_tol = 0.01) {

        std::vector<FONOptResult> all_results;

        for (size_t s = 0; s < starts.size(); ++s) {
            // Reset trust radius for each start
            trust_radius_ = config.initial_trust_radius;

            auto result = optimize(obj, starts[s], config);
            result.start_id = static_cast<int>(s);
            all_results.push_back(std::move(result));
        }

        // Deduplicate
        std::vector<FONOptResult> unique;
        for (auto& r : all_results) {
            bool is_dup = false;
            for (auto& u : unique) {
                if (r.is_duplicate_of(u, dedup_tol)) {
                    // Keep the one with lower energy
                    if (r.energy < u.energy) {
                        u = r;
                    }
                    is_dup = true;
                    break;
                }
            }
            if (!is_dup) {
                unique.push_back(std::move(r));
            }
        }

        // Sort by energy (ascending)
        std::sort(unique.begin(), unique.end(),
                  [](const FONOptResult& a, const FONOptResult& b) {
                      return a.energy < b.energy;
                  });

        return unique;
    }

    double trust_radius() const { return trust_radius_; }
    void set_trust_radius(double r) { trust_radius_ = r; }
    int ndim() const { return ndim_; }

    // ========================================================================
    // TR Subproblem: minimize g.p + 0.5 p.H.p  s.t. ||p|| <= Delta
    // Public so callers can use a single TR step.
    // ========================================================================

    /**
     * @brief Solve the Trust-Region subproblem
     *
     * @param g Gradient vector [ndim]
     * @param H Hessian matrix [ndim*ndim], row-major (symmetric)
     * @param Delta Trust-region radius
     * @return Step vector [ndim]
     */
    std::vector<double> solve_tr_subproblem(
        const std::vector<double>& g,
        const std::vector<double>& H,
        double Delta) const {

        using namespace constants;

        // ---- N=1 fast path: no LAPACK needed ----
        if (ndim_ == 1) {
            return solve_tr_subproblem_1d(g[0], H[0], Delta);
        }

        // ---- N=2 fast path: analytic eigendecomposition (no LAPACK) ----
        if (ndim_ == 2) {
            return solve_tr_subproblem_2d(g, H, Delta);
        }

        // ---- General N >= 3 path ----

        // Copy H to column-major array for DSYEV
        // For symmetric matrices, row-major == column-major
        std::vector<double> A(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) {
            A[i] = H[i];
        }

        // Eigendecomposition via LAPACK
        std::vector<double> w(ndim_);  // eigenvalues (ascending after dsyev)

        // Workspace query
        double work_opt = 0.0;
        int info = C_DSYEV('V', 'L', ndim_, A.data(), ndim_, w.data(), &work_opt, -1);
        int lwork = static_cast<int>(work_opt);
        if (lwork < 3 * ndim_) lwork = 3 * ndim_;  // LAPACK minimum
        std::vector<double> work(lwork);

        info = C_DSYEV('V', 'L', ndim_, A.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
            // DSYEV failed -- fall back to steepest descent along gradient
            double g_norm = norm(g);
            if (g_norm < 1e-14) {
                return std::vector<double>(ndim_, 0.0);
            }
            std::vector<double> step(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                step[i] = -Delta * g[i] / g_norm;
            }
            return step;
        }

        // A now contains eigenvectors as columns (column-major from DSYEV)
        // w contains eigenvalues in ascending order
        // Rotate gradient to eigenbasis: g_e = V^T * g
        // V is stored column-major: V[row + col*ndim]
        std::vector<double> g_e(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                g_e[i] += A[j + i * ndim_] * g[j];
            }
        }

        double lambda_min = w[0];

        // Positive definite: try unconstrained Newton step
        if (lambda_min > HESSIAN_THRESHOLD) {
            std::vector<double> p_e(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                p_e[i] = -g_e[i] / w[i];
            }
            double p_norm = norm(p_e);

            if (p_norm <= Delta) {
                // Interior Newton solution -- rotate back
                return rotate_back(A, p_e);
            }
            // Newton step too large -> boundary step
            return solve_boundary_step(g_e, w, A, Delta);
        }

        // Indefinite or singular Hessian
        double g_norm = norm(g);
        if (g_norm < 1e-14) {
            // Zero gradient at saddle: step along most negative eigenvector
            std::vector<double> step(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                step[i] = Delta * A[i + 0 * ndim_];  // column 0 of V
            }
            return step;
        }

        // Non-zero gradient with indefinite Hessian -> boundary step
        return solve_boundary_step(g_e, w, A, Delta);
    }

    /**
     * @brief N=1 TR subproblem (scalar, no LAPACK)
     */
    std::vector<double> solve_tr_subproblem_1d(double g, double h, double Delta) const {
        using namespace constants;

        if (h > HESSIAN_THRESHOLD) {
            double p = -g / h;
            if (std::abs(p) <= Delta) {
                return {p};  // unconstrained Newton
            }
            return {-std::copysign(Delta, g)};  // clamped Newton
        }
        // Singular or negative curvature: steepest descent / escape
        if (std::abs(g) < 1e-14) {
            return {0.0};
        }
        return {-std::copysign(Delta, g)};
    }

    /**
     * @brief N=2 TR subproblem: analytic eigendecomposition (no LAPACK)
     *
     * Uses trace/det formula for 2x2 symmetric eigendecomposition.
     * Exactly mirrors the original solve_trust_region_subproblem_2d.
     */
    std::vector<double> solve_tr_subproblem_2d(
        const std::vector<double>& g,
        const std::vector<double>& H,
        double Delta) const {

        using namespace constants;

        double H11 = H[0], H12 = H[1], H22 = H[3];
        double g1 = g[0], g2 = g[1];

        // Analytic eigendecomposition of 2x2 symmetric Hessian
        double trace = H11 + H22;
        double det = H11 * H22 - H12 * H12;

        double discriminant = trace * trace - 4.0 * det;
        if (discriminant < 0.0) discriminant = 0.0;
        double sqrt_disc = std::sqrt(discriminant);

        double lam1 = 0.5 * (trace - sqrt_disc);  // smaller eigenvalue
        double lam2 = 0.5 * (trace + sqrt_disc);

        // Eigenvectors
        std::vector<double> v1(2), v2(2);
        if (std::abs(H12) > NORM_THRESHOLD) {
            v1[0] = lam1 - H22;
            v1[1] = H12;
            double norm1 = std::sqrt(v1[0]*v1[0] + v1[1]*v1[1]);
            if (norm1 > NORM_THRESHOLD) {
                v1[0] /= norm1;
                v1[1] /= norm1;
            } else {
                v1[0] = 1.0; v1[1] = 0.0;
            }

            v2[0] = lam2 - H22;
            v2[1] = H12;
            double norm2 = std::sqrt(v2[0]*v2[0] + v2[1]*v2[1]);
            if (norm2 > NORM_THRESHOLD) {
                v2[0] /= norm2;
                v2[1] /= norm2;
            } else {
                v2[0] = 0.0; v2[1] = 1.0;
            }
        } else {
            if (H11 <= H22) {
                v1[0] = 1.0; v1[1] = 0.0;
                v2[0] = 0.0; v2[1] = 1.0;
            } else {
                v1[0] = 0.0; v1[1] = 1.0;
                v2[0] = 1.0; v2[1] = 0.0;
                std::swap(lam1, lam2);
            }
        }

        // Rotate gradient to eigenbasis
        double g_eigen1 = v1[0]*g1 + v1[1]*g2;
        double g_eigen2 = v2[0]*g1 + v2[1]*g2;

        // Indefinite Hessian -> boundary step
        if (det < -HESSIAN_THRESHOLD) {
            return solve_boundary_step_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
        }

        // Singular or near-singular -> steepest descent
        if (std::abs(det) < HESSIAN_THRESHOLD || lam1 < HESSIAN_THRESHOLD) {
            double g_norm = std::sqrt(g1*g1 + g2*g2);
            if (g_norm < 1e-14) {
                return {0.0, 0.0};
            }
            return {-Delta * g1 / g_norm, -Delta * g2 / g_norm};
        }

        // Positive definite: try unconstrained Newton
        double inv_det = 1.0 / det;
        double p_newton_a = -inv_det * (H22 * g1 - H12 * g2);
        double p_newton_b = -inv_det * (-H12 * g1 + H11 * g2);

        double newton_norm = std::sqrt(p_newton_a*p_newton_a + p_newton_b*p_newton_b);

        if (newton_norm <= Delta) {
            return {p_newton_a, p_newton_b};  // interior Newton
        }

        // Newton step too large -> boundary step
        return solve_boundary_step_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
    }

    /**
     * @brief 2D boundary-constrained step via secular equation
     *
     * Exactly mirrors the original solve_boundary_constrained_2d.
     */
    std::vector<double> solve_boundary_step_2d(
        double g1, double g2, double lam1, double lam2,
        const std::vector<double>& v1, const std::vector<double>& v2,
        double Delta) const {

        using namespace constants;

        double g_norm_sq = g1*g1 + g2*g2;
        if (g_norm_sq < 1e-20) {
            return {0.0, 0.0};
        }

        double lam_min = std::min(lam1, lam2);
        double mu_lower = std::max(0.0, -lam_min) + 1e-10;
        double mu = mu_lower + 0.1;

        for (int iter = 0; iter < TR_MAX_SECULAR_ITER; ++iter) {
            double d1 = lam1 + mu;
            double d2 = lam2 + mu;

            if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
            if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

            double phi = (g1*g1)/(d1*d1) + (g2*g2)/(d2*d2) - Delta*Delta;

            if (std::abs(phi) < TR_SECULAR_TOL) {
                break;
            }

            double dphi = -2.0 * ((g1*g1)/(d1*d1*d1) + (g2*g2)/(d2*d2*d2));

            if (std::abs(dphi) < 1e-20) {
                break;
            }

            mu -= phi / dphi;

            if (mu < mu_lower) {
                mu = mu_lower;
            }
        }

        double d1 = lam1 + mu;
        double d2 = lam2 + mu;
        if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
        if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

        double p_eigen1 = -g1 / d1;
        double p_eigen2 = -g2 / d2;

        double delta_a = v1[0] * p_eigen1 + v2[0] * p_eigen2;
        double delta_b = v1[1] * p_eigen1 + v2[1] * p_eigen2;

        return {delta_a, delta_b};
    }

    /**
     * @brief Solve boundary-constrained step via secular equation
     *
     * Find mu >= 0 such that ||p(mu)|| = Delta, where p_i(mu) = -g_i/(w_i + mu).
     * Uses Newton's method on phi(mu) = sum_i (g_i/(w_i+mu))^2 - Delta^2.
     *
     * @param g_e Gradient in eigenbasis [ndim]
     * @param w Eigenvalues [ndim], ascending
     * @param V Eigenvectors [ndim*ndim], column-major from DSYEV
     * @param Delta Trust radius
     * @return Step in original basis [ndim]
     */
    std::vector<double> solve_boundary_step(
        const std::vector<double>& g_e,
        const std::vector<double>& w,
        const std::vector<double>& V,
        double Delta) const {

        using namespace constants;

        // mu lower bound: must have w[i] + mu > 0 for all i
        double mu_lower = std::max(0.0, -w[0]) + 1e-10;
        double mu = mu_lower + 0.1;

        for (int iter = 0; iter < TR_MAX_SECULAR_ITER; ++iter) {
            double phi = -Delta * Delta;
            double dphi = 0.0;

            for (int i = 0; i < ndim_; ++i) {
                double d = w[i] + mu;
                if (std::abs(d) < 1e-15) d = std::copysign(1e-15, d);
                double ratio = g_e[i] / d;
                phi += ratio * ratio;
                dphi -= 2.0 * g_e[i] * g_e[i] / (d * d * d);
            }

            if (std::abs(phi) < TR_SECULAR_TOL) {
                break;
            }

            if (std::abs(dphi) < 1e-20) {
                break;
            }

            mu -= phi / dphi;

            if (mu < mu_lower) {
                mu = mu_lower;
            }
        }

        // Compute step in eigenbasis
        std::vector<double> p_e(ndim_);
        for (int i = 0; i < ndim_; ++i) {
            double d = w[i] + mu;
            if (std::abs(d) < 1e-15) d = std::copysign(1e-15, d);
            p_e[i] = -g_e[i] / d;
        }

        // Rotate back to original basis
        return rotate_back(V, p_e);
    }

    /**
     * @brief Rotate vector from eigenbasis back to original basis
     * p[j] = sum_i V[j + i*ndim] * p_e[i]  (V column-major)
     */
    std::vector<double> rotate_back(const std::vector<double>& V,
                                    const std::vector<double>& p_e) const {
        std::vector<double> p(ndim_, 0.0);
        for (int j = 0; j < ndim_; ++j) {
            for (int i = 0; i < ndim_; ++i) {
                p[j] += V[j + i * ndim_] * p_e[i];
            }
        }
        return p;
    }

private:
    int ndim_;
    double trust_radius_;

    /**
     * @brief Compute boundary-aware effective gradient
     *
     * Zero out gradient components that push outside [lb, ub].
     */
    std::vector<double> effective_gradient(
        const std::vector<double>& x,
        const std::vector<double>& grad,
        double lb, double ub) const {

        const double eps = 1e-10;  // numerical tolerance for boundary detection
        std::vector<double> eff(ndim_);
        for (int i = 0; i < ndim_; ++i) {
            eff[i] = grad[i];
            if (x[i] >= ub - eps && grad[i] < 0.0) eff[i] = 0.0;
            if (x[i] <= lb + eps && grad[i] > 0.0) eff[i] = 0.0;
        }
        return eff;
    }

    static void clamp(std::vector<double>& x, double lb, double ub) {
        for (double& v : x) {
            v = std::max(lb, std::min(ub, v));
        }
    }

    static double norm(const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x * x;
        return std::sqrt(s);
    }
};

// ============================================================================
// Multi-start Grid Generation
// ============================================================================

/**
 * @brief Generate starting points for N-dimensional multi-start optimization
 *
 * For N=1: {current, 0.5, 1.0, 1.5}
 * For N=2: canonical + HAM-DIAG + current
 * For N>=3: canonical corners + current + HAM-DIAG
 *
 * @param ndim Number of FON variables
 * @param current_fon Current FON values (continuation point)
 * @param hamdiag_fon HAM-DIAG suggested values (empty if not available)
 * @return Vector of starting points
 */
inline std::vector<std::vector<double>> generate_multistart_grid(
    int ndim,
    const std::vector<double>& current_fon,
    const std::vector<double>& hamdiag_fon = {}) {

    std::vector<std::vector<double>> starts;

    if (ndim == 1) {
        // REKS(2,2): fixed set of starting points
        starts.push_back(current_fon);
        starts.push_back({0.5});
        starts.push_back({1.0});
        starts.push_back({1.5});
    } else {
        // Canonical extremes: all-diradical and all-closed-shell
        starts.push_back(std::vector<double>(ndim, 1.0));  // DIRADICAL
        starts.push_back(std::vector<double>(ndim, 2.0 - constants::FON_BOUNDARY_EPS));  // NEAR_CLOSED

        // HAM-DIAG suggestion (if provided and different from canonical)
        if (static_cast<int>(hamdiag_fon.size()) == ndim) {
            bool is_canonical = true;
            for (int i = 0; i < ndim; ++i) {
                if (std::abs(hamdiag_fon[i] - 1.0) > 0.1 &&
                    std::abs(hamdiag_fon[i] - 2.0) > 0.1) {
                    is_canonical = false;
                    break;
                }
            }
            if (!is_canonical) {
                starts.push_back(hamdiag_fon);
            }
        }

        // Current FON (continuation from previous SCF iteration)
        if (static_cast<int>(current_fon.size()) == ndim) {
            starts.push_back(current_fon);
        }
    }

    return starts;
}

// ============================================================================
// Solution Selection
// ============================================================================

/**
 * @brief Select the best solution from multi-start results
 *
 * @param solutions Vector of converged solutions (must not be empty)
 * @param prev_fon Previous FON values (for diabatic tracking)
 * @param criterion "ENERGY", "DIABATIC", or "AUTO"
 * @param energy_tolerance For AUTO: use diabatic if energy within tolerance of lowest
 * @return Best solution according to criterion
 */
inline FONOptResult select_best_solution(
    const std::vector<FONOptResult>& solutions,
    const std::vector<double>& prev_fon,
    const std::string& criterion,
    double energy_tolerance) {

    assert(!solutions.empty());

    if (solutions.size() == 1) {
        return solutions[0];
    }

    // Solutions are already sorted by energy (ascending) from optimize_multi_start
    const FONOptResult& lowest_energy = solutions[0];

    if (criterion == "ENERGY" || prev_fon.empty()) {
        return lowest_energy;
    }

    // Find closest to previous FON
    int closest_idx = 0;
    double min_dist = solutions[0].distance_to(prev_fon);
    for (size_t i = 1; i < solutions.size(); ++i) {
        double d = solutions[i].distance_to(prev_fon);
        if (d < min_dist) {
            min_dist = d;
            closest_idx = static_cast<int>(i);
        }
    }

    if (criterion == "DIABATIC") {
        return solutions[closest_idx];
    }

    // AUTO: use diabatic if its energy is within tolerance of the global minimum
    if (criterion == "AUTO") {
        double E_closest = solutions[closest_idx].energy;
        double E_lowest = lowest_energy.energy;
        if (E_closest - E_lowest < energy_tolerance) {
            return solutions[closest_idx];
        }
        return lowest_energy;
    }

    // Fallback
    return lowest_energy;
}

// ============================================================================
// 1D Newton-Raphson for per-config FON optimization
// ============================================================================

/**
 * @brief Configuration for 1D Newton-Raphson per-config FON optimization.
 *
 * Two presets cover all current use cases:
 * - scf_embedded: OSS1/OSS2, [0,2] bounds, boundary masking, positive-hessian rejection
 * - post_scf: OSS3/OSS4, [1,2] bounds, simpler convergence
 */
struct Config1DNR {
    double lower_bound = 0.0;
    double upper_bound = 2.0;
    double grad_tol = 1e-10;
    double hess_threshold = 1e-10;
    bool reject_positive_hess = false;
    bool boundary_masking = false;
    double max_step = 0.5;
    int max_iter = 50;
    double step_tol = 0.0;
    bool check_step_convergence = false;
    bool proportional_fallback = false;
    double fallback_fraction = 0.5;
    int debug_level = 0;
    const char* label = "";

    static Config1DNR scf_embedded_preset(const char* lbl, int dbg) {
        Config1DNR c;
        c.lower_bound = 0.0;
        c.upper_bound = 2.0;
        c.grad_tol = constants::FON_TOL * 10.0;
        c.hess_threshold = constants::HESSIAN_THRESHOLD;
        c.reject_positive_hess = true;
        c.boundary_masking = true;
        c.max_step = constants::FON_MAX_STEP;
        c.max_iter = constants::FON_MAX_ITER;
        c.step_tol = constants::FON_TOL;
        c.check_step_convergence = true;
        c.proportional_fallback = false;
        c.fallback_fraction = 0.5;
        c.debug_level = dbg;
        c.label = lbl;
        return c;
    }

    static Config1DNR post_scf_preset() {
        Config1DNR c;
        c.lower_bound = 1.0;
        c.upper_bound = 2.0;
        c.grad_tol = 1e-10;
        c.hess_threshold = 1e-12;
        c.reject_positive_hess = false;
        c.boundary_masking = true;
        c.max_step = 0.5;
        c.max_iter = 50;
        c.check_step_convergence = false;
        c.proportional_fallback = true;
        c.fallback_fraction = 0.1;
        c.debug_level = 0;
        c.label = "";
        return c;
    }
};

/**
 * @brief Generic 1D Newton-Raphson optimizer for per-config FON variables.
 *
 * Handles both SCF-embedded (OSS1/OSS2: concave landscape, boundary masking)
 * and post-SCF (OSS3/OSS4: simpler convergence) via Config1DNR presets.
 *
 * @param initial_fon Starting FON value
 * @param set_fon Callback to set FON in active space
 * @param compute_grad Callback returning gradient at current FON
 * @param compute_hess Callback returning hessian at current FON
 * @param cfg Configuration (use presets for standard cases)
 * @return Optimized FON value
 */
inline double optimize_1d_config_fon(
    double initial_fon,
    std::function<void(double)> set_fon,
    std::function<double()> compute_grad,
    std::function<double()> compute_hess,
    const Config1DNR& cfg)
{
    double fon = initial_fon;

    for (int iter = 0; iter < cfg.max_iter; ++iter) {
        double grad = compute_grad();
        double hess = compute_hess();

        // Boundary masking: zero gradient at active boundaries
        double eff_grad = grad;
        if (cfg.boundary_masking) {
            if (fon >= cfg.upper_bound - 1e-10 && grad < 0.0) eff_grad = 0.0;
            if (fon <= cfg.lower_bound + 1e-10 && grad > 0.0) eff_grad = 0.0;
        }

        // Primary convergence check
        double check_grad = cfg.boundary_masking ? eff_grad : grad;
        if (std::abs(check_grad) < cfg.grad_tol) break;

        // Compute step
        double delta;
        bool use_fallback = (std::abs(hess) < cfg.hess_threshold);
        if (cfg.reject_positive_hess && hess > 0.0) use_fallback = true;

        if (use_fallback) {
            if (cfg.proportional_fallback) {
                delta = -cfg.fallback_fraction * grad;
            } else {
                double ref_grad = cfg.boundary_masking ? eff_grad : grad;
                delta = -std::copysign(cfg.max_step * cfg.fallback_fraction, ref_grad);
                if (std::abs(ref_grad) < 1e-10) delta = 0.0;
            }
        } else {
            delta = -grad / hess;
        }

        // Step limiting
        if (std::abs(delta) > cfg.max_step) {
            delta = std::copysign(cfg.max_step, delta);
        }

        // Apply with bounds
        double fon_new = std::clamp(fon + delta, cfg.lower_bound, cfg.upper_bound);
        delta = fon_new - fon;
        fon = fon_new;
        set_fon(fon);

        // Secondary convergence (step size)
        if (cfg.check_step_convergence && std::abs(delta) < cfg.step_tol) break;
    }

    return fon;
}

// ============================================================================
// FON Micro-Solver: NR + Golden-Ratio Line Search (micro-convergence)
// ============================================================================

/**
 * @brief Per-iteration record for debugging micro-convergence
 */
struct MicroSolverIterInfo {
    int iter;
    double energy;
    double grad_norm;
    double step_norm;
    int ls_iterations;
    std::vector<double> fon;      // FON at this iteration (after step)
    std::vector<double> grad;     // gradient vector
    std::vector<double> hess;     // hessian (row-major NxN)
    std::vector<double> dx;       // Newton step before clamping
};

/**
 * @brief Configuration for the FON micro-convergence solver
 */
struct MicroSolverConfig {
    int max_nr_iter = 50;           // max Newton-Raphson iterations
    double lower_bound = 0.0;       // domain lower bound per variable
    double upper_bound = 2.0;       // domain upper bound per variable
    int debug_level = 0;            // 0=silent, >=1 fills history

    // Convergence criteria (0 = disabled; at least one should be > 0)
    double gradient_tol = 0.0;      // ||grad|| convergence (primary)
    double convergence_tol = 1e-12; // ||dx|| convergence (secondary)

    // Step computation: 1D-compatible fallback logic (generalized to N-dim)
    double hess_threshold = 1e-10;      // |eigenvalue| below this -> fallback step
    bool reject_positive_hess = false;  // all eigenvalues > 0 -> fallback step
    bool proportional_fallback = false; // fallback: true = -fraction*grad, false = fixed-size
    double fallback_fraction = 0.5;     // fraction for fallback step
    double max_step = 0.0;             // max ||dx|| (0 = unlimited)
    bool boundary_masking = false;      // zero grad[i] at active boundaries for convergence

    // Line search (when enabled, overrides raw NR step application)
    bool use_line_search = true;        // true = golden-ratio LS, false = raw NR + clamp
    int max_ls_iter = 20;               // max line search iterations per NR step
    double min_eigenvalue = 0.01;       // eigenvalue regularization floor (LS mode only)
    bool two_pass_ls = true;            // try negative direction if positive fails
};

/**
 * @brief Result of micro-convergence optimization
 */
struct MicroSolverResult {
    std::vector<double> fon;
    double energy = 0.0;
    bool converged = false;
    int nr_iterations = 0;
    int total_ls_iterations = 0;
    std::vector<MicroSolverIterInfo> history;  // populated if debug_level >= 1
};

/**
 * @brief N-dimensional Newton-Raphson solver with golden-ratio line search.
 *
 * Achieves full micro-convergence within a single call (unlike the trust-region
 * solver which is designed for one step per SCF iteration). The algorithm:
 *
 * 1. Compute gradient and Hessian at current point
 * 2. Eigendecompose Hessian, regularize small/negative eigenvalues
 * 3. Newton step: dx = -H_reg^{-1} * g
 * 4. Golden-ratio backtracking line search: shrink step until energy decreases
 * 5. Two-pass: if positive direction fails, try negative direction
 * 6. Clamp to domain bounds after each trial
 * 7. Converge when ||actual_step|| < tol
 *
 * Directly implements Filatov's rexslv4x4/rexgrvb24 algorithm generalized to
 * N dimensions. Works through FONObjective callbacks, no active-space knowledge.
 */
class FONMicroSolver {
public:
    explicit FONMicroSolver(int ndim) : ndim_(ndim) {}

    /**
     * @brief Run NR + line search to micro-convergence
     *
     * @param obj  Objective function (energy, gradient, hessian callbacks)
     * @param start Starting FON vector
     * @param cfg   Solver configuration
     * @return Optimization result with final FON and convergence info
     */
    MicroSolverResult solve(const FONObjective& obj,
                            const std::vector<double>& start,
                            const MicroSolverConfig& cfg) {
        assert(static_cast<int>(start.size()) == ndim_);

        MicroSolverResult result;
        result.fon = start;
        clamp(result.fon, cfg.lower_bound, cfg.upper_bound);

        double E_current = obj.energy(result.fon);
        result.energy = E_current;
        int total_ls = 0;

        for (int iter = 0; iter < cfg.max_nr_iter; ++iter) {
            auto grad = obj.gradient(result.fon);
            auto hess = obj.hessian(result.fon);

            // --- Boundary masking: convergence check only ---
            // Newton step uses unmasked gradient; clamping handles boundaries.
            double gnorm;
            if (cfg.boundary_masking) {
                double masked_sq = 0.0;
                for (int i = 0; i < ndim_; ++i) {
                    double g = grad[i];
                    if (result.fon[i] >= cfg.upper_bound - 1e-10 && g < 0.0) g = 0.0;
                    if (result.fon[i] <= cfg.lower_bound + 1e-10 && g > 0.0) g = 0.0;
                    masked_sq += g * g;
                }
                gnorm = std::sqrt(masked_sq);
            } else {
                gnorm = vec_norm(grad);
            }

            // --- Gradient convergence ---
            if (cfg.gradient_tol > 0.0 && gnorm < cfg.gradient_tol) {
                result.energy = E_current;
                result.converged = true;
                result.nr_iterations = iter;
                result.total_ls_iterations = total_ls;
                return result;
            }

            // --- Compute step ---
            std::vector<double> dx;
            if (cfg.use_line_search) {
                // LS mode: eigenvalue regularization (for PPS pair FON)
                dx = compute_newton_step(grad, hess, cfg.min_eigenvalue);
            } else {
                // Raw NR mode: 1D-compatible fallback logic (for config FON)
                dx = compute_raw_nr_step(grad, hess, cfg);
            }

            // --- Step limiting ---
            if (cfg.max_step > 0.0) {
                double dx_norm = vec_norm(dx);
                if (dx_norm > cfg.max_step) {
                    double scale = cfg.max_step / dx_norm;
                    for (int i = 0; i < ndim_; ++i) dx[i] *= scale;
                }
            }

            // --- Apply step ---
            double actual_step_norm;
            if (cfg.use_line_search) {
                auto ls = line_search(obj, result.fon, dx, E_current, cfg);
                total_ls += ls.ls_iterations;
                result.fon = ls.fon;
                E_current = ls.energy;
                actual_step_norm = ls.actual_step_norm;
            } else {
                // Raw NR: apply directly + clamp (like 1D solver)
                std::vector<double> x_prev = result.fon;
                for (int i = 0; i < ndim_; ++i) result.fon[i] += dx[i];
                clamp(result.fon, cfg.lower_bound, cfg.upper_bound);
                double sq = 0.0;
                for (int i = 0; i < ndim_; ++i) {
                    double d = result.fon[i] - x_prev[i];
                    sq += d * d;
                }
                actual_step_norm = std::sqrt(sq);
                E_current = obj.energy(result.fon);
            }

            // --- Debug ---
            if (cfg.debug_level >= 1) {
                MicroSolverIterInfo info;
                info.iter = iter;
                info.energy = E_current;
                info.grad_norm = gnorm;
                info.step_norm = actual_step_norm;
                info.ls_iterations = cfg.use_line_search ? total_ls : 0;
                info.fon = result.fon;
                info.grad = grad;
                info.hess = hess;
                info.dx = dx;
                result.history.push_back(info);
            }

            // --- Step-norm convergence ---
            if (cfg.convergence_tol > 0.0 && actual_step_norm <= cfg.convergence_tol) {
                result.energy = E_current;
                result.converged = true;
                result.nr_iterations = iter + 1;
                result.total_ls_iterations = total_ls;
                return result;
            }
        }

        result.energy = E_current;
        result.converged = false;
        result.nr_iterations = cfg.max_nr_iter;
        result.total_ls_iterations = total_ls;
        return result;
    }

private:
    int ndim_;

    static constexpr double GOLDEN = 1.6180339887498948482;
    static constexpr double GOLDEN_SQ = GOLDEN * GOLDEN;

    // Line search result (internal)
    struct LSResult {
        std::vector<double> fon;
        double energy;
        double actual_step_norm;
        int ls_iterations;
    };

    /**
     * @brief Compute regularized Newton step dx = -H_reg^{-1} * g
     *
     * Eigendecomposes H, clamps eigenvalues >= min_eigenvalue, solves
     * in eigenbasis. For N=1: scalar division (no LAPACK).
     */
    std::vector<double> compute_newton_step(
        const std::vector<double>& grad,
        const std::vector<double>& hess,
        double min_eigenvalue) const {

        // N=1: scalar fast path
        if (ndim_ == 1) {
            double h = hess[0];
            if (h < min_eigenvalue) h = min_eigenvalue;
            return {-grad[0] / h};
        }

        // N>=2: eigendecomposition via LAPACK dsyev
        std::vector<double> V(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) V[i] = hess[i];

        std::vector<double> w(ndim_);
        int lwork = std::max(3 * ndim_ - 1, 1);
        std::vector<double> work(lwork);
        int info = C_DSYEV('V', 'L', ndim_, V.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
            // dsyev failed: fall back to steepest descent with small step
            double gnorm = vec_norm(grad);
            if (gnorm < 1e-14) return std::vector<double>(ndim_, 0.0);
            std::vector<double> step(ndim_);
            double fallback_step = 0.01;
            for (int i = 0; i < ndim_; ++i) {
                step[i] = -fallback_step * grad[i] / gnorm;
            }
            return step;
        }

        // Regularize eigenvalues
        for (int i = 0; i < ndim_; ++i) {
            if (w[i] < min_eigenvalue) w[i] = min_eigenvalue;
        }

        // Rotate gradient to eigenbasis: g_e = V^T * grad
        // V is column-major from dsyev: V[row + col*ndim]
        std::vector<double> g_e(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                g_e[i] += V[j + i * ndim_] * grad[j];
            }
        }

        // Newton step in eigenbasis: dx_e[i] = -g_e[i] / w[i]
        std::vector<double> dx_e(ndim_);
        for (int i = 0; i < ndim_; ++i) {
            dx_e[i] = -g_e[i] / w[i];
        }

        // Rotate back to original basis: dx = V * dx_e
        std::vector<double> dx(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                dx[i] += V[i + j * ndim_] * dx_e[j];
            }
        }

        return dx;
    }

    /**
     * @brief Compute raw NR step with 1D-compatible fallback logic.
     *
     * Generalizes optimize_1d_config_fon step computation to N dimensions:
     * 1. Eigendecompose H -> eigenvalues
     * 2. If any |eigenvalue| < hess_threshold -> fallback (singular)
     * 3. If reject_positive_hess and all eigenvalues > 0 -> fallback (convex)
     * 4. Fallback: proportional (-fraction*grad) or fixed-size steepest descent
     * 5. Otherwise: raw Newton dx = -H^{-1} * grad (no regularization)
     *
     * For N=1 this reproduces optimize_1d_config_fon exactly.
     */
    std::vector<double> compute_raw_nr_step(
        const std::vector<double>& grad,
        const std::vector<double>& hess,
        const MicroSolverConfig& cfg) const {

        // Eigendecompose H. For N=1: dsyev on 1x1 matrix gives eigenvalue = hess[0].
        std::vector<double> V(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) V[i] = hess[i];

        std::vector<double> w(ndim_);
        int lwork = std::max(3 * ndim_ - 1, 1);
        std::vector<double> work(lwork);
        int info = C_DSYEV('V', 'L', ndim_, V.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
            // dsyev failed: gradient fallback
            return compute_fallback_step(grad, cfg);
        }

        // Check fallback conditions (generalized from 1D):
        // - any |eigenvalue| < hess_threshold -> singular Hessian
        // - reject_positive_hess and all eigenvalues > 0 -> convex (boundary minimum expected)
        bool use_fallback = false;
        bool all_positive = true;
        for (int i = 0; i < ndim_; ++i) {
            if (std::abs(w[i]) < cfg.hess_threshold) use_fallback = true;
            if (w[i] <= 0.0) all_positive = false;
        }
        if (cfg.reject_positive_hess && all_positive) use_fallback = true;

        if (use_fallback) {
            return compute_fallback_step(grad, cfg);
        }

        // Raw Newton: dx = -H^{-1} * grad via eigendecomposition (no regularization)
        std::vector<double> g_e(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i)
            for (int j = 0; j < ndim_; ++j)
                g_e[i] += V[j + i * ndim_] * grad[j];

        std::vector<double> dx_e(ndim_);
        for (int i = 0; i < ndim_; ++i)
            dx_e[i] = -g_e[i] / w[i];

        std::vector<double> dx(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i)
            for (int j = 0; j < ndim_; ++j)
                dx[i] += V[i + j * ndim_] * dx_e[j];

        return dx;
    }

    /**
     * @brief Gradient-based fallback step (proportional or fixed-size steepest descent).
     *
     * For N=1: proportional gives -fraction*grad, fixed gives -copysign(max_step*fraction, grad).
     * For N>1: proportional gives -fraction*grad, fixed gives -(max_step*fraction)*grad/||grad||.
     * These are identical for N=1 since grad/||grad|| = sign(grad).
     */
    std::vector<double> compute_fallback_step(
        const std::vector<double>& grad,
        const MicroSolverConfig& cfg) const {

        if (cfg.proportional_fallback) {
            std::vector<double> dx(ndim_);
            for (int i = 0; i < ndim_; ++i) dx[i] = -cfg.fallback_fraction * grad[i];
            return dx;
        }
        double gnorm = vec_norm(grad);
        if (gnorm < 1e-10) return std::vector<double>(ndim_, 0.0);
        std::vector<double> dx(ndim_);
        double step = cfg.max_step * cfg.fallback_fraction;
        for (int i = 0; i < ndim_; ++i) dx[i] = -step * grad[i] / gnorm;
        return dx;
    }

    /**
     * @brief Golden-ratio backtracking line search with optional two-pass
     *
     * Pass 1: positive direction (factor starts at 1.0, shrinks by golden^2)
     * Pass 2 (if enabled and pass 1 fails): negative direction
     *
     * Clamping to [lower_bound, upper_bound] applied at each trial.
     * Accelerated shrink after halfway through max_ls_iter.
     */
    LSResult line_search(const FONObjective& obj,
                         const std::vector<double>& x_current,
                         const std::vector<double>& dx,
                         double E_current,
                         const MicroSolverConfig& cfg) const {

        double dx_norm = vec_norm(dx);
        int total_ls = 0;

        // Two-pass: pass 0 = positive direction, pass 1 = negative
        int n_passes = cfg.two_pass_ls ? 2 : 1;

        for (int pass = 0; pass < n_passes; ++pass) {
            double sign = (pass == 0) ? 1.0 : -1.0;
            double factor = sign;

            for (int ls = 0; ls < cfg.max_ls_iter; ++ls) {
                ++total_ls;

                // Trial point
                std::vector<double> x_trial(ndim_);
                for (int i = 0; i < ndim_; ++i) {
                    x_trial[i] = x_current[i] + factor * dx[i];
                }
                clamp(x_trial, cfg.lower_bound, cfg.upper_bound);

                double E_trial = obj.energy(x_trial);

                if (E_trial < E_current) {
                    // Energy decreased: accept
                    double actual_norm = 0.0;
                    for (int i = 0; i < ndim_; ++i) {
                        double d = x_trial[i] - x_current[i];
                        actual_norm += d * d;
                    }
                    return {x_trial, E_trial, std::sqrt(actual_norm), total_ls};
                }

                // Bailout: step too small
                double ls_bailout = (cfg.convergence_tol > 0.0) ? cfg.convergence_tol : 1e-14;
                if (std::abs(factor) * dx_norm < ls_bailout) {
                    break;
                }

                // Shrink factor (golden ratio backtracking)
                factor /= GOLDEN_SQ;
                // Accelerated shrink after halfway
                if (ls > cfg.max_ls_iter / 2) {
                    factor /= GOLDEN_SQ;
                }
            }
        }

        // No energy decrease found in either direction: stay at current point
        return {x_current, E_current, 0.0, total_ls};
    }

    static void clamp(std::vector<double>& x, double lb, double ub) {
        for (double& v : x) {
            v = std::max(lb, std::min(ub, v));
        }
    }

    static double vec_norm(const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x * x;
        return std::sqrt(s);
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_FON_SOLVER_H
