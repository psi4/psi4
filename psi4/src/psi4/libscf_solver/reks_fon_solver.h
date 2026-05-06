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

/// FON optimization objective. Each callback must set FON state internally
/// before evaluating; solver passes trial points but does not manage state.
struct FONObjective {
    int ndim;
    std::function<double(const std::vector<double>&)> energy;
    std::function<std::vector<double>(const std::vector<double>&)> gradient;
    std::function<std::vector<double>(const std::vector<double>&)> hessian;
};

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

/// N-dim Trust-Region FON solver. N=1 uses scalar Newton; N>=2 uses
/// C_DSYEV + secular-equation boundary step. Trust radius persists across
/// calls so multi-start or SCF iterations can share state.
class TrustRegionFONSolver {
public:
    explicit TrustRegionFONSolver(int ndim)
        : ndim_(ndim), trust_radius_(constants::TR_DELTA_INIT) {}

    FONOptResult optimize(const FONObjective& obj,
                          const std::vector<double>& start,
                          const TRSolverConfig& config) {
        assert(static_cast<int>(start.size()) == ndim_);

        FONOptResult result;
        result.fon = start;
        result.converged = false;

        clamp(result.fon, config.lower_bound, config.upper_bound);

        double E_old = obj.energy(result.fon);
        trust_radius_ = config.initial_trust_radius;

        for (int iter = 0; iter < config.max_iter; ++iter) {
            std::vector<double> grad = obj.gradient(result.fon);
            std::vector<double> eff_grad = effective_gradient(
                result.fon, grad, config.lower_bound, config.upper_bound);

            double grad_norm = norm(eff_grad);
            if (grad_norm < config.gradient_tol) {
                result.energy = E_old;
                result.converged = true;
                result.iterations = iter;
                return result;
            }

            std::vector<double> hess = obj.hessian(result.fon);
            std::vector<double> step = solve_tr_subproblem(eff_grad, hess, trust_radius_);

            std::vector<double> trial(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                trial[i] = result.fon[i] + step[i];
            }
            clamp(trial, config.lower_bound, config.upper_bound);

            for (int i = 0; i < ndim_; ++i) {
                step[i] = trial[i] - result.fon[i];
            }

            double E_new = obj.energy(trial);
            double actual = E_old - E_new;

            // predicted = -(g.step + 0.5 step.H.step)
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

            double step_norm = norm(step);

            if (rho > config.eta_very_good) {
                result.fon = trial;
                E_old = E_new;
                trust_radius_ = std::min(2.0 * trust_radius_, config.max_trust_radius);
            } else if (rho > config.eta_good) {
                result.fon = trial;
                E_old = E_new;
            } else if (rho > config.eta_accept) {
                result.fon = trial;
                E_old = E_new;
                trust_radius_ = std::max(0.5 * step_norm, config.min_trust_radius);
            } else {
                trust_radius_ = std::max(0.25 * step_norm, config.min_trust_radius);
            }

            if (trust_radius_ < config.min_trust_radius * 10.0 && step_norm < config.gradient_tol) {
                result.energy = E_old;
                result.converged = true;
                result.iterations = iter + 1;
                return result;
            }
        }

        result.energy = E_old;
        result.converged = true;
        result.iterations = config.max_iter;
        return result;
    }

    /// optimize() from each start, dedup, sort by energy (ascending).
    std::vector<FONOptResult> optimize_multi_start(
        const FONObjective& obj,
        const std::vector<std::vector<double>>& starts,
        const TRSolverConfig& config,
        double dedup_tol = 0.01) {

        std::vector<FONOptResult> all_results;

        for (size_t s = 0; s < starts.size(); ++s) {
            trust_radius_ = config.initial_trust_radius;

            auto result = optimize(obj, starts[s], config);
            result.start_id = static_cast<int>(s);
            all_results.push_back(std::move(result));
        }

        std::vector<FONOptResult> unique;
        for (auto& r : all_results) {
            bool is_dup = false;
            for (auto& u : unique) {
                if (r.is_duplicate_of(u, dedup_tol)) {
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

        std::sort(unique.begin(), unique.end(),
                  [](const FONOptResult& a, const FONOptResult& b) {
                      return a.energy < b.energy;
                  });

        return unique;
    }

    double trust_radius() const { return trust_radius_; }
    void set_trust_radius(double r) { trust_radius_ = r; }
    int ndim() const { return ndim_; }

    /// TR subproblem: minimize g.p + 0.5 p.H.p s.t. ||p|| <= Delta.
    /// N=1 / N=2: closed-form fast paths. N>=3: DSYEV + secular equation.
    std::vector<double> solve_tr_subproblem(
        const std::vector<double>& g,
        const std::vector<double>& H,
        double Delta) const {

        using namespace constants;

        if (ndim_ == 1) {
            return solve_tr_subproblem_1d(g[0], H[0], Delta);
        }

        if (ndim_ == 2) {
            return solve_tr_subproblem_2d(g, H, Delta);
        }

        std::vector<double> A(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) {
            A[i] = H[i];
        }

        std::vector<double> w(ndim_);

        double work_opt = 0.0;
        int info = C_DSYEV('V', 'L', ndim_, A.data(), ndim_, w.data(), &work_opt, -1);
        int lwork = static_cast<int>(work_opt);
        if (lwork < 3 * ndim_) lwork = 3 * ndim_;
        std::vector<double> work(lwork);

        info = C_DSYEV('V', 'L', ndim_, A.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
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

        // g_e = V^T * g (V stored column-major from DSYEV)
        std::vector<double> g_e(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                g_e[i] += A[j + i * ndim_] * g[j];
            }
        }

        double lambda_min = w[0];

        if (lambda_min > HESSIAN_THRESHOLD) {
            std::vector<double> p_e(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                p_e[i] = -g_e[i] / w[i];
            }
            double p_norm = norm(p_e);

            if (p_norm <= Delta) {
                return rotate_back(A, p_e);
            }
            return solve_boundary_step(g_e, w, A, Delta);
        }

        double g_norm = norm(g);
        if (g_norm < 1e-14) {
            // Saddle: step along most negative eigenvector (column 0 of V)
            std::vector<double> step(ndim_);
            for (int i = 0; i < ndim_; ++i) {
                step[i] = Delta * A[i + 0 * ndim_];
            }
            return step;
        }

        return solve_boundary_step(g_e, w, A, Delta);
    }

    /// Scalar TR subproblem (N=1).
    std::vector<double> solve_tr_subproblem_1d(double g, double h, double Delta) const {
        using namespace constants;

        if (h > HESSIAN_THRESHOLD) {
            double p = -g / h;
            if (std::abs(p) <= Delta) {
                return {p};
            }
            return {-std::copysign(Delta, g)};
        }
        if (std::abs(g) < 1e-14) {
            return {0.0};
        }
        return {-std::copysign(Delta, g)};
    }

    /// 2x2 TR subproblem via analytic trace/det eigendecomposition.
    std::vector<double> solve_tr_subproblem_2d(
        const std::vector<double>& g,
        const std::vector<double>& H,
        double Delta) const {

        using namespace constants;

        double H11 = H[0], H12 = H[1], H22 = H[3];
        double g1 = g[0], g2 = g[1];

        double trace = H11 + H22;
        double det = H11 * H22 - H12 * H12;

        double discriminant = trace * trace - 4.0 * det;
        if (discriminant < 0.0) discriminant = 0.0;
        double sqrt_disc = std::sqrt(discriminant);

        double lam1 = 0.5 * (trace - sqrt_disc);
        double lam2 = 0.5 * (trace + sqrt_disc);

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

        double g_eigen1 = v1[0]*g1 + v1[1]*g2;
        double g_eigen2 = v2[0]*g1 + v2[1]*g2;

        if (det < -HESSIAN_THRESHOLD) {
            return solve_boundary_step_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
        }

        if (std::abs(det) < HESSIAN_THRESHOLD || lam1 < HESSIAN_THRESHOLD) {
            double g_norm = std::sqrt(g1*g1 + g2*g2);
            if (g_norm < 1e-14) {
                return {0.0, 0.0};
            }
            return {-Delta * g1 / g_norm, -Delta * g2 / g_norm};
        }

        double inv_det = 1.0 / det;
        double p_newton_a = -inv_det * (H22 * g1 - H12 * g2);
        double p_newton_b = -inv_det * (-H12 * g1 + H11 * g2);

        double newton_norm = std::sqrt(p_newton_a*p_newton_a + p_newton_b*p_newton_b);

        if (newton_norm <= Delta) {
            return {p_newton_a, p_newton_b};
        }

        return solve_boundary_step_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
    }

    /// 2D boundary step via secular equation.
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

    /// Newton-iterated secular equation phi(mu) = sum (g_e[i]/(w[i]+mu))^2 - Delta^2 = 0,
    /// then back-transform p = V * (-g_e / (w + mu)) to original basis.
    std::vector<double> solve_boundary_step(
        const std::vector<double>& g_e,
        const std::vector<double>& w,
        const std::vector<double>& V,
        double Delta) const {

        using namespace constants;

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

        std::vector<double> p_e(ndim_);
        for (int i = 0; i < ndim_; ++i) {
            double d = w[i] + mu;
            if (std::abs(d) < 1e-15) d = std::copysign(1e-15, d);
            p_e[i] = -g_e[i] / d;
        }

        return rotate_back(V, p_e);
    }

    /// p[j] = sum_i V[j + i*ndim] * p_e[i]  (V column-major).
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

    /// Zero out gradient components pushing outside [lb, ub].
    std::vector<double> effective_gradient(
        const std::vector<double>& x,
        const std::vector<double>& grad,
        double lb, double ub) const {

        const double eps = 1e-10;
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

/// Multi-start grid: N=1 -> {current, 0.5, 1.0, 1.5}; N>=2 -> diradical + near-closed
/// (+ HAM-DIAG if non-canonical, + current_fon if sized).
inline std::vector<std::vector<double>> generate_multistart_grid(
    int ndim,
    const std::vector<double>& current_fon,
    const std::vector<double>& hamdiag_fon = {}) {

    std::vector<std::vector<double>> starts;

    if (ndim == 1) {
        starts.push_back(current_fon);
        starts.push_back({0.5});
        starts.push_back({1.0});
        starts.push_back({1.5});
    } else {
        starts.push_back(std::vector<double>(ndim, 1.0));
        starts.push_back(std::vector<double>(ndim, 2.0 - constants::FON_BOUNDARY_EPS));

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

        if (static_cast<int>(current_fon.size()) == ndim) {
            starts.push_back(current_fon);
        }
    }

    return starts;
}

/// Select best multi-start solution. ENERGY = lowest. DIABATIC = closest to prev_fon.
/// AUTO = diabatic if within energy_tolerance of lowest, else lowest.
/// Solutions assumed sorted by energy ascending (as from optimize_multi_start).
inline FONOptResult select_best_solution(
    const std::vector<FONOptResult>& solutions,
    const std::vector<double>& prev_fon,
    const std::string& criterion,
    double energy_tolerance) {

    assert(!solutions.empty());

    if (solutions.size() == 1) {
        return solutions[0];
    }

    const FONOptResult& lowest_energy = solutions[0];

    if (criterion == "ENERGY" || prev_fon.empty()) {
        return lowest_energy;
    }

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

    if (criterion == "AUTO") {
        double E_closest = solutions[closest_idx].energy;
        double E_lowest = lowest_energy.energy;
        if (E_closest - E_lowest < energy_tolerance) {
            return solutions[closest_idx];
        }
        return lowest_energy;
    }

    return lowest_energy;
}

/// 1D Newton-Raphson FON config. Presets:
///   scf_embedded: OSS1/OSS2, [0,2], boundary masking + reject positive hess
///   post_scf:     OSS3/OSS4, [1,2], simpler convergence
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

/// 1D Newton-Raphson FON optimizer (SCF-embedded or post-SCF presets).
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

        double eff_grad = grad;
        if (cfg.boundary_masking) {
            if (fon >= cfg.upper_bound - 1e-10 && grad < 0.0) eff_grad = 0.0;
            if (fon <= cfg.lower_bound + 1e-10 && grad > 0.0) eff_grad = 0.0;
        }

        double check_grad = cfg.boundary_masking ? eff_grad : grad;
        if (std::abs(check_grad) < cfg.grad_tol) break;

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

        if (std::abs(delta) > cfg.max_step) {
            delta = std::copysign(cfg.max_step, delta);
        }

        double fon_new = std::clamp(fon + delta, cfg.lower_bound, cfg.upper_bound);
        delta = fon_new - fon;
        fon = fon_new;
        set_fon(fon);

        if (cfg.check_step_convergence && std::abs(delta) < cfg.step_tol) break;
    }

    return fon;
}

struct MicroSolverIterInfo {
    int iter;
    double energy;
    double grad_norm;
    double step_norm;
    int ls_iterations;
    std::vector<double> fon;
    std::vector<double> grad;
    std::vector<double> hess;
    std::vector<double> dx;
};

struct MicroSolverConfig {
    int max_nr_iter = 50;
    double lower_bound = 0.0;
    double upper_bound = 2.0;
    int debug_level = 0;             ///< >=1 fills history

    double gradient_tol = 0.0;       ///< ||grad|| (0 = disabled)
    double convergence_tol = 1e-12;  ///< ||dx|| (0 = disabled)

    double hess_threshold = 1e-10;
    bool reject_positive_hess = false;
    bool proportional_fallback = false;  ///< true = -fraction*grad; false = fixed-size SD
    double fallback_fraction = 0.5;
    double max_step = 0.0;               ///< 0 = unlimited
    bool boundary_masking = false;

    bool use_line_search = true;         ///< false = raw NR + clamp
    int max_ls_iter = 20;
    double min_eigenvalue = 0.01;        ///< LS-mode eigenvalue floor
    bool two_pass_ls = true;             ///< Try negative direction on failure
};

struct MicroSolverResult {
    std::vector<double> fon;
    double energy = 0.0;
    bool converged = false;
    int nr_iterations = 0;
    int total_ls_iterations = 0;
    std::vector<MicroSolverIterInfo> history;  // populated if debug_level >= 1
};

/// N-dim NR + golden-ratio line search FON solver. Reaches micro-convergence
/// in one call (vs. one TR step / SCF iter for TrustRegionFONSolver).
class FONMicroSolver {
public:
    explicit FONMicroSolver(int ndim) : ndim_(ndim) {}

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

            // Boundary masking: convergence check only; Newton step uses unmasked grad.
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

            if (cfg.gradient_tol > 0.0 && gnorm < cfg.gradient_tol) {
                result.energy = E_current;
                result.converged = true;
                result.nr_iterations = iter;
                result.total_ls_iterations = total_ls;
                return result;
            }

            std::vector<double> dx;
            if (cfg.use_line_search) {
                dx = compute_newton_step(grad, hess, cfg.min_eigenvalue);
            } else {
                dx = compute_raw_nr_step(grad, hess, cfg);
            }

            if (cfg.max_step > 0.0) {
                double dx_norm = vec_norm(dx);
                if (dx_norm > cfg.max_step) {
                    double scale = cfg.max_step / dx_norm;
                    for (int i = 0; i < ndim_; ++i) dx[i] *= scale;
                }
            }

            double actual_step_norm;
            if (cfg.use_line_search) {
                auto ls = line_search(obj, result.fon, dx, E_current, cfg);
                total_ls += ls.ls_iterations;
                result.fon = ls.fon;
                E_current = ls.energy;
                actual_step_norm = ls.actual_step_norm;
            } else {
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

    /// Regularized Newton dx = -H_reg^{-1} g via DSYEV; eigenvalues clamped to
    /// min_eigenvalue. Scalar fast path for N=1.
    std::vector<double> compute_newton_step(
        const std::vector<double>& grad,
        const std::vector<double>& hess,
        double min_eigenvalue) const {

        if (ndim_ == 1) {
            double h = hess[0];
            if (h < min_eigenvalue) h = min_eigenvalue;
            return {-grad[0] / h};
        }

        std::vector<double> V(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) V[i] = hess[i];

        std::vector<double> w(ndim_);
        int lwork = std::max(3 * ndim_ - 1, 1);
        std::vector<double> work(lwork);
        int info = C_DSYEV('V', 'L', ndim_, V.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
            double gnorm = vec_norm(grad);
            if (gnorm < 1e-14) return std::vector<double>(ndim_, 0.0);
            std::vector<double> step(ndim_);
            double fallback_step = 0.01;
            for (int i = 0; i < ndim_; ++i) {
                step[i] = -fallback_step * grad[i] / gnorm;
            }
            return step;
        }

        for (int i = 0; i < ndim_; ++i) {
            if (w[i] < min_eigenvalue) w[i] = min_eigenvalue;
        }

        std::vector<double> g_e(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                g_e[i] += V[j + i * ndim_] * grad[j];
            }
        }

        std::vector<double> dx_e(ndim_);
        for (int i = 0; i < ndim_; ++i) {
            dx_e[i] = -g_e[i] / w[i];
        }

        std::vector<double> dx(ndim_, 0.0);
        for (int i = 0; i < ndim_; ++i) {
            for (int j = 0; j < ndim_; ++j) {
                dx[i] += V[i + j * ndim_] * dx_e[j];
            }
        }

        return dx;
    }

    /// Raw Newton dx = -H^{-1} g; falls back to gradient step on singular H or
    /// (with reject_positive_hess) convex H. N-dim generalization of the 1D path.
    std::vector<double> compute_raw_nr_step(
        const std::vector<double>& grad,
        const std::vector<double>& hess,
        const MicroSolverConfig& cfg) const {

        std::vector<double> V(ndim_ * ndim_);
        for (int i = 0; i < ndim_ * ndim_; ++i) V[i] = hess[i];

        std::vector<double> w(ndim_);
        int lwork = std::max(3 * ndim_ - 1, 1);
        std::vector<double> work(lwork);
        int info = C_DSYEV('V', 'L', ndim_, V.data(), ndim_, w.data(), work.data(), lwork);

        if (info != 0) {
            return compute_fallback_step(grad, cfg);
        }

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

    /// Gradient fallback: proportional (-fraction*grad) or fixed-size SD.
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

    /// Golden-ratio backtracking LS, factor /= GOLDEN^2 (accelerated past midpoint).
    /// Two-pass tries the negative direction if positive fails.
    LSResult line_search(const FONObjective& obj,
                         const std::vector<double>& x_current,
                         const std::vector<double>& dx,
                         double E_current,
                         const MicroSolverConfig& cfg) const {

        double dx_norm = vec_norm(dx);
        int total_ls = 0;

        int n_passes = cfg.two_pass_ls ? 2 : 1;

        for (int pass = 0; pass < n_passes; ++pass) {
            double sign = (pass == 0) ? 1.0 : -1.0;
            double factor = sign;

            for (int ls = 0; ls < cfg.max_ls_iter; ++ls) {
                ++total_ls;

                std::vector<double> x_trial(ndim_);
                for (int i = 0; i < ndim_; ++i) {
                    x_trial[i] = x_current[i] + factor * dx[i];
                }
                clamp(x_trial, cfg.lower_bound, cfg.upper_bound);

                double E_trial = obj.energy(x_trial);

                if (E_trial < E_current) {
                    double actual_norm = 0.0;
                    for (int i = 0; i < ndim_; ++i) {
                        double d = x_trial[i] - x_current[i];
                        actual_norm += d * d;
                    }
                    return {x_trial, E_trial, std::sqrt(actual_norm), total_ls};
                }

                double ls_bailout = (cfg.convergence_tol > 0.0) ? cfg.convergence_tol : 1e-14;
                if (std::abs(factor) * dx_norm < ls_bailout) {
                    break;
                }

                factor /= GOLDEN_SQ;
                if (ls > cfg.max_ls_iter / 2) {
                    factor /= GOLDEN_SQ;
                }
            }
        }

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
