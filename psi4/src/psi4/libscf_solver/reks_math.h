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

#ifndef REKS_MATH_H
#define REKS_MATH_H

/**
 * @file reks_math.h
 * @brief Pure math primitives for REKS(N,M): f(x) interpolant +
 * derivatives, GVBUnit, Microstate. All functions inline.
 */

#include <vector>
#include <cmath>
#include <string>
#include <stdexcept>
#include "psi4/libqt/qt.h"
#include <sstream>
#include <algorithm>
#include <utility>
#include <limits>

namespace psi {
namespace reks {

/// Interpolation parameter,
constexpr double DELTA = 0.4;

/// Numerical thresholds for FON optimization and convergence checks.
namespace constants {
constexpr double ENERGY_THRESHOLD = 1e-10;   ///< Energy comparison threshold
constexpr double FON_THRESHOLD = 1e-10;      ///< FON value threshold
constexpr double HESSIAN_THRESHOLD = 1e-10;  ///< Hessian singularity threshold
constexpr double NORM_THRESHOLD = 1e-14;     ///< Eigenvector normalization threshold
constexpr int FON_MAX_ITER = 50;             ///< Maximum FON optimization iterations
constexpr double FON_TOL = 1e-10;            ///< FON convergence tolerance
constexpr double FON_MAX_STEP = 0.2;         ///< Maximum FON update step size

constexpr double OSCILLATION_THRESHOLD = 0.02;  ///< Oscillation detection threshold

constexpr double GOLDEN_RATIO = 1.6180339887498949;
constexpr int LINE_SEARCH_MAX_ITER = 20;

// Trust-region constants (TRAH method).
constexpr double TR_DELTA_INIT = 0.2;      ///< Initial trust region radius
constexpr double TR_DELTA_MIN = 1e-4;      ///< Minimum trust region radius
constexpr double TR_DELTA_MAX = 1.0;       ///< Maximum trust region radius
constexpr double TR_ETA_ACCEPT = 0.0;      ///< Threshold for step acceptance (rho > eta_accept)
constexpr double TR_ETA_GOOD = 0.25;       ///< Threshold for good step (radius unchanged)
constexpr double TR_ETA_VERY_GOOD = 0.75;  ///< Threshold for very good step (radius increases)
constexpr int TR_MAX_SECULAR_ITER = 50;    ///< Max iterations for secular equation solver
constexpr double TR_SECULAR_TOL = 1e-12;   ///< Tolerance for secular equation convergence

/// FON box-constraint slack: keep strictly inside [eps, 2-eps].
constexpr double FON_BOUNDARY_EPS = 0.0;

constexpr double H_FF_EIGENVALUE_FLOOR = 0.01;  ///< Min eigenvalue for H_ff regularization
}  // namespace constants

/// Interpolant f(x) = x^(1 - (x+delta)/(2(1+delta))), x = n_p*n_q in [0,1].
inline double f_interp(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    const double c = 0.5 / (1.0 + DELTA);
    const double exponent = 1.0 - c * (x + DELTA);

    return std::pow(x, exponent);
}

/// df/dx = f * (exponent/x - c*ln(x)) for x in (0,1); zero at boundaries.
inline double df_interp(double x) {
    if (x <= 1e-14) return 0.0;
    if (x >= 1.0) return 0.0;

    const double c = 0.5 / (1.0 + DELTA);
    const double exponent = 1.0 - c * (x + DELTA);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    return f * (exponent / x - c * log_x);
}

/// d2f/dx2 = f * ((exp/x - c*ln x)^2 - exp/x^2 - 2c/x); zero at boundaries.
inline double d2f_interp(double x) {
    if (x <= 1e-14) return 0.0;
    if (x >= 1.0) return 0.0;

    const double c = 0.5 / (1.0 + DELTA);
    const double exponent = 1.0 - c * (x + DELTA);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    const double term1 = exponent / x - c * log_x;
    const double term2 = -exponent / (x * x) - 2.0 * c / x;

    return f * (term1 * term1 + term2);
}

/// GVB unit (orbital group + electron-count constraint). Each unit contributes
/// n_dof independent FON variables. GVB(2,2): n_e=2, orbitals={p,q}, n_dof=1.
/// SOMO(1,1): 1 orbital, n_dof=0. fon_offset indexes the scheme-0 block of
/// n_geminals_ on the owning active-space object.
struct GVBUnit {
    int n_electrons;             ///< Electrons in this unit (2 for GVB, 1 for SOMO)
    std::vector<int> orbitals;   ///< Active orbital indices (0-based in active space)
    int fon_offset;              ///< Index into n_geminals_ of the owning active space (scheme-0 block)
    int n_dof;                   ///< Independent FON variables (K-1 for GVB(2,K), 0 for SOMO)

    /// Number of orbitals in this unit
    int n_orbitals() const { return static_cast<int>(orbitals.size()); }

    /// Is this a singly-occupied molecular orbital?
    bool is_somo() const { return n_electrons == 1; }
};

/// Slater determinant occupation pattern in the active space (alpha/beta in {0,1}).
/// Orbital labels are 'a','b','c','d' (alpha) and 'a_','b_','c_','d_' (beta);
/// REKS(2,2) microstates: |a,a_|, |b,b_|, |a,b_|, |a,b| (triplet component).
struct Microstate {
    std::vector<int> alpha;  ///< Alpha spin occupations (0 or 1) per active orbital
    std::vector<int> beta;   ///< Beta spin occupations (0 or 1) per active orbital
    std::string label;       ///< Determinant string, e.g. "|a,a_,b,b_|". Empty if not set.

    Microstate() = default;

    /// Construct with explicit occupations (label defaults to empty)
    Microstate(std::vector<int> a, std::vector<int> b) : alpha(std::move(a)), beta(std::move(b)) {}

    /// Construct with explicit occupations and label
    Microstate(std::vector<int> a, std::vector<int> b, std::string lbl)
        : alpha(std::move(a)), beta(std::move(b)), label(std::move(lbl)) {}

    /**
     * @brief Number of active orbitals
     */
    int n_orbitals() const { return static_cast<int>(alpha.size()); }

    /**
     * @brief Total alpha electrons in active space
     */
    int n_alpha() const {
        int n = 0;
        for (int a : alpha) n += a;
        return n;
    }

    /**
     * @brief Total beta electrons in active space
     */
    int n_beta() const {
        int n = 0;
        for (int b : beta) n += b;
        return n;
    }

    /**
     * @brief Total electrons in active space
     */
    int n_electrons() const { return n_alpha() + n_beta(); }

    /**
     * @brief Spin projection Sz = (n_alpha - n_beta) / 2
     */
    double Sz() const { return 0.5 * (n_alpha() - n_beta()); }

    /**
     * @brief Check if closed-shell (alpha == beta)
     */
    bool is_closed_shell() const { return alpha == beta; }

    /**
     * @brief Total occupation of orbital i (0, 1, or 2)
     */
    int occupation(int i) const { return alpha[i] + beta[i]; }

    /**
     * @brief String representation for debugging
     */
    std::string to_string() const {
        std::ostringstream oss;
        oss << "alpha={";
        for (size_t i = 0; i < alpha.size(); i++) {
            if (i > 0) oss << ",";
            oss << alpha[i];
        }
        oss << "}, beta={";
        for (size_t i = 0; i < beta.size(); i++) {
            if (i > 0) oss << ",";
            oss << beta[i];
        }
        oss << "}";
        return oss.str();
    }
};

/// Configuration energy E = sum_L weights[L] * E_micro[L].
/// Weights already absorb the FACT open-shell symmetry factor.
inline double compute_config_energy(const std::vector<double>& weights, const std::vector<double>& E_micro) {
    double E = 0.0;
    int n = static_cast<int>(std::min(weights.size(), E_micro.size()));
    for (int L = 0; L < n; ++L) {
        E += weights[L] * E_micro[L];
    }
    return E;
}

/// Jacobi eigensolver for real symmetric NxN. H is destroyed; eigenvalues
/// returned ascending; eigenvectors[i*n+j] = i-th component of j-th eigenvector.
inline void jacobi_diagonalize(double* H, int n, std::vector<double>& eigenvalues, std::vector<double>& eigenvectors,
                               double tol = 1e-14, int max_iter = 100) {
    int nn = n * n;

    eigenvectors.assign(nn, 0.0);
    for (int i = 0; i < n; ++i) {
        eigenvectors[i * n + i] = 1.0;
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double aij = std::abs(H[i * n + j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }

        if (max_off < tol) break;

        double app = H[p * n + p];
        double aqq = H[q * n + q];
        double apq = H[p * n + q];

        double theta = (aqq - app) / (2.0 * apq);
        double t = (theta >= 0) ? 1.0 / (theta + std::sqrt(1.0 + theta * theta))
                                : -1.0 / (-theta + std::sqrt(1.0 + theta * theta));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;

        H[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        H[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        H[p * n + q] = H[q * n + p] = 0.0;

        for (int k = 0; k < n; ++k) {
            if (k != p && k != q) {
                double hkp = H[k * n + p];
                double hkq = H[k * n + q];
                H[k * n + p] = H[p * n + k] = c * hkp - s * hkq;
                H[k * n + q] = H[q * n + k] = s * hkp + c * hkq;
            }
        }

        for (int k = 0; k < n; ++k) {
            double vkp = eigenvectors[k * n + p];
            double vkq = eigenvectors[k * n + q];
            eigenvectors[k * n + p] = c * vkp - s * vkq;
            eigenvectors[k * n + q] = s * vkp + c * vkq;
        }
    }

    eigenvalues.resize(n);
    for (int i = 0; i < n; ++i) {
        eigenvalues[i] = H[i * n + i];
    }

    for (int i = 0; i < n - 1; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (eigenvalues[j] < eigenvalues[i]) {
                std::swap(eigenvalues[i], eigenvalues[j]);
                for (int k = 0; k < n; ++k) {
                    std::swap(eigenvectors[k * n + i], eigenvectors[k * n + j]);
                }
            }
        }
    }
}

/// Clip eigenvalues of symmetric NxN matrix below floor.
/// Eigendecomposes H, clips lambda_i = max(lambda_i, floor), reconstructs.
/// Returns number of eigenvalues clipped.
inline int clip_negative_eigenvalues(double* H, int n, double floor) {
    if (n <= 0) return 0;
    if (n == 1) {
        int clipped = (H[0] < floor) ? 1 : 0;
        if (clipped) H[0] = floor;
        return clipped;
    }

    std::vector<double> H_work(H, H + n * n);
    std::vector<double> evals, evecs;
    jacobi_diagonalize(H_work.data(), n, evals, evecs);

    int n_clipped = 0;
    for (int i = 0; i < n; ++i) {
        if (evals[i] < floor) {
            evals[i] = floor;
            ++n_clipped;
        }
    }
    if (n_clipped == 0) return 0;

    for (int a = 0; a < n; ++a) {
        for (int b = 0; b <= a; ++b) {
            double val = 0.0;
            for (int k = 0; k < n; ++k) {
                val += evecs[a * n + k] * evals[k] * evecs[b * n + k];
            }
            H[a * n + b] = val;
            H[b * n + a] = val;
        }
    }
    return n_clipped;
}

/**
 * Solve H*c = E*S*c via Tikhonov-regularized Lowdin.
 * Returns all n eigenvalues; null-space states cluster at mu/sigma.
 * H_in, S_in: row-major n*n symmetric (not destroyed). Outputs sized to n / n*n.
 */
inline void generalized_diagonalize(double* H_in, double* S_in, int n,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors,
                                     double sigma = 1e-10,
                                     double mu = 10.0) {
    std::vector<double> S_copy(S_in, S_in + n * n);
    std::vector<double> s_evals, s_evecs;
    jacobi_diagonalize(S_copy.data(), n, s_evals, s_evecs);

    // h = U^T * H * U
    std::vector<double> tmp(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                tmp[i * n + j] += H_in[i * n + k] * s_evecs[k * n + j];

    std::vector<double> h(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                h[i * n + j] += s_evecs[k * n + i] * tmp[k * n + j];

    // H''_ij = h_ij / sqrt((s_i+sigma)(s_j+sigma)) + mu*sigma*delta_ij/(s_i+sigma)^2
    std::vector<double> Hp(n * n);
    for (int i = 0; i < n; ++i) {
        double si_reg = std::max(s_evals[i], 0.0) + sigma;
        for (int j = 0; j < n; ++j) {
            double sj_reg = std::max(s_evals[j], 0.0) + sigma;
            Hp[i * n + j] = h[i * n + j] / std::sqrt(si_reg * sj_reg);
        }
        Hp[i * n + i] += mu * sigma / (si_reg * si_reg);
    }

    std::vector<double> hp_evals, hp_evecs;
    jacobi_diagonalize(Hp.data(), n, hp_evals, hp_evecs);

    // Back-transform c = X * c' with X = U * diag(1/sqrt(s+sigma))
    eigenvalues = std::move(hp_evals);
    eigenvectors.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                double x_ik = s_evecs[i * n + k] / std::sqrt(std::max(s_evals[k], 0.0) + sigma);
                eigenvectors[i * n + j] += x_ik * hp_evecs[k * n + j];
            }
}

/// Limit FON change vs prev_fon to max_delta per element (in-place).
inline void apply_fon_limiting(std::vector<double>& fon, const std::vector<double>& prev_fon, double max_delta) {
    if (prev_fon.empty() || fon.size() != prev_fon.size()) {
        return;
    }

    for (size_t i = 0; i < fon.size(); ++i) {
        double delta = fon[i] - prev_fon[i];
        if (std::abs(delta) > max_delta) {
            fon[i] = prev_fon[i] + std::copysign(max_delta, delta);
        }
    }
}

/// Clamp FONs to [0, 2] (in-place).
inline void clamp_fon_boundaries(std::vector<double>& fon) {
    for (double& n : fon) {
        n = std::clamp(n, 0.0, 2.0);
    }
}

/// KKT-style convergence: |g|<tol in interior, g>=-tol at n=0, g<=tol at n=2.
inline bool check_fon_convergence(const std::vector<double>& fon, const std::vector<double>& grad, double tol) {
    for (size_t i = 0; i < fon.size(); ++i) {
        double n = fon[i];
        double g = grad[i];

        if (n > 1e-10 && n < 2.0 - 1e-10) {
            if (std::abs(g) > tol) {
                return false;
            }
        } else if (n <= 1e-10) {
            if (g < -tol) {
                return false;
            }
        } else if (n >= 2.0 - 1e-10) {
            if (g > tol) {
                return false;
            }
        }
    }

    return true;
}

/// FON solver options (Psi4 Options mirror).
struct FONSolverConfig {
    std::vector<double> initial_fons;
    std::string branch_criterion = "AUTO";  ///< ENERGY / DIABATIC / AUTO
    double energy_tolerance = 0.01;         ///< AUTO branch energy tol [Ha]
    bool report_all_solutions = false;
    bool enforce_symmetry = false;          ///< Force n_a = n_b
    int freeze_iters = 0;
    int init_delay = 0;
    double max_delta = 2.0;                 ///< Max FON change per SCF iter
};

struct ConvergenceState;

/// Per-iteration context handed to solve_fon().
struct FONSolverContext {
    int scf_iteration = 0;
    int debug_level = 0;
    const ConvergenceState* convergence = nullptr;
};

/// FON solver snapshot for one SCF iteration (consumed by diagnostics line).
struct FONDiagnostics {
    static constexpr int MAX_PAIRS = 4;

    bool valid = false;         ///< Whether diagnostics were filled this iteration
    int fon_solver_iters = 0;   ///< Inner TR iterations used
    double trust_radius = 0.0;  ///< Trust radius after optimization
    double E_SA = 0.0;          ///< State-averaged energy at current FON

    int n_fon = 0;                            ///< Number of FON variables
    double fon[MAX_PAIRS] = {};               ///< FON values (bonding orbital per pair)
    double grad[MAX_PAIRS] = {};              ///< dE_SA/df_p at current FON
    double hess[MAX_PAIRS * MAX_PAIRS] = {};  ///< d2E_SA/(df_p df_q), row-major
    double grad_norm = 0.0;                   ///< ||gradient||

    bool symmetry_detected[MAX_PAIRS] = {};  ///< Per-pair symmetry detection
    bool oscillation_frozen = false;         ///< FON frozen due to oscillation
    bool fon_limited = false;                ///< FON was clamped by max_delta

    void reset() { *this = FONDiagnostics{}; }
};

struct DelocResult {
    double phi = 0.0;       ///< Rotation applied (rad)
    double ff_before = 0.0;
    double ff_after = 0.0;
    int nr_iters = 0;
    bool converged = true;  ///< False if Phase 1 failed to bracket the maximum
};

/// Givens-rotate (v1, v2) to maximize ff = sum_{mu,nu} v1[mu]^2 S^2 v2[nu]^2.
/// Phase 1: bisection until f'' < -0.1; Phase 2: Newton-Raphson on f' = 0.
class PairDelocalizer {
   public:
    static DelocResult delocalize(double** S, double* v1, double* v2, int nso) {
        constexpr double ulim = 1.0e-8;
        constexpr double pi_over_4 = M_PI / 4.0;
        constexpr int maxit = 20;

        DelocResult result;
        result.converged = true;

        std::vector<double> v1_old(nso), v2_old(nso);
        std::copy(v1, v1 + nso, v1_old.begin());
        std::copy(v2, v2 + nso, v2_old.begin());

        double ff = 0.0, f1 = 0.0, f2 = 0.0;
        compute_ff_derivatives(S, v1, v2, nso, ff, f1, f2);
        result.ff_before = ff;

        if (std::abs(f1) <= ulim) {
            result.ff_after = ff;
            return result;
        }

        double phi = 0.0;
        if (f2 >= -0.1) {
            double step = pi_over_4;
            double sig = 0.5;
            int itr = 0;

            for (itr = 0; itr <= maxit; ++itr) {
                phi += sig * step;
                double cs = std::cos(phi);
                double ss = std::sin(phi);

                for (int mu = 0; mu < nso; ++mu) {
                    v1[mu] = v1_old[mu] * cs + v2_old[mu] * ss;
                    v2[mu] = -v1_old[mu] * ss + v2_old[mu] * cs;
                }

                compute_ff_derivatives(S, v1, v2, nso, ff, f1, f2);

                if (f1 < 0.0 && sig > 0.0) sig = -sig;
                step *= 0.5;

                if (f2 < -0.1) break;
            }

            if (f2 >= 0.0 && itr > maxit) {
                std::copy(v1_old.begin(), v1_old.end(), v1);
                std::copy(v2_old.begin(), v2_old.end(), v2);
                result.ff_after = result.ff_before;
                result.converged = false;
                return result;
            }
        }

        double phi_new = phi;
        int nr_count = 0;
        for (int itr = 0; itr <= maxit; ++itr) {
            phi = phi_new;
            double cs = std::cos(phi);
            double ss = std::sin(phi);

            for (int mu = 0; mu < nso; ++mu) {
                v1[mu] = v1_old[mu] * cs + v2_old[mu] * ss;
                v2[mu] = -v1_old[mu] * ss + v2_old[mu] * cs;
            }

            compute_ff_derivatives(S, v1, v2, nso, ff, f1, f2);

            phi_new = phi - f1 / f2;
            nr_count++;

            if (std::abs(f1) <= ulim) break;
        }

        result.phi = phi;
        result.ff_after = ff;
        result.nr_iters = nr_count;
        return result;
    }

   private:
    /// ff and its first/second derivatives w.r.t. rotation angle phi at phi=0.
    static void compute_ff_derivatives(double** S, const double* v1, const double* v2,
                                       int nso, double& ff, double& f1, double& f2) {
        ff = 0.0;
        f1 = 0.0;
        f2 = 0.0;

        for (int nu = 0; nu < nso; ++nu) {
            double temp0 = 0.0;
            double temp1 = 0.0;
            double temp2 = 0.0;
            double tmp22 = 0.0;

            for (int mu = 0; mu < nso; ++mu) {
                double s2 = S[mu][nu] * S[mu][nu];
                double v1sq = v1[mu] * v1[mu];
                double v2sq = v2[mu] * v2[mu];
                temp0 += v1sq * s2;
                temp1 += (v2sq - v1sq) * s2;
                temp2 += v1[mu] * v2[mu] * s2;
                tmp22 += v2sq * s2;
            }

            double v1nu = v1[nu];
            double v2nu = v2[nu];
            double v1v2 = v1nu * v2nu;

            ff += temp0 * v2nu * v2nu;
            f1 += temp1 * v1v2;
            f2 += 2.0 * temp0 * v1nu * v1nu + 2.0 * tmp22 * v2nu * v2nu - 8.0 * temp2 * v1v2;
        }
        f2 -= 4.0 * ff;
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_MATH_H
