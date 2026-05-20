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

/**
 * Solve H*c = E*S*c via rank-revealing Lowdin (canonical orthogonalization
 * with truncation of S-null modes).
 *
 * Diagonalize S = U diag(s) U^T. Partition s_i into active (s_i > sigma) and
 * null (s_i <= sigma). Build X = U_active diag(1/sqrt(s_active)). Project
 * Hp = X^T H X (size na x na) and diagonalize Hp.
 *
 * Output eigvecs: column j of eigenvectors[i*n+j] is the j-th eigvec.
 * First na entries: physical eigvals (sorted ascending); last n-na entries:
 * sentinel value (mu/sigma) with eigvec set to the S-null direction so
 * c^T S c ~ 0 marks them as non-physical via the standard Mulliken test.
 *
 * Unlike Tikhonov regularization (h/sqrt((s+sigma)(s+sigma)) with
 * mu*sigma/(s+sigma)^2 penalty), this scheme has no 1/sqrt(sigma) amplification
 * of FP noise into physical eigvals: identical-to-machine-precision (H, S)
 * inputs produce identical-to-machine-precision physical eigvals.
 *
 * H_in, S_in: row-major n*n symmetric (not destroyed). Outputs sized n / n*n.
 */
inline void generalized_diagonalize(double* H_in, double* S_in, int n,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors,
                                     double sigma = 1e-10,
                                     double mu = 10.0) {
    std::vector<double> S_copy(S_in, S_in + n * n);
    std::vector<double> s_evals, s_evecs;  // s_evecs[i*n+k] = i-th comp of k-th S-eigvec
    jacobi_diagonalize(S_copy.data(), n, s_evals, s_evecs);

    // jacobi sorts ascending: nulls at front, physicals at back.
    std::vector<int> active_idx;
    std::vector<int> null_idx;
    for (int k = 0; k < n; ++k) {
        if (s_evals[k] > sigma) active_idx.push_back(k);
        else                    null_idx.push_back(k);
    }
    const int na = static_cast<int>(active_idx.size());
    const int nn = static_cast<int>(null_idx.size());

    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(n * n, 0.0);

    if (na > 0) {
        // X[i, j_active] = U[i, active_idx[j_active]] / sqrt(s[active_idx[j_active]])
        std::vector<double> X(static_cast<size_t>(n) * na, 0.0);
        for (int ja = 0; ja < na; ++ja) {
            const int k = active_idx[ja];
            const double inv_sqrt = 1.0 / std::sqrt(s_evals[k]);
            for (int i = 0; i < n; ++i) X[i * na + ja] = s_evecs[i * n + k] * inv_sqrt;
        }

        // tmp[i, ja] = sum_k H[i, k] * X[k, ja]   (n x na)
        std::vector<double> tmp(static_cast<size_t>(n) * na, 0.0);
        for (int i = 0; i < n; ++i)
            for (int ja = 0; ja < na; ++ja) {
                double s_val = 0.0;
                for (int k = 0; k < n; ++k) s_val += H_in[i * n + k] * X[k * na + ja];
                tmp[i * na + ja] = s_val;
            }

        // Hp[ia, ja] = sum_i X[i, ia] * tmp[i, ja]   (na x na)
        std::vector<double> Hp(static_cast<size_t>(na) * na, 0.0);
        for (int ia = 0; ia < na; ++ia)
            for (int ja = 0; ja < na; ++ja) {
                double s_val = 0.0;
                for (int i = 0; i < n; ++i) s_val += X[i * na + ia] * tmp[i * na + ja];
                Hp[ia * na + ja] = s_val;
            }
        // Symmetrize: FP noise can break exact symmetry.
        for (int i = 0; i < na; ++i)
            for (int j = i + 1; j < na; ++j) {
                const double avg = 0.5 * (Hp[i * na + j] + Hp[j * na + i]);
                Hp[i * na + j] = Hp[j * na + i] = avg;
            }

        std::vector<double> hp_evals, hp_evecs;
        jacobi_diagonalize(Hp.data(), na, hp_evals, hp_evecs);

        // c = X * cp; column j of phys_eigvec is j-th physical eigvec, components in n-dim.
        for (int j = 0; j < na; ++j) {
            eigenvalues[j] = hp_evals[j];
            for (int i = 0; i < n; ++i) {
                double s_val = 0.0;
                for (int k = 0; k < na; ++k) s_val += X[i * na + k] * hp_evecs[k * na + j];
                eigenvectors[i * n + j] = s_val;
            }
        }
    }

    // Null states: column = original S-null eigvec; eigval = sentinel mu/sigma.
    // c^T S c = s_null ~ 0 so is_physical() returns false on these.
    const double sentinel = mu / sigma;
    for (int kn = 0; kn < nn; ++kn) {
        const int j = na + kn;
        const int s_k = null_idx[kn];
        eigenvalues[j] = sentinel;
        for (int i = 0; i < n; ++i) eigenvectors[i * n + j] = s_evecs[i * n + s_k];
    }
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_MATH_H
