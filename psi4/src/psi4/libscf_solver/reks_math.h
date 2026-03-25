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
 * @brief Level 1: Pure mathematical functions for REKS(N,M)
 *
 * This header-only file contains:
 * - Filatov interpolating function f(x) and derivatives (universal for all REKS)
 * - GVBPair struct for orbital pair with FON constraint
 * - Microstate struct for Slater determinant occupation pattern
 *
 * All functions are inline for maximum performance (no virtual calls).
 *
 * References:
 * - Filatov, M. et al. J. Chem. Phys. 147, 064104 (2017) - Eq. 5
 * - Filatov, M.; Shaik, S. Chem. Phys. Lett. 1999, 304, 429-437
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

// ============================================================================
// Constants
// ============================================================================

/// Filatov interpolation parameter delta for all REKS variants.
/// Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. 5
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

// Oscillation detection threshold for FON optimizer
constexpr double OSCILLATION_THRESHOLD = 0.02;  ///< Oscillation detection threshold

// Line search constants
constexpr double GOLDEN_RATIO = 1.6180339887498949;  ///< Golden ratio phi = (1+sqrt(5))/2
constexpr int LINE_SEARCH_MAX_ITER = 20;             ///< Maximum line search iterations

// ========================================================================
// Trust-Region constants for FON optimization
// Reference: Trust-Region Augmented Hessian (TRAH) method
// ========================================================================
constexpr double TR_DELTA_INIT = 0.2;      ///< Initial trust region radius
constexpr double TR_DELTA_MIN = 1e-4;      ///< Minimum trust region radius
constexpr double TR_DELTA_MAX = 1.0;       ///< Maximum trust region radius
constexpr double TR_ETA_ACCEPT = 0.0;      ///< Threshold for step acceptance (rho > eta_accept)
constexpr double TR_ETA_GOOD = 0.25;       ///< Threshold for good step (radius unchanged)
constexpr double TR_ETA_VERY_GOOD = 0.75;  ///< Threshold for very good step (radius increases)
constexpr int TR_MAX_SECULAR_ITER = 50;    ///< Max iterations for secular equation solver
constexpr double TR_SECULAR_TOL = 1e-12;   ///< Tolerance for secular equation convergence

// FON box constraint: keep strictly interior to [eps, 2-eps]
constexpr double FON_BOUNDARY_EPS = 0.0;  ///< Distance from FON boundary (0 or 2)

constexpr double H_FF_EIGENVALUE_FLOOR = 0.01;  ///< Min eigenvalue for H_ff regularization
}  // namespace constants

// ============================================================================
// Interpolating Function f(x) and Derivatives
// ============================================================================

/**
 * @brief Filatov interpolating function f(x)
 *
 * From Eq. 5 of Filatov et al. J. Chem. Phys. 147, 064104 (2017):
 *   f(x) = x^(1 - (x + delta) / (2 * (1 + delta)))
 *
 * where x = n_p * n_q is the product of FONs for a GVB pair.
 *
 * This function smoothly interpolates between:
 * - Strongly correlated limit (x -> 1): f(1) = 1
 * - Weakly correlated limit (x -> 0): f(0) = 0
 *
 * @param x Product of FONs: n_p * n_q (range: 0 to 1)
 * @return Interpolated value (range: 0 to 1)
 */
inline double f_interp(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    // exponent = 1 - (x + delta) / (2 * (1 + delta))
    const double c = 0.5 / (1.0 + DELTA);  // = 1 / (2 * (1 + delta))
    const double exponent = 1.0 - c * (x + DELTA);

    return std::pow(x, exponent);
}

/**
 * @brief First derivative df/dx of interpolating function
 *
 * Using chain rule on f(x) = x^g(x) where g(x) = 1 - c*(x + delta):
 *   df/dx = f(x) * (g(x)/x - c*ln(x))
 *         = f(x) * (exponent/x - c*ln(x))
 *
 * @param x Product of FONs: n_p * n_q
 * @return First derivative df/dx
 */
inline double df_interp(double x) {
    // Handle boundary cases
    if (x <= 1e-14) return 0.0;  // Avoid log(0) and division by zero
    if (x >= 1.0) return 0.0;    // Derivative is zero at saturation

    const double c = 0.5 / (1.0 + DELTA);
    const double exponent = 1.0 - c * (x + DELTA);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    // df/dx = f * (exponent/x - c*log(x))
    return f * (exponent / x - c * log_x);
}

/**
 * @brief Second derivative d2f/dx2 of interpolating function
 *
 * Differentiating df/dx = f * T where T = g/x - c*ln(x):
 *   f'' = f * (T^2 + T')
 *   T' = d/dx[g/x] - c/x = (c*delta-1)/x^2 - c/x
 *
 * Equivalently with g = exponent:
 *   T' = -g/x^2 - 2*c/x
 *   d2f/dx2 = f * (T^2 - g/x^2 - 2*c/x)
 *
 * @param x Product of FONs: n_p * n_q
 * @return Second derivative d2f/dx2
 */
inline double d2f_interp(double x) {
    // Handle boundary cases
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

// ============================================================================
// GVB Pair Structure
// ============================================================================

/**
 * @brief GVB orbital pair with FON constraint
 *
 * Represents a pair of orbitals (p, q) in the active space with
 * fractional occupation numbers satisfying: fon_p + fon_q = 2.0
 *
 * For REKS(2,2): Single pair (r, s) with n_r + n_s = 2
 * For REKS(4,4): Two pairs (a, d) and (b, c):
 *   - n_a + n_d = 2
 *   - n_b + n_c = 2
 */
struct GVBPair {
    int p;         ///< First orbital index in active space (0-based)
    int q;         ///< Second orbital index in active space (0-based)
    double fon_p;  ///< FON of orbital p
    double fon_q;  ///< FON of orbital q = 2 - fon_p

    /**
     * @brief Construct GVB pair with initial FON
     * @param p_ First orbital index
     * @param q_ Second orbital index
     * @param n_p Initial FON for orbital p (default: 1.0 for equal occupancy)
     */
    GVBPair(int p_ = 0, int q_ = 1, double n_p = 1.0) : p(p_), q(q_), fon_p(n_p), fon_q(2.0 - n_p) {}

    /**
     * @brief Set FON for orbital p (automatically updates q)
     * @param n_p New FON for orbital p
     */
    void set_fon(double n_p) {
        fon_p = n_p;
        fon_q = 2.0 - n_p;
    }

    /**
     * @brief Get product of FONs (argument for f_interp)
     * @return fon_p * fon_q
     */
    double product() const { return fon_p * fon_q; }

    /**
     * @brief Get f_interp value for this pair's FONs
     * @return f_interp(fon_p * fon_q)
     */
    double f_value() const { return f_interp(fon_p * fon_q); }
};

// ============================================================================
// GVB Unit Structure (generalized pair)
// ============================================================================

/**
 * @brief GVB unit: generalized orbital group with electron constraint
 *
 * Metadata layer over the flat FON vector (pairs_[]).
 * For current GVB(2,2) pairs: n_electrons=2, orbitals={p,q}, n_dof=1.
 * Future: GVB(2,K) has K orbitals and K-1 DoF; SOMO(1,1) has 1 orbital, 0 DoF.
 *
 * fon_offset maps this unit to its slice: pairs_[fon_offset .. fon_offset+n_dof-1].
 */
struct GVBUnit {
    int n_electrons;             ///< Electrons in this unit (2 for GVB, 1 for SOMO)
    std::vector<int> orbitals;   ///< Active orbital indices (0-based in active space)
    int fon_offset;              ///< Start index into flat pairs_[] / FON vector
    int n_dof;                   ///< Independent FON variables (K-1 for GVB(2,K), 0 for SOMO)

    /// Number of orbitals in this unit
    int n_orbitals() const { return static_cast<int>(orbitals.size()); }

    /// Is this a singly-occupied molecular orbital?
    bool is_somo() const { return n_electrons == 1; }

    /**
     * @brief Get FON for orbital at local index j within this unit
     *
     * For j < n_dof: reads directly from pairs_[fon_offset + j].fon_p
     * For j == n_dof (constraint orbital): n_electrons - sum(independent FONs)
     */
    double get_orbital_fon(int j, const std::vector<GVBPair>& pairs) const {
        if (j < n_dof)
            return pairs[fon_offset + j].fon_p;
        // Constraint orbital: n_elec - sum(independent)
        double sum = 0.0;
        for (int i = 0; i < n_dof; ++i) sum += pairs[fon_offset + i].fon_p;
        return n_electrons - sum;
    }
};

// ============================================================================
// Microstate Structure
// ============================================================================

/**
 * @brief Single Slater determinant occupation pattern
 *
 * Represents integer occupations (0 or 1) for alpha and beta electrons
 * in each active orbital. The full density is built from core orbitals
 * (always doubly occupied) plus this active space pattern.
 *
 * For REKS(2,2), 4 unique microstates (using symmetry):
 *   L=0: alpha={1,0}, beta={1,0}  (r doubly occupied)
 *   L=1: alpha={0,1}, beta={0,1}  (s doubly occupied)
 *   L=2: alpha={1,0}, beta={0,1}  (r-alpha, s-beta)
 *   L=3: alpha={1,1}, beta={0,0}  (triplet-like component)
 */
struct Microstate {
    std::vector<int> alpha;  ///< Alpha spin occupations (0 or 1) per active orbital
    std::vector<int> beta;   ///< Beta spin occupations (0 or 1) per active orbital

    /**
     * @brief Default constructor
     */
    Microstate() = default;

    /**
     * @brief Construct with given size
     * @param n_orbitals Number of active orbitals
     */
    explicit Microstate(int n_orbitals) : alpha(n_orbitals, 0), beta(n_orbitals, 0) {}

    /**
     * @brief Construct with explicit occupations
     * @param a Alpha occupations
     * @param b Beta occupations
     */
    Microstate(std::vector<int> a, std::vector<int> b) : alpha(std::move(a)), beta(std::move(b)) {}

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

// ============================================================================
// Configuration Energy Accumulation
// ============================================================================

/**
 * @brief Compute configuration energy: E = sum_L weights[L] * E_micro[L]
 *
 * Simple dot product of weights and microstate energies. Weights include
 * the FACT symmetry factor for open-shell microstates (absorbed into weights).
 *
 * @param weights Configuration-specific C_L weights (from compute_weights_XXX)
 * @param E_micro Microstate energies
 * @return Configuration energy
 */
inline double compute_config_energy(const std::vector<double>& weights, const std::vector<double>& E_micro) {
    double E = 0.0;
    int n = static_cast<int>(std::min(weights.size(), E_micro.size()));
    for (int L = 0; L < n; ++L) {
        E += weights[L] * E_micro[L];
    }
    return E;
}

// ============================================================================
// Jacobi Diagonalization of Symmetric Matrix
// ============================================================================

/**
 * @brief Jacobi diagonalization of NxN symmetric matrix.
 *
 * Finds all eigenvalues and eigenvectors of a real symmetric matrix using
 * cyclic Jacobi rotations with largest-off-diagonal pivot selection.
 * Uses the tangent formula (t = 1/(theta + sqrt(1+theta^2))) which avoids
 * catastrophic cancellation when diagonal elements are nearly equal.
 *
 * @param[in,out] H Row-major NxN symmetric matrix. Destroyed during computation.
 * @param[in]     n Matrix dimension
 * @param[out]    eigenvalues  Sorted eigenvalues (ascending), resized to n
 * @param[out]    eigenvectors Row-major matrix with columns = eigenvectors
 *                             (eigenvectors[i*n+j] = i-th component of j-th eigenvector), resized to n*n
 * @param[in]     tol Convergence threshold for off-diagonal elements (default 1e-14)
 * @param[in]     max_iter Maximum Jacobi sweeps (default 100)
 */
inline void jacobi_diagonalize(double* H, int n, std::vector<double>& eigenvalues, std::vector<double>& eigenvectors,
                               double tol = 1e-14, int max_iter = 100) {
    int nn = n * n;

    // Initialize eigenvectors to identity
    eigenvectors.assign(nn, 0.0);
    for (int i = 0; i < n; ++i) {
        eigenvectors[i * n + i] = 1.0;
    }

    // Jacobi iteration
    for (int iter = 0; iter < max_iter; ++iter) {
        // Find largest off-diagonal element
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

        // Compute Jacobi rotation using tangent formula (numerically stable)
        double app = H[p * n + p];
        double aqq = H[q * n + q];
        double apq = H[p * n + q];

        double theta = (aqq - app) / (2.0 * apq);
        double t = (theta >= 0) ? 1.0 / (theta + std::sqrt(1.0 + theta * theta))
                                : -1.0 / (-theta + std::sqrt(1.0 + theta * theta));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;

        // Apply rotation to H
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

        // Apply rotation to eigenvectors
        for (int k = 0; k < n; ++k) {
            double vkp = eigenvectors[k * n + p];
            double vkq = eigenvectors[k * n + q];
            eigenvectors[k * n + p] = c * vkp - s * vkq;
            eigenvectors[k * n + q] = s * vkp + c * vkq;
        }
    }

    // Extract eigenvalues
    eigenvalues.resize(n);
    for (int i = 0; i < n; ++i) {
        eigenvalues[i] = H[i * n + i];
    }

    // Sort eigenvalues ascending with corresponding eigenvector columns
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

    // Reconstruct: H[a][b] = sum_k evecs[a*n+k] * evals[k] * evecs[b*n+k]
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
 * Solve generalized symmetric eigenproblem H*c = E*S*c via Tikhonov
 * regularization with null-space penalty shift.
 *
 * Solves the regularized problem:
 *   (H + mu * Q_sigma) c = E (S + sigma * I) c
 *
 * where Q_sigma = U * diag(sigma/(s_i + sigma)) * U^T is the smooth
 * null-space projector (resolvent of S).
 *
 * Properties (proven in _MATH_REGULARIZED_LOWDIN.md):
 * - X^T * S_reg * X = I exactly (correct metric, no systematic bias)
 * - All n eigenvalues exist and are C^infinity smooth in H, S, sigma, mu
 * - Physical eigenvalue error: O(sigma / s_min) where s_min = smallest
 *   physical overlap eigenvalue
 * - Null-space eigenvalues cluster at mu/sigma (controlled, well-separated)
 * - No hard cutoffs, no dimension changes, no sentinels
 *
 * Algorithm:
 *   1. Diagonalize S = U * diag(s) * U^T
 *   2. Build H_reg in overlap eigenbasis: h_ij + mu*sigma*delta_ij/(s_i+sigma)
 *   3. Lowdin transform with S_reg: X = U * diag(1/sqrt(s+sigma))
 *      => X^T * S_reg * X = I  (exact)
 *   4. H'' = X^T * H_reg * X  (standard eigenproblem)
 *   5. Diagonalize H'' with Jacobi (n eigenvalues)
 *   6. Back-transform: c = X * c'
 *
 * @param[in] H_in  Row-major NxN symmetric Hamiltonian. Not destroyed.
 * @param[in] S_in  Row-major NxN symmetric overlap. Not destroyed.
 * @param[in] n     Matrix dimension
 * @param[out] eigenvalues  All n eigenvalues (ascending), resized to n
 * @param[out] eigenvectors Row-major n*n, columns = eigenvectors, resized to n*n
 * @param[in] sigma Tikhonov shift for overlap (default 1e-6)
 * @param[in] mu    Penalty energy for null-space states (default 1e-3 Ha)
 */
inline void generalized_diagonalize(double* H_in, double* S_in, int n,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors,
                                     double sigma = 1e-10,
                                     double mu = 10.0) {
    // Step 1: Diagonalize S with Jacobi
    std::vector<double> S_copy(S_in, S_in + n * n);
    std::vector<double> s_evals, s_evecs;
    jacobi_diagonalize(S_copy.data(), n, s_evals, s_evecs);
    // s_evecs: columns = eigenvectors of S (U matrix)
    // In this basis, S = diag(s_i), H -> h_ij = U^T H U

    // Step 2: Transform H into overlap eigenbasis: h = U^T * H * U
    // Then add penalty: h_reg_ij = h_ij + mu * sigma * delta_ij / (s_i + sigma)
    // Then Lowdin with S_reg: H''_ij = h_reg_ij / sqrt((s_i+sigma)(s_j+sigma))
    //
    // Combined in one step:
    // H''_ij = h_ij / sqrt((s_i+sigma)(s_j+sigma)) + mu*sigma*delta_ij / (s_i+sigma)^2

    // First compute h = U^T * H * U  [n x n]
    // tmp = H * U
    std::vector<double> tmp(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                tmp[i * n + j] += H_in[i * n + k] * s_evecs[k * n + j];

    // h = U^T * tmp
    std::vector<double> h(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                h[i * n + j] += s_evecs[k * n + i] * tmp[k * n + j];

    // Step 3: Build H'' = Lowdin-transformed (H + mu*Q_sigma) with S_reg
    // H''_ij = h_ij / sqrt((s_i+sigma)(s_j+sigma)) + mu*sigma*delta_ij/(s_i+sigma)^2
    std::vector<double> Hp(n * n);
    for (int i = 0; i < n; ++i) {
        double si_reg = std::max(s_evals[i], 0.0) + sigma;
        for (int j = 0; j < n; ++j) {
            double sj_reg = std::max(s_evals[j], 0.0) + sigma;
            Hp[i * n + j] = h[i * n + j] / std::sqrt(si_reg * sj_reg);
        }
        // Add penalty on diagonal
        Hp[i * n + i] += mu * sigma / (si_reg * si_reg);
    }

    // Step 4: Diagonalize H'' with Jacobi (standard eigenproblem, metric = I)
    std::vector<double> hp_evals, hp_evecs;
    jacobi_diagonalize(Hp.data(), n, hp_evals, hp_evecs);

    // Step 5: Back-transform c = X * c' where X = U * diag(1/sqrt(s+sigma))
    // eigenvectors[i*n+j] = sum_k U[i,k] * (1/sqrt(s_k+sigma)) * hp_evecs[k*n+j]
    eigenvalues = std::move(hp_evals);
    eigenvectors.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                double x_ik = s_evecs[i * n + k] / std::sqrt(std::max(s_evals[k], 0.0) + sigma);
                eigenvectors[i * n + j] += x_ik * hp_evecs[k * n + j];
            }
}

// ============================================================================
// Multi-Start FON Optimization Support
// ============================================================================

// ============================================================================
// FON Solver Helper Functions (stateless, shared between REKS22 and REKS44)
// ============================================================================

/**
 * @brief Apply FON limiting based on change from previous SCF iteration
 * @param fon Current FON values (modified in place)
 * @param prev_fon Previous iteration FON values
 * @param max_delta Maximum allowed change per SCF iteration
 */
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

/**
 * @brief Clamp FON values to physically valid range [0, 2]
 * @param fon FON values (modified in place)
 */
inline void clamp_fon_boundaries(std::vector<double>& fon) {
    for (double& n : fon) {
        n = std::clamp(n, 0.0, 2.0);
    }
}

/**
 * @brief Check FON convergence with boundary awareness
 *
 * At boundaries (n=0 or n=2), gradient may be non-zero but pointing
 * out of the feasible region - this is still a valid minimum.
 *
 * @param fon Current FON values
 * @param grad Gradient values
 * @param tol Convergence tolerance for gradient
 * @return true if converged
 */
inline bool check_fon_convergence(const std::vector<double>& fon, const std::vector<double>& grad, double tol) {
    for (size_t i = 0; i < fon.size(); ++i) {
        double n = fon[i];
        double g = grad[i];

        // Interior point: gradient must be small
        if (n > 1e-10 && n < 2.0 - 1e-10) {
            if (std::abs(g) > tol) {
                return false;
            }
        }
        // At lower boundary (n ~ 0): gradient should be >= 0 (pushing up)
        else if (n <= 1e-10) {
            if (g < -tol) {
                return false;
            }
        }
        // At upper boundary (n ~ 2): gradient should be <= 0 (pushing down)
        else if (n >= 2.0 - 1e-10) {
            if (g > tol) {
                return false;
            }
        }
    }

    return true;
}

// ============================================================================
// FON Solver Configuration and Context
// ============================================================================

/**
 * @brief Configuration for FON solver (read from Options at construction)
 *
 * Passed from REKS::reks_common_init() to REKSActiveSpace::configure_fon_solver().
 * All fields correspond to Psi4 Options.
 */
struct FONSolverConfig {
    std::vector<double> initial_fons;       ///< Initial FON per pair (empty = auto)
    std::string branch_criterion = "AUTO";  ///< Branch selection: ENERGY/DIABATIC/AUTO
    double energy_tolerance = 0.01;         ///< Energy tolerance for AUTO branch (Ha)
    bool report_all_solutions = false;      ///< Print all multi-start solutions
    bool enforce_symmetry = false;          ///< Force n_a = n_b
    int freeze_iters = 0;                   ///< Freeze FON for first N iterations
    int init_delay = 0;                     ///< Delay FON init by N iters (for localization)
    double max_delta = 2.0;                 ///< Max FON change per SCF iteration
};

/**
 * @brief Per-call context for solve_fon() (from SCF engine)
 *
 * Passed as parameter to solve_fon() each SCF iteration.
 * Contains data that the FON solver needs from the REKS SCF engine.
 */
// Forward declaration for optional convergence state pointer
struct ConvergenceState;

struct FONSolverContext {
    int scf_iteration = 0;                          ///< Current SCF iteration number
    int debug_level = 0;                            ///< Debug output level (0=none, 1=energies, 2=matrices)
    const ConvergenceState* convergence = nullptr;  ///< Optional convergence snapshot
};

/**
 * @brief Diagnostics snapshot from FON solver, filled each SCF iteration.
 *
 * Captures gradient, hessian, trust radius, and solver outcome at current FON.
 * Used by REKS::print_iteration_diagnostics() to emit a single parseable line.
 *
 * Max 4 FON variables (REKS(8,8) would need more, but that doesn't exist).
 */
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

// ============================================================================
// Pair Delocalization
// ============================================================================

/// Result of pair delocalization optimization
struct DelocResult {
    double phi = 0.0;       ///< Rotation angle applied (radians)
    double ff_before = 0.0; ///< Overlap metric before rotation
    double ff_after = 0.0;  ///< Overlap metric after rotation
    int nr_iters = 0;       ///< Total Newton-Raphson iterations
    bool converged = true;  ///< False if Phase 1 failed to find maximum region
};

/**
 * @class PairDelocalizer
 * @brief Maximize pair overlap metric by Givens rotation of two MO vectors
 *
 * The overlap metric for MOs p, q is:
 *   ff = sum_{mu,nu} C_mu^p^2 * S_{mu,nu}^2 * C_nu^q^2
 *
 * This measures how much two MOs share the same spatial region.
 * Delocalized (canonical) MOs have ff at maximum; localized MOs have ff at minimum.
 *
 * The optimization finds the Givens rotation angle phi that maximizes ff:
 *   v1' =  v1*cos(phi) + v2*sin(phi)
 *   v2' = -v1*sin(phi) + v2*cos(phi)
 *
 * Algorithm:
 *   Phase 1: bisection search for phi where f'' < -0.1 (maximum region)
 *   Phase 2: Newton-Raphson refinement
 *
 * Self-limiting: when MOs are already canonical, |f'| < ulim at phi=0
 * and the function returns immediately with zero rotation.
 */
class PairDelocalizer {
   public:
    /**
     * @brief Maximize pair overlap by Givens rotation (in-place)
     *
     * @param S    AO overlap matrix pointer [nso x nso], row-major (S[mu][nu] = Sp[mu][nu])
     * @param v1   MO coefficients of first orbital [nso], modified in-place
     * @param v2   MO coefficients of second orbital [nso], modified in-place
     * @param nso  Number of basis functions
     * @return     DelocResult with rotation angle and diagnostics
     */
    static DelocResult delocalize(double** S, double* v1, double* v2, int nso) {
        constexpr double ulim = 1.0e-8;
        constexpr double pi_over_4 = M_PI / 4.0;
        constexpr int maxit = 20;

        DelocResult result;
        result.converged = true;

        // Save original vectors
        std::vector<double> v1_old(nso), v2_old(nso);
        std::copy(v1, v1 + nso, v1_old.begin());
        std::copy(v2, v2 + nso, v2_old.begin());

        // Compute ff, f1, f2 at current orientation (phi=0)
        double ff = 0.0, f1 = 0.0, f2 = 0.0;
        compute_ff_derivatives(S, v1, v2, nso, ff, f1, f2);
        result.ff_before = ff;

        // Already at optimum?
        if (std::abs(f1) <= ulim) {
            result.ff_after = ff;
            return result;
        }

        // Phase 1: find phi where f2 < -0.1 (maximum region)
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
                // Failed to find maximum region: revert
                std::copy(v1_old.begin(), v1_old.end(), v1);
                std::copy(v2_old.begin(), v2_old.end(), v2);
                result.ff_after = result.ff_before;
                result.converged = false;
                return result;
            }
        }

        // Phase 2: Newton-Raphson from current phi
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
    /**
     * @brief Compute overlap metric ff and its first/second derivatives w.r.t. rotation angle
     *
     * ff  = sum_{mu,nu} v1[mu]^2 * S[mu][nu]^2 * v2[nu]^2
     * f1  = 2 * sum_{mu,nu} (v2[mu]^2 - v1[mu]^2) * S[mu][nu]^2 * v1[nu]*v2[nu]
     * f2  = 2 * sum_{mu,nu} (v1[mu]^2*S^2*v1[nu]^2 + v2[mu]^2*S^2*v2[nu]^2)
     *      - 8 * sum_{mu,nu} v1[mu]*v2[mu] * S^2 * v1[nu]*v2[nu] - 4*ff
     */
    static void compute_ff_derivatives(double** S, const double* v1, const double* v2,
                                       int nso, double& ff, double& f1, double& f2) {
        ff = 0.0;
        f1 = 0.0;
        f2 = 0.0;

        for (int nu = 0; nu < nso; ++nu) {
            double temp0 = 0.0;  // sum_mu v1[mu]^2 * S[mu][nu]^2
            double temp1 = 0.0;  // sum_mu (v2[mu]^2 - v1[mu]^2) * S[mu][nu]^2
            double temp2 = 0.0;  // sum_mu v1[mu]*v2[mu] * S[mu][nu]^2
            double tmp22 = 0.0;  // sum_mu v2[mu]^2 * S[mu][nu]^2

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
