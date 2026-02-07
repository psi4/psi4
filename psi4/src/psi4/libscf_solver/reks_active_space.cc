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

/**
 * @file reks_active_space.cc
 * @brief Implementation of REKS active space classes
 *
 * Contains implementations for:
 * - REKSActiveSpace factory methods
 * - REKS22Space (2 electrons in 2 orbitals)
 * - REKS44Space placeholder (4 electrons in 4 orbitals)
 */

#include "reks_active_space.h"
#include "psi4/libmints/matrix.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// ============================================================================
// Factory Methods
// ============================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_2_2(double w_pps, double w_oss) {
    return std::make_unique<REKS22Space>(w_pps, w_oss);
}

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_4_4(double w_pps) {
    return std::make_unique<REKS44Space>(w_pps);
}

// ============================================================================
// REKS22Space Implementation
// ============================================================================

REKS22Space::REKS22Space(double w_pps, double w_oss)
    : w_pps_(w_pps), w_oss_(w_oss) {
    // Initialize GVB pair at symmetric occupation: n_r=1.0, n_s=1.0
    // This is consistent with GAMESS and allows the FON optimizer to
    // find the global minimum (which may be at n_r != 2.0 for some systems).
    //
    // At n_r=1.0: C_0=0.25, C_1=0.25, C_2=0.5, C_3=0.0
    // All weights are non-negative, ensuring stable DIIS convergence.
    // The FON optimizer will find the correct minimum during Phase 2.
    pair_ = GVBPair(0, 1, 1.0);

    // Initialize microstate occupation patterns
    init_microstates();
}

void REKS22Space::init_microstates() {
    // 4 unique microstates for REKS(2,2)
    // Using spin symmetry: L=3=L=4, L=5=L=6
    //
    // Orbital indices: r=0, s=1
    //
    // From Filatov 2024, Table 2:
    //   L=0 (paper L=1): r doubly occupied  -> alpha={1,0}, beta={1,0}
    //   L=1 (paper L=2): s doubly occupied  -> alpha={0,1}, beta={0,1}
    //   L=2 (paper L=3): r-alpha, s-beta    -> alpha={1,0}, beta={0,1}
    //   L=3 (paper L=5): triplet-like       -> alpha={1,1}, beta={0,0}

    // L=0: r doubly occupied (closed-shell r)
    microstates_[0] = Microstate({1, 0}, {1, 0});

    // L=1: s doubly occupied (closed-shell s)
    microstates_[1] = Microstate({0, 1}, {0, 1});

    // L=2: r-alpha, s-beta (open-shell)
    microstates_[2] = Microstate({1, 0}, {0, 1});

    // L=3: triplet-like component (alpha on both r and s)
    microstates_[3] = Microstate({1, 1}, {0, 0});
}

void REKS22Space::compute_weights(std::vector<double>& C_L) const {
    // Resize if needed
    if (C_L.size() != 4) {
        C_L.resize(4);
    }

    // Get current FONs
    double n_r = pair_.fon_p;
    double n_s = pair_.fon_q;

    // Compute f(n_r * n_s) - the interpolating function
    double f = f_interp(n_r * n_s);

    // SA-REKS weight formulas for state-averaged ensemble
    // L=0: C_0 = w_PPS * n_r/2
    C_L[0] = w_pps_ * n_r / 2.0;

    // L=1: C_1 = w_PPS * n_s/2
    C_L[1] = w_pps_ * n_s / 2.0;

    // L=2: C_2 = w_OSS - 0.5 * w_PPS * f(n_r*n_s)
    C_L[2] = w_oss_ - 0.5 * w_pps_ * f;

    // L=3: C_3 = 0.5 * w_PPS * f(n_r*n_s) - 0.5 * w_OSS
    C_L[3] = 0.5 * w_pps_ * f - 0.5 * w_oss_;
}

void REKS22Space::compute_weight_derivs(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // Resize if needed
    if (dC_dfon.size() != 4) {
        dC_dfon.resize(4);
    }
    if (d2C_dfon2.size() != 4) {
        d2C_dfon2.resize(4);
    }

    // Get current FONs
    double n_r = pair_.fon_p;
    double n_s = pair_.fon_q;

    // Compute f and derivatives at x = n_r * n_s
    double x = n_r * n_s;
    double f = f_interp(x);
    double df_dx = df_interp(x);
    double d2f_dx2 = d2f_interp(x);

    // Chain rule: x = n_r * n_s, dx/dn_r = n_s (since n_s = 2 - n_r)
    // df/dn_r = df/dx * dx/dn_r = df/dx * n_s
    double df_dnr = df_dx * n_s;

    // d2f/dn_r^2 = d/dn_r[df/dx * n_s]
    //           = d2f/dx^2 * (dx/dn_r)^2 + df/dx * d(n_s)/dn_r
    //           = d2f/dx^2 * n_s^2 + df/dx * (-1)
    // Since dn_s/dn_r = -1
    double d2f_dnr2 = d2f_dx2 * n_s * n_s - df_dx;

    // First derivatives dC_L/dn_r:
    //
    // C_0 = w_PPS * n_r/2             -> dC_0/dn_r = w_PPS/2
    dC_dfon[0] = w_pps_ / 2.0;

    // C_1 = w_PPS * n_s/2             -> dC_1/dn_r = w_PPS * (-1/2) = -w_PPS/2
    dC_dfon[1] = -w_pps_ / 2.0;

    // C_2 = w_OSS - 0.5*w_PPS*f       -> dC_2/dn_r = -0.5*w_PPS*df/dn_r
    dC_dfon[2] = -0.5 * w_pps_ * df_dnr;

    // C_3 = 0.5*w_PPS*f - 0.5*w_OSS   -> dC_3/dn_r = 0.5*w_PPS*df/dn_r
    dC_dfon[3] = 0.5 * w_pps_ * df_dnr;

    // Second derivatives d2C_L/dn_r^2:
    //
    // C_0 and C_1 are linear in n_r, so second derivative = 0
    d2C_dfon2[0] = 0.0;
    d2C_dfon2[1] = 0.0;

    // C_2: d2C_2/dn_r^2 = -0.5*w_PPS * d2f/dn_r^2
    d2C_dfon2[2] = -0.5 * w_pps_ * d2f_dnr2;

    // C_3: d2C_3/dn_r^2 = 0.5*w_PPS * d2f/dn_r^2
    d2C_dfon2[3] = 0.5 * w_pps_ * d2f_dnr2;
}

int REKS22Space::get_alpha_base_idx(int L) const {
    // Convert occupation pattern to base density index using bitmask encoding.
    // index = sum(alpha[i] * 2^i) where i is orbital index.
    // Patterns: {0,0}->0, {1,0}->1, {0,1}->2, {1,1}->3
    const auto& micro = microstates_[L];
    return micro.alpha[0] + 2 * micro.alpha[1];
}

int REKS22Space::get_beta_base_idx(int L) const {
    // Same logic as alpha
    const auto& micro = microstates_[L];
    return micro.beta[0] + 2 * micro.beta[1];
}

std::vector<double> REKS22Space::compute_energy_gradient(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // For REKS(2,2): single FON variable n_r
    // dE_SA/dn_r = sum_L { FACT_L * dC_L/dn_r * E_L }
    //
    // Where FACT_L accounts for spin symmetry:
    //   L=0,1: FACT=1.0 (closed-shell)
    //   L=2,3: FACT=2.0 (open-shell with spin partner)

    std::vector<double> dC_dfon(4), d2C_dfon2(4);
    compute_weight_derivs(dC_dfon, d2C_dfon2);

    double gradient = 0.0;
    for (int L = 0; L < 4; ++L) {
        double FACT = (L >= 2) ? 2.0 : 1.0;
        gradient += FACT * dC_dfon[L] * E_micro[L];
    }

    return {gradient};
}

std::vector<double> REKS22Space::compute_energy_hessian(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // For REKS(2,2): single FON variable n_r
    // d2E_SA/dn_r^2 = sum_L { FACT_L * d2C_L/dn_r^2 * E_L }

    std::vector<double> dC_dfon(4), d2C_dfon2(4);
    compute_weight_derivs(dC_dfon, d2C_dfon2);

    double hessian = 0.0;
    for (int L = 0; L < 4; ++L) {
        double FACT = (L >= 2) ? 2.0 : 1.0;
        hessian += FACT * d2C_dfon2[L] * E_micro[L];
    }

    return {hessian};
}

// ============================================================================
// REKS22Space: Unified Target Function Interface
// ============================================================================

double REKS22Space::compute_target_energy(const std::vector<double>& E_micro) const {
    // For REKS(2,2): target = E_SA (state-averaged energy)
    // E_SA = sum_L { FACT_L * C_L * E_L }
    std::vector<double> C_L;
    compute_weights(C_L);

    double E_SA = 0.0;
    for (int L = 0; L < 4; ++L) {
        double FACT = (L >= 2) ? 2.0 : 1.0;
        E_SA += FACT * C_L[L] * E_micro[L];
    }
    return E_SA;
}

std::vector<double> REKS22Space::compute_target_gradient(const std::vector<double>& E_micro) const {
    // For REKS(2,2): delegates to existing compute_energy_gradient
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_energy_gradient(E_micro, C_L);
}

std::vector<double> REKS22Space::compute_target_hessian(const std::vector<double>& E_micro) const {
    // For REKS(2,2): delegates to existing compute_energy_hessian
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_energy_hessian(E_micro, C_L);
}

double REKS22Space::get_effective_fon(int orbital_idx) const {
    // Effective FON for Fock matrix coupling: f_i = (n_i/2)*w_PPS + 0.5*w_OSS
    double n_i = (orbital_idx == 0) ? pair_.fon_p : pair_.fon_q;
    return (n_i / 2.0) * w_pps_ + 0.5 * w_oss_;
}

REKSActiveSpace::SIResult REKS22Space::compute_SI_energies(
    const std::vector<double>& E_micro,
    double Wrs,
    int n_si_states) const {

    // SI-SA-REKS: build and diagonalize state interaction Hamiltonian
    // Couples PPS, OSS, and optionally DES states

    SIResult result;
    result.n_states = n_si_states;

    double n_r = pair_.fon_p;
    double n_s = pair_.fon_q;

    // Diagonal energies computed with pure PPS weights (w_PPS=1, w_OSS=0)
    // C_L^{PPS} = {n_r/2, n_s/2, -f/2, f/2}
    double f = f_interp(n_r * n_s);
    double C_pps[4] = {n_r / 2.0, n_s / 2.0, -f / 2.0, f / 2.0};

    // E_PPS = sum_L C_L^{PPS} * FACT_L * E_L
    result.E_PPS = C_pps[0] * E_micro[0] + C_pps[1] * E_micro[1]
                 + 2.0 * C_pps[2] * E_micro[2] + 2.0 * C_pps[3] * E_micro[3];

    // E_OSS = 2*E_L[2] - E_L[3]
    result.E_OSS = 2.0 * E_micro[2] - E_micro[3];

    // E_DES: swap n_r/n_s weights and negate open-shell terms
    result.E_DES = C_pps[1] * E_micro[0] + C_pps[0] * E_micro[1]
                 - 2.0 * C_pps[2] * E_micro[2] - 2.0 * C_pps[3] * E_micro[3];

    // Off-diagonal coupling elements
    // H_12 = Wrs * (sqrt(n_r) - sqrt(n_s)) * sqrt(2)
    result.H_12 = Wrs * (std::sqrt(n_r) - std::sqrt(n_s)) * std::sqrt(2.0);

    // H_23 = Wrs * (sqrt(n_r) + sqrt(n_s)) * sqrt(2)
    result.H_23 = Wrs * (std::sqrt(n_r) + std::sqrt(n_s)) * std::sqrt(2.0);

    // Step 3: Build and diagonalize SI Hamiltonian
    if (n_si_states == 2) {
        // 2SI-2SA: 2x2 symmetric matrix
        // H = | E_PPS   H_12  |
        //     | H_12    E_OSS |

        double H11 = result.E_PPS;
        double H22 = result.E_OSS;
        double H12 = result.H_12;

        // Analytic diagonalization of 2x2 symmetric matrix
        double trace = H11 + H22;
        double det = H11 * H22 - H12 * H12;
        double disc = std::sqrt(trace * trace / 4.0 - det);

        double E0 = trace / 2.0 - disc;  // Lower eigenvalue
        double E1 = trace / 2.0 + disc;  // Upper eigenvalue

        result.energies = {E0, E1};

        // Eigenvectors: for eigenvalue E, (H - E*I) v = 0
        // v1 = (H12, E - H11) normalized, or (E - H22, H12) normalized
        //
        // For E0: v0 = (H12, E0 - H11) / norm
        double v0_pps = H12;
        double v0_oss = E0 - H11;
        double norm0 = std::sqrt(v0_pps * v0_pps + v0_oss * v0_oss);
        if (norm0 > constants::NORM_THRESHOLD) {
            v0_pps /= norm0;
            v0_oss /= norm0;
        } else {
            // Degenerate case: E0 = H11
            v0_pps = 1.0;
            v0_oss = 0.0;
        }

        // For E1: v1 = (H12, E1 - H11) / norm
        double v1_pps = H12;
        double v1_oss = E1 - H11;
        double norm1 = std::sqrt(v1_pps * v1_pps + v1_oss * v1_oss);
        if (norm1 > constants::NORM_THRESHOLD) {
            v1_pps /= norm1;
            v1_oss /= norm1;
        } else {
            v1_pps = 0.0;
            v1_oss = 1.0;
        }

        // Store coefficients: coeffs[state * n_states + component]
        // State 0 (ground): coeffs[0] = C_PPS, coeffs[1] = C_OSS
        // State 1 (excited): coeffs[2] = C_PPS, coeffs[3] = C_OSS
        result.coeffs = {v0_pps, v0_oss, v1_pps, v1_oss};

    } else if (n_si_states == 3) {
        // 3SI-2SA: 3x3 symmetric matrix
        // H = | E_PPS   H_12    0    |
        //     | H_12    E_OSS   H_23 |
        //     |   0     H_23  E_DES  |
        //
        // Use explicit 3x3 eigenvalue solver (Cardano's formula)
        // For simplicity, we use iterative Jacobi diagonalization

        double H[3][3] = {
            {result.E_PPS, result.H_12, 0.0},
            {result.H_12, result.E_OSS, result.H_23},
            {0.0, result.H_23, result.E_DES}
        };

        // Initialize eigenvectors to identity
        double V[3][3] = {
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {0.0, 0.0, 1.0}
        };

        // Jacobi iteration for 3x3 symmetric matrix
        const int max_iter = constants::FON_MAX_ITER;
        const double tol = constants::NORM_THRESHOLD;

        for (int iter = 0; iter < max_iter; ++iter) {
            // Find largest off-diagonal element
            double max_off = 0.0;
            int p = 0, q = 1;
            for (int i = 0; i < 3; ++i) {
                for (int j = i + 1; j < 3; ++j) {
                    if (std::abs(H[i][j]) > max_off) {
                        max_off = std::abs(H[i][j]);
                        p = i;
                        q = j;
                    }
                }
            }

            if (max_off < tol) break;

            // Compute rotation angle
            double theta = (H[q][q] - H[p][p]) / (2.0 * H[p][q]);
            double t = (theta >= 0) ?
                       1.0 / (theta + std::sqrt(1.0 + theta * theta)) :
                      -1.0 / (-theta + std::sqrt(1.0 + theta * theta));
            double c = 1.0 / std::sqrt(1.0 + t * t);
            double s = t * c;

            // Apply Jacobi rotation to H
            double H_pp = H[p][p];
            double H_qq = H[q][q];
            double H_pq = H[p][q];

            H[p][p] = c * c * H_pp - 2.0 * s * c * H_pq + s * s * H_qq;
            H[q][q] = s * s * H_pp + 2.0 * s * c * H_pq + c * c * H_qq;
            H[p][q] = H[q][p] = 0.0;

            for (int k = 0; k < 3; ++k) {
                if (k != p && k != q) {
                    double H_kp = H[k][p];
                    double H_kq = H[k][q];
                    H[k][p] = H[p][k] = c * H_kp - s * H_kq;
                    H[k][q] = H[q][k] = s * H_kp + c * H_kq;
                }
            }

            // Apply rotation to eigenvectors
            for (int k = 0; k < 3; ++k) {
                double V_kp = V[k][p];
                double V_kq = V[k][q];
                V[k][p] = c * V_kp - s * V_kq;
                V[k][q] = s * V_kp + c * V_kq;
            }
        }

        // Extract eigenvalues and sort them
        std::vector<std::pair<double, int>> eig_pairs = {
            {H[0][0], 0}, {H[1][1], 1}, {H[2][2], 2}
        };
        std::sort(eig_pairs.begin(), eig_pairs.end());

        result.energies.resize(3);
        result.coeffs.resize(9);
        for (int i = 0; i < 3; ++i) {
            result.energies[i] = eig_pairs[i].first;
            int col = eig_pairs[i].second;
            for (int j = 0; j < 3; ++j) {
                result.coeffs[i * 3 + j] = V[j][col];
            }
        }
    }

    return result;
}

// ============================================================================
// REKS44Space Implementation (Placeholder)
// ============================================================================

REKS44Space::REKS44Space(double w_pps) : w_pps_(w_pps) {
    // Initialize two GVB pairs
    // Pair 0: (a, d) -> orbitals 0 and 3
    // Pair 1: (b, c) -> orbitals 1 and 2
    pairs_[0] = GVBPair(0, 3, 1.0);  // n_a = n_d = 1.0
    pairs_[1] = GVBPair(1, 2, 1.0);  // n_b = n_c = 1.0

    init_microstates();
}

void REKS44Space::init_microstates() {
    // REKS(4,4): 16 microstates (4 closed-shell L=0-3, 12 open-shell L=4-15)
    //
    // Orbital ordering: a=0, b=1, c=2, d=3
    // GVB pairs: (a,d) with n_a + n_d = 2, (b,c) with n_b + n_c = 2
    //
    // Open-shell microstates (L>=4) use FACT=2.0 symmetry factor because
    // spin partners have identical energies in restricted REKS.
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Table IV

    microstates_.resize(20);

    // --- Closed-shell microstates (L=0-3), FACT=1.0 ---

    // L=0: |aabb| - orbitals a,b doubly occupied
    microstates_[0] = Microstate({1, 1, 0, 0}, {1, 1, 0, 0});

    // L=1: |aacc| - orbitals a,c doubly occupied
    microstates_[1] = Microstate({1, 0, 1, 0}, {1, 0, 1, 0});

    // L=2: |bbdd| - orbitals b,d doubly occupied
    microstates_[2] = Microstate({0, 1, 0, 1}, {0, 1, 0, 1});

    // L=3: |ccdd| - orbitals c,d doubly occupied
    microstates_[3] = Microstate({0, 0, 1, 1}, {0, 0, 1, 1});

    // --- (a,d) pair with b doubly (L=4-5), FACT=2.0 ---

    // L=4: (a,d) singlet, b doublet - |abbd|
    microstates_[4] = Microstate({1, 1, 0, 0}, {0, 1, 0, 1});

    // L=5: (a,d) triplet, b doublet - |abd|
    microstates_[5] = Microstate({1, 1, 0, 1}, {0, 1, 0, 0});

    // --- (b,c) pair with a doubly (L=6-7), FACT=2.0 ---

    // L=6: (b,c) singlet, a doublet - |aabc|
    microstates_[6] = Microstate({1, 1, 0, 0}, {1, 0, 1, 0});

    // L=7: (b,c) triplet, a doublet - |abc|
    microstates_[7] = Microstate({1, 1, 1, 0}, {1, 0, 0, 0});

    // --- OSS1/OSS2 additional microstates (L=8-9), FACT=2.0 ---

    // L=8: (b,c) singlet, d doublet - |ddbc|
    microstates_[8] = Microstate({0, 1, 0, 1}, {0, 0, 1, 1});

    // L=9: (a,d) singlet, c doublet - |ccad|
    microstates_[9] = Microstate({1, 0, 1, 0}, {0, 0, 1, 1});

    // --- DOSS/DSPS microstates (L=10-11), FACT=2.0 ---

    // L=10: Ms=+1 state - |abcd| with three alpha, one beta
    microstates_[10] = Microstate({1, 1, 1, 0}, {0, 0, 0, 1});

    // L=11: Ms=+2 state - |abcd| all alpha
    microstates_[11] = Microstate({1, 1, 1, 1}, {0, 0, 0, 0});

    // --- (a,c) inter-pair coupling (L=12-13), FACT=2.0 ---

    // L=12: (a,c) singlet - |ddac|
    microstates_[12] = Microstate({1, 0, 0, 1}, {0, 0, 1, 1});

    // L=13: (a,c) triplet - |acd_b|
    microstates_[13] = Microstate({1, 0, 1, 1}, {0, 1, 0, 0});

    // --- (b,d) inter-pair coupling (L=14-15), FACT=2.0 ---

    // L=14: (b,d) singlet - |aabd|
    microstates_[14] = Microstate({1, 1, 0, 0}, {1, 0, 0, 1});

    // L=15: (b,d) triplet - |abd_a|
    microstates_[15] = Microstate({1, 1, 0, 1}, {1, 0, 0, 0});

    // ========================================================================
    // Delta-integral microstates (L=16-19)
    // ========================================================================
    //
    // These microstates are required for computing 3-index Delta integrals
    // used in the full off-diagonal SI Hamiltonian formulas.
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
    //
    // These microstates have ZERO weight in all configurations (PPS, OSS1-4,
    // DOSS, DSPS, DES1, DES2). They are only used post-SCF for computing
    // Delta integrals via Fock matrix differences.
    //
    // Mapping from paper notation to our indices:
    //   Paper L=21 -> Our L=16: |abb_bc_b> for Delta_ab,bd
    //   Paper L=25 -> Our L=17: |bc_acd_b> for Delta_bc,cd
    //   Paper L=29 -> Our L=18: |abc_bd_b> for Delta_ab,ac, Delta_ad,bc
    //   Paper L=33 -> Our L=19: |ab_bcd_a> for Delta_ac,bd

    // L=16 (Paper L=21): alpha=(a,b), beta=(b,c) -> |abb_bc_b>
    // Used for: Delta_ab,bd (Eq. B39)
    microstates_[16] = Microstate({1, 1, 0, 0}, {0, 1, 1, 0});

    // L=17 (Paper L=25): alpha=(b,c), beta=(c,d) -> |bc_acd_b>
    // Used for: Delta_bc,cd (Eq. B44)
    microstates_[17] = Microstate({0, 1, 1, 0}, {0, 0, 1, 1});

    // L=18 (Paper L=29): alpha=(a,b), beta=(c,d) -> |abc_bd_b>
    // Used for: Delta_ab,ac (Eq. B38), Delta_ad,bc (Eq. B43)
    microstates_[18] = Microstate({1, 1, 0, 0}, {0, 0, 1, 1});

    // L=19 (Paper L=33): alpha=(a,d), beta=(b,c) -> |ab_bcd_a>
    // Used for: Delta_ac,bd (Eq. B46)
    microstates_[19] = Microstate({1, 0, 0, 1}, {0, 1, 1, 0});
}

int REKS44Space::n_microstates() const {
    return static_cast<int>(microstates_.size());
}

void REKS44Space::compute_weights(std::vector<double>& C_L) const {
    // SA-REKS(4,4) combined weighting factors.
    //
    // E_SA = w_PPS*E_PPS + w_OSS1*E_OSS1 + w_OSS2*E_OSS2
    //
    // For equiensemble SA: w_PPS = 1/3, w_OSS1 = w_OSS2 = 1/3
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017)
    //
    // Note: 3SA energy uses microstates L=0-9 (PPS/OSS1/OSS2 states)
    // Microstates L=10-15 are for high-spin (DOSS/DSPS) and inter-pair (OSS3/OSS4)
    // states, which have zero weight in 3SA-REKS.

    const int n_micro = n_microstates();

    // Resize to total number of microstates, initialize all to zero
    C_L.assign(n_micro, 0.0);

    // Compute weights for each configuration
    std::vector<double> C_PPS(n_micro), C_OSS1(n_micro), C_OSS2(n_micro);

    compute_weights_PPS(C_PPS);
    compute_weights_OSS1(C_OSS1);
    compute_weights_OSS2(C_OSS2);

    // SA combination: C_L = w_PPS*C_PPS + w_OSS1*C_OSS1 + w_OSS2*C_OSS2
    // where w_OSS1 = w_OSS2 = (1 - w_PPS)/2
    double w_oss = (1.0 - w_pps_) / 2.0;

    for (int L = 0; L < n_micro; ++L) {
        C_L[L] = w_pps_ * C_PPS[L] + w_oss * C_OSS1[L] + w_oss * C_OSS2[L];
    }
}

void REKS44Space::compute_weights_PPS(std::vector<double>& C_L) const {
    // PPS (Perfectly Paired Singlet) weighting factors.
    // Uses current FONs (n_a, n_b) with constraints n_d = 2-n_a, n_c = 2-n_b
    //
    // Reference: Filatov 2017, Eq. 3a-3c
    //
    // Weights for 16-microstate scheme (L>=4 use FACT=2.0)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. 3a), FACT=1.0
    C_L[0] = n_a * n_b / 4.0;
    C_L[1] = n_a * n_c / 4.0;
    C_L[2] = n_b * n_d / 4.0;
    C_L[3] = n_c * n_d / 4.0;

    // (a,d) pair coupling (Eq. 3b), FACT=2.0
    C_L[4] = -f_ad / 2.0;  // Singlet coupling
    C_L[5] = +f_ad / 2.0;  // Triplet correction

    // (b,c) pair coupling (Eq. 3c), FACT=2.0
    C_L[6] = -f_bc / 2.0;  // Singlet coupling
    C_L[7] = +f_bc / 2.0;  // Triplet correction

    // PPS does not use microstates L=8-15
}

void REKS44Space::compute_weights_OSS1(std::vector<double>& C_L) const {
    // OSS1: Open-Shell Singlet with excitation in (b,c) pair
    //
    // Reference: Filatov 2017, Appendix A, Eq. A1
    //
    // OSS1 uses its OWN FONs:
    // - (a,d) pair: n'_a, n'_d (optimized separately)
    // - (b,c) pair: fixed at n'_b = n'_c = 1.0 (OSS configuration)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS1 FONs
    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;
    const double f_ad_prime = f_interp(na_prime * nd_prime);

    // Closed-shell microstates L=0-3: zero for OSS1

    // (a,d) coupling with FON-dependent f function (Eq. A1), FACT=2
    C_L[4] = -f_ad_prime / 2.0;  // Singlet coupling
    C_L[5] = +f_ad_prime / 2.0;  // Triplet correction

    // (b,c) coupling: OSS configuration (Eq. A1), FACT=2
    C_L[6] = na_prime / 4.0 + 0.5;
    C_L[7] = -0.5;

    // OSS1 additional microstate (Eq. A1), FACT=2
    C_L[8] = nd_prime / 4.0;

    // OSS1 does not use microstates L=9-15
}

void REKS44Space::compute_weights_OSS2(std::vector<double>& C_L) const {
    // OSS2: Open-Shell Singlet with excitation in (a,d) pair
    //
    // Reference: Filatov 2017, Appendix A, Eq. A2
    //
    // OSS2 uses its OWN FONs:
    // - (a,d) pair: fixed at n'_a = n'_d = 1.0 (OSS configuration)
    // - (b,c) pair: n'_b, n'_c (optimized separately)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS2 FONs
    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;
    const double f_bc_prime = f_interp(nb_prime * nc_prime);

    // Closed-shell microstates L=0-3: zero for OSS2

    // (a,d) coupling: OSS configuration (Eq. A2), FACT=2
    C_L[4] = nb_prime / 4.0 + 0.5;
    C_L[5] = -0.5;

    // (b,c) coupling with FON-dependent f function (Eq. A2), FACT=2
    C_L[6] = -f_bc_prime / 2.0;  // Singlet coupling
    C_L[7] = +f_bc_prime / 2.0;  // Triplet correction

    // OSS2 additional microstate (Eq. A2), FACT=2
    C_L[9] = nc_prime / 4.0;

    // OSS2 does not use microstates L=8, L=10-15
}

void REKS44Space::compute_weights_DOSS(std::vector<double>& C_L) const {
    // DOSS: Double Open-Shell Singlet (Configuration K=5)
    //
    // Reference: Filatov 2017, Appendix A, Eq. A5
    //
    // Both GVB pairs are in OSS configuration:
    // - (a,d) pair: n'_a = n'_d = 1.0 (fixed)
    // - (b,c) pair: n'_b = n'_c = 1.0 (fixed)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // For DOSS with all FONs = 1: f(1) = 1
    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (a,d) coupling, FACT=2
    C_L[4] = -f_ad / 4.0;  // Singlet combination
    C_L[5] = +f_ad / 4.0;  // Triplet exclusion

    // (b,c) coupling, FACT=2
    C_L[6] = -f_bc / 4.0;  // Singlet combination
    C_L[7] = +f_bc / 4.0;  // Triplet exclusion

    // Ms=+1 and Ms=+2: zero for pure singlet (L=10,11 not used)
}

void REKS44Space::compute_weights_DSPS(std::vector<double>& C_L) const {
    // DSPS: Double Single-Pair Singlet (Configuration K=6)
    //
    // Reference: Filatov 2017, Appendix A, Eq. A6
    //
    // Both GVB pairs are in DSPS configuration (opposite spin coupling):
    // - (a,d) pair: n'_a = n'_d = 1.0 (fixed)
    // - (b,c) pair: n'_b = n'_c = 1.0 (fixed)
    //
    // DSPS is a high-spin state (quintet, S=2), using Ms=0, +1, +2

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // For DSPS with all FONs = 1: f(1) = 1
    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (a,d) coupling, FACT=2 (triplet-like spin alignment, opposite to DOSS)
    C_L[4] = +f_ad / 4.0;  // Triplet combination
    C_L[5] = -f_ad / 4.0;  // Singlet exclusion

    // (b,c) coupling, FACT=2
    C_L[6] = +f_bc / 4.0;  // Triplet combination
    C_L[7] = -f_bc / 4.0;  // Singlet exclusion

    // Ms=+1 and Ms=+2: quintet Ms components, FACT=2
    C_L[10] = 0.1;  // Ms = +1
    C_L[11] = 0.1;  // Ms = +2
}

void REKS44Space::compute_weights_OSS3(std::vector<double>& C_L) const {
    // OSS3: Open-Shell Singlet with INTER-PAIR (a,c)/(b,d) pairing
    //
    // Reference: Filatov 2017, Appendix A, Eq. A3
    //
    // OSS3 uses INTER-PAIR pairing scheme:
    // - (a,c) is the OSS pair: n_a = n_c = 1.0 (fixed)
    // - (b,d) is the GVB pair: m_b + m_d = 2 (optimized)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS3 FONs: (a,c) fixed at 1, (b,d) optimized
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;
    const double f_bd = f_interp(mb * md);

    // Closed-shell: only L=2 (bb_dd_) compatible with OSS3
    C_L[2] = md / 4.0;

    // (a,c) coupling: OSS configuration, FACT=2
    C_L[12] = mb / 4.0 + 0.5;  // Singlet
    C_L[13] = -0.5;            // Triplet correction

    // (b,d) coupling: GVB pair, FACT=2
    C_L[14] = -f_bd / 2.0;  // Singlet coupling
    C_L[15] = +f_bd / 2.0;  // Triplet correction
}

void REKS44Space::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4: Open-Shell Singlet with INTER-PAIR (b,d)/(a,c) pairing
    //
    // Reference: Filatov 2017, Appendix A, Eq. A4
    //
    // OSS4 uses INTER-PAIR pairing scheme:
    // - (b,d) is the OSS pair: n_b = n_d = 1.0 (fixed)
    // - (a,c) is the GVB pair: m_a + m_c = 2 (optimized)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // OSS4 FONs: (b,d) fixed at 1, (a,c) optimized
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;
    const double f_ac = f_interp(ma * mc);

    // Closed-shell: only L=1 (aa_cc_) compatible with OSS4
    C_L[1] = mc / 4.0;

    // (a,c) coupling: GVB pair, FACT=2
    C_L[12] = -f_ac / 2.0;  // Singlet coupling
    C_L[13] = +f_ac / 2.0;  // Triplet correction

    // (b,d) coupling: OSS configuration, FACT=2
    C_L[14] = ma / 4.0 + 0.5;  // Singlet
    C_L[15] = -0.5;            // Triplet correction
}

void REKS44Space::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1: Doubly Excited Singlet type 1
    //
    // Reference: Filatov 2017, Appendix A, Eq. A7
    //
    // IMPORTANT: DES1 uses the SAME FON values as PPS (n_a, n_b, n_c, n_d)
    // but with DIFFERENT weight formulas!
    //
    // Key differences from PPS (Eq. 3a-c):
    // 1. Closed-shell weights: indices are swapped
    // 2. (b,c) coupling: opposite sign (+f_bc instead of -f_bc)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // Use PPS FONs
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. A7a) - note swapped indices vs PPS
    // L=0-3: FACT=1.0
    C_L[0] = n_a * n_c / 4.0;  // PPS has n_a * n_b
    C_L[1] = n_a * n_b / 4.0;  // PPS has n_a * n_c
    C_L[2] = n_c * n_d / 4.0;  // PPS has n_b * n_d
    C_L[3] = n_b * n_d / 4.0;  // PPS has n_c * n_d

    // (a,d) pair coupling (Eq. A7b) - same sign as PPS
    // L=4-5: FACT=2.0, so weight is halved to maintain sum
    C_L[4] = -f_ad / 2.0;  // Singlet, FACT=2.0 gives effective -f_ad
    C_L[5] = +f_ad / 2.0;  // Triplet, FACT=2.0 gives effective +f_ad

    // (b,c) pair coupling (Eq. A7c) - OPPOSITE sign from PPS!
    // L=6-7: FACT=2.0
    C_L[6] = +f_bc / 2.0;  // Singlet, FACT=2.0 gives effective +f_bc
    C_L[7] = -f_bc / 2.0;  // Triplet, FACT=2.0 gives effective -f_bc

    // L=8-15: not used for DES1
}

void REKS44Space::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2: Doubly Excited Singlet type 2
    //
    // Reference: Filatov 2017, Appendix A, Eq. A8
    //
    // IMPORTANT: DES2 uses the SAME FON values as PPS (n_a, n_b, n_c, n_d)
    // but with DIFFERENT weight formulas!
    //
    // Key differences from PPS (Eq. 3a-c):
    // 1. Closed-shell weights: different arrangement of indices
    // 2. (a,d) coupling: opposite sign (+f_ad instead of -f_ad)

    C_L.resize(n_microstates());
    std::fill(C_L.begin(), C_L.end(), 0.0);

    // Use PPS FONs
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights (Eq. A8a) - different arrangement vs PPS
    // L=0-3: FACT=1.0
    C_L[0] = n_b * n_d / 4.0;  // PPS has n_a * n_b
    C_L[1] = n_c * n_d / 4.0;  // PPS has n_a * n_c
    C_L[2] = n_a * n_b / 4.0;  // PPS has n_b * n_d
    C_L[3] = n_a * n_c / 4.0;  // PPS has n_c * n_d

    // (a,d) pair coupling (Eq. A8b) - OPPOSITE sign from PPS!
    // L=4-5: FACT=2.0
    C_L[4] = +f_ad / 2.0;  // Singlet, FACT=2.0 gives effective +f_ad
    C_L[5] = -f_ad / 2.0;  // Triplet, FACT=2.0 gives effective -f_ad

    // (b,c) pair coupling (Eq. A8c) - same sign as PPS
    // L=6-7: FACT=2.0
    C_L[6] = -f_bc / 2.0;  // Singlet, FACT=2.0 gives effective -f_bc
    C_L[7] = +f_bc / 2.0;  // Triplet, FACT=2.0 gives effective +f_bc

    // L=8-15: not used for DES2
}

double REKS44Space::compute_energy_DOSS(const std::vector<double>& E_micro) const {
    // DOSS energy: E_DOSS = sum_L FACT_L * C_DOSS_L * E_micro_L
    // No FON optimization (all fixed at 1)

    std::vector<double> C_DOSS;
    compute_weights_DOSS(C_DOSS);

    double E = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DOSS[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DSPS(const std::vector<double>& E_micro) const {
    // DSPS energy: E_DSPS = sum_L FACT_L * C_DSPS_L * E_micro_L
    // No FON optimization (all fixed at 1)

    std::vector<double> C_DSPS;
    compute_weights_DSPS(C_DSPS);

    double E = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DSPS[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_OSS3(const std::vector<double>& E_micro) const {
    // OSS3 energy: E_OSS3 = sum_L FACT_L * C_OSS3_L * E_micro_L
    // INTER-PAIR pairing: (a,c) OSS, (b,d) GVB

    std::vector<double> C_OSS3;
    compute_weights_OSS3(C_OSS3);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_OSS3.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_OSS3[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_OSS4(const std::vector<double>& E_micro) const {
    // OSS4 energy: E_OSS4 = sum_L FACT_L * C_OSS4_L * E_micro_L
    // INTER-PAIR pairing: (b,d) OSS, (a,c) GVB

    std::vector<double> C_OSS4;
    compute_weights_OSS4(C_OSS4);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_OSS4.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_OSS4[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DES1(const std::vector<double>& E_micro) const {
    // DES1 energy: E_DES1 = sum_L FACT_L * C_DES1_L * E_micro_L
    // Doubly excited singlet with standard (a,d)/(b,c) pairing
    // Uses same FONs as PPS with modified weight formulas (Eq. A7)

    std::vector<double> C_DES1;
    compute_weights_DES1(C_DES1);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_DES1.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DES1[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_energy_DES2(const std::vector<double>& E_micro) const {
    // DES2 energy: E_DES2 = sum_L FACT_L * C_DES2_L * E_micro_L
    // Doubly excited singlet with standard (a,d)/(b,c) pairing
    // Uses same FONs as PPS with modified weight formulas (Eq. A8)

    std::vector<double> C_DES2;
    compute_weights_DES2(C_DES2);

    double E = 0.0;
    const int n_micro = static_cast<int>(C_DES2.size());
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E += FACT * C_DES2[L] * E_micro[L];
        }
    }
    return E;
}

double REKS44Space::compute_gradient_OSS3(const std::vector<double>& E_micro) const {
    // Gradient of OSS3 energy w.r.t. m_b
    // dE_OSS3/dm_b = sum_L FACT_L * (dC_OSS3_L/dm_b) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC[L] * E_micro[L];
        }
    }
    return grad;
}

double REKS44Space::compute_gradient_OSS4(const std::vector<double>& E_micro) const {
    // Gradient of OSS4 energy w.r.t. m_a
    // dE_OSS4/dm_a = sum_L FACT_L * (dC_OSS4_L/dm_a) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC[L] * E_micro[L];
        }
    }
    return grad;
}

double REKS44Space::compute_hessian_OSS3(const std::vector<double>& E_micro) const {
    // Hessian of OSS3 energy w.r.t. m_b
    // d2E_OSS3/d(m_b)^2 = sum_L FACT_L * (d2C_OSS3_L/d(m_b)^2) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);

    double hess = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            hess += FACT * d2C[L] * E_micro[L];
        }
    }
    return hess;
}

double REKS44Space::compute_hessian_OSS4(const std::vector<double>& E_micro) const {
    // Hessian of OSS4 energy w.r.t. m_a
    // d2E_OSS4/d(m_a)^2 = sum_L FACT_L * (d2C_OSS4_L/d(m_a)^2) * E_micro_L

    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);

    double hess = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            hess += FACT * d2C[L] * E_micro[L];
        }
    }
    return hess;
}

double REKS44Space::optimize_oss3_fon(const std::vector<double>& E_micro) {
    // Optimize OSS3 FON (m_b) to minimize E_OSS3 at fixed orbitals
    // Uses Newton-Raphson with bounds: 1.0 <= m_b <= 2.0
    //
    // According to Filatov 2017, this optimization should be done POST-SCF
    // using the converged 3SA-REKS(4,4) orbitals.

    const int max_iter = 50;
    const double conv_thresh = 1e-10;
    const double min_fon = 1.0;
    const double max_fon = 2.0;

    double mb = oss3_fon_b_;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Compute gradient and hessian at current FON
        double grad = compute_gradient_OSS3(E_micro);
        double hess = compute_hessian_OSS3(E_micro);

        // Check convergence
        if (std::abs(grad) < conv_thresh) {
            break;
        }

        // Newton-Raphson step with damping
        double step = 0.0;
        if (std::abs(hess) > 1e-12) {
            step = -grad / hess;
        } else {
            // Fallback to steepest descent with small step
            step = -0.1 * grad;
        }

        // Limit step size
        const double max_step = 0.5;
        if (std::abs(step) > max_step) {
            step = (step > 0) ? max_step : -max_step;
        }

        // Apply step with bounds enforcement
        double mb_new = mb + step;
        mb_new = std::max(min_fon, std::min(max_fon, mb_new));

        // Update FON
        set_oss3_fon_b(mb_new);
        mb = mb_new;
    }

    return mb;
}

double REKS44Space::optimize_oss4_fon(const std::vector<double>& E_micro) {
    // Optimize OSS4 FON (m_a) to minimize E_OSS4 at fixed orbitals
    // Uses Newton-Raphson with bounds: 1.0 <= m_a <= 2.0
    //
    // According to Filatov 2017, this optimization should be done POST-SCF
    // using the converged 3SA-REKS(4,4) orbitals.

    const int max_iter = 50;
    const double conv_thresh = 1e-10;
    const double min_fon = 1.0;
    const double max_fon = 2.0;

    double ma = oss4_fon_a_;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Compute gradient and hessian at current FON
        double grad = compute_gradient_OSS4(E_micro);
        double hess = compute_hessian_OSS4(E_micro);

        // Check convergence
        if (std::abs(grad) < conv_thresh) {
            break;
        }

        // Newton-Raphson step with damping
        double step = 0.0;
        if (std::abs(hess) > 1e-12) {
            step = -grad / hess;
        } else {
            // Fallback to steepest descent with small step
            step = -0.1 * grad;
        }

        // Limit step size
        const double max_step = 0.5;
        if (std::abs(step) > max_step) {
            step = (step > 0) ? max_step : -max_step;
        }

        // Apply step with bounds enforcement
        double ma_new = ma + step;
        ma_new = std::max(min_fon, std::min(max_fon, ma_new));

        // Update FON
        set_oss4_fon_a(ma_new);
        ma = ma_new;
    }

    return ma;
}

void REKS44Space::compute_weight_derivs_OSS3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS3 weight derivatives w.r.t. m_b
    // (a,c) OSS pair (fixed), (b,d) GVB pair (optimized)

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    // OSS3 FONs
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;

    // x = m_b * m_d, dx/dm_b = m_d - m_b (since m_d = 2 - m_b)
    const double x = mb * md;
    const double dx_dmb = md - mb;          // = (2 - m_b) - m_b = 2 - 2*m_b
    const double d2x_dmb2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dmb = df_dx * dx_dmb;
    const double d2f_dmb2 = d2f_dx2 * dx_dmb * dx_dmb + df_dx * d2x_dmb2;

    // (a,c) coupling microstates L=12: C_L = mb/4 + 0.5 (singlet), FACT=2.0
    // dC/dm_b = 1/4
    dC_dfon[12] = 0.25;
    d2C_dfon2[12] = 0.0;
    // L=13: -0.5 (triplet, constant)
    dC_dfon[13] = 0.0;
    d2C_dfon2[13] = 0.0;

    // (b,d) coupling microstates L=14,15: C_L = +/-f(mb*md)/2, FACT=2.0
    // dC/dm_b = +/-(df/dm_b)/2
    dC_dfon[14] = -df_dmb / 2.0;  // Singlet
    dC_dfon[15] = +df_dmb / 2.0;  // Triplet
    d2C_dfon2[14] = -d2f_dmb2 / 2.0;
    d2C_dfon2[15] = +d2f_dmb2 / 2.0;

    // Closed-shell L=2: C_2 = m_d/4 = (2-m_b)/4
    // dC_2/dm_b = -1/4
    dC_dfon[2] = -0.25;
    d2C_dfon2[2] = 0.0;
}

void REKS44Space::compute_weight_derivs_OSS4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m_a
    // (b,d) OSS pair (fixed), (a,c) GVB pair (optimized)

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    // OSS4 FONs
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;

    // x = m_a * m_c, dx/dm_a = m_c - m_a (since m_c = 2 - m_a)
    const double x = ma * mc;
    const double dx_dma = mc - ma;          // = (2 - m_a) - m_a = 2 - 2*m_a
    const double d2x_dma2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dma = df_dx * dx_dma;
    const double d2f_dma2 = d2f_dx2 * dx_dma * dx_dma + df_dx * d2x_dma2;

    // (a,c) coupling microstates L=12,13: C_L = +/-f(ma*mc)/2, FACT=2.0
    // dC/dm_a = +/-(df/dm_a)/2
    dC_dfon[12] = -df_dma / 2.0;  // Singlet
    dC_dfon[13] = +df_dma / 2.0;  // Triplet
    d2C_dfon2[12] = -d2f_dma2 / 2.0;
    d2C_dfon2[13] = +d2f_dma2 / 2.0;

    // (b,d) coupling microstates L=14: C_L = ma/4 + 0.5 (singlet), FACT=2.0
    // dC/dm_a = 1/4
    dC_dfon[14] = 0.25;
    d2C_dfon2[14] = 0.0;
    // L=15: -0.5 (triplet, constant)
    dC_dfon[15] = 0.0;
    d2C_dfon2[15] = 0.0;

    // Closed-shell L=1: C_1 = m_c/4 = (2-m_a)/4
    // dC_1/dm_a = -1/4
    dC_dfon[1] = -0.25;
    d2C_dfon2[1] = 0.0;
}

void REKS44Space::compute_weight_derivs(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // SA-REKS(4,4) combined weight derivatives.
    // dC/dn = w_PPS*dC_PPS/dn + w_OSS1*dC_OSS1/dn + w_OSS2*dC_OSS2/dn

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);

    // Compute derivatives for each configuration
    std::vector<double> dC_PPS(n_micro), d2C_PPS(n_micro);
    std::vector<double> dC_OSS1(n_micro), d2C_OSS1(n_micro);
    std::vector<double> dC_OSS2(n_micro), d2C_OSS2(n_micro);

    compute_weight_derivs_PPS(dC_PPS, d2C_PPS, pair_idx);
    compute_weight_derivs_OSS1(dC_OSS1, d2C_OSS1, pair_idx);
    compute_weight_derivs_OSS2(dC_OSS2, d2C_OSS2, pair_idx);

    // SA combination
    double w_oss = (1.0 - w_pps_) / 2.0;

    for (int L = 0; L < n_micro; ++L) {
        dC_dfon[L] = w_pps_ * dC_PPS[L] + w_oss * dC_OSS1[L] + w_oss * dC_OSS2[L];
        d2C_dfon2[L] = w_pps_ * d2C_PPS[L] + w_oss * d2C_OSS1[L] + w_oss * d2C_OSS2[L];
    }
}

void REKS44Space::compute_weight_derivs_PPS(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // PPS weight derivatives

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double x_ad = n_a * n_d;
    const double x_bc = n_b * n_c;

    const double df_ad_dx = df_interp(x_ad);
    const double d2f_ad_dx2 = d2f_interp(x_ad);
    const double df_bc_dx = df_interp(x_bc);
    const double d2f_bc_dx2 = d2f_interp(x_bc);

    if (pair_idx == 0) {
        // Derivatives w.r.t. n_a
        const double dx_ad_dna = n_d - n_a;
        const double d2x_ad_dna2 = -2.0;
        const double df_ad_dna = df_ad_dx * dx_ad_dna;
        const double d2f_ad_dna2 = d2f_ad_dx2 * dx_ad_dna * dx_ad_dna + df_ad_dx * d2x_ad_dna2;

        // Closed-shell
        dC_dfon[0] = n_b / 4.0;      d2C_dfon2[0] = 0.0;
        dC_dfon[1] = n_c / 4.0;      d2C_dfon2[1] = 0.0;
        dC_dfon[2] = -n_b / 4.0;     d2C_dfon2[2] = 0.0;
        dC_dfon[3] = -n_c / 4.0;     d2C_dfon2[3] = 0.0;

        // (a,d) coupling - NEW indices L=4,5 (was L=4-7)
        dC_dfon[4] = -df_ad_dna / 2.0;   // Singlet
        dC_dfon[5] = +df_ad_dna / 2.0;   // Triplet
        d2C_dfon2[4] = -d2f_ad_dna2 / 2.0;
        d2C_dfon2[5] = +d2f_ad_dna2 / 2.0;

        // L=6-15: no dependence on n_a for PPS

    } else if (pair_idx == 1) {
        // Derivatives w.r.t. n_b
        const double dx_bc_dnb = n_c - n_b;
        const double d2x_bc_dnb2 = -2.0;
        const double df_bc_dnb = df_bc_dx * dx_bc_dnb;
        const double d2f_bc_dnb2 = d2f_bc_dx2 * dx_bc_dnb * dx_bc_dnb + df_bc_dx * d2x_bc_dnb2;

        // Closed-shell
        dC_dfon[0] = n_a / 4.0;      d2C_dfon2[0] = 0.0;
        dC_dfon[1] = -n_a / 4.0;     d2C_dfon2[1] = 0.0;
        dC_dfon[2] = n_d / 4.0;      d2C_dfon2[2] = 0.0;
        dC_dfon[3] = -n_d / 4.0;     d2C_dfon2[3] = 0.0;

        // (b,c) coupling - NEW indices L=6,7 (was L=8-11)
        dC_dfon[6] = -df_bc_dnb / 2.0;   // Singlet
        dC_dfon[7] = +df_bc_dnb / 2.0;   // Triplet
        d2C_dfon2[6] = -d2f_bc_dnb2 / 2.0;
        d2C_dfon2[7] = +d2f_bc_dnb2 / 2.0;

        // L=4-5, L=8-15: no dependence on n_b for PPS
    }
    // else: all zeros (already initialized)
}

void REKS44Space::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS1 uses its OWN FONs (n'_a, n'_d) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS1 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);
}

void REKS44Space::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS2 uses its OWN FONs (n'_b, n'_c) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS2 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);
}

int REKS44Space::get_alpha_base_idx(int L) const {
    // Convert alpha occupation pattern to bitmask index
    // For REKS(4,4): 4 active orbitals, pattern = sum(alpha[i] << i)
    const auto& micro = microstates_[L];
    int pattern = 0;
    for (int i = 0; i < 4; ++i) {
        pattern += micro.alpha[i] << i;
    }
    return pattern;
}

int REKS44Space::get_beta_base_idx(int L) const {
    const auto& micro = microstates_[L];
    int pattern = 0;
    for (int i = 0; i < 4; ++i) {
        pattern += micro.beta[i] << i;
    }
    return pattern;
}

double REKS44Space::get_symmetry_factor(int L) const {
    // Symmetry factors: 1.0 for closed-shell (L<4), 2.0 for open-shell (L>=4)
    //
    // Open-shell microstates have spin partners with identical energies,
    // so FACT=2.0 accounts for both partners using one representative.
    //
    // The C_L weights are adjusted so that sum_L(FACT_L * C_L) = 1.0

    return (L < 4) ? 1.0 : 2.0;
}

std::vector<double> REKS44Space::compute_energy_gradient(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // Compute gradient of SA energy w.r.t. FON variables.
    //
    // E_SA = sum_L FACT_L * C_L * E_L
    // dE_SA/dn_a = sum_L FACT_L * dC_L/dn_a * E_L
    // dE_SA/dn_b = sum_L FACT_L * dC_L/dn_b * E_L
    //
    // FACT_L accounts for spin symmetry:
    //   L=0-3 (closed-shell): FACT=1.0
    //   L=4-15 (open-shell): FACT=2.0

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

    double grad_na = 0.0;
    double grad_nb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad_na += FACT * dC_dna[L] * E_micro[L];
            grad_nb += FACT * dC_dnb[L] * E_micro[L];
        }
    }

    return {grad_na, grad_nb};
}

std::vector<double> REKS44Space::compute_energy_hessian(
    const std::vector<double>& E_micro,
    const std::vector<double>& C_L) const {

    // Compute 2x2 Hessian of SA energy w.r.t. FON variables.
    //
    // d2E_SA/dn_a^2 = sum_L FACT_L * d2C_L/dn_a^2 * E_L
    // d2E_SA/dn_b^2 = sum_L FACT_L * d2C_L/dn_b^2 * E_L
    // d2E_SA/(dn_a dn_b) = sum_L FACT_L * d2C_L/(dn_a dn_b) * E_L
    //
    // Mixed derivative d2C_L/(dn_a dn_b):
    //   C_0 = n_a*n_b/4 -> d2C_0/(dn_a dn_b) = 1/4
    //   C_1 = n_a*(2-n_b)/4 -> d2C_1/(dn_a dn_b) = -1/4
    //   C_2 = n_b*(2-n_a)/4 -> d2C_2/(dn_a dn_b) = -1/4
    //   C_3 = (2-n_b)*(2-n_a)/4 -> d2C_3/(dn_a dn_b) = 1/4
    //   C_4-15 (coupling) -> d2C/(dn_a dn_b) = 0 (separate pairs)

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

    // Diagonal Hessian elements
    double H_aa = 0.0;
    double H_bb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H_aa += FACT * d2C_dna2[L] * E_micro[L];
            H_bb += FACT * d2C_dnb2[L] * E_micro[L];
        }
    }

    // Mixed derivative d2E/(dn_a dn_b)
    // Only PPS closed-shell weights (L=0-3) contribute
    // OSS1/OSS2 weights don't depend on PPS FONs
    double H_ab = 0.0;

    // d2C_0/(dn_a dn_b) = w_PPS * 1/4 for C_0 = n_a*n_b/4
    H_ab += 1.0 * (w_pps_ / 4.0) * E_micro[0];

    // d2C_1/(dn_a dn_b) = w_PPS * -1/4 for C_1 = n_a*(2-n_b)/4
    H_ab += 1.0 * (-w_pps_ / 4.0) * E_micro[1];

    // d2C_2/(dn_a dn_b) = w_PPS * -1/4 for C_2 = n_b*(2-n_a)/4
    H_ab += 1.0 * (-w_pps_ / 4.0) * E_micro[2];

    // d2C_3/(dn_a dn_b) = w_PPS * 1/4 for C_3 = (2-n_b)*(2-n_a)/4
    H_ab += 1.0 * (w_pps_ / 4.0) * E_micro[3];

    // Return as flattened 2x2 matrix: [H_aa, H_ab, H_ba, H_bb]
    // Note: H_ab = H_ba for symmetric Hessian
    return {H_aa, H_ab, H_ab, H_bb};
}

double REKS44Space::get_effective_fon(int orbital_idx) const {
    // Effective FON for Fock coupling
    // For REKS(4,4): orbitals ordered as (a, b, c, d) = (0, 1, 2, 3)
    // Pair 0: (a, d), Pair 1: (b, c)
    //
    // f_i = (n_i/2)*w_PPS + 0.5*w_OSS
    // where w_OSS = (1 - w_PPS) / 2 for REKS(4,4)

    double n_i = 0.0;
    switch (orbital_idx) {
        case 0: n_i = pairs_[0].fon_p; break;  // n_a
        case 1: n_i = pairs_[1].fon_p; break;  // n_b
        case 2: n_i = pairs_[1].fon_q; break;  // n_c
        case 3: n_i = pairs_[0].fon_q; break;  // n_d
        default: n_i = 0.0;
    }

    double w_oss = (1.0 - w_pps_) / 2.0;
    return (n_i / 2.0) * w_pps_ + 0.5 * w_oss;
}

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies(
    const std::vector<double>& E_micro,
    double Wrs,
    int n_si_states) const {

    // Legacy interface for REKS(2,2) compatibility.
    // REKS(4,4) uses compute_SI_energies_44() with separate W_ad and W_bc couplings.
    // Returns empty result; actual SI computation requires pair-specific Lagrangians.

    SIResult result;
    result.n_states = n_si_states;
    result.E_PPS = 0.0;
    result.E_OSS = 0.0;
    result.E_DES = 0.0;
    result.H_12 = 0.0;
    result.H_23 = 0.0;
    result.energies.resize(n_si_states, 0.0);
    result.coeffs.resize(n_si_states * n_si_states, 0.0);

    return result;
}

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies_44(
    const std::vector<double>& E_micro,
    double W_ad,
    double W_bc,
    int n_si_states) const {

    // ========================================================================
    // 3SI-3SA-REKS(4,4) State Interaction Hamiltonian
    // ========================================================================
    //
    // From Filatov 2017, Appendix B:
    //
    // The SI Hamiltonian for 3SA-REKS(4,4) is a 3x3 matrix:
    //
    //      | E_PPS    H_01     H_02  |
    //  H = | H_01    E_OSS1     0    |
    //      | H_02      0      E_OSS2 |
    //
    // Off-diagonal elements (Eq. B5, B6):
    //   H_01 (PPS-OSS1) = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    //   H_02 (PPS-OSS2) = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    //   H_12 (OSS1-OSS2) = 0 for 3SA (non-zero for full 9SI)
    //
    // where n_a, n_b, n_c, n_d are the PPS FONs
    // ========================================================================

    SIResult result;
    result.n_states = n_si_states;

    // Get PPS FONs
    double n_a = pairs_[0].fon_p;  // (a,d) pair
    double n_d = pairs_[0].fon_q;
    double n_b = pairs_[1].fon_p;  // (b,c) pair
    double n_c = pairs_[1].fon_q;

    // Compute diagonal energies
    double E_PPS = compute_energy_PPS(E_micro);
    double E_OSS1 = compute_energy_OSS1(E_micro);
    double E_OSS2 = compute_energy_OSS2(E_micro);

    // Compute off-diagonal coupling elements
    // Filatov 2017 Eq. B5: H_01 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // Filatov 2017 Eq. B6: H_02 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    double H_01 = 0.5 * (std::sqrt(n_a * oss1_fon_a_) + std::sqrt(n_d * oss1_fon_d_))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    double H_02 = 0.5 * (std::sqrt(n_b * oss2_fon_b_) + std::sqrt(n_c * oss2_fon_c_))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    double H_12 = 0.0;  // Zero for 3SI-3SA

    // Store Hamiltonian elements in result
    result.E_PPS = E_PPS;
    result.E_OSS = E_OSS1;  // E_OSS maps to OSS1 for REKS(4,4)
    result.E_DES = E_OSS2;  // E_DES maps to OSS2 for REKS(4,4)
    result.H_12 = H_01;
    result.H_23 = H_02;

    // ========================================================================
    // Diagonalize 3x3 SI Hamiltonian
    // ========================================================================
    //
    // For a 3x3 symmetric matrix with H_12 = 0:
    //      | a   b   c |
    //  H = | b   d   0 |
    //      | c   0   e |
    //
    // Use Jacobi rotations or direct eigenvalue computation
    // ========================================================================

    // Build Hamiltonian matrix (row-major)
    double H[9] = {
        E_PPS,  H_01,   H_02,   // row 0
        H_01,   E_OSS1, H_12,   // row 1
        H_02,   H_12,   E_OSS2  // row 2
    };

    // Use Jacobi eigenvalue algorithm for 3x3 symmetric matrix
    double eigenvalues[3];
    double eigenvectors[9];

    // Initialize eigenvectors to identity
    for (int i = 0; i < 9; ++i) eigenvectors[i] = 0.0;
    eigenvectors[0] = eigenvectors[4] = eigenvectors[8] = 1.0;

    // Copy H to working array
    double A[9];
    for (int i = 0; i < 9; ++i) A[i] = H[i];

    // Jacobi rotation algorithm (for 3x3, a few iterations suffice)
    const int max_iter = 50;
    const double tol = 1e-14;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Find largest off-diagonal element
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < 3; ++i) {
            for (int j = i + 1; j < 3; ++j) {
                double aij = std::abs(A[i * 3 + j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }

        // Check convergence
        if (max_off < tol) break;

        // Compute Jacobi rotation
        double app = A[p * 3 + p];
        double aqq = A[q * 3 + q];
        double apq = A[p * 3 + q];

        double theta = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(theta);
        double s = std::sin(theta);

        // Apply rotation to A: A' = G^T * A * G
        // Update diagonal elements
        A[p * 3 + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q * 3 + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p * 3 + q] = A[q * 3 + p] = 0.0;  // zeroed by construction

        // Update off-diagonal elements in rows p, q
        for (int k = 0; k < 3; ++k) {
            if (k != p && k != q) {
                double akp = A[k * 3 + p];
                double akq = A[k * 3 + q];
                A[k * 3 + p] = A[p * 3 + k] = c * akp - s * akq;
                A[k * 3 + q] = A[q * 3 + k] = s * akp + c * akq;
            }
        }

        // Update eigenvector matrix
        for (int k = 0; k < 3; ++k) {
            double vkp = eigenvectors[k * 3 + p];
            double vkq = eigenvectors[k * 3 + q];
            eigenvectors[k * 3 + p] = c * vkp - s * vkq;
            eigenvectors[k * 3 + q] = s * vkp + c * vkq;
        }
    }

    // Extract eigenvalues
    for (int i = 0; i < 3; ++i) {
        eigenvalues[i] = A[i * 3 + i];
    }

    // Sort eigenvalues in ascending order (S0 < S1 < S2)
    for (int i = 0; i < 2; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            if (eigenvalues[j] < eigenvalues[i]) {
                std::swap(eigenvalues[i], eigenvalues[j]);
                // Swap eigenvector columns
                for (int k = 0; k < 3; ++k) {
                    std::swap(eigenvectors[k * 3 + i], eigenvectors[k * 3 + j]);
                }
            }
        }
    }

    // Store results
    result.energies.resize(n_si_states);
    result.coeffs.resize(n_si_states * n_si_states);

    for (int i = 0; i < n_si_states; ++i) {
        result.energies[i] = eigenvalues[i];
        for (int j = 0; j < n_si_states; ++j) {
            result.coeffs[i * n_si_states + j] = eigenvectors[j * 3 + i];
        }
    }

    return result;
}

// ============================================================================
// Separate Configuration Energy/Gradient/Hessian Functions
// For 3SA-REKS: each configuration optimizes its own FONs independently
// ============================================================================

double REKS44Space::compute_energy_PPS(const std::vector<double>& E_micro) const {
    // E_PPS = sum_L FACT_L * C_PPS_L * E_micro_L
    std::vector<double> C_PPS;
    compute_weights_PPS(C_PPS);

    double E_PPS = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_PPS += FACT * C_PPS[L] * E_micro[L];
        }
    }
    return E_PPS;
}

double REKS44Space::compute_energy_OSS1(const std::vector<double>& E_micro) const {
    // E_OSS1 = sum_L FACT_L * C_OSS1_L * E_micro_L
    std::vector<double> C_OSS1;
    compute_weights_OSS1(C_OSS1);

    double E_OSS1 = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_OSS1 += FACT * C_OSS1[L] * E_micro[L];
        }
    }
    return E_OSS1;
}

double REKS44Space::compute_energy_OSS2(const std::vector<double>& E_micro) const {
    // E_OSS2 = sum_L FACT_L * C_OSS2_L * E_micro_L
    std::vector<double> C_OSS2;
    compute_weights_OSS2(C_OSS2);

    double E_OSS2 = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            E_OSS2 += FACT * C_OSS2[L] * E_micro[L];
        }
    }
    return E_OSS2;
}

std::vector<double> REKS44Space::compute_gradient_PPS(const std::vector<double>& E_micro) const {
    // Gradient of E_PPS w.r.t. (n_a, n_b)
    // dE_PPS/dn_a = sum_L FACT_L * dC_PPS_L/dn_a * E_micro_L
    // dE_PPS/dn_b = sum_L FACT_L * dC_PPS_L/dn_b * E_micro_L

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);  // w.r.t. n_a
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);  // w.r.t. n_b

    double grad_na = 0.0;
    double grad_nb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad_na += FACT * dC_dna[L] * E_micro[L];
            grad_nb += FACT * dC_dnb[L] * E_micro[L];
        }
    }

    return {grad_na, grad_nb};
}

double REKS44Space::compute_gradient_OSS1(const std::vector<double>& E_micro) const {
    // Gradient of E_OSS1 w.r.t. n'_a
    // dE_OSS1/dn'_a = sum_L FACT_L * dC_OSS1_L/dn'_a * E_micro_L

    std::vector<double> dC_dna_prime(n_microstates()), d2C_dna_prime2(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC_dna_prime, d2C_dna_prime2);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC_dna_prime[L] * E_micro[L];
        }
    }

    return grad;
}

double REKS44Space::compute_gradient_OSS2(const std::vector<double>& E_micro) const {
    // Gradient of E_OSS2 w.r.t. n'_b
    // dE_OSS2/dn'_b = sum_L FACT_L * dC_OSS2_L/dn'_b * E_micro_L

    std::vector<double> dC_dnb_prime(n_microstates()), d2C_dnb_prime2(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC_dnb_prime, d2C_dnb_prime2);

    double grad = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            grad += FACT * dC_dnb_prime[L] * E_micro[L];
        }
    }

    return grad;
}

std::vector<double> REKS44Space::compute_hessian_PPS(const std::vector<double>& E_micro) const {
    // 2x2 Hessian of E_PPS w.r.t. (n_a, n_b)

    std::vector<double> dC_dna(n_microstates()), d2C_dna2(n_microstates());
    std::vector<double> dC_dnb(n_microstates()), d2C_dnb2(n_microstates());

    compute_weight_derivs_PPS(dC_dna, d2C_dna2, 0);
    compute_weight_derivs_PPS(dC_dnb, d2C_dnb2, 1);

    double H_aa = 0.0;
    double H_bb = 0.0;
    const int n_micro = n_microstates();

    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H_aa += FACT * d2C_dna2[L] * E_micro[L];
            H_bb += FACT * d2C_dnb2[L] * E_micro[L];
        }
    }

    // Mixed derivative d2C_PPS/(dn_a dn_b)
    // Only closed-shell weights (L=0-3) contribute
    double H_ab = 0.0;
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[0];   // d2C_0/(dn_a dn_b) = 1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[1];  // d2C_1/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (-1.0 / 4.0) * E_micro[2];  // d2C_2/(dn_a dn_b) = -1/4
    H_ab += 1.0 * (1.0 / 4.0) * E_micro[3];   // d2C_3/(dn_a dn_b) = 1/4

    return {H_aa, H_ab, H_ab, H_bb};
}

double REKS44Space::compute_hessian_OSS1(const std::vector<double>& E_micro) const {
    // Hessian d2E_OSS1/d(n'_a)^2

    std::vector<double> dC_dna_prime(n_microstates()), d2C_dna_prime2(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC_dna_prime, d2C_dna_prime2);

    double H = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H += FACT * d2C_dna_prime2[L] * E_micro[L];
        }
    }

    return H;
}

double REKS44Space::compute_hessian_OSS2(const std::vector<double>& E_micro) const {
    // Hessian d2E_OSS2/d(n'_b)^2

    std::vector<double> dC_dnb_prime(n_microstates()), d2C_dnb_prime2(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC_dnb_prime, d2C_dnb_prime2);

    double H = 0.0;
    const int n_micro = n_microstates();
    for (int L = 0; L < n_micro; ++L) {
        if (L < static_cast<int>(E_micro.size())) {
            double FACT = get_symmetry_factor(L);
            H += FACT * d2C_dnb_prime2[L] * E_micro[L];
        }
    }

    return H;
}

// ============================================================================
// REKS44Space: Unified Target Function Interface
// ============================================================================

double REKS44Space::compute_target_energy(const std::vector<double>& E_micro) const {
    // For REKS(4,4): target = E_PPS (perfectly paired singlet energy)
    return compute_energy_PPS(E_micro);
}

std::vector<double> REKS44Space::compute_target_gradient(const std::vector<double>& E_micro) const {
    // For REKS(4,4): gradient of E_PPS w.r.t. (n_a, n_b)
    return compute_gradient_PPS(E_micro);
}

std::vector<double> REKS44Space::compute_target_hessian(const std::vector<double>& E_micro) const {
    // For REKS(4,4): Hessian of E_PPS w.r.t. (n_a, n_b)
    return compute_hessian_PPS(E_micro);
}

void REKS44Space::post_fon_optimization(const std::vector<double>& E_micro) {
    // For REKS(4,4): optimize auxiliary FONs for OSS1 and OSS2 configurations
    // This is called after the main FON optimization (n_a, n_b) converges.
    // OSS1: optimize n'_a for the (a,d) pair
    // OSS2: optimize n'_b for the (b,c) pair

    // OSS1 optimization via Newton-Raphson
    const int max_iter = 20;
    const double tol = 1e-8;
    const double damping = 0.5;

    // Optimize OSS1 FON (n'_a)
    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS1(E_micro);
        double hess = compute_hessian_OSS1(E_micro);

        // Check convergence
        if (std::abs(grad) < tol) break;

        // Newton step with damping
        double step = (std::abs(hess) > 1e-10) ? -grad / hess : -std::copysign(0.1, grad);
        step *= damping;

        // Apply step with bounds [1.0, 2.0]
        double new_fon = std::clamp(oss1_fon_a_ + step, 1.0, 2.0);
        set_oss1_fon_a(new_fon);
    }

    // Optimize OSS2 FON (n'_b)
    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = compute_gradient_OSS2(E_micro);
        double hess = compute_hessian_OSS2(E_micro);

        // Check convergence
        if (std::abs(grad) < tol) break;

        // Newton step with damping
        double step = (std::abs(hess) > 1e-10) ? -grad / hess : -std::copysign(0.1, grad);
        step *= damping;

        // Apply step with bounds [1.0, 2.0]
        double new_fon = std::clamp(oss2_fon_b_ + step, 1.0, 2.0);
        set_oss2_fon_b(new_fon);
    }
}

void REKS44Space::compute_weight_derivs_OSS1_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // Derivatives of OSS1 weights w.r.t. n'_a (oss1_fon_a_)
    //
    // From Eq. A1, OSS1 weights that depend on n'_a:
    // - L=4,5: (a,d) coupling weights using f(n'_a * n'_d)
    // - L=6: (b,c) singlet, depend on n'_a / 4 + 0.5
    // - L=7: (b,c) triplet, constant -0.5
    // - L=8: OSS1 d-doubly, depend on n'_d / 4 = (2 - n'_a) / 4

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;  // = 2 - na_prime
    const double x = na_prime * nd_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    // dx/dn'_a = n'_d - n'_a = (2 - na_prime) - na_prime = 2 - 2*na_prime
    const double dx_dna = nd_prime - na_prime;
    // d2x/d(n'_a)^2 = -2
    const double d2x_dna2 = -2.0;

    // df/dn'_a = df/dx * dx/dn'_a
    const double df_dna = df_dx * dx_dna;
    // d2f/d(n'_a)^2 = d2f/dx^2 * (dx/dn'_a)^2 + df/dx * d2x/d(n'_a)^2
    const double d2f_dna2 = d2f_dx2 * dx_dna * dx_dna + df_dx * d2x_dna2;

    // Closed-shell microstates (L=0-3): zero for OSS1
    dC_dfon[0] = dC_dfon[1] = dC_dfon[2] = dC_dfon[3] = 0.0;
    d2C_dfon2[0] = d2C_dfon2[1] = d2C_dfon2[2] = d2C_dfon2[3] = 0.0;

    // (a,d) coupling microstates (L=4,5), FACT=2.0
    // C_L[4] = -f(n'_a * n'_d) / 2 (singlet)
    dC_dfon[4] = -df_dna / 2.0;
    d2C_dfon2[4] = -d2f_dna2 / 2.0;

    // C_L[5] = +f(n'_a * n'_d) / 2 (triplet)
    dC_dfon[5] = +df_dna / 2.0;
    d2C_dfon2[5] = +d2f_dna2 / 2.0;

    // (b,c) coupling microstates (L=6,7), FACT=2.0
    // C_L[6] = n'_a / 4 + 0.5 (singlet)
    dC_dfon[6] = 0.25;
    d2C_dfon2[6] = 0.0;

    // C_L[7] = -0.5 (triplet, constant)
    dC_dfon[7] = 0.0;
    d2C_dfon2[7] = 0.0;

    // OSS1 additional microstate (L=8), FACT=2.0
    // C_L[8] = n'_d / 4 = (2 - n'_a) / 4
    // dC/dn'_a = -1/4
    dC_dfon[8] = -0.25;
    d2C_dfon2[8] = 0.0;

    // OSS2 microstate (L=9): zero for OSS1
    dC_dfon[9] = 0.0;
    d2C_dfon2[9] = 0.0;

    // L=10-15: zero for OSS1
}

void REKS44Space::compute_weight_derivs_OSS2_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // Derivatives of OSS2 weights w.r.t. n'_b (oss2_fon_b_)
    //
    // From Eq. A2, OSS2 weights that depend on n'_b:
    // - L=4: (a,d) singlet, depend on n'_b / 4 + 0.5
    // - L=5: (a,d) triplet, constant -0.5
    // - L=6,7: (b,c) coupling weights using f(n'_b * n'_c)
    // - L=9: OSS2 c-doubly, depend on n'_c / 4 = (2 - n'_b) / 4

    const int n_micro = n_microstates();
    dC_dfon.resize(n_micro);
    d2C_dfon2.resize(n_micro);
    std::fill(dC_dfon.begin(), dC_dfon.end(), 0.0);
    std::fill(d2C_dfon2.begin(), d2C_dfon2.end(), 0.0);

    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;  // = 2 - nb_prime
    const double x = nb_prime * nc_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    // dx/dn'_b = n'_c - n'_b = (2 - nb_prime) - nb_prime = 2 - 2*nb_prime
    const double dx_dnb = nc_prime - nb_prime;
    // d2x/d(n'_b)^2 = -2
    const double d2x_dnb2 = -2.0;

    // df/dn'_b = df/dx * dx/dn'_b
    const double df_dnb = df_dx * dx_dnb;
    // d2f/d(n'_b)^2 = d2f/dx^2 * (dx/dn'_b)^2 + df/dx * d2x/d(n'_b)^2
    const double d2f_dnb2 = d2f_dx2 * dx_dnb * dx_dnb + df_dx * d2x_dnb2;

    // Closed-shell microstates (L=0-3): zero for OSS2 (already zeroed by std::fill)

    // (a,d) coupling microstates (L=4,5), FACT=2.0
    // C_L[4] = n'_b / 4 + 0.5 (singlet)
    dC_dfon[4] = 0.25;
    d2C_dfon2[4] = 0.0;

    // C_L[5] = -0.5 (triplet, constant)
    dC_dfon[5] = 0.0;
    d2C_dfon2[5] = 0.0;

    // (b,c) coupling microstates (L=6,7), FACT=2.0
    // C_L[6] = -f(n'_b * n'_c) / 2 (singlet)
    dC_dfon[6] = -df_dnb / 2.0;
    d2C_dfon2[6] = -d2f_dnb2 / 2.0;

    // C_L[7] = +f(n'_b * n'_c) / 2 (triplet)
    dC_dfon[7] = +df_dnb / 2.0;
    d2C_dfon2[7] = +d2f_dnb2 / 2.0;

    // OSS1 microstate (L=8): zero for OSS2
    dC_dfon[8] = 0.0;
    d2C_dfon2[8] = 0.0;

    // OSS2 additional microstate (L=9), FACT=2.0
    // C_L[9] = n'_c / 4 = (2 - n'_b) / 4
    // dC/dn'_b = -1/4
    dC_dfon[9] = -0.25;
    d2C_dfon2[9] = 0.0;

    // L=10-15: zero for OSS2
}

// ============================================================================
// 9SI-3SA-REKS(4,4) State Interaction Hamiltonian
// ============================================================================

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies_9x9(
    const std::vector<double>& E_micro,
    double W_ad,
    double W_bc,
    double W_ac,
    double W_bd,
    int n_si_states) const {

    // ========================================================================
    // Full 9x9 State Interaction Hamiltonian for REKS(4,4)
    // ========================================================================
    //
    // Configuration ordering (0-indexed):
    //   0: PPS   - Perfectly Paired Singlet
    //   1: OSS1  - (b,c) OSS, (a,d) GVB
    //   2: OSS2  - (a,d) OSS, (b,c) GVB
    //   3: OSS3  - (a,c) OSS (inter-pair), (b,d) GVB
    //   4: OSS4  - (b,d) OSS (inter-pair), (a,c) GVB
    //   5: DOSS  - Double Open-Shell Singlet (all orbitals singly occupied)
    //   6: DSPS  - Double Single-Pair Singlet (quintet character)
    //   7: DES1  - Doubly Excited Singlet type 1
    //   8: DES2  - Doubly Excited Singlet type 2
    //
    // Off-diagonal couplings from Filatov 2017, Appendix B:
    // (simplified forms - full expressions involve 3-index Delta integrals)
    //
    // Standard (a,d)/(b,c) pair couplings (Eq. B5, B6):
    //   H[0][1] = W_bc * sqrt(2) * (sqrt(n_b) - sqrt(n_c))  [PPS-OSS1, Eq. B5]
    //   H[0][2] = W_ad * sqrt(2) * (sqrt(n_a) - sqrt(n_d))  [PPS-OSS2, Eq. B6]
    //
    // OSS-DES couplings (Eq. B16, B22):
    //   H[1][7] = W_bc * sqrt(2) * (sqrt(n'_a) + sqrt(n'_d))  [OSS1-DES1, Eq. B16]
    //   H[2][7] = W_ad * sqrt(2) * (sqrt(n'_b) + sqrt(n'_c))  [OSS2-DES1, Eq. B22]
    //
    // Inter-pair (a,c)/(b,d) couplings (Eq. B7, B8):
    //   H[0][3] = W_bd * sqrt(2) * (sqrt(n_a) - sqrt(n_c))  [PPS-OSS3, Eq. B7]
    //   H[0][4] = W_ac * sqrt(2) * (sqrt(n_b) - sqrt(n_d))  [PPS-OSS4, Eq. B8]
    //   H[3][8] = W_bd * sqrt(2) * (sqrt(m_b) + sqrt(m_d))  [OSS3-DES2, Eq. B28]
    //   H[4][8] = W_ac * sqrt(2) * (sqrt(m_a) + sqrt(m_c))  [OSS4-DES2, Eq. B32]
    //
    // Cross-pair couplings (typically small or zero in simplified model)
    //   H[1][2], H[3][4], H[5][*], H[6][*] = 0 in simplified treatment
    // ========================================================================

    SIResult result;
    n_si_states = std::min(n_si_states, 9);
    result.n_states = n_si_states;

    // Get PPS FONs
    double n_a = pairs_[0].fon_p;  // (a,d) pair
    double n_d = pairs_[0].fon_q;
    double n_b = pairs_[1].fon_p;  // (b,c) pair
    double n_c = pairs_[1].fon_q;

    // Get OSS1 FONs (primed: n'_a, n'_d for (a,d) pair in OSS1)
    double na_prime = oss1_fon_a_;
    double nd_prime = oss1_fon_d_;

    // Get OSS2 FONs (primed: n'_b, n'_c for (b,c) pair in OSS2)
    double nb_prime = oss2_fon_b_;
    double nc_prime = oss2_fon_c_;

    // Get OSS3 FONs (m: for inter-pair (b,d) GVB in OSS3)
    double mb_oss3 = oss3_fon_b_;
    double md_oss3 = oss3_fon_d_;

    // Get OSS4 FONs (m: for inter-pair (a,c) GVB in OSS4)
    double ma_oss4 = oss4_fon_a_;
    double mc_oss4 = oss4_fon_c_;

    // Compute all 9 diagonal energies
    double diag[9];
    diag[0] = compute_energy_PPS(E_micro);
    diag[1] = compute_energy_OSS1(E_micro);
    diag[2] = compute_energy_OSS2(E_micro);
    diag[3] = compute_energy_OSS3(E_micro);
    diag[4] = compute_energy_OSS4(E_micro);
    diag[5] = compute_energy_DOSS(E_micro);
    diag[6] = compute_energy_DSPS(E_micro);
    diag[7] = compute_energy_DES1(E_micro);
    diag[8] = compute_energy_DES2(E_micro);

    // Store diagonal energies in result
    result.E_PPS = diag[0];
    result.E_OSS = diag[1];  // E_OSS maps to OSS1
    result.E_DES = diag[7];  // E_DES maps to DES1

    // Build 9x9 Hamiltonian (row-major)
    double H[81];
    std::fill(H, H + 81, 0.0);

    // Diagonal elements
    for (int i = 0; i < 9; ++i) {
        H[i * 9 + i] = diag[i];
    }

    // Off-diagonal couplings (symmetric: H[i][j] = H[j][i])
    const double sqrt2 = std::sqrt(2.0);

    // Standard pair couplings
    // H[0][1]: PPS-OSS1 = W_bc * sqrt(2) * (sqrt(n_b) - sqrt(n_c))
    double H01 = W_bc * sqrt2 * (std::sqrt(n_b) - std::sqrt(n_c));
    H[0 * 9 + 1] = H[1 * 9 + 0] = H01;

    // H[0][2]: PPS-OSS2 = W_ad * sqrt(2) * (sqrt(n_a) - sqrt(n_d))
    double H02 = W_ad * sqrt2 * (std::sqrt(n_a) - std::sqrt(n_d));
    H[0 * 9 + 2] = H[2 * 9 + 0] = H02;

    // H[1][7]: OSS1-DES1 - from Eq. B16: uses epsilon_bc (W_bc)
    // OSS1 has (b,c) in OSS, so coupling to DES1 (doubly excited in b,c) uses W_bc
    double H17 = W_bc * sqrt2 * (std::sqrt(na_prime) + std::sqrt(nd_prime));
    H[1 * 9 + 7] = H[7 * 9 + 1] = H17;

    // H[2][7]: OSS2-DES1 - from Eq. B22: uses epsilon_ad (W_ad)
    // OSS2 has (a,d) in OSS, coupling to DES1 involves (a,d) Lagrangian
    double H27 = W_ad * sqrt2 * (std::sqrt(nb_prime) + std::sqrt(nc_prime));
    H[2 * 9 + 7] = H[7 * 9 + 2] = H27;

    // Inter-pair couplings (for OSS3/OSS4/DES2)
    // Note: These use fixed FONs from the inter-pair configurations
    // For OSS3: (a,c) fixed at (1,1), (b,d) is the GVB pair
    // For OSS4: (b,d) fixed at (1,1), (a,c) is the GVB pair

    // H[0][3]: PPS-OSS3 - from Eq. B7: uses epsilon_bd (W_bd)
    // OSS3 has (b,d) as GVB pair, so coupling to PPS uses W_bd
    double H03 = W_bd * sqrt2 * (std::sqrt(n_a) - std::sqrt(n_c));
    H[0 * 9 + 3] = H[3 * 9 + 0] = H03;

    // H[0][4]: PPS-OSS4 - from Eq. B8: uses epsilon_ac (W_ac)
    // OSS4 has (a,c) as GVB pair, so coupling to PPS uses W_ac
    double H04 = W_ac * sqrt2 * (std::sqrt(n_b) - std::sqrt(n_d));
    H[0 * 9 + 4] = H[4 * 9 + 0] = H04;

    // H[3][8]: OSS3-DES2 = W_bd * sqrt(2) * (sqrt(m_b) + sqrt(m_d))
    double H38 = W_bd * sqrt2 * (std::sqrt(mb_oss3) + std::sqrt(md_oss3));
    H[3 * 9 + 8] = H[8 * 9 + 3] = H38;

    // H[4][8]: OSS4-DES2 = W_ac * sqrt(2) * (sqrt(m_a) + sqrt(m_c))
    double H48 = W_ac * sqrt2 * (std::sqrt(ma_oss4) + std::sqrt(mc_oss4));
    H[4 * 9 + 8] = H[8 * 9 + 4] = H48;

    // Store off-diagonal couplings in result for reference
    result.H_12 = H01;  // PPS-OSS1
    result.H_23 = H02;  // PPS-OSS2

    // ========================================================================
    // Diagonalize 9x9 symmetric Hamiltonian using Jacobi rotations
    // ========================================================================

    double eigenvalues[9];
    double eigenvectors[81];

    // Initialize eigenvectors to identity
    std::fill(eigenvectors, eigenvectors + 81, 0.0);
    for (int i = 0; i < 9; ++i) {
        eigenvectors[i * 9 + i] = 1.0;
    }

    // Copy H to working array A
    double A[81];
    std::copy(H, H + 81, A);

    // Jacobi rotation algorithm
    const int max_iter = 100;
    const double tol = 1e-14;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Find largest off-diagonal element
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < 9; ++i) {
            for (int j = i + 1; j < 9; ++j) {
                double aij = std::abs(A[i * 9 + j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }

        // Check convergence
        if (max_off < tol) break;

        // Compute Jacobi rotation
        double app = A[p * 9 + p];
        double aqq = A[q * 9 + q];
        double apq = A[p * 9 + q];

        double theta = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(theta);
        double s = std::sin(theta);

        // Apply rotation to A: A' = G^T * A * G
        // Update diagonal elements
        A[p * 9 + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q * 9 + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p * 9 + q] = A[q * 9 + p] = 0.0;  // zeroed by construction

        // Update off-diagonal elements
        for (int k = 0; k < 9; ++k) {
            if (k != p && k != q) {
                double akp = A[k * 9 + p];
                double akq = A[k * 9 + q];
                A[k * 9 + p] = A[p * 9 + k] = c * akp - s * akq;
                A[k * 9 + q] = A[q * 9 + k] = s * akp + c * akq;
            }
        }

        // Update eigenvector matrix
        for (int k = 0; k < 9; ++k) {
            double vkp = eigenvectors[k * 9 + p];
            double vkq = eigenvectors[k * 9 + q];
            eigenvectors[k * 9 + p] = c * vkp - s * vkq;
            eigenvectors[k * 9 + q] = s * vkp + c * vkq;
        }
    }

    // Extract eigenvalues
    for (int i = 0; i < 9; ++i) {
        eigenvalues[i] = A[i * 9 + i];
    }

    // Sort eigenvalues in ascending order (S0 < S1 < ... < S8)
    for (int i = 0; i < 8; ++i) {
        for (int j = i + 1; j < 9; ++j) {
            if (eigenvalues[j] < eigenvalues[i]) {
                std::swap(eigenvalues[i], eigenvalues[j]);
                // Swap eigenvector columns
                for (int k = 0; k < 9; ++k) {
                    std::swap(eigenvectors[k * 9 + i], eigenvectors[k * 9 + j]);
                }
            }
        }
    }

    // Store results (only up to n_si_states)
    result.energies.resize(n_si_states);
    result.coeffs.resize(n_si_states * n_si_states);

    for (int i = 0; i < n_si_states; ++i) {
        result.energies[i] = eigenvalues[i];
        for (int j = 0; j < n_si_states; ++j) {
            result.coeffs[i * n_si_states + j] = eigenvectors[j * 9 + i];
        }
    }

    return result;
}

// ============================================================================
// Full 9x9 SI Hamiltonian with Delta Integrals
// ============================================================================

REKSActiveSpace::DeltaIntegrals3 REKS44Space::compute_delta_integrals_3(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices) const {

    // ========================================================================
    // Compute 3-index Delta integrals from microstate Fock matrices
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
    //
    // These integrals are differences between alpha and beta Fock matrix
    // elements for specific microstates. They appear in the full formulas
    // for off-diagonal SI matrix elements.
    //
    // Notation in the paper:
    //   F^a_L[m,n] = alpha Fock matrix element (m,n) for microstate L
    //   F^b_L[m,n] = beta Fock matrix element (m,n) for microstate L
    //
    // Microstate mapping (Paper L -> Our L):
    //   Paper L=5  -> Our L=4
    //   Paper L=7  -> Our L=5
    //   Paper L=9  -> Our L=6
    //   Paper L=11 -> Our L=7
    //   Paper L=13 -> Our L=8
    //   Paper L=17 -> Our L=9
    //   Paper L=21 -> Our L=16 (new)
    //   Paper L=25 -> Our L=17 (new)
    //   Paper L=29 -> Our L=18 (new)
    //   Paper L=33 -> Our L=19 (new)
    // ========================================================================

    DeltaIntegrals3 delta;

    // Extract active orbital indices (0-indexed within active space)
    // Note: These are MO indices, but we access them as indices into the
    // submatrix of active orbitals only
    if (active_mo_indices.size() < 4) {
        return delta;  // Return zeros if indices not provided
    }

    // Active orbitals: a=0, b=1, c=2, d=3 in the active space
    // The Fock matrices F_alpha_MO[L]->get(i,j) are indexed in MO basis
    const int a = active_mo_indices[0];
    const int b = active_mo_indices[1];
    const int c = active_mo_indices[2];
    const int d = active_mo_indices[3];

    // Verify we have enough microstates
    if (F_alpha_MO.size() < 20 || F_beta_MO.size() < 20) {
        // Not enough microstates for Delta integrals, return simplified version
        return delta;
    }

    // Helper lambda to safely access Fock matrix elements from SharedMatrix
    auto F_a = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_alpha_MO.size())) return 0.0;
        if (!F_alpha_MO[L]) return 0.0;
        if (i >= F_alpha_MO[L]->rowspi()[0] || j >= F_alpha_MO[L]->colspi()[0]) return 0.0;
        return F_alpha_MO[L]->get(i, j);
    };

    auto F_b = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_beta_MO.size())) return 0.0;
        if (!F_beta_MO[L]) return 0.0;
        if (i >= F_beta_MO[L]->rowspi()[0] || j >= F_beta_MO[L]->colspi()[0]) return 0.0;
        return F_beta_MO[L]->get(i, j);
    };

    // ========================================================================
    // Eq. B39: 2*Delta_ab,ad = -F^a_5[b,d] - F^a_7[b,d] + F^b_5[b,d] + F^b_7[b,d]
    // Paper L=5,7 -> Our L=4,5
    // ========================================================================
    delta.ab_ad = 0.5 * (
        -F_a(4, b, d) - F_a(5, b, d)
        +F_b(4, b, d) + F_b(5, b, d));

    // ========================================================================
    // Eq. B40: 2*Delta_ab,bc = -F^a_9[a,c] - F^a_11[a,c] + F^b_9[a,c] + F^b_11[a,c]
    // Paper L=9,11 -> Our L=6,7
    // ========================================================================
    delta.ab_bc = 0.5 * (
        -F_a(6, a, c) - F_a(7, a, c)
        +F_b(6, a, c) + F_b(7, a, c));

    // ========================================================================
    // Eq. B38: 2*Delta_ab,ac = -F^a_29[b,c] - F^a_33[b,c] + F^b_29[b,c] + F^b_33[b,c]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ab_ac = 0.5 * (
        -F_a(18, b, c) - F_a(19, b, c)
        +F_b(18, b, c) + F_b(19, b, c));

    // ========================================================================
    // Eq. B41: 2*Delta_ab,bd = -F^a_21[a,c] + F^b_21[a,c] + ...
    // Paper L=21 -> Our L=16
    // Full formula involves more terms, simplified here
    // ========================================================================
    delta.ab_bd = 0.5 * (
        -F_a(16, a, c) + F_b(16, a, c)
        -F_a(4, a, c) + F_b(4, a, c));

    // ========================================================================
    // Eq. B42: 2*Delta_ad,bd = -F^a_17[a,c] - F^a_19[a,c] + F^b_17[a,c] + F^b_19[a,c]
    // Using microstates L=14,15 (our indices for (b,d) pair)
    // ========================================================================
    delta.ad_bd = 0.5 * (
        -F_a(14, a, c) - F_a(15, a, c)
        +F_b(14, a, c) + F_b(15, a, c));

    // ========================================================================
    // Eq. B43: 2*Delta_ad,bc = -F^a_29[a,b] - F^a_33[a,b] + F^b_29[a,b] + F^b_33[a,b]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ad_bc = 0.5 * (
        -F_a(18, a, b) - F_a(19, a, b)
        +F_b(18, a, b) + F_b(19, a, b));

    // ========================================================================
    // Eq. B44: 2*Delta_ad,cd = contributions from L=9 and L=4 analogs
    // ========================================================================
    delta.ad_cd = 0.5 * (
        -F_a(9, a, b) - F_a(4, a, b)
        +F_b(9, a, b) + F_b(4, a, b));

    // ========================================================================
    // Eq. B45: 2*Delta_ac,ad = -F^a_17[b,d] - F^a_19[b,d] + F^b_17[b,d] + F^b_19[b,d]
    // Using microstates L=12,13 (our indices for (a,c) pair)
    // ========================================================================
    delta.ac_ad = 0.5 * (
        -F_a(12, b, d) - F_a(13, b, d)
        +F_b(12, b, d) + F_b(13, b, d));

    // ========================================================================
    // Eq. B46: 2*Delta_ac,bc = cross-coupling term
    // ========================================================================
    delta.ac_bc = 0.5 * (
        -F_a(6, b, d) - F_a(8, b, d)
        +F_b(6, b, d) + F_b(8, b, d));

    // ========================================================================
    // Eq. B47: 2*Delta_ac,bd = using L=19 (Paper L=33)
    // ========================================================================
    delta.ac_bd = 0.5 * (
        -F_a(19, a, d) - F_a(18, a, d)
        +F_b(19, a, d) + F_b(18, a, d));

    // ========================================================================
    // Eq. B48: 2*Delta_ac,cd = using L=12,13
    // ========================================================================
    delta.ac_cd = 0.5 * (
        -F_a(12, a, b) - F_a(13, a, b)
        +F_b(12, a, b) + F_b(13, a, b));

    // ========================================================================
    // Eq. B49: 2*Delta_bc,bd = using L=8,6
    // ========================================================================
    delta.bc_bd = 0.5 * (
        -F_a(8, a, d) - F_a(6, a, d)
        +F_b(8, a, d) + F_b(6, a, d));

    // ========================================================================
    // Delta_bc,cd = using L=17 (Paper L=25)
    // ========================================================================
    delta.bc_cd = 0.5 * (
        -F_a(17, a, b) - F_a(8, a, b)
        +F_b(17, a, b) + F_b(8, a, b));

    // ========================================================================
    // Delta_bd,cd = using L=14,15
    // ========================================================================
    delta.bd_cd = 0.5 * (
        -F_a(14, a, b) - F_a(15, a, b)
        +F_b(14, a, b) + F_b(15, a, b));

    return delta;
}

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies_9x9_full(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    double W_ad,
    double W_bc,
    double W_ac,
    double W_bd,
    const std::vector<int>& active_mo_indices,
    int n_si_states) const {

    // ========================================================================
    // Full 9x9 State Interaction Hamiltonian with Delta Integrals
    // ========================================================================
    //
    // This implementation uses the complete off-diagonal formulas from
    // Filatov 2017, Appendix B (Eq. B5-B37), including the 3-index Delta
    // integrals computed from microstate Fock matrices.
    //
    // The simplified version (compute_SI_energies_9x9) uses only epsilon
    // terms (Lagrange multipliers). This full version adds Delta-integral
    // corrections which are important for accurate energies at
    // dissociation limits (e.g., C=C bond breaking in ethylene).
    // ========================================================================

    SIResult result;
    n_si_states = std::min(n_si_states, 9);
    result.n_states = n_si_states;

    // Compute Delta integrals
    DeltaIntegrals3 delta = compute_delta_integrals_3(F_alpha_MO, F_beta_MO, active_mo_indices);

    // Get PPS FONs
    double n_a = pairs_[0].fon_p;  // (a,d) pair
    double n_d = pairs_[0].fon_q;
    double n_b = pairs_[1].fon_p;  // (b,c) pair
    double n_c = pairs_[1].fon_q;

    // Get OSS1 FONs (primed: n'_a, n'_d for (a,d) pair in OSS1)
    double na_prime = oss1_fon_a_;
    double nd_prime = oss1_fon_d_;

    // Get OSS2 FONs (primed: n'_b, n'_c for (b,c) pair in OSS2)
    double nb_prime = oss2_fon_b_;
    double nc_prime = oss2_fon_c_;

    // Compute all 9 diagonal energies
    double diag[9];
    diag[0] = compute_energy_PPS(E_micro);
    diag[1] = compute_energy_OSS1(E_micro);
    diag[2] = compute_energy_OSS2(E_micro);
    diag[3] = compute_energy_OSS3(E_micro);
    diag[4] = compute_energy_OSS4(E_micro);
    diag[5] = compute_energy_DOSS(E_micro);
    diag[6] = compute_energy_DSPS(E_micro);
    diag[7] = compute_energy_DES1(E_micro);
    diag[8] = compute_energy_DES2(E_micro);

    // Store diagonal energies in result
    result.E_PPS = diag[0];
    result.E_OSS = diag[1];
    result.E_DES = diag[7];

    // Build 9x9 Hamiltonian (row-major)
    double H[81];
    std::fill(H, H + 81, 0.0);

    // Diagonal elements
    for (int i = 0; i < 9; ++i) {
        H[i * 9 + i] = diag[i];
    }

    // ========================================================================
    // H[0][1]: PPS-OSS1 coupling (Eq. B5, pure epsilon)
    // H_01 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H01 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[0 * 9 + 1] = H[1 * 9 + 0] = H01;

    // ========================================================================
    // H[0][2]: PPS-OSS2 coupling (Eq. B6, pure epsilon)
    // H_02 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H02 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[0 * 9 + 2] = H[2 * 9 + 0] = H02;

    // ========================================================================
    // H[0][3]: PPS-OSS3 coupling (Eq. B7, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H03 = 0.5 * (
        std::sqrt(n_a * n_b) * W_bd
        - std::sqrt(n_a * n_c) * delta.bc_cd
        + std::sqrt(n_b * n_d) * delta.ab_ad)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_bd
        - std::sqrt(n_a * n_c) * delta.ab_ad
        + std::sqrt(n_b * n_d) * delta.bc_cd);
    H[0 * 9 + 3] = H[3 * 9 + 0] = H03;

    // ========================================================================
    // H[0][4]: PPS-OSS4 coupling (Eq. B8, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H04 = 0.5 * (
        std::sqrt(n_a * n_b) * W_ac
        + std::sqrt(n_a * n_c) * delta.ab_bc
        - std::sqrt(n_b * n_d) * delta.ad_cd)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_ac
        + std::sqrt(n_a * n_c) * delta.ad_cd
        - std::sqrt(n_b * n_d) * delta.ab_bc);
    H[0 * 9 + 4] = H[4 * 9 + 0] = H04;

    // ========================================================================
    // H[0][5]: PPS-DOSS coupling (Eq. B9, exact Delta formula)
    // H_05 = 1/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      - 1/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H05 = 0.5 * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               - 0.5 * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[0 * 9 + 5] = H[5 * 9 + 0] = H05;

    // ========================================================================
    // H[0][6]: PPS-DSPS coupling (Eq. B10, exact Delta formula)
    // H_06 = sqrt(3)/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*Delta_ac,bd
    //      + sqrt(3)/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*Delta_ab,cd
    // ========================================================================
    double sqrt3_half = std::sqrt(3.0) / 2.0;
    double H06 = sqrt3_half * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d)) * delta.ac_bd
               + sqrt3_half * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d)) * delta.ab_cd;
    H[0 * 9 + 6] = H[6 * 9 + 0] = H06;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling (Eq. B11, exact Delta formula)
    // H_12 = 1/2*(sqrt(n'_a*n'_b) + sqrt(n'_d*n'_c))*(2*Delta_ad,bc - Delta_ab,cd)
    //      - 1/2*(sqrt(n'_a*n'_c) + sqrt(n'_d*n'_b))*(2*Delta_ad,bc - Delta_ac,bd)
    // Note: Delta subscripts swapped vs B9 (verified from PDF)
    // ========================================================================
    double H12 = 0.5 * (std::sqrt(na_prime * nb_prime) + std::sqrt(nd_prime * nc_prime))
               * (2.0 * delta.ad_bc - delta.ab_cd)
               - 0.5 * (std::sqrt(na_prime * nc_prime) + std::sqrt(nd_prime * nb_prime))
               * (2.0 * delta.ad_bc - delta.ac_bd);
    H[1 * 9 + 2] = H[2 * 9 + 1] = H12;

    // ========================================================================
    // H[1][5]: OSS1-DOSS coupling (Eq. B14, pure epsilon)
    // H_15 = (sqrt(n'_a) - sqrt(n'_d)) * eps_ad
    // ========================================================================
    double H15 = (std::sqrt(na_prime) - std::sqrt(nd_prime)) * W_ad;
    H[1 * 9 + 5] = H[5 * 9 + 1] = H15;

    // ========================================================================
    // H[1][6]: OSS1-DSPS coupling (Eq. B15, pure Delta)
    // H_16 = 1/sqrt(3)*(sqrt(n'_a) + sqrt(n'_d))*(Delta_ac,cd - Delta_ab,bd)
    // ========================================================================
    double H16 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(na_prime) + std::sqrt(nd_prime))
               * (delta.ac_cd - delta.ab_bd);
    H[1 * 9 + 6] = H[6 * 9 + 1] = H16;

    // ========================================================================
    // H[1][7]: OSS1-DES1 coupling (Eq. B16, pure epsilon)
    // H_17 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) + sqrt(n_c))*eps_bc
    // ========================================================================
    double H17 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) + std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 7] = H[7 * 9 + 1] = H17;

    // ========================================================================
    // H[1][8]: OSS1-DES2 coupling (Eq. B17, pure epsilon)
    // H_18 = 1/2*(sqrt(n_d*n'_a) - sqrt(n_a*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H18 = 0.5 * (std::sqrt(n_d * na_prime) - std::sqrt(n_a * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 8] = H[8 * 9 + 1] = H18;

    // ========================================================================
    // H[2][5]: OSS2-DOSS coupling (Eq. B20, pure epsilon)
    // H_25 = (sqrt(n'_b) - sqrt(n'_c)) * eps_bc
    // ========================================================================
    double H25 = (std::sqrt(nb_prime) - std::sqrt(nc_prime)) * W_bc;
    H[2 * 9 + 5] = H[5 * 9 + 2] = H25;

    // ========================================================================
    // H[2][6]: OSS2-DSPS coupling (Eq. B21, pure Delta)
    // H_26 = 1/sqrt(3)*(sqrt(n'_b) + sqrt(n'_c))*(Delta_bd,cd - Delta_ab,ac)
    // ========================================================================
    double H26 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(nb_prime) + std::sqrt(nc_prime))
               * (delta.bd_cd - delta.ab_ac);
    H[2 * 9 + 6] = H[6 * 9 + 2] = H26;

    // ========================================================================
    // H[2][7]: OSS2-DES1 coupling (Eq. B22, pure epsilon)
    // H_27 = 1/2*(sqrt(n_c*n'_b) - sqrt(n_b*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H27 = 0.5 * (std::sqrt(n_c * nb_prime) - std::sqrt(n_b * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 7] = H[7 * 9 + 2] = H27;

    // ========================================================================
    // H[2][8]: OSS2-DES2 coupling (Eq. B23, pure epsilon)
    // H_28 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) + sqrt(n_d))*eps_ad
    // ========================================================================
    double H28 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) + std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 8] = H[8 * 9 + 2] = H28;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling (Eq. B24, exact Delta formula)
    // Full formula: 1/2*(sqrt(m'_a*m'_b)+sqrt(m'_c*m'_d))*(2*Delta_ac,bd - Delta_ab,cd)
    //            - 1/2*(sqrt(m'_a*m'_d)+sqrt(m'_b*m'_c))*(2*Delta_ac,bd - Delta_ad,bc)
    // With m'_a = m'_b = m'_c = m'_d = 1: simplifies to Delta_ad,bc - Delta_ab,cd
    // ========================================================================
    double H34 = delta.ad_bc - delta.ab_cd;
    H[3 * 9 + 4] = H[4 * 9 + 3] = H34;

    // ========================================================================
    // H[3][5]: OSS3-DOSS coupling (Eq. B25, Delta only)
    // Full: -(sqrt(m'_a) - sqrt(m'_c))*eps_ac + (sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H35 = 2.0 * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 5] = H[5 * 9 + 3] = H35;

    // ========================================================================
    // H[3][6]: OSS3-DSPS coupling (Eq. B26, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_a)-sqrt(m'_c))*eps_ac + 1/sqrt(3)*(sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H36 = (2.0 / std::sqrt(3.0)) * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 6] = H[6 * 9 + 3] = H36;

    // ========================================================================
    // H[3][7]: OSS3-DES1 coupling (Eq. B27, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H37 = 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd);
    H[3 * 9 + 7] = H[7 * 9 + 3] = H37;

    // ========================================================================
    // H[3][8]: OSS3-DES2 coupling (Eq. B28, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1; B28 = B27 with DES1->DES2 line swap
    // ========================================================================
    double H38 = 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad);
    H[3 * 9 + 8] = H[8 * 9 + 3] = H38;

    // ========================================================================
    // H[4][5]: OSS4-DOSS coupling (Eq. B29, Delta only)
    // Full: -(sqrt(m'_b) - sqrt(m'_d))*eps_bd + (sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H45 = 2.0 * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 5] = H[5 * 9 + 4] = H45;

    // ========================================================================
    // H[4][6]: OSS4-DSPS coupling (Eq. B30, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_b)-sqrt(m'_d))*eps_bd + 1/sqrt(3)*(sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H46 = (2.0 / std::sqrt(3.0)) * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 6] = H[6 * 9 + 4] = H46;

    // ========================================================================
    // H[4][7]: OSS4-DES1 coupling (Eq. B31, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H47 = 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc);
    H[4 * 9 + 7] = H[7 * 9 + 4] = H47;

    // ========================================================================
    // H[4][8]: OSS4-DES2 coupling (Eq. B32, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1; B32 = B31 with DES1->DES2 line swap
    // ========================================================================
    double H48 = 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd);
    H[4 * 9 + 8] = H[8 * 9 + 4] = H48;

    // ========================================================================
    // H[5][6]: DOSS-DSPS coupling (Eq. B33)
    // H_56 = sqrt(3)/4*(E_{abca_bar} + E_{abcd_bar} - E_{abc_bar_d} - E_{a_bar_bcd})
    // KNOWN LIMITATION: requires 2 microstate energies (E_{abc_bar_d}, E_{a_bar_bcd})
    // not in current microstate list. Set to 0 until microstates L=20,21 are added.
    // ========================================================================
    // H[5 * 9 + 6] = H[6 * 9 + 5] = 0.0;  // already zero from initialization

    // ========================================================================
    // H[5][7]: DOSS-DES1 coupling (Eq. B34, pure Delta)
    // H_57 = 1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H57 = 0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 7] = H[7 * 9 + 5] = H57;

    // ========================================================================
    // H[5][8]: DOSS-DES2 coupling (Eq. B35, pure Delta)
    // H_58 = -1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // Note: vs B34, first term sign flips (+ -> -)
    // ========================================================================
    double H58 = -0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
                * (2.0 * delta.ad_bc - delta.ac_bd)
                + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
                * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 8] = H[8 * 9 + 5] = H58;

    // ========================================================================
    // H[6][7]: DSPS-DES1 coupling (Eq. B36, pure Delta)
    // H_67 = sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // ========================================================================
    double H67 = sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
               - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
    H[6 * 9 + 7] = H[7 * 9 + 6] = H67;

    // ========================================================================
    // H[6][8]: DSPS-DES2 coupling (Eq. B37, pure Delta)
    // H_68 = -sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // Note: vs B36, first term sign flips (+ -> -)
    // ========================================================================
    double H68 = -sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
                - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
    H[6 * 9 + 8] = H[8 * 9 + 6] = H68;

    // Store primary off-diagonal couplings in result
    result.H_12 = H01;  // PPS-OSS1
    result.H_23 = H02;  // PPS-OSS2

    // ========================================================================
    // Diagonalize 9x9 symmetric Hamiltonian using Jacobi rotations
    // ========================================================================

    double eigenvalues[9];
    double eigenvectors[81];

    // Initialize eigenvectors to identity
    std::fill(eigenvectors, eigenvectors + 81, 0.0);
    for (int i = 0; i < 9; ++i) {
        eigenvectors[i * 9 + i] = 1.0;
    }

    // Copy H to working array A
    double A[81];
    std::copy(H, H + 81, A);

    // Jacobi rotation algorithm
    const int max_iter = 100;
    const double tol = 1e-14;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Find largest off-diagonal element
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < 9; ++i) {
            for (int j = i + 1; j < 9; ++j) {
                double aij = std::abs(A[i * 9 + j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }

        // Check convergence
        if (max_off < tol) break;

        // Compute Jacobi rotation
        double app = A[p * 9 + p];
        double aqq = A[q * 9 + q];
        double apq = A[p * 9 + q];

        double theta = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(theta);
        double s = std::sin(theta);

        // Apply rotation to A: A' = G^T * A * G
        A[p * 9 + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q * 9 + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p * 9 + q] = A[q * 9 + p] = 0.0;

        // Update off-diagonal elements
        for (int k = 0; k < 9; ++k) {
            if (k != p && k != q) {
                double akp = A[k * 9 + p];
                double akq = A[k * 9 + q];
                A[k * 9 + p] = A[p * 9 + k] = c * akp - s * akq;
                A[k * 9 + q] = A[q * 9 + k] = s * akp + c * akq;
            }
        }

        // Update eigenvector matrix
        for (int k = 0; k < 9; ++k) {
            double vkp = eigenvectors[k * 9 + p];
            double vkq = eigenvectors[k * 9 + q];
            eigenvectors[k * 9 + p] = c * vkp - s * vkq;
            eigenvectors[k * 9 + q] = s * vkp + c * vkq;
        }
    }

    // Extract eigenvalues
    for (int i = 0; i < 9; ++i) {
        eigenvalues[i] = A[i * 9 + i];
    }

    // Sort eigenvalues in ascending order (S0 < S1 < ... < S8)
    for (int i = 0; i < 8; ++i) {
        for (int j = i + 1; j < 9; ++j) {
            if (eigenvalues[j] < eigenvalues[i]) {
                std::swap(eigenvalues[i], eigenvalues[j]);
                // Swap eigenvector columns
                for (int k = 0; k < 9; ++k) {
                    std::swap(eigenvectors[k * 9 + i], eigenvectors[k * 9 + j]);
                }
            }
        }
    }

    // Store results (only up to n_si_states)
    result.energies.resize(n_si_states);
    result.coeffs.resize(n_si_states * n_si_states);

    for (int i = 0; i < n_si_states; ++i) {
        result.energies[i] = eigenvalues[i];
        for (int j = 0; j < n_si_states; ++j) {
            result.coeffs[i * n_si_states + j] = eigenvectors[j * 9 + i];
        }
    }

    return result;
}

}  // namespace reks
}  // namespace psi
