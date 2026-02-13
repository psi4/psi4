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
 * @file reks22_scf.cc
 * @brief REKS(2,2)-specific implementations
 *
 * Contains:
 * - REKS22Space active space class (weights, microstates, SI Hamiltonian)
 * - REKS22Space FON solver and Fock coupling
 */

#include "reks_active_space.h"
#include "reks.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <algorithm>

namespace psi {

// ============================================================================
// REKS22Space Implementation
// ============================================================================

namespace reks {

REKS22Space::REKS22Space(double w_pps, double w_oss) : w_pps_(w_pps), w_oss_(w_oss) {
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

void REKS22Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    C_L.assign(4, 0.0);

    double n_r = pair_.fon_p;
    double n_s = pair_.fon_q;

    if (K == 0) {
        // PPS weights
        double f = f_interp(n_r * n_s);
        C_L[0] = n_r / 2.0;
        C_L[1] = n_s / 2.0;
        C_L[2] = -f / 2.0;
        C_L[3] = f / 2.0;
    } else if (K == 1) {
        // OSS weights (constant, independent of FONs)
        C_L[2] = 1.0;
        C_L[3] = -0.5;
    } else if (K == 2) {
        // DES weights (PPS with r<->s swapped, f sign flipped)
        double f = f_interp(n_r * n_s);
        C_L[0] = n_s / 2.0;
        C_L[1] = n_r / 2.0;
        C_L[2] = f / 2.0;
        C_L[3] = -f / 2.0;
    }
}

void REKS22Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {

    dC.assign(4, 0.0);
    d2C.assign(4, 0.0);

    if (K == 1) return;  // OSS weights are constant w.r.t. n_r

    // PPS weight derivatives w.r.t. n_r
    double n_r = pair_.fon_p;
    double n_s = pair_.fon_q;
    double x = n_r * n_s;
    double df_dx = df_interp(x);
    double d2f_dx2 = d2f_interp(x);

    // Chain rule: dx/dn_r = n_s, dn_s/dn_r = -1
    double df_dnr = df_dx * n_s;
    double d2f_dnr2 = d2f_dx2 * n_s * n_s - df_dx;

    dC[0] = 0.5;
    dC[1] = -0.5;
    dC[2] = -0.5 * df_dnr;
    dC[3] = 0.5 * df_dnr;

    d2C[2] = -0.5 * d2f_dnr2;
    d2C[3] = 0.5 * d2f_dnr2;
}

std::vector<double> REKS22Space::compute_energy_gradient(const std::vector<double>& E_micro,
                                                         const std::vector<double>& C_L) const {
    std::vector<double> dC_dfon(4), d2C_dfon2(4);
    compute_weight_derivs(dC_dfon, d2C_dfon2);
    return {compute_config_energy(dC_dfon, E_micro, get_symmetry_factors())};
}

std::vector<double> REKS22Space::compute_energy_hessian(const std::vector<double>& E_micro,
                                                        const std::vector<double>& C_L) const {
    std::vector<double> dC_dfon(4), d2C_dfon2(4);
    compute_weight_derivs(dC_dfon, d2C_dfon2);
    return {compute_config_energy(d2C_dfon2, E_micro, get_symmetry_factors())};
}

// ============================================================================
// REKS22Space: Unified Target Function Interface
// ============================================================================

double REKS22Space::compute_target_energy(const std::vector<double>& E_micro) const {
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_config_energy(C_L, E_micro, get_symmetry_factors());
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

double REKS22Space::compute_energy_PPS(const std::vector<double>& E_micro) const { return compute_energy_for_config(0, E_micro); }
double REKS22Space::compute_energy_OSS1(const std::vector<double>& E_micro) const { return compute_energy_for_config(1, E_micro); }
double REKS22Space::compute_energy_OSS2(const std::vector<double>& E_micro) const { return compute_energy_for_config(2, E_micro); }

REKSActiveSpace::SIResult REKS22Space::compute_SI_energies(const std::vector<double>& E_micro, double Wrs,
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
    result.E_PPS =
        C_pps[0] * E_micro[0] + C_pps[1] * E_micro[1] + 2.0 * C_pps[2] * E_micro[2] + 2.0 * C_pps[3] * E_micro[3];

    // E_OSS = 2*E_L[2] - E_L[3]
    result.E_OSS = 2.0 * E_micro[2] - E_micro[3];

    // E_DES: swap n_r/n_s weights and negate open-shell terms
    result.E_DES =
        C_pps[1] * E_micro[0] + C_pps[0] * E_micro[1] - 2.0 * C_pps[2] * E_micro[2] - 2.0 * C_pps[3] * E_micro[3];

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

        double H_mat[9] = {result.E_PPS, result.H_12, 0.0,
                           result.H_12,  result.E_OSS, result.H_23,
                           0.0,          result.H_23,  result.E_DES};

        std::vector<double> evals, evecs;
        jacobi_diagonalize(H_mat, 3, evals, evecs);

        result.energies = std::move(evals);
        result.coeffs.resize(9);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                result.coeffs[i * 3 + j] = evecs[j * 3 + i];
            }
        }
    }

    return result;
}

// ---------------------------------------------------------------------------
// FON solver configuration
// ---------------------------------------------------------------------------

void REKS22Space::configure_fon_solver(const FONSolverConfig& config) {
    freeze_iters_ = config.freeze_iters;
    max_delta_ = config.max_delta;
}

// ---------------------------------------------------------------------------
// FON solver: REKS(2,2) single-variable optimization of n_r
// ---------------------------------------------------------------------------
//
// TWO-PHASE SCF FOR STABLE CONVERGENCE:
//
// Phase 1 (iter < freeze_iters_):
//   - Freeze FON at initial value (e.g., n_r = 1.0)
//   - Let orbitals converge to this fixed electronic state
//   - DIIS works correctly with consistent C_L weights
//
// Phase 2 (iter >= freeze_iters_):
//   - Enable FON optimization via multi-start Newton-Raphson
//   - Limit FON change per SCF iteration (max_delta_)
//   - Ensures Fock matrix continuity for DIIS

void REKS22Space::solve_fon(const std::vector<double>& E_micro, const FONSolverContext& ctx) {
    double n_r_current = pair_.fon_p;

    // =========================================================================
    // Phase 1: Freeze FON for initial iterations
    // =========================================================================
    if (ctx.scf_iteration < freeze_iters_) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("\n  === RexSolver(2,2): Phase 1 (FON frozen) ===\n");
            outfile->Printf("  Iteration %d < %d: keeping n_r = %.6f (frozen)\n", ctx.scf_iteration, freeze_iters_,
                            n_r_current);
        }
        prev_n_r_ = n_r_current;
        return;
    }

    // Mark phase transition (for potential DIIS reset)
    if (ctx.scf_iteration == freeze_iters_ && ctx.debug_level >= 1) {
        outfile->Printf("\n  === Phase transition: enabling FON optimization ===\n");
    }

    // =========================================================================
    // Phase 2: Optimize FON with step limiting
    // =========================================================================

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double w_pps = w_PPS();
    double w_oss = w_OSS();

    // =========================================================================
    // Symmetry Detection: For symmetric molecules (E[0] ~ E[1]), n_r=1 is correct
    // =========================================================================
    const double symmetry_threshold = 1.0e-3;
    double E_asymmetry = std::abs(E_micro[0] - E_micro[1]);

    if (E_asymmetry < symmetry_threshold) {
        double n_r_symmetric = 1.0;

        if (ctx.debug_level >= 1) {
            outfile->Printf("\n  === RexSolver(2,2): Symmetry Detected ===\n");
            outfile->Printf("  |E[0] - E[1]| = %.2e < %.2e (threshold)\n", E_asymmetry, symmetry_threshold);
            outfile->Printf("  Setting n_r = 1.0 (symmetric biradical solution)\n");
        }

        // Apply FON change limiting even for symmetric solution
        double delta_from_prev = n_r_symmetric - prev_n_r_;
        if (std::abs(delta_from_prev) > max_delta_) {
            n_r_symmetric = prev_n_r_ + std::copysign(max_delta_, delta_from_prev);
            n_r_symmetric = std::clamp(n_r_symmetric, 0.0, 2.0);
            if (ctx.debug_level >= 1) {
                outfile->Printf("  FON change limited: 1.0 -> %.6f\n", n_r_symmetric);
            }
        }

        pair_.set_fon(n_r_symmetric);
        prev_n_r_ = n_r_symmetric;

        if (ctx.debug_level >= 1) {
            double E_SA = E_micro[0] * w_pps * n_r_symmetric / 2.0 + E_micro[1] * w_pps * (2.0 - n_r_symmetric) / 2.0 +
                          2.0 * E_micro[2] * (w_oss - 0.5 * w_pps) + 2.0 * E_micro[3] * (0.5 * w_pps - 0.5 * w_oss);
            outfile->Printf("  Final: n_r = %12.8f, n_s = %12.8f, E_SA = %20.12f\n", n_r_symmetric, 2.0 - n_r_symmetric,
                            E_SA);
        }
        return;
    }

    // Lambda to compute E_SA at given n_r
    auto compute_E_SA = [&](double nr) -> double {
        double ns = 2.0 - nr;
        double x = nr * ns;
        double f = f_interp(x);
        double C0 = w_pps * nr / 2.0;
        double C1 = w_pps * ns / 2.0;
        double C2 = w_oss - 0.5 * w_pps * f;
        double C3 = 0.5 * w_pps * f - 0.5 * w_oss;
        return C0 * E_micro[0] + C1 * E_micro[1] + 2.0 * C2 * E_micro[2] + 2.0 * C3 * E_micro[3];
    };

    // Multi-start optimization to find the global minimum
    std::vector<double> start_points = {n_r_current, 0.5, 1.0, 1.5};

    double best_n_r = n_r_current;
    double best_E_SA = compute_E_SA(n_r_current);

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === RexSolver(2,2): Phase 2 (FON optimization) ===\n");
        outfile->Printf("  E_micro: [0]=%.8f, [1]=%.8f, [2]=%.8f, [3]=%.8f\n", E_micro[0], E_micro[1], E_micro[2],
                        E_micro[3]);
        outfile->Printf("  prev_n_r = %.6f, max_delta = %.4f\n", prev_n_r_, max_delta_);
    }

    for (double n_r_start : start_points) {
        double n_r = n_r_start;
        double n_s = 2.0 - n_r;

        if (ctx.debug_level >= 1) {
            outfile->Printf("  Starting from: n_r=%10.6f, n_s=%10.6f\n", n_r, n_s);
        }

        for (int iter = 0; iter < max_iter; ++iter) {
            n_s = 2.0 - n_r;

            // Interpolating function and derivatives at x = n_r*n_s
            double x = n_r * n_s;
            double f = f_interp(x);
            double df_dx = reks::df_interp(x);
            double d2f_dx2 = reks::d2f_interp(x);

            // Chain rule: df/dn_r = (df/dx) * (dx/dn_r) = (df/dx) * (n_s - n_r)
            double dx_dnr = n_s - n_r;
            double df_dnr = df_dx * dx_dnr;
            double d2f_dnr2 = d2f_dx2 * dx_dnr * dx_dnr - 2.0 * df_dx;

            // Compute C_L at current n_r
            double C0 = w_pps * n_r / 2.0;
            double C1 = w_pps * n_s / 2.0;
            double C2 = w_oss - 0.5 * w_pps * f;
            double C3 = 0.5 * w_pps * f - 0.5 * w_oss;

            double E_SA_current = C0 * E_micro[0] + C1 * E_micro[1] + 2.0 * C2 * E_micro[2] + 2.0 * C3 * E_micro[3];

            // Energy gradient and Hessian
            double dE_dnr = (w_pps / 2.0) * (E_micro[0] - E_micro[1]) + w_pps * df_dnr * (E_micro[3] - E_micro[2]);
            double d2E_dnr2 = w_pps * d2f_dnr2 * (E_micro[3] - E_micro[2]);

            // Newton-Raphson step
            double delta = reks::compute_newton_step_1d(dE_dnr, d2E_dnr2, max_step);

            // Update n_r with bounds [0.0, 2.0]
            double n_r_new = std::clamp(n_r + delta, 0.0, 2.0);
            delta = n_r_new - n_r;
            n_r = n_r_new;

            if (ctx.debug_level >= 2) {
                outfile->Printf("    iter %2d: n_r=%.6f E=%.10f dE=%.2e d2E=%.2e delta=%.6f\n", iter, n_r, E_SA_current,
                                dE_dnr, d2E_dnr2, delta);
            }

            // Convergence check
            if (std::abs(delta) < tol) {
                break;
            }
        }

        // Check if this starting point gave better result
        double E_SA_final = compute_E_SA(n_r);
        if (E_SA_final < best_E_SA) {
            best_E_SA = E_SA_final;
            best_n_r = n_r;
        }

        if (ctx.debug_level >= 1) {
            outfile->Printf("  Result: n_r=%.8f, E_SA=%.10f\n", n_r, E_SA_final);
        }
    }

    // =========================================================================
    // Apply FON change limiting for DIIS stability
    // =========================================================================
    double delta_from_prev = best_n_r - prev_n_r_;

    if (std::abs(delta_from_prev) > max_delta_) {
        double limited_n_r = prev_n_r_ + std::copysign(max_delta_, delta_from_prev);
        limited_n_r = std::clamp(limited_n_r, 0.0, 2.0);

        if (ctx.debug_level >= 1) {
            outfile->Printf("  FON change limited: %.6f -> %.6f (delta %.4f -> %.4f)\n", best_n_r, limited_n_r,
                            delta_from_prev, limited_n_r - prev_n_r_);
        }

        best_n_r = limited_n_r;
        best_E_SA = compute_E_SA(best_n_r);
    }

    // Update FON
    pair_.set_fon(best_n_r);
    prev_n_r_ = best_n_r;

    if (ctx.debug_level >= 1) {
        outfile->Printf("  Final: n_r = %12.8f, n_s = %12.8f, E_SA = %20.12f\n", pair_.fon_p, pair_.fon_q, best_E_SA);
    }
}

// ---------------------------------------------------------------------------
// Fock coupling: SA-microstate -> coupling Fock matrix (REKS(2,2))
// ---------------------------------------------------------------------------

void REKS22Space::print_si_results(const std::vector<double>& E_micro, const SIResult& /*si_result*/) const {
    // Compute 2SI-2SA energies
    double Wrs = lagrangians_[0];
    auto si2 = compute_SI_energies(E_micro, Wrs, 2);

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                    SI-SA-REKS State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal elements
    outfile->Printf("\n  Diagonal State Energies:\n");
    outfile->Printf("    E_PPS (Perfectly Paired Singlet)  = %20.12f Ha\n", si2.E_PPS);
    outfile->Printf("    E_OSS (Open-Shell Singlet)        = %20.12f Ha\n", si2.E_OSS);
    if (E_micro.size() > 3) {
        outfile->Printf("    Triplet                           = %20.12f Ha\n", E_micro[3]);
    }

    // Off-diagonal coupling
    outfile->Printf("\n  Off-diagonal Coupling:\n");
    outfile->Printf("    Wrs (Lagrange multiplier)         = %20.12f Ha\n", Wrs);
    outfile->Printf("    H_12 = Wrs*(sqrt(n_r)-sqrt(n_s))*sqrt(2) = %20.12f Ha\n", si2.H_12);

    // 2SI-2SA eigenvalues
    outfile->Printf("\n  2SI-2SA-REKS State Energies:\n");
    outfile->Printf("    %-20s %22s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS");
    outfile->Printf("    %s\n", std::string(70, '-').c_str());
    for (int i = 0; i < 2; ++i) {
        outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f\n", i, si2.energies[i], si2.coeffs[i * 2 + 0],
                        si2.coeffs[i * 2 + 1]);
    }

    // Excitation energy
    if (si2.energies.size() >= 2) {
        double excitation_eV = (si2.energies[1] - si2.energies[0]) * 27.211386;
        outfile->Printf("\n  S0 -> S1 Excitation Energy:\n");
        outfile->Printf("    Delta E = %20.12f Ha = %12.6f eV\n", si2.energies[1] - si2.energies[0], excitation_eV);
    }

    // 3SI-2SA energies
    auto si3 = compute_SI_energies(E_micro, Wrs, 3);

    outfile->Printf("\n  3SI-2SA-REKS State Energies:\n");
    outfile->Printf("    E_DES (Doubly Excited Singlet)    = %20.12f Ha\n", si3.E_DES);
    outfile->Printf("    H_23 = Wrs*(sqrt(n_r)+sqrt(n_s))*sqrt(2) = %20.12f Ha\n", si3.H_23);
    outfile->Printf("\n    %-20s %22s %14s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS", "C_DES");
    outfile->Printf("    %s\n", std::string(84, '-').c_str());
    for (int i = 0; i < 3; ++i) {
        outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f %14.8f\n", i, si3.energies[i],
                        si3.coeffs[i * 3 + 0], si3.coeffs[i * 3 + 1], si3.coeffs[i * 3 + 2]);
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks

// ============================================================================
// REKS SCF Engine: REKS(2,2)-specific methods
// ============================================================================

namespace scf {}  // namespace scf
}  // namespace psi
