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
 * Contains:
 * - REKSActiveSpace factory methods
 * - REKSActiveSpace base class helpers (SA/SI split)
 *
 * Active space implementations are in separate files:
 * - reks22_scf.cc: REKS22Space (2 electrons in 2 orbitals)
 * - reks44_scf.cc: REKS44Space (4 electrons in 4 orbitals)
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// ============================================================================
// Factory Methods
// ============================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_2_2(double w_pps) {
    return std::make_unique<REKS22Space>(w_pps);
}

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_4_4(double w_pps) {
    return std::make_unique<REKS44Space>(w_pps);
}

// ============================================================================
// REKSActiveSpace Base Class: SA/SI Split
// ============================================================================

std::vector<int> REKSActiveSpace::sa_base_patterns() const {
    // Collect unique base density patterns used by SA microstates (L=0..n_sa-1).
    // Uses std::set for automatic sorting and deduplication.
    std::set<int> patterns;
    int n_sa = n_sa_microstates();
    for (int L = 0; L < n_sa; ++L) {
        patterns.insert(get_alpha_base_idx(L));
        patterns.insert(get_beta_base_idx(L));
    }
    return {patterns.begin(), patterns.end()};
}

int REKSActiveSpace::sa_pattern_to_jk(int pattern) const {
    if (!sa_jk_map_initialized_) {
        sa_jk_map_.assign(n_base_densities(), -1);
        auto pats = sa_base_patterns();
        for (int i = 0; i < static_cast<int>(pats.size()); ++i) {
            sa_jk_map_[pats[i]] = i;
        }
        sa_jk_map_initialized_ = true;
    }
    if (pattern < 0 || pattern >= static_cast<int>(sa_jk_map_.size())) return -1;
    return sa_jk_map_[pattern];
}


// ============================================================================
// REKSActiveSpace: compute_weights / compute_weight_derivs (generic SA combination)
// ============================================================================

void REKSActiveSpace::compute_weights(std::vector<double>& C_L) const {
    const int n_micro = n_microstates();
    C_L.assign(n_micro, 0.0);

    std::vector<double> C_K(n_micro);
    for (int K = 0; K < n_sa_configs(); ++K) {
        compute_config_weights(K, C_K);
        double w_K = sa_config_weight(K);
        for (int L = 0; L < n_micro; ++L) {
            C_L[L] += w_K * C_K[L];
        }
    }
}

void REKSActiveSpace::compute_weight_derivs(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    const int n_micro = n_microstates();
    dC_dfon.assign(n_micro, 0.0);
    d2C_dfon2.assign(n_micro, 0.0);

    std::vector<double> dC_K(n_micro), d2C_K(n_micro);
    for (int K = 0; K < n_sa_configs(); ++K) {
        compute_config_weight_derivs(K, pair_idx, dC_K, d2C_K);
        double w_K = sa_config_weight(K);
        for (int L = 0; L < n_micro; ++L) {
            dC_dfon[L] += w_K * dC_K[L];
            d2C_dfon2[L] += w_K * d2C_K[L];
        }
    }
}

// ============================================================================
// REKSActiveSpace: fock_sa_to_macro (generic for any n_orbitals)
// ============================================================================

void REKSActiveSpace::fock_sa_to_macro(
    int L, double Cl,
    double** Fa, double** Fb,
    double** Freks,
    const std::vector<int>& active_mo,
    int Ncore, int N) {

    const int n_active = n_orbitals();
    const auto& micro = microstate(L);

    // Build per-orbital data
    std::vector<int> act(n_active);
    std::vector<int> n_alpha(n_active), n_beta(n_active);
    std::vector<double> f_eff(n_active), W_diag_a(n_active), W_diag_b(n_active);

    int last_active = 0;
    for (int i = 0; i < n_active; ++i) {
        act[i] = active_mo[i];
        n_alpha[i] = micro.alpha[i];
        n_beta[i] = micro.beta[i];
        f_eff[i] = get_effective_fon(i);

        W_diag_a[i] = (f_eff[i] > constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
        W_diag_b[i] = (f_eff[i] > constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_beta[i] / f_eff[i] : 0.0;

        if (act[i] > last_active) last_active = act[i];
    }

    double Wc = 0.5 * Cl;

    // Core-core block
    for (int i = 0; i < Ncore; ++i) {
        for (int j = i; j < Ncore; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Virtual-virtual block
    for (int i = last_active + 1; i < N; ++i) {
        for (int j = i; j < N; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Core-virtual block
    for (int i = 0; i < Ncore; ++i) {
        for (int j = last_active + 1; j < N; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Active diagonal blocks
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        Freks[ai][ai] += W_diag_a[i] * Fa[ai][ai] + W_diag_b[i] * Fb[ai][ai];
    }

    // Core-active coupling
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        double omf = 1.0 - f_eff[i];
        double Wca_a = (omf > constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
        double Wca_b = (omf > constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_beta[i]) / omf : 0.0;

        for (int c = 0; c < Ncore; ++c) {
            Freks[c][ai] += Wca_a * Fa[c][ai] + Wca_b * Fb[c][ai];
        }
    }

    // Active-virtual coupling
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        for (int v = last_active + 1; v < N; ++v) {
            Freks[ai][v] += W_diag_a[i] * Fa[ai][v] + W_diag_b[i] * Fb[ai][v];
        }
    }

    // Active-active coupling for all pairs (i,j) with i < j
    for (int i = 0; i < n_active; ++i) {
        for (int j = i + 1; j < n_active; ++j) {
            int ai = act[i];
            int aj = act[j];
            int sign_ij = (f_eff[i] > f_eff[j]) ? 1 : ((f_eff[i] < f_eff[j]) ? -1 : 0);
            double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
            double Wij_b = Cl * (n_beta[i] - n_beta[j]) * sign_ij;
            Freks[ai][aj] += Wij_a * Fa[ai][aj] + Wij_b * Fb[ai][aj];
        }
    }

    // Accumulate Lagrange multipliers for SI
    const auto& pairs = get_lagrangian_pairs();
    for (size_t p = 0; p < pairs.size(); ++p) {
        int ai = act[pairs[p].orb_from];
        int aj = act[pairs[p].orb_to];
        lagrangians_[p] += Cl * (n_alpha[pairs[p].orb_from] * Fa[ai][aj]
                                + n_beta[pairs[p].orb_from] * Fb[ai][aj]);
    }
}

// ============================================================================
// REKSActiveSpace: build_fon_objective (utility for FON solver wiring)
// ============================================================================

FONObjective REKSActiveSpace::build_fon_objective(const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = n_pairs();
    obj.energy = [this, &E_micro](const std::vector<double>& fon) {
        set_fon_vector(fon);
        return compute_target_energy(E_micro);
    };
    obj.gradient = [this, &E_micro](const std::vector<double>& fon) {
        set_fon_vector(fon);
        return compute_target_gradient(E_micro);
    };
    obj.hessian = [this, &E_micro](const std::vector<double>& fon) {
        set_fon_vector(fon);
        return compute_target_hessian(E_micro);
    };
    return obj;
}

// ============================================================================
// REKSActiveSpace: apply_fon_limiting
// ============================================================================

bool REKSActiveSpace::apply_fon_limiting(std::vector<double>& fon,
                                          const std::vector<double>& prev_fon,
                                          double max_delta) const {
    bool limited = false;
    for (int p = 0; p < n_pairs(); ++p) {
        double delta = fon[p] - prev_fon[p];
        if (std::abs(delta) > max_delta) {
            fon[p] = prev_fon[p] + std::copysign(max_delta, delta);
            fon[p] = std::clamp(fon[p], 0.0, 2.0);
            limited = true;
        }
    }
    return limited;
}

// ============================================================================
// REKSActiveSpace: apply_orbital_swaps
// ============================================================================

void REKSActiveSpace::apply_orbital_swaps(std::vector<double>& fon) {
    const double swap_tol = 1.0 - 1e-4;
    for (int p = 0; p < n_pairs(); ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_pair_fon(p, fon[p]);
            needs_orbital_swap_[p] = true;
        }
    }
}

// ============================================================================
// REKSActiveSpace: compute_weight_mixed_derivs (generic SA combination)
// ============================================================================

void REKSActiveSpace::compute_weight_mixed_derivs(int pair_i, int pair_j,
    std::vector<double>& d2C_mixed) const {
    const int n_micro = n_microstates();
    d2C_mixed.assign(n_micro, 0.0);
    std::vector<double> d2C_K(n_micro);
    for (int K = 0; K < n_sa_configs(); ++K) {
        compute_config_weight_mixed_derivs(K, pair_i, pair_j, d2C_K);
        double w_K = sa_config_weight(K);
        for (int L = 0; L < n_micro; ++L) {
            d2C_mixed[L] += w_K * d2C_K[L];
        }
    }
}

// ============================================================================
// REKSActiveSpace: compute_target_* (E_SA target for all REKS(N,N))
// ============================================================================

double REKSActiveSpace::compute_target_energy(const std::vector<double>& E_micro) const {
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_config_energy(C_L, E_micro);
}

std::vector<double> REKSActiveSpace::compute_target_gradient(const std::vector<double>& E_micro) const {
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_energy_gradient(E_micro, C_L);
}

std::vector<double> REKSActiveSpace::compute_target_hessian(const std::vector<double>& E_micro) const {
    std::vector<double> C_L;
    compute_weights(C_L);
    return compute_energy_hessian(E_micro, C_L);
}

// ============================================================================
// REKSActiveSpace: compute_energy_gradient / compute_energy_hessian (defaults)
// ============================================================================

std::vector<double> REKSActiveSpace::compute_energy_gradient(
    const std::vector<double>& E_micro,
    const std::vector<double>& /*C_L*/) const {
    int np = n_pairs();
    std::vector<double> grad(np);
    for (int p = 0; p < np; ++p) {
        std::vector<double> dC(n_microstates()), d2C(n_microstates());
        compute_weight_derivs(dC, d2C, p);
        grad[p] = compute_config_energy(dC, E_micro);
    }
    return grad;
}

std::vector<double> REKSActiveSpace::compute_energy_hessian(
    const std::vector<double>& E_micro,
    const std::vector<double>& /*C_L*/) const {
    int np = n_pairs();
    std::vector<double> H(np * np, 0.0);
    // Diagonal: d2E/dn_p^2
    for (int p = 0; p < np; ++p) {
        std::vector<double> dC(n_microstates()), d2C(n_microstates());
        compute_weight_derivs(dC, d2C, p);
        H[p * np + p] = compute_config_energy(d2C, E_micro);
    }
    // Off-diagonal: d2E/(dn_i dn_j)
    for (int i = 0; i < np; ++i) {
        for (int j = i + 1; j < np; ++j) {
            std::vector<double> d2C_mixed(n_microstates());
            compute_weight_mixed_derivs(i, j, d2C_mixed);
            double H_ij = compute_config_energy(d2C_mixed, E_micro);
            H[i * np + j] = H_ij;
            H[j * np + i] = H_ij;
        }
    }
    return H;
}

// ============================================================================
// REKSActiveSpace: FON Solver State Initialization
// ============================================================================

void REKSActiveSpace::init_fon_solver_state() {
    int np = n_pairs();
    initial_fon_.assign(np, -1.0);
    prev_fon_.assign(np, 1.0);
    prev_prev_fon_.assign(np, 1.0);
    prev_pre_swap_fon_.assign(np, 1.0);
    prev_prev_pre_swap_fon_.assign(np, 1.0);
    fon_initialized_ = false;
    fon_oscillation_count_ = 0;
    fon_oscillation_frozen_ = false;
    trust_radius_ = constants::TR_DELTA_INIT;
}

// ============================================================================
// REKSActiveSpace: configure_fon_solver (common params)
// ============================================================================

void REKSActiveSpace::configure_fon_solver(const FONSolverConfig& config) {
    solver_level_ = config.solver_level;
    freeze_iters_ = config.freeze_iters;
    init_delay_ = config.init_delay;
    max_delta_ = config.max_delta;
    branch_criterion_ = config.branch_criterion;
    energy_tolerance_ = config.energy_tolerance;
    if (!config.initial_fons.empty()) {
        initial_fon_ = config.initial_fons;
    } else {
        std::fill(initial_fon_.begin(), initial_fon_.end(), -1.0);
    }
}

// ============================================================================
// REKSActiveSpace: Default virtual hook implementations
// ============================================================================

std::vector<double> REKSActiveSpace::initialize_fon_from_ci(
    const std::vector<double>& E_micro, int debug_level) const {
    // GVB-PP CI Hamiltonian diagonalization for FON initial estimate.
    // For P pairs, builds 2^P x 2^P matrix from CS microstate energies (diagonal)
    // and OS energy differences (off-diagonal coupling). Diagonalizes to extract
    // FON from the ground state eigenvector.

    const int P = n_pairs();
    const int N = 1 << P;  // 2^P CS microstates expected

    // Step 1: Find CS microstates and their pair-occupation binary vectors.
    // bit[k]=1 means pair k's anti-bonding orbital (q) is occupied.
    std::vector<int> cs_indices;
    std::vector<std::vector<int>> cs_bits;
    cs_indices.reserve(N);
    cs_bits.reserve(N);

    for (int L = 0; L < n_microstates(); L++) {
        if (!microstate(L).is_closed_shell()) continue;
        std::vector<int> bits(P);
        for (int k = 0; k < P; k++) {
            bits[k] = (microstate(L).alpha[pair(k).q] == 1) ? 1 : 0;
        }
        cs_indices.push_back(L);
        cs_bits.push_back(std::move(bits));
    }

    if (static_cast<int>(cs_indices.size()) != N) {
        outfile->Printf("  [CI-INIT] Expected %d CS microstates, found %zu; returning FON=1.0\n",
                        N, cs_indices.size());
        return std::vector<double>(P, 1.0);
    }

    // Step 2: Find coupling OS microstates per pair.
    // For pair k: two OS microstates where pair k is open-shell and all other
    // pairs are in bonding state. Distinguished by Sz: 0 (mixed) vs 1 (parallel).
    auto matches_coupling_pattern = [&](int L, int k) -> bool {
        const auto& ms = microstate(L);
        // Pair k must be open-shell: 1 electron on p, 1 on q
        if (ms.alpha[pair(k).p] != 1) return false;
        if (ms.alpha[pair(k).q] + ms.beta[pair(k).q] != 1) return false;
        // All spectator pairs j!=k must be in bonding state: p doubly occupied, q empty
        for (int j = 0; j < P; j++) {
            if (j == k) continue;
            if (ms.occupation(pair(j).p) != 2) return false;
            if (ms.occupation(pair(j).q) != 0) return false;
        }
        return true;
    };

    std::vector<double> couplings(P, 0.0);
    for (int k = 0; k < P; k++) {
        int Sz0_L = -1, Sz1_L = -1;
        for (int L = 0; L < n_microstates(); L++) {
            if (microstate(L).is_closed_shell()) continue;
            if (!matches_coupling_pattern(L, k)) continue;
            double sz = microstate(L).Sz();
            if (std::fabs(sz) < 0.01) Sz0_L = L;
            if (std::fabs(sz - 1.0) < 0.01) Sz1_L = L;
        }
        if (Sz0_L < 0 || Sz1_L < 0) {
            outfile->Printf("  [CI-INIT] Missing coupling microstates for pair %d\n", k);
        } else {
            couplings[k] = E_micro[Sz0_L] - E_micro[Sz1_L];
        }
    }

    // Step 3: Coupling threshold check
    const double coupling_threshold = 1.0e-8;
    std::vector<bool> fix_pair(P, false);
    bool all_weak = true;
    for (int k = 0; k < P; k++) {
        fix_pair[k] = (std::fabs(couplings[k]) <= coupling_threshold);
        if (!fix_pair[k]) all_weak = false;
    }
    if (all_weak) return std::vector<double>(P, 2.0);

    // Step 4: Build 2^P x 2^P Hamiltonian (column-major for LAPACK)
    std::vector<double> H(N * N, 0.0);
    for (int i = 0; i < N; i++) {
        H[i + N * i] = E_micro[cs_indices[i]];  // diagonal
        for (int j = i + 1; j < N; j++) {
            int diff_pair = -1, n_diff = 0;
            for (int k = 0; k < P; k++) {
                if (cs_bits[i][k] != cs_bits[j][k]) {
                    diff_pair = k;
                    n_diff++;
                }
            }
            if (n_diff == 1) {
                H[j + N * i] = couplings[diff_pair];
                H[i + N * j] = couplings[diff_pair];
            }
        }
    }

    // Step 5: Diagonalize
    std::vector<double> w(N);
    int lwork = std::max(3 * N - 1, 1);
    std::vector<double> work(lwork);
    int info = C_DSYEV('V', 'L', N, H.data(), N, w.data(), work.data(), lwork);
    if (info != 0) {
        outfile->Printf("  [CI-INIT] dsyev failed (info=%d), returning FON=1.0\n", info);
        return std::vector<double>(P, 1.0);
    }

    // Step 6: Extract FON from ground state eigenvector (column 0)
    std::vector<double> fon(P);
    for (int k = 0; k < P; k++) {
        double sum_sq = 0.0;
        for (int i = 0; i < N; i++) {
            if (microstate(cs_indices[i]).alpha[pair(k).p] == 1) {
                sum_sq += H[i] * H[i];  // ground state eigenvector component
            }
        }
        fon[k] = 2.0 * sum_sq;
    }

    // Step 7: Apply fixes and clamping
    const double boundary_eps = 1.0e-9;
    for (int k = 0; k < P; k++) {
        if (fix_pair[k]) fon[k] = 2.0;
        fon[k] = std::clamp(fon[k], boundary_eps, 2.0 - boundary_eps);
    }

    if (debug_level >= 1) {
        outfile->Printf("  [CI-INIT] CS energies:");
        for (int i = 0; i < N; i++) outfile->Printf(" %.6f", E_micro[cs_indices[i]]);
        outfile->Printf("\n");
        outfile->Printf("  [CI-INIT] Couplings:");
        for (int k = 0; k < P; k++) outfile->Printf(" %.6f", couplings[k]);
        outfile->Printf(" -> FON:");
        for (int k = 0; k < P; k++) outfile->Printf(" %.6f", fon[k]);
        outfile->Printf("\n");
    }

    return fon;
}

std::vector<bool> REKSActiveSpace::detect_fon_symmetry(
    const std::vector<double>& E_micro) const {
    const double threshold = 1.0e-3;
    std::vector<bool> result;
    for (const auto& pair : pairs_) {
        double sum_p = 0.0, sum_q = 0.0;
        for (int L = 0; L < n_sa_microstates(); ++L) {
            const auto& ms = microstate(L);
            if (ms.alpha != ms.beta) continue;  // skip open-shell
            if (ms.alpha[pair.p] == 1 && ms.alpha[pair.q] == 0) sum_p += E_micro[L];
            if (ms.alpha[pair.q] == 1 && ms.alpha[pair.p] == 0) sum_q += E_micro[L];
        }
        result.push_back(std::abs(sum_p - sum_q) < threshold);
    }
    return result;
}

void REKSActiveSpace::optimize_config_fons(
    const std::vector<double>& E_micro, const FONSolverContext& ctx) {
    optimize_config_fon_range(E_micro, 0, n_sa_configs(),
                              Config1DNR::scf_embedded_preset("", ctx.debug_level),
                              ctx.debug_level);
}

void REKSActiveSpace::optimize_inter_pair_fons(
    const std::vector<double>& E_micro, int debug_level) {
    if (inter_pair_fons_optimized_) return;
    optimize_config_fon_range(E_micro, n_sa_configs(), n_configs(),
                              Config1DNR::post_scf_preset(),
                              debug_level);
    inter_pair_fons_optimized_ = true;
}

void REKSActiveSpace::optimize_config_fon_range(
    const std::vector<double>& E_micro, int K_begin, int K_end,
    const Config1DNR& preset, int debug_level) {
    for (int K = K_begin; K < K_end; ++K) {
        double fon = get_config_fon(K);
        if (fon < 0.0) continue;

        double fon_opt = optimize_1d_config_fon(
            fon,
            [this, K](double f) { set_config_fon(K, f); },
            [this, K, &E_micro]() {
                std::vector<double> dC(n_microstates()), d2C(n_microstates());
                compute_config_fon_derivs(K, dC, d2C);
                return compute_config_energy(dC, E_micro);
            },
            [this, K, &E_micro]() {
                std::vector<double> dC(n_microstates()), d2C(n_microstates());
                compute_config_fon_derivs(K, dC, d2C);
                return compute_config_energy(d2C, E_micro);
            },
            preset);

        if (debug_level >= 1) {
            outfile->Printf("    Config %d: FON %.6f -> %.6f, E = %.10f\n",
                            K, fon, fon_opt, compute_energy_for_config(K, E_micro));
        }
    }
}

// ============================================================================
// REKSActiveSpace: Unified solve_fon
// ============================================================================

void REKSActiveSpace::solve_fon(const std::vector<double>& E_micro,
                                 const FONSolverContext& ctx) {
    int np = n_pairs();

    // --- Lazy init of state vectors ---
    if (prev_fon_.empty()) init_fon_solver_state();

    std::vector<double> fon = get_fon_vector();

    // Reset diagnostics for this iteration
    fon_diagnostics_.reset();

    // =========================================================================
    // INIT (once, after init_delay_ iterations)
    // =========================================================================
    if (!fon_initialized_) {
        if (ctx.scf_iteration < init_delay_) {
            // Pre-init: keep FON at default=1.0
            for (int p = 0; p < np; ++p) set_pair_fon(p, 1.0);
            return;
        }

        // Check for user-provided initial FON
        bool has_user_initial = true;
        for (int p = 0; p < np; ++p) {
            if (initial_fon_[p] < 0.0) { has_user_initial = false; break; }
        }

        if (has_user_initial) {
            set_fon_vector(initial_fon_);
            fon = initial_fon_;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [FON-INIT] Using user-provided initial FON: (");
                for (int p = 0; p < np; ++p)
                    outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
                outfile->Printf(")\n");
            }
        } else {
            auto ci_fon = initialize_fon_from_ci(E_micro, ctx.debug_level);
            set_fon_vector(ci_fon);
            fon = ci_fon;

            outfile->Printf("\n  [FON-INIT] CI initialization: FON = [");
            for (size_t p = 0; p < ci_fon.size(); ++p) {
                outfile->Printf("%.6f%s", ci_fon[p], p + 1 < ci_fon.size() ? ", " : "");
            }
            outfile->Printf("]\n");
        }

        prev_fon_ = fon;
        fon_initialized_ = true;
    }

    // =========================================================================
    // Phase 1: Freeze FON for initial iterations
    // =========================================================================
    if (ctx.scf_iteration < freeze_iters_) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("\n  === FON Solver: Phase 1 (FON frozen) ===\n");
            outfile->Printf("  Iteration %d < %d: keeping FON frozen\n",
                            ctx.scf_iteration, freeze_iters_);
        }
        prev_fon_ = get_fon_vector();
        return;
    }

    // =========================================================================
    // Oscillation frozen: skip optimization
    // =========================================================================
    if (fon_oscillation_frozen_) {
        if (ctx.debug_level >= 1) {
            outfile->Printf("  FON frozen (oscillation), skipping.\n");
        }
        return;
    }

    // =========================================================================
    // Symmetry Detection (per pair)
    // =========================================================================
    auto pair_symmetric = detect_fon_symmetry(E_micro);

    bool all_symmetric = true;
    for (int p = 0; p < np; ++p) {
        if (pair_symmetric[p]) {
            double target = 1.0;
            double delta = target - prev_fon_[p];
            if (std::abs(delta) > max_delta_) {
                target = prev_fon_[p] + std::copysign(max_delta_, delta);
                target = std::clamp(target, 0.0, 2.0);
            }
            fon[p] = target;
            set_pair_fon(p, fon[p]);
            prev_fon_[p] = fon[p];

            if (ctx.debug_level >= 1) {
                outfile->Printf("  [Symmetry] Pair %d symmetric, driving FON -> %.6f\n", p, fon[p]);
            }
        } else {
            all_symmetric = false;
        }
    }

    if (all_symmetric) {
        if (ctx.debug_level >= 1) {
            double E_SA = compute_target_energy(E_micro);
            outfile->Printf("  All pairs symmetric, E_SA = %20.12f\n", E_SA);
        }
        // Fill diagnostics for symmetric path
        fill_fon_diagnostics(E_micro, pair_symmetric, false);
        return;
    }

    // =========================================================================
    // TR Optimization
    // =========================================================================
    auto obj = build_fon_objective(E_micro);
    TrustRegionFONSolver solver(np);

    if (solver_level_ >= 2) {
        // Single-start TR with persistent trust_radius
        TRSolverConfig config;
        config.gradient_tol = constants::FON_TOL;
        config.initial_trust_radius = constants::TR_DELTA_INIT;
        config.debug_level = ctx.debug_level;

        auto result = solver.optimize(obj, fon, config);
        fon = result.fon;
        trust_radius_ = solver.trust_radius();

        if (ctx.debug_level >= 1) {
            outfile->Printf("  [TR] Single-start: FON=(");
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
            outfile->Printf("), E=%.10f, iters=%d, TR=%.4f\n",
                            result.energy, result.iterations, trust_radius_);
        }
    } else {
        // Multi-start TR
        TRSolverConfig config;
        config.gradient_tol = constants::FON_TOL;
        config.debug_level = 0;  // quiet inner solvers

        auto ci_fon = initialize_fon_from_ci(E_micro, 0);
        auto starts = generate_multistart_grid(np, fon, ci_fon);
        auto results = solver.optimize_multi_start(obj, starts, config);
        auto selected = select_best_solution(results, prev_fon_,
                                              branch_criterion_, energy_tolerance_);
        fon = selected.fon;

        if (ctx.debug_level >= 1) {
            outfile->Printf("  [multi-start] %zu starts -> selected: FON=(", starts.size());
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
            outfile->Printf("), E=%.10f\n", selected.energy);
        }
    }

    set_fon_vector(fon);

    // =========================================================================
    // Post-optimization: limiting + orbital swaps
    // =========================================================================
    std::vector<double> pre_swap_fon = fon;
    std::vector<double> saved_prev_fon = prev_fon_;

    bool limited = apply_fon_limiting(fon, saved_prev_fon, max_delta_);
    if (limited) {
        set_fon_vector(fon);
        if (ctx.debug_level >= 1) {
            outfile->Printf("  [FON-LIMIT] limited to (");
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
            outfile->Printf(")\n");
        }
    }

    apply_orbital_swaps(fon);
    if (ctx.debug_level >= 1) {
        for (int p = 0; p < np; ++p) {
            if (needs_orbital_swap_[p])
                outfile->Printf("  [Orbital swap] pair %d FON < 1.0, FON -> %.6f\n", p, fon[p]);
        }
    }

    // =========================================================================
    // Oscillation Detection (multi-start only)
    // =========================================================================
    if (solver_level_ <= 1) {
        const double oscillation_threshold = 0.15;

        if (ctx.scf_iteration >= 5 && !fon_oscillation_frozen_) {
            bool oscillation_detected = false;
            for (int p = 0; p < np; ++p) {
                double diff_2ago = std::abs(pre_swap_fon[p] - prev_prev_pre_swap_fon_[p]);
                double diff_1ago = std::abs(pre_swap_fon[p] - prev_pre_swap_fon_[p]);
                if (diff_2ago < oscillation_threshold && diff_1ago > oscillation_threshold * 0.5 &&
                    diff_2ago < diff_1ago * 0.4) {
                    oscillation_detected = true;
                }
            }

            if (oscillation_detected) {
                fon_oscillation_count_++;
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [oscillation] count=%d\n", fon_oscillation_count_);
                }

                if (fon_oscillation_count_ >= 3) {
                    for (int p = 0; p < np; ++p) {
                        double avg = (pre_swap_fon[p] + prev_pre_swap_fon_[p] + prev_prev_pre_swap_fon_[p]) / 3.0;
                        if (avg < 1.0 - 1e-4) avg = 2.0 - avg;
                        fon[p] = avg;
                    }
                    fon_oscillation_frozen_ = true;
                    set_fon_vector(fon);
                    if (ctx.debug_level >= 1) {
                        outfile->Printf("  [FON FROZEN] at average: (");
                        for (int p = 0; p < np; ++p)
                            outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
                        outfile->Printf(")\n");
                    }
                }
            } else {
                fon_oscillation_count_ = 0;
            }
        }
    }

    // =========================================================================
    // Update history
    // =========================================================================
    prev_prev_fon_ = saved_prev_fon;
    prev_fon_ = fon;

    prev_prev_pre_swap_fon_ = prev_pre_swap_fon_;
    prev_pre_swap_fon_ = pre_swap_fon;

    // =========================================================================
    // Per-config FON optimization (multi-start only)
    // =========================================================================
    if (solver_level_ <= 1) {
        optimize_config_fons(E_micro, ctx);
    }

    // =========================================================================
    // Fill diagnostics snapshot
    // =========================================================================
    fill_fon_diagnostics(E_micro, pair_symmetric, limited);

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === FON Solver Final: E_SA = %20.12f ===\n", fon_diagnostics_.E_SA);
    }
}

// ============================================================================
// REKSActiveSpace: fill_fon_diagnostics
// ============================================================================

void REKSActiveSpace::fill_fon_diagnostics(const std::vector<double>& E_micro,
                                            const std::vector<bool>& pair_symmetric,
                                            bool was_limited) {
    int np = n_pairs();
    fon_diagnostics_.reset();
    fon_diagnostics_.valid = true;
    fon_diagnostics_.n_pairs = np;
    fon_diagnostics_.E_SA = compute_target_energy(E_micro);
    fon_diagnostics_.trust_radius = trust_radius_;
    fon_diagnostics_.oscillation_frozen = fon_oscillation_frozen_;
    fon_diagnostics_.fon_limited = was_limited;

    auto final_fon = get_fon_vector();
    for (int p = 0; p < np && p < FONDiagnostics::MAX_PAIRS; ++p) {
        fon_diagnostics_.fon[p] = final_fon[p];
        fon_diagnostics_.symmetry_detected[p] = (p < static_cast<int>(pair_symmetric.size()))
                                                  ? pair_symmetric[p] : false;
    }

    // Compute gradient and hessian at final FON point
    auto grad = compute_target_gradient(E_micro);
    auto hess = compute_target_hessian(E_micro);
    double gnorm = 0.0;
    for (int p = 0; p < np && p < FONDiagnostics::MAX_PAIRS; ++p) {
        fon_diagnostics_.grad[p] = grad[p];
        gnorm += grad[p] * grad[p];
    }
    fon_diagnostics_.grad_norm = std::sqrt(gnorm);
    for (int i = 0; i < np * np && i < FONDiagnostics::MAX_PAIRS * FONDiagnostics::MAX_PAIRS; ++i) {
        fon_diagnostics_.hess[i] = hess[i];
    }
}

// ============================================================================
// REKSActiveSpace: compute_SI_energies (template method)
// ============================================================================

REKSActiveSpace::SIResult REKSActiveSpace::compute_SI_energies(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices) const {

    const int n = n_si_states();
    std::vector<double> H(n * n, 0.0);

    // Diagonal: config energies
    for (int K = 0; K < n; ++K) {
        H[K * n + K] = compute_energy_for_config(K, E_micro);
    }

    // Off-diagonal: per-N,N data (epsilon couplings, delta integrals)
    fill_SI_hamiltonian(H, n, E_micro, F_alpha_MO, F_beta_MO,
                        lagrangians, active_mo_indices);

    return diagonalize_hamiltonian(std::move(H), n);
}

// ============================================================================
// REKSActiveSpace: diagonalize_hamiltonian (shared SI utility)
// ============================================================================

REKSActiveSpace::SIResult REKSActiveSpace::diagonalize_hamiltonian(
    std::vector<double> H, int n) const {
    SIResult result;
    result.n_states = n;
    result.hamiltonian = H;  // save before jacobi destroys it

    std::vector<double> evals, evecs;
    jacobi_diagonalize(H.data(), n, evals, evecs);

    result.energies = std::move(evals);
    result.coeffs.resize(n * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            result.coeffs[i * n + j] = evecs[j * n + i];

    return result;
}

}  // namespace reks
}  // namespace psi
