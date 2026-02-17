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
    return compute_config_energy(C_L, E_micro, get_symmetry_factors());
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
    auto factors = get_symmetry_factors();
    std::vector<double> grad(np);
    for (int p = 0; p < np; ++p) {
        std::vector<double> dC(n_microstates()), d2C(n_microstates());
        compute_weight_derivs(dC, d2C, p);
        grad[p] = compute_config_energy(dC, E_micro, factors);
    }
    return grad;
}

std::vector<double> REKSActiveSpace::compute_energy_hessian(
    const std::vector<double>& E_micro,
    const std::vector<double>& /*C_L*/) const {
    int np = n_pairs();
    auto factors = get_symmetry_factors();
    std::vector<double> H(np * np, 0.0);
    // Diagonal: d2E/dn_p^2
    for (int p = 0; p < np; ++p) {
        std::vector<double> dC(n_microstates()), d2C(n_microstates());
        compute_weight_derivs(dC, d2C, p);
        H[p * np + p] = compute_config_energy(d2C, E_micro, factors);
    }
    // Off-diagonal: d2E/(dn_i dn_j)
    for (int i = 0; i < np; ++i) {
        for (int j = i + 1; j < np; ++j) {
            std::vector<double> d2C_mixed(n_microstates());
            compute_weight_mixed_derivs(i, j, d2C_mixed);
            double H_ij = compute_config_energy(d2C_mixed, E_micro, factors);
            H[i * np + j] = H_ij;
            H[j * np + i] = H_ij;
        }
    }
    return H;
}

}  // namespace reks
}  // namespace psi
