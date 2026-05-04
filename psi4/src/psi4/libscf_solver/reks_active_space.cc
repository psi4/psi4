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
 * Active space implementations are in modular SA/SI files:
 * - reksNN_*_Xsa_scf.cc: SA modules (SCF phase only)
 * - reksNN_*_Ysi_postscf.cc: SI modules (post-SCF phase)
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"
#include <stdexcept>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <map>
#include <tuple>

namespace psi {
namespace reks {

// ============================================================================
// Factory Methods
// ============================================================================

// REKS(2,2) SA module
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks22_scheme0_spin0_2sa(double w_pps) {
    return std::make_unique<REKS22_Scheme0_Spin0_2SA>(w_pps);
}
// REKS(2,2) SI modules
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks22_scheme0_spin0_2si(double w_pps, bool include_hs) {
    return std::make_unique<REKS22_Scheme0_Spin0_2SI>(w_pps, include_hs);
}
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks22_scheme0_spin0_3si(double w_pps, bool include_hs) {
    return std::make_unique<REKS22_Scheme0_Spin0_3SI>(w_pps, include_hs);
}
// REKS(4,4) SA modules
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme0_spin0_3sa(double w_pps) {
    return std::make_unique<REKS44_Scheme0_Spin0_3SA>(w_pps);
}
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme1_spin0_3sa(double w_pps) {
    return std::make_unique<REKS44_Scheme1_Spin0_3SA>(w_pps);
}
// REKS(4,4) SI modules
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme0_spin0_9si(double w_pps, bool include_hs) {
    return std::make_unique<REKS44_Scheme0_Spin0_9SI>(w_pps, include_hs);
}
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme0_spin0_18si(double w_pps, bool include_hs) {
    return std::make_unique<REKS44_Scheme0_Spin0_18SI>(w_pps, include_hs);
}
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme1_spin0_9si(double w_pps, bool include_hs) {
    return std::make_unique<REKS44_Scheme1_Spin0_9SI>(w_pps, include_hs);
}
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme1_spin0_18si(double w_pps, bool include_hs) {
    return std::make_unique<REKS44_Scheme1_Spin0_18SI>(w_pps, include_hs);
}
// REKS(6,6) SA module
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks66_scheme0_spin0_4sa(double w_pps) {
    return std::make_unique<REKS66_Scheme0_Spin0_4SA>(w_pps);
}
// REKS(6,6) SI modules
std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks66_scheme0_spin0_27si(double w_pps, bool include_hs) {
    return std::make_unique<REKS66_Scheme0_Spin0_27SI>(w_pps, include_hs);
}

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create(int N, int M, int S, int L, int K, int G,
                                                         double w_pps, int scheme) {
    using Key = std::tuple<int,int,int,int,int,int,int>;
    using FactoryFn = std::unique_ptr<REKSActiveSpace>(*)(double, bool);

    static const std::map<Key, FactoryFn> registry = {
        //              N,M,S, L, K, G, scheme
        // REKS(2,2)
        {{2,2,0, 2, 2,2,0},   &REKSActiveSpace::reks22_scheme0_spin0_2si},
        {{2,2,0, 2, 3,2,0},   &REKSActiveSpace::reks22_scheme0_spin0_3si},
        {{2,2,0, 3, 3,2,0},   &REKSActiveSpace::reks22_scheme0_spin0_3si},
        // REKS(4,4) scheme 0
        {{4,4,0, 3, 9,2,0},   &REKSActiveSpace::reks44_scheme0_spin0_9si},
        {{4,4,0, 3,18,2,0},   &REKSActiveSpace::reks44_scheme0_spin0_18si},
        {{4,4,0, 4, 9,2,0},   &REKSActiveSpace::reks44_scheme0_spin0_9si},
        {{4,4,0, 4,18,2,0},   &REKSActiveSpace::reks44_scheme0_spin0_18si},
        // REKS(4,4) scheme 1
        {{4,4,0, 3, 9,2,1},   &REKSActiveSpace::reks44_scheme1_spin0_9si},
        {{4,4,0, 3,18,2,1},   &REKSActiveSpace::reks44_scheme1_spin0_18si},
        {{4,4,0, 4, 9,2,1},   &REKSActiveSpace::reks44_scheme1_spin0_9si},
        {{4,4,0, 4,18,2,1},   &REKSActiveSpace::reks44_scheme1_spin0_18si},
        // REKS(6,6)
        {{6,6,0, 4,27,2,0},   &REKSActiveSpace::reks66_scheme0_spin0_27si},
        {{6,6,0, 5,27,2,0},   &REKSActiveSpace::reks66_scheme0_spin0_27si},
    };

    auto it = registry.find({N, M, S, L, K, G, scheme});
    if (it == registry.end()) {
        std::string msg = "REKS: unsupported [N,M,S,L,K,G,scheme] = ["
            + std::to_string(N) + "," + std::to_string(M) + ","
            + std::to_string(S) + "," + std::to_string(L) + ","
            + std::to_string(K) + "," + std::to_string(G) + ","
            + std::to_string(scheme) + "]. Available:";
        for (const auto& [key, factory] : registry) {
            auto [n,m,s,l,k,g,sc] = key;
            msg += " [" + std::to_string(n) + "," + std::to_string(m) + ","
                + std::to_string(s) + "," + std::to_string(l) + ","
                + std::to_string(k) + "," + std::to_string(g) + ","
                + std::to_string(sc) + "]";
        }
        throw PSIEXCEPTION(msg);
    }

    bool include_hs = (L > M / 2 + 1);
    auto space = it->second(w_pps, include_hs);
    space->scheme_ = scheme;
    return space;
}

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_sa(int N, int M, int S, int L,
                                                            double w_pps, int scheme,
                                                            bool include_hs) {
    if (N == 2 && M == 2 && S == 0 && scheme == 0) {
        return std::make_unique<REKS22_Scheme0_Spin0_2SA>(w_pps, include_hs);
    }
    if (N == 4 && M == 4 && S == 0 && scheme == 0) {
        return std::make_unique<REKS44_Scheme0_Spin0_3SA>(w_pps, include_hs);
    }
    if (N == 4 && M == 4 && S == 0 && scheme == 1) {
        return std::make_unique<REKS44_Scheme1_Spin0_3SA>(w_pps, include_hs);
    }
    if (N == 6 && M == 6 && S == 0 && scheme == 0) {
        return std::make_unique<REKS66_Scheme0_Spin0_4SA>(w_pps, include_hs);
    }
    throw PSIEXCEPTION("REKS: SA module not available for N=" + std::to_string(N)
        + " M=" + std::to_string(M) + " S=" + std::to_string(S)
        + " scheme=" + std::to_string(scheme));
}

void REKSActiveSpace::import_sa_state(const REKSActiveSpace&) {
    throw PSIEXCEPTION("import_sa_state not implemented for this active space variant");
}

void REKSActiveSpace::set_sa_weights(const std::vector<double>& w) {
    if (w.empty()) {
        sa_weights_.clear();
        return;
    }
    const int expected = n_sa_configs() + (has_hs() ? 1 : 0);
    if (static_cast<int>(w.size()) != expected) {
        throw PSIEXCEPTION("REKS_SA_WEIGHTS: expected " + std::to_string(expected) +
                           " values (n_sa_configs=" + std::to_string(n_sa_configs()) +
                           (has_hs() ? " + HS" : "") + "), got " +
                           std::to_string(w.size()));
    }
    double sum = 0.0;
    for (size_t i = 0; i < w.size(); ++i) {
        if (w[i] < 0.0) {
            throw PSIEXCEPTION("REKS_SA_WEIGHTS: negative value " +
                               std::to_string(w[i]) + " at index " + std::to_string(i));
        }
        sum += w[i];
    }
    if (std::abs(sum - 1.0) > 1.0e-8) {
        throw PSIEXCEPTION("REKS_SA_WEIGHTS: sum = " + std::to_string(sum) +
                           " must equal 1.0 (tolerance 1e-8)");
    }
    sa_weights_ = w;
}

void REKSActiveSpace::print_microstate_energies(const std::vector<double>& E_micro) const {
    int n = n_microstates();
    if (n == 0 || (int)E_micro.size() < n) return;

    outfile->Printf("\n  Microstate Energies:\n");
    for (int L = 0; L < n; ++L) {
        outfile->Printf("    E[%s] = %20.12f Ha\n", microstate_label(L).c_str(), E_micro[L]);
    }
}

// ============================================================================
// REKSGeneratedSpace: Intermediate class for code-generated variants
// ============================================================================

REKSGeneratedSpace::REKSGeneratedSpace(int n_elec, int n_orb,
                                       int n_micro, int n_si, int n_sa_micro,
                                       int n_sa_cfg, int n_cfg, double w_pps,
                                       int scheme, bool include_hs)
    : n_electrons_(n_elec), n_orbitals_(n_orb),
      n_microstates_(n_micro), n_si_states_(n_si), n_sa_microstates_(n_sa_micro),
      n_sa_configs_(n_sa_cfg), n_configs_(n_cfg),
      si_base_(n_sa_micro), include_hs_(include_hs) {
    w_pps_ = w_pps;
    scheme_ = scheme;

    if (include_hs) {
        // HS adds one config (the HS weight function)
        n_configs_ += 1;
        // For REKS(2,2) (n_orb=2), the all-alpha HS determinant |a,b| is already
        // microstate 3 in the generated set -- no insertion needed.
        // For REKS(4,4)+ (n_orb>2), the all-alpha determinant is a high-spin state
        // NOT in the generated singlet/triplet set -- must be inserted.
        if (n_orb > 2) {
            n_microstates_ += 1;
            n_sa_microstates_ += 1;
            si_base_ = n_sa_micro + 1;
        }
    }
}

std::vector<int> REKSGeneratedSpace::get_active_mo_indices(int Ncore) const {
    std::vector<int> indices(n_orbitals_);
    for (int i = 0; i < n_orbitals_; ++i) {
        indices[i] = Ncore + i;
    }
    return indices;
}

std::vector<int> REKSGeneratedSpace::get_base_density_patterns() const {
    int n = 1 << n_orbitals_;
    std::vector<int> patterns(n);
    for (int p = 0; p < n; ++p) {
        patterns[p] = p;
    }
    return patterns;
}

std::vector<double> REKSGeneratedSpace::get_n_fon_vector() const {
    std::vector<double> fons(n_geminals_.size());
    for (size_t i = 0; i < n_geminals_.size(); ++i) {
        fons[i] = n_geminals_[i].fon_p;
    }
    return fons;
}

void REKSGeneratedSpace::set_n_fon_vector(const std::vector<double>& fons) {
    const size_t n = std::min(n_geminals_.size(), fons.size());
    for (size_t i = 0; i < n; ++i) {
        n_geminals_[i].set(fons[i]);
    }
}

std::vector<double> REKSGeneratedSpace::get_m_fon_vector() const {
    std::vector<double> fons(m_geminals_.size());
    for (size_t i = 0; i < m_geminals_.size(); ++i) {
        fons[i] = m_geminals_[i].fon_p;
    }
    return fons;
}

void REKSGeneratedSpace::set_m_fon_vector(const std::vector<double>& fons) {
    const size_t n = std::min(m_geminals_.size(), fons.size());
    for (size_t i = 0; i < n; ++i) {
        m_geminals_[i].set(fons[i]);
    }
}

void REKSGeneratedSpace::finalize_hs() {
    if (!include_hs_) return;
    // For REKS(2,2): HS |a,b| is already microstate 3 -- nothing to insert.
    // For REKS(4,4)+: insert all-alpha determinant at si_base_ - 1.
    if (n_orbitals_ > 2) {
        int hs_idx = si_base_ - 1;
        std::vector<int> alpha(n_orbitals_, 1);
        std::vector<int> beta(n_orbitals_, 0);
        // Build HS label: "|a,b,c,d|" (all-alpha, no beta)
        std::string lbl = "|";
        for (int i = 0; i < n_orbitals_; ++i) {
            if (i > 0) lbl += ",";
            lbl += std::string(1, 'a' + i);
        }
        lbl += "|";
        microstates_[hs_idx] = Microstate(std::move(alpha), std::move(beta), std::move(lbl));
    }
}

void REKSGeneratedSpace::compute_weights_HS(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);
    C_L[si_base_ - 1] = 1.0;
}

void REKSGeneratedSpace::compute_weight_derivs_HS(
    std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int /*g*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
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
    if (has_hs()) {
        compute_config_weights(hs_config_index(), C_K);
        double w = hs_weight();
        for (int L = 0; L < n_micro; ++L) {
            C_L[L] += w * C_K[L];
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
    obj.ndim = n_n_geminals();
    obj.energy = [this, &E_micro](const std::vector<double>& fon) {
        set_n_fon_vector(fon);
        return compute_target_energy(E_micro);
    };
    obj.gradient = [this, &E_micro](const std::vector<double>& fon) {
        set_n_fon_vector(fon);
        return compute_target_gradient(E_micro);
    };
    obj.hessian = [this, &E_micro](const std::vector<double>& fon) {
        set_n_fon_vector(fon);
        return compute_target_hessian(E_micro);
    };
    return obj;
}

// ============================================================================
// REKSActiveSpace: build_pps_objective (PPS config-specific FON objective)
// ============================================================================

FONObjective REKSActiveSpace::build_pps_objective(const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = n_n_geminals();
    obj.energy = [this, &E_micro](const std::vector<double>& x) {
        set_n_fon_vector(x);
        return compute_energy_for_config(0, E_micro);
    };
    obj.gradient = [this, &E_micro](const std::vector<double>& x) {
        set_n_fon_vector(x);
        int np = n_n_geminals();
        std::vector<double> grad(np);
        for (int p = 0; p < np; ++p) {
            std::vector<double> dC(n_microstates()), d2C(n_microstates());
            compute_config_weight_derivs(0, p, dC, d2C);
            grad[p] = compute_config_energy(dC, E_micro);
        }
        return grad;
    };
    obj.hessian = [this, &E_micro](const std::vector<double>& x) {
        set_n_fon_vector(x);
        int np = n_n_geminals();
        std::vector<double> H(np * np, 0.0);
        for (int p = 0; p < np; ++p) {
            std::vector<double> dC(n_microstates()), d2C(n_microstates());
            compute_config_weight_derivs(0, p, dC, d2C);
            H[p * np + p] = compute_config_energy(d2C, E_micro);
            for (int q = p + 1; q < np; ++q) {
                std::vector<double> d2C_mixed(n_microstates());
                compute_config_weight_mixed_derivs(0, p, q, d2C_mixed);
                double h_pq = compute_config_energy(d2C_mixed, E_micro);
                H[p * np + q] = h_pq;
                H[q * np + p] = h_pq;
            }
        }
        return H;
    };
    return obj;
}

// ============================================================================
// REKSActiveSpace: build_m_geminal_objective (1D per-geminal m-FON objective)
// ============================================================================
//
// Objective produced here minimises
//     E(x) = sum_K w_configs[K] * sum_L C_L^K(x) * E_micro[L]
// over the scalar x = m_geminals_[g].fon_p, with all other geminals frozen.
// Gradient / Hessian are evaluated by dispatching to the derived class via
// compute_m_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E); that
// callback already sums over every configuration whose Psi_1 operator reads
// m_geminals_[g]. Caller owns refresh of w_configs between Newton steps.

FONObjective REKSActiveSpace::build_m_geminal_objective(
    int g, const std::vector<double>& E_micro, const std::vector<double>& w_configs) {
    FONObjective obj;
    obj.ndim = 1;

    obj.energy = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_m_fon(g, x[0]);
        double E = 0.0;
        std::vector<double> C_L;
        const int nK = n_configs();
        for (int K = 0; K < nK; ++K) {
            if (w_configs[K] == 0.0) continue;
            compute_config_weights(K, C_L);
            double E_K = 0.0;
            for (int L = 0; L < n_microstates(); ++L)
                E_K += C_L[L] * E_micro[L];
            E += w_configs[K] * E_K;
        }
        return E;
    };

    obj.gradient = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_m_fon(g, x[0]);
        double dE = 0.0, d2E = 0.0;
        compute_m_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E);
        return std::vector<double>{dE};
    };

    obj.hessian = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_m_fon(g, x[0]);
        double dE = 0.0, d2E = 0.0;
        compute_m_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E);
        return std::vector<double>{d2E};
    };

    return obj;
}

// ============================================================================
// REKSActiveSpace: build_n_geminal_objective (1D per-geminal n-FON objective)
// ============================================================================
//
// Mirror of build_m_geminal_objective. Minimises
//     E(x) = sum_K w_configs[K] * sum_L C_L^K(x) * E_micro[L]
// over the scalar x = n_geminals_[g].fon_p, with all other geminals frozen.
// Gradient and Hessian dispatched via compute_n_geminal_energy_derivs(g, ...).

FONObjective REKSActiveSpace::build_n_geminal_objective(
    int g, const std::vector<double>& E_micro, const std::vector<double>& w_configs) {
    FONObjective obj;
    obj.ndim = 1;

    obj.energy = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_n_fon(g, x[0]);
        double E = 0.0;
        std::vector<double> C_L;
        const int nK = n_configs();
        for (int K = 0; K < nK; ++K) {
            if (w_configs[K] == 0.0) continue;
            compute_config_weights(K, C_L);
            double E_K = 0.0;
            for (int L = 0; L < n_microstates(); ++L)
                E_K += C_L[L] * E_micro[L];
            E += w_configs[K] * E_K;
        }
        return E;
    };

    obj.gradient = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_n_fon(g, x[0]);
        double dE = 0.0, d2E = 0.0;
        compute_n_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E);
        return std::vector<double>{dE};
    };

    obj.hessian = [this, g, &E_micro, &w_configs](const std::vector<double>& x) {
        set_n_fon(g, x[0]);
        double dE = 0.0, d2E = 0.0;
        compute_n_geminal_energy_derivs(g, w_configs, E_micro, dE, d2E);
        return std::vector<double>{d2E};
    };

    return obj;
}

// ============================================================================
// REKSActiveSpace: assemble_sa_fon (weighted average of config-specific FONs)
// ============================================================================

std::vector<double> REKSActiveSpace::assemble_sa_fon(const std::vector<double>& pps_fon) {
    set_n_fon_vector(pps_fon);
    int np = n_n_geminals();
    std::vector<double> sa_fon(np);
    for (int p = 0; p < np; ++p) {
        sa_fon[p] = 2.0 * get_effective_fon(n_geminals_[p].orbitals[0]);
    }
    return sa_fon;
}

// ============================================================================
// REKSActiveSpace: apply_fon_limiting
// ============================================================================

bool REKSActiveSpace::apply_fon_limiting(std::vector<double>& fon,
                                          const std::vector<double>& prev_fon,
                                          double max_delta) const {
    bool limited = false;
    for (int p = 0; p < n_n_geminals(); ++p) {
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
    for (int p = 0; p < n_n_geminals(); ++p) {
        if (fon[p] < swap_tol) {
            fon[p] = 2.0 - fon[p];
            set_n_fon(p, fon[p]);
            needs_n_fon_swap_[p] = true;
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
    int np = n_n_geminals();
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
    int np = n_n_geminals();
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
    int np = n_n_geminals();
    fon_ctx_.initial_fon.assign(np, -1.0);
    fon_ctx_.prev_fon.assign(np, 1.0);
    fon_ctx_.prev_prev_fon.assign(np, 1.0);
    fon_ctx_.prev_pre_swap_fon.assign(np, 1.0);
    fon_ctx_.prev_prev_pre_swap_fon.assign(np, 1.0);
    fon_ctx_.fon_initialized = false;
    fon_ctx_.fon_oscillation_count = 0;
    fon_ctx_.fon_oscillation_frozen = false;
    fon_ctx_.trust_radius = constants::TR_DELTA_INIT;
    fon_ctx_.pps_fon.clear();
    fon_ctx_.pps_fon_initialized = false;
}

// ============================================================================
// REKSActiveSpace: configure_fon_solver (common params)
// ============================================================================

void REKSActiveSpace::configure_fon_solver(const FONSolverConfig& config) {
    fon_ctx_.freeze_iters = config.freeze_iters;
    fon_ctx_.init_delay = config.init_delay;
    fon_ctx_.max_delta = config.max_delta;
    fon_ctx_.branch_criterion = config.branch_criterion;
    fon_ctx_.energy_tolerance = config.energy_tolerance;
    if (!config.initial_fons.empty()) {
        fon_ctx_.initial_fon = config.initial_fons;
    } else {
        std::fill(fon_ctx_.initial_fon.begin(), fon_ctx_.initial_fon.end(), -1.0);
    }
    build_default_pipeline();
}

// ============================================================================
// REKSActiveSpace: Default virtual hook implementations
// ============================================================================

std::vector<double> REKSActiveSpace::initialize_fon_from_ci(
    const std::vector<double>& E_micro, int debug_level, int iteration) const {
    // GVB-PP CI Hamiltonian diagonalization for FON initial estimate.
    // Builds N_CS x N_CS matrix from CS microstate energies (diagonal)
    // and OS energy differences (off-diagonal coupling). Diagonalizes to extract
    // FON from the ground state eigenvector.
    //
    // SOMO filtering: only GVB units participate in the CI Hamiltonian.
    // SOMO units are spectators that must be singly occupied in every microstate.
    // For odd-electron variants (SSR(3,3), SSR(5,5)): all microstates are OS
    // w.r.t. SOMO -> no CS microstates found -> returns FON=1.0 (diradical).

    // Build GVB-only unit map: gvb_idx -> global unit index
    std::vector<int> gvb_map;
    int N = 1;
    for (int u = 0; u < n_units(); ++u) {
        if (unit(u).is_somo()) continue;
        gvb_map.push_back(u);
        N *= unit(u).n_orbitals();  // GVB(2,2): 2, GVB(2,3): 3
    }
    const int U_gvb = static_cast<int>(gvb_map.size());

    // All units are SOMOs -> no FON variables -> return empty (all singly occupied)
    if (U_gvb == 0) {
        return std::vector<double>(n_n_geminals(), 1.0);
    }

    // Step 1: Find CS microstates and their per-GVB-unit occupation index.
    // A microstate is "GVB-CS" if every GVB unit has exactly one orbital doubly
    // occupied (rest empty) and every SOMO is singly occupied.
    // occ_idx[g]=j means GVB unit g has orbital j doubly occupied.
    std::vector<int> cs_indices;
    std::vector<std::vector<int>> cs_bits;
    cs_indices.reserve(N);
    cs_bits.reserve(N);

    const int n_sa_micro = n_sa_microstates();
    for (int L = 0; L < n_sa_micro; L++) {
        const auto& ms = microstate(L);
        // Check SOMO units: must be singly occupied
        bool somo_ok = true;
        for (int u = 0; u < n_units(); ++u) {
            if (!unit(u).is_somo()) continue;
            if (ms.occupation(unit(u).orbitals[0]) != 1) { somo_ok = false; break; }
        }
        if (!somo_ok) continue;
        // Check GVB units: exactly one orbital doubly occupied
        bool gvb_cs = true;
        std::vector<int> bits(U_gvb);
        for (int g = 0; g < U_gvb; g++) {
            const auto& uu = unit(gvb_map[g]);
            int n_doubly = 0;
            bits[g] = 0;
            for (int j = 0; j < uu.n_orbitals(); j++) {
                if (ms.occupation(uu.orbitals[j]) == 2) {
                    bits[g] = j;
                    n_doubly++;
                } else if (ms.occupation(uu.orbitals[j]) != 0) {
                    gvb_cs = false; break;  // partially occupied -> not CS for this unit
                }
            }
            if (!gvb_cs || n_doubly != 1) { gvb_cs = false; break; }
        }
        if (!gvb_cs) continue;
        cs_indices.push_back(L);
        cs_bits.push_back(std::move(bits));
    }

    if (static_cast<int>(cs_indices.size()) != N) {
        outfile->Printf("  [CI-INIT] iter=%d Expected %d CS microstates (U_gvb=%d), found %zu; returning FON=1.0\n",
                        iteration, N, U_gvb, cs_indices.size());
        return std::vector<double>(n_n_geminals(), 1.0);
    }

    // Step 2: Find coupling OS microstates per GVB unit.
    // For each GVB unit g with K_g orbitals, find K_g*(K_g-1)/2 coupling values.
    // For orbital pair (j1,j2) within unit g: find OS microstates where orbitals j1,j2
    // are singly occupied, rest empty, spectator GVB units in bonding state, SOMOs singly occ.
    // Coupling = E[Sz=0] - E[Sz=1].
    // For GVB(2,2) K=2: 1 coupling per unit (identical to previous code).
    // For GVB(2,3) K=3: 3 couplings per unit (0-1, 0-2, 1-2).
    auto matches_coupling_pattern = [&](int L, int g, int j1, int j2) -> bool {
        const auto& ms = microstate(L);
        const auto& uu = unit(gvb_map[g]);
        // Orbitals j1 and j2 of unit g must be singly occupied
        if (ms.alpha[uu.orbitals[j1]] != 1) return false;
        if (ms.alpha[uu.orbitals[j2]] + ms.beta[uu.orbitals[j2]] != 1) return false;
        // All other orbitals of this unit must be empty
        for (int m = 0; m < uu.n_orbitals(); m++) {
            if (m == j1 || m == j2) continue;
            if (ms.occupation(uu.orbitals[m]) != 0) return false;
        }
        // Spectator GVB units must be in bonding state
        for (int g2 = 0; g2 < U_gvb; g2++) {
            if (g2 == g) continue;
            const auto& uj = unit(gvb_map[g2]);
            if (ms.occupation(uj.orbitals[0]) != 2) return false;
            for (int m = 1; m < uj.n_orbitals(); m++) {
                if (ms.occupation(uj.orbitals[m]) != 0) return false;
            }
        }
        // SOMO units must be singly occupied
        for (int u = 0; u < n_units(); ++u) {
            if (!unit(u).is_somo()) continue;
            if (ms.occupation(unit(u).orbitals[0]) != 1) return false;
        }
        return true;
    };

    // Per-unit coupling matrices: coupling_mat[g] has size K_g * K_g (symmetric).
    // coupling_mat[g][j1 * K_g + j2] = E[Sz=0] - E[Sz=1] for orbital pair (j1, j2).
    std::vector<std::vector<double>> coupling_mat(U_gvb);
    for (int g = 0; g < U_gvb; g++) {
        int K_g = unit(gvb_map[g]).n_orbitals();
        coupling_mat[g].assign(K_g * K_g, 0.0);
        for (int j1 = 0; j1 < K_g; j1++) {
            for (int j2 = j1 + 1; j2 < K_g; j2++) {
                int Sz0_L = -1, Sz1_L = -1;
                for (int L = 0; L < n_sa_micro; L++) {
                    if (microstate(L).is_closed_shell()) continue;
                    if (!matches_coupling_pattern(L, g, j1, j2)) continue;
                    double sz = microstate(L).Sz();
                    if (std::fabs(sz) < 0.01) Sz0_L = L;
                    if (std::fabs(sz - 1.0) < 0.01) Sz1_L = L;
                }
                if (Sz0_L >= 0 && Sz1_L >= 0) {
                    double c = E_micro[Sz0_L] - E_micro[Sz1_L];
                    coupling_mat[g][j1 * K_g + j2] = c;
                    coupling_mat[g][j2 * K_g + j1] = c;
                } else {
                    outfile->Printf("  [CI-INIT] iter=%d Missing coupling for GVB[%d] pair (%d,%d)\n",
                                    iteration, g, j1, j2);
                }
            }
        }
    }

    // Step 3: Coupling threshold check — use max coupling per unit
    const double coupling_threshold = 1.0e-8;
    std::vector<bool> fix_unit(U_gvb, false);
    bool all_weak = true;
    for (int g = 0; g < U_gvb; g++) {
        int K_g = unit(gvb_map[g]).n_orbitals();
        double max_coupling = 0.0;
        for (int j1 = 0; j1 < K_g; j1++)
            for (int j2 = j1 + 1; j2 < K_g; j2++)
                max_coupling = std::max(max_coupling, std::fabs(coupling_mat[g][j1 * K_g + j2]));
        fix_unit[g] = (max_coupling <= coupling_threshold);
        if (!fix_unit[g]) all_weak = false;
    }
    if (all_weak) {
        if (debug_level >= 1) {
            outfile->Printf("  [CI-INIT] iter=%d All couplings below threshold; defaulting to FON=1.0 (diradical)\n", iteration);
        }
        return std::vector<double>(n_n_geminals(), 1.0);
    }

    // Step 4: Build N x N Hamiltonian (column-major for LAPACK)
    // Off-diagonal: when CS states i,j differ in exactly one GVB unit g at orbital
    // positions cs_bits[i][g] vs cs_bits[j][g], use the coupling for that pair.
    std::vector<double> H(N * N, 0.0);
    for (int i = 0; i < N; i++) {
        H[i + N * i] = E_micro[cs_indices[i]];  // diagonal
        for (int j = i + 1; j < N; j++) {
            int diff_unit = -1, n_diff = 0;
            for (int g = 0; g < U_gvb; g++) {
                if (cs_bits[i][g] != cs_bits[j][g]) {
                    diff_unit = g;
                    n_diff++;
                }
            }
            if (n_diff == 1) {
                int K_g = unit(gvb_map[diff_unit]).n_orbitals();
                double c = coupling_mat[diff_unit][cs_bits[i][diff_unit] * K_g + cs_bits[j][diff_unit]];
                H[j + N * i] = c;
                H[i + N * j] = c;
            }
        }
    }

    // Diagnostic: print CI Hamiltonian before diagonalization
    if (debug_level >= 1) {
        outfile->Printf("  [CI-INIT] iter=%d --- CI Hamiltonian diagnostics ---\n", iteration);
        outfile->Printf("  [CI-INIT] iter=%d U_gvb=%d (of %d units), N=%d CS microstates\n",
                        iteration, U_gvb, n_units(), N);
        for (int i = 0; i < N; i++) {
            outfile->Printf("  [CI-INIT] iter=%d CS[%d] L=%d occ=[", iteration, i, cs_indices[i]);
            for (int g = 0; g < U_gvb; g++) {
                int occ_mo = unit(gvb_map[g]).orbitals[cs_bits[i][g]];
                outfile->Printf("%d%s", occ_mo, g < U_gvb-1 ? "," : "");
            }
            outfile->Printf("] E_micro=%.10f\n", E_micro[cs_indices[i]]);
        }
        for (int g = 0; g < U_gvb; g++) {
            const auto& uu = unit(gvb_map[g]);
            int K_g = uu.n_orbitals();
            for (int j1 = 0; j1 < K_g; j1++) {
                for (int j2 = j1 + 1; j2 < K_g; j2++) {
                    outfile->Printf("  [CI-INIT] iter=%d gvb[%d] coupling(%d,%d)=%.10f fix=%s\n",
                                    iteration, g, uu.orbitals[j1], uu.orbitals[j2],
                                    coupling_mat[g][j1 * K_g + j2], fix_unit[g] ? "true" : "false");
                }
            }
        }
        for (int i = 0; i < N; i++) {
            outfile->Printf("  [CI-INIT] iter=%d H[%d]:", iteration, i);
            for (int j = 0; j < N; j++) {
                outfile->Printf(" %16.10f", H[i + N * j]);
            }
            outfile->Printf("\n");
        }
    }

    // Step 5: Diagonalize
    std::vector<double> w(N);
    int lwork = std::max(3 * N - 1, 1);
    std::vector<double> work(lwork);
    int info = C_DSYEV('V', 'L', N, H.data(), N, w.data(), work.data(), lwork);
    if (info != 0) {
        outfile->Printf("  [CI-INIT] iter=%d dsyev failed (info=%d), returning FON=1.0\n", iteration, info);
        return std::vector<double>(n_n_geminals(), 1.0);
    }

    // Diagnostic: print eigenvalues and eigenvectors
    if (debug_level >= 1) {
        for (int i = 0; i < N; i++) {
            outfile->Printf("  [CI-INIT] iter=%d w[%d]=%.10f\n", iteration, i, w[i]);
        }
        for (int i = 0; i < N; i++) {
            outfile->Printf("  [CI-INIT] iter=%d evec CS[%d] occ=[", iteration, i);
            for (int g = 0; g < U_gvb; g++) {
                int occ_mo = unit(gvb_map[g]).orbitals[cs_bits[i][g]];
                outfile->Printf("%d%s", occ_mo, g < U_gvb-1 ? "," : "");
            }
            outfile->Printf("]:");
            for (int col = 0; col < N; col++) {
                outfile->Printf(" %10.6f", H[i + N * col]);
            }
            outfile->Printf("\n");
        }
        for (int i = 0; i < N; i++) {
            outfile->Printf("  [CI-INIT] iter=%d c[%d]=%.10f c^2=%.10f\n",
                            iteration, i, H[i], H[i] * H[i]);
        }
    }

    // Step 6: Extract FON from ground state eigenvector (column 0).
    // For each GVB unit g with K orbitals and n_dof independent DOFs,
    // compute FON of the first n_dof orbitals from the eigenvector.
    // FON of orbital j = 2 * sum(c_i^2 where cs_bits[i][g] == j).
    // The constraint orbital (j == n_dof) is derived: n_elec - sum(independent).
    std::vector<double> fon(n_n_geminals());
    for (int g = 0; g < U_gvb; g++) {
        const auto& uu = unit(gvb_map[g]);
        for (int j = 0; j < uu.n_dof; j++) {
            double sum_sq = 0.0;
            for (int i = 0; i < N; i++) {
                if (cs_bits[i][g] == j) {
                    sum_sq += H[i] * H[i];  // ground state eigenvector component
                }
            }
            fon[uu.fon_offset + j] = 2.0 * sum_sq;
            if (debug_level >= 1) {
                outfile->Printf("  [CI-INIT] iter=%d FON gvb[%d] dof=%d (orb=%d): sum_sq=%.10f fon=%.10f\n",
                                iteration, g, j, uu.orbitals[j], sum_sq, fon[uu.fon_offset + j]);
            }
        }
    }

    // Step 7: Apply fixes and clamping (keep FON strictly interior)
    for (int g = 0; g < U_gvb; g++) {
        const auto& uu = unit(gvb_map[g]);
        if (fix_unit[g]) {
            // Weak coupling: bonding orbital nearly fully occupied, rest near empty
            fon[uu.fon_offset] = 2.0 - constants::FON_BOUNDARY_EPS;
            for (int j = 1; j < uu.n_dof; j++)
                fon[uu.fon_offset + j] = constants::FON_BOUNDARY_EPS;
        }
        for (int j = 0; j < uu.n_dof; j++)
            fon[uu.fon_offset + j] = std::clamp(fon[uu.fon_offset + j],
                constants::FON_BOUNDARY_EPS, 2.0 - constants::FON_BOUNDARY_EPS);
    }

    if (debug_level >= 1) {
        outfile->Printf("  [CI-INIT] iter=%d result: FON =", iteration);
        for (int g = 0; g < U_gvb; g++) {
            const auto& uu = unit(gvb_map[g]);
            for (int j = 0; j < uu.n_dof; j++)
                outfile->Printf(" %.10f", fon[uu.fon_offset + j]);
        }
        outfile->Printf("\n");
    }

    return fon;
}

std::vector<bool> REKSActiveSpace::detect_fon_symmetry(
    const std::vector<double>& E_micro) const {
    // Guard: symmetry detection uses pair.p/q which assumes GVB(2,2) structure.
    // For SOMO or multi-orbital units, disable symmetry detection (return all false).
    if (has_somo() || has_multi_orbital_units())
        return std::vector<bool>(n_n_geminals(), false);

    const double threshold = 1.0e-3;
    std::vector<bool> result;
    for (const auto& g : n_geminals_) {
        double sum_p = 0.0, sum_q = 0.0;
        for (int L = 0; L < n_sa_microstates(); ++L) {
            const auto& ms = microstate(L);
            if (ms.alpha != ms.beta) continue;  // skip open-shell
            if (ms.alpha[g.orbitals[0]] == 1 && ms.alpha[g.orbitals[1]] == 0) sum_p += E_micro[L];
            if (ms.alpha[g.orbitals[1]] == 1 && ms.alpha[g.orbitals[0]] == 0) sum_q += E_micro[L];
        }
        result.push_back(std::abs(sum_p - sum_q) < threshold);
    }
    return result;
}

// ============================================================================
// REKSActiveSpace: optimize_m_geminals (per-geminal 1D Newton-Raphson)
// ============================================================================
//
// Each m-geminal is optimised independently with the SCF-embedded preset.
// The supplied w_configs snapshot fixes configuration weights for the duration
// of every NR step; callers must refresh it between SCF iterations.

namespace {

MicroSolverConfig make_microsolver_config(const Config1DNR& preset, int debug_level) {
    MicroSolverConfig mcfg;
    mcfg.max_nr_iter           = preset.max_iter;
    mcfg.gradient_tol          = preset.grad_tol;
    mcfg.convergence_tol       = preset.check_step_convergence ? preset.step_tol : 0.0;
    mcfg.max_step              = preset.max_step;
    mcfg.lower_bound           = preset.lower_bound;
    mcfg.upper_bound           = preset.upper_bound;
    mcfg.boundary_masking      = preset.boundary_masking;
    mcfg.hess_threshold        = preset.hess_threshold;
    mcfg.reject_positive_hess  = preset.reject_positive_hess;
    mcfg.proportional_fallback = preset.proportional_fallback;
    mcfg.fallback_fraction     = preset.fallback_fraction;
    mcfg.use_line_search       = false;
    mcfg.debug_level           = debug_level;
    return mcfg;
}

}  // namespace

void REKSActiveSpace::optimize_m_geminals(
    const std::vector<double>& E_micro,
    const std::vector<double>& w_configs,
    const FONSolverContext& ctx) {
    auto preset = Config1DNR::scf_embedded_preset("", ctx.debug_level);
    auto mcfg = make_microsolver_config(preset, ctx.debug_level);

    const int n_mg = n_m_geminals();
    for (int g = 0; g < n_mg; ++g) {
        auto obj = build_m_geminal_objective(g, E_micro, w_configs);
        std::vector<double> start{ m_geminals_[g].fon_p };

        FONMicroSolver solver(1);
        auto result = solver.solve(obj, start, mcfg);
        set_m_fon(g, result.fon[0]);

        if (ctx.debug_level >= 1) {
            outfile->Printf("    m-geminal %d (sch=%d, orb=[%d,%d]): %d iters, "
                            "conv=%s, m=%.10f\n",
                            g, m_geminals_[g].scheme,
                            m_geminals_[g].orbitals[0], m_geminals_[g].orbitals[1],
                            result.nr_iterations,
                            result.converged ? "yes" : "no",
                            result.fon[0]);
        }
    }
}

// ============================================================================
// REKSActiveSpace: optimize_m_geminals_post_scf (non-SA geminals only)
// ============================================================================
//
// Post-SCF Stage II FON optimization. Skips scheme==0 m-geminals (already
// optimized in SCF). For each scheme>0 m-geminal, builds indicator weights
// from compute_m_weight_derivs(g): w[K] = 1.0 for K in owner-configs, 0 else,
// then minimizes sum_{K in owners} E_K via 1D multistart NR (lower / upper
// bound starts, keep best). Empty contribs -> skip. Outer Gauss-Seidel sweep
// continues until ||delta|| < TOL or MAX_OUTER reached. Guarded by
// m_post_scf_optimized_: runs at most once per SI cycle.

void REKSActiveSpace::optimize_m_geminals_post_scf(
    const std::vector<double>& E_micro,
    int debug_level) {
    if (m_post_scf_optimized_) return;
    timer_on("REKS: optimize_m_geminals_post_scf");

    constexpr int MAX_OUTER = 5;
    constexpr double TOL = 1e-7;

    auto preset = Config1DNR::post_scf_preset();
    auto mcfg = make_microsolver_config(preset, debug_level);
    mcfg.upper_bound = 2.0 - 1e-8;  // hard cap: C_K singular at 2.0

    const int n_mg = n_m_geminals();
    const int nc = n_configs();

    // Group sch>0 m-geminals by primary K = contribs[0].config_K.
    // Filatov-style: each non-SA "primary" config gets its own NR optimization
    // (1D if 1 geminal in group, 2D joint if 2). DES/DOSS/DSPS-like configs are
    // not primary anywhere and reuse the optimized FONs via shared storage.
    std::map<int, std::vector<int>> groups;
    for (int g = 0; g < n_mg; ++g) {
        if (m_geminals_[g].scheme == 0) continue;
        auto contribs = compute_m_weight_derivs(g);
        if (contribs.empty()) continue;
        groups[contribs[0].config_K].push_back(g);
    }

    if (groups.empty()) {
        m_post_scf_optimized_ = true;
        timer_off("REKS: optimize_m_geminals_post_scf");
        return;
    }

    for (int outer = 0; outer < MAX_OUTER; ++outer) {
        double max_delta = 0.0;

        for (const auto& kv : groups) {
            const int K = kv.first;
            const auto& g_list = kv.second;

            if (g_list.size() == 1) {
                // 1D NR on single geminal w.r.t. E_K(x).
                const int g = g_list[0];
                std::vector<double> w_g(nc, 0.0);
                w_g[K] = 1.0;
                auto obj = build_m_geminal_objective(g, E_micro, w_g);

                const double old_fon = m_geminals_[g].fon_p;
                double best_E = std::numeric_limits<double>::infinity();
                double best_fon = old_fon;

                for (double start_val : { preset.lower_bound, preset.upper_bound }) {
                    set_m_fon(g, start_val);
                    std::vector<double> start{ start_val };
                    FONMicroSolver solver(1);
                    auto result = solver.solve(obj, start, mcfg);
                    double E = obj.energy(result.fon);
                    if (E < best_E) { best_E = E; best_fon = result.fon[0]; }
                }
                set_m_fon(g, best_fon);
                max_delta = std::max(max_delta, std::abs(best_fon - old_fon));

                if (debug_level >= 1) {
                    outfile->Printf("    m-group K=%d 1D: g=%d  m=%.10f  E=%.10f  delta=%.2e\n",
                                    K, g, best_fon, best_E,
                                    std::abs(best_fon - old_fon));
                }
            } else if (g_list.size() == 2) {
                // 2D joint NR on (m_g[g_i], m_g[g_j]) w.r.t. E_K(x_i, x_j).
                // Cross-term Hessian via compute_m_mixed_weight_derivs(g_i, g_j).
                const int g_i = g_list[0];
                const int g_j = g_list[1];

                FONObjective obj;
                obj.ndim = 2;
                obj.energy = [this, K, g_i, g_j, &E_micro](const std::vector<double>& x) {
                    set_m_fon(g_i, x[0]); set_m_fon(g_j, x[1]);
                    std::vector<double> C_L;
                    compute_config_weights(K, C_L);
                    double E = 0.0;
                    for (int L = 0; L < n_microstates(); ++L) E += C_L[L] * E_micro[L];
                    return E;
                };
                obj.gradient = [this, K, g_i, g_j, nc, &E_micro](const std::vector<double>& x) {
                    set_m_fon(g_i, x[0]); set_m_fon(g_j, x[1]);
                    std::vector<double> w(nc, 0.0); w[K] = 1.0;
                    double dE_i, d2E_ii, dE_j, d2E_jj;
                    compute_m_geminal_energy_derivs(g_i, w, E_micro, dE_i, d2E_ii);
                    compute_m_geminal_energy_derivs(g_j, w, E_micro, dE_j, d2E_jj);
                    return std::vector<double>{dE_i, dE_j};
                };
                obj.hessian = [this, K, g_i, g_j, nc, &E_micro](const std::vector<double>& x) {
                    set_m_fon(g_i, x[0]); set_m_fon(g_j, x[1]);
                    std::vector<double> w(nc, 0.0); w[K] = 1.0;
                    double dE_i, d2E_ii, dE_j, d2E_jj;
                    compute_m_geminal_energy_derivs(g_i, w, E_micro, dE_i, d2E_ii);
                    compute_m_geminal_energy_derivs(g_j, w, E_micro, dE_j, d2E_jj);
                    double d2E_ij = 0.0;
                    for (const auto& c : compute_m_mixed_weight_derivs(g_i, g_j)) {
                        if (c.config_K != K) continue;
                        for (int L = 0; L < n_microstates(); ++L)
                            d2E_ij += c.d2C_mixed[L] * E_micro[L];
                    }
                    // row-major 2x2 [[ii, ij],[ij, jj]]
                    return std::vector<double>{d2E_ii, d2E_ij, d2E_ij, d2E_jj};
                };

                const double old_i = m_geminals_[g_i].fon_p;
                const double old_j = m_geminals_[g_j].fon_p;

                MicroSolverConfig mcfg2 = mcfg;
                mcfg2.use_line_search = true;  // 2D NR robustness via golden-LS

                double best_E = std::numeric_limits<double>::infinity();
                double best_i = old_i, best_j = old_j;
                const double mid = 0.5 * (preset.lower_bound + preset.upper_bound);
                const std::vector<std::vector<double>> seeds = {
                    { preset.lower_bound, preset.lower_bound },
                    { preset.upper_bound, preset.upper_bound },
                    { mid, mid }
                };
                for (const auto& start : seeds) {
                    set_m_fon(g_i, start[0]); set_m_fon(g_j, start[1]);
                    FONMicroSolver solver(2);
                    auto result = solver.solve(obj, start, mcfg2);
                    double E = obj.energy(result.fon);
                    if (E < best_E) { best_E = E; best_i = result.fon[0]; best_j = result.fon[1]; }
                }
                set_m_fon(g_i, best_i); set_m_fon(g_j, best_j);
                max_delta = std::max(max_delta,
                                     std::max(std::abs(best_i - old_i),
                                              std::abs(best_j - old_j)));

                if (debug_level >= 1) {
                    outfile->Printf("    m-group K=%d 2D: g=(%d,%d)  m=(%.10f, %.10f)  E=%.10f  delta=%.2e\n",
                                    K, g_i, g_j, best_i, best_j, best_E,
                                    std::max(std::abs(best_i-old_i),std::abs(best_j-old_j)));
                }
            } else {
                throw std::logic_error("optimize_m_geminals_post_scf: primary-K group size > 2 not supported");
            }
        }

        if (debug_level >= 1) {
            outfile->Printf("    m-FON outer iter %d: groups=%zu, max_delta=%.2e\n",
                            outer, groups.size(), max_delta);
        }
        if (max_delta < TOL) break;
    }

    m_post_scf_optimized_ = true;
    timer_off("REKS: optimize_m_geminals_post_scf");
}

// ============================================================================
// REKSActiveSpace: optimize_n_geminals_post_scf (non-SA geminals only)
// ============================================================================
//
// Mirror of optimize_m_geminals_post_scf for n-FONs. Skip scheme==0; build
// indicator weights from compute_n_weight_derivs(g); empty contribs -> skip;
// outer Gauss-Seidel until convergence.

void REKSActiveSpace::optimize_n_geminals_post_scf(
    const std::vector<double>& E_micro,
    int debug_level) {
    if (n_post_scf_optimized_) return;
    timer_on("REKS: optimize_n_geminals_post_scf");

    constexpr int MAX_OUTER = 5;
    constexpr double TOL = 1e-7;

    auto preset = Config1DNR::post_scf_preset();
    auto mcfg = make_microsolver_config(preset, debug_level);
    mcfg.upper_bound = 2.0 - 1e-8;  // hard cap: C_K singular at 2.0

    const int n_ng = n_n_geminals();
    const int nc = n_configs();

    // Mirror of m-side: group sch>0 n-geminals by primary K = contribs[0].config_K.
    std::map<int, std::vector<int>> groups;
    for (int g = 0; g < n_ng; ++g) {
        if (n_geminals_[g].scheme == 0) continue;
        auto contribs = compute_n_weight_derivs(g);
        if (contribs.empty()) continue;
        groups[contribs[0].config_K].push_back(g);
    }

    if (groups.empty()) {
        n_post_scf_optimized_ = true;
        timer_off("REKS: optimize_n_geminals_post_scf");
        return;
    }

    for (int outer = 0; outer < MAX_OUTER; ++outer) {
        double max_delta = 0.0;

        for (const auto& kv : groups) {
            const int K = kv.first;
            const auto& g_list = kv.second;

            if (g_list.size() == 1) {
                const int g = g_list[0];
                std::vector<double> w_g(nc, 0.0);
                w_g[K] = 1.0;
                auto obj = build_n_geminal_objective(g, E_micro, w_g);

                const double old_fon = n_geminals_[g].fon_p;
                double best_E = std::numeric_limits<double>::infinity();
                double best_fon = old_fon;

                for (double start_val : { preset.lower_bound, preset.upper_bound }) {
                    set_n_fon(g, start_val);
                    std::vector<double> start{ start_val };
                    FONMicroSolver solver(1);
                    auto result = solver.solve(obj, start, mcfg);
                    double E = obj.energy(result.fon);
                    if (E < best_E) { best_E = E; best_fon = result.fon[0]; }
                }
                set_n_fon(g, best_fon);
                max_delta = std::max(max_delta, std::abs(best_fon - old_fon));

                if (debug_level >= 1) {
                    outfile->Printf("    n-group K=%d 1D: g=%d  n=%.10f  E=%.10f  delta=%.2e\n",
                                    K, g, best_fon, best_E,
                                    std::abs(best_fon - old_fon));
                }
            } else if (g_list.size() == 2) {
                const int g_i = g_list[0];
                const int g_j = g_list[1];

                FONObjective obj;
                obj.ndim = 2;
                obj.energy = [this, K, g_i, g_j, &E_micro](const std::vector<double>& x) {
                    set_n_fon(g_i, x[0]); set_n_fon(g_j, x[1]);
                    std::vector<double> C_L;
                    compute_config_weights(K, C_L);
                    double E = 0.0;
                    for (int L = 0; L < n_microstates(); ++L) E += C_L[L] * E_micro[L];
                    return E;
                };
                obj.gradient = [this, K, g_i, g_j, nc, &E_micro](const std::vector<double>& x) {
                    set_n_fon(g_i, x[0]); set_n_fon(g_j, x[1]);
                    std::vector<double> w(nc, 0.0); w[K] = 1.0;
                    double dE_i, d2E_ii, dE_j, d2E_jj;
                    compute_n_geminal_energy_derivs(g_i, w, E_micro, dE_i, d2E_ii);
                    compute_n_geminal_energy_derivs(g_j, w, E_micro, dE_j, d2E_jj);
                    return std::vector<double>{dE_i, dE_j};
                };
                obj.hessian = [this, K, g_i, g_j, nc, &E_micro](const std::vector<double>& x) {
                    set_n_fon(g_i, x[0]); set_n_fon(g_j, x[1]);
                    std::vector<double> w(nc, 0.0); w[K] = 1.0;
                    double dE_i, d2E_ii, dE_j, d2E_jj;
                    compute_n_geminal_energy_derivs(g_i, w, E_micro, dE_i, d2E_ii);
                    compute_n_geminal_energy_derivs(g_j, w, E_micro, dE_j, d2E_jj);
                    double d2E_ij = 0.0;
                    for (const auto& c : compute_n_mixed_weight_derivs(g_i, g_j)) {
                        if (c.config_K != K) continue;
                        for (int L = 0; L < n_microstates(); ++L)
                            d2E_ij += c.d2C_mixed[L] * E_micro[L];
                    }
                    return std::vector<double>{d2E_ii, d2E_ij, d2E_ij, d2E_jj};
                };

                const double old_i = n_geminals_[g_i].fon_p;
                const double old_j = n_geminals_[g_j].fon_p;

                MicroSolverConfig mcfg2 = mcfg;
                mcfg2.use_line_search = true;

                double best_E = std::numeric_limits<double>::infinity();
                double best_i = old_i, best_j = old_j;
                const double mid = 0.5 * (preset.lower_bound + preset.upper_bound);
                const std::vector<std::vector<double>> seeds = {
                    { preset.lower_bound, preset.lower_bound },
                    { preset.upper_bound, preset.upper_bound },
                    { mid, mid }
                };
                for (const auto& start : seeds) {
                    set_n_fon(g_i, start[0]); set_n_fon(g_j, start[1]);
                    FONMicroSolver solver(2);
                    auto result = solver.solve(obj, start, mcfg2);
                    double E = obj.energy(result.fon);
                    if (E < best_E) { best_E = E; best_i = result.fon[0]; best_j = result.fon[1]; }
                }
                set_n_fon(g_i, best_i); set_n_fon(g_j, best_j);
                max_delta = std::max(max_delta,
                                     std::max(std::abs(best_i - old_i),
                                              std::abs(best_j - old_j)));

                if (debug_level >= 1) {
                    outfile->Printf("    n-group K=%d 2D: g=(%d,%d)  n=(%.10f, %.10f)  E=%.10f  delta=%.2e\n",
                                    K, g_i, g_j, best_i, best_j, best_E,
                                    std::max(std::abs(best_i-old_i),std::abs(best_j-old_j)));
                }
            } else {
                throw std::logic_error("optimize_n_geminals_post_scf: primary-K group size > 2 not supported");
            }
        }

        if (debug_level >= 1) {
            outfile->Printf("    n-FON outer iter %d: groups=%zu, max_delta=%.2e\n",
                            outer, groups.size(), max_delta);
        }
        if (max_delta < TOL) break;
    }

    n_post_scf_optimized_ = true;
    timer_off("REKS: optimize_n_geminals_post_scf");
}

// ============================================================================
// REKSActiveSpace: Unified solve_fon
// ============================================================================

// ============================================================================
// FON Pipeline Stage Implementations (anonymous namespace -- internal only)
// ============================================================================

namespace {
using namespace psi::reks;

// ---------------------------------------------------------------------------
// Stage 1: INIT -- one-shot FON initialization
// ---------------------------------------------------------------------------
class InitStage final : public FONStage {
public:
    const char* name() const override { return "INIT"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        if (!ctx.fon_initialized) {
            if (ctx.scf_iteration < ctx.init_delay) {
                for (int p = 0; p < np; ++p) space.set_n_fon(p, 1.0);
                return FONAction::SKIP_REST;
            }
            bool has_user_initial = true;
            for (int p = 0; p < np; ++p) {
                if (ctx.initial_fon[p] < 0.0) { has_user_initial = false; break; }
            }
            if (has_user_initial) {
                space.set_n_fon_vector(ctx.initial_fon);
                fon = ctx.initial_fon;
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [FON-INIT] Using user-provided initial FON: (");
                    for (int p = 0; p < np; ++p)
                        outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
                    outfile->Printf(")\n");
                }
            } else {
                auto ci_fon = space.initialize_fon_from_ci(E_micro, ctx.debug_level);
                space.set_n_fon_vector(ci_fon);
                fon = ci_fon;
                outfile->Printf("\n  [FON-INIT] CI initialization: FON = [");
                for (size_t p = 0; p < ci_fon.size(); ++p) {
                    outfile->Printf("%.6f%s", ci_fon[p], p + 1 < ci_fon.size() ? ", " : "");
                }
                outfile->Printf("]\n");
            }
            ctx.prev_fon = fon;
            ctx.fon_initialized = true;
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 2: FREEZE -- skip if SCF iteration < freeze_iters
// ---------------------------------------------------------------------------
class FreezeStage final : public FONStage {
public:
    const char* name() const override { return "FREEZE"; }
    FONAction run(std::vector<double>& /*fon*/, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        if (ctx.scf_iteration < ctx.freeze_iters) {
            if (ctx.debug_level >= 1) {
                outfile->Printf("\n  === FON Solver: Phase 1 (FON frozen) ===\n");
                outfile->Printf("  Iteration %d < %d: keeping FON frozen\n",
                                ctx.scf_iteration, ctx.freeze_iters);
            }
            ctx.prev_fon = space.get_n_fon_vector();
            return FONAction::SKIP_REST;
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 3: OSC_FREEZE -- skip if oscillation-frozen
// ---------------------------------------------------------------------------
class OscFreezeStage final : public FONStage {
public:
    const char* name() const override { return "OSC_FREEZE"; }
    FONAction run(std::vector<double>& /*fon*/, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& /*space*/, FONPipelineContext& ctx) override {
        if (ctx.fon_oscillation_frozen) {
            if (ctx.debug_level >= 1) {
                outfile->Printf("  FON frozen (oscillation), skipping.\n");
            }
            return FONAction::SKIP_REST;
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 4: SYMMETRY -- per-pair symmetry detection
// ---------------------------------------------------------------------------
class SymmetryStage final : public FONStage {
public:
    const char* name() const override { return "SYMMETRY"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        ctx.pair_symmetric = space.detect_fon_symmetry(E_micro);

        bool all_symmetric = true;
        for (int p = 0; p < np; ++p) {
            if (ctx.pair_symmetric[p]) {
                double target = 1.0;
                double delta = target - ctx.prev_fon[p];
                if (std::abs(delta) > ctx.max_delta) {
                    target = ctx.prev_fon[p] + std::copysign(ctx.max_delta, delta);
                    target = std::clamp(target, 0.0, 2.0);
                }
                fon[p] = target;
                space.set_n_fon(p, fon[p]);
                ctx.prev_fon[p] = fon[p];
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [Symmetry] Pair %d symmetric, driving FON -> %.6f\n", p, fon[p]);
                }
            } else {
                all_symmetric = false;
            }
        }

        if (all_symmetric) {
            if (ctx.debug_level >= 1) {
                double E_SA = space.compute_target_energy(E_micro);
                outfile->Printf("  All pairs symmetric, E_SA = %20.12f\n", E_SA);
            }
            space.fill_fon_diagnostics(E_micro, ctx.pair_symmetric, false);
            return FONAction::SKIP_REST;
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 5: TR_OPTIMIZE -- trust-region FON optimization
// ---------------------------------------------------------------------------
class TROptStage final : public FONStage {
public:
    const char* name() const override { return "TR_OPTIMIZE"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        auto obj = space.build_fon_objective(E_micro);
        TrustRegionFONSolver solver(np);

        TRSolverConfig config;
        config.gradient_tol = constants::FON_TOL;
        config.debug_level = 0;

        auto ci_fon = space.initialize_fon_from_ci(E_micro, 0);
        auto starts = generate_multistart_grid(np, fon, ci_fon);
        auto results = solver.optimize_multi_start(obj, starts, config);
        auto selected = select_best_solution(results, ctx.prev_fon,
                                              ctx.branch_criterion, ctx.energy_tolerance);
        fon = selected.fon;

        if (ctx.debug_level >= 1) {
            outfile->Printf("  [multi-start] %zu starts -> selected: FON=(", starts.size());
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
            outfile->Printf("), E=%.10f\n", selected.energy);
        }

        space.set_n_fon_vector(fon);
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 5b: CONFIG_DECOMP -- config-specific FON decomposition
// PPS: 2D NR via build_pps_objective + TrustRegionFONSolver
// m-FONs: per-geminal 1D NR via optimize_m_geminals (SA weights snapshot)
// Assembly: SA FON = weighted average via get_effective_fon
// ---------------------------------------------------------------------------
class ConfigDecompStage final : public FONStage {
public:
    const char* name() const override { return "CONFIG_DECOMP"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();

        // --- PPS trajectory initialization (first call only) ---
        if (!ctx.pps_fon_initialized) {
            ctx.pps_fon = space.initialize_fon_from_ci(E_micro, 0);
            ctx.pps_fon_initialized = true;
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [decomp] PPS init from CI: (");
                for (int p = 0; p < np; ++p)
                    outfile->Printf("%.6f%s", ctx.pps_fon[p], p + 1 < np ? ", " : "");
                outfile->Printf(")\n");
            }
        }

        // --- Sync PPS trajectory with orbital swaps from previous iteration ---
        for (int p = 0; p < np; ++p) {
            if ((fon[p] > 1.0) != (ctx.pps_fon[p] > 1.0)) {
                ctx.pps_fon[p] = 2.0 - ctx.pps_fon[p];
            }
        }

        // --- Step A: Pair FON optimization ---
        // Use SA objective (not PPS-only): mathematically equivalent since
        // dE_SA/d(pair_fon) = w_0 * dE_PPS/d(pair_fon) (OSS weights don't depend
        // on pair FON), but produces identical trust region behavior to TROptStage.
        auto obj = space.build_fon_objective(E_micro);
        TrustRegionFONSolver solver(np);
        TRSolverConfig config;
        config.gradient_tol = constants::FON_TOL;
        config.debug_level = 0;

        auto ci_fon = space.initialize_fon_from_ci(E_micro, 0);
        auto starts = generate_multistart_grid(np, ctx.pps_fon, ci_fon);
        auto results = solver.optimize_multi_start(obj, starts, config);
        auto selected = select_best_solution(results, ctx.pps_fon,
                                              ctx.branch_criterion, ctx.energy_tolerance);
        ctx.pps_fon = selected.fon;

        // --- Step B: m-FON optimization (per-geminal, SA weights snapshot) ---
        FONSolverContext solver_ctx{ctx.scf_iteration, ctx.debug_level, ctx.convergence};
        std::vector<double> w_configs(space.n_configs(), 0.0);
        for (int K = 0; K < space.n_sa_configs(); ++K)
            w_configs[K] = space.sa_config_weight(K);
        if (space.has_hs())
            w_configs[space.hs_config_index()] = space.hs_weight();
        space.optimize_m_geminals(E_micro, w_configs, solver_ctx);

        // --- Step C: Set pair FON to PPS-optimal ---
        // PPS-optimal pair FON = SA-optimal pair FON because OSS weights
        // do not depend on pair FON (dE_OSS / d pair_fon = 0). assemble_sa_fon
        // would overwrite n_geminals_ with the SA effective occupation, which
        // corrupts PPS weights in the next iteration.
        fon = ctx.pps_fon;
        space.set_n_fon_vector(fon);

        if (ctx.debug_level >= 1) {
            double E_PPS = space.compute_energy_for_config(0, E_micro);
            outfile->Printf("  [decomp] PPS FON=(");
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.6f%s", ctx.pps_fon[p], p + 1 < np ? ", " : "");
            outfile->Printf("), E_PPS=%.10f\n", E_PPS);
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 6: LIMITING -- FON change limiting + save pre-swap state
// ---------------------------------------------------------------------------
class LimitingStage final : public FONStage {
public:
    const char* name() const override { return "LIMITING"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        ctx.pre_swap_fon = fon;
        ctx.saved_prev_fon = ctx.prev_fon;

        ctx.was_limited = space.apply_fon_limiting(fon, ctx.saved_prev_fon, ctx.max_delta);
        if (ctx.was_limited) {
            space.set_n_fon_vector(fon);
            if (ctx.debug_level >= 1) {
                outfile->Printf("  [FON-LIMIT] limited to (");
                for (int p = 0; p < np; ++p)
                    outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
                outfile->Printf(")\n");
            }
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 7: ORB_SWAP -- orbital swaps for FON < 1
// ---------------------------------------------------------------------------
class OrbSwapStage final : public FONStage {
public:
    const char* name() const override { return "ORB_SWAP"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        space.apply_orbital_swaps(fon);
        if (ctx.debug_level >= 1) {
            auto swaps = space.get_orbital_swaps();
            for (int p = 0; p < np; ++p) {
                if (swaps[p])
                    outfile->Printf("  [Orbital swap] pair %d FON < 1.0, FON -> %.6f\n", p, fon[p]);
            }
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 8: OSC_DETECT -- oscillation detection (multi-start only)
// ---------------------------------------------------------------------------
class OscDetectStage final : public FONStage {
public:
    const char* name() const override { return "OSC_DETECT"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        int np = space.n_n_geminals();
        const double oscillation_threshold = 0.15;

        if (ctx.scf_iteration >= 5 && !ctx.fon_oscillation_frozen) {
            bool oscillation_detected = false;
            for (int p = 0; p < np; ++p) {
                double diff_2ago = std::abs(ctx.pre_swap_fon[p] - ctx.prev_prev_pre_swap_fon[p]);
                double diff_1ago = std::abs(ctx.pre_swap_fon[p] - ctx.prev_pre_swap_fon[p]);
                if (diff_2ago < oscillation_threshold && diff_1ago > oscillation_threshold * 0.5 &&
                    diff_2ago < diff_1ago * 0.4) {
                    oscillation_detected = true;
                }
            }

            if (oscillation_detected) {
                ctx.fon_oscillation_count++;
                if (ctx.debug_level >= 1) {
                    outfile->Printf("  [oscillation] count=%d\n", ctx.fon_oscillation_count);
                }
                if (ctx.fon_oscillation_count >= 3) {
                    for (int p = 0; p < np; ++p) {
                        double avg = (ctx.pre_swap_fon[p] + ctx.prev_pre_swap_fon[p]
                                      + ctx.prev_prev_pre_swap_fon[p]) / 3.0;
                        if (avg < 1.0 - 1e-4) avg = 2.0 - avg;
                        fon[p] = avg;
                    }
                    ctx.fon_oscillation_frozen = true;
                    space.set_n_fon_vector(fon);
                    if (ctx.debug_level >= 1) {
                        outfile->Printf("  [FON FROZEN] at average: (");
                        for (int p = 0; p < np; ++p)
                            outfile->Printf("%.6f%s", fon[p], p + 1 < np ? ", " : "");
                        outfile->Printf(")\n");
                    }
                }
            } else {
                ctx.fon_oscillation_count = 0;
            }
        }
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 9: HISTORY -- update FON history vectors
// ---------------------------------------------------------------------------
class HistoryStage final : public FONStage {
public:
    const char* name() const override { return "HISTORY"; }
    FONAction run(std::vector<double>& fon, const std::vector<double>& /*E_micro*/,
                  REKSActiveSpace& /*space*/, FONPipelineContext& ctx) override {
        ctx.prev_prev_fon = ctx.saved_prev_fon;
        ctx.prev_fon = fon;
        ctx.prev_prev_pre_swap_fon = ctx.prev_pre_swap_fon;
        ctx.prev_pre_swap_fon = ctx.pre_swap_fon;
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 10: CONFIG_FON -- per m-geminal m-FON optimization (1D NR per geminal)
// ---------------------------------------------------------------------------
class ConfigFONStage final : public FONStage {
public:
    const char* name() const override { return "CONFIG_FON"; }
    FONAction run(std::vector<double>& /*fon*/, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        FONSolverContext solver_ctx{ctx.scf_iteration, ctx.debug_level, ctx.convergence};
        std::vector<double> w_configs(space.n_configs(), 0.0);
        for (int K = 0; K < space.n_sa_configs(); ++K)
            w_configs[K] = space.sa_config_weight(K);
        if (space.has_hs())
            w_configs[space.hs_config_index()] = space.hs_weight();
        space.optimize_m_geminals(E_micro, w_configs, solver_ctx);
        return FONAction::CONTINUE;
    }
};

// ---------------------------------------------------------------------------
// Stage 11: DIAGNOSTICS -- fill diagnostics snapshot
// ---------------------------------------------------------------------------
class DiagnosticsStage final : public FONStage {
public:
    const char* name() const override { return "DIAGNOSTICS"; }
    FONAction run(std::vector<double>& /*fon*/, const std::vector<double>& E_micro,
                  REKSActiveSpace& space, FONPipelineContext& ctx) override {
        space.fill_fon_diagnostics(E_micro, ctx.pair_symmetric, ctx.was_limited);
        if (ctx.debug_level >= 1) {
            outfile->Printf("\n  === FON Solver Final: E_SA = %20.12f ===\n",
                            space.fon_diagnostics().E_SA);
        }
        return FONAction::DONE;
    }
};

}  // anonymous namespace

// ============================================================================
// REKSActiveSpace: build_default_pipeline
// ============================================================================

void REKSActiveSpace::build_default_pipeline() {
    fon_pipeline_ = FONPipeline();  // reset
    fon_pipeline_.add(std::make_unique<InitStage>());
    fon_pipeline_.add(std::make_unique<FreezeStage>());
    fon_pipeline_.add(std::make_unique<OscFreezeStage>());
    fon_pipeline_.add(std::make_unique<SymmetryStage>());

    // Dispatch: config decomposition for multi-pair multi-config, else direct SA opt
    bool use_decomp = (n_sa_configs() > 1 && n_n_geminals() > 1);
    if (use_decomp) {
        fon_pipeline_.add(std::make_unique<ConfigDecompStage>());
    } else {
        fon_pipeline_.add(std::make_unique<TROptStage>());
    }

    fon_pipeline_.add(std::make_unique<LimitingStage>());
    fon_pipeline_.add(std::make_unique<OrbSwapStage>());
    fon_pipeline_.add(std::make_unique<OscDetectStage>());
    fon_pipeline_.add(std::make_unique<HistoryStage>());

    // ConfigFONStage only for non-decomp path (decomp handles config FON internally)
    if (!use_decomp) {
        fon_pipeline_.add(std::make_unique<ConfigFONStage>());
    }

    fon_pipeline_.add(std::make_unique<DiagnosticsStage>());
}

// ============================================================================
// REKSActiveSpace: solve_fon (pipeline-based)
// ============================================================================

void REKSActiveSpace::solve_fon(const std::vector<double>& E_micro,
                                 const FONSolverContext& ctx) {
    timer_on("REKS: solve_fon");
    // Lazy init of persistent context
    if (fon_ctx_.prev_fon.empty()) {
        init_fon_solver_state();
    }

    // Build default pipeline if not yet configured
    if (fon_pipeline_.empty()) {
        build_default_pipeline();
    }

    // Copy per-iteration context
    fon_ctx_.scf_iteration = ctx.scf_iteration;
    fon_ctx_.debug_level = ctx.debug_level;
    fon_ctx_.convergence = ctx.convergence;

    // Reset per-iteration scratch
    fon_ctx_.was_limited = false;

    std::vector<double> fon = get_n_fon_vector();
    fon_diagnostics_.reset();

    fon_pipeline_.run(fon, E_micro, *this, fon_ctx_);
    timer_off("REKS: solve_fon");
}

// ============================================================================
// REKSActiveSpace: fill_fon_diagnostics
// ============================================================================

void REKSActiveSpace::fill_fon_diagnostics(const std::vector<double>& E_micro,
                                            const std::vector<bool>& pair_symmetric,
                                            bool was_limited) {
    int np = n_n_geminals();
    fon_diagnostics_.reset();
    fon_diagnostics_.valid = true;
    fon_diagnostics_.n_fon = np;
    fon_diagnostics_.E_SA = compute_target_energy(E_micro);
    fon_diagnostics_.trust_radius = fon_ctx_.trust_radius;
    fon_diagnostics_.oscillation_frozen = fon_ctx_.fon_oscillation_frozen;
    fon_diagnostics_.fon_limited = was_limited;

    auto final_fon = get_n_fon_vector();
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
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& active_eri) const {

    const int n = n_si_states();
    std::vector<double> H(n * n, 0.0);

    // Diagonal: config energies
    for (int K = 0; K < n; ++K) {
        H[K * n + K] = compute_energy_for_config(K, E_micro);
    }

    // Off-diagonal: per-N,N data (epsilon couplings, delta integrals)
    fill_SI_hamiltonian(H, n, E_micro, F_alpha_MO, F_beta_MO,
                        lagrangians, active_mo_indices, active_eri);

    // B50 scaling for K2c-only off-diagonal elements (DFT/MRCI correction).
    // For DFT functionals, 4-index ERI replace XC kernel in these elements;
    // the B50 formula compensates for this approximation.
    // Eq. B50, Filatov/Martinez/Kim, JCP 147, 064104 (2017):
    //   H_kl_scaled = p1 * H_kl * exp(-p2 * (E_k - E_l)^4)
    // Parameters from Grimme & Waletzke, JCP 111, 5645 (1999).
    // For HF (x_alpha = 1.0): exchange is exact, no scaling needed.
    if (x_alpha_ < 1.0 - 1e-10) {
        auto b50_pairs = get_b50_element_pairs();
        if (!b50_pairs.empty()) {
            constexpr double p1 = 0.619;
            constexpr double p2 = 3.27;
            for (auto [i, j] : b50_pairs) {
                double dE = H[i * n + i] - H[j * n + j];
                double dE4 = dE * dE * dE * dE;
                double scale = p1 * std::exp(-p2 * dE4);
                H[i * n + j] *= scale;
                H[j * n + i] *= scale;
            }
        }
    }

    // Overlap matrix (identity for orthogonal SI, non-trivial for S != I)
    std::vector<double> S(n * n, 0.0);
    fill_SI_overlap(S, n);

    // Print SI Hamiltonian and overlap diagnostics
    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("  SI Hamiltonian (%dx%d):\n", n, n);
    outfile->Printf("  Diagonal (config energies):\n");
    for (int K = 0; K < n; ++K) {
        outfile->Printf("    H[%2d,%2d] = %20.12f\n", K, K, H[K * n + K]);
    }
    outfile->Printf("  Off-diagonal (non-zero couplings):\n");
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (std::abs(H[i * n + j]) > 1e-14) {
                outfile->Printf("    H[%2d,%2d] = %20.12f\n", i, j, H[i * n + j]);
            }
        }
    }
    outfile->Printf("  Overlap S diagonal:\n");
    for (int i = 0; i < n; ++i) {
        outfile->Printf("    S[%2d,%2d] = %20.12f\n", i, i, S[i * n + i]);
    }
    outfile->Printf("  Overlap S off-diagonal (non-zero):\n");
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (std::abs(S[i * n + j]) > 1e-14) {
                outfile->Printf("    S[%2d,%2d] = %20.12f\n", i, j, S[i * n + j]);
            }
        }
    }
    outfile->Printf("  ============================================================\n");

    return diagonalize_hamiltonian(std::move(H), std::move(S), n);
}

// ============================================================================
// REKSActiveSpace: diagonalize_hamiltonian (shared SI utility)
// ============================================================================

REKSActiveSpace::SIResult REKSActiveSpace::diagonalize_hamiltonian(
    std::vector<double> H, std::vector<double> S, int n) const {
    SIResult result;
    result.n_states = n;
    result.hamiltonian = H;  // save before solver destroys it
    result.overlap = S;      // save before solver destroys it

    // Detect S = I: check max off-diagonal element
    double max_offdiag = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            max_offdiag = std::max(max_offdiag, std::abs(S[i * n + j]));

    std::vector<double> evals, evecs;
    if (max_offdiag < 1e-12) {
        // Standard eigenproblem: S = I, use Jacobi
        outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        jacobi_diagonalize(H.data(), n, evals, evecs);
    } else {
        // Generalized eigenproblem: H*c = E*S*c with regularized Lowdin
        // Diagnose overlap matrix before solving
        std::vector<double> S_diag(S);  // copy for diagnostics
        std::vector<double> s_evals, s_evecs;
        jacobi_diagonalize(S_diag.data(), n, s_evals, s_evecs);

        constexpr double sigma = 1e-10;
        constexpr double mu = 10.0;
        double s_min = *std::min_element(s_evals.begin(), s_evals.end());
        double s_max = *std::max_element(s_evals.begin(), s_evals.end());
        int n_near_null = 0;
        for (int i = 0; i < n; ++i) {
            if (s_evals[i] < sigma) ++n_near_null;
        }

        outfile->Printf("\n  SI Eigenproblem: generalized (S != I), dimension %d\n", n);
        outfile->Printf("  Regularization: Tikhonov + penalty (sigma = %.0e, mu = %.0e, E_penalty = %.0f)\n",
                        sigma, mu, mu / sigma);
        outfile->Printf("  Overlap S eigenvalues:\n");
        for (int i = 0; i < n; ++i) {
            const char* flag = (s_evals[i] < sigma) ? "  [NULL-SPACE]" : "";
            outfile->Printf("    s[%2d] = %14.6e%s\n", i, s_evals[i], flag);
        }
        outfile->Printf("  Physical: %d / %d states, null-space: %d (s < sigma)\n",
                        n - n_near_null, n, n_near_null);
        outfile->Printf("  s_min = %.6e, s_max = %.6e\n", s_min, s_max);

        generalized_diagonalize(H.data(), S.data(), n, evals, evecs, sigma, mu);
    }

    result.energies = std::move(evals);
    // Transpose: evecs has columns = eigenvectors (both solvers), convert to rows
    result.coeffs.resize(n * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            result.coeffs[i * n + j] = evecs[j * n + i];

    // Print SI eigenvalues with dominant configuration composition.
    // Weights are Mulliken-like populations w_j = c_j * (S c)_j in the
    // (in general) non-orthogonal SI basis. They satisfy sum_j w_j = c^T S c,
    // which equals 1 for physical eigenvectors of the generalized problem
    // and ~0 for null-space artifacts of Tikhonov regularization.
    // For S = I this reduces to w_j = |c_j|^2 (backward compatible).
    // Diagnosis is driven by c^T S c, not by the sign of the eigenvalue:
    //   |c^T S c| ~ 1  -> physical eigenvector (composition meaningful)
    //   |c^T S c| ~ 0  -> Tikhonov-regularized null-space artifact
    // A positive eigenvalue is not by itself unphysical — it is a real
    // high-lying SI state (e.g. unbound at the current geometry).
    auto names = get_si_config_names();
    outfile->Printf("  SI eigenvalues and composition (|w_j| > 5%%, w_j = c_j*(Sc)_j):\n");
    std::vector<double> Sc(n);
    for (int i = 0; i < n; ++i) {
        std::fill(Sc.begin(), Sc.end(), 0.0);
        double cSc = 0.0;
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                Sc[j] += result.overlap[j * n + k] * result.coeffs[i * n + k];
            }
            cSc += result.coeffs[i * n + j] * Sc[j];
        }

        const char* flag = (std::abs(cSc) < 0.5) ? "  [null-space]" : "";
        outfile->Printf("    E[%2d] = %20.12f%s  ", i, result.energies[i], flag);

        if (std::abs(cSc) < 0.5) {
            outfile->Printf("[c^T S c = %.2e]\n", cSc);
            continue;
        }

        std::vector<std::pair<double, int>> contribs;
        for (int j = 0; j < n; ++j) {
            double w = result.coeffs[i * n + j] * Sc[j];
            if (std::abs(w) > 0.05) contribs.push_back({w, j});
        }
        std::sort(contribs.begin(), contribs.end(),
                  [](const auto& a, const auto& b) {
                      return std::abs(a.first) > std::abs(b.first);
                  });
        for (const auto& [w, j] : contribs) {
            const char* name = (j < static_cast<int>(names.size())) ? names[j].c_str() : "?";
            outfile->Printf(" %s(%+3.0f%%)", name, w * 100.0);
        }
        outfile->Printf("\n");
    }

    return result;
}

// ============================================================================
// REKSActiveSpace: fill_SI_overlap (default: identity)
// ============================================================================

void REKSActiveSpace::fill_SI_overlap(std::vector<double>& S, int n) const {
    std::fill(S.begin(), S.end(), 0.0);
    for (int i = 0; i < n; ++i) S[i * n + i] = 1.0;
}

// ============================================================================
// REKSActiveSpace: fill_diabatic_RDM (default: throw)
// ============================================================================
//
// SA-only variants inherit this default (no SI -> no 1-RDM). SI variants
// whose codegen has emitted an override flip has_diabatic_rdm() to true,
// so the orchestrator never reaches this throw path for them.

void REKSActiveSpace::fill_diabatic_RDM(
    std::vector<double>& /*rho*/, int /*n_si*/, int /*n_active*/) const {
    throw PSIEXCEPTION(
        "REKSActiveSpace::fill_diabatic_RDM: not implemented for this variant. "
        "Either codegen has not emitted an override yet, or this is an "
        "SA-only module called incorrectly.");
}

// ============================================================================
// REKSActiveSpace: compute_state_natural_orbitals (template method)
// ============================================================================
//
// Builds rho^(IJ) tensor (codegen fills off-diagonal, base fills diagonal),
// contracts with SI eigenvectors to obtain rho^(k), and diagonalizes each
// state-resolved 1-RDM into natural occupations + orbitals (active basis).

std::vector<double>
REKSActiveSpace::build_diabatic_RDM_tensor(int n_si) const {
    timer_on("REKS: build_diabatic_RDM_tensor");
    const int N     = n_orbitals();
    const int n_mic = n_microstates();
    const size_t N2 = static_cast<size_t>(N) * N;

    // Layout: rho[((K*n_si + L)*N + p)*N + q]
    // Order matters: codegen writes off-diagonal (K != L) FIRST. Any
    // spurious write into a K=L slab is overwritten by the hard diagonal
    // assignment below.
    std::vector<double> rho(static_cast<size_t>(n_si) * n_si * N2, 0.0);

    fill_diabatic_RDM(rho, n_si, N);

    // Diagonal (K = L): rho^(KK)_{pp} = sum_M C_M^(K) * (alpha_occ(M,p) +
    // beta_occ(M,p)). Off-diagonal entries (p != q) within each diagonal
    // block are identically zero in REKS (real microstate occupations).
    std::vector<double> C_M(n_mic);
    for (int K = 0; K < n_si; ++K) {
        compute_config_weights(K, C_M);
        double* block = &rho[(static_cast<size_t>(K) * n_si + K) * N2];
        for (int p = 0; p < N; ++p) {
            double n_p = 0.0;
            for (int M = 0; M < n_mic; ++M) {
                n_p += C_M[M] * (alpha_occ(M, p) + beta_occ(M, p));
            }
            block[p * N + p] = n_p;
        }
    }
    timer_off("REKS: build_diabatic_RDM_tensor");
    return rho;
}

std::vector<double>
REKSActiveSpace::compute_cross_state_RDM(const SIResult& sir) const {
    if (sir.n_states < 1) return {};

    const int n_si = sir.n_states;
    const int N    = n_orbitals();
    const size_t N2 = static_cast<size_t>(N) * N;

    // Step 1. Diabatic tensor rho^(KL).
    std::vector<double> rho_diab = build_diabatic_RDM_tensor(n_si);

    // Step 2. Adiabatic contraction: rho_adiab[I][J] = sum_KL c_I^K c_J^L rho_diab[K][L].
    // sir.coeffs is row-major [I*n_si + K] = c_I^K (row I = eigenvector I).
    std::vector<double> rho_adiab(static_cast<size_t>(n_si) * n_si * N2, 0.0);
    for (int I = 0; I < n_si; ++I) {
        for (int J = 0; J < n_si; ++J) {
            double* out_blk = &rho_adiab[(static_cast<size_t>(I) * n_si + J) * N2];
            for (int K = 0; K < n_si; ++K) {
                const double cI_K = sir.coeffs[static_cast<size_t>(I) * n_si + K];
                if (cI_K == 0.0) continue;
                for (int L = 0; L < n_si; ++L) {
                    const double w = cI_K * sir.coeffs[static_cast<size_t>(J) * n_si + L];
                    if (w == 0.0) continue;
                    const double* in_blk =
                        &rho_diab[(static_cast<size_t>(K) * n_si + L) * N2];
                    for (size_t pq = 0; pq < N2; ++pq)
                        out_blk[pq] += w * in_blk[pq];
                }
            }
        }
    }
    return rho_adiab;
}

REKSActiveSpace::StateNaturalOrbitals
REKSActiveSpace::compute_state_natural_orbitals(const SIResult& sir) const {
    StateNaturalOrbitals out;
    if (sir.n_states < 1) return out;

    const int n_si  = sir.n_states;
    const int N     = n_orbitals();
    const int N2    = N * N;

    out.n_states = n_si;
    out.n_active = N;
    out.occupations.assign(static_cast<size_t>(n_si) * N,  0.0);
    out.orbitals   .assign(static_cast<size_t>(n_si) * N2, 0.0);
    out.rdm        .assign(static_cast<size_t>(n_si) * N2, 0.0);

    // ---- Step 1. Diabatic rho^(IJ) tensor (off-diagonal codegen + diagonal FON). ----
    std::vector<double> rho_IJ = build_diabatic_RDM_tensor(n_si);

    // ---- Step 2. Contract c_I^(k) c_J^(k) rho^(IJ) -> rho^(k) ----
    //
    // sir.coeffs is row-major [k*n_si + I] = c_I^(k).
    for (int k = 0; k < n_si; ++k) {
        const double* c = &sir.coeffs[static_cast<size_t>(k) * n_si];
        double* rho_k = &out.rdm[static_cast<size_t>(k) * N2];
        for (int I = 0; I < n_si; ++I) {
            for (int J = 0; J < n_si; ++J) {
                const double w = c[I] * c[J];
                if (w == 0.0) continue;
                const double* blk = &rho_IJ[(static_cast<size_t>(I) * n_si + J) * N2];
                for (int pq = 0; pq < N2; ++pq) rho_k[pq] += w * blk[pq];
            }
        }
    }

    // ---- Step 3. Diagonalize each rho^(k) ----
    //
    // jacobi_diagonalize sorts ascending; FON convention is descending.
    std::vector<double> work(N2);
    std::vector<double> evals, evecs;
    for (int k = 0; k < n_si; ++k) {
        std::memcpy(work.data(), &out.rdm[static_cast<size_t>(k) * N2],
                    N2 * sizeof(double));
        jacobi_diagonalize(work.data(), N, evals, evecs);
        for (int alpha = 0; alpha < N; ++alpha) {
            const int src = N - 1 - alpha;
            out.occupations[static_cast<size_t>(k) * N + alpha] = evals[src];
            for (int p = 0; p < N; ++p) {
                out.orbitals[static_cast<size_t>(k) * N2 + p * N + alpha]
                    = evecs[p * N + src];
            }
        }
    }

    return out;
}

}  // namespace reks
}  // namespace psi
