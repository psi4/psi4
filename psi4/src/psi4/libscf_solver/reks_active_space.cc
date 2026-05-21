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
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"
#include <stdexcept>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>

namespace psi {
namespace reks {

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
                                                         double w_pps, int scheme,
                                                         bool include_hs) {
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

// FONs live in reel_->fon_state when reel_ is set; n_geminals_[g] / m_geminals_[g]
// mirror them so direct reads of n_geminals_[g].fon_p inside generated
// reksNN_*_scf.cc / *_postscf.cc keep seeing the current value. [KKK]

REKSActiveSpace::Geminal REKSActiveSpace::n_geminal(int g) const {
    Geminal out = n_geminals_[g];
    if (reel_) {
        const auto& fon = reel_->fon_state.n_fons[g];
        out.fon_p = fon.p;
        out.fon_q = fon.q;
    }
    return out;
}

REKSActiveSpace::Geminal REKSActiveSpace::m_geminal(int g) const {
    Geminal out = m_geminals_[g];
    if (reel_) {
        const auto& fon = reel_->fon_state.m_fons[g];
        out.fon_p = fon.p;
        out.fon_q = fon.q;
    }
    return out;
}

void REKSActiveSpace::set_n_fon(int g, double v) {
    n_geminals_[g].set(v);
    if (reel_) {
        reel_->fon_state.n_fons[g] = {v, 2.0 - v};
    }
}

void REKSActiveSpace::set_m_fon(int g, double v) {
    m_geminals_[g].set(v);
    if (reel_) {
        reel_->fon_state.m_fons[g] = {v, 2.0 - v};
    }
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

    std::vector<std::string> labels(n);
    int max_w = 0;
    for (int L = 0; L < n; ++L) {
        labels[L] = microstate_label(L);
        max_w = std::max(max_w, static_cast<int>(labels[L].size()));
    }

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return E_micro[a] < E_micro[b]; });

    outfile->Printf("    Microstate Energies (sorted by energy)\n");
    outfile->Printf("    --------------------------------------\n");
    for (int L : order) {
        outfile->Printf("      E[%-*s] = %20.12f Ha\n", max_w, labels[L].c_str(), E_micro[L]);
    }
    outfile->Printf("    --------------------------------------\n\n");
}

void REKSActiveSpace::print_lagrangian_eri_table(const ActiveEriTiles& pair_eris) const {
    const int N = n_orbitals();
    if (N < 2) return;

    // Build canonical pair list (p<q) and pair labels "pq" from orbital labels.
    auto orb_labels = get_orbital_labels();
    auto orb_label = [&](int p) -> std::string {
        return (p < static_cast<int>(orb_labels.size())) ? orb_labels[p]
                                                         : std::string(1, 'a' + p);
    };

    std::vector<std::pair<int,int>> pairs;
    pairs.reserve(static_cast<size_t>(N) * (N - 1) / 2);
    for (int p = 0; p < N; ++p)
        for (int q = p + 1; q < N; ++q) pairs.emplace_back(p, q);
    const int M = static_cast<int>(pairs.size());

    std::vector<std::string> pair_label(M);
    for (int i = 0; i < M; ++i) pair_label[i] = orb_label(pairs[i].first) + orb_label(pairs[i].second);

    // eps_pq lookup: lagrangians_ indexed by get_lagrangian_pairs(). Build a
    // dense N*N orbital-indexed scratch so we can read by canonical (p,q).
    const auto& lag_pairs = get_lagrangian_pairs();
    std::vector<double> eps_orb(static_cast<size_t>(N) * N, 0.0);
    for (size_t k = 0; k < lag_pairs.size() && k < lagrangians_.size(); ++k) {
        const int i = lag_pairs[k].orb_from;
        const int j = lag_pairs[k].orb_to;
        if (i < 0 || j < 0 || i >= N || j >= N) continue;
        eps_orb[i * N + j] = lagrangians_[k];
        eps_orb[j * N + i] = lagrangians_[k];
    }

    const bool have_eris = !pair_eris.empty() && pair_eris.n_active() == N;

    // Row: "pq  eps_pq  (pq|st)..." with diagonal "--". Rule min 85c fits REKS(4,4) M=6;
    // scales with M for REKS(6,6) M=15.
    const int eri_cell_w = 11;  // " %10.6f"
    const int header_w = 2 + 4 + 4 + 10 + 3 + eri_cell_w * M + 1;
    const int rule_w = std::max(85, header_w);
    std::string rule(rule_w, '-');

    outfile->Printf("\n    Lagrangian eps_pq and ERI (pq|st) for building SSR(%d,%d) Hamiltonian matrix\n",
                    n_electrons(), N);
    outfile->Printf("    %s\n", rule.c_str());
    outfile->Printf("      pq      eps_pq    st:");
    for (int j = 0; j < M; ++j) outfile->Printf(" %10s", pair_label[j].c_str());
    outfile->Printf("\n");
    outfile->Printf("    %s\n", rule.c_str());
    for (int i = 0; i < M; ++i) {
        const int p = pairs[i].first;
        const int q = pairs[i].second;
        const double eps_pq = eps_orb[p * N + q];
        outfile->Printf("      %-2s  %10.6f      ", pair_label[i].c_str(), eps_pq);
        for (int j = 0; j < M; ++j) {
            if (i == j) {
                outfile->Printf("     --    ");
            } else if (have_eris) {
                const int s = pairs[j].first;
                const int t = pairs[j].second;
                const double v = pair_eris.at(p, q, s, t);
                outfile->Printf(" %10.6f", v);
            } else {
                outfile->Printf("        - ");
            }
        }
        outfile->Printf("\n");
    }
    outfile->Printf("    %s\n", rule.c_str());
    if (!have_eris) {
        outfile->Printf("    (ERI (pq|st) not provided; showing eps_pq column only)\n");
    }
}

void REKSActiveSpace::print_si_matrix(const char* title, const std::vector<double>& M, int nsi,
                                      const std::vector<int>& K_indices) const {
    if (nsi <= 0 || static_cast<int>(M.size()) < nsi * nsi) return;

    auto hnames = get_si_config_names();
    const int ncol = std::max(1, kSIBlockColumns);
    const int nblocks = (nsi + ncol - 1) / ncol;
    const bool use_slice = static_cast<int>(K_indices.size()) == nsi;

    auto label_at = [&](int i) -> std::string {
        const int K = use_slice ? K_indices[i] : i;
        if (K >= 0 && K < static_cast<int>(hnames.size())) return hnames[K];
        return "cfg" + std::to_string(K);
    };

    outfile->Printf("\n    %s (%dx%d)\n", title, nsi, nsi);
    outfile->Printf("    -----------------------------------------\n");
    for (int b = 0; b < nblocks; ++b) {
        const int j0 = b * ncol;
        const int j1 = std::min(j0 + ncol, nsi);
        outfile->Printf("      %-12s", "");
        for (int j = j0; j < j1; ++j) {
            outfile->Printf("  %12s", label_at(j).c_str());
        }
        outfile->Printf("\n");
        for (int i = 0; i < nsi; ++i) {
            outfile->Printf("      %-12s", label_at(i).c_str());
            for (int j = j0; j < j1; ++j) {
                outfile->Printf("  %+12.6f", M[i * nsi + j]);
            }
            outfile->Printf("\n");
        }
        if (b + 1 < nblocks) outfile->Printf("\n");
    }
    outfile->Printf("    -----------------------------------------\n");
}

void REKSActiveSpace::print_adiabatic_energies(const SIResult& sir) const {
    const int n_print = static_cast<int>(sir.energies.size());
    if (n_print < 1) return;

    outfile->Printf("\n    Adiabatic State Energies\n");
    outfile->Printf("    ------------------------\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("      SSR State S%-2d  %20.12f Ha\n", i, sir.energies[i]);
    }
    outfile->Printf("    ------------------------\n");
}

void REKSActiveSpace::print_excitation_energies(const SIResult& sir) const {
    const int n_print = static_cast<int>(sir.energies.size());
    if (n_print < 2) return;

    outfile->Printf("\n    Excitation Energies (from S0)\n");
    outfile->Printf("    -----------------------------\n");
    for (int i = 1; i < n_print; ++i) {
        const double dE = sir.energies[i] - sir.energies[0];
        outfile->Printf("      S0 -> S%-2d: Delta E = %12.6f Ha = %12.6f eV\n",
                        i, dE, dE * 27.21138624598);
    }
    outfile->Printf("    -----------------------------\n");
}

// REKSGeneratedSpace: intermediate class for code-generated variants.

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
        // HS adds one config; for REKS(2,2) the all-alpha det |a,b| is already
        // microstate 3, so insertion is needed only for n_orb > 2.
        n_configs_ += 1;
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
        set_n_fon(static_cast<int>(i), fons[i]);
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
        set_m_fon(static_cast<int>(i), fons[i]);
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

std::vector<int> REKSActiveSpace::sa_base_patterns() const {
    // Unique base-density patterns used by SA microstates (L = 0..n_sa-1).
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

void REKSActiveSpace::fock_sa_to_macro(
    int L, double Cl,
    double** Fa, double** Fb,
    double** Freks,
    const std::vector<int>& active_mo,
    int Ncore, int N) {

    const int n_active = n_orbitals();
    const auto& micro = microstate(L);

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

    // Active-active coupling, all pairs i<j.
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

// 1D per-m-geminal objective: minimise
//   E(x) = sum_K w_configs[K] * sum_L C_L^K(x) * E_micro[L]
// over x = m_geminals_[g].fon_p with other geminals frozen.
// Caller refreshes w_configs between Newton steps.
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

// 1D per-n-geminal objective; mirror of build_m_geminal_objective on n_geminals_[g].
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
    for (int p = 0; p < np; ++p) {
        std::vector<double> dC(n_microstates()), d2C(n_microstates());
        compute_weight_derivs(dC, d2C, p);
        H[p * np + p] = compute_config_energy(d2C, E_micro);
    }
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


std::vector<double> REKSActiveSpace::initialize_fon_from_ci(
    const std::vector<double>& E_micro, int debug_level, int iteration) const {
    // GVB-PP CI Hamiltonian: CS microstates on diagonal, OS energy diffs as
    // off-diag couplings. Returns FON from the ground-state eigenvector.
    // SOMO units are spectators (must be singly occupied) and don't enter the CI;
    // odd-electron variants where every microstate is OS vs SOMO get FON=1.0.

    std::vector<int> gvb_map;
    int N = 1;
    for (int u = 0; u < n_units(); ++u) {
        if (unit(u).is_somo()) continue;
        gvb_map.push_back(u);
        N *= unit(u).n_orbitals();  // GVB(2,2): 2, GVB(2,3): 3
    }
    const int U_gvb = static_cast<int>(gvb_map.size());

    // All units are SOMOs -> no FON degrees of freedom.
    if (U_gvb == 0) {
        return std::vector<double>(n_n_geminals(), 1.0);
    }

    // Step 1: collect GVB-CS microstates (each GVB unit has exactly one orbital
    // doubly occupied, every SOMO singly occupied). cs_bits[i][g] = orbital
    // doubly occupied in GVB unit g of microstate i.
    std::vector<int> cs_indices;
    std::vector<std::vector<int>> cs_bits;
    cs_indices.reserve(N);
    cs_bits.reserve(N);

    const int n_sa_micro = n_sa_microstates();
    for (int L = 0; L < n_sa_micro; L++) {
        const auto& ms = microstate(L);
        bool somo_ok = true;
        for (int u = 0; u < n_units(); ++u) {
            if (!unit(u).is_somo()) continue;
            if (ms.occupation(unit(u).orbitals[0]) != 1) { somo_ok = false; break; }
        }
        if (!somo_ok) continue;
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
                    gvb_cs = false; break;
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

    // Step 2: per-pair coupling = E[Sz=0] - E[Sz=1] over OS microstates that
    // single-occupy orbitals (j1,j2) of unit g while spectator GVB units stay
    // bonding and SOMOs stay singly occupied.
    auto matches_coupling_pattern = [&](int L, int g, int j1, int j2) -> bool {
        const auto& ms = microstate(L);
        const auto& uu = unit(gvb_map[g]);
        if (ms.alpha[uu.orbitals[j1]] != 1) return false;
        if (ms.alpha[uu.orbitals[j2]] + ms.beta[uu.orbitals[j2]] != 1) return false;
        for (int m = 0; m < uu.n_orbitals(); m++) {
            if (m == j1 || m == j2) continue;
            if (ms.occupation(uu.orbitals[m]) != 0) return false;
        }
        for (int g2 = 0; g2 < U_gvb; g2++) {
            if (g2 == g) continue;
            const auto& uj = unit(gvb_map[g2]);
            if (ms.occupation(uj.orbitals[0]) != 2) return false;
            for (int m = 1; m < uj.n_orbitals(); m++) {
                if (ms.occupation(uj.orbitals[m]) != 0) return false;
            }
        }
        for (int u = 0; u < n_units(); ++u) {
            if (!unit(u).is_somo()) continue;
            if (ms.occupation(unit(u).orbitals[0]) != 1) return false;
        }
        return true;
    };

    // coupling_mat[g][j1*K_g + j2] symmetric, size K_g*K_g per unit.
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

    // Step 3: weak-coupling check (max coupling per unit vs threshold).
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

    // Step 4: build N x N CI Hamiltonian (column-major). Off-diag couplings
    // populated only when two CS states differ in exactly one GVB unit.
    std::vector<double> H(N * N, 0.0);
    for (int i = 0; i < N; i++) {
        H[i + N * i] = E_micro[cs_indices[i]];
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

    // Step 6: per-orbital FON_j = 2 * sum_{i: cs_bits[i][g]==j} c_i^2 from
    // the ground-state eigenvector; constraint orbital follows from n_elec.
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

    // Step 7: weak-coupling override + interior clamping.
    for (int g = 0; g < U_gvb; g++) {
        const auto& uu = unit(gvb_map[g]);
        if (fix_unit[g]) {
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

// Post-SCF Stage II m-FON optimization (scheme>0 geminals). Per primary K-group:
// 1D multistart NR (lower/upper-bound seeds, keep best) for size 1, 2D joint NR
// with golden-LS for size 2. Outer Gauss-Seidel until max_delta < TOL.
// Single-shot per SI cycle (m_post_scf_optimized_).
void REKSActiveSpace::optimize_m_geminals_post_scf(
    const std::vector<double>& E_micro,
    int debug_level) {
    if (m_post_scf_optimized_) return;
    timer_on("REKS: optimize_m_geminals_post_scf");

    constexpr int MAX_OUTER = 5;
    constexpr double TOL = 1e-7;

    auto preset = Config1DNR::post_scf_preset();
    auto mcfg = make_microsolver_config(preset, debug_level);
    mcfg.upper_bound = 2.0 - 1e-8;  // C_K singular at 2.0

    const int n_mg = n_m_geminals();
    const int nc = n_configs();

    // Group scheme>0 m-geminals by primary K = contribs[0].config_K
    // (each non-SA primary config -> own NR; DES/DOSS/DSPS reuse via shared storage).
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
                // 2D joint NR; cross-term Hessian via compute_m_mixed_weight_derivs.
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
                    return std::vector<double>{d2E_ii, d2E_ij, d2E_ij, d2E_jj};
                };

                const double old_i = m_geminals_[g_i].fon_p;
                const double old_j = m_geminals_[g_j].fon_p;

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

// Mirror of optimize_m_geminals_post_scf for n-FON.
void REKSActiveSpace::optimize_n_geminals_post_scf(
    const std::vector<double>& E_micro,
    int debug_level) {
    if (n_post_scf_optimized_) return;
    timer_on("REKS: optimize_n_geminals_post_scf");

    constexpr int MAX_OUTER = 5;
    constexpr double TOL = 1e-7;

    auto preset = Config1DNR::post_scf_preset();
    auto mcfg = make_microsolver_config(preset, debug_level);
    mcfg.upper_bound = 2.0 - 1e-8;  // C_K singular at 2.0

    const int n_ng = n_n_geminals();
    const int nc = n_configs();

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


REKSActiveSpace::SIResult REKSActiveSpace::compute_SI_energies(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri) const {

    const int n = n_si_states();
    std::vector<double> H(n * n, 0.0);

    for (int K = 0; K < n; ++K) {
        H[K * n + K] = compute_energy_for_config(K, E_micro);
    }

    fill_SI_hamiltonian(H, n, E_micro, F_alpha_MO, F_beta_MO,
                        lagrangians, active_mo_indices, active_eri);

    // Skipped for HF (x_alpha=1, exchange exact).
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

    std::vector<double> S(n * n, 0.0);
    fill_SI_overlap(S, n);

    return diagonalize_hamiltonian(std::move(H), std::move(S), n);
}

REKSActiveSpace::SIResult REKSActiveSpace::diagonalize_hamiltonian(
    std::vector<double> H, std::vector<double> S, int n) const {
    SIResult result;
    result.n_states = n;
    result.hamiltonian = H;
    result.overlap = S;

    double max_offdiag = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            max_offdiag = std::max(max_offdiag, std::abs(S[i * n + j]));

    std::vector<double> evals, evecs;
    if (max_offdiag < 1e-12) {
        outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        jacobi_diagonalize(H.data(), n, evals, evecs);
    } else {
        // H c = E S c with regularized Lowdin; diagnose S spectrum first.
        std::vector<double> S_diag(S);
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
    // Transpose evecs (columns = eigenvectors) to row-major rows.
    result.coeffs.resize(n * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            result.coeffs[i * n + j] = evecs[j * n + i];

    // SI composition with Mulliken weights w_j = c_j*(Sc)_j; |c^T S c|~1 = physical
    // eigenvector, ~0 = Tikhonov null-space artifact (positive E is OK on its own).
    result.mulliken_weights.assign(n, 0.0);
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
        result.mulliken_weights[i] = cSc;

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

void REKSActiveSpace::fill_SI_overlap(std::vector<double>& S, int n) const {
    std::fill(S.begin(), S.end(), 0.0);
    for (int i = 0; i < n; ++i) S[i * n + i] = 1.0;
}

// SA-only variants inherit this throw; SI variants with codegen-emitted override
// flip has_diabatic_rdm() to true so the orchestrator never reaches this path.
void REKSActiveSpace::fill_diabatic_RDM(
    std::vector<double>& /*rho*/, int /*n_si*/, int /*n_active*/) const {
    throw PSIEXCEPTION(
        "REKSActiveSpace::fill_diabatic_RDM: not implemented for this variant. "
        "Either codegen has not emitted an override yet, or this is an "
        "SA-only module called incorrectly.");
}

// State natural orbitals: build rho^(IJ) (codegen off-diag + FON diag), contract
// with SI eigenvectors -> rho^(k), diagonalize per state.

std::vector<double>
REKSActiveSpace::build_diabatic_RDM_tensor(int n_si) const {
    timer_on("REKS: build_diabatic_RDM_tensor");
    const int N     = n_orbitals();
    const int n_mic = n_microstates();
    const size_t N2 = static_cast<size_t>(N) * N;

    // Layout rho[((K*n_si+L)*N+p)*N+q]. fill_diabatic_RDM writes off-diag (K!=L)
    // first; the diagonal assignment below overwrites any K=L stray writes.
    std::vector<double> rho(static_cast<size_t>(n_si) * n_si * N2, 0.0);

    fill_diabatic_RDM(rho, n_si, N);

    // Diagonal: rho^(KK)_{pp} = sum_M C_M^(K) * (alpha_occ + beta_occ);
    // off-diagonal p!=q entries inside K=L are identically zero in REKS.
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

    std::vector<double> rho_diab = build_diabatic_RDM_tensor(n_si);

    // rho_adiab[I,J] = sum_{K,L} c_I^K c_J^L rho_diab[K,L]; sir.coeffs row-major c_I^K.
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

    std::vector<double> rho_IJ = build_diabatic_RDM_tensor(n_si);

    // rho^(k) = c_I^(k) c_J^(k) rho^(IJ); sir.coeffs row-major c_I^(k).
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

    // jacobi_diagonalize sorts ascending; reverse to FON descending.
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

// =====================================================================
// ActiveEriTiles
// =====================================================================

ActiveEriTiles::ActiveEriTiles(int N, std::vector<std::pair<int,int>> canonical_keys)
    : N_(N), keys_(std::move(canonical_keys)) {
    if (N_ < 0) {
        throw std::invalid_argument("ActiveEriTiles: N must be non-negative");
    }
    for (size_t p = 0; p < keys_.size(); ++p) {
        const auto& kv = keys_[p];
        if (kv.first < 0 || kv.second < kv.first || kv.second >= N_) {
            throw std::invalid_argument(
                "ActiveEriTiles: invalid pair (" + std::to_string(kv.first) + "," +
                std::to_string(kv.second) + ") for N=" + std::to_string(N_) +
                "; expected 0 <= k <= l < N");
        }
        if (p > 0 && !(keys_[p - 1] < kv)) {
            throw std::invalid_argument(
                "ActiveEriTiles: keys must be lexicographically strictly sorted "
                "(no duplicates)");
        }
    }
    tiles_.assign(keys_.size(), std::vector<double>(static_cast<size_t>(N_) * N_, 0.0));
}

double ActiveEriTiles::at(int i, int j, int k, int l) const {
    if (i < 0 || j < 0 || i >= N_ || j >= N_) {
        throw std::out_of_range("ActiveEriTiles::at: (i,j) out of [0,N)");
    }
    const std::pair<int,int> key = (k <= l) ? std::make_pair(k, l) : std::make_pair(l, k);
    auto it = std::lower_bound(keys_.begin(), keys_.end(), key);
    if (it == keys_.end() || *it != key) {
        throw std::out_of_range(
            "ActiveEriTiles::at: pair (" + std::to_string(key.first) + "," +
            std::to_string(key.second) + ") not registered (codegen-bug guard)");
    }
    const size_t p = static_cast<size_t>(it - keys_.begin());
    return tiles_[p][static_cast<size_t>(i) * N_ + j];
}

bool ActiveEriTiles::has_pair(int k, int l) const {
    const std::pair<int,int> key = (k <= l) ? std::make_pair(k, l) : std::make_pair(l, k);
    return std::binary_search(keys_.begin(), keys_.end(), key);
}

double* ActiveEriTiles::tile_data(int k, int l) {
    const std::pair<int,int> key = (k <= l) ? std::make_pair(k, l) : std::make_pair(l, k);
    auto it = std::lower_bound(keys_.begin(), keys_.end(), key);
    if (it == keys_.end() || *it != key) {
        throw std::out_of_range(
            "ActiveEriTiles::tile_data: pair (" + std::to_string(key.first) + "," +
            std::to_string(key.second) + ") not registered");
    }
    const size_t p = static_cast<size_t>(it - keys_.begin());
    return tiles_[p].data();
}

}  // namespace reks
}  // namespace psi
