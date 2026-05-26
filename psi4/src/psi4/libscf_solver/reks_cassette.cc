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

#include "reks_cassette.h"

#include <set>
#include <utility>

namespace psi {
namespace reks {
namespace studio {

namespace {

template <class T>
std::vector<T> sorted_unique_from_set(const std::set<T>& s) {
    return std::vector<T>(s.begin(), s.end());
}

}  // namespace

Cassette make_cassette(Catalog           catalog,
                       std::vector<int>    K_indices,
                       std::vector<double> K_weights) {
    Cassette c;
    c.catalog_   = catalog;
    c.variant   = catalog.variant;
    c.K_indices = std::move(K_indices);
    c.K_weights = std::move(K_weights);

    std::set<int>           ms_set, ngem_set, mgem_set;
    std::set<DeltaKey>      delta_set;
    std::set<LagrangianKey> lagr_set;

    // Diagonal contributions: every K in K_indices participates as H[K, K].
    for (int K : c.K_indices) {
        const auto& d = catalog.data->diag_deps[K];
        ms_set  .insert(d.microstate_writes.begin(), d.microstate_writes.end());
        ngem_set.insert(d.n_geminal_reads .begin(), d.n_geminal_reads .end());
        mgem_set.insert(d.m_geminal_reads .begin(), d.m_geminal_reads .end());
    }

    // Off-diagonal contributions: ordered pairs (K_i, K_j) with K_i != K_j.
    // pair_deps_lookup returns nullptr for pairs with zero deps (sparse).
    const int n = static_cast<int>(c.K_indices.size());
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i == j) continue;
            const PairDeps* p = catalog.fns->pair_deps_lookup(c.K_indices[i],
                                                              c.K_indices[j]);
            if (!p) continue;
            ms_set    .insert(p->fock_footprint    .begin(), p->fock_footprint    .end());
            ngem_set  .insert(p->n_geminal_reads  .begin(), p->n_geminal_reads  .end());
            mgem_set  .insert(p->m_geminal_reads  .begin(), p->m_geminal_reads  .end());
            delta_set .insert(p->delta_reads      .begin(), p->delta_reads      .end());
            lagr_set  .insert(p->lagrangian_reads .begin(), p->lagrangian_reads .end());
        }
    }

    c.microstates_active = sorted_unique_from_set(ms_set);
    c.n_geminals_active         = sorted_unique_from_set(ngem_set);
    c.m_geminals_active         = sorted_unique_from_set(mgem_set);
    c.deltas_active         = sorted_unique_from_set(delta_set);
    c.lagrangians_active = sorted_unique_from_set(lagr_set);

    c.is_active_microstate.assign(catalog.data->n_microstates, 0);
    for (int L : c.microstates_active) c.is_active_microstate[L] = 1;

    c.w_configs.assign(catalog.data->n_configs, 0.0);
    if (!c.K_weights.empty()) {
        for (size_t i = 0; i < c.K_indices.size(); ++i)
            c.w_configs[c.K_indices[i]] = c.K_weights[i];
    }

    return c;
}

Cassette make_cassette_from_microstates(Catalog        catalog,
                                        std::vector<int> L_set) {
    std::set<int> ms_set(L_set.begin(), L_set.end());

    Cassette c;
    c.catalog_ = catalog;
    c.variant = catalog.variant;
    c.microstates_active = sorted_unique_from_set(ms_set);

    c.is_active_microstate.assign(catalog.data->n_microstates, 0);
    for (int L : c.microstates_active) c.is_active_microstate[L] = 1;

    c.w_configs.assign(catalog.data->n_configs, 0.0);

    return c;
}

// ----- Capability forwarders --------------------------------------------------
// Plain pass-throughs to the bound Catalog. No membership asserts: out-of-pool
// access is caught structurally (null inactive storage), not by a baked check.

void Cassette::compute_C_L(int K, const FONSnapshot& fons,
                           std::vector<double>& C_L) const {
    catalog_.fns->compute_C_L(K, fons, C_L);
}

void Cassette::compute_n_weight_derivs(int K, int g, const FONSnapshot& fons,
                                       std::vector<double>& dC,
                                       std::vector<double>& d2C) const {
    catalog_.fns->compute_n_weight_derivs(K, g, fons, dC, d2C);
}

void Cassette::compute_n_mixed_weight_derivs(int K, int g_i, int g_j,
                                             const FONSnapshot& fons,
                                             std::vector<double>& d2C_mixed) const {
    catalog_.fns->compute_n_mixed_weight_derivs(K, g_i, g_j, fons, d2C_mixed);
}

void Cassette::compute_m_weight_derivs(int K, int g, const FONSnapshot& fons,
                                       std::vector<double>& dC,
                                       std::vector<double>& d2C) const {
    catalog_.fns->compute_m_weight_derivs(K, g, fons, dC, d2C);
}

void Cassette::compute_m_mixed_weight_derivs(int K, int g_i, int g_j,
                                             const FONSnapshot& fons,
                                             std::vector<double>& d2C_mixed) const {
    catalog_.fns->compute_m_mixed_weight_derivs(K, g_i, g_j, fons, d2C_mixed);
}

double Cassette::compute_H_offdiag(int K_i, int K_j, const FONSnapshot& fons,
                                   const std::vector<double>& E_L,
                                   const std::vector<double>& deltas,
                                   const std::vector<double>& lagrangians) const {
    return catalog_.fns->compute_H_offdiag(K_i, K_j, fons, E_L, deltas,
                                          lagrangians);
}

double Cassette::compute_S_overlap(int K_i, int K_j,
                                   const FONSnapshot& fons) const {
    return catalog_.fns->compute_S_overlap(K_i, K_j, fons);
}

void Cassette::compute_RDM_block(int K_i, int K_j, const FONSnapshot& fons,
                                 double* block_out, int N_active) const {
    catalog_.fns->compute_RDM_block(K_i, K_j, fons, block_out, N_active);
}

bool Cassette::has_b50_pair(int K_i, int K_j) const {
    return catalog_.fns->has_b50_pair(K_i, K_j);
}

const std::vector<int>& Cassette::config_microstate_writes(int K) const {
    return catalog_.data->diag_deps[K].microstate_writes;
}

const DiagDeps& Cassette::diag_deps(int K) const {
    return catalog_.data->diag_deps[K];
}

const Microstate& Cassette::microstate(int L) const {
    return catalog_.data->microstates[L];
}

const LagrangianPair& Cassette::lagrangian_pair(int p) const {
    return catalog_.data->lagrangian_pairs[p];
}

const GeminalTemplate* Cassette::n_geminal_templates() const {
    return catalog_.data->n_geminal_templates;
}

const GeminalTemplate* Cassette::m_geminal_templates() const {
    return catalog_.data->m_geminal_templates;
}

int Cassette::n_catalog_microstates() const { return catalog_.data->n_microstates; }
int Cassette::n_active_orbitals()     const { return catalog_.data->n_active_orbitals; }
int Cassette::n_n_geminals()          const { return catalog_.data->n_n_geminals; }
int Cassette::n_lagrangian_pairs()    const { return catalog_.data->n_lagrangian_pairs; }

int Cassette::n_delta_specs() const { return catalog_.data->n_delta_specs; }
const DeltaSpec& Cassette::delta_spec(int i) const {
    return catalog_.data->delta_specs[i];
}

const char* Cassette::si_config_name(int K) const {
    const CatalogData* sd = catalog_.data;
    if (sd->si_config_names && K >= 0 && K < sd->n_configs)
        return sd->si_config_names[K];
    return nullptr;
}

CallSheet build_call_sheet(Catalog                    catalog,
                       const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes) {
    const int n_micro  = catalog.data->n_microstates;
    const int n_active = catalog.data->n_active_orbitals;

    CallSheet plan;
    plan.sa_active = sa_cassette.microstates_active;  // already sorted-unique

    // si_sa_active is the pure union of each cassette's own coverage. Each
    // cassette already folds its K2b_Fock delta F_MO carriers into
    // microstates_active (make_cassette), so the union needs no catalog-
    // wide term: a pool allocates exactly the F_MO it dereferences, never more.
    std::set<int> union_set(plan.sa_active.begin(), plan.sa_active.end());
    for (const Cassette& e : si_cassettes)
        union_set.insert(e.microstates_active.begin(),
                         e.microstates_active.end());

    plan.si_sa_active = sorted_unique_from_set(union_set);

    plan.active_L.assign(static_cast<size_t>(n_micro), 0);
    for (int L : plan.si_sa_active) plan.active_L[L] = 1;

    // referenced_bitmask = union over active L of {alpha_bitmask, beta_bitmask},
    // where bitmask = sum_i occ[i] << i over the M active orbitals. These are the
    // base-density patterns build_*_focks actually dereference (base_densities
    // is indexed by occupation bitmask, one alpha + one beta per microstate).
    std::set<int> bm_set;
    for (int L : plan.si_sa_active) {
        const auto& m = catalog.data->microstates[L];
        int alpha_idx = 0, beta_idx = 0;
        for (int i = 0; i < n_active; ++i) {
            alpha_idx += static_cast<int>(m.alpha[i]) << i;
            beta_idx  += static_cast<int>(m.beta[i])  << i;
        }
        bm_set.insert(alpha_idx);
        bm_set.insert(beta_idx);
    }
    plan.referenced_bitmask = sorted_unique_from_set(bm_set);

    return plan;
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
