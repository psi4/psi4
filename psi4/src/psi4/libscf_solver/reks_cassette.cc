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

Cassette make_cassette(Catalog                 catalog,
                       std::vector<int>          K_indices,
                       std::vector<double>       K_weights,
                       CassetteRole              role,
                       std::vector<Microstate>   extra_microstates,
                       std::vector<double>       extra_weights) {
    Cassette c;
    c.catalog_   = catalog;
    c.variant   = catalog.variant;
    c.K_indices = std::move(K_indices);
    c.K_weights = std::move(K_weights);
    c.extra_microstates = std::move(extra_microstates);
    c.extra_weights     = std::move(extra_weights);

    std::set<int>      ms_set, ngem_set, mgem_set;
    std::set<DeltaKey> delta_set;

    // Diagonal contributions: every K in K_indices participates as H[K, K].
    // Both roles need this; the SCF ensemble needs nothing else.
    for (int K : c.K_indices) {
        const auto& d = catalog.data->diag_deps[K];
        ms_set  .insert(d.microstate_writes.begin(), d.microstate_writes.end());
        ngem_set.insert(d.n_geminal_reads .begin(), d.n_geminal_reads .end());
        mgem_set.insert(d.m_geminal_reads .begin(), d.m_geminal_reads .end());
    }

    // Off-diagonal contributions belong to the SI role only: the pair entries
    // H[K_i, K_j] dereference fock_footprint microstates and assemble the pair's
    // deltas. The SCF (SA) pool builds only the diagonal ensemble, so it skips
    // this union -- microstates_active and the geminal sets then come purely
    // from DiagDeps, by construction rather than by coincidence.
    if (role == CassetteRole::SI) {
        const int n = static_cast<int>(c.K_indices.size());
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                // Ordered pairs (K_i, K_j); pair_deps_lookup is null for sparse pairs.
                const PairDeps* p = catalog.fns->pair_deps_lookup(c.K_indices[i],
                                                                  c.K_indices[j]);
                if (!p) continue;
                ms_set   .insert(p->fock_footprint  .begin(), p->fock_footprint  .end());
                ngem_set .insert(p->n_geminal_reads.begin(), p->n_geminal_reads.end());
                mgem_set .insert(p->m_geminal_reads.begin(), p->m_geminal_reads.end());
                delta_set.insert(p->delta_reads    .begin(), p->delta_reads    .end());
            }
        }
    }

    c.microstates_active = sorted_unique_from_set(ms_set);
    c.n_geminals_active  = sorted_unique_from_set(ngem_set);
    c.m_geminals_active  = sorted_unique_from_set(mgem_set);
    c.deltas_active      = sorted_unique_from_set(delta_set);

    // Runtime extra determinants occupy global L in [n_catalog, n_micro_total) and are
    // always active in the SA pool. They are appended at the tail (every extra L
    // exceeds any catalog L) so microstates_active stays sorted-unique. Empty
    // for SI pools, so this is a no-op there.
    const int n_catalog = catalog.data->n_microstates;
    const int n_extra   = static_cast<int>(c.extra_microstates.size());
    for (int e = 0; e < n_extra; ++e)
        c.microstates_active.push_back(n_catalog + e);

    c.active_L.assign(n_catalog + n_extra, 0);
    for (int L : c.microstates_active) c.active_L[L] = 1;

    c.w_configs.assign(catalog.data->n_configs, 0.0);
    if (!c.K_weights.empty()) {
        for (size_t i = 0; i < c.K_indices.size(); ++i)
            c.w_configs[c.K_indices[i]] = c.K_weights[i];
    }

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
    const int n_catalog = catalog_.data->n_microstates;
    return L < n_catalog ? catalog_.data->microstates[L]
                         : extra_microstates[L - n_catalog];
}

const LagrangianPair& Cassette::lagrangian_pair(int p) const {
    return catalog_.data->lagrangian_pairs[p];
}

std::vector<LagrangianPair> Cassette::lagrangian_pairs_view() const {
    return reks::studio::lagrangian_pairs_view(*catalog_.data);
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
int Cassette::n_m_geminals()          const { return catalog_.data->n_m_geminals; }
int Cassette::n_lagrangian_pairs()    const { return catalog_.data->n_lagrangian_pairs; }
int Cassette::n_configs()             const { return catalog_.data->n_configs; }
int Cassette::n_electrons()           const { return catalog_.data->n_electrons; }
int Cassette::scheme()                const { return catalog_.data->scheme; }
int Cassette::n_orbitals_per_geminal() const { return catalog_.data->n_orbitals_per_geminal; }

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

const char* Cassette::si_config_def(int K) const {
    const CatalogData* sd = catalog_.data;
    if (sd->si_config_defs && K >= 0 && K < sd->n_configs)
        return sd->si_config_defs[K];
    return nullptr;
}

int Cassette::config_index_by_name(const std::string& name) const {
    return reks::studio::config_index_by_name(catalog_, name);
}

CallSheet build_call_sheet(Catalog                    catalog,
                       const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes) {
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

    // referenced_bitmask = union over active L of {alpha_bitmask, beta_bitmask},
    // where bitmask = sum_i occ[i] << i over the M active orbitals. These are the
    // base-density patterns build_*_focks actually dereference (base_densities
    // is indexed by occupation bitmask, one alpha + one beta per microstate).
    std::set<int> bm_set;
    for (int L : plan.si_sa_active) {
        const auto& m = sa_cassette.microstate(L);
        bm_set.insert(base_density_index(m, n_active, /*beta=*/false));
        bm_set.insert(base_density_index(m, n_active, /*beta=*/true));
    }
    plan.referenced_bitmask = sorted_unique_from_set(bm_set);

    // SCF live patterns: bitmasks over the SA active set only -- what form_D
    // builds every iteration. The SI-only gap (referenced \ sa_referenced) is
    // filled once at the PostSCF boundary from the converged orbitals.
    std::set<int> sa_bm_set;
    for (int L : plan.sa_active) {
        const auto& m = sa_cassette.microstate(L);
        sa_bm_set.insert(base_density_index(m, n_active, /*beta=*/false));
        sa_bm_set.insert(base_density_index(m, n_active, /*beta=*/true));
    }
    plan.sa_referenced_bitmask = sorted_unique_from_set(sa_bm_set);
    for (int p : plan.referenced_bitmask)
        if (!sa_bm_set.count(p)) plan.si_only_bitmask.push_back(p);

    // FON-independent input unions for the PostSCF SI pool: every active-orbital
    // ERI pair and delta-spec key any SI cassette's Hamiltonian dereferences.
    // collect_eri_pairs/deltas_active are FON-independent metadata (K2c specs +
    // delta carriers), so the union is fixed at init and the pool's ERI tiles /
    // deltas are computed once over it.
    std::set<std::pair<int,int>> eri_set;
    std::set<int>                delta_set;
    for (const Cassette& e : si_cassettes) {
        for (const std::pair<int,int>& p : collect_eri_pairs(e)) eri_set.insert(p);
        for (DeltaKey d : e.deltas_active) delta_set.insert(d);
    }
    plan.eri_pairs  = std::vector<std::pair<int,int>>(eri_set.begin(), eri_set.end());
    plan.delta_keys = sorted_unique_from_set(delta_set);

    return plan;
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
