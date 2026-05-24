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

#ifdef REKS_DEVEL_PROBES
#include <cassert>
#endif

namespace psi {
namespace reks {
namespace arch {

namespace {

template <class T>
std::vector<T> sorted_unique_from_set(const std::set<T>& s) {
    return std::vector<T>(s.begin(), s.end());
}

}  // namespace

Cassette make_cassette(StudioRef           studio,
                       std::vector<int>    K_indices,
                       std::vector<double> K_weights) {
    Cassette c;
    c.variant   = studio.variant;
    c.K_indices = std::move(K_indices);
    c.K_weights = std::move(K_weights);

    std::set<int>           ms_set, ngem_set, mgem_set;
    std::set<DeltaKey>      delta_set;
    std::set<LagrangianKey> lagr_set;

    // Diagonal contributions: every K in K_indices participates as H[K, K].
    for (int K : c.K_indices) {
        const auto& d = studio.data->diag_deps[K];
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
            const PairDeps* p = studio.fns->pair_deps_lookup(c.K_indices[i],
                                                              c.K_indices[j]);
            if (!p) continue;
            ms_set    .insert(p->microstate_reads .begin(), p->microstate_reads .end());
            ngem_set  .insert(p->n_geminal_reads  .begin(), p->n_geminal_reads  .end());
            mgem_set  .insert(p->m_geminal_reads  .begin(), p->m_geminal_reads  .end());
            delta_set .insert(p->delta_reads      .begin(), p->delta_reads      .end());
            lagr_set  .insert(p->lagrangian_reads .begin(), p->lagrangian_reads .end());
        }
    }

    c.microstates_to_build_F_MO = sorted_unique_from_set(ms_set);
    c.n_geminals_active         = sorted_unique_from_set(ngem_set);
    c.m_geminals_active         = sorted_unique_from_set(mgem_set);
    c.deltas_to_compute         = sorted_unique_from_set(delta_set);
    c.lagrangians_to_accumulate = sorted_unique_from_set(lagr_set);

    c.is_active_microstate.assign(studio.data->n_microstates, 0);
    for (int L : c.microstates_to_build_F_MO) c.is_active_microstate[L] = 1;

    c.w_configs.assign(studio.data->n_configs, 0.0);
    if (!c.K_weights.empty()) {
        for (size_t i = 0; i < c.K_indices.size(); ++i)
            c.w_configs[c.K_indices[i]] = c.K_weights[i];
    }

#ifdef REKS_DEVEL_PROBES
    for (int L : c.microstates_to_build_F_MO)
        assert(L >= 0 && L < studio.data->n_microstates);
    for (int g : c.n_geminals_active)
        assert(g >= 0 && g < studio.data->n_n_geminals);
    for (int g : c.m_geminals_active)
        assert(g >= 0 && g < studio.data->n_m_geminals);
    for (auto key : c.lagrangians_to_accumulate)
        assert(key >= 0 && key < studio.data->n_lagrangian_pairs);
    if (!c.K_weights.empty())
        assert(c.K_weights.size() == c.K_indices.size());
    for (int K : c.K_indices)
        assert(K >= 0 && K < studio.data->n_configs);
#endif

    return c;
}

Cassette make_cassette_from_microstates(StudioRef        studio,
                                        std::vector<int> L_set) {
    std::set<int> ms_set(L_set.begin(), L_set.end());

    Cassette c;
    c.variant = studio.variant;
    c.microstates_to_build_F_MO = sorted_unique_from_set(ms_set);

    c.is_active_microstate.assign(studio.data->n_microstates, 0);
    for (int L : c.microstates_to_build_F_MO) c.is_active_microstate[L] = 1;

    c.w_configs.assign(studio.data->n_configs, 0.0);

#ifdef REKS_DEVEL_PROBES
    for (int L : c.microstates_to_build_F_MO)
        assert(L >= 0 && L < studio.data->n_microstates);
#endif

    return c;
}

}  // namespace arch
}  // namespace reks
}  // namespace psi
