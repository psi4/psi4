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

#include "reks_arch.h"

#include "reks_cassette.h"
#include "reks22_scheme0_spin0.h"
#include "reks44_scheme0_spin0.h"
#include "reks44_scheme1_spin0.h"
#include "reks66_scheme0_spin0.h"

#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace psi {
namespace reks {
namespace arch {

bool variant_supported(int N, int M, int scheme, int spin) {
    if (N == 2 && M == 2 && scheme == 0 && spin == 0) return true;
    if (N == 4 && M == 4 && scheme == 0 && spin == 0) return true;
    if (N == 4 && M == 4 && scheme == 1 && spin == 0) return true;
    if (N == 6 && M == 6 && scheme == 0 && spin == 0) return true;
    return false;
}

StudioRef make_studio(int N, int M, int scheme, int spin) {
    if (N == 2 && M == 2 && scheme == 0 && spin == 0) return make_studio_reks22_scheme0_spin0();
    if (N == 4 && M == 4 && scheme == 0 && spin == 0) return make_studio_reks44_scheme0_spin0();
    if (N == 4 && M == 4 && scheme == 1 && spin == 0) return make_studio_reks44_scheme1_spin0();
    if (N == 6 && M == 6 && scheme == 0 && spin == 0) return make_studio_reks66_scheme0_spin0();
    throw std::runtime_error(
        "make_studio: variant (N=" + std::to_string(N) +
        ",M=" + std::to_string(M) +
        ",scheme=" + std::to_string(scheme) +
        ",spin=" + std::to_string(spin) + ") not registered");
}

std::vector<int> default_sa_indices(const StudioRef& s) {
    switch (s.variant) {
        case Variant::Reks22_Scheme0_Spin0: return {0, 1};
        case Variant::Reks44_Scheme0_Spin0: return {0, 1, 2};
        case Variant::Reks44_Scheme1_Spin0: return {0, 1, 2};
        case Variant::Reks66_Scheme0_Spin0: return {0, 1, 2, 3};
    }
    throw PSIEXCEPTION("default_sa_indices: unknown StudioRef::variant");
}

std::vector<std::vector<int>> default_si_indices(const StudioRef& s) {
    std::vector<int> all_Ks;
    all_Ks.reserve(s.data->n_configs);
    for (int K = 0; K < s.data->n_configs; ++K) all_Ks.push_back(K);
    return { std::move(all_Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

int validate_extras_for_hs(const StudioRef& s,
                           const std::vector<std::vector<int>>& extras) {
    if (extras.empty()) return 0;
    if (extras.size() > 1) {
        throw PSIEXCEPTION(
            "SA_REKS_EXTRA: only one extra microstate supported in this "
            "release (got " + std::to_string(extras.size()) + ")");
    }
    const auto& e = extras[0];
    const int M = s.data->n_active_orbitals;
    if (static_cast<int>(e.size()) != 2 * M) {
        throw PSIEXCEPTION(
            "SA_REKS_EXTRA[0]: expected " + std::to_string(2 * M) +
            " ints (alpha occupations + beta occupations), got " +
            std::to_string(e.size()));
    }
    for (int i = 0; i < M; ++i) {
        if (e[i] != 1) {
            throw PSIEXCEPTION(
                "SA_REKS_EXTRA[0]: alpha[" + std::to_string(i) +
                "] != 1 (only canonical HS pattern [1]*M + [0]*M accepted)");
        }
    }
    for (int i = 0; i < M; ++i) {
        if (e[M + i] != 0) {
            throw PSIEXCEPTION(
                "SA_REKS_EXTRA[0]: beta[" + std::to_string(i) +
                "] != 0 (only canonical HS pattern [1]*M + [0]*M accepted)");
        }
    }
    return 1;
}

bool has_diabatic_rdm(Variant v) {
    switch (v) {
        case Variant::Reks22_Scheme0_Spin0: return true;
        case Variant::Reks44_Scheme0_Spin0: return true;
        case Variant::Reks44_Scheme1_Spin0: return true;
        case Variant::Reks66_Scheme0_Spin0: return true;
    }
    throw PSIEXCEPTION("arch::has_diabatic_rdm: unknown variant");
}

std::vector<std::pair<int,int>> collect_eri_pairs(const StudioRef& studio,
                                                  const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    const int n_specs = studio.data->n_delta_specs;
    for (DeltaKey d : cassette.deltas_to_compute) {
        if (d < 0 || d >= n_specs) continue;
        const DeltaSpec& s = studio.data->delta_specs[d];
        if (s.kind != DeltaKind::K2c_ERI) continue;
        int k = s.eri_idx[2];
        int l = s.eri_idx[3];
        if (k > l) std::swap(k, l);
        pairs.emplace(k, l);
    }
    return {pairs.begin(), pairs.end()};
}

std::vector<LagrangianPair> lagrangian_pairs_view(const StudioData& sd) {
    return std::vector<LagrangianPair>(
        sd.lagrangian_pairs, sd.lagrangian_pairs + sd.n_lagrangian_pairs);
}

}  // namespace arch
}  // namespace reks
}  // namespace psi
