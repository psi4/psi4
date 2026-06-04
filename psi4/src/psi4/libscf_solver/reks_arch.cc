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
#include <cctype>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace psi {
namespace reks {
namespace studio {

bool variant_supported(int N, int M, int scheme, int spin) {
    if (N == 2 && M == 2 && scheme == 0 && spin == 0) return true;
    if (N == 4 && M == 4 && scheme == 0 && spin == 0) return true;
    if (N == 4 && M == 4 && scheme == 1 && spin == 0) return true;
    if (N == 6 && M == 6 && scheme == 0 && spin == 0) return true;
    return false;
}

std::string supported_variants_str() {
    return "[2,2,0,0], [4,4,0,0], [4,4,0,1], [6,6,0,0]";
}

// The joint FON Hessian is block-diagonal across generations only if no config's
// weight couples two generations: each C_L^(K) must read geminals from a SINGLE
// generation, so the cross-generation mixed second derivative vanishes term by
// term. A config reading two generations makes a cross block nonzero and silently
// corrupts the optimizer; reject such a catalog at load.
static void assert_fon_layer_separability(const Catalog& s) {
    const CatalogData* d = s.data;
    for (int K = 0; K < d->n_configs; ++K) {
        const DiagDeps& dd = d->diag_deps[K];
        int n_nonempty = 0;
        for (int gen = 0; gen < kMaxGen; ++gen)
            if (!dd.geminal_reads[gen].empty()) ++n_nonempty;
        if (n_nonempty > 1)
            throw PSIEXCEPTION(
                "make_catalog: config K=" + std::to_string(K) +
                " reads geminals from more than one FON generation; the block-diagonal "
                "FON Hessian invariant the gradient engine (reks_gradient_engine) "
                "depends on does not hold for this catalog");
    }
}

char generation_letter(int gen) {
    static const char letters[kMaxGen] = {'n', 'm', 'u', 'v', 'w'};
    if (gen < 0 || gen >= kMaxGen)
        throw PSIEXCEPTION("generation_letter: gen " + std::to_string(gen) +
                           " out of range [0," + std::to_string(kMaxGen) + ")");
    return letters[gen];
}

std::string fon_array_name(int gen) {
    if (gen == 0) return "REKS FON";
    const char up = static_cast<char>(generation_letter(gen) - 'a' + 'A');
    return std::string("REKS ") + up + "_FON";
}

Catalog make_catalog(int N, int M, int scheme, int spin) {
    Catalog s;
    if (N == 2 && M == 2 && scheme == 0 && spin == 0) s = make_studio_reks22_scheme0_spin0();
    else if (N == 4 && M == 4 && scheme == 0 && spin == 0) s = make_studio_reks44_scheme0_spin0();
    else if (N == 4 && M == 4 && scheme == 1 && spin == 0) s = make_studio_reks44_scheme1_spin0();
    else if (N == 6 && M == 6 && scheme == 0 && spin == 0) s = make_studio_reks66_scheme0_spin0();
    else
        throw std::runtime_error(
            "make_catalog: variant (N=" + std::to_string(N) +
            ",M=" + std::to_string(M) +
            ",scheme=" + std::to_string(scheme) +
            ",spin=" + std::to_string(spin) + ") not registered");
    assert_fon_layer_separability(s);
    return s;
}

std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    std::vector<int> all_Ks;
    all_Ks.reserve(s.data->n_configs);
    for (int K = 0; K < s.data->n_configs; ++K) all_Ks.push_back(K);
    return { std::move(all_Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

int find_config_index(const Catalog& s, const std::string& name) {
    std::string upper = name;
    std::transform(upper.begin(), upper.end(), upper.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    const int n = s.data->n_configs;
    for (int K = 0; K < n; ++K) {
        if (upper == s.data->si_config_names[K]) return K;
    }
    return -1;
}

std::string config_names_csv(const Catalog& s) {
    std::string out;
    for (int K = 0; K < s.data->n_configs; ++K) {
        if (K) out += ", ";
        out += s.data->si_config_names[K];
    }
    return out;
}

int config_index_by_name(const Catalog& s, const std::string& name) {
    const int K = find_config_index(s, name);
    if (K < 0)
        throw PSIEXCEPTION("Unknown REKS config name '" + name +
                           "'. Valid names: " + config_names_csv(s) + ".");
    return K;
}

bool has_diabatic_rdm(Variant v) {
    switch (v) {
        case Variant::Reks22_Scheme0_Spin0: return true;
        case Variant::Reks44_Scheme0_Spin0: return true;
        case Variant::Reks44_Scheme1_Spin0: return true;
        case Variant::Reks66_Scheme0_Spin0: return true;
    }
    throw PSIEXCEPTION("studio::has_diabatic_rdm: unknown variant");
}

std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    const int n_specs = cassette.n_delta_specs();
    for (DeltaKey d : cassette.deltas_active) {
        if (d < 0 || d >= n_specs) continue;
        const DeltaSpec& s = cassette.delta_spec(d);
        if (s.kind != DeltaKind::K2c_ERI) continue;
        int k = s.eri_idx[2];
        int l = s.eri_idx[3];
        if (k > l) std::swap(k, l);
        pairs.emplace(k, l);
    }
    return {pairs.begin(), pairs.end()};
}

std::vector<LagrangianPair> lagrangian_pairs_view(const CatalogData& sd) {
    return std::vector<LagrangianPair>(
        sd.lagrangian_pairs, sd.lagrangian_pairs + sd.n_lagrangian_pairs);
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
