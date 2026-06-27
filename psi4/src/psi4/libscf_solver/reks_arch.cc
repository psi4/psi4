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
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "reks_math.h"
#include "reks_catalog/reks22_spin0.h"
#include "reks_catalog/reks44_spin0.h"
#include "reks_catalog/reks66_spin0.h"

#include "psi4/libmints/matrix.h"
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

bool variant_supported(int N, int M, int spin) {
    if (N == 2 && M == 2 && spin == 0) return true;
    if (N == 4 && M == 4 && spin == 0) return true;
    if (N == 6 && M == 6 && spin == 0) return true;
    return false;
}

std::string supported_variants_str() {
    return "[2,2,0], [4,4,0], [6,6,0]";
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

Catalog make_catalog(int N, int M, int spin) {
    Catalog s;
    if (N == 2 && M == 2 && spin == 0) s = make_studio_reks22_spin0();
    else if (N == 4 && M == 4 && spin == 0) s = make_studio_reks44_spin0();
    else if (N == 6 && M == 6 && spin == 0) s = make_studio_reks66_spin0();
    else
        throw std::runtime_error(
            "make_catalog: variant (N=" + std::to_string(N) +
            ",M=" + std::to_string(M) +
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
        case Variant::Reks22_Spin0: return true;
        case Variant::Reks44_Spin0: return true;
        case Variant::Reks66_Spin0: return true;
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

namespace coupling {

// H_{KL} for one SI coupling pair: sum over e/fock/lagr/eri term classes,
//   each term c_t * prod(FONs_t) * X_t, X_t in {E_L, F_pq, lagrangian, (pq|rs)}.
double eval_pair_H(const PairCoupling& pair,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const ETermVal* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const FockValPart* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const EriValPart* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<SharedMatrix>& F_arows_a_L,
                   const std::vector<SharedMatrix>& F_arows_b_L,
                   const std::vector<int>& active_mo_indices,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians) {
    double v = 0.0;
    for (int t = 0; t < pair.n_e; ++t) {
        const int L = pair.e_pack[2 * t];
        const ETermVal& e = e_val_pool[pair.e_pack[2 * t + 1]];
        v += e.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, e.fon_off, e.fon_n, fons, &f_interp)
               * E_L[L];
    }
    for (int t = 0; t < pair.n_fock; ++t) {
        const FockTerm f = gather_fock(fock_idxpart, fock_valpart, fock_pack,
                                       pair.fock_idx[t]);
        // beta = -f.coeff; F_arows: row = f.p (active order), col = active_mo_indices[f.q].
        const double fval = (*F_arows_a_L[f.L])(f.p, active_mo_indices[f.q])
                          - (*F_arows_b_L[f.L])(f.p, active_mo_indices[f.q]);
        v += f.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, f.fon_off, f.fon_n, fons, &f_interp) * fval;
    }
    for (int t = 0; t < pair.n_lagr; ++t) {
        const LagrTerm& w = lagr_row_pool[pair.lagr_idx[t]];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, w.fon_off, w.fon_n, fons, &f_interp)
               * lagrangians[w.w];
    }
    for (int t = 0; t < pair.n_eri; ++t) {
        const EriTerm g = gather_eri(eri_idxpart, eri_valpart, eri_pack,
                                     pair.eri_idx[t]);
        v += g.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, g.fon_off, g.fon_n, fons, &f_interp)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

double eval_pair_S(const PairCoupling& pair, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const STerm* s_row_pool, const FONSnapshot& fons) {
    double v = 0.0;
    for (int t = 0; t < pair.n_s; ++t) {
        const STerm& s = s_row_pool[pair.s_idx[t]];
        v += s.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, s.fon_off, s.fon_n, fons, &f_interp);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
