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

#include "reks22_scheme0_spin0.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace reks22_scheme0_spin0 {

constexpr int N_MICROSTATES          = 4;
constexpr int N_CONFIGS              = 3;
constexpr int N_GEMINALS             = 1;
constexpr int N_GENERATIONS          = 2;
constexpr int N_LAGRANGIAN_PAIRS     = 1;
constexpr int N_ACTIVE_ORBITALS      = 2;
constexpr int N_ELECTRONS            = 2;
constexpr int SCHEME                 = 0;
constexpr int N_ORBITALS_PER_GEMINAL = 2;

constexpr Microstate MICROSTATES[N_MICROSTATES] = {
    {{1, 0}, {1, 0}, "|a,a_|"},
    {{0, 1}, {0, 1}, "|b,b_|"},
    {{1, 0}, {0, 1}, "|a,b_|"},
    {{1, 1}, {0, 0}, "|a,b|"},
};

constexpr GeminalTemplate GEMINAL_TEMPLATES[N_GEMINALS] = {
    {0, {0, 1}},
};

constexpr LagrangianPair LAGRANGIAN_PAIRS[N_LAGRANGIAN_PAIRS] = {
    {0, 1},
};

static const DiagDeps DIAG_DEPS[N_CONFIGS] = {
    /* K=0 PPS1 */ {{0, 1, 2, 3}, {{{0}, {}}} },
    /* K=1 OSS1 */ {{2, 3}, {{{}, {}}} },
    /* K=2 DES1 */ {{0, 1, 2, 3}, {{{0}, {}}} },
};

constexpr int N_DELTAS = 0;

constexpr int N_B50_PAIRS = 0;

// Indexed by catalog-basis K.
static const char* const SI_CONFIG_NAMES[N_CONFIGS] = {
    "PPS1",
    "OSS1",
    "DES1",
};

// Parallels SI_CONFIG_NAMES, indexed by catalog-basis K.
static const char* const SI_CONFIG_DEFS[N_CONFIGS] = {
    "A[(core) Psi_0(a,b) ]",
    "A[(core) Psi_1(a,b) ]",
    "A[(core) Psi_2(a,b) ]",
};

extern const FonSlot FON_SLOT_POOL_00[];
extern const FonFactor FON_POOL_00[];
extern const Term TERM_POOL_00[];
extern const Cell CELL_POOL_00[];

namespace {

constexpr int H_ELEMS_N = 2;
const ElemRow H_ELEMS[H_ELEMS_N] = {
    {0, 1, 0, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 2, 2, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
};

constexpr int S_ELEMS_N = 3;
const ElemRow S_ELEMS[S_ELEMS_N] = {
    {0, 0, 4, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 1, 6, 1, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 2, 7, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
};

constexpr int RDM_ELEMS_N = 2;
const BlockRow RDM_ELEMS[RDM_ELEMS_N] = {
    {0, 1, 0, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 2, 1, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
};

constexpr int WEIGHT_ELEMS_N = 3;
const BlockRow WEIGHT_ELEMS[WEIGHT_ELEMS_N] = {
    {0, -1, 2, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, -1, 6, 2, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, -1, 8, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
};

// Binary search over a sorted-(key_i,key_j) ElemRow / BlockRow index.
inline const ElemRow* find_elem(const ElemRow* rows, int n, int ki, int kj) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        const ElemRow& r = rows[mid];
        if (r.key_i < ki || (r.key_i == ki && r.key_j < kj)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && rows[lo].key_i == ki && rows[lo].key_j == kj) return &rows[lo];
    return nullptr;
}
inline const BlockRow* find_block(const BlockRow* rows, int n, int ki, int kj) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        const BlockRow& r = rows[mid];
        if (r.key_i < ki || (r.key_i == ki && r.key_j < kj)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && rows[lo].key_i == ki && rows[lo].key_j == kj) return &rows[lo];
    return nullptr;
}

bool has_b50_pair(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);
    (void)a; (void)b;
    return false;
}

}  // namespace

namespace {
// PAIR_DEPS_TABLE rows hold IntSpan windows into the flat PAIR_DEPS_INTS[] blob.
static const int PAIR_DEPS_INTS[2] = {
    0, 0,
};
static const PairDeps PAIR_DEPS_TABLE[2] = {
    /* [0,1] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,2] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
};
static const int PAIR_DEPS_KEYS[2][2] = {
    {0, 1},
    {1, 2},
};

const PairDeps* pair_deps_lookup(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);
    int lo = 0, hi = 2;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        int kj = PAIR_DEPS_KEYS[mid][0], kk = PAIR_DEPS_KEYS[mid][1];
        if (kj < a || (kj == a && kk < b)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < 2 && PAIR_DEPS_KEYS[lo][0] == a && PAIR_DEPS_KEYS[lo][1] == b)
        return &PAIR_DEPS_TABLE[lo];
    return nullptr;
}
}  // namespace

namespace {

double studio_compute_H_offdiag(int Ki, int Kj, const FONSnapshot& fons,
                                const std::vector<double>& E_L,
                                const std::vector<double>& deltas,
                                const std::vector<double>& lagrangians) {
    // Canonicalize: tables stored key_i < key_j; H symmetric (H_ij == H_ji).
    int a = Ki, b = Kj; if (a > b) std::swap(a, b);
    const ElemRow* e = find_elem(H_ELEMS, H_ELEMS_N, a, b);
    if (!e) return 0.0;
    EvalCtx ctx{ &E_L, &deltas, &lagrangians, nullptr, nullptr, ::psi::reks::f_interp };
    return eval_element(*e, fons, ctx);
}

double studio_compute_S_overlap(int Ki, int Kj, const FONSnapshot& fons) {
    // S_ELEMS carries diagonal rows (Ki==Kj).
    // Canonicalize: tables stored key_i < key_j; S symmetric.
    int a = Ki, b = Kj; if (a > b) std::swap(a, b);
    const ElemRow* e = find_elem(S_ELEMS, S_ELEMS_N, a, b);
    if (!e) return (a == b) ? 1.0 : 0.0;
    EvalCtx ctx{ nullptr, nullptr, nullptr, nullptr, nullptr, ::psi::reks::f_interp };
    return eval_element(*e, fons, ctx);
}

void studio_compute_RDM_block(int Ki, int Kj, const FONSnapshot& fons,
                              double* block_out, int N) {
    for (int i = 0; i < N * N; ++i) block_out[i] = 0.0;
    int a = Ki, b = Kj; if (a > b) std::swap(a, b);
    const BlockRow* r = find_block(RDM_ELEMS, RDM_ELEMS_N, a, b);
    if (!r) return;
    EvalCtx ctx{ nullptr, nullptr, nullptr, nullptr, nullptr, ::psi::reks::f_interp };
    eval_rdm_block(*r, fons, ctx, block_out, N);
}

void studio_compute_C_L(int K, const FONSnapshot& fons, std::vector<double>& C_L) {
    // zero+resize first, never early-return on miss.
    C_L.assign(N_MICROSTATES, 0.0);
    const BlockRow* w = find_block(WEIGHT_ELEMS, WEIGHT_ELEMS_N, K, -1);
    if (!w) return;
    EvalCtx ctx{ nullptr, nullptr, nullptr, nullptr, nullptr, ::psi::reks::f_interp };
    eval_weight(*w, fons, ctx, C_L);
}

void studio_weight_derivs_n(int K, int g, const FONSnapshot& fons,
                             std::vector<double>& dC, std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);
    const BlockRow* w = find_block(WEIGHT_ELEMS, WEIGHT_ELEMS_N, K, -1);
    if (!w) return;
    DerivCtx dctx{ ::psi::reks::f_interp, ::psi::reks::df_interp, ::psi::reks::d2f_interp };
    eval_weight_deriv(*w, fons, dctx, 0, g, dC, d2C);
}

void studio_weight_mixed_derivs_n(int K, int g_i, int g_j, const FONSnapshot& fons,
                                   std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    const BlockRow* w = find_block(WEIGHT_ELEMS, WEIGHT_ELEMS_N, K, -1);
    if (!w) return;
    DerivCtx dctx{ ::psi::reks::f_interp, ::psi::reks::df_interp, ::psi::reks::d2f_interp };
    eval_weight_mixed_deriv(*w, fons, dctx, 0, g_i, g_j, d2C_mixed);
}

void studio_weight_derivs_m(int K, int g, const FONSnapshot& fons,
                             std::vector<double>& dC, std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);
    const BlockRow* w = find_block(WEIGHT_ELEMS, WEIGHT_ELEMS_N, K, -1);
    if (!w) return;
    DerivCtx dctx{ ::psi::reks::f_interp, ::psi::reks::df_interp, ::psi::reks::d2f_interp };
    eval_weight_deriv(*w, fons, dctx, 1, g, dC, d2C);
}

void studio_weight_mixed_derivs_m(int K, int g_i, int g_j, const FONSnapshot& fons,
                                   std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    const BlockRow* w = find_block(WEIGHT_ELEMS, WEIGHT_ELEMS_N, K, -1);
    if (!w) return;
    DerivCtx dctx{ ::psi::reks::f_interp, ::psi::reks::df_interp, ::psi::reks::d2f_interp };
    eval_weight_mixed_deriv(*w, fons, dctx, 1, g_i, g_j, d2C_mixed);
}

}  // namespace

const CatalogData STUDIO_DATA = {
    N_MICROSTATES, N_CONFIGS, N_GEMINALS, N_GENERATIONS,
    N_LAGRANGIAN_PAIRS, N_ACTIVE_ORBITALS, N_ELECTRONS, SCHEME,
    N_ORBITALS_PER_GEMINAL,
    MICROSTATES, GEMINAL_TEMPLATES, LAGRANGIAN_PAIRS, DIAG_DEPS,
    N_DELTAS, nullptr,
    N_B50_PAIRS, nullptr,
    SI_CONFIG_NAMES, SI_CONFIG_DEFS,
};

const CatalogFns STUDIO_FNS = {
    &studio_compute_C_L,
    { &studio_weight_derivs_n, &studio_weight_derivs_m, nullptr, nullptr, nullptr },
    &pair_deps_lookup,
    &studio_compute_H_offdiag,
    &studio_compute_RDM_block,
    &has_b50_pair,
    &studio_compute_S_overlap,
    { &studio_weight_mixed_derivs_n, &studio_weight_mixed_derivs_m, nullptr, nullptr, nullptr },
};

}  // namespace reks22_scheme0_spin0

Catalog make_studio_reks22_scheme0_spin0() {
    return Catalog{ Variant::Reks22_Scheme0_Spin0, &reks22_scheme0_spin0::STUDIO_DATA, &reks22_scheme0_spin0::STUDIO_FNS };
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
