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

#include "reks22_spin0.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace reks22_spin0 {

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

constexpr int N_PAIRS = 2;
constexpr int N_FON_POOL = 2;
constexpr int N_FON_SLOT_POOL = 2;

// Coupling FonSlot pool: the geminal reads (gen, g, use_q)
// the unified FON_POOL factors below index.
constexpr FonSlot FON_SLOT_POOL[] = {
    {0, 0, 0},
    {0, 0, 1},
};

// Global product-interned FON pool: every coupling term's (fon_off, fon_n)
// indexes a contiguous window of this array; each factor reads FON_SLOT_POOL.
constexpr FonFactor FON_POOL[] = {
    {kFonSqrtGroup, 0, 0, 1},
    {kFonSqrtGroup, 0, 1, 1},
};

// -- H[0,1]  PPS1 | OSS1
constexpr coupling::LagrTerm LAGR_0_1[] = {
    {0, 1.0, 0, 1},
    {0, -1.0, 1, 1},
};

// -- H[1,2]  OSS1 | DES1
constexpr coupling::LagrTerm LAGR_1_2[] = {
    {0, 1.0, 1, 1},
    {0, 1.0, 0, 1},
};

constexpr coupling::PairCoupling PAIRS[] = {
    {0, 1, 0, nullptr, 0, nullptr, 0, LAGR_0_1, 2, nullptr, 0, nullptr, 0},
    {1, 2, 0, nullptr, 0, nullptr, 0, LAGR_1_2, 2, nullptr, 0, nullptr, 0},
};

extern const FonSlot FON_SLOT_POOL_00[];
extern const FonFactor FON_POOL_00[];
extern const Term TERM_POOL_00[];
extern const Cell CELL_POOL_00[];

namespace {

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

const CatalogData STUDIO_DATA = {
    N_MICROSTATES, N_CONFIGS, N_GEMINALS, N_GENERATIONS,
    N_LAGRANGIAN_PAIRS, N_ACTIVE_ORBITALS, N_ELECTRONS, SCHEME,
    N_ORBITALS_PER_GEMINAL,
    MICROSTATES, GEMINAL_TEMPLATES, LAGRANGIAN_PAIRS, DIAG_DEPS,
    N_DELTAS, nullptr,
    N_B50_PAIRS, nullptr,
    SI_CONFIG_NAMES, SI_CONFIG_DEFS,
    N_PAIRS, PAIRS, N_FON_POOL, FON_POOL,
    WEIGHT_ELEMS, WEIGHT_ELEMS_N, RDM_ELEMS, RDM_ELEMS_N,
    FON_SLOT_POOL, N_FON_SLOT_POOL,
};

const CatalogFns STUDIO_FNS = {
    &pair_deps_lookup,
    &has_b50_pair,
};

}  // namespace reks22_spin0

Catalog make_studio_reks22_spin0() {
    return Catalog{ Variant::Reks22_Spin0, &reks22_spin0::STUDIO_DATA, &reks22_spin0::STUDIO_FNS };
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
