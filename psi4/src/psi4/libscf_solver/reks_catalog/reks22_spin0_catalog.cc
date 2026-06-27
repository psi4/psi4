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

static const int PAIR_DEPS_INTS[1] = {
    0,
};

constexpr int N_PAIRS = 2;
constexpr int N_FON_POOL = 5;
constexpr int N_FON_IDX = 2;
constexpr int N_FON_SLOT_POOL = 2;
constexpr int N_FON_SLOT_IDX = 2;
constexpr int N_FOCK_IDXPART = 0;
constexpr int N_FOCK_VALPART = 0;
constexpr int N_FOCK_PACK = 0;
constexpr int N_ERI_IDXPART = 0;
constexpr int N_ERI_VALPART = 0;
constexpr int N_ERI_PACK = 0;
constexpr int N_LAGR_POOL = 3;
constexpr int N_E_VAL_POOL = 0;
constexpr int N_S_ROW_POOL = 0;

constexpr FonSlot FON_SLOT_VALUE_POOL[] = {
    {0, 0, 0},
    {0, 0, 1},
};
constexpr int FON_SLOT_IDX[] = {
    0, 1,
};

extern const FonFactor FON_VALUE_POOL[];
extern const int FON_IDX[];
extern const coupling::LagrTerm LAGR_ROW_POOL[];
extern const int LAGR_IDX_INTS[];

const coupling::PairCoupling PAIRS[] = {
    {0, 1, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[0], 2, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 2, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[2], 2, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
};

extern const TermCoeff TERM_COEFF_POOL[];
extern const TermWin TERM_WIN_POOL[];
extern const int TERM_PACK_INTS[];
extern const CellPq CELL_PQ_POOL[];
extern const CellWin CELL_WIN_POOL[];
extern const int CELL_PACK_INTS[];
extern const int DIAG_FON_IDX[];

namespace {

constexpr int RDM_ELEMS_N = 2;
const BlockRow RDM_ELEMS[RDM_ELEMS_N] = {
    {0, 1, 10, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 2, 11, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
};

constexpr int WEIGHT_ELEMS_N = 3;
const BlockRow WEIGHT_ELEMS[WEIGHT_ELEMS_N] = {
    {0, -1, 0, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, -1, 4, 2, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, -1, 6, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
};

}  // namespace

const CatalogData STUDIO_DATA = {
    N_MICROSTATES, N_CONFIGS, N_GEMINALS, N_GENERATIONS,
    N_LAGRANGIAN_PAIRS, N_ACTIVE_ORBITALS, N_ELECTRONS, SCHEME,
    N_ORBITALS_PER_GEMINAL,
    MICROSTATES, GEMINAL_TEMPLATES, LAGRANGIAN_PAIRS, DIAG_DEPS,
    N_DELTAS, nullptr,
    N_B50_PAIRS, nullptr,
    SI_CONFIG_NAMES, SI_CONFIG_DEFS,
    N_PAIRS, PAIRS, N_FON_POOL, FON_VALUE_POOL, N_FON_IDX, FON_IDX,
    N_FOCK_IDXPART, nullptr, N_FOCK_VALPART, nullptr, N_FOCK_PACK, nullptr,
    N_ERI_IDXPART, nullptr, N_ERI_VALPART, nullptr, N_ERI_PACK, nullptr,
    N_LAGR_POOL, LAGR_ROW_POOL,
    N_E_VAL_POOL, nullptr,
    N_S_ROW_POOL, nullptr,
    WEIGHT_ELEMS, WEIGHT_ELEMS_N, RDM_ELEMS, RDM_ELEMS_N,
    FON_SLOT_VALUE_POOL, N_FON_SLOT_POOL, FON_SLOT_IDX, N_FON_SLOT_IDX,
};

}  // namespace reks22_spin0

Catalog make_studio_reks22_spin0() {
    return Catalog{ Variant::Reks22_Spin0, &reks22_spin0::STUDIO_DATA };
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
