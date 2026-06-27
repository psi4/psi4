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

#include "reks44_spin0.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace reks44_spin0 {

constexpr int N_MICROSTATES          = 37;
constexpr int N_CONFIGS              = 18;
constexpr int N_GEMINALS             = 4;
constexpr int N_GENERATIONS          = 2;
constexpr int N_LAGRANGIAN_PAIRS     = 6;
constexpr int N_ACTIVE_ORBITALS      = 4;
constexpr int N_ELECTRONS            = 4;
constexpr int SCHEME                 = 0;
constexpr int N_ORBITALS_PER_GEMINAL = 2;

constexpr Microstate MICROSTATES[N_MICROSTATES] = {
    {{1, 1, 0, 0}, {1, 1, 0, 0}, "|a,a_,b,b_|"},
    {{1, 0, 1, 0}, {1, 0, 1, 0}, "|a,a_,c,c_|"},
    {{0, 1, 0, 1}, {0, 1, 0, 1}, "|b,b_,d,d_|"},
    {{0, 0, 1, 1}, {0, 0, 1, 1}, "|c,c_,d,d_|"},
    {{1, 1, 0, 0}, {1, 0, 1, 0}, "|a,a_,b,c_|"},
    {{1, 1, 1, 0}, {1, 0, 0, 0}, "|a,a_,b,c|"},
    {{1, 1, 0, 0}, {0, 1, 0, 1}, "|a,b,b_,d_|"},
    {{1, 1, 0, 1}, {0, 1, 0, 0}, "|a,b,b_,d|"},
    {{1, 1, 1, 0}, {0, 0, 0, 1}, "|a,b,c,d_|"},
    {{1, 1, 0, 0}, {0, 0, 1, 1}, "|a,b,c_,d_|"},
    {{1, 1, 0, 1}, {0, 0, 1, 0}, "|a,b,c_,d|"},
    {{1, 0, 1, 0}, {0, 1, 0, 1}, "|a,b_,c,d_|"},
    {{1, 0, 1, 1}, {0, 1, 0, 0}, "|a,b_,c,d|"},
    {{1, 0, 0, 0}, {0, 1, 1, 1}, "|a,b_,c_,d_|"},
    {{1, 0, 1, 0}, {0, 0, 1, 1}, "|a,c,c_,d_|"},
    {{1, 0, 1, 1}, {0, 0, 1, 0}, "|a,c,c_,d|"},
    {{0, 1, 1, 1}, {0, 0, 0, 1}, "|b,c,d,d_|"},
    {{0, 1, 0, 1}, {0, 0, 1, 1}, "|b,c_,d,d_|"},
    {{1, 0, 0, 1}, {1, 0, 0, 1}, "|a,a_,d,d_|"},
    {{0, 1, 1, 0}, {0, 1, 1, 0}, "|b,b_,c,c_|"},
    {{1, 1, 0, 0}, {1, 0, 0, 1}, "|a,a_,b,d_|"},
    {{1, 1, 0, 1}, {1, 0, 0, 0}, "|a,a_,b,d|"},
    {{1, 0, 1, 0}, {1, 0, 0, 1}, "|a,a_,c,d_|"},
    {{1, 0, 1, 1}, {1, 0, 0, 0}, "|a,a_,c,d|"},
    {{1, 1, 0, 0}, {0, 1, 1, 0}, "|a,b,b_,c_|"},
    {{1, 1, 1, 0}, {0, 1, 0, 0}, "|a,b,b_,c|"},
    {{1, 1, 1, 0}, {0, 0, 1, 0}, "|a,b,c,c_|"},
    {{1, 1, 0, 1}, {0, 0, 0, 1}, "|a,b,d,d_|"},
    {{1, 0, 1, 0}, {0, 1, 1, 0}, "|a,b_,c,c_|"},
    {{1, 0, 0, 1}, {0, 1, 1, 0}, "|a,b_,c_,d|"},
    {{1, 0, 0, 1}, {0, 1, 0, 1}, "|a,b_,d,d_|"},
    {{1, 0, 1, 1}, {0, 0, 0, 1}, "|a,c,d,d_|"},
    {{1, 0, 0, 1}, {0, 0, 1, 1}, "|a,c_,d,d_|"},
    {{0, 1, 1, 0}, {0, 1, 0, 1}, "|b,b_,c,d_|"},
    {{0, 1, 1, 1}, {0, 1, 0, 0}, "|b,b_,c,d|"},
    {{0, 1, 1, 0}, {0, 0, 1, 1}, "|b,c,c_,d_|"},
    {{0, 1, 1, 1}, {0, 0, 1, 0}, "|b,c,c_,d|"},
};

constexpr GeminalTemplate GEMINAL_TEMPLATES[N_GEMINALS] = {
    {0, {0, 3}},
    {0, {1, 2}},
    {1, {0, 2}},
    {1, {1, 3}},
};

constexpr LagrangianPair LAGRANGIAN_PAIRS[N_LAGRANGIAN_PAIRS] = {
    {0, 3},
    {1, 2},
    {0, 2},
    {1, 3},
    {0, 1},
    {2, 3},
};

static const DiagDeps DIAG_DEPS[N_CONFIGS] = {
    /* K=0 PPS1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {{{0, 1}, {}}} },
    /* K=1 OSS1 */ {{6, 7, 8, 9, 11, 13, 14, 15}, {{{}, {1}}} },
    /* K=2 OSS2 */ {{4, 5, 9, 10, 11, 12, 16, 17}, {{{}, {0}}} },
    /* K=3 PPS2 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {{{2, 3}, {}}} },
    /* K=4 OSS3 */ {{9, 10, 13, 24, 25, 29, 31, 32}, {{{}, {3}}} },
    /* K=5 OSS4 */ {{8, 9, 12, 20, 21, 29, 35, 36}, {{{}, {2}}} },
    /* K=6 DES1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {{{0, 1}, {}}} },
    /* K=7 DES2 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {{{0, 1}, {}}} },
    /* K=8 DES3 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {{{2, 3}, {}}} },
    /* K=9 DES4 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {{{2, 3}, {}}} },
    /* K=10 OSS_DES1 */ {{4, 5, 9, 10, 11, 12, 16, 17}, {{{}, {0}}} },
    /* K=11 OSS_DES2 */ {{6, 7, 8, 9, 11, 13, 14, 15}, {{{}, {1}}} },
    /* K=12 OSS_DES3 */ {{8, 9, 12, 20, 21, 29, 35, 36}, {{{}, {2}}} },
    /* K=13 OSS_DES4 */ {{9, 10, 13, 24, 25, 29, 31, 32}, {{{}, {3}}} },
    /* K=14 DDES1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {{{0, 1}, {}}} },
    /* K=15 DDES2 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {{{2, 3}, {}}} },
    /* K=16 DOSS_SPS1_0 */ {{8, 9, 10, 11, 12, 13}, {{{}, {}}} },
    /* K=17 DOSS_SPS1_1 */ {{8, 9, 10, 11, 12, 13, 29}, {{{}, {}}} },
};

constexpr int N_DELTAS = 15;
constexpr DeltaSpec DELTA_SPECS[N_DELTAS] = {
    /* idx 0 */ { DeltaKind::K2b_Fock, {0, 2}, 4, 5, 1, {-1, -1, -1, -1}, "ab_bc" },
    /* idx 1 */ { DeltaKind::K2b_Fock, {0, 2}, 6, 7, -1, {-1, -1, -1, -1}, "ad_cd" },
    /* idx 2 */ { DeltaKind::K2b_Fock, {1, 3}, 4, 5, -1, {-1, -1, -1, -1}, "bc_cd" },
    /* idx 3 */ { DeltaKind::K2b_Fock, {1, 3}, 6, 7, 1, {-1, -1, -1, -1}, "ab_ad" },
    /* idx 4 */ { DeltaKind::K2c_ERI, {-1, -1}, -1, -1, 0, {0, 2, 1, 3}, "ac_bd" },
    /* idx 5 */ { DeltaKind::K2c_ERI, {-1, -1}, -1, -1, 0, {0, 3, 1, 2}, "ad_bc" },
    /* idx 6 */ { DeltaKind::K2c_ERI, {-1, -1}, -1, -1, 0, {0, 1, 2, 3}, "ab_cd" },
    /* idx 7 */ { DeltaKind::K2b_Fock, {0, 3}, 4, 5, 1, {-1, -1, -1, -1}, "ab_bd" },
    /* idx 8 */ { DeltaKind::K2b_Fock, {0, 3}, 4, 5, -1, {-1, -1, -1, -1}, "ac_cd" },
    /* idx 9 */ { DeltaKind::K2b_Fock, {2, 3}, 4, 5, 1, {-1, -1, -1, -1}, "bc_bd" },
    /* idx 10 */ { DeltaKind::K2b_Fock, {2, 3}, 6, 7, 1, {-1, -1, -1, -1}, "ac_ad" },
    /* idx 11 */ { DeltaKind::K2b_Fock, {0, 1}, 6, 7, -1, {-1, -1, -1, -1}, "ad_bd" },
    /* idx 12 */ { DeltaKind::K2b_Fock, {0, 1}, 4, 5, -1, {-1, -1, -1, -1}, "ac_bc" },
    /* idx 13 */ { DeltaKind::K2b_Fock, {1, 2}, 6, 7, -1, {-1, -1, -1, -1}, "bd_cd" },
    /* idx 14 */ { DeltaKind::K2b_Fock, {1, 2}, 6, 7, 1, {-1, -1, -1, -1}, "ab_ac" },
};

constexpr int N_B50_PAIRS = 24;
constexpr std::pair<int,int> B50_PAIRS[N_B50_PAIRS] = { {0, 16}, {0, 17}, {1, 2}, {1, 10}, {2, 11}, {3, 16}, {3, 17}, {4, 5}, {4, 12}, {5, 13}, {6, 16}, {6, 17}, {7, 16}, {7, 17}, {8, 16}, {8, 17}, {9, 16}, {9, 17}, {10, 11}, {12, 13}, {14, 16}, {14, 17}, {15, 16}, {15, 17} };

// Indexed by catalog-basis K.
static const char* const SI_CONFIG_NAMES[N_CONFIGS] = {
    "PPS1",
    "OSS1",
    "OSS2",
    "PPS2",
    "OSS3",
    "OSS4",
    "DES1",
    "DES2",
    "DES3",
    "DES4",
    "OSS_DES1",
    "OSS_DES2",
    "OSS_DES3",
    "OSS_DES4",
    "DDES1",
    "DDES2",
    "DOSS_SPS1_0",
    "DOSS_SPS1_1",
};

// Parallels SI_CONFIG_NAMES, indexed by catalog-basis K.
static const char* const SI_CONFIG_DEFS[N_CONFIGS] = {
    "A[(core) Psi_0(a,d) * Psi_0(b,c) ]",
    "A[(core) Psi_1(a,d) * Psi_0(b,c) ]",
    "A[(core) Psi_0(a,d) * Psi_1(b,c) ]",
    "A[(core) Psi_0(a,c) * Psi_0(b,d) ]",
    "A[(core) Psi_1(a,c) * Psi_0(b,d) ]",
    "A[(core) Psi_0(a,c) * Psi_1(b,d) ]",
    "A[(core) Psi_2(a,d) * Psi_0(b,c) ]",
    "A[(core) Psi_0(a,d) * Psi_2(b,c) ]",
    "A[(core) Psi_2(a,c) * Psi_0(b,d) ]",
    "A[(core) Psi_0(a,c) * Psi_2(b,d) ]",
    "A[(core) Psi_2(a,d) * Psi_1(b,c) ]",
    "A[(core) Psi_1(a,d) * Psi_2(b,c) ]",
    "A[(core) Psi_2(a,c) * Psi_1(b,d) ]",
    "A[(core) Psi_1(a,c) * Psi_2(b,d) ]",
    "A[(core) Psi_2(a,d) * Psi_2(b,c) ]",
    "A[(core) Psi_2(a,c) * Psi_2(b,d) ]",
    "A[(core) Psi_1(a,d) * Psi_1(b,c) ] <spin-projected>",
    "A[(core) Psi_1(a,c) * Psi_1(b,d) ] <spin-projected>",
};

static const int PAIR_DEPS_INTS[99] = {
    0, 1, 1, 0, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21,
    22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1,
    2, 3, 4, 5, 6, 7, 3, 2, 2, 3, 4, 5, 6, 4, 5, 7,
    8, 1, 3, 9, 10, 1, 2, 11, 12, 6, 7, 8, 9, 11, 13, 14,
    15, 6, 7, 13, 14, 0, 3, 0, 2, 4, 5, 9, 10, 11, 12, 16,
    17, 9, 10, 13, 24, 25, 29, 31, 32, 8, 9, 12, 20, 21, 29, 35,
    36, 9, 11,
};

constexpr int N_PAIRS = 141;
constexpr int N_FON_POOL = 52;
constexpr int N_FON_IDX = 228;
constexpr int N_FON_SLOT_POOL = 16;
constexpr int N_FON_SLOT_IDX = 56;
constexpr int N_FOCK_IDXPART = 20;
constexpr int N_FOCK_VALPART = 118;
constexpr int N_FOCK_PACK = 620;
constexpr int N_ERI_IDXPART = 3;
constexpr int N_ERI_VALPART = 63;
constexpr int N_ERI_PACK = 284;
constexpr int N_LAGR_POOL = 160;
constexpr int N_E_VAL_POOL = 66;
constexpr int N_S_ROW_POOL = 24;

constexpr FonSlot FON_SLOT_VALUE_POOL[] = {
    {1, 1, 0},
    {0, 0, 0},
    {0, 1, 0},
    {1, 1, 1},
    {0, 1, 1},
    {0, 0, 1},
    {1, 0, 0},
    {1, 0, 1},
    {0, 2, 0},
    {0, 3, 0},
    {0, 3, 1},
    {0, 2, 1},
    {1, 3, 0},
    {1, 3, 1},
    {1, 2, 0},
    {1, 2, 1},
};
constexpr int FON_SLOT_IDX[] = {
    0, 1, 2, 3, 1, 4, 2, 5, 4, 5, 6, 7, 8, 9, 8, 10,
    9, 11, 11, 10, 12, 13, 14, 15, 6, 0, 0, 7, 6, 3, 3, 7,
    0, 3, 6, 7, 14, 12, 12, 15, 14, 13, 15, 13, 12, 13, 14, 15,
    1, 2, 4, 5, 8, 9, 11, 10,
};

extern const FonFactor FON_VALUE_POOL[];
extern const int FON_IDX[];
extern const coupling::ETermVal ETERM_VAL_POOL[];
extern const int E_PACK_INTS[];
extern const coupling::FockIdxPart FOCK_IDXPART_POOL[];
extern const coupling::FockValPart FOCK_VALPART_POOL[];
extern const int FOCK_PACK_INTS[];
extern const int FOCK_IDX_INTS[];
extern const coupling::EriIdxPart ERI_IDXPART_POOL[];
extern const coupling::EriValPart ERI_VALPART_POOL[];
extern const int ERI_PACK_INTS[];
extern const int ERI_IDX_INTS[];
extern const coupling::LagrTerm LAGR_ROW_POOL[];
extern const int LAGR_IDX_INTS[];
extern const coupling::STerm S_ROW_POOL[];
extern const int S_IDX_INTS[];

const coupling::PairCoupling PAIRS[] = {
    {0, 1, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[0], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 2, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[4], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 3, 0, &E_PACK_INTS[0], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[0], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 4, 0, nullptr, 0, &FOCK_IDX_INTS[0], 8, &LAGR_IDX_INTS[8], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {0, 5, 0, nullptr, 0, &FOCK_IDX_INTS[8], 8, &LAGR_IDX_INTS[10], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {0, 8, 0, &E_PACK_INTS[52], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[2], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 9, 0, &E_PACK_INTS[104], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[4], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 10, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[12], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 11, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[16], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 12, 0, nullptr, 0, &FOCK_IDX_INTS[16], 8, &LAGR_IDX_INTS[20], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {0, 13, 0, nullptr, 0, &FOCK_IDX_INTS[24], 8, &LAGR_IDX_INTS[22], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {0, 15, 0, &E_PACK_INTS[156], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[6], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {0, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[0], 12, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {0, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[12], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {1, 2, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[28], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {1, 3, 0, nullptr, 0, &FOCK_IDX_INTS[32], 8, &LAGR_IDX_INTS[24], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {1, 4, 0, nullptr, 0, &FOCK_IDX_INTS[40], 8, &LAGR_IDX_INTS[26], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[49], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {1, 5, 0, nullptr, 0, &FOCK_IDX_INTS[48], 8, &LAGR_IDX_INTS[28], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[53], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {1, 6, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[30], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 7, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[34], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 8, 0, nullptr, 0, &FOCK_IDX_INTS[56], 8, &LAGR_IDX_INTS[38], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {1, 9, 0, nullptr, 0, &FOCK_IDX_INTS[64], 8, &LAGR_IDX_INTS[40], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {1, 10, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[40], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {1, 11, 0, &E_PACK_INTS[208], 12, nullptr, 0, nullptr, 0, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[57], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 12, 0, nullptr, 0, &FOCK_IDX_INTS[72], 8, &LAGR_IDX_INTS[42], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[53], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {1, 13, 0, nullptr, 0, &FOCK_IDX_INTS[80], 8, &LAGR_IDX_INTS[44], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[49], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {1, 14, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[46], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 15, 0, nullptr, 0, &FOCK_IDX_INTS[88], 8, &LAGR_IDX_INTS[50], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {1, 16, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[52], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {1, 17, 0, nullptr, 0, &FOCK_IDX_INTS[96], 8, &LAGR_IDX_INTS[56], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {2, 3, 0, nullptr, 0, &FOCK_IDX_INTS[104], 8, &LAGR_IDX_INTS[60], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {2, 4, 0, nullptr, 0, &FOCK_IDX_INTS[112], 8, &LAGR_IDX_INTS[62], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[69], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {2, 5, 0, nullptr, 0, &FOCK_IDX_INTS[120], 8, &LAGR_IDX_INTS[64], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[71], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {2, 6, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[66], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {2, 7, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[70], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {2, 8, 0, nullptr, 0, &FOCK_IDX_INTS[128], 8, &LAGR_IDX_INTS[74], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {2, 9, 0, nullptr, 0, &FOCK_IDX_INTS[136], 8, &LAGR_IDX_INTS[76], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {2, 10, 0, &E_PACK_INTS[232], 12, nullptr, 0, nullptr, 0, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[73], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {2, 11, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[52], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {2, 12, 0, nullptr, 0, &FOCK_IDX_INTS[144], 8, &LAGR_IDX_INTS[78], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[71], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {2, 13, 0, nullptr, 0, &FOCK_IDX_INTS[152], 8, &LAGR_IDX_INTS[80], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[69], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {2, 14, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[82], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {2, 15, 0, nullptr, 0, &FOCK_IDX_INTS[160], 8, &LAGR_IDX_INTS[86], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {2, 16, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[88], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {2, 17, 0, nullptr, 0, &FOCK_IDX_INTS[168], 8, &LAGR_IDX_INTS[92], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {3, 4, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[96], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 5, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[100], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 6, 0, &E_PACK_INTS[256], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[8], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 7, 0, &E_PACK_INTS[308], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[10], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 10, 0, nullptr, 0, &FOCK_IDX_INTS[176], 8, &LAGR_IDX_INTS[104], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {3, 11, 0, nullptr, 0, &FOCK_IDX_INTS[184], 8, &LAGR_IDX_INTS[106], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {3, 12, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[108], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 13, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[112], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 14, 0, &E_PACK_INTS[360], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[12], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {3, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[64], 10, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {3, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[74], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {4, 5, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[90], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {4, 6, 0, nullptr, 0, &FOCK_IDX_INTS[192], 8, &LAGR_IDX_INTS[116], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {4, 7, 0, nullptr, 0, &FOCK_IDX_INTS[200], 8, &LAGR_IDX_INTS[118], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {4, 8, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[120], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {4, 9, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[124], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {4, 10, 0, nullptr, 0, &FOCK_IDX_INTS[208], 8, &LAGR_IDX_INTS[128], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[69], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {4, 11, 0, nullptr, 0, &FOCK_IDX_INTS[216], 8, &LAGR_IDX_INTS[130], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[49], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {4, 12, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[102], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {4, 13, 0, &E_PACK_INTS[412], 12, nullptr, 0, nullptr, 0, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[81], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {4, 14, 0, nullptr, 0, &FOCK_IDX_INTS[224], 8, &LAGR_IDX_INTS[132], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {4, 15, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[134], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {4, 16, 0, nullptr, 0, &FOCK_IDX_INTS[232], 8, &LAGR_IDX_INTS[138], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {4, 17, 0, nullptr, 0, &FOCK_IDX_INTS[240], 8, &LAGR_IDX_INTS[140], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {5, 6, 0, nullptr, 0, &FOCK_IDX_INTS[248], 8, &LAGR_IDX_INTS[144], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {5, 7, 0, nullptr, 0, &FOCK_IDX_INTS[256], 8, &LAGR_IDX_INTS[146], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {5, 8, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[148], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {5, 9, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[152], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {5, 10, 0, nullptr, 0, &FOCK_IDX_INTS[264], 8, &LAGR_IDX_INTS[156], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[71], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {5, 11, 0, nullptr, 0, &FOCK_IDX_INTS[272], 8, &LAGR_IDX_INTS[158], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[53], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {5, 12, 0, &E_PACK_INTS[436], 12, nullptr, 0, nullptr, 0, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[89], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {5, 13, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[114], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {5, 14, 0, nullptr, 0, &FOCK_IDX_INTS[280], 8, &LAGR_IDX_INTS[160], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {5, 15, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[162], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {5, 16, 0, nullptr, 0, &FOCK_IDX_INTS[288], 8, &LAGR_IDX_INTS[166], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {5, 17, 0, nullptr, 0, &FOCK_IDX_INTS[296], 8, &LAGR_IDX_INTS[168], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {6, 8, 0, &E_PACK_INTS[460], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[14], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {6, 9, 0, &E_PACK_INTS[512], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[16], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {6, 10, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[172], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {6, 11, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[176], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {6, 12, 0, nullptr, 0, &FOCK_IDX_INTS[304], 8, &LAGR_IDX_INTS[180], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {6, 13, 0, nullptr, 0, &FOCK_IDX_INTS[312], 8, &LAGR_IDX_INTS[182], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {6, 15, 0, &E_PACK_INTS[564], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[18], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {6, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[126], 12, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {6, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[138], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {7, 8, 0, &E_PACK_INTS[616], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[20], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {7, 9, 0, &E_PACK_INTS[668], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[22], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {7, 10, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[184], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {7, 11, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[188], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {7, 12, 0, nullptr, 0, &FOCK_IDX_INTS[320], 8, &LAGR_IDX_INTS[192], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {7, 13, 0, nullptr, 0, &FOCK_IDX_INTS[328], 8, &LAGR_IDX_INTS[194], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {7, 15, 0, &E_PACK_INTS[720], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[24], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {7, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[154], 12, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {7, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[166], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {8, 10, 0, nullptr, 0, &FOCK_IDX_INTS[336], 8, &LAGR_IDX_INTS[196], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {8, 11, 0, nullptr, 0, &FOCK_IDX_INTS[344], 8, &LAGR_IDX_INTS[198], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {8, 12, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[200], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {8, 13, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[204], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {8, 14, 0, &E_PACK_INTS[772], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[26], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {8, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[182], 10, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {8, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[192], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {9, 10, 0, nullptr, 0, &FOCK_IDX_INTS[352], 8, &LAGR_IDX_INTS[208], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {9, 11, 0, nullptr, 0, &FOCK_IDX_INTS[360], 8, &LAGR_IDX_INTS[210], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {9, 12, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[212], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {9, 13, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[216], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {9, 14, 0, &E_PACK_INTS[824], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[28], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {9, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[208], 10, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {9, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[218], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {10, 11, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[234], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {10, 12, 0, nullptr, 0, &FOCK_IDX_INTS[368], 8, &LAGR_IDX_INTS[220], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[71], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {10, 13, 0, nullptr, 0, &FOCK_IDX_INTS[376], 8, &LAGR_IDX_INTS[222], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[69], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {10, 14, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[224], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {10, 15, 0, nullptr, 0, &FOCK_IDX_INTS[384], 8, &LAGR_IDX_INTS[228], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {10, 16, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[230], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {10, 17, 0, nullptr, 0, &FOCK_IDX_INTS[392], 8, &LAGR_IDX_INTS[234], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[3], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {11, 12, 0, nullptr, 0, &FOCK_IDX_INTS[400], 8, &LAGR_IDX_INTS[238], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[53], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[55], 2} }},
    {11, 13, 0, nullptr, 0, &FOCK_IDX_INTS[408], 8, &LAGR_IDX_INTS[240], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[49], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[51], 2} }},
    {11, 14, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[242], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {11, 15, 0, nullptr, 0, &FOCK_IDX_INTS[416], 8, &LAGR_IDX_INTS[246], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[45], 2}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[47], 2} }},
    {11, 16, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[248], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {11, 17, 0, nullptr, 0, &FOCK_IDX_INTS[424], 8, &LAGR_IDX_INTS[252], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[65], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[67], 2} }},
    {12, 13, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[246], 12, nullptr, 0, { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {12, 14, 0, nullptr, 0, &FOCK_IDX_INTS[432], 8, &LAGR_IDX_INTS[256], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {12, 15, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[258], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {12, 16, 0, nullptr, 0, &FOCK_IDX_INTS[440], 8, &LAGR_IDX_INTS[262], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {12, 17, 0, nullptr, 0, &FOCK_IDX_INTS[448], 8, &LAGR_IDX_INTS[264], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[39], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {13, 14, 0, nullptr, 0, &FOCK_IDX_INTS[456], 8, &LAGR_IDX_INTS[268], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[0], 2} }},
    {13, 15, 0, nullptr, 0, nullptr, 0, &LAGR_IDX_INTS[270], 4, nullptr, 0, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {13, 16, 0, nullptr, 0, &FOCK_IDX_INTS[464], 8, &LAGR_IDX_INTS[274], 2, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {13, 17, 0, nullptr, 0, &FOCK_IDX_INTS[472], 8, &LAGR_IDX_INTS[276], 4, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[34], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[38], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[40], 2} }},
    {14, 15, 0, &E_PACK_INTS[876], 26, nullptr, 0, nullptr, 0, nullptr, 0, &S_IDX_INTS[30], 2, { {&PAIR_DEPS_INTS[4], 26}, {{&PAIR_DEPS_INTS[30], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
    {14, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[258], 12, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {14, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[270], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {15, 16, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[286], 10, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {15, 17, 1, nullptr, 0, nullptr, 0, nullptr, 0, &ERI_IDX_INTS[296], 16, nullptr, 0, { {nullptr, 0}, {{&PAIR_DEPS_INTS[40], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[42], 3} }},
    {16, 17, 0, &E_PACK_INTS[928], 2, nullptr, 0, nullptr, 0, nullptr, 0, nullptr, 0, { {&PAIR_DEPS_INTS[97], 2}, {{nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} }},
};

extern const TermCoeff TERM_COEFF_POOL[];
extern const TermWin TERM_WIN_POOL[];
extern const int TERM_PACK_INTS[];
extern const CellPq CELL_PQ_POOL[];
extern const CellWin CELL_WIN_POOL[];
extern const int CELL_PACK_INTS[];
extern const int DIAG_FON_IDX[];

namespace {

constexpr int RDM_ELEMS_N = 112;
const BlockRow RDM_ELEMS[RDM_ELEMS_N] = {
    {0, 1, 173, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 2, 174, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 3, 175, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 4, 179, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 5, 180, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 8, 181, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 9, 185, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 10, 189, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 11, 190, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 12, 191, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 13, 192, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {0, 15, 193, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 3, 197, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 4, 198, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 5, 199, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 6, 200, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 7, 201, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 8, 202, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 9, 203, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 11, 204, 2, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 12, 206, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 13, 207, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 14, 208, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 15, 209, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, 16, 210, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 3, 211, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 4, 212, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 5, 213, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 6, 214, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 7, 215, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 8, 216, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 9, 217, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 10, 218, 2, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 12, 220, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 13, 221, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 14, 222, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 15, 223, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, 16, 224, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 4, 225, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 5, 226, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 6, 227, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 7, 231, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 10, 235, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 11, 236, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 12, 237, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 13, 238, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, 14, 239, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 6, 243, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 7, 244, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 8, 245, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 9, 246, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 10, 221, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 11, 207, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 13, 247, 2, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 14, 249, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 15, 250, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 16, 251, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, 17, 252, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 6, 253, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 7, 254, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 8, 255, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 9, 256, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 10, 220, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 11, 206, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 12, 257, 2, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 14, 259, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 15, 260, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 16, 261, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, 17, 262, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 8, 263, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 9, 267, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 10, 174, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 11, 271, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 12, 272, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 13, 273, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, 15, 274, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 8, 278, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 9, 282, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 10, 286, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 11, 173, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 12, 287, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 13, 288, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, 15, 289, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, 10, 293, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, 11, 294, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, 12, 226, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, 13, 295, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, 14, 296, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, 10, 300, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, 11, 301, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, 12, 302, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, 13, 225, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, 14, 303, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, 12, 307, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, 13, 308, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, 14, 215, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, 15, 309, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, 16, 310, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, 12, 311, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, 13, 312, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, 14, 200, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, 15, 313, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, 16, 314, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {12, 14, 315, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {12, 15, 256, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {12, 16, 316, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {12, 17, 317, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {13, 14, 318, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {13, 15, 245, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {13, 16, 319, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {13, 17, 320, 1, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {14, 15, 321, 4, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
};

constexpr int WEIGHT_ELEMS_N = 18;
const BlockRow WEIGHT_ELEMS[WEIGHT_ELEMS_N] = {
    {0, -1, 0, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {1, -1, 12, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {2, -1, 20, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {3, -1, 28, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {4, -1, 40, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {5, -1, 48, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {6, -1, 56, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {7, -1, 68, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {8, -1, 80, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {9, -1, 92, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {10, -1, 104, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {11, -1, 112, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {12, -1, 120, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {13, -1, 128, 8, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {14, -1, 136, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {15, -1, 148, 12, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {16, -1, 160, 6, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
    {17, -1, 166, 7, FON_VALUE_POOL, DIAG_FON_IDX, FON_SLOT_VALUE_POOL, FON_SLOT_IDX, CELL_PQ_POOL, CELL_WIN_POOL, CELL_PACK_INTS, TERM_COEFF_POOL, TERM_WIN_POOL, TERM_PACK_INTS},
};

}  // namespace

const CatalogData STUDIO_DATA = {
    N_MICROSTATES, N_CONFIGS, N_GEMINALS, N_GENERATIONS,
    N_LAGRANGIAN_PAIRS, N_ACTIVE_ORBITALS, N_ELECTRONS, SCHEME,
    N_ORBITALS_PER_GEMINAL,
    MICROSTATES, GEMINAL_TEMPLATES, LAGRANGIAN_PAIRS, DIAG_DEPS,
    N_DELTAS, DELTA_SPECS,
    N_B50_PAIRS, B50_PAIRS,
    SI_CONFIG_NAMES, SI_CONFIG_DEFS,
    N_PAIRS, PAIRS, N_FON_POOL, FON_VALUE_POOL, N_FON_IDX, FON_IDX,
    N_FOCK_IDXPART, FOCK_IDXPART_POOL, N_FOCK_VALPART, FOCK_VALPART_POOL, N_FOCK_PACK, FOCK_PACK_INTS,
    N_ERI_IDXPART, ERI_IDXPART_POOL, N_ERI_VALPART, ERI_VALPART_POOL, N_ERI_PACK, ERI_PACK_INTS,
    N_LAGR_POOL, LAGR_ROW_POOL,
    N_E_VAL_POOL, ETERM_VAL_POOL,
    N_S_ROW_POOL, S_ROW_POOL,
    WEIGHT_ELEMS, WEIGHT_ELEMS_N, RDM_ELEMS, RDM_ELEMS_N,
    FON_SLOT_VALUE_POOL, N_FON_SLOT_POOL, FON_SLOT_IDX, N_FON_SLOT_IDX,
};

}  // namespace reks44_spin0

Catalog make_studio_reks44_spin0() {
    return Catalog{ Variant::Reks44_Spin0, &reks44_spin0::STUDIO_DATA };
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
