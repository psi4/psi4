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

#include "reks44_scheme0_spin0.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace reks44_scheme0_spin0 {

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

extern const FonSlot FON_SLOT_POOL_00[];
extern const FonFactor FON_POOL_00[];
extern const Term TERM_POOL_00[];
extern const Cell CELL_POOL_00[];

namespace {

constexpr int H_ELEMS_N = 141;
const ElemRow H_ELEMS[H_ELEMS_N] = {
    {0, 1, 0, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 2, 4, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 3, 8, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 4, 34, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 5, 40, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 8, 46, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 9, 72, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 10, 98, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 11, 102, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 12, 106, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 13, 112, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 15, 118, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 16, 144, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 17, 156, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 2, 172, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 3, 184, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 4, 190, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 5, 196, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 6, 202, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 7, 206, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 8, 210, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 9, 216, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 10, 222, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 11, 234, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 12, 246, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 13, 252, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 14, 258, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 15, 262, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 16, 268, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 17, 272, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 3, 280, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 4, 286, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 5, 292, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 6, 298, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 7, 302, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 8, 306, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 9, 312, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 10, 318, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 11, 330, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 12, 342, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 13, 348, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 14, 354, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 15, 358, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 16, 364, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 17, 368, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 4, 376, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 5, 380, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 6, 384, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 7, 410, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 10, 436, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 11, 442, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 12, 448, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 13, 452, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 14, 456, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 16, 482, 10, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 17, 492, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 5, 508, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 6, 520, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 7, 526, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 8, 532, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 9, 536, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 10, 540, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 11, 546, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 12, 552, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 13, 564, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 14, 576, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 15, 582, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 16, 586, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 17, 592, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 6, 600, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 7, 606, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 8, 612, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 9, 616, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 10, 620, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 11, 626, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 12, 632, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 13, 644, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 14, 656, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 15, 662, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 16, 666, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 17, 672, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 8, 680, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 9, 706, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 10, 732, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 11, 736, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 12, 740, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 13, 746, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 15, 752, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 16, 778, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 17, 790, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 8, 806, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 9, 832, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 10, 858, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 11, 862, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 12, 866, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 13, 872, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 15, 878, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 16, 904, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 17, 916, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 10, 932, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 11, 938, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 12, 944, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 13, 948, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 14, 952, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 16, 978, 10, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 17, 988, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 10, 1004, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 11, 1010, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 12, 1016, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 13, 1020, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 14, 1024, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 16, 1050, 10, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 17, 1060, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 11, 1076, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 12, 1088, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 13, 1094, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 14, 1100, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 15, 1104, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 16, 1110, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 17, 1114, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 12, 1122, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 13, 1128, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 14, 1134, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 15, 1138, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 16, 1144, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 17, 1148, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 13, 1156, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 14, 1168, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 15, 1174, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 16, 1178, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 17, 1184, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {13, 14, 1192, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {13, 15, 1198, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {13, 16, 1202, 6, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {13, 17, 1208, 8, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {14, 15, 1216, 26, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {14, 16, 1242, 12, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {14, 17, 1254, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {15, 16, 1270, 10, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {15, 17, 1280, 16, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {16, 17, 1296, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
};

constexpr int S_ELEMS_N = 34;
const ElemRow S_ELEMS[S_ELEMS_N] = {
    {0, 0, 1298, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 3, 1302, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 8, 1304, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 9, 1306, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {0, 15, 1308, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {1, 1, 1310, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {2, 2, 1312, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 3, 1314, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 6, 1318, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 7, 1320, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {3, 14, 1322, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {4, 4, 1324, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {5, 5, 1326, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 6, 1328, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 8, 1332, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 9, 1334, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {6, 15, 1336, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 7, 1338, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 8, 1342, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 9, 1344, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {7, 15, 1346, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 8, 1348, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {8, 14, 1352, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 9, 1354, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {9, 14, 1358, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {10, 10, 1360, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {11, 11, 1362, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {12, 12, 1364, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {13, 13, 1366, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {14, 14, 1368, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {14, 15, 1372, 2, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {15, 15, 1374, 4, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {16, 16, 1378, 1, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
    {17, 17, 1379, 1, FON_POOL_00, FON_SLOT_POOL_00, TERM_POOL_00, 0},
};

constexpr int RDM_ELEMS_N = 112;
const BlockRow RDM_ELEMS[RDM_ELEMS_N] = {
    {0, 1, 0, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 2, 1, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 3, 2, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 4, 6, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 5, 7, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 8, 8, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 9, 12, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 10, 16, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 11, 17, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 12, 18, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 13, 19, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {0, 15, 20, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 3, 24, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 4, 25, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 5, 26, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 6, 27, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 7, 28, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 8, 29, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 9, 30, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 11, 31, 2, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 12, 33, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 13, 34, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 14, 35, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 15, 36, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, 16, 37, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 3, 38, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 4, 39, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 5, 40, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 6, 41, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 7, 42, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 8, 43, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 9, 44, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 10, 45, 2, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 12, 47, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 13, 48, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 14, 49, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 15, 50, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, 16, 51, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 4, 52, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 5, 53, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 6, 54, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 7, 58, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 10, 62, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 11, 63, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 12, 64, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 13, 65, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, 14, 66, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 6, 70, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 7, 71, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 8, 72, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 9, 73, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 10, 74, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 11, 75, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 13, 76, 2, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 14, 78, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 15, 79, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 16, 80, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, 17, 81, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 6, 82, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 7, 83, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 8, 84, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 9, 85, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 10, 86, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 11, 87, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 12, 88, 2, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 14, 90, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 15, 91, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 16, 92, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, 17, 93, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 8, 94, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 9, 98, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 10, 102, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 11, 103, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 12, 104, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 13, 105, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, 15, 106, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 8, 110, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 9, 114, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 10, 118, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 11, 119, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 12, 120, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 13, 121, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, 15, 122, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, 10, 126, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, 11, 127, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, 12, 128, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, 13, 129, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, 14, 130, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, 10, 134, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, 11, 135, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, 12, 136, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, 13, 137, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, 14, 138, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, 12, 142, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, 13, 143, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, 14, 144, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, 15, 145, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, 16, 146, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, 12, 147, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, 13, 148, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, 14, 149, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, 15, 150, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, 16, 151, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {12, 14, 152, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {12, 15, 153, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {12, 16, 154, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {12, 17, 155, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {13, 14, 156, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {13, 15, 157, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {13, 16, 158, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {13, 17, 159, 1, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {14, 15, 160, 4, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
};

constexpr int WEIGHT_ELEMS_N = 18;
const BlockRow WEIGHT_ELEMS[WEIGHT_ELEMS_N] = {
    {0, -1, 164, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {1, -1, 176, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {2, -1, 184, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {3, -1, 192, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {4, -1, 204, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {5, -1, 212, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {6, -1, 220, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {7, -1, 232, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {8, -1, 244, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {9, -1, 256, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {10, -1, 268, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {11, -1, 276, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {12, -1, 284, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {13, -1, 292, 8, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {14, -1, 300, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {15, -1, 312, 12, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {16, -1, 324, 6, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
    {17, -1, 330, 7, FON_POOL_00, FON_SLOT_POOL_00, CELL_POOL_00, TERM_POOL_00},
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
    if (a == 0 && b == 16) return true;
    if (a == 0 && b == 17) return true;
    if (a == 1 && b == 2) return true;
    if (a == 1 && b == 10) return true;
    if (a == 2 && b == 11) return true;
    if (a == 3 && b == 16) return true;
    if (a == 3 && b == 17) return true;
    if (a == 4 && b == 5) return true;
    if (a == 4 && b == 12) return true;
    if (a == 5 && b == 13) return true;
    if (a == 6 && b == 16) return true;
    if (a == 6 && b == 17) return true;
    if (a == 7 && b == 16) return true;
    if (a == 7 && b == 17) return true;
    if (a == 8 && b == 16) return true;
    if (a == 8 && b == 17) return true;
    if (a == 9 && b == 16) return true;
    if (a == 9 && b == 17) return true;
    if (a == 10 && b == 11) return true;
    if (a == 12 && b == 13) return true;
    if (a == 14 && b == 16) return true;
    if (a == 14 && b == 17) return true;
    if (a == 15 && b == 16) return true;
    if (a == 15 && b == 17) return true;
    return false;
}

}  // namespace

namespace {
// PAIR_DEPS_TABLE rows hold IntSpan windows into the flat PAIR_DEPS_INTS[] blob.
static const int PAIR_DEPS_INTS[1198] = {
    0, 1, 1, 0, 1, 0, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17,
    20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36,
    0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 3, 0, 1, 4, 5, 6,
    7, 0, 1, 2, 2, 3, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17,
    20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36,
    0, 1, 2, 3, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21,
    22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1,
    2, 3, 0, 1, 0, 0, 1, 1, 4, 5, 6, 7, 0, 1, 2, 2,
    3, 4, 5, 6, 7, 0, 1, 3, 0, 1, 0, 3, 4, 5, 6, 7,
    14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32,
    33, 34, 35, 36, 0, 1, 2, 3, 0, 1, 4, 5, 6, 0, 1, 4,
    5, 6, 0, 1, 4, 5, 6, 4, 5, 2, 3, 1, 7, 8, 4, 5,
    6, 7, 1, 3, 9, 10, 4, 5, 6, 7, 1, 2, 11, 12, 0, 1,
    1, 0, 1, 1, 4, 5, 2, 3, 1, 7, 8, 4, 5, 2, 3, 1,
    7, 8, 0, 1, 4, 5, 6, 6, 7, 8, 9, 11, 13, 14, 15, 1,
    4, 5, 6, 7, 1, 2, 11, 12, 4, 5, 6, 7, 1, 3, 9, 10,
    0, 1, 1, 4, 5, 2, 3, 1, 7, 8, 1, 6, 7, 1, 13, 14,
    6, 7, 2, 3, 0, 13, 14, 4, 5, 6, 7, 0, 3, 11, 12, 4,
    5, 6, 7, 0, 2, 9, 10, 0, 1, 0, 0, 1, 0, 6, 7, 2,
    3, 0, 13, 14, 6, 7, 2, 3, 0, 13, 14, 4, 5, 9, 10, 11,
    12, 16, 17, 0, 0, 1, 4, 5, 6, 4, 5, 6, 7, 0, 2, 9,
    10, 4, 5, 6, 7, 0, 3, 11, 12, 0, 1, 0, 6, 7, 2, 3,
    0, 13, 14, 0, 4, 5, 0, 7, 8, 2, 3, 3, 2, 3, 2, 0,
    3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26,
    27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 0, 3, 4,
    5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28,
    30, 31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 6, 7, 2, 3, 0,
    13, 14, 4, 5, 2, 3, 1, 7, 8, 2, 3, 2, 2, 3, 3, 0,
    3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26,
    27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 2, 3, 4,
    5, 6, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 4, 5, 6, 7,
    0, 1, 3, 0, 1, 4, 5, 6, 7, 0, 1, 3, 0, 1, 2, 3,
    3, 2, 3, 3, 4, 5, 6, 7, 0, 3, 11, 12, 4, 5, 6, 7,
    1, 3, 9, 10, 2, 3, 4, 5, 6, 9, 10, 13, 24, 25, 29, 31,
    32, 3, 4, 5, 6, 7, 0, 1, 3, 0, 1, 2, 3, 3, 4, 5,
    6, 7, 3, 2, 3, 4, 5, 6, 7, 3, 2, 3, 4, 5, 6, 7,
    0, 1, 2, 2, 3, 4, 5, 6, 7, 0, 1, 2, 2, 3, 2, 3,
    2, 2, 3, 2, 4, 5, 6, 7, 0, 2, 9, 10, 4, 5, 6, 7,
    1, 2, 11, 12, 8, 9, 12, 20, 21, 29, 35, 36, 2, 2, 3, 4,
    5, 6, 4, 5, 6, 7, 0, 1, 2, 2, 3, 2, 3, 2, 4, 5,
    6, 7, 2, 0, 1, 4, 5, 6, 7, 2, 0, 1, 0, 3, 4, 5,
    6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30,
    31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 0, 3, 4, 5, 6, 7,
    14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32,
    33, 34, 35, 36, 0, 1, 2, 3, 0, 1, 0, 0, 1, 1, 4, 5,
    6, 7, 0, 1, 2, 2, 3, 4, 5, 6, 7, 0, 1, 3, 0, 1,
    0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25,
    26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 0, 1,
    4, 5, 6, 0, 1, 4, 5, 6, 0, 3, 4, 5, 6, 7, 14, 15,
    16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34,
    35, 36, 0, 1, 2, 3, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17,
    20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36,
    0, 1, 2, 3, 0, 1, 0, 0, 1, 1, 4, 5, 6, 7, 0, 1,
    2, 2, 3, 4, 5, 6, 7, 0, 1, 3, 0, 1, 0, 3, 4, 5,
    6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30,
    31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 0, 1, 4, 5, 6, 0,
    1, 4, 5, 6, 6, 7, 2, 3, 0, 13, 14, 4, 5, 2, 3, 1,
    7, 8, 2, 3, 2, 2, 3, 3, 0, 3, 4, 5, 6, 7, 14, 15,
    16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34,
    35, 36, 0, 1, 2, 3, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6,
    6, 7, 2, 3, 0, 13, 14, 4, 5, 2, 3, 1, 7, 8, 2, 3,
    2, 2, 3, 3, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21,
    22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1,
    2, 3, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 0, 1, 4, 5,
    6, 4, 5, 6, 7, 0, 2, 9, 10, 4, 5, 6, 7, 0, 3, 11,
    12, 0, 1, 0, 6, 7, 2, 3, 0, 13, 14, 0, 4, 5, 0, 7,
    8, 4, 5, 6, 7, 1, 2, 11, 12, 4, 5, 6, 7, 1, 3, 9,
    10, 0, 1, 1, 4, 5, 2, 3, 1, 7, 8, 1, 6, 7, 1, 13,
    14, 2, 3, 4, 5, 6, 4, 5, 6, 7, 0, 1, 2, 2, 3, 2,
    3, 2, 4, 5, 6, 7, 2, 0, 1, 4, 5, 6, 7, 2, 0, 1,
    4, 5, 6, 7, 0, 1, 3, 0, 1, 2, 3, 3, 4, 5, 6, 7,
    3, 2, 3, 4, 5, 6, 7, 3, 2, 3, 0, 3, 4, 5, 6, 7,
    14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32,
    33, 34, 35, 36, 0, 1, 2, 3, 0, 1, 4, 5, 6, 0, 1, 4,
    5, 6, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 9, 11,
};
static const PairDeps PAIR_DEPS_TABLE[141] = {
    /* [0,1] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[0], 2}, {&PAIR_DEPS_INTS[2], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,2] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[3], 2}, {&PAIR_DEPS_INTS[5], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,3] */ { {&PAIR_DEPS_INTS[6], 26}, {{&PAIR_DEPS_INTS[32], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,4] */ { {&PAIR_DEPS_INTS[36], 4}, {{&PAIR_DEPS_INTS[40], 2}, {&PAIR_DEPS_INTS[42], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[43], 2} },
    /* [0,5] */ { {&PAIR_DEPS_INTS[45], 4}, {{&PAIR_DEPS_INTS[49], 2}, {&PAIR_DEPS_INTS[51], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[52], 2} },
    /* [0,8] */ { {&PAIR_DEPS_INTS[54], 26}, {{&PAIR_DEPS_INTS[80], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,9] */ { {&PAIR_DEPS_INTS[84], 26}, {{&PAIR_DEPS_INTS[110], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,10] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[114], 2}, {&PAIR_DEPS_INTS[116], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,11] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[117], 2}, {&PAIR_DEPS_INTS[119], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,12] */ { {&PAIR_DEPS_INTS[120], 4}, {{&PAIR_DEPS_INTS[124], 2}, {&PAIR_DEPS_INTS[126], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[127], 2} },
    /* [0,13] */ { {&PAIR_DEPS_INTS[129], 4}, {{&PAIR_DEPS_INTS[133], 2}, {&PAIR_DEPS_INTS[135], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[136], 2} },
    /* [0,15] */ { {&PAIR_DEPS_INTS[138], 26}, {{&PAIR_DEPS_INTS[164], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [0,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[168], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[170], 3} },
    /* [0,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[173], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[175], 3} },
    /* [1,2] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[178], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[180], 3} },
    /* [1,3] */ { {&PAIR_DEPS_INTS[183], 2}, {{&PAIR_DEPS_INTS[185], 2}, {&PAIR_DEPS_INTS[187], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[188], 2} },
    /* [1,4] */ { {&PAIR_DEPS_INTS[190], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[194], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[196], 2} },
    /* [1,5] */ { {&PAIR_DEPS_INTS[198], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[202], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[204], 2} },
    /* [1,6] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[206], 2}, {&PAIR_DEPS_INTS[208], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,7] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[209], 2}, {&PAIR_DEPS_INTS[211], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,8] */ { {&PAIR_DEPS_INTS[212], 2}, {{&PAIR_DEPS_INTS[214], 2}, {&PAIR_DEPS_INTS[216], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[217], 2} },
    /* [1,9] */ { {&PAIR_DEPS_INTS[219], 2}, {{&PAIR_DEPS_INTS[221], 2}, {&PAIR_DEPS_INTS[223], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[224], 2} },
    /* [1,10] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[226], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[228], 3} },
    /* [1,11] */ { {&PAIR_DEPS_INTS[231], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[239], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,12] */ { {&PAIR_DEPS_INTS[240], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[244], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[246], 2} },
    /* [1,13] */ { {&PAIR_DEPS_INTS[248], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[252], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[254], 2} },
    /* [1,14] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[256], 2}, {&PAIR_DEPS_INTS[258], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,15] */ { {&PAIR_DEPS_INTS[259], 2}, {{&PAIR_DEPS_INTS[261], 2}, {&PAIR_DEPS_INTS[263], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[264], 2} },
    /* [1,16] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[266], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [1,17] */ { {&PAIR_DEPS_INTS[267], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[269], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[270], 2} },
    /* [2,3] */ { {&PAIR_DEPS_INTS[272], 2}, {{&PAIR_DEPS_INTS[274], 2}, {&PAIR_DEPS_INTS[276], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[277], 2} },
    /* [2,4] */ { {&PAIR_DEPS_INTS[279], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[283], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[285], 2} },
    /* [2,5] */ { {&PAIR_DEPS_INTS[287], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[291], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[293], 2} },
    /* [2,6] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[295], 2}, {&PAIR_DEPS_INTS[297], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [2,7] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[298], 2}, {&PAIR_DEPS_INTS[300], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [2,8] */ { {&PAIR_DEPS_INTS[301], 2}, {{&PAIR_DEPS_INTS[303], 2}, {&PAIR_DEPS_INTS[305], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[306], 2} },
    /* [2,9] */ { {&PAIR_DEPS_INTS[308], 2}, {{&PAIR_DEPS_INTS[310], 2}, {&PAIR_DEPS_INTS[312], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[313], 2} },
    /* [2,10] */ { {&PAIR_DEPS_INTS[315], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[323], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [2,11] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[324], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[326], 3} },
    /* [2,12] */ { {&PAIR_DEPS_INTS[329], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[333], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[335], 2} },
    /* [2,13] */ { {&PAIR_DEPS_INTS[337], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[341], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[343], 2} },
    /* [2,14] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[345], 2}, {&PAIR_DEPS_INTS[347], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [2,15] */ { {&PAIR_DEPS_INTS[348], 2}, {{&PAIR_DEPS_INTS[350], 2}, {&PAIR_DEPS_INTS[352], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[353], 2} },
    /* [2,16] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[355], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [2,17] */ { {&PAIR_DEPS_INTS[356], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[358], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[359], 2} },
    /* [3,4] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[361], 2}, {&PAIR_DEPS_INTS[363], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,5] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[364], 2}, {&PAIR_DEPS_INTS[366], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,6] */ { {&PAIR_DEPS_INTS[367], 26}, {{&PAIR_DEPS_INTS[393], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,7] */ { {&PAIR_DEPS_INTS[397], 26}, {{&PAIR_DEPS_INTS[423], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,10] */ { {&PAIR_DEPS_INTS[427], 2}, {{&PAIR_DEPS_INTS[429], 2}, {&PAIR_DEPS_INTS[431], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[432], 2} },
    /* [3,11] */ { {&PAIR_DEPS_INTS[434], 2}, {{&PAIR_DEPS_INTS[436], 2}, {&PAIR_DEPS_INTS[438], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[439], 2} },
    /* [3,12] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[441], 2}, {&PAIR_DEPS_INTS[443], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,13] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[444], 2}, {&PAIR_DEPS_INTS[446], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,14] */ { {&PAIR_DEPS_INTS[447], 26}, {{&PAIR_DEPS_INTS[473], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [3,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[477], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[479], 3} },
    /* [3,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[482], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[484], 3} },
    /* [4,5] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[487], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[489], 3} },
    /* [4,6] */ { {&PAIR_DEPS_INTS[492], 4}, {{&PAIR_DEPS_INTS[496], 2}, {&PAIR_DEPS_INTS[498], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[499], 2} },
    /* [4,7] */ { {&PAIR_DEPS_INTS[501], 4}, {{&PAIR_DEPS_INTS[505], 2}, {&PAIR_DEPS_INTS[507], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[508], 2} },
    /* [4,8] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[510], 2}, {&PAIR_DEPS_INTS[512], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [4,9] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[513], 2}, {&PAIR_DEPS_INTS[515], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [4,10] */ { {&PAIR_DEPS_INTS[516], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[520], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[522], 2} },
    /* [4,11] */ { {&PAIR_DEPS_INTS[524], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[528], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[530], 2} },
    /* [4,12] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[532], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[534], 3} },
    /* [4,13] */ { {&PAIR_DEPS_INTS[537], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[545], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [4,14] */ { {&PAIR_DEPS_INTS[546], 4}, {{&PAIR_DEPS_INTS[550], 2}, {&PAIR_DEPS_INTS[552], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[553], 2} },
    /* [4,15] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[555], 2}, {&PAIR_DEPS_INTS[557], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [4,16] */ { {&PAIR_DEPS_INTS[558], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[562], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[563], 2} },
    /* [4,17] */ { {&PAIR_DEPS_INTS[565], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[569], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[570], 2} },
    /* [5,6] */ { {&PAIR_DEPS_INTS[572], 4}, {{&PAIR_DEPS_INTS[576], 2}, {&PAIR_DEPS_INTS[578], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[579], 2} },
    /* [5,7] */ { {&PAIR_DEPS_INTS[581], 4}, {{&PAIR_DEPS_INTS[585], 2}, {&PAIR_DEPS_INTS[587], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[588], 2} },
    /* [5,8] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[590], 2}, {&PAIR_DEPS_INTS[592], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [5,9] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[593], 2}, {&PAIR_DEPS_INTS[595], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [5,10] */ { {&PAIR_DEPS_INTS[596], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[600], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[602], 2} },
    /* [5,11] */ { {&PAIR_DEPS_INTS[604], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[608], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[610], 2} },
    /* [5,12] */ { {&PAIR_DEPS_INTS[612], 8}, {{nullptr, 0}, {&PAIR_DEPS_INTS[620], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [5,13] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[621], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[623], 3} },
    /* [5,14] */ { {&PAIR_DEPS_INTS[626], 4}, {{&PAIR_DEPS_INTS[630], 2}, {&PAIR_DEPS_INTS[632], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[633], 2} },
    /* [5,15] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[635], 2}, {&PAIR_DEPS_INTS[637], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [5,16] */ { {&PAIR_DEPS_INTS[638], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[642], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[643], 2} },
    /* [5,17] */ { {&PAIR_DEPS_INTS[645], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[649], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[650], 2} },
    /* [6,8] */ { {&PAIR_DEPS_INTS[652], 26}, {{&PAIR_DEPS_INTS[678], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [6,9] */ { {&PAIR_DEPS_INTS[682], 26}, {{&PAIR_DEPS_INTS[708], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [6,10] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[712], 2}, {&PAIR_DEPS_INTS[714], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [6,11] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[715], 2}, {&PAIR_DEPS_INTS[717], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [6,12] */ { {&PAIR_DEPS_INTS[718], 4}, {{&PAIR_DEPS_INTS[722], 2}, {&PAIR_DEPS_INTS[724], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[725], 2} },
    /* [6,13] */ { {&PAIR_DEPS_INTS[727], 4}, {{&PAIR_DEPS_INTS[731], 2}, {&PAIR_DEPS_INTS[733], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[734], 2} },
    /* [6,15] */ { {&PAIR_DEPS_INTS[736], 26}, {{&PAIR_DEPS_INTS[762], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [6,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[766], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[768], 3} },
    /* [6,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[771], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[773], 3} },
    /* [7,8] */ { {&PAIR_DEPS_INTS[776], 26}, {{&PAIR_DEPS_INTS[802], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [7,9] */ { {&PAIR_DEPS_INTS[806], 26}, {{&PAIR_DEPS_INTS[832], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [7,10] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[836], 2}, {&PAIR_DEPS_INTS[838], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [7,11] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[839], 2}, {&PAIR_DEPS_INTS[841], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [7,12] */ { {&PAIR_DEPS_INTS[842], 4}, {{&PAIR_DEPS_INTS[846], 2}, {&PAIR_DEPS_INTS[848], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[849], 2} },
    /* [7,13] */ { {&PAIR_DEPS_INTS[851], 4}, {{&PAIR_DEPS_INTS[855], 2}, {&PAIR_DEPS_INTS[857], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[858], 2} },
    /* [7,15] */ { {&PAIR_DEPS_INTS[860], 26}, {{&PAIR_DEPS_INTS[886], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [7,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[890], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[892], 3} },
    /* [7,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[895], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[897], 3} },
    /* [8,10] */ { {&PAIR_DEPS_INTS[900], 2}, {{&PAIR_DEPS_INTS[902], 2}, {&PAIR_DEPS_INTS[904], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[905], 2} },
    /* [8,11] */ { {&PAIR_DEPS_INTS[907], 2}, {{&PAIR_DEPS_INTS[909], 2}, {&PAIR_DEPS_INTS[911], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[912], 2} },
    /* [8,12] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[914], 2}, {&PAIR_DEPS_INTS[916], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [8,13] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[917], 2}, {&PAIR_DEPS_INTS[919], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [8,14] */ { {&PAIR_DEPS_INTS[920], 26}, {{&PAIR_DEPS_INTS[946], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [8,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[950], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[952], 3} },
    /* [8,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[955], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[957], 3} },
    /* [9,10] */ { {&PAIR_DEPS_INTS[960], 2}, {{&PAIR_DEPS_INTS[962], 2}, {&PAIR_DEPS_INTS[964], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[965], 2} },
    /* [9,11] */ { {&PAIR_DEPS_INTS[967], 2}, {{&PAIR_DEPS_INTS[969], 2}, {&PAIR_DEPS_INTS[971], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[972], 2} },
    /* [9,12] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[974], 2}, {&PAIR_DEPS_INTS[976], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [9,13] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[977], 2}, {&PAIR_DEPS_INTS[979], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [9,14] */ { {&PAIR_DEPS_INTS[980], 26}, {{&PAIR_DEPS_INTS[1006], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [9,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1010], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1012], 3} },
    /* [9,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1015], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1017], 3} },
    /* [10,11] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1020], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1022], 3} },
    /* [10,12] */ { {&PAIR_DEPS_INTS[1025], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1029], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1031], 2} },
    /* [10,13] */ { {&PAIR_DEPS_INTS[1033], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1037], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1039], 2} },
    /* [10,14] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1041], 2}, {&PAIR_DEPS_INTS[1043], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [10,15] */ { {&PAIR_DEPS_INTS[1044], 2}, {{&PAIR_DEPS_INTS[1046], 2}, {&PAIR_DEPS_INTS[1048], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1049], 2} },
    /* [10,16] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1051], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [10,17] */ { {&PAIR_DEPS_INTS[1052], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1054], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1055], 2} },
    /* [11,12] */ { {&PAIR_DEPS_INTS[1057], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1061], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1063], 2} },
    /* [11,13] */ { {&PAIR_DEPS_INTS[1065], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1069], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1071], 2} },
    /* [11,14] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1073], 2}, {&PAIR_DEPS_INTS[1075], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [11,15] */ { {&PAIR_DEPS_INTS[1076], 2}, {{&PAIR_DEPS_INTS[1078], 2}, {&PAIR_DEPS_INTS[1080], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1081], 2} },
    /* [11,16] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1083], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [11,17] */ { {&PAIR_DEPS_INTS[1084], 2}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1086], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1087], 2} },
    /* [12,13] */ { {nullptr, 0}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1089], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1091], 3} },
    /* [12,14] */ { {&PAIR_DEPS_INTS[1094], 4}, {{&PAIR_DEPS_INTS[1098], 2}, {&PAIR_DEPS_INTS[1100], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1101], 2} },
    /* [12,15] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1103], 2}, {&PAIR_DEPS_INTS[1105], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [12,16] */ { {&PAIR_DEPS_INTS[1106], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1110], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1111], 2} },
    /* [12,17] */ { {&PAIR_DEPS_INTS[1113], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1117], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1118], 2} },
    /* [13,14] */ { {&PAIR_DEPS_INTS[1120], 4}, {{&PAIR_DEPS_INTS[1124], 2}, {&PAIR_DEPS_INTS[1126], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1127], 2} },
    /* [13,15] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1129], 2}, {&PAIR_DEPS_INTS[1131], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [13,16] */ { {&PAIR_DEPS_INTS[1132], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1136], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1137], 2} },
    /* [13,17] */ { {&PAIR_DEPS_INTS[1139], 4}, {{nullptr, 0}, {&PAIR_DEPS_INTS[1143], 1}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1144], 2} },
    /* [14,15] */ { {&PAIR_DEPS_INTS[1146], 26}, {{&PAIR_DEPS_INTS[1172], 4}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
    /* [14,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1176], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1178], 3} },
    /* [14,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1181], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1183], 3} },
    /* [15,16] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1186], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1188], 3} },
    /* [15,17] */ { {nullptr, 0}, {{&PAIR_DEPS_INTS[1191], 2}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {&PAIR_DEPS_INTS[1193], 3} },
    /* [16,17] */ { {&PAIR_DEPS_INTS[1196], 2}, {{nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}, {nullptr, 0}}, {nullptr, 0} },
};
static const int PAIR_DEPS_KEYS[141][2] = {
    {0, 1},
    {0, 2},
    {0, 3},
    {0, 4},
    {0, 5},
    {0, 8},
    {0, 9},
    {0, 10},
    {0, 11},
    {0, 12},
    {0, 13},
    {0, 15},
    {0, 16},
    {0, 17},
    {1, 2},
    {1, 3},
    {1, 4},
    {1, 5},
    {1, 6},
    {1, 7},
    {1, 8},
    {1, 9},
    {1, 10},
    {1, 11},
    {1, 12},
    {1, 13},
    {1, 14},
    {1, 15},
    {1, 16},
    {1, 17},
    {2, 3},
    {2, 4},
    {2, 5},
    {2, 6},
    {2, 7},
    {2, 8},
    {2, 9},
    {2, 10},
    {2, 11},
    {2, 12},
    {2, 13},
    {2, 14},
    {2, 15},
    {2, 16},
    {2, 17},
    {3, 4},
    {3, 5},
    {3, 6},
    {3, 7},
    {3, 10},
    {3, 11},
    {3, 12},
    {3, 13},
    {3, 14},
    {3, 16},
    {3, 17},
    {4, 5},
    {4, 6},
    {4, 7},
    {4, 8},
    {4, 9},
    {4, 10},
    {4, 11},
    {4, 12},
    {4, 13},
    {4, 14},
    {4, 15},
    {4, 16},
    {4, 17},
    {5, 6},
    {5, 7},
    {5, 8},
    {5, 9},
    {5, 10},
    {5, 11},
    {5, 12},
    {5, 13},
    {5, 14},
    {5, 15},
    {5, 16},
    {5, 17},
    {6, 8},
    {6, 9},
    {6, 10},
    {6, 11},
    {6, 12},
    {6, 13},
    {6, 15},
    {6, 16},
    {6, 17},
    {7, 8},
    {7, 9},
    {7, 10},
    {7, 11},
    {7, 12},
    {7, 13},
    {7, 15},
    {7, 16},
    {7, 17},
    {8, 10},
    {8, 11},
    {8, 12},
    {8, 13},
    {8, 14},
    {8, 16},
    {8, 17},
    {9, 10},
    {9, 11},
    {9, 12},
    {9, 13},
    {9, 14},
    {9, 16},
    {9, 17},
    {10, 11},
    {10, 12},
    {10, 13},
    {10, 14},
    {10, 15},
    {10, 16},
    {10, 17},
    {11, 12},
    {11, 13},
    {11, 14},
    {11, 15},
    {11, 16},
    {11, 17},
    {12, 13},
    {12, 14},
    {12, 15},
    {12, 16},
    {12, 17},
    {13, 14},
    {13, 15},
    {13, 16},
    {13, 17},
    {14, 15},
    {14, 16},
    {14, 17},
    {15, 16},
    {15, 17},
    {16, 17},
};

const PairDeps* pair_deps_lookup(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);
    int lo = 0, hi = 141;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        int kj = PAIR_DEPS_KEYS[mid][0], kk = PAIR_DEPS_KEYS[mid][1];
        if (kj < a || (kj == a && kk < b)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < 141 && PAIR_DEPS_KEYS[lo][0] == a && PAIR_DEPS_KEYS[lo][1] == b)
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
    N_DELTAS, DELTA_SPECS,
    N_B50_PAIRS, B50_PAIRS,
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

}  // namespace reks44_scheme0_spin0

Catalog make_studio_reks44_scheme0_spin0() {
    return Catalog{ Variant::Reks44_Scheme0_Spin0, &reks44_scheme0_spin0::STUDIO_DATA, &reks44_scheme0_spin0::STUDIO_FNS };
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
