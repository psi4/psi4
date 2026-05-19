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

#include "reks_math.h"

#include <cmath>
#include <stdexcept>

namespace psi {
namespace reks {
namespace arch {
namespace {

// ============================================================================
// Constants
// ============================================================================

constexpr int N_MICROSTATES      = 37;
constexpr int N_CONFIGS          = 18;
constexpr int N_N_GEMINALS       = 4;
constexpr int N_M_GEMINALS       = 4;
constexpr int N_LAGRANGIAN_PAIRS = 6;
constexpr int N_ACTIVE_ORBITALS  = 4;

// ============================================================================
// Static tables
// ============================================================================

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

constexpr GeminalTemplate N_GEMINAL_TEMPLATES[N_N_GEMINALS] = {
    {0, {0, 3}},
    {0, {1, 2}},
    {1, {0, 2}},
    {1, {1, 3}},
};

constexpr GeminalTemplate M_GEMINAL_TEMPLATES[N_M_GEMINALS] = {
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
    /* K=0 PPS1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {0, 1}, {} },
    /* K=1 OSS1 */ {{6, 7, 8, 9, 11, 13, 14, 15}, {}, {1} },
    /* K=2 OSS2 */ {{4, 5, 9, 10, 11, 12, 16, 17}, {}, {0} },
    /* K=3 PPS2 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {2, 3}, {} },
    /* K=4 OSS3 */ {{9, 10, 13, 24, 25, 29, 31, 32}, {}, {3} },
    /* K=5 OSS4 */ {{8, 9, 12, 20, 21, 29, 35, 36}, {}, {2} },
    /* K=6 DES1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {0, 1}, {} },
    /* K=7 DES2 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {0, 1}, {} },
    /* K=8 DES3 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {2, 3}, {} },
    /* K=9 DES4 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {2, 3}, {} },
    /* K=10 OSS_DES1 */ {{4, 5, 9, 10, 11, 12, 16, 17}, {}, {0} },
    /* K=11 OSS_DES2 */ {{6, 7, 8, 9, 11, 13, 14, 15}, {}, {1} },
    /* K=12 OSS_DES3 */ {{8, 9, 12, 20, 21, 29, 35, 36}, {}, {2} },
    /* K=13 OSS_DES4 */ {{9, 10, 13, 24, 25, 29, 31, 32}, {}, {3} },
    /* K=14 DDES1 */ {{0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17}, {0, 1}, {} },
    /* K=15 DDES2 */ {{0, 3, 18, 19, 20, 21, 24, 25, 31, 32, 35, 36}, {2, 3}, {} },
    /* K=16 DOSS_SPS1_0 */ {{8, 9, 10, 11, 12, 13}, {}, {} },
    /* K=17 DOSS_SPS1_1 */ {{8, 9, 10, 11, 12, 13, 29}, {}, {} },
};

constexpr const char* CONFIG_NAMES[N_CONFIGS] = {
    /* K=0 */ "PPS1",
    /* K=1 */ "OSS1",
    /* K=2 */ "OSS2",
    /* K=3 */ "PPS2",
    /* K=4 */ "OSS3",
    /* K=5 */ "OSS4",
    /* K=6 */ "DES1",
    /* K=7 */ "DES2",
    /* K=8 */ "DES3",
    /* K=9 */ "DES4",
    /* K=10 */ "OSS_DES1",
    /* K=11 */ "OSS_DES2",
    /* K=12 */ "OSS_DES3",
    /* K=13 */ "OSS_DES4",
    /* K=14 */ "DDES1",
    /* K=15 */ "DDES2",
    /* K=16 */ "DOSS_SPS1_0",
    /* K=17 */ "DOSS_SPS1_1",
};

constexpr ConfigKind CONFIG_KINDS[N_CONFIGS] = {
    /* K=0 PPS1 */ ConfigKind{0, 0, 0, /*flags*/ 0x00},
    /* K=1 OSS1 */ ConfigKind{1, 0, 0, /*flags*/ 0x00},
    /* K=2 OSS2 */ ConfigKind{1, 0, 0, /*flags*/ 0x00},
    /* K=3 PPS2 */ ConfigKind{0, 0, 1, /*flags*/ 0x00},
    /* K=4 OSS3 */ ConfigKind{1, 0, 1, /*flags*/ 0x00},
    /* K=5 OSS4 */ ConfigKind{1, 0, 1, /*flags*/ 0x00},
    /* K=6 DES1 */ ConfigKind{0, 1, 0, /*flags*/ 0x00},
    /* K=7 DES2 */ ConfigKind{0, 1, 0, /*flags*/ 0x00},
    /* K=8 DES3 */ ConfigKind{0, 1, 1, /*flags*/ 0x00},
    /* K=9 DES4 */ ConfigKind{0, 1, 1, /*flags*/ 0x00},
    /* K=10 OSS_DES1 */ ConfigKind{1, 1, 0, /*flags*/ 0x00},
    /* K=11 OSS_DES2 */ ConfigKind{1, 1, 0, /*flags*/ 0x00},
    /* K=12 OSS_DES3 */ ConfigKind{1, 1, 1, /*flags*/ 0x00},
    /* K=13 OSS_DES4 */ ConfigKind{1, 1, 1, /*flags*/ 0x00},
    /* K=14 DDES1 */ ConfigKind{0, 2, 0, /*flags*/ 0x00},
    /* K=15 DDES2 */ ConfigKind{0, 2, 1, /*flags*/ 0x00},
    /* K=16 DOSS_SPS1_0 */ ConfigKind{2, 0, -1, /*flags*/ 0x01},
    /* K=17 DOSS_SPS1_1 */ ConfigKind{2, 0, -1, /*flags*/ 0x01},
};

constexpr bool IS_CONSTANT_K[N_CONFIGS] = {
    /* K=0 PPS1 */ false,
    /* K=1 OSS1 */ false,
    /* K=2 OSS2 */ false,
    /* K=3 PPS2 */ false,
    /* K=4 OSS3 */ false,
    /* K=5 OSS4 */ false,
    /* K=6 DES1 */ false,
    /* K=7 DES2 */ false,
    /* K=8 DES3 */ false,
    /* K=9 DES4 */ false,
    /* K=10 OSS_DES1 */ false,
    /* K=11 OSS_DES2 */ false,
    /* K=12 OSS_DES3 */ false,
    /* K=13 OSS_DES4 */ false,
    /* K=14 DDES1 */ false,
    /* K=15 DDES2 */ false,
    /* K=16 DOSS_SPS1_0 */ true,
    /* K=17 DOSS_SPS1_1 */ true,
};

// ============================================================================
// Helper formulas
// ============================================================================

inline void weights_PPS1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);
    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    C_L[0] = 0.25 * n0_a * n0_b;
    C_L[1] = 0.25 * n0_a * n0_c;
    C_L[2] = 0.25 * n0_b * n0_d;
    C_L[3] = 0.25 * n0_c * n0_d;
    C_L[4] = -0.5 * f_interp_bc * n0_a;
    C_L[5] = 0.5 * f_interp_bc * n0_a;
    C_L[6] = -0.5 * f_interp_ad * n0_b;
    C_L[7] = 0.5 * f_interp_ad * n0_b;
    C_L[14] = -0.5 * f_interp_ad * n0_c;
    C_L[15] = 0.5 * f_interp_ad * n0_c;
    C_L[16] = 0.5 * f_interp_bc * n0_d;
    C_L[17] = -0.5 * f_interp_bc * n0_d;
}

inline void derivs_PPS1_n_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = n0_d - n0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    dC[0]  = 0.25 * n0_b;
    dC[1]  = 0.25 * n0_c;
    dC[2]  = -0.25 * n0_b;
    dC[3]  = -0.25 * n0_c;
    dC[4]  = -0.5 * f_interp_bc;
    dC[5]  = 0.5 * f_interp_bc;
    dC[6]  = -0.5 * df_dn_ad * n0_b;
    dC[7]  = 0.5 * df_dn_ad * n0_b;
    dC[14]  = -0.5 * df_dn_ad * n0_c;
    dC[15]  = 0.5 * df_dn_ad * n0_c;
    dC[16]  = -0.5 * f_interp_bc;
    dC[17]  = 0.5 * f_interp_bc;
    d2C[6] = -0.5 * d2f_dn2_ad * n0_b;
    d2C[7] = 0.5 * d2f_dn2_ad * n0_b;
    d2C[14] = -0.5 * d2f_dn2_ad * n0_c;
    d2C[15] = 0.5 * d2f_dn2_ad * n0_c;
}

inline void derivs_PPS1_n_g1(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = n0_c - n0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);

    dC[0]  = 0.25 * n0_a;
    dC[1]  = -0.25 * n0_a;
    dC[2]  = 0.25 * n0_d;
    dC[3]  = -0.25 * n0_d;
    dC[4]  = -0.5 * df_dn_bc * n0_a;
    dC[5]  = 0.5 * df_dn_bc * n0_a;
    dC[6]  = -0.5 * f_interp_ad;
    dC[7]  = 0.5 * f_interp_ad;
    dC[14]  = 0.5 * f_interp_ad;
    dC[15]  = -0.5 * f_interp_ad;
    dC[16]  = 0.5 * df_dn_bc * n0_d;
    dC[17]  = -0.5 * df_dn_bc * n0_d;
    d2C[4] = -0.5 * d2f_dn2_bc * n0_a;
    d2C[5] = 0.5 * d2f_dn2_bc * n0_a;
    d2C[16] = 0.5 * d2f_dn2_bc * n0_d;
    d2C[17] = -0.5 * d2f_dn2_bc * n0_d;
}

[[maybe_unused]] inline void derivs_PPS1_n_mixed_g0_g1(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double dx_dn_ad       = n0_d - n0_a;
    const double df_dn_ad       = df_interp_ad * dx_dn_ad;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double dx_dn_bc       = n0_c - n0_b;
    const double df_dn_bc       = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = 0.25;
    d2C_mixed[1] = -0.25;
    d2C_mixed[2] = -0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[4] = -0.5 * df_dn_bc;
    d2C_mixed[5] = 0.5 * df_dn_bc;
    d2C_mixed[6] = -0.5 * df_dn_ad;
    d2C_mixed[7] = 0.5 * df_dn_ad;
    d2C_mixed[14] = 0.5 * df_dn_ad;
    d2C_mixed[15] = -0.5 * df_dn_ad;
    d2C_mixed[16] = -0.5 * df_dn_bc;
    d2C_mixed[17] = 0.5 * df_dn_bc;
}

inline void weights_OSS1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;
    const double f_interp_bc = ::psi::reks::f_interp(m0_b * m0_c);

    C_L[6] = 1.0 * m0_b;
    C_L[7] = -0.5 * m0_b;
    C_L[8] = 0.5 * f_interp_bc;
    C_L[9] = -0.5 * f_interp_bc;
    C_L[11] = -0.5 * f_interp_bc;
    C_L[13] = 0.5 * f_interp_bc;
    C_L[14] = 1.0 * m0_c;
    C_L[15] = -0.5 * m0_c;
}

inline void derivs_OSS1_m_g1(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;

    const double fon_prod_bc    = m0_b * m0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = m0_c - m0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    dC[6]  = 1.0;
    dC[7]  = -0.5;
    dC[8]  = 0.5 * df_dn_bc;
    dC[9]  = -0.5 * df_dn_bc;
    dC[11]  = -0.5 * df_dn_bc;
    dC[13]  = 0.5 * df_dn_bc;
    dC[14]  = -1.0;
    dC[15]  = 0.5;
    d2C[8] = 0.5 * d2f_dn2_bc;
    d2C[9] = -0.5 * d2f_dn2_bc;
    d2C[11] = -0.5 * d2f_dn2_bc;
    d2C[13] = 0.5 * d2f_dn2_bc;
}

inline void weights_OSS2(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(m0_a * m0_d);

    C_L[4] = 1.0 * m0_a;
    C_L[5] = -0.5 * m0_a;
    C_L[9] = -0.5 * f_interp_ad;
    C_L[10] = 0.5 * f_interp_ad;
    C_L[11] = -0.5 * f_interp_ad;
    C_L[12] = 0.5 * f_interp_ad;
    C_L[16] = -0.5 * m0_d;
    C_L[17] = 1.0 * m0_d;
}

inline void derivs_OSS2_m_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;

    const double fon_prod_ad    = m0_a * m0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = m0_d - m0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    dC[4]  = 1.0;
    dC[5]  = -0.5;
    dC[9]  = -0.5 * df_dn_ad;
    dC[10]  = 0.5 * df_dn_ad;
    dC[11]  = -0.5 * df_dn_ad;
    dC[12]  = 0.5 * df_dn_ad;
    dC[16]  = 0.5;
    dC[17]  = -1.0;
    d2C[9] = -0.5 * d2f_dn2_ad;
    d2C[10] = 0.5 * d2f_dn2_ad;
    d2C[11] = -0.5 * d2f_dn2_ad;
    d2C[12] = 0.5 * d2f_dn2_ad;
}

inline void weights_PPS2(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;
    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);
    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    C_L[0] = 0.25 * n1_a * n1_b;
    C_L[3] = 0.25 * n1_c * n1_d;
    C_L[18] = 0.25 * n1_a * n1_d;
    C_L[19] = 0.25 * n1_b * n1_c;
    C_L[20] = -0.5 * f_interp_bd * n1_a;
    C_L[21] = 0.5 * f_interp_bd * n1_a;
    C_L[24] = -0.5 * f_interp_ac * n1_b;
    C_L[25] = 0.5 * f_interp_ac * n1_b;
    C_L[31] = 0.5 * f_interp_ac * n1_d;
    C_L[32] = -0.5 * f_interp_ac * n1_d;
    C_L[35] = -0.5 * f_interp_bd * n1_c;
    C_L[36] = 0.5 * f_interp_bd * n1_c;
}

inline void derivs_PPS2_n_g2(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = n1_c - n1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    dC[0]  = 0.25 * n1_b;
    dC[3]  = -0.25 * n1_d;
    dC[18]  = 0.25 * n1_d;
    dC[19]  = -0.25 * n1_b;
    dC[20]  = -0.5 * f_interp_bd;
    dC[21]  = 0.5 * f_interp_bd;
    dC[24]  = -0.5 * df_dn_ac * n1_b;
    dC[25]  = 0.5 * df_dn_ac * n1_b;
    dC[31]  = 0.5 * df_dn_ac * n1_d;
    dC[32]  = -0.5 * df_dn_ac * n1_d;
    dC[35]  = 0.5 * f_interp_bd;
    dC[36]  = -0.5 * f_interp_bd;
    d2C[24] = -0.5 * d2f_dn2_ac * n1_b;
    d2C[25] = 0.5 * d2f_dn2_ac * n1_b;
    d2C[31] = 0.5 * d2f_dn2_ac * n1_d;
    d2C[32] = -0.5 * d2f_dn2_ac * n1_d;
}

inline void derivs_PPS2_n_g3(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = n1_d - n1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);

    dC[0]  = 0.25 * n1_a;
    dC[3]  = -0.25 * n1_c;
    dC[18]  = -0.25 * n1_a;
    dC[19]  = 0.25 * n1_c;
    dC[20]  = -0.5 * df_dn_bd * n1_a;
    dC[21]  = 0.5 * df_dn_bd * n1_a;
    dC[24]  = -0.5 * f_interp_ac;
    dC[25]  = 0.5 * f_interp_ac;
    dC[31]  = -0.5 * f_interp_ac;
    dC[32]  = 0.5 * f_interp_ac;
    dC[35]  = -0.5 * df_dn_bd * n1_c;
    dC[36]  = 0.5 * df_dn_bd * n1_c;
    d2C[20] = -0.5 * d2f_dn2_bd * n1_a;
    d2C[21] = 0.5 * d2f_dn2_bd * n1_a;
    d2C[35] = -0.5 * d2f_dn2_bd * n1_c;
    d2C[36] = 0.5 * d2f_dn2_bd * n1_c;
}

[[maybe_unused]] inline void derivs_PPS2_n_mixed_g2_g3(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double dx_dn_ac       = n1_c - n1_a;
    const double df_dn_ac       = df_interp_ac * dx_dn_ac;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double dx_dn_bd       = n1_d - n1_b;
    const double df_dn_bd       = df_interp_bd * dx_dn_bd;

    d2C_mixed[0] = 0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[18] = -0.25;
    d2C_mixed[19] = -0.25;
    d2C_mixed[20] = -0.5 * df_dn_bd;
    d2C_mixed[21] = 0.5 * df_dn_bd;
    d2C_mixed[24] = -0.5 * df_dn_ac;
    d2C_mixed[25] = 0.5 * df_dn_ac;
    d2C_mixed[31] = -0.5 * df_dn_ac;
    d2C_mixed[32] = 0.5 * df_dn_ac;
    d2C_mixed[35] = 0.5 * df_dn_bd;
    d2C_mixed[36] = -0.5 * df_dn_bd;
}

inline void weights_OSS3(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;
    const double f_interp_bd = ::psi::reks::f_interp(m1_b * m1_d);

    C_L[9] = -0.5 * f_interp_bd;
    C_L[10] = 0.5 * f_interp_bd;
    C_L[13] = 0.5 * f_interp_bd;
    C_L[24] = 1.0 * m1_b;
    C_L[25] = -0.5 * m1_b;
    C_L[29] = -0.5 * f_interp_bd;
    C_L[31] = -0.5 * m1_d;
    C_L[32] = 1.0 * m1_d;
}

inline void derivs_OSS3_m_g3(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;

    const double fon_prod_bd    = m1_b * m1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = m1_d - m1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    dC[9]  = -0.5 * df_dn_bd;
    dC[10]  = 0.5 * df_dn_bd;
    dC[13]  = 0.5 * df_dn_bd;
    dC[24]  = 1.0;
    dC[25]  = -0.5;
    dC[29]  = -0.5 * df_dn_bd;
    dC[31]  = 0.5;
    dC[32]  = -1.0;
    d2C[9] = -0.5 * d2f_dn2_bd;
    d2C[10] = 0.5 * d2f_dn2_bd;
    d2C[13] = 0.5 * d2f_dn2_bd;
    d2C[29] = -0.5 * d2f_dn2_bd;
}

inline void weights_OSS4(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;
    const double f_interp_ac = ::psi::reks::f_interp(m1_a * m1_c);

    C_L[8] = 0.5 * f_interp_ac;
    C_L[9] = -0.5 * f_interp_ac;
    C_L[12] = 0.5 * f_interp_ac;
    C_L[20] = 1.0 * m1_a;
    C_L[21] = -0.5 * m1_a;
    C_L[29] = -0.5 * f_interp_ac;
    C_L[35] = 1.0 * m1_c;
    C_L[36] = -0.5 * m1_c;
}

inline void derivs_OSS4_m_g2(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;

    const double fon_prod_ac    = m1_a * m1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = m1_c - m1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    dC[8]  = 0.5 * df_dn_ac;
    dC[9]  = -0.5 * df_dn_ac;
    dC[12]  = 0.5 * df_dn_ac;
    dC[20]  = 1.0;
    dC[21]  = -0.5;
    dC[29]  = -0.5 * df_dn_ac;
    dC[35]  = -1.0;
    dC[36]  = 0.5;
    d2C[8] = 0.5 * d2f_dn2_ac;
    d2C[9] = -0.5 * d2f_dn2_ac;
    d2C[12] = 0.5 * d2f_dn2_ac;
    d2C[29] = -0.5 * d2f_dn2_ac;
}

inline void weights_DES1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);
    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    C_L[0] = 0.25 * n0_b * n0_d;
    C_L[1] = 0.25 * n0_c * n0_d;
    C_L[2] = 0.25 * n0_a * n0_b;
    C_L[3] = 0.25 * n0_a * n0_c;
    C_L[4] = -0.5 * f_interp_bc * n0_d;
    C_L[5] = 0.5 * f_interp_bc * n0_d;
    C_L[6] = 0.5 * f_interp_ad * n0_b;
    C_L[7] = -0.5 * f_interp_ad * n0_b;
    C_L[14] = 0.5 * f_interp_ad * n0_c;
    C_L[15] = -0.5 * f_interp_ad * n0_c;
    C_L[16] = 0.5 * f_interp_bc * n0_a;
    C_L[17] = -0.5 * f_interp_bc * n0_a;
}

inline void derivs_DES1_n_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = n0_d - n0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    dC[0]  = -0.25 * n0_b;
    dC[1]  = -0.25 * n0_c;
    dC[2]  = 0.25 * n0_b;
    dC[3]  = 0.25 * n0_c;
    dC[4]  = 0.5 * f_interp_bc;
    dC[5]  = -0.5 * f_interp_bc;
    dC[6]  = 0.5 * df_dn_ad * n0_b;
    dC[7]  = -0.5 * df_dn_ad * n0_b;
    dC[14]  = 0.5 * df_dn_ad * n0_c;
    dC[15]  = -0.5 * df_dn_ad * n0_c;
    dC[16]  = 0.5 * f_interp_bc;
    dC[17]  = -0.5 * f_interp_bc;
    d2C[6] = 0.5 * d2f_dn2_ad * n0_b;
    d2C[7] = -0.5 * d2f_dn2_ad * n0_b;
    d2C[14] = 0.5 * d2f_dn2_ad * n0_c;
    d2C[15] = -0.5 * d2f_dn2_ad * n0_c;
}

inline void derivs_DES1_n_g1(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = n0_c - n0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);

    dC[0]  = 0.25 * n0_d;
    dC[1]  = -0.25 * n0_d;
    dC[2]  = 0.25 * n0_a;
    dC[3]  = -0.25 * n0_a;
    dC[4]  = -0.5 * df_dn_bc * n0_d;
    dC[5]  = 0.5 * df_dn_bc * n0_d;
    dC[6]  = 0.5 * f_interp_ad;
    dC[7]  = -0.5 * f_interp_ad;
    dC[14]  = -0.5 * f_interp_ad;
    dC[15]  = 0.5 * f_interp_ad;
    dC[16]  = 0.5 * df_dn_bc * n0_a;
    dC[17]  = -0.5 * df_dn_bc * n0_a;
    d2C[4] = -0.5 * d2f_dn2_bc * n0_d;
    d2C[5] = 0.5 * d2f_dn2_bc * n0_d;
    d2C[16] = 0.5 * d2f_dn2_bc * n0_a;
    d2C[17] = -0.5 * d2f_dn2_bc * n0_a;
}

[[maybe_unused]] inline void derivs_DES1_n_mixed_g0_g1(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double dx_dn_ad       = n0_d - n0_a;
    const double df_dn_ad       = df_interp_ad * dx_dn_ad;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double dx_dn_bc       = n0_c - n0_b;
    const double df_dn_bc       = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = -0.25;
    d2C_mixed[1] = 0.25;
    d2C_mixed[2] = 0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[4] = 0.5 * df_dn_bc;
    d2C_mixed[5] = -0.5 * df_dn_bc;
    d2C_mixed[6] = 0.5 * df_dn_ad;
    d2C_mixed[7] = -0.5 * df_dn_ad;
    d2C_mixed[14] = -0.5 * df_dn_ad;
    d2C_mixed[15] = 0.5 * df_dn_ad;
    d2C_mixed[16] = 0.5 * df_dn_bc;
    d2C_mixed[17] = -0.5 * df_dn_bc;
}

inline void weights_DES2(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);
    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    C_L[0] = 0.25 * n0_a * n0_c;
    C_L[1] = 0.25 * n0_a * n0_b;
    C_L[2] = 0.25 * n0_c * n0_d;
    C_L[3] = 0.25 * n0_b * n0_d;
    C_L[4] = 0.5 * f_interp_bc * n0_a;
    C_L[5] = -0.5 * f_interp_bc * n0_a;
    C_L[6] = -0.5 * f_interp_ad * n0_c;
    C_L[7] = 0.5 * f_interp_ad * n0_c;
    C_L[14] = -0.5 * f_interp_ad * n0_b;
    C_L[15] = 0.5 * f_interp_ad * n0_b;
    C_L[16] = -0.5 * f_interp_bc * n0_d;
    C_L[17] = 0.5 * f_interp_bc * n0_d;
}

inline void derivs_DES2_n_g0(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = n0_d - n0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    dC[0]  = 0.25 * n0_c;
    dC[1]  = 0.25 * n0_b;
    dC[2]  = -0.25 * n0_c;
    dC[3]  = -0.25 * n0_b;
    dC[4]  = 0.5 * f_interp_bc;
    dC[5]  = -0.5 * f_interp_bc;
    dC[6]  = -0.5 * df_dn_ad * n0_c;
    dC[7]  = 0.5 * df_dn_ad * n0_c;
    dC[14]  = -0.5 * df_dn_ad * n0_b;
    dC[15]  = 0.5 * df_dn_ad * n0_b;
    dC[16]  = 0.5 * f_interp_bc;
    dC[17]  = -0.5 * f_interp_bc;
    d2C[6] = -0.5 * d2f_dn2_ad * n0_c;
    d2C[7] = 0.5 * d2f_dn2_ad * n0_c;
    d2C[14] = -0.5 * d2f_dn2_ad * n0_b;
    d2C[15] = 0.5 * d2f_dn2_ad * n0_b;
}

inline void derivs_DES2_n_g1(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = n0_c - n0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);

    dC[0]  = -0.25 * n0_a;
    dC[1]  = 0.25 * n0_a;
    dC[2]  = -0.25 * n0_d;
    dC[3]  = 0.25 * n0_d;
    dC[4]  = 0.5 * df_dn_bc * n0_a;
    dC[5]  = -0.5 * df_dn_bc * n0_a;
    dC[6]  = 0.5 * f_interp_ad;
    dC[7]  = -0.5 * f_interp_ad;
    dC[14]  = -0.5 * f_interp_ad;
    dC[15]  = 0.5 * f_interp_ad;
    dC[16]  = -0.5 * df_dn_bc * n0_d;
    dC[17]  = 0.5 * df_dn_bc * n0_d;
    d2C[4] = 0.5 * d2f_dn2_bc * n0_a;
    d2C[5] = -0.5 * d2f_dn2_bc * n0_a;
    d2C[16] = -0.5 * d2f_dn2_bc * n0_d;
    d2C[17] = 0.5 * d2f_dn2_bc * n0_d;
}

[[maybe_unused]] inline void derivs_DES2_n_mixed_g0_g1(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double dx_dn_ad       = n0_d - n0_a;
    const double df_dn_ad       = df_interp_ad * dx_dn_ad;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double dx_dn_bc       = n0_c - n0_b;
    const double df_dn_bc       = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = -0.25;
    d2C_mixed[1] = 0.25;
    d2C_mixed[2] = 0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[4] = 0.5 * df_dn_bc;
    d2C_mixed[5] = -0.5 * df_dn_bc;
    d2C_mixed[6] = 0.5 * df_dn_ad;
    d2C_mixed[7] = -0.5 * df_dn_ad;
    d2C_mixed[14] = -0.5 * df_dn_ad;
    d2C_mixed[15] = 0.5 * df_dn_ad;
    d2C_mixed[16] = 0.5 * df_dn_bc;
    d2C_mixed[17] = -0.5 * df_dn_bc;
}

inline void weights_DES3(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;
    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);
    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    C_L[0] = 0.25 * n1_b * n1_c;
    C_L[3] = 0.25 * n1_a * n1_d;
    C_L[18] = 0.25 * n1_c * n1_d;
    C_L[19] = 0.25 * n1_a * n1_b;
    C_L[20] = -0.5 * f_interp_bd * n1_c;
    C_L[21] = 0.5 * f_interp_bd * n1_c;
    C_L[24] = 0.5 * f_interp_ac * n1_b;
    C_L[25] = -0.5 * f_interp_ac * n1_b;
    C_L[31] = -0.5 * f_interp_ac * n1_d;
    C_L[32] = 0.5 * f_interp_ac * n1_d;
    C_L[35] = -0.5 * f_interp_bd * n1_a;
    C_L[36] = 0.5 * f_interp_bd * n1_a;
}

inline void derivs_DES3_n_g2(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = n1_c - n1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    dC[0]  = -0.25 * n1_b;
    dC[3]  = 0.25 * n1_d;
    dC[18]  = -0.25 * n1_d;
    dC[19]  = 0.25 * n1_b;
    dC[20]  = 0.5 * f_interp_bd;
    dC[21]  = -0.5 * f_interp_bd;
    dC[24]  = 0.5 * df_dn_ac * n1_b;
    dC[25]  = -0.5 * df_dn_ac * n1_b;
    dC[31]  = -0.5 * df_dn_ac * n1_d;
    dC[32]  = 0.5 * df_dn_ac * n1_d;
    dC[35]  = -0.5 * f_interp_bd;
    dC[36]  = 0.5 * f_interp_bd;
    d2C[24] = 0.5 * d2f_dn2_ac * n1_b;
    d2C[25] = -0.5 * d2f_dn2_ac * n1_b;
    d2C[31] = -0.5 * d2f_dn2_ac * n1_d;
    d2C[32] = 0.5 * d2f_dn2_ac * n1_d;
}

inline void derivs_DES3_n_g3(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = n1_d - n1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);

    dC[0]  = 0.25 * n1_c;
    dC[3]  = -0.25 * n1_a;
    dC[18]  = -0.25 * n1_c;
    dC[19]  = 0.25 * n1_a;
    dC[20]  = -0.5 * df_dn_bd * n1_c;
    dC[21]  = 0.5 * df_dn_bd * n1_c;
    dC[24]  = 0.5 * f_interp_ac;
    dC[25]  = -0.5 * f_interp_ac;
    dC[31]  = 0.5 * f_interp_ac;
    dC[32]  = -0.5 * f_interp_ac;
    dC[35]  = -0.5 * df_dn_bd * n1_a;
    dC[36]  = 0.5 * df_dn_bd * n1_a;
    d2C[20] = -0.5 * d2f_dn2_bd * n1_c;
    d2C[21] = 0.5 * d2f_dn2_bd * n1_c;
    d2C[35] = -0.5 * d2f_dn2_bd * n1_a;
    d2C[36] = 0.5 * d2f_dn2_bd * n1_a;
}

[[maybe_unused]] inline void derivs_DES3_n_mixed_g2_g3(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double dx_dn_ac       = n1_c - n1_a;
    const double df_dn_ac       = df_interp_ac * dx_dn_ac;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double dx_dn_bd       = n1_d - n1_b;
    const double df_dn_bd       = df_interp_bd * dx_dn_bd;

    d2C_mixed[0] = -0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[18] = 0.25;
    d2C_mixed[19] = 0.25;
    d2C_mixed[20] = 0.5 * df_dn_bd;
    d2C_mixed[21] = -0.5 * df_dn_bd;
    d2C_mixed[24] = 0.5 * df_dn_ac;
    d2C_mixed[25] = -0.5 * df_dn_ac;
    d2C_mixed[31] = 0.5 * df_dn_ac;
    d2C_mixed[32] = -0.5 * df_dn_ac;
    d2C_mixed[35] = -0.5 * df_dn_bd;
    d2C_mixed[36] = 0.5 * df_dn_bd;
}

inline void weights_DES4(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;
    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);
    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    C_L[0] = 0.25 * n1_a * n1_d;
    C_L[3] = 0.25 * n1_b * n1_c;
    C_L[18] = 0.25 * n1_a * n1_b;
    C_L[19] = 0.25 * n1_c * n1_d;
    C_L[20] = 0.5 * f_interp_bd * n1_a;
    C_L[21] = -0.5 * f_interp_bd * n1_a;
    C_L[24] = -0.5 * f_interp_ac * n1_d;
    C_L[25] = 0.5 * f_interp_ac * n1_d;
    C_L[31] = 0.5 * f_interp_ac * n1_b;
    C_L[32] = -0.5 * f_interp_ac * n1_b;
    C_L[35] = 0.5 * f_interp_bd * n1_c;
    C_L[36] = -0.5 * f_interp_bd * n1_c;
}

inline void derivs_DES4_n_g2(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = n1_c - n1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    dC[0]  = 0.25 * n1_d;
    dC[3]  = -0.25 * n1_b;
    dC[18]  = 0.25 * n1_b;
    dC[19]  = -0.25 * n1_d;
    dC[20]  = 0.5 * f_interp_bd;
    dC[21]  = -0.5 * f_interp_bd;
    dC[24]  = -0.5 * df_dn_ac * n1_d;
    dC[25]  = 0.5 * df_dn_ac * n1_d;
    dC[31]  = 0.5 * df_dn_ac * n1_b;
    dC[32]  = -0.5 * df_dn_ac * n1_b;
    dC[35]  = -0.5 * f_interp_bd;
    dC[36]  = 0.5 * f_interp_bd;
    d2C[24] = -0.5 * d2f_dn2_ac * n1_d;
    d2C[25] = 0.5 * d2f_dn2_ac * n1_d;
    d2C[31] = 0.5 * d2f_dn2_ac * n1_b;
    d2C[32] = -0.5 * d2f_dn2_ac * n1_b;
}

inline void derivs_DES4_n_g3(const FONSnapshot& fons,
                                            std::vector<double>& dC,
                                            std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = n1_d - n1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);

    dC[0]  = -0.25 * n1_a;
    dC[3]  = 0.25 * n1_c;
    dC[18]  = 0.25 * n1_a;
    dC[19]  = -0.25 * n1_c;
    dC[20]  = 0.5 * df_dn_bd * n1_a;
    dC[21]  = -0.5 * df_dn_bd * n1_a;
    dC[24]  = 0.5 * f_interp_ac;
    dC[25]  = -0.5 * f_interp_ac;
    dC[31]  = 0.5 * f_interp_ac;
    dC[32]  = -0.5 * f_interp_ac;
    dC[35]  = 0.5 * df_dn_bd * n1_c;
    dC[36]  = -0.5 * df_dn_bd * n1_c;
    d2C[20] = 0.5 * d2f_dn2_bd * n1_a;
    d2C[21] = -0.5 * d2f_dn2_bd * n1_a;
    d2C[35] = 0.5 * d2f_dn2_bd * n1_c;
    d2C[36] = -0.5 * d2f_dn2_bd * n1_c;
}

[[maybe_unused]] inline void derivs_DES4_n_mixed_g2_g3(const FONSnapshot& fons,
                                                      std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double dx_dn_ac       = n1_c - n1_a;
    const double df_dn_ac       = df_interp_ac * dx_dn_ac;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double dx_dn_bd       = n1_d - n1_b;
    const double df_dn_bd       = df_interp_bd * dx_dn_bd;

    d2C_mixed[0] = -0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[18] = 0.25;
    d2C_mixed[19] = 0.25;
    d2C_mixed[20] = 0.5 * df_dn_bd;
    d2C_mixed[21] = -0.5 * df_dn_bd;
    d2C_mixed[24] = 0.5 * df_dn_ac;
    d2C_mixed[25] = -0.5 * df_dn_ac;
    d2C_mixed[31] = 0.5 * df_dn_ac;
    d2C_mixed[32] = -0.5 * df_dn_ac;
    d2C_mixed[35] = -0.5 * df_dn_bd;
    d2C_mixed[36] = 0.5 * df_dn_bd;
}

inline void weights_OSS_DES1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(m0_a * m0_d);

    C_L[4] = 1.0 * m0_d;
    C_L[5] = -0.5 * m0_d;
    C_L[9] = 0.5 * f_interp_ad;
    C_L[10] = -0.5 * f_interp_ad;
    C_L[11] = 0.5 * f_interp_ad;
    C_L[12] = -0.5 * f_interp_ad;
    C_L[16] = -0.5 * m0_a;
    C_L[17] = 1.0 * m0_a;
}

inline void derivs_OSS_DES1_m_g0(const FONSnapshot& fons,
                                                std::vector<double>& dC,
                                                std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;

    const double fon_prod_ad    = m0_a * m0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = m0_d - m0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    dC[4]  = -1.0;
    dC[5]  = 0.5;
    dC[9]  = 0.5 * df_dn_ad;
    dC[10]  = -0.5 * df_dn_ad;
    dC[11]  = 0.5 * df_dn_ad;
    dC[12]  = -0.5 * df_dn_ad;
    dC[16]  = -0.5;
    dC[17]  = 1.0;
    d2C[9] = 0.5 * d2f_dn2_ad;
    d2C[10] = -0.5 * d2f_dn2_ad;
    d2C[11] = 0.5 * d2f_dn2_ad;
    d2C[12] = -0.5 * d2f_dn2_ad;
}

inline void weights_OSS_DES2(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;
    const double f_interp_bc = ::psi::reks::f_interp(m0_b * m0_c);

    C_L[6] = 1.0 * m0_c;
    C_L[7] = -0.5 * m0_c;
    C_L[8] = -0.5 * f_interp_bc;
    C_L[9] = 0.5 * f_interp_bc;
    C_L[11] = 0.5 * f_interp_bc;
    C_L[13] = -0.5 * f_interp_bc;
    C_L[14] = 1.0 * m0_b;
    C_L[15] = -0.5 * m0_b;
}

inline void derivs_OSS_DES2_m_g1(const FONSnapshot& fons,
                                                std::vector<double>& dC,
                                                std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;

    const double fon_prod_bc    = m0_b * m0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = m0_c - m0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    dC[6]  = -1.0;
    dC[7]  = 0.5;
    dC[8]  = -0.5 * df_dn_bc;
    dC[9]  = 0.5 * df_dn_bc;
    dC[11]  = 0.5 * df_dn_bc;
    dC[13]  = -0.5 * df_dn_bc;
    dC[14]  = 1.0;
    dC[15]  = -0.5;
    d2C[8] = -0.5 * d2f_dn2_bc;
    d2C[9] = 0.5 * d2f_dn2_bc;
    d2C[11] = 0.5 * d2f_dn2_bc;
    d2C[13] = -0.5 * d2f_dn2_bc;
}

inline void weights_OSS_DES3(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;
    const double f_interp_ac = ::psi::reks::f_interp(m1_a * m1_c);

    C_L[8] = -0.5 * f_interp_ac;
    C_L[9] = 0.5 * f_interp_ac;
    C_L[12] = -0.5 * f_interp_ac;
    C_L[20] = 1.0 * m1_c;
    C_L[21] = -0.5 * m1_c;
    C_L[29] = 0.5 * f_interp_ac;
    C_L[35] = 1.0 * m1_a;
    C_L[36] = -0.5 * m1_a;
}

inline void derivs_OSS_DES3_m_g2(const FONSnapshot& fons,
                                                std::vector<double>& dC,
                                                std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;

    const double fon_prod_ac    = m1_a * m1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = m1_c - m1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    dC[8]  = -0.5 * df_dn_ac;
    dC[9]  = 0.5 * df_dn_ac;
    dC[12]  = -0.5 * df_dn_ac;
    dC[20]  = -1.0;
    dC[21]  = 0.5;
    dC[29]  = 0.5 * df_dn_ac;
    dC[35]  = 1.0;
    dC[36]  = -0.5;
    d2C[8] = -0.5 * d2f_dn2_ac;
    d2C[9] = 0.5 * d2f_dn2_ac;
    d2C[12] = -0.5 * d2f_dn2_ac;
    d2C[29] = 0.5 * d2f_dn2_ac;
}

inline void weights_OSS_DES4(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;
    const double f_interp_bd = ::psi::reks::f_interp(m1_b * m1_d);

    C_L[9] = 0.5 * f_interp_bd;
    C_L[10] = -0.5 * f_interp_bd;
    C_L[13] = -0.5 * f_interp_bd;
    C_L[24] = 1.0 * m1_d;
    C_L[25] = -0.5 * m1_d;
    C_L[29] = 0.5 * f_interp_bd;
    C_L[31] = -0.5 * m1_b;
    C_L[32] = 1.0 * m1_b;
}

inline void derivs_OSS_DES4_m_g3(const FONSnapshot& fons,
                                                std::vector<double>& dC,
                                                std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;

    const double fon_prod_bd    = m1_b * m1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = m1_d - m1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    dC[9]  = 0.5 * df_dn_bd;
    dC[10]  = -0.5 * df_dn_bd;
    dC[13]  = -0.5 * df_dn_bd;
    dC[24]  = -1.0;
    dC[25]  = 0.5;
    dC[29]  = 0.5 * df_dn_bd;
    dC[31]  = -0.5;
    dC[32]  = 1.0;
    d2C[9] = 0.5 * d2f_dn2_bd;
    d2C[10] = -0.5 * d2f_dn2_bd;
    d2C[13] = -0.5 * d2f_dn2_bd;
    d2C[29] = 0.5 * d2f_dn2_bd;
}

inline void weights_DDES1(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;
    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);
    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    C_L[0] = 0.25 * n0_c * n0_d;
    C_L[1] = 0.25 * n0_b * n0_d;
    C_L[2] = 0.25 * n0_a * n0_c;
    C_L[3] = 0.25 * n0_a * n0_b;
    C_L[4] = 0.5 * f_interp_bc * n0_d;
    C_L[5] = -0.5 * f_interp_bc * n0_d;
    C_L[6] = 0.5 * f_interp_ad * n0_c;
    C_L[7] = -0.5 * f_interp_ad * n0_c;
    C_L[14] = 0.5 * f_interp_ad * n0_b;
    C_L[15] = -0.5 * f_interp_ad * n0_b;
    C_L[16] = -0.5 * f_interp_bc * n0_a;
    C_L[17] = 0.5 * f_interp_bc * n0_a;
}

inline void derivs_DDES1_n_g0(const FONSnapshot& fons,
                                             std::vector<double>& dC,
                                             std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double d2f_interp_ad  = ::psi::reks::d2f_interp(fon_prod_ad);

    const double dx_dn_ad  = n0_d - n0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad  = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad
                              + df_interp_ad * d2x_dn2_ad;

    const double f_interp_bc = ::psi::reks::f_interp(n0_b * n0_c);

    dC[0]  = -0.25 * n0_c;
    dC[1]  = -0.25 * n0_b;
    dC[2]  = 0.25 * n0_c;
    dC[3]  = 0.25 * n0_b;
    dC[4]  = -0.5 * f_interp_bc;
    dC[5]  = 0.5 * f_interp_bc;
    dC[6]  = 0.5 * df_dn_ad * n0_c;
    dC[7]  = -0.5 * df_dn_ad * n0_c;
    dC[14]  = 0.5 * df_dn_ad * n0_b;
    dC[15]  = -0.5 * df_dn_ad * n0_b;
    dC[16]  = -0.5 * f_interp_bc;
    dC[17]  = 0.5 * f_interp_bc;
    d2C[6] = 0.5 * d2f_dn2_ad * n0_c;
    d2C[7] = -0.5 * d2f_dn2_ad * n0_c;
    d2C[14] = 0.5 * d2f_dn2_ad * n0_b;
    d2C[15] = -0.5 * d2f_dn2_ad * n0_b;
}

inline void derivs_DDES1_n_g1(const FONSnapshot& fons,
                                             std::vector<double>& dC,
                                             std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double d2f_interp_bc  = ::psi::reks::d2f_interp(fon_prod_bc);

    const double dx_dn_bc  = n0_c - n0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc  = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc
                              + df_interp_bc * d2x_dn2_bc;

    const double f_interp_ad = ::psi::reks::f_interp(n0_a * n0_d);

    dC[0]  = -0.25 * n0_d;
    dC[1]  = 0.25 * n0_d;
    dC[2]  = -0.25 * n0_a;
    dC[3]  = 0.25 * n0_a;
    dC[4]  = 0.5 * df_dn_bc * n0_d;
    dC[5]  = -0.5 * df_dn_bc * n0_d;
    dC[6]  = -0.5 * f_interp_ad;
    dC[7]  = 0.5 * f_interp_ad;
    dC[14]  = 0.5 * f_interp_ad;
    dC[15]  = -0.5 * f_interp_ad;
    dC[16]  = -0.5 * df_dn_bc * n0_a;
    dC[17]  = 0.5 * df_dn_bc * n0_a;
    d2C[4] = 0.5 * d2f_dn2_bc * n0_d;
    d2C[5] = -0.5 * d2f_dn2_bc * n0_d;
    d2C[16] = -0.5 * d2f_dn2_bc * n0_a;
    d2C[17] = 0.5 * d2f_dn2_bc * n0_a;
}

[[maybe_unused]] inline void derivs_DDES1_n_mixed_g0_g1(const FONSnapshot& fons,
                                                       std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;

    const double fon_prod_ad    = n0_a * n0_d;
    const double df_interp_ad   = ::psi::reks::df_interp(fon_prod_ad);
    const double dx_dn_ad       = n0_d - n0_a;
    const double df_dn_ad       = df_interp_ad * dx_dn_ad;

    const double fon_prod_bc    = n0_b * n0_c;
    const double df_interp_bc   = ::psi::reks::df_interp(fon_prod_bc);
    const double dx_dn_bc       = n0_c - n0_b;
    const double df_dn_bc       = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = 0.25;
    d2C_mixed[1] = -0.25;
    d2C_mixed[2] = -0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[4] = -0.5 * df_dn_bc;
    d2C_mixed[5] = 0.5 * df_dn_bc;
    d2C_mixed[6] = -0.5 * df_dn_ad;
    d2C_mixed[7] = 0.5 * df_dn_ad;
    d2C_mixed[14] = 0.5 * df_dn_ad;
    d2C_mixed[15] = -0.5 * df_dn_ad;
    d2C_mixed[16] = -0.5 * df_dn_bc;
    d2C_mixed[17] = 0.5 * df_dn_bc;
}

inline void weights_DDES2(const FONSnapshot& fons, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;
    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);
    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    C_L[0] = 0.25 * n1_c * n1_d;
    C_L[3] = 0.25 * n1_a * n1_b;
    C_L[18] = 0.25 * n1_b * n1_c;
    C_L[19] = 0.25 * n1_a * n1_d;
    C_L[20] = 0.5 * f_interp_bd * n1_c;
    C_L[21] = -0.5 * f_interp_bd * n1_c;
    C_L[24] = 0.5 * f_interp_ac * n1_d;
    C_L[25] = -0.5 * f_interp_ac * n1_d;
    C_L[31] = -0.5 * f_interp_ac * n1_b;
    C_L[32] = 0.5 * f_interp_ac * n1_b;
    C_L[35] = 0.5 * f_interp_bd * n1_a;
    C_L[36] = -0.5 * f_interp_bd * n1_a;
}

inline void derivs_DDES2_n_g2(const FONSnapshot& fons,
                                             std::vector<double>& dC,
                                             std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double d2f_interp_ac  = ::psi::reks::d2f_interp(fon_prod_ac);

    const double dx_dn_ac  = n1_c - n1_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac  = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac
                              + df_interp_ac * d2x_dn2_ac;

    const double f_interp_bd = ::psi::reks::f_interp(n1_b * n1_d);

    dC[0]  = -0.25 * n1_d;
    dC[3]  = 0.25 * n1_b;
    dC[18]  = -0.25 * n1_b;
    dC[19]  = 0.25 * n1_d;
    dC[20]  = -0.5 * f_interp_bd;
    dC[21]  = 0.5 * f_interp_bd;
    dC[24]  = 0.5 * df_dn_ac * n1_d;
    dC[25]  = -0.5 * df_dn_ac * n1_d;
    dC[31]  = -0.5 * df_dn_ac * n1_b;
    dC[32]  = 0.5 * df_dn_ac * n1_b;
    dC[35]  = 0.5 * f_interp_bd;
    dC[36]  = -0.5 * f_interp_bd;
    d2C[24] = 0.5 * d2f_dn2_ac * n1_d;
    d2C[25] = -0.5 * d2f_dn2_ac * n1_d;
    d2C[31] = -0.5 * d2f_dn2_ac * n1_b;
    d2C[32] = 0.5 * d2f_dn2_ac * n1_b;
}

inline void derivs_DDES2_n_g3(const FONSnapshot& fons,
                                             std::vector<double>& dC,
                                             std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double d2f_interp_bd  = ::psi::reks::d2f_interp(fon_prod_bd);

    const double dx_dn_bd  = n1_d - n1_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd  = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd
                              + df_interp_bd * d2x_dn2_bd;

    const double f_interp_ac = ::psi::reks::f_interp(n1_a * n1_c);

    dC[0]  = -0.25 * n1_c;
    dC[3]  = 0.25 * n1_a;
    dC[18]  = 0.25 * n1_c;
    dC[19]  = -0.25 * n1_a;
    dC[20]  = 0.5 * df_dn_bd * n1_c;
    dC[21]  = -0.5 * df_dn_bd * n1_c;
    dC[24]  = -0.5 * f_interp_ac;
    dC[25]  = 0.5 * f_interp_ac;
    dC[31]  = -0.5 * f_interp_ac;
    dC[32]  = 0.5 * f_interp_ac;
    dC[35]  = 0.5 * df_dn_bd * n1_a;
    dC[36]  = -0.5 * df_dn_bd * n1_a;
    d2C[20] = 0.5 * d2f_dn2_bd * n1_c;
    d2C[21] = -0.5 * d2f_dn2_bd * n1_c;
    d2C[35] = 0.5 * d2f_dn2_bd * n1_a;
    d2C[36] = -0.5 * d2f_dn2_bd * n1_a;
}

[[maybe_unused]] inline void derivs_DDES2_n_mixed_g2_g3(const FONSnapshot& fons,
                                                       std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);

    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;

    const double fon_prod_ac    = n1_a * n1_c;
    const double df_interp_ac   = ::psi::reks::df_interp(fon_prod_ac);
    const double dx_dn_ac       = n1_c - n1_a;
    const double df_dn_ac       = df_interp_ac * dx_dn_ac;

    const double fon_prod_bd    = n1_b * n1_d;
    const double df_interp_bd   = ::psi::reks::df_interp(fon_prod_bd);
    const double dx_dn_bd       = n1_d - n1_b;
    const double df_dn_bd       = df_interp_bd * dx_dn_bd;

    d2C_mixed[0] = 0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[18] = -0.25;
    d2C_mixed[19] = -0.25;
    d2C_mixed[20] = -0.5 * df_dn_bd;
    d2C_mixed[21] = 0.5 * df_dn_bd;
    d2C_mixed[24] = -0.5 * df_dn_ac;
    d2C_mixed[25] = 0.5 * df_dn_ac;
    d2C_mixed[31] = -0.5 * df_dn_ac;
    d2C_mixed[32] = 0.5 * df_dn_ac;
    d2C_mixed[35] = 0.5 * df_dn_bd;
    d2C_mixed[36] = -0.5 * df_dn_bd;
}

inline void weights_DOSS_SPS1_0(const FONSnapshot& /*fons*/, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);
    C_L[8] = -0.5;
    C_L[9] = 1.5;
    C_L[10] = -0.5;
    C_L[11] = 1.5;
    C_L[12] = -0.5;
    C_L[13] = -0.5;
}

inline void weights_DOSS_SPS1_1(const FONSnapshot& /*fons*/, std::vector<double>& C_L) {
    C_L.assign(N_MICROSTATES, 0.0);
    C_L[8] = -0.5;
    C_L[9] = 0.5;
    C_L[10] = -0.5;
    C_L[11] = 0.499999999999999;
    C_L[12] = -0.5;
    C_L[13] = -0.5;
    C_L[29] = 1.999999999999998;
}

// ============================================================================
// StudioFns implementations
// ============================================================================

void compute_C_L(int K, const FONSnapshot& fons, std::vector<double>& C_L) {
    switch (K) {
        case 0: weights_PPS1(fons, C_L); break;
        case 1: weights_OSS1(fons, C_L); break;
        case 2: weights_OSS2(fons, C_L); break;
        case 3: weights_PPS2(fons, C_L); break;
        case 4: weights_OSS3(fons, C_L); break;
        case 5: weights_OSS4(fons, C_L); break;
        case 6: weights_DES1(fons, C_L); break;
        case 7: weights_DES2(fons, C_L); break;
        case 8: weights_DES3(fons, C_L); break;
        case 9: weights_DES4(fons, C_L); break;
        case 10: weights_OSS_DES1(fons, C_L); break;
        case 11: weights_OSS_DES2(fons, C_L); break;
        case 12: weights_OSS_DES3(fons, C_L); break;
        case 13: weights_OSS_DES4(fons, C_L); break;
        case 14: weights_DDES1(fons, C_L); break;
        case 15: weights_DDES2(fons, C_L); break;
        case 16: weights_DOSS_SPS1_0(fons, C_L); break;
        case 17: weights_DOSS_SPS1_1(fons, C_L); break;
        default: C_L.assign(N_MICROSTATES, 0.0); break;
    }
}

void compute_n_weight_derivs(int K, int g,
                              const FONSnapshot& fons,
                              std::vector<double>& dC,
                              std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    if (K == 0 && g == 0) { derivs_PPS1_n_g0(fons, dC, d2C); return; }
    if (K == 0 && g == 1) { derivs_PPS1_n_g1(fons, dC, d2C); return; }
    if (K == 3 && g == 2) { derivs_PPS2_n_g2(fons, dC, d2C); return; }
    if (K == 3 && g == 3) { derivs_PPS2_n_g3(fons, dC, d2C); return; }
    if (K == 6 && g == 0) { derivs_DES1_n_g0(fons, dC, d2C); return; }
    if (K == 6 && g == 1) { derivs_DES1_n_g1(fons, dC, d2C); return; }
    if (K == 7 && g == 0) { derivs_DES2_n_g0(fons, dC, d2C); return; }
    if (K == 7 && g == 1) { derivs_DES2_n_g1(fons, dC, d2C); return; }
    if (K == 8 && g == 2) { derivs_DES3_n_g2(fons, dC, d2C); return; }
    if (K == 8 && g == 3) { derivs_DES3_n_g3(fons, dC, d2C); return; }
    if (K == 9 && g == 2) { derivs_DES4_n_g2(fons, dC, d2C); return; }
    if (K == 9 && g == 3) { derivs_DES4_n_g3(fons, dC, d2C); return; }
    if (K == 14 && g == 0) { derivs_DDES1_n_g0(fons, dC, d2C); return; }
    if (K == 14 && g == 1) { derivs_DDES1_n_g1(fons, dC, d2C); return; }
    if (K == 15 && g == 2) { derivs_DDES2_n_g2(fons, dC, d2C); return; }
    if (K == 15 && g == 3) { derivs_DDES2_n_g3(fons, dC, d2C); return; }
}

void compute_m_weight_derivs(int K, int g,
                              const FONSnapshot& fons,
                              std::vector<double>& dC,
                              std::vector<double>& d2C) {
    dC.assign(N_MICROSTATES, 0.0);
    d2C.assign(N_MICROSTATES, 0.0);

    if (K == 1 && g == 1) { derivs_OSS1_m_g1(fons, dC, d2C); return; }
    if (K == 2 && g == 0) { derivs_OSS2_m_g0(fons, dC, d2C); return; }
    if (K == 4 && g == 3) { derivs_OSS3_m_g3(fons, dC, d2C); return; }
    if (K == 5 && g == 2) { derivs_OSS4_m_g2(fons, dC, d2C); return; }
    if (K == 10 && g == 0) { derivs_OSS_DES1_m_g0(fons, dC, d2C); return; }
    if (K == 11 && g == 1) { derivs_OSS_DES2_m_g1(fons, dC, d2C); return; }
    if (K == 12 && g == 2) { derivs_OSS_DES3_m_g2(fons, dC, d2C); return; }
    if (K == 13 && g == 3) { derivs_OSS_DES4_m_g3(fons, dC, d2C); return; }
}

void compute_n_mixed_weight_derivs(int K, int g_i, int g_j,
                              const FONSnapshot& fons,
                              std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    int a = g_i, b = g_j;
    if (a > b) std::swap(a, b);

    if (K == 0 && a == 0 && b == 1) { derivs_PPS1_n_mixed_g0_g1(fons, d2C_mixed); return; }
    if (K == 3 && a == 2 && b == 3) { derivs_PPS2_n_mixed_g2_g3(fons, d2C_mixed); return; }
    if (K == 6 && a == 0 && b == 1) { derivs_DES1_n_mixed_g0_g1(fons, d2C_mixed); return; }
    if (K == 7 && a == 0 && b == 1) { derivs_DES2_n_mixed_g0_g1(fons, d2C_mixed); return; }
    if (K == 8 && a == 2 && b == 3) { derivs_DES3_n_mixed_g2_g3(fons, d2C_mixed); return; }
    if (K == 9 && a == 2 && b == 3) { derivs_DES4_n_mixed_g2_g3(fons, d2C_mixed); return; }
    if (K == 14 && a == 0 && b == 1) { derivs_DDES1_n_mixed_g0_g1(fons, d2C_mixed); return; }
    if (K == 15 && a == 2 && b == 3) { derivs_DDES2_n_mixed_g2_g3(fons, d2C_mixed); return; }
}

void compute_m_mixed_weight_derivs(int K, int g_i, int g_j,
                              const FONSnapshot& fons,
                              std::vector<double>& d2C_mixed) {
    d2C_mixed.assign(N_MICROSTATES, 0.0);
    if (g_i == g_j) return;
    int a = g_i, b = g_j;
    if (a > b) std::swap(a, b);

    (void)K; (void)a; (void)b; (void)fons;
}

static const PairDeps PAIR_DEPS_0_1 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_0_2 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_0_3 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_0_4 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_0_5 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_0_8 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_0_9 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_0_10 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_0_11 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_0_12 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_0_13 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_0_15 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_0_16 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_0_17 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_2 = { {}, {}, {0, 1}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_3 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_4 = { {}, {}, {1, 3}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_1_5 = { {}, {}, {1, 2}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_1_6 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_1_7 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_1_8 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_9 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_10 = { {}, {}, {0, 1}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_11 = { {6, 7, 8, 9, 11, 13, 14, 15}, {}, {1}, {}, {}, {} };
static const PairDeps PAIR_DEPS_1_12 = { {}, {}, {1, 2}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_1_13 = { {}, {}, {1, 3}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_1_14 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_1_15 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_1_16 = { {}, {}, {1}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_1_17 = { {}, {}, {1}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_3 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_4 = { {}, {}, {0, 3}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_2_5 = { {}, {}, {0, 2}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_2_6 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_2_7 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_2_8 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_9 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_10 = { {4, 5, 9, 10, 11, 12, 16, 17}, {}, {0}, {}, {}, {} };
static const PairDeps PAIR_DEPS_2_11 = { {}, {}, {0, 1}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_12 = { {}, {}, {0, 2}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_2_13 = { {}, {}, {0, 3}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_2_14 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_2_15 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_2_16 = { {}, {}, {0}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_2_17 = { {}, {}, {0}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_3_4 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_3_5 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_3_6 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_3_7 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_3_10 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_3_11 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_3_12 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_3_13 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_3_14 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_3_16 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_3_17 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_5 = { {}, {}, {2, 3}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_6 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_7 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_8 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_4_9 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_4_10 = { {}, {}, {0, 3}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_4_11 = { {}, {}, {1, 3}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_4_12 = { {}, {}, {2, 3}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_13 = { {9, 10, 13, 24, 25, 29, 31, 32}, {}, {3}, {}, {}, {} };
static const PairDeps PAIR_DEPS_4_14 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_15 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_4_16 = { {}, {}, {3}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_4_17 = { {}, {}, {3}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_6 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_7 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_8 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_5_9 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_5_10 = { {}, {}, {0, 2}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_5_11 = { {}, {}, {1, 2}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_5_12 = { {8, 9, 12, 20, 21, 29, 35, 36}, {}, {2}, {}, {}, {} };
static const PairDeps PAIR_DEPS_5_13 = { {}, {}, {2, 3}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_14 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_15 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_5_16 = { {}, {}, {2}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_5_17 = { {}, {}, {2}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_6_8 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_6_9 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_6_10 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_6_11 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_6_12 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_6_13 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_6_15 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_6_16 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_6_17 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_7_8 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_7_9 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_7_10 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_7_11 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_7_12 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_7_13 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_7_15 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_7_16 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_7_17 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_8_10 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_8_11 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_8_12 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_8_13 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_8_14 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_8_16 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_8_17 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_9_10 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_9_11 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_9_12 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_9_13 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_9_14 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_9_16 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_9_17 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_10_11 = { {}, {}, {0, 1}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_10_12 = { {}, {}, {0, 2}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_10_13 = { {}, {}, {0, 3}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_10_14 = { {}, {0, 1}, {0}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_10_15 = { {}, {2, 3}, {0}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_10_16 = { {}, {}, {0}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_10_17 = { {}, {}, {0}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_11_12 = { {}, {}, {1, 2}, {11, 12}, {4}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_11_13 = { {}, {}, {1, 3}, {9, 10}, {5}, {EriPair{1, 2}, EriPair{1, 3}} };
static const PairDeps PAIR_DEPS_11_14 = { {}, {0, 1}, {1}, {}, {0}, {} };
static const PairDeps PAIR_DEPS_11_15 = { {}, {2, 3}, {1}, {7, 8}, {0}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_11_16 = { {}, {}, {1}, {}, {1}, {} };
static const PairDeps PAIR_DEPS_11_17 = { {}, {}, {1}, {13, 14}, {1}, {EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_12_13 = { {}, {}, {2, 3}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_12_14 = { {}, {0, 1}, {2}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_12_15 = { {}, {2, 3}, {2}, {}, {3}, {} };
static const PairDeps PAIR_DEPS_12_16 = { {}, {}, {2}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_12_17 = { {}, {}, {2}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_13_14 = { {}, {0, 1}, {3}, {0, 1}, {2}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_13_15 = { {}, {2, 3}, {3}, {}, {2}, {} };
static const PairDeps PAIR_DEPS_13_16 = { {}, {}, {3}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_13_17 = { {}, {}, {3}, {2, 3}, {3}, {EriPair{1, 2}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_14_15 = { {0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36}, {0, 1, 2, 3}, {}, {}, {}, {} };
static const PairDeps PAIR_DEPS_14_16 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_14_17 = { {}, {0, 1}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_15_16 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_15_17 = { {}, {2, 3}, {}, {4, 5, 6}, {}, {EriPair{1, 2}, EriPair{1, 3}, EriPair{2, 3}} };
static const PairDeps PAIR_DEPS_16_17 = { {9, 11}, {}, {}, {}, {}, {} };

const PairDeps* pair_deps_lookup(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    if (a == 0 && b == 1) return &PAIR_DEPS_0_1;
    if (a == 0 && b == 2) return &PAIR_DEPS_0_2;
    if (a == 0 && b == 3) return &PAIR_DEPS_0_3;
    if (a == 0 && b == 4) return &PAIR_DEPS_0_4;
    if (a == 0 && b == 5) return &PAIR_DEPS_0_5;
    if (a == 0 && b == 8) return &PAIR_DEPS_0_8;
    if (a == 0 && b == 9) return &PAIR_DEPS_0_9;
    if (a == 0 && b == 10) return &PAIR_DEPS_0_10;
    if (a == 0 && b == 11) return &PAIR_DEPS_0_11;
    if (a == 0 && b == 12) return &PAIR_DEPS_0_12;
    if (a == 0 && b == 13) return &PAIR_DEPS_0_13;
    if (a == 0 && b == 15) return &PAIR_DEPS_0_15;
    if (a == 0 && b == 16) return &PAIR_DEPS_0_16;
    if (a == 0 && b == 17) return &PAIR_DEPS_0_17;
    if (a == 1 && b == 2) return &PAIR_DEPS_1_2;
    if (a == 1 && b == 3) return &PAIR_DEPS_1_3;
    if (a == 1 && b == 4) return &PAIR_DEPS_1_4;
    if (a == 1 && b == 5) return &PAIR_DEPS_1_5;
    if (a == 1 && b == 6) return &PAIR_DEPS_1_6;
    if (a == 1 && b == 7) return &PAIR_DEPS_1_7;
    if (a == 1 && b == 8) return &PAIR_DEPS_1_8;
    if (a == 1 && b == 9) return &PAIR_DEPS_1_9;
    if (a == 1 && b == 10) return &PAIR_DEPS_1_10;
    if (a == 1 && b == 11) return &PAIR_DEPS_1_11;
    if (a == 1 && b == 12) return &PAIR_DEPS_1_12;
    if (a == 1 && b == 13) return &PAIR_DEPS_1_13;
    if (a == 1 && b == 14) return &PAIR_DEPS_1_14;
    if (a == 1 && b == 15) return &PAIR_DEPS_1_15;
    if (a == 1 && b == 16) return &PAIR_DEPS_1_16;
    if (a == 1 && b == 17) return &PAIR_DEPS_1_17;
    if (a == 2 && b == 3) return &PAIR_DEPS_2_3;
    if (a == 2 && b == 4) return &PAIR_DEPS_2_4;
    if (a == 2 && b == 5) return &PAIR_DEPS_2_5;
    if (a == 2 && b == 6) return &PAIR_DEPS_2_6;
    if (a == 2 && b == 7) return &PAIR_DEPS_2_7;
    if (a == 2 && b == 8) return &PAIR_DEPS_2_8;
    if (a == 2 && b == 9) return &PAIR_DEPS_2_9;
    if (a == 2 && b == 10) return &PAIR_DEPS_2_10;
    if (a == 2 && b == 11) return &PAIR_DEPS_2_11;
    if (a == 2 && b == 12) return &PAIR_DEPS_2_12;
    if (a == 2 && b == 13) return &PAIR_DEPS_2_13;
    if (a == 2 && b == 14) return &PAIR_DEPS_2_14;
    if (a == 2 && b == 15) return &PAIR_DEPS_2_15;
    if (a == 2 && b == 16) return &PAIR_DEPS_2_16;
    if (a == 2 && b == 17) return &PAIR_DEPS_2_17;
    if (a == 3 && b == 4) return &PAIR_DEPS_3_4;
    if (a == 3 && b == 5) return &PAIR_DEPS_3_5;
    if (a == 3 && b == 6) return &PAIR_DEPS_3_6;
    if (a == 3 && b == 7) return &PAIR_DEPS_3_7;
    if (a == 3 && b == 10) return &PAIR_DEPS_3_10;
    if (a == 3 && b == 11) return &PAIR_DEPS_3_11;
    if (a == 3 && b == 12) return &PAIR_DEPS_3_12;
    if (a == 3 && b == 13) return &PAIR_DEPS_3_13;
    if (a == 3 && b == 14) return &PAIR_DEPS_3_14;
    if (a == 3 && b == 16) return &PAIR_DEPS_3_16;
    if (a == 3 && b == 17) return &PAIR_DEPS_3_17;
    if (a == 4 && b == 5) return &PAIR_DEPS_4_5;
    if (a == 4 && b == 6) return &PAIR_DEPS_4_6;
    if (a == 4 && b == 7) return &PAIR_DEPS_4_7;
    if (a == 4 && b == 8) return &PAIR_DEPS_4_8;
    if (a == 4 && b == 9) return &PAIR_DEPS_4_9;
    if (a == 4 && b == 10) return &PAIR_DEPS_4_10;
    if (a == 4 && b == 11) return &PAIR_DEPS_4_11;
    if (a == 4 && b == 12) return &PAIR_DEPS_4_12;
    if (a == 4 && b == 13) return &PAIR_DEPS_4_13;
    if (a == 4 && b == 14) return &PAIR_DEPS_4_14;
    if (a == 4 && b == 15) return &PAIR_DEPS_4_15;
    if (a == 4 && b == 16) return &PAIR_DEPS_4_16;
    if (a == 4 && b == 17) return &PAIR_DEPS_4_17;
    if (a == 5 && b == 6) return &PAIR_DEPS_5_6;
    if (a == 5 && b == 7) return &PAIR_DEPS_5_7;
    if (a == 5 && b == 8) return &PAIR_DEPS_5_8;
    if (a == 5 && b == 9) return &PAIR_DEPS_5_9;
    if (a == 5 && b == 10) return &PAIR_DEPS_5_10;
    if (a == 5 && b == 11) return &PAIR_DEPS_5_11;
    if (a == 5 && b == 12) return &PAIR_DEPS_5_12;
    if (a == 5 && b == 13) return &PAIR_DEPS_5_13;
    if (a == 5 && b == 14) return &PAIR_DEPS_5_14;
    if (a == 5 && b == 15) return &PAIR_DEPS_5_15;
    if (a == 5 && b == 16) return &PAIR_DEPS_5_16;
    if (a == 5 && b == 17) return &PAIR_DEPS_5_17;
    if (a == 6 && b == 8) return &PAIR_DEPS_6_8;
    if (a == 6 && b == 9) return &PAIR_DEPS_6_9;
    if (a == 6 && b == 10) return &PAIR_DEPS_6_10;
    if (a == 6 && b == 11) return &PAIR_DEPS_6_11;
    if (a == 6 && b == 12) return &PAIR_DEPS_6_12;
    if (a == 6 && b == 13) return &PAIR_DEPS_6_13;
    if (a == 6 && b == 15) return &PAIR_DEPS_6_15;
    if (a == 6 && b == 16) return &PAIR_DEPS_6_16;
    if (a == 6 && b == 17) return &PAIR_DEPS_6_17;
    if (a == 7 && b == 8) return &PAIR_DEPS_7_8;
    if (a == 7 && b == 9) return &PAIR_DEPS_7_9;
    if (a == 7 && b == 10) return &PAIR_DEPS_7_10;
    if (a == 7 && b == 11) return &PAIR_DEPS_7_11;
    if (a == 7 && b == 12) return &PAIR_DEPS_7_12;
    if (a == 7 && b == 13) return &PAIR_DEPS_7_13;
    if (a == 7 && b == 15) return &PAIR_DEPS_7_15;
    if (a == 7 && b == 16) return &PAIR_DEPS_7_16;
    if (a == 7 && b == 17) return &PAIR_DEPS_7_17;
    if (a == 8 && b == 10) return &PAIR_DEPS_8_10;
    if (a == 8 && b == 11) return &PAIR_DEPS_8_11;
    if (a == 8 && b == 12) return &PAIR_DEPS_8_12;
    if (a == 8 && b == 13) return &PAIR_DEPS_8_13;
    if (a == 8 && b == 14) return &PAIR_DEPS_8_14;
    if (a == 8 && b == 16) return &PAIR_DEPS_8_16;
    if (a == 8 && b == 17) return &PAIR_DEPS_8_17;
    if (a == 9 && b == 10) return &PAIR_DEPS_9_10;
    if (a == 9 && b == 11) return &PAIR_DEPS_9_11;
    if (a == 9 && b == 12) return &PAIR_DEPS_9_12;
    if (a == 9 && b == 13) return &PAIR_DEPS_9_13;
    if (a == 9 && b == 14) return &PAIR_DEPS_9_14;
    if (a == 9 && b == 16) return &PAIR_DEPS_9_16;
    if (a == 9 && b == 17) return &PAIR_DEPS_9_17;
    if (a == 10 && b == 11) return &PAIR_DEPS_10_11;
    if (a == 10 && b == 12) return &PAIR_DEPS_10_12;
    if (a == 10 && b == 13) return &PAIR_DEPS_10_13;
    if (a == 10 && b == 14) return &PAIR_DEPS_10_14;
    if (a == 10 && b == 15) return &PAIR_DEPS_10_15;
    if (a == 10 && b == 16) return &PAIR_DEPS_10_16;
    if (a == 10 && b == 17) return &PAIR_DEPS_10_17;
    if (a == 11 && b == 12) return &PAIR_DEPS_11_12;
    if (a == 11 && b == 13) return &PAIR_DEPS_11_13;
    if (a == 11 && b == 14) return &PAIR_DEPS_11_14;
    if (a == 11 && b == 15) return &PAIR_DEPS_11_15;
    if (a == 11 && b == 16) return &PAIR_DEPS_11_16;
    if (a == 11 && b == 17) return &PAIR_DEPS_11_17;
    if (a == 12 && b == 13) return &PAIR_DEPS_12_13;
    if (a == 12 && b == 14) return &PAIR_DEPS_12_14;
    if (a == 12 && b == 15) return &PAIR_DEPS_12_15;
    if (a == 12 && b == 16) return &PAIR_DEPS_12_16;
    if (a == 12 && b == 17) return &PAIR_DEPS_12_17;
    if (a == 13 && b == 14) return &PAIR_DEPS_13_14;
    if (a == 13 && b == 15) return &PAIR_DEPS_13_15;
    if (a == 13 && b == 16) return &PAIR_DEPS_13_16;
    if (a == 13 && b == 17) return &PAIR_DEPS_13_17;
    if (a == 14 && b == 15) return &PAIR_DEPS_14_15;
    if (a == 14 && b == 16) return &PAIR_DEPS_14_16;
    if (a == 14 && b == 17) return &PAIR_DEPS_14_17;
    if (a == 15 && b == 16) return &PAIR_DEPS_15_16;
    if (a == 15 && b == 17) return &PAIR_DEPS_15_17;
    if (a == 16 && b == 17) return &PAIR_DEPS_16_17;
    return nullptr;
}

double compute_H_offdiag(int K_i, int K_j,
                          const FONSnapshot& fons,
                          const std::vector<double>& E_micro,
                          const std::vector<double>& deltas,
                          const std::vector<double>& lagrangians) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    const double n0_a = fons.n_fons[0].p;
    const double n0_d = fons.n_fons[0].q;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n1_a = fons.n_fons[2].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_b = fons.n_fons[3].p;
    const double n1_d = fons.n_fons[3].q;
    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;
    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;
    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;
    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;

    const double W_ad = lagrangians[0];
    const double W_bc = lagrangians[1];
    const double W_ac = lagrangians.size() > 2 ? lagrangians[2] : 0.0;
    const double W_bd = lagrangians.size() > 3 ? lagrangians[3] : 0.0;
    const double W_ab = lagrangians.size() > 4 ? lagrangians[4] : 0.0;
    const double W_cd = lagrangians.size() > 5 ? lagrangians[5] : 0.0;

    if (a == 0 && b == 1) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad;
    }
    if (a == 0 && b == 2) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc;
    }
    if (a == 0 && b == 3) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[0] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[21] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[24] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[25] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[4] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[22] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[23] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[28] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[14] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[15] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[6] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[7] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[30] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[27] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[33] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[34] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[17] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[16] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[32] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[35] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[36] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 0 && b == 4) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[0] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[1] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[1] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[0] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ac;
    }
    if (a == 0 && b == 5) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[2] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[3] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[3] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bd;
    }
    if (a == 0 && b == 8) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[0] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[21] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[24] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[25] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[4] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[22] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[28] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[26] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[14] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[15] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[6] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[7] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[30] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[27] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[33] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[34] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[17] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[16] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[32] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[31] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[35] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[36] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 0 && b == 9) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[20] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[21] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[24] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[25] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[4] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[5] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[22] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[23] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[28] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[26] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[14] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[15] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[6] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[7] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[30] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[27] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[33] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[34] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[17] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[16] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[32] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[31] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[35] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[36] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[3];
    }
    if (a == 0 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc;
    }
    if (a == 0 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad;
    }
    if (a == 0 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[3] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[3] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[2] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bd;
    }
    if (a == 0 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[1] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[1] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ac;
    }
    if (a == 0 && b == 15) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[20] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[21] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[24] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[25] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[4] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[5] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[22] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[28] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[14] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[15] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[6] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[7] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[30] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[27] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[33] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[34] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[17] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[16] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[32] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[31] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[35] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[36] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[3];
    }
    if (a == 0 && b == 16) {
        return -0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] - 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5];
    }
    if (a == 0 && b == 17) {
        return 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] + 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4] - 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4];
    }
    if (a == 1 && b == 2) {
        return -0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[6] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[4] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[4] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] - 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[6] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5];
    }
    if (a == 1 && b == 3) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[7] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[8] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[8] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[7] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ad;
    }
    if (a == 1 && b == 4) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * W_cd + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * deltas[9] + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * deltas[10] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * deltas[9] - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * W_cd + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * deltas[10];
    }
    if (a == 1 && b == 5) {
        return -0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * W_ab + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * deltas[11] + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * deltas[12] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * deltas[12] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * W_ab + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * deltas[11];
    }
    if (a == 1 && b == 6) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad;
    }
    if (a == 1 && b == 7) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad;
    }
    if (a == 1 && b == 8) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[8] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[8] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[7] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ad;
    }
    if (a == 1 && b == 9) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[7] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[8] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[8] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[7] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ad;
    }
    if (a == 1 && b == 10) {
        return -0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[6] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[4] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] - 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[4] - 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[6] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5];
    }
    if (a == 1 && b == 11) {
        return std::sqrt(m0_b) * std::sqrt(m0_c) * E_micro[6] + 0.25 * std::sqrt(m0_b) * std::sqrt(m0_b) * E_micro[9] - 0.25 * std::sqrt(m0_b) * std::sqrt(m0_b) * E_micro[8] + 0.25 * std::sqrt(m0_b) * std::sqrt(m0_b) * E_micro[11] - 0.25 * std::sqrt(m0_b) * std::sqrt(m0_b) * E_micro[13] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_c) * E_micro[7] - 0.25 * std::sqrt(m0_c) * std::sqrt(m0_c) * E_micro[11] + 0.25 * std::sqrt(m0_c) * std::sqrt(m0_c) * E_micro[8] - 0.25 * std::sqrt(m0_c) * std::sqrt(m0_c) * E_micro[9] + 0.25 * std::sqrt(m0_c) * std::sqrt(m0_c) * E_micro[13] - std::sqrt(m0_b) * std::sqrt(m0_c) * E_micro[14] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_c) * E_micro[15];
    }
    if (a == 1 && b == 12) {
        return -0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * W_ab + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * deltas[11] - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * deltas[12] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * deltas[12] - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * W_ab - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * deltas[11];
    }
    if (a == 1 && b == 13) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * W_cd - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * deltas[9] + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * deltas[10] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * deltas[9] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * W_cd - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * deltas[10];
    }
    if (a == 1 && b == 14) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad;
    }
    if (a == 1 && b == 15) {
        return 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[8] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[8] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[7] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ad;
    }
    if (a == 1 && b == 16) {
        return 0.5 * std::sqrt(m0_b) * W_bc + 0.5 * std::sqrt(m0_b) * W_bc - 0.5 * std::sqrt(m0_c) * W_bc - 0.5 * std::sqrt(m0_c) * W_bc;
    }
    if (a == 1 && b == 17) {
        return -0.288675134594813 * std::sqrt(m0_b) * W_bc + 0.288675134594813 * std::sqrt(m0_b) * W_bc + 0.577350269189625 * std::sqrt(m0_b) * deltas[13] - 0.577350269189625 * std::sqrt(m0_b) * deltas[14] + 0.288675134594813 * std::sqrt(m0_c) * W_bc - 0.288675134594813 * std::sqrt(m0_c) * W_bc + 0.577350269189625 * std::sqrt(m0_c) * deltas[13] - 0.577350269189625 * std::sqrt(m0_c) * deltas[14];
    }
    if (a == 2 && b == 3) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[13] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[14] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[14] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[13] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bc;
    }
    if (a == 2 && b == 4) {
        return -0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * W_ab + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * deltas[11] + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * deltas[12] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * deltas[11] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * W_ab + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * deltas[12];
    }
    if (a == 2 && b == 5) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * W_cd + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * deltas[9] + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * deltas[10] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * deltas[10] - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * W_cd + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * deltas[9];
    }
    if (a == 2 && b == 6) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc;
    }
    if (a == 2 && b == 7) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc;
    }
    if (a == 2 && b == 8) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[14] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[14] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[13] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bc;
    }
    if (a == 2 && b == 9) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[13] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[14] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[14] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[13] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bc;
    }
    if (a == 2 && b == 10) {
        return std::sqrt(m0_a) * std::sqrt(m0_d) * E_micro[4] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_d) * E_micro[5] + 0.25 * std::sqrt(m0_a) * std::sqrt(m0_a) * E_micro[9] - 0.25 * std::sqrt(m0_a) * std::sqrt(m0_a) * E_micro[10] + 0.25 * std::sqrt(m0_a) * std::sqrt(m0_a) * E_micro[11] - 0.25 * std::sqrt(m0_a) * std::sqrt(m0_a) * E_micro[12] - 0.25 * std::sqrt(m0_d) * std::sqrt(m0_d) * E_micro[11] + 0.25 * std::sqrt(m0_d) * std::sqrt(m0_d) * E_micro[10] - 0.25 * std::sqrt(m0_d) * std::sqrt(m0_d) * E_micro[9] + 0.25 * std::sqrt(m0_d) * std::sqrt(m0_d) * E_micro[12] - std::sqrt(m0_a) * std::sqrt(m0_d) * E_micro[17] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_d) * E_micro[16];
    }
    if (a == 2 && b == 11) {
        return -0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[6] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[4] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] - 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[6] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[4] - 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5];
    }
    if (a == 2 && b == 12) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * W_cd + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * deltas[9] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * deltas[10] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * deltas[10] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * W_cd - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * deltas[9];
    }
    if (a == 2 && b == 13) {
        return -0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * W_ab - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * deltas[11] + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * deltas[12] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * deltas[11] - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * W_ab - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * deltas[12];
    }
    if (a == 2 && b == 14) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc;
    }
    if (a == 2 && b == 15) {
        return 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[14] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[14] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[13] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bc;
    }
    if (a == 2 && b == 16) {
        return 0.5 * std::sqrt(m0_a) * W_ad + 0.5 * std::sqrt(m0_a) * W_ad - 0.5 * std::sqrt(m0_d) * W_ad - 0.5 * std::sqrt(m0_d) * W_ad;
    }
    if (a == 2 && b == 17) {
        return -0.288675134594813 * std::sqrt(m0_a) * W_ad - 0.577350269189625 * std::sqrt(m0_a) * deltas[7] + 0.577350269189625 * std::sqrt(m0_a) * deltas[8] + 0.288675134594813 * std::sqrt(m0_a) * W_ad + 0.288675134594813 * std::sqrt(m0_d) * W_ad - 0.577350269189625 * std::sqrt(m0_d) * deltas[7] + 0.577350269189625 * std::sqrt(m0_d) * deltas[8] - 0.288675134594813 * std::sqrt(m0_d) * W_ad;
    }
    if (a == 3 && b == 4) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac;
    }
    if (a == 3 && b == 5) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd;
    }
    if (a == 3 && b == 6) {
        return 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[0] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[4] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[7] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[21] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[22] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[30] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[27] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[32] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[24] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[25] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[28] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[33] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[34] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[35] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[36] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[14] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[17] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[16] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 3 && b == 7) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[0] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[4] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[5] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[6] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[7] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[21] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[22] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[23] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[30] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[27] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[32] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[24] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[25] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[28] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[26] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[33] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[34] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[35] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[36] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[14] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[15] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[17] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[16] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 3 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[14] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[14] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[13] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bc;
    }
    if (a == 3 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[8] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[8] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ad;
    }
    if (a == 3 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd;
    }
    if (a == 3 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac;
    }
    if (a == 3 && b == 14) {
        return 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[0] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[4] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[7] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[21] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[22] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[30] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[27] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[32] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[24] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[25] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[28] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[33] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[34] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[35] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[36] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[14] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[17] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[16] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 3 && b == 16) {
        return -0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] + 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] - 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5];
    }
    if (a == 3 && b == 17) {
        return 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] - 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] + 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] - 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4];
    }
    if (a == 4 && b == 5) {
        return -0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[6] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[5] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[5] - 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[6] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4];
    }
    if (a == 4 && b == 6) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[1] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[1] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[0] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ac;
    }
    if (a == 4 && b == 7) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[0] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[1] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[1] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ac;
    }
    if (a == 4 && b == 8) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac;
    }
    if (a == 4 && b == 9) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac;
    }
    if (a == 4 && b == 10) {
        return -0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * W_ab + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * deltas[12] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * deltas[11] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * deltas[11] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * W_ab - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * deltas[12];
    }
    if (a == 4 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * W_cd - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * deltas[9] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * deltas[10] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * deltas[9] + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * W_cd - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * deltas[10];
    }
    if (a == 4 && b == 12) {
        return -0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[6] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[5] - 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] - 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[5] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[6] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4];
    }
    if (a == 4 && b == 13) {
        return std::sqrt(m1_b) * std::sqrt(m1_d) * E_micro[24] + 0.25 * std::sqrt(m1_b) * std::sqrt(m1_b) * E_micro[9] - 0.25 * std::sqrt(m1_b) * std::sqrt(m1_b) * E_micro[10] + 0.25 * std::sqrt(m1_b) * std::sqrt(m1_b) * E_micro[29] - 0.25 * std::sqrt(m1_b) * std::sqrt(m1_b) * E_micro[13] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_d) * E_micro[25] - 0.25 * std::sqrt(m1_d) * std::sqrt(m1_d) * E_micro[29] + 0.25 * std::sqrt(m1_d) * std::sqrt(m1_d) * E_micro[10] - 0.25 * std::sqrt(m1_d) * std::sqrt(m1_d) * E_micro[9] + 0.25 * std::sqrt(m1_d) * std::sqrt(m1_d) * E_micro[13] - std::sqrt(m1_b) * std::sqrt(m1_d) * E_micro[32] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_d) * E_micro[31];
    }
    if (a == 4 && b == 14) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[1] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[1] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[0] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ac;
    }
    if (a == 4 && b == 15) {
        return 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac;
    }
    if (a == 4 && b == 16) {
        return -0.5 * std::sqrt(m1_b) * W_bd + 0.5 * std::sqrt(m1_b) * deltas[2] - 0.5 * std::sqrt(m1_b) * deltas[3] + 0.5 * std::sqrt(m1_d) * W_bd + 0.5 * std::sqrt(m1_d) * deltas[2] - 0.5 * std::sqrt(m1_d) * deltas[3];
    }
    if (a == 4 && b == 17) {
        return 0.288675134594813 * std::sqrt(m1_b) * W_bd + 0.288675134594813 * std::sqrt(m1_b) * deltas[2] + 0.577350269189625 * std::sqrt(m1_b) * W_bd - 0.288675134594813 * std::sqrt(m1_b) * deltas[3] - 0.288675134594813 * std::sqrt(m1_d) * W_bd + 0.288675134594813 * std::sqrt(m1_d) * deltas[2] - 0.577350269189625 * std::sqrt(m1_d) * W_bd - 0.288675134594813 * std::sqrt(m1_d) * deltas[3];
    }
    if (a == 5 && b == 6) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[3] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[3] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[2] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bd;
    }
    if (a == 5 && b == 7) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[2] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[3] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[3] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[2] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bd;
    }
    if (a == 5 && b == 8) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd;
    }
    if (a == 5 && b == 9) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd;
    }
    if (a == 5 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * W_cd + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * deltas[9] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * deltas[10] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * deltas[10] + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * W_cd - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * deltas[9];
    }
    if (a == 5 && b == 11) {
        return -0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * W_ab - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * deltas[12] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * deltas[11] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * deltas[12] - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * W_ab - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * deltas[11];
    }
    if (a == 5 && b == 12) {
        return std::sqrt(m1_a) * std::sqrt(m1_c) * E_micro[20] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_c) * E_micro[21] + 0.25 * std::sqrt(m1_a) * std::sqrt(m1_a) * E_micro[9] - 0.25 * std::sqrt(m1_a) * std::sqrt(m1_a) * E_micro[8] + 0.25 * std::sqrt(m1_a) * std::sqrt(m1_a) * E_micro[29] - 0.25 * std::sqrt(m1_a) * std::sqrt(m1_a) * E_micro[12] - 0.25 * std::sqrt(m1_c) * std::sqrt(m1_c) * E_micro[29] + 0.25 * std::sqrt(m1_c) * std::sqrt(m1_c) * E_micro[8] - 0.25 * std::sqrt(m1_c) * std::sqrt(m1_c) * E_micro[9] + 0.25 * std::sqrt(m1_c) * std::sqrt(m1_c) * E_micro[12] - std::sqrt(m1_a) * std::sqrt(m1_c) * E_micro[35] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_c) * E_micro[36];
    }
    if (a == 5 && b == 13) {
        return -0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[6] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[5] - 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[6] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] - 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[5] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4];
    }
    if (a == 5 && b == 14) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[3] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[3] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[2] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bd;
    }
    if (a == 5 && b == 15) {
        return 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd;
    }
    if (a == 5 && b == 16) {
        return -0.5 * std::sqrt(m1_a) * W_ac - 0.5 * std::sqrt(m1_a) * deltas[0] + 0.5 * std::sqrt(m1_a) * deltas[1] + 0.5 * std::sqrt(m1_c) * W_ac - 0.5 * std::sqrt(m1_c) * deltas[0] + 0.5 * std::sqrt(m1_c) * deltas[1];
    }
    if (a == 5 && b == 17) {
        return 0.288675134594813 * std::sqrt(m1_a) * W_ac - 0.288675134594813 * std::sqrt(m1_a) * deltas[0] + 0.577350269189625 * std::sqrt(m1_a) * W_ac + 0.288675134594813 * std::sqrt(m1_a) * deltas[1] - 0.288675134594813 * std::sqrt(m1_c) * W_ac - 0.288675134594813 * std::sqrt(m1_c) * deltas[0] - 0.577350269189625 * std::sqrt(m1_c) * W_ac + 0.288675134594813 * std::sqrt(m1_c) * deltas[1];
    }
    if (a == 6 && b == 8) {
        return 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[0] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[21] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[24] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[25] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[4] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[5] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[22] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[23] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[28] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[26] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[14] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[7] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[30] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[27] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[33] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[34] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[17] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[16] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[32] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[35] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[36] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 6 && b == 9) {
        return 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[20] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[21] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[24] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[25] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[4] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[5] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[22] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[23] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[28] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[26] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[14] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[7] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[30] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[27] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[33] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[34] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[17] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[16] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[32] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[31] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[35] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[36] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[3];
    }
    if (a == 6 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc;
    }
    if (a == 6 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad;
    }
    if (a == 6 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[3] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[3] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bd;
    }
    if (a == 6 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[1] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[1] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[0] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ac;
    }
    if (a == 6 && b == 15) {
        return 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[20] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[21] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[24] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[25] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[4] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[5] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[22] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[23] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[28] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[26] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[14] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[7] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[30] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[27] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[33] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[34] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[17] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[16] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[32] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[31] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[35] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[36] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[3];
    }
    if (a == 6 && b == 16) {
        return -0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5];
    }
    if (a == 6 && b == 17) {
        return 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4];
    }
    if (a == 7 && b == 8) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[0] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[21] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[24] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[25] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[4] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[5] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[22] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[23] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[28] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[14] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[15] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[6] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[7] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[30] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[27] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[33] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[34] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[17] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[16] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[32] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[31] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[35] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[36] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 7 && b == 9) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[20] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[21] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[24] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[25] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[4] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[22] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[28] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[14] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[15] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[6] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[7] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[30] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[27] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[33] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[34] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[17] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[16] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[32] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[31] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[35] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[36] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[3];
    }
    if (a == 7 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc;
    }
    if (a == 7 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad;
    }
    if (a == 7 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[2] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[3] + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[3] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bd;
    }
    if (a == 7 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[0] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[1] - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[1] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[0] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ac;
    }
    if (a == 7 && b == 15) {
        return 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[20] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[21] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[24] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[25] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[4] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[22] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[23] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[28] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[26] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[14] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[15] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[6] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[7] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[30] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[27] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[33] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[34] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[17] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[16] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[32] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[31] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[35] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[36] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[3];
    }
    if (a == 7 && b == 16) {
        return -0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4] - 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5];
    }
    if (a == 7 && b == 17) {
        return 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] + 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[4] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] - 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[6] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4] + 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.577350269189625 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[4];
    }
    if (a == 8 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bc - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[14] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[14] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bc;
    }
    if (a == 8 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[8] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[8] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[7] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ad;
    }
    if (a == 8 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd;
    }
    if (a == 8 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac;
    }
    if (a == 8 && b == 14) {
        return 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[0] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[4] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[7] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[20] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[21] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[22] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[23] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[30] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[27] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[32] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[31] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[24] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[25] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[28] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[26] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[33] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[34] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[35] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[36] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[14] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[15] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[17] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[16] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[3];
    }
    if (a == 8 && b == 16) {
        return -0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] + 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5];
    }
    if (a == 8 && b == 17) {
        return 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] - 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] + 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] + 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] - 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] + 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] - 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] - 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] - 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4];
    }
    if (a == 9 && b == 10) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[13] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[14] + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[14] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[13] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bc;
    }
    if (a == 9 && b == 11) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[7] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[8] - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[8] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[7] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ad;
    }
    if (a == 9 && b == 12) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd;
    }
    if (a == 9 && b == 13) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac;
    }
    if (a == 9 && b == 14) {
        return 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[4] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[5] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[7] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[20] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[21] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[22] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[23] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[30] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[27] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[32] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[31] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[24] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[25] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[28] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[26] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[33] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[34] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[35] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[36] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[14] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[15] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[17] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[16] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[3];
    }
    if (a == 9 && b == 16) {
        return -0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] + 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] - 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] - 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5];
    }
    if (a == 9 && b == 17) {
        return 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[5] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] - 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[6] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] + 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[6] - 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] - 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[5] - 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4];
    }
    if (a == 10 && b == 11) {
        return -0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[6] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_c) * std::sqrt(m0_d) * deltas[5] - 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[4] + 0.5 * std::sqrt(m0_b) * std::sqrt(m0_d) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[6] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5] - 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[4] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_c) * deltas[5] + 0.5 * std::sqrt(m0_a) * std::sqrt(m0_b) * deltas[5];
    }
    if (a == 10 && b == 12) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * W_cd + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * deltas[9] - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * deltas[10] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * deltas[10] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * W_cd + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * deltas[9];
    }
    if (a == 10 && b == 13) {
        return -0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * W_ab - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * deltas[11] + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * deltas[12] - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * deltas[11] + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * W_ab + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * deltas[12];
    }
    if (a == 10 && b == 14) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_bc + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bc;
    }
    if (a == 10 && b == 15) {
        return 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bc + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[13] - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[14] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[14] - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[13] + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bc;
    }
    if (a == 10 && b == 16) {
        return 0.5 * std::sqrt(m0_d) * W_ad + 0.5 * std::sqrt(m0_d) * W_ad + 0.5 * std::sqrt(m0_a) * W_ad + 0.5 * std::sqrt(m0_a) * W_ad;
    }
    if (a == 10 && b == 17) {
        return -0.288675134594813 * std::sqrt(m0_d) * W_ad - 0.577350269189625 * std::sqrt(m0_d) * deltas[7] + 0.577350269189625 * std::sqrt(m0_d) * deltas[8] + 0.288675134594813 * std::sqrt(m0_d) * W_ad - 0.288675134594813 * std::sqrt(m0_a) * W_ad + 0.577350269189625 * std::sqrt(m0_a) * deltas[7] - 0.577350269189625 * std::sqrt(m0_a) * deltas[8] + 0.288675134594813 * std::sqrt(m0_a) * W_ad;
    }
    if (a == 11 && b == 12) {
        return -0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * W_ab + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * deltas[11] - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * deltas[12] - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * deltas[12] + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * W_ab + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * deltas[11];
    }
    if (a == 11 && b == 13) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * W_cd - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * deltas[9] + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * deltas[10] - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * deltas[9] - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * W_cd + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * deltas[10];
    }
    if (a == 11 && b == 14) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * W_ad + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ad;
    }
    if (a == 11 && b == 15) {
        return 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ad - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[7] + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[8] - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[8] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[7] + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ad;
    }
    if (a == 11 && b == 16) {
        return 0.5 * std::sqrt(m0_c) * W_bc + 0.5 * std::sqrt(m0_c) * W_bc + 0.5 * std::sqrt(m0_b) * W_bc + 0.5 * std::sqrt(m0_b) * W_bc;
    }
    if (a == 11 && b == 17) {
        return -0.288675134594813 * std::sqrt(m0_c) * W_bc + 0.288675134594813 * std::sqrt(m0_c) * W_bc + 0.577350269189625 * std::sqrt(m0_c) * deltas[13] - 0.577350269189625 * std::sqrt(m0_c) * deltas[14] - 0.288675134594813 * std::sqrt(m0_b) * W_bc + 0.288675134594813 * std::sqrt(m0_b) * W_bc - 0.577350269189625 * std::sqrt(m0_b) * deltas[13] + 0.577350269189625 * std::sqrt(m0_b) * deltas[14];
    }
    if (a == 12 && b == 13) {
        return -0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[6] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] + 0.5 * std::sqrt(m1_c) * std::sqrt(m1_d) * deltas[4] + 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[4] - 0.5 * std::sqrt(m1_b) * std::sqrt(m1_c) * deltas[5] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[6] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[4] - 0.5 * std::sqrt(m1_a) * std::sqrt(m1_d) * deltas[5] + 0.5 * std::sqrt(m1_a) * std::sqrt(m1_b) * deltas[4];
    }
    if (a == 12 && b == 14) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[2] - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[3] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[3] - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[2] + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_bd;
    }
    if (a == 12 && b == 15) {
        return 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_bd + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_bd;
    }
    if (a == 12 && b == 16) {
        return -0.5 * std::sqrt(m1_c) * W_ac - 0.5 * std::sqrt(m1_c) * deltas[0] + 0.5 * std::sqrt(m1_c) * deltas[1] - 0.5 * std::sqrt(m1_a) * W_ac + 0.5 * std::sqrt(m1_a) * deltas[0] - 0.5 * std::sqrt(m1_a) * deltas[1];
    }
    if (a == 12 && b == 17) {
        return 0.288675134594813 * std::sqrt(m1_c) * W_ac - 0.288675134594813 * std::sqrt(m1_c) * deltas[0] + 0.577350269189625 * std::sqrt(m1_c) * W_ac + 0.288675134594813 * std::sqrt(m1_c) * deltas[1] + 0.288675134594813 * std::sqrt(m1_a) * W_ac + 0.288675134594813 * std::sqrt(m1_a) * deltas[0] + 0.577350269189625 * std::sqrt(m1_a) * W_ac - 0.288675134594813 * std::sqrt(m1_a) * deltas[1];
    }
    if (a == 13 && b == 14) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d) * W_ac - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[0] + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[1] - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[1] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[0] + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) * W_ac;
    }
    if (a == 13 && b == 15) {
        return 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * W_ac + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * W_ac;
    }
    if (a == 13 && b == 16) {
        return -0.5 * std::sqrt(m1_d) * W_bd + 0.5 * std::sqrt(m1_d) * deltas[2] - 0.5 * std::sqrt(m1_d) * deltas[3] - 0.5 * std::sqrt(m1_b) * W_bd - 0.5 * std::sqrt(m1_b) * deltas[2] + 0.5 * std::sqrt(m1_b) * deltas[3];
    }
    if (a == 13 && b == 17) {
        return 0.288675134594813 * std::sqrt(m1_d) * W_bd + 0.288675134594813 * std::sqrt(m1_d) * deltas[2] + 0.577350269189625 * std::sqrt(m1_d) * W_bd - 0.288675134594813 * std::sqrt(m1_d) * deltas[3] + 0.288675134594813 * std::sqrt(m1_b) * W_bd - 0.288675134594813 * std::sqrt(m1_b) * deltas[2] + 0.577350269189625 * std::sqrt(m1_b) * W_bd + 0.288675134594813 * std::sqrt(m1_b) * deltas[3];
    }
    if (a == 14 && b == 15) {
        return 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[0] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[20] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[21] + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[24] - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[25] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[4] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[5] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[22] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[23] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[28] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[26] + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[14] - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[15] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[6] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) * E_micro[7] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[30] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[27] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[33] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[34] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[17] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[16] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[32] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) * E_micro[31] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[35] - 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) * E_micro[36] + 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) * E_micro[3];
    }
    if (a == 14 && b == 16) {
        return -0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] + 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5];
    }
    if (a == 14 && b == 17) {
        return 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4] - 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.288675134594813 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[5] + 0.577350269189625 * std::sqrt(n0_c) * std::sqrt(n0_d) * deltas[4] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] + 0.288675134594813 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[5] - 0.577350269189625 * std::sqrt(n0_b) * std::sqrt(n0_d) * deltas[6] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[5] - 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_c) * deltas[6] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4] - 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.288675134594813 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[5] + 0.577350269189625 * std::sqrt(n0_a) * std::sqrt(n0_b) * deltas[4];
    }
    if (a == 15 && b == 16) {
        return -0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.5 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] - 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] - 0.5 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] - 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.5 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5];
    }
    if (a == 15 && b == 17) {
        return 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.288675134594813 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[5] + 0.577350269189625 * std::sqrt(n1_c) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] - 0.288675134594813 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] - 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[6] + 0.577350269189625 * std::sqrt(n1_b) * std::sqrt(n1_c) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] - 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[6] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_d) * deltas[4] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4] - 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.288675134594813 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[5] + 0.577350269189625 * std::sqrt(n1_a) * std::sqrt(n1_b) * deltas[4];
    }
    if (a == 16 && b == 17) {
        return -0.866025403784438 * E_micro[9] + 0.866025403784438 * E_micro[11];
    }
    return 0.0;
}

void compute_RDM_block(int K_i, int K_j,
                        const FONSnapshot& fons,
                        double* block_out, int N) {
    for (int i = 0; i < N * N; ++i) block_out[i] = 0.0;

    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);

    const double n0_a = fons.n_fons[0].p;
    const double n0_d = fons.n_fons[0].q;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n1_a = fons.n_fons[2].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_b = fons.n_fons[3].p;
    const double n1_d = fons.n_fons[3].q;
    const double m0_a = fons.m_fons[0].p;
    const double m0_d = fons.m_fons[0].q;
    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;
    const double m1_a = fons.m_fons[2].p;
    const double m1_c = fons.m_fons[2].q;
    const double m1_b = fons.m_fons[3].p;
    const double m1_d = fons.m_fons[3].q;

    if (a == 0 && b == 1) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 0 && b == 2) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 0 && b == 3) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 0 && b == 4) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 0 && b == 5) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 0 && b == 8) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 0 && b == 9) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[3 * N + 3] = t3;
    }

    if (a == 0 && b == 10) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 0 && b == 11) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 0 && b == 12) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 0 && b == 13) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 0 && b == 15) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[3 * N + 3] = t3;
    }

    if (a == 1 && b == 3) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 4) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_b) - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_d);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 1 && b == 5) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_a) + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_c);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 1 && b == 6) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 7) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 8) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 9) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 11) {
        const double t0 = std::sqrt(m0_b) * std::sqrt(m0_c);
        block_out[1 * N + 1] = t0;
        const double t1 = -std::sqrt(m0_b) * std::sqrt(m0_c);
        block_out[2 * N + 2] = t1;
    }

    if (a == 1 && b == 12) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_c) - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_a);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 1 && b == 13) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_b);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 1 && b == 14) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 15) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 1 && b == 16) {
        const double t = 0.5 * std::sqrt(m0_b) - 0.5 * std::sqrt(m0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 3) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 4) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_b) + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_d);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 2 && b == 5) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_a) - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_c);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 2 && b == 6) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 7) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 8) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 9) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 10) {
        const double t0 = std::sqrt(m0_a) * std::sqrt(m0_d);
        block_out[0 * N + 0] = t0;
        const double t1 = -std::sqrt(m0_a) * std::sqrt(m0_d);
        block_out[3 * N + 3] = t1;
    }

    if (a == 2 && b == 12) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_a);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 2 && b == 13) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 2 && b == 14) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 15) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 2 && b == 16) {
        const double t = 0.5 * std::sqrt(m0_a) - 0.5 * std::sqrt(m0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 3 && b == 4) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 3 && b == 5) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 3 && b == 6) {
        const double t0 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 3 && b == 7) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 3 && b == 10) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 3 && b == 11) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 3 && b == 12) {
        const double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 3 && b == 13) {
        const double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 3 && b == 14) {
        const double t0 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 4 && b == 6) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 7) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 8) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 9) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 10) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_b);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 4 && b == 11) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_b);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 4 && b == 13) {
        const double t0 = std::sqrt(m1_b) * std::sqrt(m1_d);
        block_out[1 * N + 1] = t0;
        const double t1 = -std::sqrt(m1_b) * std::sqrt(m1_d);
        block_out[3 * N + 3] = t1;
    }

    if (a == 4 && b == 14) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_b);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 15) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 4 && b == 16) {
        const double t = -0.25 * std::sqrt(m1_b) + 0.25 * std::sqrt(m1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 4 && b == 17) {
        const double t = 0.433012701892219 * std::sqrt(m1_b) - 0.433012701892219 * std::sqrt(m1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 6) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 7) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 8) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 9) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 10) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_a);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 5 && b == 11) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_c) - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_a);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 5 && b == 12) {
        const double t0 = std::sqrt(m1_a) * std::sqrt(m1_c);
        block_out[0 * N + 0] = t0;
        const double t1 = -std::sqrt(m1_a) * std::sqrt(m1_c);
        block_out[2 * N + 2] = t1;
    }

    if (a == 5 && b == 14) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_c) * std::sqrt(n0_d) - 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_b);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 15) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 5 && b == 16) {
        const double t = -0.25 * std::sqrt(m1_a) + 0.25 * std::sqrt(m1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 5 && b == 17) {
        const double t = 0.433012701892219 * std::sqrt(m1_a) - 0.433012701892219 * std::sqrt(m1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 6 && b == 8) {
        const double t0 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 6 && b == 9) {
        const double t0 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[3 * N + 3] = t3;
    }

    if (a == 6 && b == 10) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 6 && b == 11) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_c) - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 6 && b == 12) {
        const double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 6 && b == 13) {
        const double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_b) * std::sqrt(n0_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 6 && b == 15) {
        const double t0 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[3 * N + 3] = t3;
    }

    if (a == 7 && b == 8) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 7 && b == 9) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[3 * N + 3] = t3;
    }

    if (a == 7 && b == 10) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n0_b) * std::sqrt(n0_d) - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 7 && b == 11) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 7 && b == 12) {
        const double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 7 && b == 13) {
        const double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a) * std::sqrt(n0_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 7 && b == 15) {
        const double t0 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[3 * N + 3] = t3;
    }

    if (a == 8 && b == 10) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 8 && b == 11) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 8 && b == 12) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 8 && b == 13) {
        const double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 8 && b == 14) {
        const double t0 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[3 * N + 3] = t3;
    }

    if (a == 9 && b == 10) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 9 && b == 11) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 9 && b == 12) {
        const double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n1_b) * std::sqrt(n1_c) - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 9 && b == 13) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 9 && b == 14) {
        const double t0 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[2 * N + 2] = t2;
        const double t3 = -0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c);
        block_out[3 * N + 3] = t3;
    }

    if (a == 10 && b == 12) {
        const double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_a) + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_c);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 10 && b == 13) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_b) - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_d);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 10 && b == 14) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 10 && b == 15) {
        const double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 10 && b == 16) {
        const double t = 0.5 * std::sqrt(m0_a) + 0.5 * std::sqrt(m0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 11 && b == 12) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_a) - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_c);
        block_out[0 * N + 1] = t;
        block_out[1 * N + 0] = t;
    }

    if (a == 11 && b == 13) {
        const double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_b) + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_d);
        block_out[2 * N + 3] = t;
        block_out[3 * N + 2] = t;
    }

    if (a == 11 && b == 14) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b) * std::sqrt(n0_d) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a) * std::sqrt(n0_c) + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 11 && b == 15) {
        const double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 3] = t;
        block_out[3 * N + 0] = t;
    }

    if (a == 11 && b == 16) {
        const double t = 0.5 * std::sqrt(m0_b) + 0.5 * std::sqrt(m0_c);
        block_out[1 * N + 2] = t;
        block_out[2 * N + 1] = t;
    }

    if (a == 12 && b == 14) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 12 && b == 15) {
        const double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 12 && b == 16) {
        const double t = -0.25 * std::sqrt(m1_a) - 0.25 * std::sqrt(m1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 12 && b == 17) {
        const double t = 0.433012701892219 * std::sqrt(m1_a) + 0.433012701892219 * std::sqrt(m1_c);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 13 && b == 14) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a) * std::sqrt(n0_b) + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_c) * std::sqrt(n0_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 13 && b == 15) {
        const double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 2] = t;
        block_out[2 * N + 0] = t;
    }

    if (a == 13 && b == 16) {
        const double t = -0.25 * std::sqrt(m1_b) - 0.25 * std::sqrt(m1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 13 && b == 17) {
        const double t = 0.433012701892219 * std::sqrt(m1_b) + 0.433012701892219 * std::sqrt(m1_d);
        block_out[1 * N + 3] = t;
        block_out[3 * N + 1] = t;
    }

    if (a == 14 && b == 15) {
        const double t0 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[0 * N + 0] = t0;
        const double t1 = 0.5 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
        block_out[1 * N + 1] = t1;
        const double t2 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[2 * N + 2] = t2;
        const double t3 = 0.5 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b);
        block_out[3 * N + 3] = t3;
    }
}

void fill_SI_overlap(const FONSnapshot& fons,
                    std::vector<double>& S, int n) {
    std::fill(S.begin(), S.end(), 0.0);

    const double n0_a = fons.n_fons[0].p;
    const double n0_b = fons.n_fons[1].p;
    const double n0_c = fons.n_fons[1].q;
    const double n0_d = fons.n_fons[0].q;
    const double n1_a = fons.n_fons[2].p;
    const double n1_b = fons.n_fons[3].p;
    const double n1_c = fons.n_fons[2].q;
    const double n1_d = fons.n_fons[3].q;
    const double m0_a = fons.m_fons[0].p;
    const double m0_b = fons.m_fons[1].p;
    const double m0_c = fons.m_fons[1].q;
    const double m0_d = fons.m_fons[0].q;
    const double m1_a = fons.m_fons[2].p;
    const double m1_b = fons.m_fons[3].p;
    const double m1_c = fons.m_fons[2].q;
    const double m1_d = fons.m_fons[3].q;

    // S[0][0]: PPS1
    S[0 * n + 0] = 0.25 * n0_a * n0_b + 0.25 * n0_a * n0_c + 0.25 * n0_b * n0_d + 0.25 * n0_c * n0_d;

    // S[0][3]: PPS1-PPS2
    S[0 * n + 3] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
    S[3 * n + 0] = S[0 * n + 3];

    // S[0][8]: PPS1-DES3
    S[0 * n + 8] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
    S[8 * n + 0] = S[0 * n + 8];

    // S[0][9]: PPS1-DES4
    S[0 * n + 9] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) - 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
    S[9 * n + 0] = S[0 * n + 9];

    // S[0][15]: PPS1-DDES2
    S[0 * n + 15] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
    S[15 * n + 0] = S[0 * n + 15];

    // S[1][1]: OSS1
    S[1 * n + 1] = 0.5 * m0_b + 0.5 * m0_c;

    // S[2][2]: OSS2
    S[2 * n + 2] = 0.5 * m0_a + 0.5 * m0_d;

    // S[3][3]: PPS2
    S[3 * n + 3] = 0.25 * n1_a * n1_b + 0.25 * n1_a * n1_d + 0.25 * n1_b * n1_c + 0.25 * n1_c * n1_d;

    // S[3][6]: PPS2-DES1
    S[3 * n + 6] = -0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
    S[6 * n + 3] = S[3 * n + 6];

    // S[3][7]: PPS2-DES2
    S[3 * n + 7] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
    S[7 * n + 3] = S[3 * n + 7];

    // S[3][14]: PPS2-DDES1
    S[3 * n + 14] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_c) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
    S[14 * n + 3] = S[3 * n + 14];

    // S[4][4]: OSS3
    S[4 * n + 4] = 0.5 * m1_b + 0.5 * m1_d;

    // S[5][5]: OSS4
    S[5 * n + 5] = 0.5 * m1_a + 0.5 * m1_c;

    // S[6][6]: DES1
    S[6 * n + 6] = 0.25 * n0_a * n0_b + 0.25 * n0_a * n0_c + 0.25 * n0_b * n0_d + 0.25 * n0_c * n0_d;

    // S[6][8]: DES1-DES3
    S[6 * n + 8] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
    S[8 * n + 6] = S[6 * n + 8];

    // S[6][9]: DES1-DES4
    S[6 * n + 9] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
    S[9 * n + 6] = S[6 * n + 9];

    // S[6][15]: DES1-DDES2
    S[6 * n + 15] = -0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
    S[15 * n + 6] = S[6 * n + 15];

    // S[7][7]: DES2
    S[7 * n + 7] = 0.25 * n0_a * n0_b + 0.25 * n0_a * n0_c + 0.25 * n0_b * n0_d + 0.25 * n0_c * n0_d;

    // S[7][8]: DES2-DES3
    S[7 * n + 8] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
    S[8 * n + 7] = S[7 * n + 8];

    // S[7][9]: DES2-DES4
    S[7 * n + 9] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
    S[9 * n + 7] = S[7 * n + 9];

    // S[7][15]: DES2-DDES2
    S[7 * n + 15] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_c) * std::sqrt(n1_c) * std::sqrt(n1_d) - 0.25 * std::sqrt(n0_b) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_b);
    S[15 * n + 7] = S[7 * n + 15];

    // S[8][8]: DES3
    S[8 * n + 8] = 0.25 * n1_a * n1_b + 0.25 * n1_a * n1_d + 0.25 * n1_b * n1_c + 0.25 * n1_c * n1_d;

    // S[8][14]: DES3-DDES1
    S[8 * n + 14] = -0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_d) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_b) * std::sqrt(n1_c);
    S[14 * n + 8] = S[8 * n + 14];

    // S[9][9]: DES4
    S[9 * n + 9] = 0.25 * n1_a * n1_b + 0.25 * n1_a * n1_d + 0.25 * n1_b * n1_c + 0.25 * n1_c * n1_d;

    // S[9][14]: DES4-DDES1
    S[9 * n + 14] = -0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_b) * std::sqrt(n1_c) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_a) * std::sqrt(n1_d);
    S[14 * n + 9] = S[9 * n + 14];

    // S[10][10]: OSS_DES1
    S[10 * n + 10] = 0.5 * m0_a + 0.5 * m0_d;

    // S[11][11]: OSS_DES2
    S[11 * n + 11] = 0.5 * m0_b + 0.5 * m0_c;

    // S[12][12]: OSS_DES3
    S[12 * n + 12] = 0.5 * m1_a + 0.5 * m1_c;

    // S[13][13]: OSS_DES4
    S[13 * n + 13] = 0.5 * m1_b + 0.5 * m1_d;

    // S[14][14]: DDES1
    S[14 * n + 14] = 0.25 * n0_a * n0_b + 0.25 * n0_a * n0_c + 0.25 * n0_b * n0_d + 0.25 * n0_c * n0_d;

    // S[14][15]: DDES1-DDES2
    S[14 * n + 15] = 0.25 * std::sqrt(n0_a) * std::sqrt(n0_b) * std::sqrt(n1_a) * std::sqrt(n1_b) + 0.25 * std::sqrt(n0_c) * std::sqrt(n0_d) * std::sqrt(n1_c) * std::sqrt(n1_d);
    S[15 * n + 14] = S[14 * n + 15];

    // S[15][15]: DDES2
    S[15 * n + 15] = 0.25 * n1_a * n1_b + 0.25 * n1_a * n1_d + 0.25 * n1_b * n1_c + 0.25 * n1_c * n1_d;

    // S[16][16]: DOSS_SPS1_0
    S[16 * n + 16] = 1.0;

    // S[17][17]: DOSS_SPS1_1
    S[17 * n + 17] = 0.999999999999999;
}

void fill_SI_RDM(const FONSnapshot& fons,
                double* rho, int n_si, int n_active) {
    std::fill(rho, rho + n_si * n_si * n_active * n_active, 0.0);

    std::vector<double> block(n_active * n_active, 0.0);
    for (int i = 0; i < n_si; ++i) {
        for (int j = i + 1; j < n_si; ++j) {
            compute_RDM_block(i, j, fons, block.data(), n_active);
            for (int p = 0; p < n_active; ++p) {
                for (int q = 0; q < n_active; ++q) {
                    double v = block[p * n_active + q];
                    if (v == 0.0) continue;
                    rho[((i * n_si + j) * n_active + p) * n_active + q] += v;
                    rho[((j * n_si + i) * n_active + p) * n_active + q] += v;
                }
            }
        }
    }
}

std::vector<std::pair<int,int>> get_active_eri_pairs() {
    // pairs: b-c, b-d, c-d
    return { {1, 2}, {1, 3}, {2, 3} };
}

bool has_b50_pair(int K_i, int K_j) {
    int a = K_i, b = K_j;
    if (a > b) std::swap(a, b);
    (void)a; (void)b;
    return false;
}

// ============================================================================
// Post-dispatch metadata tables
// ============================================================================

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

constexpr int N_FOCK_LS = 4;
constexpr int FOCK_MICROSTATE_LS[N_FOCK_LS] = { 4, 5, 6, 7 };

constexpr int SI_COV_DATA[333] = { 0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 4, 5, 6, 7, 8, 9, 11, 13, 14, 15, 4, 5, 6, 7, 9, 10, 11, 12, 16, 17, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 4, 5, 6, 7, 9, 10, 13, 24, 25, 29, 31, 32, 4, 5, 6, 7, 8, 9, 12, 20, 21, 29, 35, 36, 0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 4, 5, 6, 7, 9, 10, 11, 12, 16, 17, 4, 5, 6, 7, 8, 9, 11, 13, 14, 15, 4, 5, 6, 7, 8, 9, 12, 20, 21, 29, 35, 36, 4, 5, 6, 7, 9, 10, 13, 24, 25, 29, 31, 32, 0, 1, 2, 3, 4, 5, 6, 7, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 0, 3, 4, 5, 6, 7, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35, 36, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 29 };
constexpr int SI_COV_OFFSETS[N_CONFIGS + 1] = { 0, 28, 38, 48, 76, 88, 100, 128, 156, 184, 212, 222, 232, 244, 256, 284, 312, 322, 333 };

constexpr int N_B50_PAIRS = 0;

// ============================================================================
// File-scope StudioData and StudioFns
// ============================================================================

const StudioData STUDIO_DATA = {
    N_MICROSTATES,
    N_CONFIGS,
    N_N_GEMINALS,
    N_M_GEMINALS,
    N_LAGRANGIAN_PAIRS,
    N_ACTIVE_ORBITALS,
    /*n_orbitals_per_geminal=*/2,
    MICROSTATES,
    N_GEMINAL_TEMPLATES,
    M_GEMINAL_TEMPLATES,
    LAGRANGIAN_PAIRS,
    DIAG_DEPS,
    CONFIG_NAMES,
    CONFIG_KINDS,
    IS_CONSTANT_K,
    N_DELTAS,
    DELTA_SPECS,
    N_FOCK_LS,
    FOCK_MICROSTATE_LS,
    SI_COV_DATA,
    SI_COV_OFFSETS,
    N_B50_PAIRS,
    nullptr,
};

const StudioFns STUDIO_FNS = {
    &compute_C_L,
    &compute_n_weight_derivs,
    &compute_m_weight_derivs,
    &pair_deps_lookup,
    &compute_H_offdiag,
    &compute_RDM_block,
    &has_b50_pair,
    &fill_SI_overlap,
    &fill_SI_RDM,
    &get_active_eri_pairs,
    &compute_n_mixed_weight_derivs,
    &compute_m_mixed_weight_derivs,
};

}  // namespace

StudioRef make_studio_reks44_scheme0_spin0() {
    return StudioRef{ Variant::Reks44_Scheme0_Spin0, &STUDIO_DATA, &STUDIO_FNS };
}

}  // namespace arch
}  // namespace reks
}  // namespace psi
