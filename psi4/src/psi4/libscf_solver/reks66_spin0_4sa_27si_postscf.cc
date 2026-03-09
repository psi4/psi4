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

/**
 * @file reks66_spin0_4sa_27si_postscf.cc
 * @brief REKS(6,6) post-SCF: inter-pair FON optimization, Delta integrals, SI Hamiltonian, SI output
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// ============================================================================
// SI-only Configuration Weights
// ============================================================================

void REKS66_Spin0_4SA_27SI::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = config_fon_p_[4][0];
    const double m1_f = config_fon_q_[4][0];
    const double m1_b = config_fon_p_[4][1];
    const double m1_d = config_fon_q_[4][1];

    const double f_interp_af = f_interp(m1_a * m1_f);
    const double f_interp_bd = f_interp(m1_b * m1_d);

    C_L[12]  = +0.25 * f_interp_bd * m1_a;
    C_L[13]  = -0.25 * f_interp_bd * m1_a;
    C_L[16]  = +0.25 * f_interp_bd * m1_a;

    C_L[58]  = +0.25 * f_interp_bd * m1_f;
    C_L[60]  = -0.25 * f_interp_bd * m1_f;
    C_L[61]  = +0.25 * f_interp_bd * m1_f;

    C_L[68]  = 0.50 * m1_a * m1_b;
    C_L[69]  = -0.25 * m1_a * m1_b;

    C_L[84]  = -0.25 * f_interp_bd * m1_a;

    C_L[108] = 0.50 * m1_a * m1_d;
    C_L[109] = -0.25 * m1_a * m1_d;

    C_L[133] = -0.25 * f_interp_af * m1_b;
    C_L[134] = +0.25 * f_interp_af * m1_b;
    C_L[140] = -0.25 * f_interp_af * m1_b;
    C_L[141] = +0.25 * f_interp_af * m1_b;

    C_L[276] = -0.25 * f_interp_af * m1_d;
    C_L[277] = +0.25 * f_interp_af * m1_d;
    C_L[281] = -0.25 * f_interp_af * m1_d;
    C_L[282] = +0.25 * f_interp_af * m1_d;

    C_L[309] = -0.25 * m1_b * m1_f;
    C_L[310] = 0.50 * m1_b * m1_f;

    C_L[342] = -0.25 * f_interp_bd * m1_f;

    C_L[349] = -0.25 * m1_d * m1_f;
    C_L[350] = 0.50 * m1_d * m1_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS5(std::vector<double>& C_L) const {
    // OSS5 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = config_fon_p_[5][0];
    const double m1_f = config_fon_q_[5][0];
    const double m1_c = config_fon_p_[5][1];
    const double m1_e = config_fon_q_[5][1];

    const double f_interp_af = f_interp(m1_a * m1_f);
    const double f_interp_ce = f_interp(m1_c * m1_e);

    C_L[13]  = -0.25 * f_interp_ce * m1_a;
    C_L[14]  = +0.25 * f_interp_ce * m1_a;
    C_L[17]  = +0.25 * f_interp_ce * m1_a;

    C_L[59]  = +0.25 * f_interp_ce * m1_f;
    C_L[60]  = -0.25 * f_interp_ce * m1_f;
    C_L[63]  = +0.25 * f_interp_ce * m1_f;

    C_L[72]  = 0.50 * m1_a * m1_c;
    C_L[73]  = -0.25 * m1_a * m1_c;

    C_L[84]  = -0.25 * f_interp_ce * m1_a;

    C_L[93]  = -0.25 * m1_a * m1_e;
    C_L[98]  = 0.50 * m1_a * m1_e;

    C_L[165] = -0.25 * f_interp_af * m1_c;
    C_L[166] = +0.25 * f_interp_af * m1_c;

    C_L[198] = -0.25 * f_interp_af * m1_e;
    C_L[199] = +0.25 * f_interp_af * m1_e;

    C_L[204] = -0.25 * f_interp_af * m1_c;
    C_L[205] = +0.25 * f_interp_af * m1_c;

    C_L[250] = -0.25 * f_interp_af * m1_e;
    C_L[251] = +0.25 * f_interp_af * m1_e;

    C_L[319] = -0.25 * m1_c * m1_f;
    C_L[325] = 0.50 * m1_c * m1_f;

    C_L[342] = -0.25 * f_interp_ce * m1_f;

    C_L[345] = -0.25 * m1_e * m1_f;
    C_L[346] = 0.50 * m1_e * m1_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS6(std::vector<double>& C_L) const {
    // OSS6 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m1_b = config_fon_p_[6][0];
    const double m1_d = config_fon_q_[6][0];
    const double m1_c = config_fon_p_[6][1];
    const double m1_e = config_fon_q_[6][1];

    const double f_interp_bd = f_interp(m1_b * m1_d);
    const double f_interp_ce = f_interp(m1_c * m1_e);

    C_L[22]  = 0.50 * m1_b * m1_c;
    C_L[23]  = -0.25 * m1_b * m1_c;
    C_L[52]  = 0.50 * m1_d * m1_e;
    C_L[53]  = -0.25 * m1_d * m1_e;

    C_L[132] = +0.25 * f_interp_ce * m1_b;
    C_L[133] = -0.25 * f_interp_ce * m1_b;
    C_L[140] = -0.25 * f_interp_ce * m1_b;
    C_L[142] = +0.25 * f_interp_ce * m1_b;

    C_L[157] = 0.50 * m1_b * m1_e;
    C_L[158] = -0.25 * m1_b * m1_e;

    C_L[162] = +0.25 * f_interp_bd * m1_c;
    C_L[165] = -0.25 * f_interp_bd * m1_c;

    C_L[196] = +0.25 * f_interp_bd * m1_e;
    C_L[198] = -0.25 * f_interp_bd * m1_e;

    C_L[204] = -0.25 * f_interp_bd * m1_c;
    C_L[208] = +0.25 * f_interp_bd * m1_c;

    C_L[250] = -0.25 * f_interp_bd * m1_e;
    C_L[254] = +0.25 * f_interp_bd * m1_e;

    C_L[260] = 0.50 * m1_c * m1_d;
    C_L[261] = -0.25 * m1_c * m1_d;

    C_L[275] = +0.25 * f_interp_ce * m1_d;
    C_L[276] = -0.25 * f_interp_ce * m1_d;
    C_L[281] = -0.25 * f_interp_ce * m1_d;
    C_L[283] = +0.25 * f_interp_ce * m1_d;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS7(std::vector<double>& C_L) const {
    // OSS7 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m2_a = config_fon_p_[7][0];
    const double m2_e = config_fon_q_[7][0];
    const double m2_b = config_fon_p_[7][1];
    const double m2_f = config_fon_q_[7][1];

    const double f_interp_ae = f_interp(m2_a * m2_e);
    const double f_interp_bf = f_interp(m2_b * m2_f);

    C_L[8]   = 0.50 * m2_a * m2_b;
    C_L[9]   = -0.25 * m2_a * m2_b;
    C_L[66]  = -0.25 * m2_e * m2_f;
    C_L[67]  = 0.50 * m2_e * m2_f;

    C_L[77]  = -0.25 * f_interp_bf * m2_a;
    C_L[78]  = +0.25 * f_interp_bf * m2_a;
    C_L[82]  = -0.25 * f_interp_bf * m2_a;
    C_L[83]  = +0.25 * f_interp_bf * m2_a;

    C_L[115] = -0.25 * m2_a * m2_f;
    C_L[120] = 0.50 * m2_a * m2_f;

    C_L[130] = -0.25 * f_interp_ae * m2_b;
    C_L[131] = +0.25 * f_interp_ae * m2_b;
    C_L[135] = -0.25 * f_interp_ae * m2_b;
    C_L[136] = +0.25 * f_interp_ae * m2_b;

    C_L[279] = +0.25 * f_interp_ae * m2_f;
    C_L[280] = -0.25 * f_interp_ae * m2_f;
    C_L[285] = +0.25 * f_interp_ae * m2_f;
    C_L[286] = -0.25 * f_interp_ae * m2_f;

    C_L[298] = -0.25 * m2_b * m2_e;
    C_L[302] = 0.50 * m2_b * m2_e;

    C_L[332] = -0.25 * f_interp_bf * m2_e;
    C_L[333] = +0.25 * f_interp_bf * m2_e;
    C_L[338] = -0.25 * f_interp_bf * m2_e;
    C_L[339] = +0.25 * f_interp_bf * m2_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS8(std::vector<double>& C_L) const {
    // OSS8 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m2_a = config_fon_p_[8][0];
    const double m2_e = config_fon_q_[8][0];
    const double m2_c = config_fon_p_[8][1];
    const double m2_d = config_fon_q_[8][1];

    const double f_interp_ae = f_interp(m2_a * m2_e);
    const double f_interp_cd = f_interp(m2_c * m2_d);

    C_L[32]  = +0.25 * f_interp_ae * m2_c;
    C_L[33]  = -0.25 * f_interp_ae * m2_c;

    C_L[35]  = +0.25 * f_interp_ae * m2_d;
    C_L[36]  = -0.25 * f_interp_ae * m2_d;

    C_L[39]  = +0.25 * f_interp_ae * m2_c;

    C_L[42]  = +0.25 * f_interp_ae * m2_d;

    C_L[74]  = 0.50 * m2_a * m2_c;
    C_L[75]  = -0.25 * m2_a * m2_c;

    C_L[76]  = +0.25 * f_interp_cd * m2_a;
    C_L[77]  = -0.25 * f_interp_cd * m2_a;
    C_L[82]  = -0.25 * f_interp_cd * m2_a;
    C_L[85]  = +0.25 * f_interp_cd * m2_a;

    C_L[91]  = 0.50 * m2_a * m2_d;
    C_L[92]  = -0.25 * m2_a * m2_d;

    C_L[210] = -0.25 * f_interp_ae * m2_c;

    C_L[249] = -0.25 * f_interp_ae * m2_d;

    C_L[326] = 0.50 * m2_c * m2_e;
    C_L[327] = -0.25 * m2_c * m2_e;

    C_L[331] = +0.25 * f_interp_cd * m2_e;
    C_L[332] = -0.25 * f_interp_cd * m2_e;
    C_L[338] = -0.25 * f_interp_cd * m2_e;
    C_L[340] = +0.25 * f_interp_cd * m2_e;

    C_L[343] = 0.50 * m2_d * m2_e;
    C_L[344] = -0.25 * m2_d * m2_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS9(std::vector<double>& C_L) const {
    // OSS9 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m2_b = config_fon_p_[9][0];
    const double m2_f = config_fon_q_[9][0];
    const double m2_c = config_fon_p_[9][1];
    const double m2_d = config_fon_q_[9][1];

    const double f_interp_bf = f_interp(m2_b * m2_f);
    const double f_interp_cd = f_interp(m2_c * m2_d);

    C_L[33]  = -0.25 * f_interp_bf * m2_c;
    C_L[34]  = +0.25 * f_interp_bf * m2_c;

    C_L[36]  = -0.25 * f_interp_bf * m2_d;
    C_L[37]  = +0.25 * f_interp_bf * m2_d;

    C_L[40]  = +0.25 * f_interp_bf * m2_c;

    C_L[43]  = +0.25 * f_interp_bf * m2_d;

    C_L[127] = 0.50 * m2_b * m2_c;
    C_L[128] = -0.25 * m2_b * m2_c;

    C_L[129] = +0.25 * f_interp_cd * m2_b;
    C_L[130] = -0.25 * f_interp_cd * m2_b;
    C_L[135] = -0.25 * f_interp_cd * m2_b;
    C_L[137] = +0.25 * f_interp_cd * m2_b;

    C_L[144] = 0.50 * m2_b * m2_d;
    C_L[145] = -0.25 * m2_b * m2_d;

    C_L[210] = -0.25 * f_interp_bf * m2_c;

    C_L[249] = -0.25 * f_interp_bf * m2_d;

    C_L[273] = -0.25 * m2_c * m2_f;
    C_L[274] = 0.50 * m2_c * m2_f;

    C_L[278] = +0.25 * f_interp_cd * m2_f;
    C_L[280] = -0.25 * f_interp_cd * m2_f;
    C_L[286] = -0.25 * f_interp_cd * m2_f;
    C_L[289] = +0.25 * f_interp_cd * m2_f;

    C_L[290] = -0.25 * m2_d * m2_f;
    C_L[291] = 0.50 * m2_d * m2_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS10(std::vector<double>& C_L) const {
    // OSS10 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m3_a = config_fon_p_[10][0];
    const double m3_e = config_fon_q_[10][0];
    const double m3_b = config_fon_p_[10][1];
    const double m3_d = config_fon_q_[10][1];

    const double f_interp_ae = f_interp(m3_a * m3_e);
    const double f_interp_bd = f_interp(m3_b * m3_d);

    C_L[70]  = 0.50 * m3_a * m3_b;
    C_L[71]  = -0.25 * m3_a * m3_b;

    C_L[76]  = +0.25 * f_interp_bd * m3_a;
    C_L[77]  = -0.25 * f_interp_bd * m3_a;
    C_L[83]  = +0.25 * f_interp_bd * m3_a;
    C_L[86]  = -0.25 * f_interp_bd * m3_a;

    C_L[110] = 0.50 * m3_a * m3_d;
    C_L[111] = -0.25 * m3_a * m3_d;

    C_L[132] = +0.25 * f_interp_ae * m3_b;
    C_L[133] = -0.25 * f_interp_ae * m3_b;
    C_L[141] = +0.25 * f_interp_ae * m3_b;
    C_L[143] = -0.25 * f_interp_ae * m3_b;

    C_L[275] = +0.25 * f_interp_ae * m3_d;
    C_L[276] = -0.25 * f_interp_ae * m3_d;
    C_L[282] = +0.25 * f_interp_ae * m3_d;
    C_L[284] = -0.25 * f_interp_ae * m3_d;

    C_L[307] = 0.50 * m3_b * m3_e;
    C_L[308] = -0.25 * m3_b * m3_e;

    C_L[331] = +0.25 * f_interp_bd * m3_e;
    C_L[332] = -0.25 * f_interp_bd * m3_e;
    C_L[339] = +0.25 * f_interp_bd * m3_e;
    C_L[341] = -0.25 * f_interp_bd * m3_e;

    C_L[347] = 0.50 * m3_d * m3_e;
    C_L[348] = -0.25 * m3_d * m3_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS11(std::vector<double>& C_L) const {
    // OSS11 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m3_a = config_fon_p_[11][0];
    const double m3_e = config_fon_q_[11][0];
    const double m3_c = config_fon_p_[11][1];
    const double m3_f = config_fon_q_[11][1];

    const double f_interp_ae = f_interp(m3_a * m3_e);
    const double f_interp_cf = f_interp(m3_c * m3_f);

    C_L[72]  = 0.50 * m3_a * m3_c;
    C_L[73]  = -0.25 * m3_a * m3_c;

    C_L[77]  = -0.25 * f_interp_cf * m3_a;
    C_L[78]  = +0.25 * f_interp_cf * m3_a;
    C_L[85]  = +0.25 * f_interp_cf * m3_a;
    C_L[86]  = -0.25 * f_interp_cf * m3_a;

    C_L[97]  = -0.25 * m3_a * m3_f;
    C_L[103] = 0.50 * m3_a * m3_f;

    C_L[163] = -0.25 * f_interp_ae * m3_c;
    C_L[164] = +0.25 * f_interp_ae * m3_c;

    C_L[200] = +0.25 * f_interp_ae * m3_f;
    C_L[201] = -0.25 * f_interp_ae * m3_f;

    C_L[202] = -0.25 * f_interp_ae * m3_c;
    C_L[203] = +0.25 * f_interp_ae * m3_c;

    C_L[252] = +0.25 * f_interp_ae * m3_f;
    C_L[253] = -0.25 * f_interp_ae * m3_f;

    C_L[315] = -0.25 * m3_c * m3_e;
    C_L[320] = 0.50 * m3_c * m3_e;

    C_L[332] = -0.25 * f_interp_cf * m3_e;
    C_L[333] = +0.25 * f_interp_cf * m3_e;
    C_L[340] = +0.25 * f_interp_cf * m3_e;
    C_L[341] = -0.25 * f_interp_cf * m3_e;

    C_L[345] = -0.25 * m3_e * m3_f;
    C_L[346] = 0.50 * m3_e * m3_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS12(std::vector<double>& C_L) const {
    // OSS12 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m3_b = config_fon_p_[12][0];
    const double m3_d = config_fon_q_[12][0];
    const double m3_c = config_fon_p_[12][1];
    const double m3_f = config_fon_q_[12][1];

    const double f_interp_bd = f_interp(m3_b * m3_d);
    const double f_interp_cf = f_interp(m3_c * m3_f);

    C_L[127] = 0.50 * m3_b * m3_c;
    C_L[128] = -0.25 * m3_b * m3_c;

    C_L[133] = -0.25 * f_interp_cf * m3_b;
    C_L[134] = +0.25 * f_interp_cf * m3_b;
    C_L[142] = +0.25 * f_interp_cf * m3_b;
    C_L[143] = -0.25 * f_interp_cf * m3_b;

    C_L[159] = -0.25 * m3_b * m3_f;
    C_L[160] = 0.50 * m3_b * m3_f;

    C_L[161] = +0.25 * f_interp_bd * m3_c;
    C_L[163] = -0.25 * f_interp_bd * m3_c;

    C_L[197] = +0.25 * f_interp_bd * m3_f;
    C_L[201] = -0.25 * f_interp_bd * m3_f;

    C_L[202] = -0.25 * f_interp_bd * m3_c;
    C_L[206] = +0.25 * f_interp_bd * m3_c;

    C_L[253] = -0.25 * f_interp_bd * m3_f;
    C_L[257] = +0.25 * f_interp_bd * m3_f;

    C_L[258] = 0.50 * m3_c * m3_d;
    C_L[259] = -0.25 * m3_c * m3_d;

    C_L[276] = -0.25 * f_interp_cf * m3_d;
    C_L[277] = +0.25 * f_interp_cf * m3_d;
    C_L[283] = +0.25 * f_interp_cf * m3_d;
    C_L[284] = -0.25 * f_interp_cf * m3_d;

    C_L[290] = -0.25 * m3_d * m3_f;
    C_L[291] = 0.50 * m3_d * m3_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS13(std::vector<double>& C_L) const {
    // OSS13 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m4_a = config_fon_p_[13][0];
    const double m4_d = config_fon_q_[13][0];
    const double m4_b = config_fon_p_[13][1];
    const double m4_f = config_fon_q_[13][1];

    const double f_interp_ad = f_interp(m4_a * m4_d);
    const double f_interp_bf = f_interp(m4_b * m4_f);

    C_L[68]  = 0.50 * m4_a * m4_b;
    C_L[69]  = -0.25 * m4_a * m4_b;

    C_L[80]  = -0.25 * f_interp_bf * m4_a;
    C_L[81]  = +0.25 * f_interp_bf * m4_a;
    C_L[87]  = -0.25 * f_interp_bf * m4_a;
    C_L[88]  = +0.25 * f_interp_bf * m4_a;

    C_L[123] = -0.25 * m4_a * m4_f;
    C_L[124] = 0.50 * m4_a * m4_f;

    C_L[129] = +0.25 * f_interp_ad * m4_b;
    C_L[130] = -0.25 * f_interp_ad * m4_b;
    C_L[136] = +0.25 * f_interp_ad * m4_b;
    C_L[138] = -0.25 * f_interp_ad * m4_b;

    C_L[278] = +0.25 * f_interp_ad * m4_f;
    C_L[280] = -0.25 * f_interp_ad * m4_f;
    C_L[285] = +0.25 * f_interp_ad * m4_f;
    C_L[288] = -0.25 * f_interp_ad * m4_f;

    C_L[294] = 0.50 * m4_b * m4_d;
    C_L[295] = -0.25 * m4_b * m4_d;

    C_L[329] = -0.25 * f_interp_bf * m4_d;
    C_L[330] = +0.25 * f_interp_bf * m4_d;
    C_L[334] = -0.25 * f_interp_bf * m4_d;
    C_L[335] = +0.25 * f_interp_bf * m4_d;

    C_L[349] = -0.25 * m4_d * m4_f;
    C_L[350] = 0.50 * m4_d * m4_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS14(std::vector<double>& C_L) const {
    // OSS14 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m4_a = config_fon_p_[14][0];
    const double m4_d = config_fon_q_[14][0];
    const double m4_c = config_fon_p_[14][1];
    const double m4_e = config_fon_q_[14][1];

    const double f_interp_ad = f_interp(m4_a * m4_d);
    const double f_interp_ce = f_interp(m4_c * m4_e);

    C_L[74]  = 0.50 * m4_a * m4_c;
    C_L[75]  = -0.25 * m4_a * m4_c;

    C_L[79]  = +0.25 * f_interp_ce * m4_a;
    C_L[80]  = -0.25 * f_interp_ce * m4_a;
    C_L[87]  = -0.25 * f_interp_ce * m4_a;
    C_L[89]  = +0.25 * f_interp_ce * m4_a;

    C_L[104] = 0.50 * m4_a * m4_e;
    C_L[105] = -0.25 * m4_a * m4_e;

    C_L[162] = +0.25 * f_interp_ad * m4_c;
    C_L[165] = -0.25 * f_interp_ad * m4_c;

    C_L[196] = +0.25 * f_interp_ad * m4_e;
    C_L[198] = -0.25 * f_interp_ad * m4_e;

    C_L[205] = +0.25 * f_interp_ad * m4_c;
    C_L[209] = -0.25 * f_interp_ad * m4_c;

    C_L[251] = +0.25 * f_interp_ad * m4_e;
    C_L[255] = -0.25 * f_interp_ad * m4_e;

    C_L[313] = 0.50 * m4_c * m4_d;
    C_L[314] = -0.25 * m4_c * m4_d;

    C_L[328] = +0.25 * f_interp_ce * m4_d;
    C_L[329] = -0.25 * f_interp_ce * m4_d;
    C_L[334] = -0.25 * f_interp_ce * m4_d;
    C_L[336] = +0.25 * f_interp_ce * m4_d;

    C_L[343] = 0.50 * m4_d * m4_e;
    C_L[344] = -0.25 * m4_d * m4_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS15(std::vector<double>& C_L) const {
    // OSS15 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m4_b = config_fon_p_[15][0];
    const double m4_f = config_fon_q_[15][0];
    const double m4_c = config_fon_p_[15][1];
    const double m4_e = config_fon_q_[15][1];

    const double f_interp_bf = f_interp(m4_b * m4_f);
    const double f_interp_ce = f_interp(m4_c * m4_e);

    C_L[125] = 0.50 * m4_b * m4_c;
    C_L[126] = -0.25 * m4_b * m4_c;

    C_L[130] = -0.25 * f_interp_ce * m4_b;
    C_L[131] = +0.25 * f_interp_ce * m4_b;
    C_L[137] = +0.25 * f_interp_ce * m4_b;
    C_L[138] = -0.25 * f_interp_ce * m4_b;

    C_L[146] = -0.25 * m4_b * m4_e;
    C_L[151] = 0.50 * m4_b * m4_e;

    C_L[165] = -0.25 * f_interp_bf * m4_c;
    C_L[166] = +0.25 * f_interp_bf * m4_c;

    C_L[198] = -0.25 * f_interp_bf * m4_e;
    C_L[199] = +0.25 * f_interp_bf * m4_e;

    C_L[208] = +0.25 * f_interp_bf * m4_c;
    C_L[209] = -0.25 * f_interp_bf * m4_c;

    C_L[254] = +0.25 * f_interp_bf * m4_e;
    C_L[255] = -0.25 * f_interp_bf * m4_e;

    C_L[266] = -0.25 * m4_c * m4_f;
    C_L[272] = 0.50 * m4_c * m4_f;

    C_L[279] = +0.25 * f_interp_ce * m4_f;
    C_L[280] = -0.25 * f_interp_ce * m4_f;
    C_L[288] = -0.25 * f_interp_ce * m4_f;
    C_L[289] = +0.25 * f_interp_ce * m4_f;

    C_L[292] = -0.25 * m4_e * m4_f;
    C_L[293] = 0.50 * m4_e * m4_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS16(std::vector<double>& C_L) const {
    // OSS16 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m5_a = config_fon_p_[16][0];
    const double m5_d = config_fon_q_[16][0];
    const double m5_b = config_fon_p_[16][1];
    const double m5_e = config_fon_q_[16][1];

    const double f_interp_ad = f_interp(m5_a * m5_d);
    const double f_interp_be = f_interp(m5_b * m5_e);

    C_L[24]  = +0.25 * f_interp_ad * m5_b;
    C_L[25]  = -0.25 * f_interp_ad * m5_b;
    C_L[28]  = +0.25 * f_interp_ad * m5_b;

    C_L[46]  = +0.25 * f_interp_ad * m5_e;
    C_L[47]  = -0.25 * f_interp_ad * m5_e;
    C_L[50]  = +0.25 * f_interp_ad * m5_e;

    C_L[70]  = 0.50 * m5_a * m5_b;
    C_L[71]  = -0.25 * m5_a * m5_b;

    C_L[79]  = +0.25 * f_interp_be * m5_a;
    C_L[80]  = -0.25 * f_interp_be * m5_a;
    C_L[88]  = +0.25 * f_interp_be * m5_a;
    C_L[90]  = -0.25 * f_interp_be * m5_a;

    C_L[121] = 0.50 * m5_a * m5_e;
    C_L[122] = -0.25 * m5_a * m5_e;

    C_L[139] = -0.25 * f_interp_ad * m5_b;

    C_L[287] = -0.25 * f_interp_ad * m5_e;

    C_L[296] = 0.50 * m5_b * m5_d;
    C_L[297] = -0.25 * m5_b * m5_d;

    C_L[328] = +0.25 * f_interp_be * m5_d;
    C_L[329] = -0.25 * f_interp_be * m5_d;
    C_L[335] = +0.25 * f_interp_be * m5_d;
    C_L[337] = -0.25 * f_interp_be * m5_d;

    C_L[347] = 0.50 * m5_d * m5_e;
    C_L[348] = -0.25 * m5_d * m5_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS17(std::vector<double>& C_L) const {
    // OSS17 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m5_a = config_fon_p_[17][0];
    const double m5_d = config_fon_q_[17][0];
    const double m5_c = config_fon_p_[17][1];
    const double m5_f = config_fon_q_[17][1];

    const double f_interp_ad = f_interp(m5_a * m5_d);
    const double f_interp_cf = f_interp(m5_c * m5_f);

    C_L[10]  = 0.50 * m5_a * m5_c;
    C_L[11]  = -0.25 * m5_a * m5_c;
    C_L[64]  = -0.25 * m5_d * m5_f;
    C_L[65]  = 0.50 * m5_d * m5_f;

    C_L[80]  = -0.25 * f_interp_cf * m5_a;
    C_L[81]  = +0.25 * f_interp_cf * m5_a;
    C_L[89]  = +0.25 * f_interp_cf * m5_a;
    C_L[90]  = -0.25 * f_interp_cf * m5_a;

    C_L[106] = -0.25 * m5_a * m5_f;
    C_L[107] = 0.50 * m5_a * m5_f;

    C_L[161] = +0.25 * f_interp_ad * m5_c;
    C_L[163] = -0.25 * f_interp_ad * m5_c;

    C_L[197] = +0.25 * f_interp_ad * m5_f;
    C_L[201] = -0.25 * f_interp_ad * m5_f;

    C_L[203] = +0.25 * f_interp_ad * m5_c;
    C_L[207] = -0.25 * f_interp_ad * m5_c;

    C_L[252] = +0.25 * f_interp_ad * m5_f;
    C_L[256] = -0.25 * f_interp_ad * m5_f;

    C_L[311] = 0.50 * m5_c * m5_d;
    C_L[312] = -0.25 * m5_c * m5_d;

    C_L[329] = -0.25 * f_interp_cf * m5_d;
    C_L[330] = +0.25 * f_interp_cf * m5_d;
    C_L[336] = +0.25 * f_interp_cf * m5_d;
    C_L[337] = -0.25 * f_interp_cf * m5_d;
}

void REKS66_Spin0_4SA_27SI::compute_weights_OSS18(std::vector<double>& C_L) const {
    // OSS18 (Open-Shell Singlet) weighting factors.
    // Uses per-config FON member variables

    C_L.assign(n_microstates(), 0.0);

    const double m5_b = config_fon_p_[18][0];
    const double m5_e = config_fon_q_[18][0];
    const double m5_c = config_fon_p_[18][1];
    const double m5_f = config_fon_q_[18][1];

    const double f_interp_be = f_interp(m5_b * m5_e);
    const double f_interp_cf = f_interp(m5_c * m5_f);

    C_L[25]  = -0.25 * f_interp_cf * m5_b;
    C_L[26]  = +0.25 * f_interp_cf * m5_b;
    C_L[29]  = +0.25 * f_interp_cf * m5_b;

    C_L[47]  = -0.25 * f_interp_cf * m5_e;
    C_L[48]  = +0.25 * f_interp_cf * m5_e;
    C_L[51]  = +0.25 * f_interp_cf * m5_e;

    C_L[125] = 0.50 * m5_b * m5_c;
    C_L[126] = -0.25 * m5_b * m5_c;

    C_L[139] = -0.25 * f_interp_cf * m5_b;

    C_L[150] = -0.25 * m5_b * m5_f;
    C_L[156] = 0.50 * m5_b * m5_f;

    C_L[163] = -0.25 * f_interp_be * m5_c;
    C_L[164] = +0.25 * f_interp_be * m5_c;

    C_L[200] = +0.25 * f_interp_be * m5_f;
    C_L[201] = -0.25 * f_interp_be * m5_f;

    C_L[206] = +0.25 * f_interp_be * m5_c;
    C_L[207] = -0.25 * f_interp_be * m5_c;

    C_L[256] = -0.25 * f_interp_be * m5_f;
    C_L[257] = +0.25 * f_interp_be * m5_f;

    C_L[262] = -0.25 * m5_c * m5_e;
    C_L[267] = 0.50 * m5_c * m5_e;

    C_L[287] = -0.25 * f_interp_cf * m5_e;

    C_L[292] = -0.25 * m5_e * m5_f;
    C_L[293] = 0.50 * m5_e * m5_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.
    // PPS with a<->b swapped, f sign flipped.
    // Source: SSR generator Step 10 diagonal, S=0 Ms=0, DES config

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_f = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_e = pairs_[1].fon_q;
    const double n0_c = pairs_[2].fon_p;
    const double n0_d = pairs_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.12 * n0_a * n0_b * n0_d;
    C_L[1]  = 0.12 * n0_a * n0_b * n0_c;
    C_L[2]  = 0.12 * n0_a * n0_d * n0_e;
    C_L[3]  = 0.12 * n0_a * n0_c * n0_e;
    C_L[4]  = 0.12 * n0_b * n0_d * n0_f;
    C_L[5]  = 0.12 * n0_b * n0_c * n0_f;
    C_L[6]  = 0.12 * n0_d * n0_e * n0_f;
    C_L[7]  = 0.12 * n0_c * n0_e * n0_f;

    C_L[8]  = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[9]  = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[10] = -0.25 * f_interp_be * n0_a * n0_d;
    C_L[11] = +0.25 * f_interp_be * n0_a * n0_d;

    C_L[18] = -0.25 * f_interp_be * n0_a * n0_c;
    C_L[19] = +0.25 * f_interp_be * n0_a * n0_c;

    C_L[20] = -0.25 * f_interp_cd * n0_a * n0_e;
    C_L[21] = +0.25 * f_interp_cd * n0_a * n0_e;

    C_L[22] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[23] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[30] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[31] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[44] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[45] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[52] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[53] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[54] = -0.25 * f_interp_cd * n0_b * n0_f;
    C_L[55] = +0.25 * f_interp_cd * n0_b * n0_f;

    C_L[56] = +0.25 * f_interp_be * n0_d * n0_f;
    C_L[57] = -0.25 * f_interp_be * n0_d * n0_f;

    C_L[64] = +0.25 * f_interp_be * n0_c * n0_f;
    C_L[65] = -0.25 * f_interp_be * n0_c * n0_f;

    C_L[66] = -0.25 * f_interp_cd * n0_e * n0_f;
    C_L[67] = +0.25 * f_interp_cd * n0_e * n0_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2 (Doubly Excited Singlet) weighting factors.
    // PPS with a<->b swapped, f sign flipped.
    // Source: SSR generator Step 10 diagonal, S=0 Ms=0, DES config

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_f = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_e = pairs_[1].fon_q;
    const double n0_c = pairs_[2].fon_p;
    const double n0_d = pairs_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.12 * n0_a * n0_c * n0_e;
    C_L[1]  = 0.12 * n0_a * n0_d * n0_e;
    C_L[2]  = 0.12 * n0_a * n0_b * n0_c;
    C_L[3]  = 0.12 * n0_a * n0_b * n0_d;
    C_L[4]  = 0.12 * n0_c * n0_e * n0_f;
    C_L[5]  = 0.12 * n0_d * n0_e * n0_f;
    C_L[6]  = 0.12 * n0_b * n0_c * n0_f;
    C_L[7]  = 0.12 * n0_b * n0_d * n0_f;

    C_L[8]  = -0.25 * f_interp_cd * n0_a * n0_e;
    C_L[9]  = +0.25 * f_interp_cd * n0_a * n0_e;

    C_L[10] = +0.25 * f_interp_be * n0_a * n0_c;
    C_L[11] = -0.25 * f_interp_be * n0_a * n0_c;

    C_L[18] = +0.25 * f_interp_be * n0_a * n0_d;
    C_L[19] = -0.25 * f_interp_be * n0_a * n0_d;

    C_L[20] = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[21] = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[22] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[23] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[30] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[31] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[44] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[45] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[52] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[53] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[54] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[55] = -0.25 * f_interp_cd * n0_e * n0_f;

    C_L[56] = -0.25 * f_interp_be * n0_c * n0_f;
    C_L[57] = +0.25 * f_interp_be * n0_c * n0_f;

    C_L[64] = -0.25 * f_interp_be * n0_d * n0_f;
    C_L[65] = +0.25 * f_interp_be * n0_d * n0_f;

    C_L[66] = +0.25 * f_interp_cd * n0_b * n0_f;
    C_L[67] = -0.25 * f_interp_cd * n0_b * n0_f;
}

void REKS66_Spin0_4SA_27SI::compute_weights_DES3(std::vector<double>& C_L) const {
    // DES3 (Doubly Excited Singlet) weighting factors.
    // PPS with a<->b swapped, f sign flipped.
    // Source: SSR generator Step 10 diagonal, S=0 Ms=0, DES config

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_f = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_e = pairs_[1].fon_q;
    const double n0_c = pairs_[2].fon_p;
    const double n0_d = pairs_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0]  = 0.12 * n0_b * n0_c * n0_f;
    C_L[1]  = 0.12 * n0_b * n0_d * n0_f;
    C_L[2]  = 0.12 * n0_c * n0_e * n0_f;
    C_L[3]  = 0.12 * n0_d * n0_e * n0_f;
    C_L[4]  = 0.12 * n0_a * n0_b * n0_c;
    C_L[5]  = 0.12 * n0_a * n0_b * n0_d;
    C_L[6]  = 0.12 * n0_a * n0_c * n0_e;
    C_L[7]  = 0.12 * n0_a * n0_d * n0_e;

    C_L[8]  = -0.25 * f_interp_cd * n0_b * n0_f;
    C_L[9]  = +0.25 * f_interp_cd * n0_b * n0_f;

    C_L[10] = -0.25 * f_interp_be * n0_c * n0_f;
    C_L[11] = +0.25 * f_interp_be * n0_c * n0_f;

    C_L[18] = -0.25 * f_interp_be * n0_d * n0_f;
    C_L[19] = +0.25 * f_interp_be * n0_d * n0_f;

    C_L[20] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[21] = -0.25 * f_interp_cd * n0_e * n0_f;

    C_L[22] = +0.25 * f_interp_af * n0_b * n0_c;
    C_L[23] = -0.25 * f_interp_af * n0_b * n0_c;

    C_L[30] = +0.25 * f_interp_af * n0_b * n0_d;
    C_L[31] = -0.25 * f_interp_af * n0_b * n0_d;

    C_L[44] = +0.25 * f_interp_af * n0_c * n0_e;
    C_L[45] = -0.25 * f_interp_af * n0_c * n0_e;

    C_L[52] = +0.25 * f_interp_af * n0_d * n0_e;
    C_L[53] = -0.25 * f_interp_af * n0_d * n0_e;

    C_L[54] = +0.25 * f_interp_cd * n0_a * n0_b;
    C_L[55] = -0.25 * f_interp_cd * n0_a * n0_b;

    C_L[56] = +0.25 * f_interp_be * n0_a * n0_c;
    C_L[57] = -0.25 * f_interp_be * n0_a * n0_c;

    C_L[64] = +0.25 * f_interp_be * n0_a * n0_d;
    C_L[65] = -0.25 * f_interp_be * n0_a * n0_d;

    C_L[66] = +0.25 * f_interp_cd * n0_a * n0_e;
    C_L[67] = -0.25 * f_interp_cd * n0_a * n0_e;
}

void REKS66_Spin0_4SA_27SI::compute_weights_TOSS_SPS1_0(std::vector<double>& C_L) const {
    // TOSS_SPS1_0 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[169] = -0.25;
    C_L[171] = -0.25;
    C_L[172] = 1.00;
    C_L[173] = -0.25;
    C_L[182] = -0.25;
    C_L[183] = 1.00;
    C_L[184] = -0.25;
    C_L[189] = -0.25;
    C_L[216] = -0.25;
    C_L[221] = 1.00;
    C_L[222] = -0.25;
    C_L[223] = -0.25;
    C_L[235] = 1.00;
    C_L[236] = -0.25;
    C_L[237] = -0.25;
    C_L[241] = -0.25;
}

void REKS66_Spin0_4SA_27SI::compute_weights_TOSS_SPS1_1(std::vector<double>& C_L) const {
    // TOSS_SPS1_1 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[169] = -0.25;
    C_L[171] = -0.25;
    C_L[172] = 0.33;
    C_L[173] = -0.08;
    C_L[182] = -0.25;
    C_L[183] = 0.33;
    C_L[184] = -0.08;
    C_L[187] = 1.33;
    C_L[188] = -0.33;
    C_L[189] = -0.25;
    C_L[216] = -0.25;
    C_L[217] = 1.33;
    C_L[218] = -0.33;
    C_L[221] = 0.33;
    C_L[222] = -0.08;
    C_L[223] = -0.25;
    C_L[235] = 0.33;
    C_L[236] = -0.08;
    C_L[237] = -0.25;
    C_L[241] = -0.25;
}

void REKS66_Spin0_4SA_27SI::compute_weights_TOSS_SPS1_2(std::vector<double>& C_L) const {
    // TOSS_SPS1_2 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[169] = -0.08;
    C_L[171] = -0.25;
    C_L[172] = 0.33;
    C_L[173] = -0.25;
    C_L[182] = -0.25;
    C_L[183] = 0.33;
    C_L[184] = -0.25;
    C_L[189] = -0.08;
    C_L[216] = -0.08;
    C_L[218] = -0.33;
    C_L[221] = 0.33;
    C_L[222] = -0.25;
    C_L[223] = -0.25;
    C_L[224] = 1.33;
    C_L[235] = 0.33;
    C_L[236] = -0.25;
    C_L[237] = -0.25;
    C_L[238] = 1.33;
    C_L[241] = -0.08;
    C_L[243] = -0.33;
}

void REKS66_Spin0_4SA_27SI::compute_weights_TOSS_SPS1_3(std::vector<double>& C_L) const {
    // TOSS_SPS1_3 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[169] = -0.08;
    C_L[171] = -0.14;
    C_L[172] = 0.11;
    C_L[173] = -0.31;
    C_L[182] = -0.14;
    C_L[183] = 0.11;
    C_L[184] = -0.31;
    C_L[187] = 0.44;
    C_L[188] = -0.33;
    C_L[189] = -0.31;
    C_L[190] = 1.78;
    C_L[216] = -0.31;
    C_L[217] = 0.44;
    C_L[218] = -0.22;
    C_L[221] = 0.11;
    C_L[222] = -0.08;
    C_L[223] = -0.14;
    C_L[224] = 0.44;
    C_L[235] = 0.11;
    C_L[236] = -0.08;
    C_L[237] = -0.14;
    C_L[238] = 0.44;
    C_L[241] = -0.08;
    C_L[243] = -0.33;
}

void REKS66_Spin0_4SA_27SI::compute_weights_TOSS_SPS1_4(std::vector<double>& C_L) const {
    // TOSS_SPS1_4 (Triplet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[169] = -0.33;
    C_L[171] = -0.11;
    C_L[172] = 0.22;
    C_L[173] = -0.11;
    C_L[182] = -0.11;
    C_L[183] = 0.22;
    C_L[184] = -0.11;
    C_L[187] = 0.22;
    C_L[188] = -0.33;
    C_L[189] = -0.11;
    C_L[190] = 0.22;
    C_L[216] = -0.11;
    C_L[217] = 0.22;
    C_L[218] = -0.11;
    C_L[221] = 0.22;
    C_L[222] = -0.33;
    C_L[223] = -0.11;
    C_L[224] = 0.22;
    C_L[235] = 0.22;
    C_L[236] = -0.33;
    C_L[237] = -0.11;
    C_L[238] = 0.22;
    C_L[241] = -0.33;
    C_L[242] = 2.00;
    C_L[243] = -0.33;
}

// ============================================================================
// Per-config FON Derivatives Dispatch
// ============================================================================

bool REKS66_Spin0_4SA_27SI::compute_config_fon_derivs(int K, int j,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 1:
            if (j == 0) { compute_weight_derivs_OSS1_oss_fon_af(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS1_oss_fon_be(dC, d2C); return true; }
            return false;
        case 2:
            if (j == 0) { compute_weight_derivs_OSS2_oss_fon_af(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS2_oss_fon_cd(dC, d2C); return true; }
            return false;
        case 3:
            if (j == 0) { compute_weight_derivs_OSS3_oss_fon_be(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS3_oss_fon_cd(dC, d2C); return true; }
            return false;
        case 4:
            if (j == 0) { compute_weight_derivs_OSS4_oss_fon_af(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS4_oss_fon_bd(dC, d2C); return true; }
            return false;
        case 5:
            if (j == 0) { compute_weight_derivs_OSS5_oss_fon_af(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS5_oss_fon_ce(dC, d2C); return true; }
            return false;
        case 6:
            if (j == 0) { compute_weight_derivs_OSS6_oss_fon_bd(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS6_oss_fon_ce(dC, d2C); return true; }
            return false;
        case 7:
            if (j == 0) { compute_weight_derivs_OSS7_oss_fon_ae(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS7_oss_fon_bf(dC, d2C); return true; }
            return false;
        case 8:
            if (j == 0) { compute_weight_derivs_OSS8_oss_fon_ae(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS8_oss_fon_cd(dC, d2C); return true; }
            return false;
        case 9:
            if (j == 0) { compute_weight_derivs_OSS9_oss_fon_bf(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS9_oss_fon_cd(dC, d2C); return true; }
            return false;
        case 10:
            if (j == 0) { compute_weight_derivs_OSS10_oss_fon_ae(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS10_oss_fon_bd(dC, d2C); return true; }
            return false;
        case 11:
            if (j == 0) { compute_weight_derivs_OSS11_oss_fon_ae(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS11_oss_fon_cf(dC, d2C); return true; }
            return false;
        case 12:
            if (j == 0) { compute_weight_derivs_OSS12_oss_fon_bd(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS12_oss_fon_cf(dC, d2C); return true; }
            return false;
        case 13:
            if (j == 0) { compute_weight_derivs_OSS13_oss_fon_ad(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS13_oss_fon_bf(dC, d2C); return true; }
            return false;
        case 14:
            if (j == 0) { compute_weight_derivs_OSS14_oss_fon_ad(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS14_oss_fon_ce(dC, d2C); return true; }
            return false;
        case 15:
            if (j == 0) { compute_weight_derivs_OSS15_oss_fon_bf(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS15_oss_fon_ce(dC, d2C); return true; }
            return false;
        case 16:
            if (j == 0) { compute_weight_derivs_OSS16_oss_fon_ad(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS16_oss_fon_be(dC, d2C); return true; }
            return false;
        case 17:
            if (j == 0) { compute_weight_derivs_OSS17_oss_fon_ad(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS17_oss_fon_cf(dC, d2C); return true; }
            return false;
        case 18:
            if (j == 0) { compute_weight_derivs_OSS18_oss_fon_be(dC, d2C); return true; }
            if (j == 1) { compute_weight_derivs_OSS18_oss_fon_cf(dC, d2C); return true; }
            return false;
        default: return false;
    }
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS4_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m'_a
    // (a,f) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = config_fon_p_[4][0];
    const double m1_f = config_fon_q_[4][0];

    // x = m'_a * m'_f, dx/dm'_a = m'_f - m'_a (since m'_f = 2 - m'_a)
    const double x = m1_a * m1_f;
    const double dx = m1_f - m1_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[12] = +0.250000;
    dC_dfon[13] = -0.250000;
    dC_dfon[16] = +0.250000;
    dC_dfon[58] = -0.250000;
    dC_dfon[60] = +0.250000;
    dC_dfon[61] = -0.250000;
    dC_dfon[68] = +0.5;
    dC_dfon[69] = -0.250000;
    dC_dfon[84] = -0.250000;
    dC_dfon[108] = +0.5;
    dC_dfon[109] = -0.250000;
    dC_dfon[309] = +0.250000;
    dC_dfon[310] = -0.5;
    dC_dfon[342] = +0.250000;
    dC_dfon[349] = +0.250000;
    dC_dfon[350] = -0.5;

    dC_dfon[133]  = -0.250000 * dF;
    d2C_dfon2[133]  = -0.250000 * d2F;
    dC_dfon[134]  = +0.250000 * dF;
    d2C_dfon2[134]  = +0.250000 * d2F;
    dC_dfon[140]  = -0.250000 * dF;
    d2C_dfon2[140]  = -0.250000 * d2F;
    dC_dfon[141]  = +0.250000 * dF;
    d2C_dfon2[141]  = +0.250000 * d2F;
    dC_dfon[276]  = -0.250000 * dF;
    d2C_dfon2[276]  = -0.250000 * d2F;
    dC_dfon[277]  = +0.250000 * dF;
    d2C_dfon2[277]  = +0.250000 * d2F;
    dC_dfon[281]  = -0.250000 * dF;
    d2C_dfon2[281]  = -0.250000 * d2F;
    dC_dfon[282]  = +0.250000 * dF;
    d2C_dfon2[282]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS4_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m'_b
    // (b,d) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = config_fon_p_[4][1];
    const double m1_d = config_fon_q_[4][1];

    // x = m'_b * m'_d, dx/dm'_b = m'_d - m'_b (since m'_d = 2 - m'_b)
    const double x = m1_b * m1_d;
    const double dx = m1_d - m1_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[68] = +0.5;
    dC_dfon[69] = -0.250000;
    dC_dfon[108] = -0.5;
    dC_dfon[109] = +0.250000;
    dC_dfon[133] = -0.250000;
    dC_dfon[134] = +0.250000;
    dC_dfon[140] = -0.250000;
    dC_dfon[141] = +0.250000;
    dC_dfon[276] = +0.250000;
    dC_dfon[277] = -0.250000;
    dC_dfon[281] = +0.250000;
    dC_dfon[282] = -0.250000;
    dC_dfon[309] = -0.250000;
    dC_dfon[310] = +0.5;
    dC_dfon[349] = +0.250000;
    dC_dfon[350] = -0.5;

    dC_dfon[12]  = +0.250000 * dF;
    d2C_dfon2[12]  = +0.250000 * d2F;
    dC_dfon[13]  = -0.250000 * dF;
    d2C_dfon2[13]  = -0.250000 * d2F;
    dC_dfon[16]  = +0.250000 * dF;
    d2C_dfon2[16]  = +0.250000 * d2F;
    dC_dfon[58]  = +0.250000 * dF;
    d2C_dfon2[58]  = +0.250000 * d2F;
    dC_dfon[60]  = -0.250000 * dF;
    d2C_dfon2[60]  = -0.250000 * d2F;
    dC_dfon[61]  = +0.250000 * dF;
    d2C_dfon2[61]  = +0.250000 * d2F;
    dC_dfon[84]  = -0.250000 * dF;
    d2C_dfon2[84]  = -0.250000 * d2F;
    dC_dfon[342]  = -0.250000 * dF;
    d2C_dfon2[342]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS5_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS5 weight derivatives w.r.t. m'_a
    // (a,f) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = config_fon_p_[5][0];
    const double m1_f = config_fon_q_[5][0];

    // x = m'_a * m'_f, dx/dm'_a = m'_f - m'_a (since m'_f = 2 - m'_a)
    const double x = m1_a * m1_f;
    const double dx = m1_f - m1_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[13] = -0.250000;
    dC_dfon[14] = +0.250000;
    dC_dfon[17] = +0.250000;
    dC_dfon[59] = -0.250000;
    dC_dfon[60] = +0.250000;
    dC_dfon[63] = -0.250000;
    dC_dfon[72] = +0.5;
    dC_dfon[73] = -0.250000;
    dC_dfon[84] = -0.250000;
    dC_dfon[93] = -0.250000;
    dC_dfon[98] = +0.5;
    dC_dfon[319] = +0.250000;
    dC_dfon[325] = -0.5;
    dC_dfon[342] = +0.250000;
    dC_dfon[345] = +0.250000;
    dC_dfon[346] = -0.5;

    dC_dfon[165]  = -0.250000 * dF;
    d2C_dfon2[165]  = -0.250000 * d2F;
    dC_dfon[166]  = +0.250000 * dF;
    d2C_dfon2[166]  = +0.250000 * d2F;
    dC_dfon[198]  = -0.250000 * dF;
    d2C_dfon2[198]  = -0.250000 * d2F;
    dC_dfon[199]  = +0.250000 * dF;
    d2C_dfon2[199]  = +0.250000 * d2F;
    dC_dfon[204]  = -0.250000 * dF;
    d2C_dfon2[204]  = -0.250000 * d2F;
    dC_dfon[205]  = +0.250000 * dF;
    d2C_dfon2[205]  = +0.250000 * d2F;
    dC_dfon[250]  = -0.250000 * dF;
    d2C_dfon2[250]  = -0.250000 * d2F;
    dC_dfon[251]  = +0.250000 * dF;
    d2C_dfon2[251]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS5_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS5 weight derivatives w.r.t. m'_c
    // (c,e) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_c = config_fon_p_[5][1];
    const double m1_e = config_fon_q_[5][1];

    // x = m'_c * m'_e, dx/dm'_c = m'_e - m'_c (since m'_e = 2 - m'_c)
    const double x = m1_c * m1_e;
    const double dx = m1_e - m1_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[72] = +0.5;
    dC_dfon[73] = -0.250000;
    dC_dfon[93] = +0.250000;
    dC_dfon[98] = -0.5;
    dC_dfon[165] = -0.250000;
    dC_dfon[166] = +0.250000;
    dC_dfon[198] = +0.250000;
    dC_dfon[199] = -0.250000;
    dC_dfon[204] = -0.250000;
    dC_dfon[205] = +0.250000;
    dC_dfon[250] = +0.250000;
    dC_dfon[251] = -0.250000;
    dC_dfon[319] = -0.250000;
    dC_dfon[325] = +0.5;
    dC_dfon[345] = +0.250000;
    dC_dfon[346] = -0.5;

    dC_dfon[13]  = -0.250000 * dF;
    d2C_dfon2[13]  = -0.250000 * d2F;
    dC_dfon[14]  = +0.250000 * dF;
    d2C_dfon2[14]  = +0.250000 * d2F;
    dC_dfon[17]  = +0.250000 * dF;
    d2C_dfon2[17]  = +0.250000 * d2F;
    dC_dfon[59]  = +0.250000 * dF;
    d2C_dfon2[59]  = +0.250000 * d2F;
    dC_dfon[60]  = -0.250000 * dF;
    d2C_dfon2[60]  = -0.250000 * d2F;
    dC_dfon[63]  = +0.250000 * dF;
    d2C_dfon2[63]  = +0.250000 * d2F;
    dC_dfon[84]  = -0.250000 * dF;
    d2C_dfon2[84]  = -0.250000 * d2F;
    dC_dfon[342]  = -0.250000 * dF;
    d2C_dfon2[342]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS6_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS6 weight derivatives w.r.t. m'_b
    // (b,d) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = config_fon_p_[6][0];
    const double m1_d = config_fon_q_[6][0];

    // x = m'_b * m'_d, dx/dm'_b = m'_d - m'_b (since m'_d = 2 - m'_b)
    const double x = m1_b * m1_d;
    const double dx = m1_d - m1_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[22] = +0.5;
    dC_dfon[23] = -0.250000;
    dC_dfon[52] = -0.5;
    dC_dfon[53] = +0.250000;
    dC_dfon[132] = +0.250000;
    dC_dfon[133] = -0.250000;
    dC_dfon[140] = -0.250000;
    dC_dfon[142] = +0.250000;
    dC_dfon[157] = +0.5;
    dC_dfon[158] = -0.250000;
    dC_dfon[260] = -0.5;
    dC_dfon[261] = +0.250000;
    dC_dfon[275] = -0.250000;
    dC_dfon[276] = +0.250000;
    dC_dfon[281] = +0.250000;
    dC_dfon[283] = -0.250000;

    dC_dfon[162]  = +0.250000 * dF;
    d2C_dfon2[162]  = +0.250000 * d2F;
    dC_dfon[165]  = -0.250000 * dF;
    d2C_dfon2[165]  = -0.250000 * d2F;
    dC_dfon[196]  = +0.250000 * dF;
    d2C_dfon2[196]  = +0.250000 * d2F;
    dC_dfon[198]  = -0.250000 * dF;
    d2C_dfon2[198]  = -0.250000 * d2F;
    dC_dfon[204]  = -0.250000 * dF;
    d2C_dfon2[204]  = -0.250000 * d2F;
    dC_dfon[208]  = +0.250000 * dF;
    d2C_dfon2[208]  = +0.250000 * d2F;
    dC_dfon[250]  = -0.250000 * dF;
    d2C_dfon2[250]  = -0.250000 * d2F;
    dC_dfon[254]  = +0.250000 * dF;
    d2C_dfon2[254]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS6_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS6 weight derivatives w.r.t. m'_c
    // (c,e) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_c = config_fon_p_[6][1];
    const double m1_e = config_fon_q_[6][1];

    // x = m'_c * m'_e, dx/dm'_c = m'_e - m'_c (since m'_e = 2 - m'_c)
    const double x = m1_c * m1_e;
    const double dx = m1_e - m1_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[22] = +0.5;
    dC_dfon[23] = -0.250000;
    dC_dfon[52] = -0.5;
    dC_dfon[53] = +0.250000;
    dC_dfon[157] = -0.5;
    dC_dfon[158] = +0.250000;
    dC_dfon[162] = +0.250000;
    dC_dfon[165] = -0.250000;
    dC_dfon[196] = -0.250000;
    dC_dfon[198] = +0.250000;
    dC_dfon[204] = -0.250000;
    dC_dfon[208] = +0.250000;
    dC_dfon[250] = +0.250000;
    dC_dfon[254] = -0.250000;
    dC_dfon[260] = +0.5;
    dC_dfon[261] = -0.250000;

    dC_dfon[132]  = +0.250000 * dF;
    d2C_dfon2[132]  = +0.250000 * d2F;
    dC_dfon[133]  = -0.250000 * dF;
    d2C_dfon2[133]  = -0.250000 * d2F;
    dC_dfon[140]  = -0.250000 * dF;
    d2C_dfon2[140]  = -0.250000 * d2F;
    dC_dfon[142]  = +0.250000 * dF;
    d2C_dfon2[142]  = +0.250000 * d2F;
    dC_dfon[275]  = +0.250000 * dF;
    d2C_dfon2[275]  = +0.250000 * d2F;
    dC_dfon[276]  = -0.250000 * dF;
    d2C_dfon2[276]  = -0.250000 * d2F;
    dC_dfon[281]  = -0.250000 * dF;
    d2C_dfon2[281]  = -0.250000 * d2F;
    dC_dfon[283]  = +0.250000 * dF;
    d2C_dfon2[283]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS7_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS7 weight derivatives w.r.t. m'_a
    // (a,e) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = config_fon_p_[7][0];
    const double m2_e = config_fon_q_[7][0];

    // x = m'_a * m'_e, dx/dm'_a = m'_e - m'_a (since m'_e = 2 - m'_a)
    const double x = m2_a * m2_e;
    const double dx = m2_e - m2_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[8] = +0.5;
    dC_dfon[9] = -0.250000;
    dC_dfon[66] = +0.250000;
    dC_dfon[67] = -0.5;
    dC_dfon[77] = -0.250000;
    dC_dfon[78] = +0.250000;
    dC_dfon[82] = -0.250000;
    dC_dfon[83] = +0.250000;
    dC_dfon[115] = -0.250000;
    dC_dfon[120] = +0.5;
    dC_dfon[298] = +0.250000;
    dC_dfon[302] = -0.5;
    dC_dfon[332] = +0.250000;
    dC_dfon[333] = -0.250000;
    dC_dfon[338] = +0.250000;
    dC_dfon[339] = -0.250000;

    dC_dfon[130]  = -0.250000 * dF;
    d2C_dfon2[130]  = -0.250000 * d2F;
    dC_dfon[131]  = +0.250000 * dF;
    d2C_dfon2[131]  = +0.250000 * d2F;
    dC_dfon[135]  = -0.250000 * dF;
    d2C_dfon2[135]  = -0.250000 * d2F;
    dC_dfon[136]  = +0.250000 * dF;
    d2C_dfon2[136]  = +0.250000 * d2F;
    dC_dfon[279]  = +0.250000 * dF;
    d2C_dfon2[279]  = +0.250000 * d2F;
    dC_dfon[280]  = -0.250000 * dF;
    d2C_dfon2[280]  = -0.250000 * d2F;
    dC_dfon[285]  = +0.250000 * dF;
    d2C_dfon2[285]  = +0.250000 * d2F;
    dC_dfon[286]  = -0.250000 * dF;
    d2C_dfon2[286]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS7_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS7 weight derivatives w.r.t. m'_b
    // (b,f) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_b = config_fon_p_[7][1];
    const double m2_f = config_fon_q_[7][1];

    // x = m'_b * m'_f, dx/dm'_b = m'_f - m'_b (since m'_f = 2 - m'_b)
    const double x = m2_b * m2_f;
    const double dx = m2_f - m2_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[8] = +0.5;
    dC_dfon[9] = -0.250000;
    dC_dfon[66] = +0.250000;
    dC_dfon[67] = -0.5;
    dC_dfon[115] = +0.250000;
    dC_dfon[120] = -0.5;
    dC_dfon[130] = -0.250000;
    dC_dfon[131] = +0.250000;
    dC_dfon[135] = -0.250000;
    dC_dfon[136] = +0.250000;
    dC_dfon[279] = -0.250000;
    dC_dfon[280] = +0.250000;
    dC_dfon[285] = -0.250000;
    dC_dfon[286] = +0.250000;
    dC_dfon[298] = -0.250000;
    dC_dfon[302] = +0.5;

    dC_dfon[77]  = -0.250000 * dF;
    d2C_dfon2[77]  = -0.250000 * d2F;
    dC_dfon[78]  = +0.250000 * dF;
    d2C_dfon2[78]  = +0.250000 * d2F;
    dC_dfon[82]  = -0.250000 * dF;
    d2C_dfon2[82]  = -0.250000 * d2F;
    dC_dfon[83]  = +0.250000 * dF;
    d2C_dfon2[83]  = +0.250000 * d2F;
    dC_dfon[332]  = -0.250000 * dF;
    d2C_dfon2[332]  = -0.250000 * d2F;
    dC_dfon[333]  = +0.250000 * dF;
    d2C_dfon2[333]  = +0.250000 * d2F;
    dC_dfon[338]  = -0.250000 * dF;
    d2C_dfon2[338]  = -0.250000 * d2F;
    dC_dfon[339]  = +0.250000 * dF;
    d2C_dfon2[339]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS8_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS8 weight derivatives w.r.t. m'_a
    // (a,e) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_a = config_fon_p_[8][0];
    const double m2_e = config_fon_q_[8][0];

    // x = m'_a * m'_e, dx/dm'_a = m'_e - m'_a (since m'_e = 2 - m'_a)
    const double x = m2_a * m2_e;
    const double dx = m2_e - m2_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[74] = +0.5;
    dC_dfon[75] = -0.250000;
    dC_dfon[76] = +0.250000;
    dC_dfon[77] = -0.250000;
    dC_dfon[82] = -0.250000;
    dC_dfon[85] = +0.250000;
    dC_dfon[91] = +0.5;
    dC_dfon[92] = -0.250000;
    dC_dfon[326] = -0.5;
    dC_dfon[327] = +0.250000;
    dC_dfon[331] = -0.250000;
    dC_dfon[332] = +0.250000;
    dC_dfon[338] = +0.250000;
    dC_dfon[340] = -0.250000;
    dC_dfon[343] = -0.5;
    dC_dfon[344] = +0.250000;

    dC_dfon[32]  = +0.250000 * dF;
    d2C_dfon2[32]  = +0.250000 * d2F;
    dC_dfon[33]  = -0.250000 * dF;
    d2C_dfon2[33]  = -0.250000 * d2F;
    dC_dfon[35]  = +0.250000 * dF;
    d2C_dfon2[35]  = +0.250000 * d2F;
    dC_dfon[36]  = -0.250000 * dF;
    d2C_dfon2[36]  = -0.250000 * d2F;
    dC_dfon[39]  = +0.250000 * dF;
    d2C_dfon2[39]  = +0.250000 * d2F;
    dC_dfon[42]  = +0.250000 * dF;
    d2C_dfon2[42]  = +0.250000 * d2F;
    dC_dfon[210]  = -0.250000 * dF;
    d2C_dfon2[210]  = -0.250000 * d2F;
    dC_dfon[249]  = -0.250000 * dF;
    d2C_dfon2[249]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS8_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS8 weight derivatives w.r.t. m'_c
    // (c,d) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_c = config_fon_p_[8][1];
    const double m2_d = config_fon_q_[8][1];

    // x = m'_c * m'_d, dx/dm'_c = m'_d - m'_c (since m'_d = 2 - m'_c)
    const double x = m2_c * m2_d;
    const double dx = m2_d - m2_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[32] = +0.250000;
    dC_dfon[33] = -0.250000;
    dC_dfon[35] = -0.250000;
    dC_dfon[36] = +0.250000;
    dC_dfon[39] = +0.250000;
    dC_dfon[42] = -0.250000;
    dC_dfon[74] = +0.5;
    dC_dfon[75] = -0.250000;
    dC_dfon[91] = -0.5;
    dC_dfon[92] = +0.250000;
    dC_dfon[210] = -0.250000;
    dC_dfon[249] = +0.250000;
    dC_dfon[326] = +0.5;
    dC_dfon[327] = -0.250000;
    dC_dfon[343] = -0.5;
    dC_dfon[344] = +0.250000;

    dC_dfon[76]  = +0.250000 * dF;
    d2C_dfon2[76]  = +0.250000 * d2F;
    dC_dfon[77]  = -0.250000 * dF;
    d2C_dfon2[77]  = -0.250000 * d2F;
    dC_dfon[82]  = -0.250000 * dF;
    d2C_dfon2[82]  = -0.250000 * d2F;
    dC_dfon[85]  = +0.250000 * dF;
    d2C_dfon2[85]  = +0.250000 * d2F;
    dC_dfon[331]  = +0.250000 * dF;
    d2C_dfon2[331]  = +0.250000 * d2F;
    dC_dfon[332]  = -0.250000 * dF;
    d2C_dfon2[332]  = -0.250000 * d2F;
    dC_dfon[338]  = -0.250000 * dF;
    d2C_dfon2[338]  = -0.250000 * d2F;
    dC_dfon[340]  = +0.250000 * dF;
    d2C_dfon2[340]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS9_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS9 weight derivatives w.r.t. m'_b
    // (b,f) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_b = config_fon_p_[9][0];
    const double m2_f = config_fon_q_[9][0];

    // x = m'_b * m'_f, dx/dm'_b = m'_f - m'_b (since m'_f = 2 - m'_b)
    const double x = m2_b * m2_f;
    const double dx = m2_f - m2_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[127] = +0.5;
    dC_dfon[128] = -0.250000;
    dC_dfon[129] = +0.250000;
    dC_dfon[130] = -0.250000;
    dC_dfon[135] = -0.250000;
    dC_dfon[137] = +0.250000;
    dC_dfon[144] = +0.5;
    dC_dfon[145] = -0.250000;
    dC_dfon[273] = +0.250000;
    dC_dfon[274] = -0.5;
    dC_dfon[278] = -0.250000;
    dC_dfon[280] = +0.250000;
    dC_dfon[286] = +0.250000;
    dC_dfon[289] = -0.250000;
    dC_dfon[290] = +0.250000;
    dC_dfon[291] = -0.5;

    dC_dfon[33]  = -0.250000 * dF;
    d2C_dfon2[33]  = -0.250000 * d2F;
    dC_dfon[34]  = +0.250000 * dF;
    d2C_dfon2[34]  = +0.250000 * d2F;
    dC_dfon[36]  = -0.250000 * dF;
    d2C_dfon2[36]  = -0.250000 * d2F;
    dC_dfon[37]  = +0.250000 * dF;
    d2C_dfon2[37]  = +0.250000 * d2F;
    dC_dfon[40]  = +0.250000 * dF;
    d2C_dfon2[40]  = +0.250000 * d2F;
    dC_dfon[43]  = +0.250000 * dF;
    d2C_dfon2[43]  = +0.250000 * d2F;
    dC_dfon[210]  = -0.250000 * dF;
    d2C_dfon2[210]  = -0.250000 * d2F;
    dC_dfon[249]  = -0.250000 * dF;
    d2C_dfon2[249]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS9_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS9 weight derivatives w.r.t. m'_c
    // (c,d) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m2_c = config_fon_p_[9][1];
    const double m2_d = config_fon_q_[9][1];

    // x = m'_c * m'_d, dx/dm'_c = m'_d - m'_c (since m'_d = 2 - m'_c)
    const double x = m2_c * m2_d;
    const double dx = m2_d - m2_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[33] = -0.250000;
    dC_dfon[34] = +0.250000;
    dC_dfon[36] = +0.250000;
    dC_dfon[37] = -0.250000;
    dC_dfon[40] = +0.250000;
    dC_dfon[43] = -0.250000;
    dC_dfon[127] = +0.5;
    dC_dfon[128] = -0.250000;
    dC_dfon[144] = -0.5;
    dC_dfon[145] = +0.250000;
    dC_dfon[210] = -0.250000;
    dC_dfon[249] = +0.250000;
    dC_dfon[273] = -0.250000;
    dC_dfon[274] = +0.5;
    dC_dfon[290] = +0.250000;
    dC_dfon[291] = -0.5;

    dC_dfon[129]  = +0.250000 * dF;
    d2C_dfon2[129]  = +0.250000 * d2F;
    dC_dfon[130]  = -0.250000 * dF;
    d2C_dfon2[130]  = -0.250000 * d2F;
    dC_dfon[135]  = -0.250000 * dF;
    d2C_dfon2[135]  = -0.250000 * d2F;
    dC_dfon[137]  = +0.250000 * dF;
    d2C_dfon2[137]  = +0.250000 * d2F;
    dC_dfon[278]  = +0.250000 * dF;
    d2C_dfon2[278]  = +0.250000 * d2F;
    dC_dfon[280]  = -0.250000 * dF;
    d2C_dfon2[280]  = -0.250000 * d2F;
    dC_dfon[286]  = -0.250000 * dF;
    d2C_dfon2[286]  = -0.250000 * d2F;
    dC_dfon[289]  = +0.250000 * dF;
    d2C_dfon2[289]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS10_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS10 weight derivatives w.r.t. m'_a
    // (a,e) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = config_fon_p_[10][0];
    const double m3_e = config_fon_q_[10][0];

    // x = m'_a * m'_e, dx/dm'_a = m'_e - m'_a (since m'_e = 2 - m'_a)
    const double x = m3_a * m3_e;
    const double dx = m3_e - m3_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[70] = +0.5;
    dC_dfon[71] = -0.250000;
    dC_dfon[76] = +0.250000;
    dC_dfon[77] = -0.250000;
    dC_dfon[83] = +0.250000;
    dC_dfon[86] = -0.250000;
    dC_dfon[110] = +0.5;
    dC_dfon[111] = -0.250000;
    dC_dfon[307] = -0.5;
    dC_dfon[308] = +0.250000;
    dC_dfon[331] = -0.250000;
    dC_dfon[332] = +0.250000;
    dC_dfon[339] = -0.250000;
    dC_dfon[341] = +0.250000;
    dC_dfon[347] = -0.5;
    dC_dfon[348] = +0.250000;

    dC_dfon[132]  = +0.250000 * dF;
    d2C_dfon2[132]  = +0.250000 * d2F;
    dC_dfon[133]  = -0.250000 * dF;
    d2C_dfon2[133]  = -0.250000 * d2F;
    dC_dfon[141]  = +0.250000 * dF;
    d2C_dfon2[141]  = +0.250000 * d2F;
    dC_dfon[143]  = -0.250000 * dF;
    d2C_dfon2[143]  = -0.250000 * d2F;
    dC_dfon[275]  = +0.250000 * dF;
    d2C_dfon2[275]  = +0.250000 * d2F;
    dC_dfon[276]  = -0.250000 * dF;
    d2C_dfon2[276]  = -0.250000 * d2F;
    dC_dfon[282]  = +0.250000 * dF;
    d2C_dfon2[282]  = +0.250000 * d2F;
    dC_dfon[284]  = -0.250000 * dF;
    d2C_dfon2[284]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS10_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS10 weight derivatives w.r.t. m'_b
    // (b,d) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_b = config_fon_p_[10][1];
    const double m3_d = config_fon_q_[10][1];

    // x = m'_b * m'_d, dx/dm'_b = m'_d - m'_b (since m'_d = 2 - m'_b)
    const double x = m3_b * m3_d;
    const double dx = m3_d - m3_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[70] = +0.5;
    dC_dfon[71] = -0.250000;
    dC_dfon[110] = -0.5;
    dC_dfon[111] = +0.250000;
    dC_dfon[132] = +0.250000;
    dC_dfon[133] = -0.250000;
    dC_dfon[141] = +0.250000;
    dC_dfon[143] = -0.250000;
    dC_dfon[275] = -0.250000;
    dC_dfon[276] = +0.250000;
    dC_dfon[282] = -0.250000;
    dC_dfon[284] = +0.250000;
    dC_dfon[307] = +0.5;
    dC_dfon[308] = -0.250000;
    dC_dfon[347] = -0.5;
    dC_dfon[348] = +0.250000;

    dC_dfon[76]  = +0.250000 * dF;
    d2C_dfon2[76]  = +0.250000 * d2F;
    dC_dfon[77]  = -0.250000 * dF;
    d2C_dfon2[77]  = -0.250000 * d2F;
    dC_dfon[83]  = +0.250000 * dF;
    d2C_dfon2[83]  = +0.250000 * d2F;
    dC_dfon[86]  = -0.250000 * dF;
    d2C_dfon2[86]  = -0.250000 * d2F;
    dC_dfon[331]  = +0.250000 * dF;
    d2C_dfon2[331]  = +0.250000 * d2F;
    dC_dfon[332]  = -0.250000 * dF;
    d2C_dfon2[332]  = -0.250000 * d2F;
    dC_dfon[339]  = +0.250000 * dF;
    d2C_dfon2[339]  = +0.250000 * d2F;
    dC_dfon[341]  = -0.250000 * dF;
    d2C_dfon2[341]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS11_oss_fon_ae(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS11 weight derivatives w.r.t. m'_a
    // (a,e) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_a = config_fon_p_[11][0];
    const double m3_e = config_fon_q_[11][0];

    // x = m'_a * m'_e, dx/dm'_a = m'_e - m'_a (since m'_e = 2 - m'_a)
    const double x = m3_a * m3_e;
    const double dx = m3_e - m3_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[72] = +0.5;
    dC_dfon[73] = -0.250000;
    dC_dfon[77] = -0.250000;
    dC_dfon[78] = +0.250000;
    dC_dfon[85] = +0.250000;
    dC_dfon[86] = -0.250000;
    dC_dfon[97] = -0.250000;
    dC_dfon[103] = +0.5;
    dC_dfon[315] = +0.250000;
    dC_dfon[320] = -0.5;
    dC_dfon[332] = +0.250000;
    dC_dfon[333] = -0.250000;
    dC_dfon[340] = -0.250000;
    dC_dfon[341] = +0.250000;
    dC_dfon[345] = +0.250000;
    dC_dfon[346] = -0.5;

    dC_dfon[163]  = -0.250000 * dF;
    d2C_dfon2[163]  = -0.250000 * d2F;
    dC_dfon[164]  = +0.250000 * dF;
    d2C_dfon2[164]  = +0.250000 * d2F;
    dC_dfon[200]  = +0.250000 * dF;
    d2C_dfon2[200]  = +0.250000 * d2F;
    dC_dfon[201]  = -0.250000 * dF;
    d2C_dfon2[201]  = -0.250000 * d2F;
    dC_dfon[202]  = -0.250000 * dF;
    d2C_dfon2[202]  = -0.250000 * d2F;
    dC_dfon[203]  = +0.250000 * dF;
    d2C_dfon2[203]  = +0.250000 * d2F;
    dC_dfon[252]  = +0.250000 * dF;
    d2C_dfon2[252]  = +0.250000 * d2F;
    dC_dfon[253]  = -0.250000 * dF;
    d2C_dfon2[253]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS11_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS11 weight derivatives w.r.t. m'_c
    // (c,f) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_c = config_fon_p_[11][1];
    const double m3_f = config_fon_q_[11][1];

    // x = m'_c * m'_f, dx/dm'_c = m'_f - m'_c (since m'_f = 2 - m'_c)
    const double x = m3_c * m3_f;
    const double dx = m3_f - m3_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[72] = +0.5;
    dC_dfon[73] = -0.250000;
    dC_dfon[97] = +0.250000;
    dC_dfon[103] = -0.5;
    dC_dfon[163] = -0.250000;
    dC_dfon[164] = +0.250000;
    dC_dfon[200] = -0.250000;
    dC_dfon[201] = +0.250000;
    dC_dfon[202] = -0.250000;
    dC_dfon[203] = +0.250000;
    dC_dfon[252] = -0.250000;
    dC_dfon[253] = +0.250000;
    dC_dfon[315] = -0.250000;
    dC_dfon[320] = +0.5;
    dC_dfon[345] = +0.250000;
    dC_dfon[346] = -0.5;

    dC_dfon[77]  = -0.250000 * dF;
    d2C_dfon2[77]  = -0.250000 * d2F;
    dC_dfon[78]  = +0.250000 * dF;
    d2C_dfon2[78]  = +0.250000 * d2F;
    dC_dfon[85]  = +0.250000 * dF;
    d2C_dfon2[85]  = +0.250000 * d2F;
    dC_dfon[86]  = -0.250000 * dF;
    d2C_dfon2[86]  = -0.250000 * d2F;
    dC_dfon[332]  = -0.250000 * dF;
    d2C_dfon2[332]  = -0.250000 * d2F;
    dC_dfon[333]  = +0.250000 * dF;
    d2C_dfon2[333]  = +0.250000 * d2F;
    dC_dfon[340]  = +0.250000 * dF;
    d2C_dfon2[340]  = +0.250000 * d2F;
    dC_dfon[341]  = -0.250000 * dF;
    d2C_dfon2[341]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS12_oss_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS12 weight derivatives w.r.t. m'_b
    // (b,d) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_b = config_fon_p_[12][0];
    const double m3_d = config_fon_q_[12][0];

    // x = m'_b * m'_d, dx/dm'_b = m'_d - m'_b (since m'_d = 2 - m'_b)
    const double x = m3_b * m3_d;
    const double dx = m3_d - m3_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[127] = +0.5;
    dC_dfon[128] = -0.250000;
    dC_dfon[133] = -0.250000;
    dC_dfon[134] = +0.250000;
    dC_dfon[142] = +0.250000;
    dC_dfon[143] = -0.250000;
    dC_dfon[159] = -0.250000;
    dC_dfon[160] = +0.5;
    dC_dfon[258] = -0.5;
    dC_dfon[259] = +0.250000;
    dC_dfon[276] = +0.250000;
    dC_dfon[277] = -0.250000;
    dC_dfon[283] = -0.250000;
    dC_dfon[284] = +0.250000;
    dC_dfon[290] = +0.250000;
    dC_dfon[291] = -0.5;

    dC_dfon[161]  = +0.250000 * dF;
    d2C_dfon2[161]  = +0.250000 * d2F;
    dC_dfon[163]  = -0.250000 * dF;
    d2C_dfon2[163]  = -0.250000 * d2F;
    dC_dfon[197]  = +0.250000 * dF;
    d2C_dfon2[197]  = +0.250000 * d2F;
    dC_dfon[201]  = -0.250000 * dF;
    d2C_dfon2[201]  = -0.250000 * d2F;
    dC_dfon[202]  = -0.250000 * dF;
    d2C_dfon2[202]  = -0.250000 * d2F;
    dC_dfon[206]  = +0.250000 * dF;
    d2C_dfon2[206]  = +0.250000 * d2F;
    dC_dfon[253]  = -0.250000 * dF;
    d2C_dfon2[253]  = -0.250000 * d2F;
    dC_dfon[257]  = +0.250000 * dF;
    d2C_dfon2[257]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS12_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS12 weight derivatives w.r.t. m'_c
    // (c,f) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m3_c = config_fon_p_[12][1];
    const double m3_f = config_fon_q_[12][1];

    // x = m'_c * m'_f, dx/dm'_c = m'_f - m'_c (since m'_f = 2 - m'_c)
    const double x = m3_c * m3_f;
    const double dx = m3_f - m3_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[127] = +0.5;
    dC_dfon[128] = -0.250000;
    dC_dfon[159] = +0.250000;
    dC_dfon[160] = -0.5;
    dC_dfon[161] = +0.250000;
    dC_dfon[163] = -0.250000;
    dC_dfon[197] = -0.250000;
    dC_dfon[201] = +0.250000;
    dC_dfon[202] = -0.250000;
    dC_dfon[206] = +0.250000;
    dC_dfon[253] = +0.250000;
    dC_dfon[257] = -0.250000;
    dC_dfon[258] = +0.5;
    dC_dfon[259] = -0.250000;
    dC_dfon[290] = +0.250000;
    dC_dfon[291] = -0.5;

    dC_dfon[133]  = -0.250000 * dF;
    d2C_dfon2[133]  = -0.250000 * d2F;
    dC_dfon[134]  = +0.250000 * dF;
    d2C_dfon2[134]  = +0.250000 * d2F;
    dC_dfon[142]  = +0.250000 * dF;
    d2C_dfon2[142]  = +0.250000 * d2F;
    dC_dfon[143]  = -0.250000 * dF;
    d2C_dfon2[143]  = -0.250000 * d2F;
    dC_dfon[276]  = -0.250000 * dF;
    d2C_dfon2[276]  = -0.250000 * d2F;
    dC_dfon[277]  = +0.250000 * dF;
    d2C_dfon2[277]  = +0.250000 * d2F;
    dC_dfon[283]  = +0.250000 * dF;
    d2C_dfon2[283]  = +0.250000 * d2F;
    dC_dfon[284]  = -0.250000 * dF;
    d2C_dfon2[284]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS13_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS13 weight derivatives w.r.t. m'_a
    // (a,d) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = config_fon_p_[13][0];
    const double m4_d = config_fon_q_[13][0];

    // x = m'_a * m'_d, dx/dm'_a = m'_d - m'_a (since m'_d = 2 - m'_a)
    const double x = m4_a * m4_d;
    const double dx = m4_d - m4_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[68] = +0.5;
    dC_dfon[69] = -0.250000;
    dC_dfon[80] = -0.250000;
    dC_dfon[81] = +0.250000;
    dC_dfon[87] = -0.250000;
    dC_dfon[88] = +0.250000;
    dC_dfon[123] = -0.250000;
    dC_dfon[124] = +0.5;
    dC_dfon[294] = -0.5;
    dC_dfon[295] = +0.250000;
    dC_dfon[329] = +0.250000;
    dC_dfon[330] = -0.250000;
    dC_dfon[334] = +0.250000;
    dC_dfon[335] = -0.250000;
    dC_dfon[349] = +0.250000;
    dC_dfon[350] = -0.5;

    dC_dfon[129]  = +0.250000 * dF;
    d2C_dfon2[129]  = +0.250000 * d2F;
    dC_dfon[130]  = -0.250000 * dF;
    d2C_dfon2[130]  = -0.250000 * d2F;
    dC_dfon[136]  = +0.250000 * dF;
    d2C_dfon2[136]  = +0.250000 * d2F;
    dC_dfon[138]  = -0.250000 * dF;
    d2C_dfon2[138]  = -0.250000 * d2F;
    dC_dfon[278]  = +0.250000 * dF;
    d2C_dfon2[278]  = +0.250000 * d2F;
    dC_dfon[280]  = -0.250000 * dF;
    d2C_dfon2[280]  = -0.250000 * d2F;
    dC_dfon[285]  = +0.250000 * dF;
    d2C_dfon2[285]  = +0.250000 * d2F;
    dC_dfon[288]  = -0.250000 * dF;
    d2C_dfon2[288]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS13_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS13 weight derivatives w.r.t. m'_b
    // (b,f) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_b = config_fon_p_[13][1];
    const double m4_f = config_fon_q_[13][1];

    // x = m'_b * m'_f, dx/dm'_b = m'_f - m'_b (since m'_f = 2 - m'_b)
    const double x = m4_b * m4_f;
    const double dx = m4_f - m4_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[68] = +0.5;
    dC_dfon[69] = -0.250000;
    dC_dfon[123] = +0.250000;
    dC_dfon[124] = -0.5;
    dC_dfon[129] = +0.250000;
    dC_dfon[130] = -0.250000;
    dC_dfon[136] = +0.250000;
    dC_dfon[138] = -0.250000;
    dC_dfon[278] = -0.250000;
    dC_dfon[280] = +0.250000;
    dC_dfon[285] = -0.250000;
    dC_dfon[288] = +0.250000;
    dC_dfon[294] = +0.5;
    dC_dfon[295] = -0.250000;
    dC_dfon[349] = +0.250000;
    dC_dfon[350] = -0.5;

    dC_dfon[80]  = -0.250000 * dF;
    d2C_dfon2[80]  = -0.250000 * d2F;
    dC_dfon[81]  = +0.250000 * dF;
    d2C_dfon2[81]  = +0.250000 * d2F;
    dC_dfon[87]  = -0.250000 * dF;
    d2C_dfon2[87]  = -0.250000 * d2F;
    dC_dfon[88]  = +0.250000 * dF;
    d2C_dfon2[88]  = +0.250000 * d2F;
    dC_dfon[329]  = -0.250000 * dF;
    d2C_dfon2[329]  = -0.250000 * d2F;
    dC_dfon[330]  = +0.250000 * dF;
    d2C_dfon2[330]  = +0.250000 * d2F;
    dC_dfon[334]  = -0.250000 * dF;
    d2C_dfon2[334]  = -0.250000 * d2F;
    dC_dfon[335]  = +0.250000 * dF;
    d2C_dfon2[335]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS14_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS14 weight derivatives w.r.t. m'_a
    // (a,d) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_a = config_fon_p_[14][0];
    const double m4_d = config_fon_q_[14][0];

    // x = m'_a * m'_d, dx/dm'_a = m'_d - m'_a (since m'_d = 2 - m'_a)
    const double x = m4_a * m4_d;
    const double dx = m4_d - m4_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[74] = +0.5;
    dC_dfon[75] = -0.250000;
    dC_dfon[79] = +0.250000;
    dC_dfon[80] = -0.250000;
    dC_dfon[87] = -0.250000;
    dC_dfon[89] = +0.250000;
    dC_dfon[104] = +0.5;
    dC_dfon[105] = -0.250000;
    dC_dfon[313] = -0.5;
    dC_dfon[314] = +0.250000;
    dC_dfon[328] = -0.250000;
    dC_dfon[329] = +0.250000;
    dC_dfon[334] = +0.250000;
    dC_dfon[336] = -0.250000;
    dC_dfon[343] = -0.5;
    dC_dfon[344] = +0.250000;

    dC_dfon[162]  = +0.250000 * dF;
    d2C_dfon2[162]  = +0.250000 * d2F;
    dC_dfon[165]  = -0.250000 * dF;
    d2C_dfon2[165]  = -0.250000 * d2F;
    dC_dfon[196]  = +0.250000 * dF;
    d2C_dfon2[196]  = +0.250000 * d2F;
    dC_dfon[198]  = -0.250000 * dF;
    d2C_dfon2[198]  = -0.250000 * d2F;
    dC_dfon[205]  = +0.250000 * dF;
    d2C_dfon2[205]  = +0.250000 * d2F;
    dC_dfon[209]  = -0.250000 * dF;
    d2C_dfon2[209]  = -0.250000 * d2F;
    dC_dfon[251]  = +0.250000 * dF;
    d2C_dfon2[251]  = +0.250000 * d2F;
    dC_dfon[255]  = -0.250000 * dF;
    d2C_dfon2[255]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS14_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS14 weight derivatives w.r.t. m'_c
    // (c,e) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_c = config_fon_p_[14][1];
    const double m4_e = config_fon_q_[14][1];

    // x = m'_c * m'_e, dx/dm'_c = m'_e - m'_c (since m'_e = 2 - m'_c)
    const double x = m4_c * m4_e;
    const double dx = m4_e - m4_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[74] = +0.5;
    dC_dfon[75] = -0.250000;
    dC_dfon[104] = -0.5;
    dC_dfon[105] = +0.250000;
    dC_dfon[162] = +0.250000;
    dC_dfon[165] = -0.250000;
    dC_dfon[196] = -0.250000;
    dC_dfon[198] = +0.250000;
    dC_dfon[205] = +0.250000;
    dC_dfon[209] = -0.250000;
    dC_dfon[251] = -0.250000;
    dC_dfon[255] = +0.250000;
    dC_dfon[313] = +0.5;
    dC_dfon[314] = -0.250000;
    dC_dfon[343] = -0.5;
    dC_dfon[344] = +0.250000;

    dC_dfon[79]  = +0.250000 * dF;
    d2C_dfon2[79]  = +0.250000 * d2F;
    dC_dfon[80]  = -0.250000 * dF;
    d2C_dfon2[80]  = -0.250000 * d2F;
    dC_dfon[87]  = -0.250000 * dF;
    d2C_dfon2[87]  = -0.250000 * d2F;
    dC_dfon[89]  = +0.250000 * dF;
    d2C_dfon2[89]  = +0.250000 * d2F;
    dC_dfon[328]  = +0.250000 * dF;
    d2C_dfon2[328]  = +0.250000 * d2F;
    dC_dfon[329]  = -0.250000 * dF;
    d2C_dfon2[329]  = -0.250000 * d2F;
    dC_dfon[334]  = -0.250000 * dF;
    d2C_dfon2[334]  = -0.250000 * d2F;
    dC_dfon[336]  = +0.250000 * dF;
    d2C_dfon2[336]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS15_oss_fon_bf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS15 weight derivatives w.r.t. m'_b
    // (b,f) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_b = config_fon_p_[15][0];
    const double m4_f = config_fon_q_[15][0];

    // x = m'_b * m'_f, dx/dm'_b = m'_f - m'_b (since m'_f = 2 - m'_b)
    const double x = m4_b * m4_f;
    const double dx = m4_f - m4_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[125] = +0.5;
    dC_dfon[126] = -0.250000;
    dC_dfon[130] = -0.250000;
    dC_dfon[131] = +0.250000;
    dC_dfon[137] = +0.250000;
    dC_dfon[138] = -0.250000;
    dC_dfon[146] = -0.250000;
    dC_dfon[151] = +0.5;
    dC_dfon[266] = +0.250000;
    dC_dfon[272] = -0.5;
    dC_dfon[279] = -0.250000;
    dC_dfon[280] = +0.250000;
    dC_dfon[288] = +0.250000;
    dC_dfon[289] = -0.250000;
    dC_dfon[292] = +0.250000;
    dC_dfon[293] = -0.5;

    dC_dfon[165]  = -0.250000 * dF;
    d2C_dfon2[165]  = -0.250000 * d2F;
    dC_dfon[166]  = +0.250000 * dF;
    d2C_dfon2[166]  = +0.250000 * d2F;
    dC_dfon[198]  = -0.250000 * dF;
    d2C_dfon2[198]  = -0.250000 * d2F;
    dC_dfon[199]  = +0.250000 * dF;
    d2C_dfon2[199]  = +0.250000 * d2F;
    dC_dfon[208]  = +0.250000 * dF;
    d2C_dfon2[208]  = +0.250000 * d2F;
    dC_dfon[209]  = -0.250000 * dF;
    d2C_dfon2[209]  = -0.250000 * d2F;
    dC_dfon[254]  = +0.250000 * dF;
    d2C_dfon2[254]  = +0.250000 * d2F;
    dC_dfon[255]  = -0.250000 * dF;
    d2C_dfon2[255]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS15_oss_fon_ce(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS15 weight derivatives w.r.t. m'_c
    // (c,e) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m4_c = config_fon_p_[15][1];
    const double m4_e = config_fon_q_[15][1];

    // x = m'_c * m'_e, dx/dm'_c = m'_e - m'_c (since m'_e = 2 - m'_c)
    const double x = m4_c * m4_e;
    const double dx = m4_e - m4_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[125] = +0.5;
    dC_dfon[126] = -0.250000;
    dC_dfon[146] = +0.250000;
    dC_dfon[151] = -0.5;
    dC_dfon[165] = -0.250000;
    dC_dfon[166] = +0.250000;
    dC_dfon[198] = +0.250000;
    dC_dfon[199] = -0.250000;
    dC_dfon[208] = +0.250000;
    dC_dfon[209] = -0.250000;
    dC_dfon[254] = -0.250000;
    dC_dfon[255] = +0.250000;
    dC_dfon[266] = -0.250000;
    dC_dfon[272] = +0.5;
    dC_dfon[292] = +0.250000;
    dC_dfon[293] = -0.5;

    dC_dfon[130]  = -0.250000 * dF;
    d2C_dfon2[130]  = -0.250000 * d2F;
    dC_dfon[131]  = +0.250000 * dF;
    d2C_dfon2[131]  = +0.250000 * d2F;
    dC_dfon[137]  = +0.250000 * dF;
    d2C_dfon2[137]  = +0.250000 * d2F;
    dC_dfon[138]  = -0.250000 * dF;
    d2C_dfon2[138]  = -0.250000 * d2F;
    dC_dfon[279]  = +0.250000 * dF;
    d2C_dfon2[279]  = +0.250000 * d2F;
    dC_dfon[280]  = -0.250000 * dF;
    d2C_dfon2[280]  = -0.250000 * d2F;
    dC_dfon[288]  = -0.250000 * dF;
    d2C_dfon2[288]  = -0.250000 * d2F;
    dC_dfon[289]  = +0.250000 * dF;
    d2C_dfon2[289]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS16_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS16 weight derivatives w.r.t. m'_a
    // (a,d) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = config_fon_p_[16][0];
    const double m5_d = config_fon_q_[16][0];

    // x = m'_a * m'_d, dx/dm'_a = m'_d - m'_a (since m'_d = 2 - m'_a)
    const double x = m5_a * m5_d;
    const double dx = m5_d - m5_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[70] = +0.5;
    dC_dfon[71] = -0.250000;
    dC_dfon[79] = +0.250000;
    dC_dfon[80] = -0.250000;
    dC_dfon[88] = +0.250000;
    dC_dfon[90] = -0.250000;
    dC_dfon[121] = +0.5;
    dC_dfon[122] = -0.250000;
    dC_dfon[296] = -0.5;
    dC_dfon[297] = +0.250000;
    dC_dfon[328] = -0.250000;
    dC_dfon[329] = +0.250000;
    dC_dfon[335] = -0.250000;
    dC_dfon[337] = +0.250000;
    dC_dfon[347] = -0.5;
    dC_dfon[348] = +0.250000;

    dC_dfon[24]  = +0.250000 * dF;
    d2C_dfon2[24]  = +0.250000 * d2F;
    dC_dfon[25]  = -0.250000 * dF;
    d2C_dfon2[25]  = -0.250000 * d2F;
    dC_dfon[28]  = +0.250000 * dF;
    d2C_dfon2[28]  = +0.250000 * d2F;
    dC_dfon[46]  = +0.250000 * dF;
    d2C_dfon2[46]  = +0.250000 * d2F;
    dC_dfon[47]  = -0.250000 * dF;
    d2C_dfon2[47]  = -0.250000 * d2F;
    dC_dfon[50]  = +0.250000 * dF;
    d2C_dfon2[50]  = +0.250000 * d2F;
    dC_dfon[139]  = -0.250000 * dF;
    d2C_dfon2[139]  = -0.250000 * d2F;
    dC_dfon[287]  = -0.250000 * dF;
    d2C_dfon2[287]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS16_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS16 weight derivatives w.r.t. m'_b
    // (b,e) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_b = config_fon_p_[16][1];
    const double m5_e = config_fon_q_[16][1];

    // x = m'_b * m'_e, dx/dm'_b = m'_e - m'_b (since m'_e = 2 - m'_b)
    const double x = m5_b * m5_e;
    const double dx = m5_e - m5_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[24] = +0.250000;
    dC_dfon[25] = -0.250000;
    dC_dfon[28] = +0.250000;
    dC_dfon[46] = -0.250000;
    dC_dfon[47] = +0.250000;
    dC_dfon[50] = -0.250000;
    dC_dfon[70] = +0.5;
    dC_dfon[71] = -0.250000;
    dC_dfon[121] = -0.5;
    dC_dfon[122] = +0.250000;
    dC_dfon[139] = -0.250000;
    dC_dfon[287] = +0.250000;
    dC_dfon[296] = +0.5;
    dC_dfon[297] = -0.250000;
    dC_dfon[347] = -0.5;
    dC_dfon[348] = +0.250000;

    dC_dfon[79]  = +0.250000 * dF;
    d2C_dfon2[79]  = +0.250000 * d2F;
    dC_dfon[80]  = -0.250000 * dF;
    d2C_dfon2[80]  = -0.250000 * d2F;
    dC_dfon[88]  = +0.250000 * dF;
    d2C_dfon2[88]  = +0.250000 * d2F;
    dC_dfon[90]  = -0.250000 * dF;
    d2C_dfon2[90]  = -0.250000 * d2F;
    dC_dfon[328]  = +0.250000 * dF;
    d2C_dfon2[328]  = +0.250000 * d2F;
    dC_dfon[329]  = -0.250000 * dF;
    d2C_dfon2[329]  = -0.250000 * d2F;
    dC_dfon[335]  = +0.250000 * dF;
    d2C_dfon2[335]  = +0.250000 * d2F;
    dC_dfon[337]  = -0.250000 * dF;
    d2C_dfon2[337]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS17_oss_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS17 weight derivatives w.r.t. m'_a
    // (a,d) GVB pair (optimized m'_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_a = config_fon_p_[17][0];
    const double m5_d = config_fon_q_[17][0];

    // x = m'_a * m'_d, dx/dm'_a = m'_d - m'_a (since m'_d = 2 - m'_a)
    const double x = m5_a * m5_d;
    const double dx = m5_d - m5_a;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[10] = +0.5;
    dC_dfon[11] = -0.250000;
    dC_dfon[64] = +0.250000;
    dC_dfon[65] = -0.5;
    dC_dfon[80] = -0.250000;
    dC_dfon[81] = +0.250000;
    dC_dfon[89] = +0.250000;
    dC_dfon[90] = -0.250000;
    dC_dfon[106] = -0.250000;
    dC_dfon[107] = +0.5;
    dC_dfon[311] = -0.5;
    dC_dfon[312] = +0.250000;
    dC_dfon[329] = +0.250000;
    dC_dfon[330] = -0.250000;
    dC_dfon[336] = -0.250000;
    dC_dfon[337] = +0.250000;

    dC_dfon[161]  = +0.250000 * dF;
    d2C_dfon2[161]  = +0.250000 * d2F;
    dC_dfon[163]  = -0.250000 * dF;
    d2C_dfon2[163]  = -0.250000 * d2F;
    dC_dfon[197]  = +0.250000 * dF;
    d2C_dfon2[197]  = +0.250000 * d2F;
    dC_dfon[201]  = -0.250000 * dF;
    d2C_dfon2[201]  = -0.250000 * d2F;
    dC_dfon[203]  = +0.250000 * dF;
    d2C_dfon2[203]  = +0.250000 * d2F;
    dC_dfon[207]  = -0.250000 * dF;
    d2C_dfon2[207]  = -0.250000 * d2F;
    dC_dfon[252]  = +0.250000 * dF;
    d2C_dfon2[252]  = +0.250000 * d2F;
    dC_dfon[256]  = -0.250000 * dF;
    d2C_dfon2[256]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS17_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS17 weight derivatives w.r.t. m'_c
    // (c,f) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_c = config_fon_p_[17][1];
    const double m5_f = config_fon_q_[17][1];

    // x = m'_c * m'_f, dx/dm'_c = m'_f - m'_c (since m'_f = 2 - m'_c)
    const double x = m5_c * m5_f;
    const double dx = m5_f - m5_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[10] = +0.5;
    dC_dfon[11] = -0.250000;
    dC_dfon[64] = +0.250000;
    dC_dfon[65] = -0.5;
    dC_dfon[106] = +0.250000;
    dC_dfon[107] = -0.5;
    dC_dfon[161] = +0.250000;
    dC_dfon[163] = -0.250000;
    dC_dfon[197] = -0.250000;
    dC_dfon[201] = +0.250000;
    dC_dfon[203] = +0.250000;
    dC_dfon[207] = -0.250000;
    dC_dfon[252] = -0.250000;
    dC_dfon[256] = +0.250000;
    dC_dfon[311] = +0.5;
    dC_dfon[312] = -0.250000;

    dC_dfon[80]  = -0.250000 * dF;
    d2C_dfon2[80]  = -0.250000 * d2F;
    dC_dfon[81]  = +0.250000 * dF;
    d2C_dfon2[81]  = +0.250000 * d2F;
    dC_dfon[89]  = +0.250000 * dF;
    d2C_dfon2[89]  = +0.250000 * d2F;
    dC_dfon[90]  = -0.250000 * dF;
    d2C_dfon2[90]  = -0.250000 * d2F;
    dC_dfon[329]  = -0.250000 * dF;
    d2C_dfon2[329]  = -0.250000 * d2F;
    dC_dfon[330]  = +0.250000 * dF;
    d2C_dfon2[330]  = +0.250000 * d2F;
    dC_dfon[336]  = +0.250000 * dF;
    d2C_dfon2[336]  = +0.250000 * d2F;
    dC_dfon[337]  = -0.250000 * dF;
    d2C_dfon2[337]  = -0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS18_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS18 weight derivatives w.r.t. m'_b
    // (b,e) GVB pair (optimized m'_b)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_b = config_fon_p_[18][0];
    const double m5_e = config_fon_q_[18][0];

    // x = m'_b * m'_e, dx/dm'_b = m'_e - m'_b (since m'_e = 2 - m'_b)
    const double x = m5_b * m5_e;
    const double dx = m5_e - m5_b;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[25] = -0.250000;
    dC_dfon[26] = +0.250000;
    dC_dfon[29] = +0.250000;
    dC_dfon[47] = +0.250000;
    dC_dfon[48] = -0.250000;
    dC_dfon[51] = -0.250000;
    dC_dfon[125] = +0.5;
    dC_dfon[126] = -0.250000;
    dC_dfon[139] = -0.250000;
    dC_dfon[150] = -0.250000;
    dC_dfon[156] = +0.5;
    dC_dfon[262] = +0.250000;
    dC_dfon[267] = -0.5;
    dC_dfon[287] = +0.250000;
    dC_dfon[292] = +0.250000;
    dC_dfon[293] = -0.5;

    dC_dfon[163]  = -0.250000 * dF;
    d2C_dfon2[163]  = -0.250000 * d2F;
    dC_dfon[164]  = +0.250000 * dF;
    d2C_dfon2[164]  = +0.250000 * d2F;
    dC_dfon[200]  = +0.250000 * dF;
    d2C_dfon2[200]  = +0.250000 * d2F;
    dC_dfon[201]  = -0.250000 * dF;
    d2C_dfon2[201]  = -0.250000 * d2F;
    dC_dfon[206]  = +0.250000 * dF;
    d2C_dfon2[206]  = +0.250000 * d2F;
    dC_dfon[207]  = -0.250000 * dF;
    d2C_dfon2[207]  = -0.250000 * d2F;
    dC_dfon[256]  = -0.250000 * dF;
    d2C_dfon2[256]  = -0.250000 * d2F;
    dC_dfon[257]  = +0.250000 * dF;
    d2C_dfon2[257]  = +0.250000 * d2F;
}

void REKS66_Spin0_4SA_27SI::compute_weight_derivs_OSS18_oss_fon_cf(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS18 weight derivatives w.r.t. m'_c
    // (c,f) GVB pair (optimized m'_c)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m5_c = config_fon_p_[18][1];
    const double m5_f = config_fon_q_[18][1];

    // x = m'_c * m'_f, dx/dm'_c = m'_f - m'_c (since m'_f = 2 - m'_c)
    const double x = m5_c * m5_f;
    const double dx = m5_f - m5_c;              // = 2 - 2*m'_c
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    dC_dfon[125] = +0.5;
    dC_dfon[126] = -0.250000;
    dC_dfon[150] = +0.250000;
    dC_dfon[156] = -0.5;
    dC_dfon[163] = -0.250000;
    dC_dfon[164] = +0.250000;
    dC_dfon[200] = -0.250000;
    dC_dfon[201] = +0.250000;
    dC_dfon[206] = +0.250000;
    dC_dfon[207] = -0.250000;
    dC_dfon[256] = +0.250000;
    dC_dfon[257] = -0.250000;
    dC_dfon[262] = -0.250000;
    dC_dfon[267] = +0.5;
    dC_dfon[292] = +0.250000;
    dC_dfon[293] = -0.5;

    dC_dfon[25]  = -0.250000 * dF;
    d2C_dfon2[25]  = -0.250000 * d2F;
    dC_dfon[26]  = +0.250000 * dF;
    d2C_dfon2[26]  = +0.250000 * d2F;
    dC_dfon[29]  = +0.250000 * dF;
    d2C_dfon2[29]  = +0.250000 * d2F;
    dC_dfon[47]  = -0.250000 * dF;
    d2C_dfon2[47]  = -0.250000 * d2F;
    dC_dfon[48]  = +0.250000 * dF;
    d2C_dfon2[48]  = +0.250000 * d2F;
    dC_dfon[51]  = +0.250000 * dF;
    d2C_dfon2[51]  = +0.250000 * d2F;
    dC_dfon[139]  = -0.250000 * dF;
    d2C_dfon2[139]  = -0.250000 * d2F;
    dC_dfon[287]  = -0.250000 * dF;
    d2C_dfon2[287]  = -0.250000 * d2F;
}

// ============================================================================
// Full 27x27 SI Hamiltonian with Delta Integrals
// ============================================================================

namespace {

struct DeltaIntegrals {
    double ab_ac = 0.0;
    double ab_ad = 0.0;
    double ab_af = 0.0;
    double ab_bc = 0.0;
    double ab_bd = 0.0;
    double ab_be = 0.0;
    double ab_de = 0.0;
    double ab_df = 0.0;
    double ab_ef = 0.0;
    double ac_ae = 0.0;
    double ac_af = 0.0;
    double ac_bc = 0.0;
    double ac_cd = 0.0;
    double ac_ce = 0.0;
    double ac_de = 0.0;
    double ac_df = 0.0;
    double ac_ef = 0.0;
    double ad_ae = 0.0;
    double ad_af = 0.0;
    double ad_bd = 0.0;
    double ad_be = 0.0;
    double ad_bf = 0.0;
    double ad_cd = 0.0;
    double ad_ce = 0.0;
    double ad_cf = 0.0;
    double ad_de = 0.0;
    double ae_af = 0.0;
    double ae_bd = 0.0;
    double ae_be = 0.0;
    double ae_bf = 0.0;
    double ae_cd = 0.0;
    double ae_ce = 0.0;
    double ae_cf = 0.0;
    double ae_de = 0.0;
    double af_bd = 0.0;
    double af_be = 0.0;
    double af_bf = 0.0;
    double af_cd = 0.0;
    double af_ce = 0.0;
    double af_cf = 0.0;
    double af_df = 0.0;
    double af_ef = 0.0;
    double bc_be = 0.0;
    double bc_bf = 0.0;
    double bc_cd = 0.0;
    double bc_cf = 0.0;
    double bc_de = 0.0;
    double bc_df = 0.0;
    double bc_ef = 0.0;
    double bd_be = 0.0;
    double bd_bf = 0.0;
    double bd_cd = 0.0;
    double bd_ce = 0.0;
    double bd_cf = 0.0;
    double bd_df = 0.0;
    double be_bf = 0.0;
    double be_cd = 0.0;
    double be_ce = 0.0;
    double be_cf = 0.0;
    double be_de = 0.0;
    double be_ef = 0.0;
    double bf_cd = 0.0;
    double bf_ce = 0.0;
    double bf_cf = 0.0;
    double bf_df = 0.0;
    double cd_ce = 0.0;
    double cd_cf = 0.0;
    double cd_de = 0.0;
    double cd_df = 0.0;
    double ce_cf = 0.0;
    double ce_ef = 0.0;
    double cf_ef = 0.0;
    double de_df = 0.0;
    double de_ef = 0.0;
    double df_ef = 0.0;
};

DeltaIntegrals compute_deltas(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& active_eri
) {

    DeltaIntegrals delta;

    if (active_mo_indices.size() < 6u) {
        return delta;
    }

    const int a = active_mo_indices[0];
    const int b = active_mo_indices[1];
    const int c = active_mo_indices[2];
    const int d = active_mo_indices[3];
    const int e = active_mo_indices[4];
    const int f = active_mo_indices[5];

    // Verify enough microstates for K2b Fock differences
    if (F_alpha_MO.size() <= 23u || F_beta_MO.size() <= 23u) {
        return delta;
    }

    // Fock access helpers
    auto F_a = [&](int L, int i, int j) -> double {
        return F_alpha_MO[L]->get(i, j);
    };
    auto F_b = [&](int L, int i, int j) -> double {
        return F_beta_MO[L]->get(i, j);
    };

    // K2b: clean microstate Fock differences
    // When common orbital r is in alpha channel of L_Ms0:
    //   delta = 0.5 * [(F_b-F_a)(L0) + (F_b-F_a)(L1)] = K_r(p,q)
    // When r is in beta (partner in alpha), negate L0 term:
    //   delta = 0.5 * [-(F_b-F_a)(L0) + (F_b-F_a)(L1)] = K_r(p,q)

    // ab_ac: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[b,c]
    delta.ab_ac = 0.5 * (
        -F_a(22, b, c) - F_a(23, b, c)
        +F_b(22, b, c) + F_b(23, b, c));

    // ab_ad: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[b,d]
    delta.ab_ad = 0.5 * (
        -F_a(22, b, d) - F_a(23, b, d)
        +F_b(22, b, d) + F_b(23, b, d));

    // ab_af: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[b,f]
    delta.ab_af = 0.5 * (
        -F_a(22, b, f) - F_a(23, b, f)
        +F_b(22, b, f) + F_b(23, b, f));

    // ab_bc: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[a,c]
    delta.ab_bc = 0.5 * (
        -F_a(10, a, c) - F_a(11, a, c)
        +F_b(10, a, c) + F_b(11, a, c));

    // ab_bd: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[a,d]
    delta.ab_bd = 0.5 * (
        -F_a(10, a, d) - F_a(11, a, d)
        +F_b(10, a, d) + F_b(11, a, d));

    // ab_be: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[a,e]
    delta.ab_be = 0.5 * (
        -F_a(10, a, e) - F_a(11, a, e)
        +F_b(10, a, e) + F_b(11, a, e));

    // ac_ae: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[c,e]
    delta.ac_ae = 0.5 * (
        -F_a(22, c, e) - F_a(23, c, e)
        +F_b(22, c, e) + F_b(23, c, e));

    // ac_af: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[c,f]
    delta.ac_af = 0.5 * (
        -F_a(22, c, f) - F_a(23, c, f)
        +F_b(22, c, f) + F_b(23, c, f));

    // ac_bc: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[a,b]
    delta.ac_bc = 0.5 * (
        -F_a(8, a, b) - F_a(9, a, b)
        +F_b(8, a, b) + F_b(9, a, b));

    // ac_cd: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[a,d]
    delta.ac_cd = 0.5 * (
        -F_a(8, a, d) - F_a(9, a, d)
        +F_b(8, a, d) + F_b(9, a, d));

    // ac_ce: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[a,e]
    delta.ac_ce = 0.5 * (
        -F_a(8, a, e) - F_a(9, a, e)
        +F_b(8, a, e) + F_b(9, a, e));

    // ad_ae: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[d,e]
    delta.ad_ae = 0.5 * (
        -F_a(22, d, e) - F_a(23, d, e)
        +F_b(22, d, e) + F_b(23, d, e));

    // ad_af: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[d,f]
    delta.ad_af = 0.5 * (
        -F_a(22, d, f) - F_a(23, d, f)
        +F_b(22, d, f) + F_b(23, d, f));

    // ad_bd: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[a,b]
    delta.ad_bd = 0.5 * (
        +F_a(8, a, b) - F_a(9, a, b)
        -F_b(8, a, b) + F_b(9, a, b));

    // ad_cd: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[a,c]
    delta.ad_cd = 0.5 * (
        +F_a(8, a, c) - F_a(9, a, c)
        -F_b(8, a, c) + F_b(9, a, c));

    // ad_de: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[a,e]
    delta.ad_de = 0.5 * (
        +F_a(8, a, e) - F_a(9, a, e)
        -F_b(8, a, e) + F_b(9, a, e));

    // ae_af: common=a in alpha, L22(Ms=0) + L23(Ms=+1), Fock[e,f]
    delta.ae_af = 0.5 * (
        -F_a(22, e, f) - F_a(23, e, f)
        +F_b(22, e, f) + F_b(23, e, f));

    // ae_be: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[a,b]
    delta.ae_be = 0.5 * (
        +F_a(10, a, b) - F_a(11, a, b)
        -F_b(10, a, b) + F_b(11, a, b));

    // ae_ce: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[a,c]
    delta.ae_ce = 0.5 * (
        +F_a(10, a, c) - F_a(11, a, c)
        -F_b(10, a, c) + F_b(11, a, c));

    // ae_de: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[a,d]
    delta.ae_de = 0.5 * (
        +F_a(10, a, d) - F_a(11, a, d)
        -F_b(10, a, d) + F_b(11, a, d));

    // af_bf: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[a,b]
    delta.af_bf = 0.5 * (
        +F_a(22, a, b) - F_a(23, a, b)
        -F_b(22, a, b) + F_b(23, a, b));

    // af_cf: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[a,c]
    delta.af_cf = 0.5 * (
        +F_a(22, a, c) - F_a(23, a, c)
        -F_b(22, a, c) + F_b(23, a, c));

    // af_df: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[a,d]
    delta.af_df = 0.5 * (
        +F_a(22, a, d) - F_a(23, a, d)
        -F_b(22, a, d) + F_b(23, a, d));

    // af_ef: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[a,e]
    delta.af_ef = 0.5 * (
        +F_a(22, a, e) - F_a(23, a, e)
        -F_b(22, a, e) + F_b(23, a, e));

    // bc_be: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[c,e]
    delta.bc_be = 0.5 * (
        -F_a(10, c, e) - F_a(11, c, e)
        +F_b(10, c, e) + F_b(11, c, e));

    // bc_bf: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[c,f]
    delta.bc_bf = 0.5 * (
        -F_a(10, c, f) - F_a(11, c, f)
        +F_b(10, c, f) + F_b(11, c, f));

    // bc_cd: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[b,d]
    delta.bc_cd = 0.5 * (
        -F_a(8, b, d) - F_a(9, b, d)
        +F_b(8, b, d) + F_b(9, b, d));

    // bc_cf: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[b,f]
    delta.bc_cf = 0.5 * (
        -F_a(8, b, f) - F_a(9, b, f)
        +F_b(8, b, f) + F_b(9, b, f));

    // bd_be: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[d,e]
    delta.bd_be = 0.5 * (
        -F_a(10, d, e) - F_a(11, d, e)
        +F_b(10, d, e) + F_b(11, d, e));

    // bd_bf: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[d,f]
    delta.bd_bf = 0.5 * (
        -F_a(10, d, f) - F_a(11, d, f)
        +F_b(10, d, f) + F_b(11, d, f));

    // bd_cd: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[b,c]
    delta.bd_cd = 0.5 * (
        +F_a(8, b, c) - F_a(9, b, c)
        -F_b(8, b, c) + F_b(9, b, c));

    // bd_df: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[b,f]
    delta.bd_df = 0.5 * (
        +F_a(8, b, f) - F_a(9, b, f)
        -F_b(8, b, f) + F_b(9, b, f));

    // be_bf: common=b in alpha, L10(Ms=0) + L11(Ms=+1), Fock[e,f]
    delta.be_bf = 0.5 * (
        -F_a(10, e, f) - F_a(11, e, f)
        +F_b(10, e, f) + F_b(11, e, f));

    // be_ce: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[b,c]
    delta.be_ce = 0.5 * (
        +F_a(10, b, c) - F_a(11, b, c)
        -F_b(10, b, c) + F_b(11, b, c));

    // be_de: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[b,d]
    delta.be_de = 0.5 * (
        +F_a(10, b, d) - F_a(11, b, d)
        -F_b(10, b, d) + F_b(11, b, d));

    // be_ef: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[b,f]
    delta.be_ef = 0.5 * (
        +F_a(10, b, f) - F_a(11, b, f)
        -F_b(10, b, f) + F_b(11, b, f));

    // bf_cf: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[b,c]
    delta.bf_cf = 0.5 * (
        +F_a(22, b, c) - F_a(23, b, c)
        -F_b(22, b, c) + F_b(23, b, c));

    // bf_df: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[b,d]
    delta.bf_df = 0.5 * (
        +F_a(22, b, d) - F_a(23, b, d)
        -F_b(22, b, d) + F_b(23, b, d));

    // cd_ce: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[d,e]
    delta.cd_ce = 0.5 * (
        -F_a(8, d, e) - F_a(9, d, e)
        +F_b(8, d, e) + F_b(9, d, e));

    // cd_cf: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[d,f]
    delta.cd_cf = 0.5 * (
        -F_a(8, d, f) - F_a(9, d, f)
        +F_b(8, d, f) + F_b(9, d, f));

    // cd_de: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[c,e]
    delta.cd_de = 0.5 * (
        +F_a(8, c, e) - F_a(9, c, e)
        -F_b(8, c, e) + F_b(9, c, e));

    // cd_df: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[c,f]
    delta.cd_df = 0.5 * (
        +F_a(8, c, f) - F_a(9, c, f)
        -F_b(8, c, f) + F_b(9, c, f));

    // ce_cf: common=c in alpha, L8(Ms=0) + L9(Ms=+1), Fock[e,f]
    delta.ce_cf = 0.5 * (
        -F_a(8, e, f) - F_a(9, e, f)
        +F_b(8, e, f) + F_b(9, e, f));

    // ce_ef: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[c,f]
    delta.ce_ef = 0.5 * (
        +F_a(10, c, f) - F_a(11, c, f)
        -F_b(10, c, f) + F_b(11, c, f));

    // cf_ef: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[c,e]
    delta.cf_ef = 0.5 * (
        +F_a(22, c, e) - F_a(23, c, e)
        -F_b(22, c, e) + F_b(23, c, e));

    // de_df: common=d in beta (sign-flipped L0), L8(Ms=0) + L9(Ms=+1), Fock[e,f]
    delta.de_df = 0.5 * (
        +F_a(8, e, f) - F_a(9, e, f)
        -F_b(8, e, f) + F_b(9, e, f));

    // de_ef: common=e in beta (sign-flipped L0), L10(Ms=0) + L11(Ms=+1), Fock[d,f]
    delta.de_ef = 0.5 * (
        +F_a(10, d, f) - F_a(11, d, f)
        -F_b(10, d, f) + F_b(11, d, f));

    // df_ef: common=f in beta (sign-flipped L0), L22(Ms=0) + L23(Ms=+1), Fock[d,e]
    delta.df_ef = 0.5 * (
        +F_a(22, d, e) - F_a(23, d, e)
        -F_b(22, d, e) + F_b(23, d, e));

    // K2c: bare MO ERI lookup (4 distinct orbitals)
    // B50 scaling applied in compute_SI_energies() after fill_SI_hamiltonian()
    const int N = 6;
    const int N2 = 36;
    const int N3 = 216;

    // ab_de: ERI (a,b|d,e)
    delta.ab_de = active_eri[0*N3 + 1*N2 + 3*N + 4];

    // ab_df: ERI (a,b|d,f)
    delta.ab_df = active_eri[0*N3 + 1*N2 + 3*N + 5];

    // ab_ef: ERI (a,b|e,f)
    delta.ab_ef = active_eri[0*N3 + 1*N2 + 4*N + 5];

    // ac_de: ERI (a,c|d,e)
    delta.ac_de = active_eri[0*N3 + 2*N2 + 3*N + 4];

    // ac_df: ERI (a,c|d,f)
    delta.ac_df = active_eri[0*N3 + 2*N2 + 3*N + 5];

    // ac_ef: ERI (a,c|e,f)
    delta.ac_ef = active_eri[0*N3 + 2*N2 + 4*N + 5];

    // ad_be: ERI (a,d|b_,e_)
    delta.ad_be = active_eri[0*N3 + 3*N2 + 1*N + 4];

    // ad_bf: ERI (a,d|b,f)
    delta.ad_bf = active_eri[0*N3 + 3*N2 + 1*N + 5];

    // ad_ce: ERI (a,d|c,e)
    delta.ad_ce = active_eri[0*N3 + 3*N2 + 2*N + 4];

    // ad_cf: ERI (a,d|c,f)
    delta.ad_cf = active_eri[0*N3 + 3*N2 + 2*N + 5];

    // ae_bd: ERI (a,e|b_,d_)
    delta.ae_bd = active_eri[0*N3 + 4*N2 + 1*N + 3];

    // ae_bf: ERI (a,e|b,f)
    delta.ae_bf = active_eri[0*N3 + 4*N2 + 1*N + 5];

    // ae_cd: ERI (a,e|c_,d_)
    delta.ae_cd = active_eri[0*N3 + 4*N2 + 2*N + 3];

    // ae_cf: ERI (a,e|c,f)
    delta.ae_cf = active_eri[0*N3 + 4*N2 + 2*N + 5];

    // af_bd: ERI (a,f|b_,d_)
    delta.af_bd = active_eri[0*N3 + 5*N2 + 1*N + 3];

    // af_be: ERI (a,f|b_,e_)
    delta.af_be = active_eri[0*N3 + 5*N2 + 1*N + 4];

    // af_cd: ERI (a,f|c_,d_)
    delta.af_cd = active_eri[0*N3 + 5*N2 + 2*N + 3];

    // af_ce: ERI (a,f|c_,e_)
    delta.af_ce = active_eri[0*N3 + 5*N2 + 2*N + 4];

    // bc_de: ERI (b,c|d,e)
    delta.bc_de = active_eri[1*N3 + 2*N2 + 3*N + 4];

    // bc_df: ERI (b,c|d,f)
    delta.bc_df = active_eri[1*N3 + 2*N2 + 3*N + 5];

    // bc_ef: ERI (b,c|e,f)
    delta.bc_ef = active_eri[1*N3 + 2*N2 + 4*N + 5];

    // bd_ce: ERI (b,d|c,e)
    delta.bd_ce = active_eri[1*N3 + 3*N2 + 2*N + 4];

    // bd_cf: ERI (b,d|c,f)
    delta.bd_cf = active_eri[1*N3 + 3*N2 + 2*N + 5];

    // be_cd: ERI (b,e|c_,d_)
    delta.be_cd = active_eri[1*N3 + 4*N2 + 2*N + 3];

    // be_cf: ERI (b,e|c_,f_)
    delta.be_cf = active_eri[1*N3 + 4*N2 + 2*N + 5];

    // bf_cd: ERI (b,f|c_,d_)
    delta.bf_cd = active_eri[1*N3 + 5*N2 + 2*N + 3];

    // bf_ce: ERI (b,f|c_,e_)
    delta.bf_ce = active_eri[1*N3 + 5*N2 + 2*N + 4];

    return delta;
}

}  // anonymous namespace
void REKS66_Spin0_4SA_27SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& active_eri) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_af = lagrangians[0];
    double W_be = lagrangians[1];
    double W_cd = lagrangians[2];
    double W_ae = lagrangians.size() > 3 ? lagrangians[3] : 0.0;
    double W_bf = lagrangians.size() > 4 ? lagrangians[4] : 0.0;
    double W_ab = lagrangians.size() > 5 ? lagrangians[5] : 0.0;
    double W_ef = lagrangians.size() > 6 ? lagrangians[6] : 0.0;
    double W_ad = lagrangians.size() > 7 ? lagrangians[7] : 0.0;
    double W_cf = lagrangians.size() > 8 ? lagrangians[8] : 0.0;
    double W_ac = lagrangians.size() > 9 ? lagrangians[9] : 0.0;
    double W_df = lagrangians.size() > 10 ? lagrangians[10] : 0.0;
    double W_bd = lagrangians.size() > 11 ? lagrangians[11] : 0.0;
    double W_ce = lagrangians.size() > 12 ? lagrangians[12] : 0.0;
    double W_bc = lagrangians.size() > 13 ? lagrangians[13] : 0.0;
    double W_de = lagrangians.size() > 14 ? lagrangians[14] : 0.0;

    // Compute Delta integrals
    auto delta = compute_deltas(F_alpha_MO, F_beta_MO, active_mo_indices, active_eri);

    // Get PPS FONs (pair-level: orbital determines source)
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = pairs_[2].fon_p;
    double n0_d = pairs_[2].fon_q;
    double n0_e = pairs_[1].fon_q;
    double n0_f = pairs_[0].fon_q;

    // Get OSS1 FONs
    double m0_a = config_fon_p_[1][0];
    double m0_b = config_fon_p_[1][1];
    double m0_c = config_fon_p_[2][1];
    double m0_d = config_fon_q_[2][1];
    double m0_e = config_fon_q_[1][1];
    double m0_f = config_fon_q_[1][0];

    // OSS4 inter-pair FONs
    double m1_a = config_fon_p_[4][0];
    double m1_b = config_fon_p_[4][1];
    double m1_c = config_fon_p_[5][1];
    double m1_d = config_fon_q_[4][1];
    double m1_e = config_fon_q_[5][1];
    double m1_f = config_fon_q_[4][0];
    double sm1_a = std::sqrt(m1_a);
    double sm1_b = std::sqrt(m1_b);
    double sm1_c = std::sqrt(m1_c);
    double sm1_d = std::sqrt(m1_d);
    double sm1_e = std::sqrt(m1_e);
    double sm1_f = std::sqrt(m1_f);

    // OSS7 inter-pair FONs
    double m2_a = config_fon_p_[7][0];
    double m2_b = config_fon_p_[7][1];
    double m2_c = config_fon_p_[8][1];
    double m2_d = config_fon_q_[8][1];
    double m2_e = config_fon_q_[7][0];
    double m2_f = config_fon_q_[7][1];
    double sm2_a = std::sqrt(m2_a);
    double sm2_b = std::sqrt(m2_b);
    double sm2_c = std::sqrt(m2_c);
    double sm2_d = std::sqrt(m2_d);
    double sm2_e = std::sqrt(m2_e);
    double sm2_f = std::sqrt(m2_f);

    // OSS10 inter-pair FONs
    double m3_a = config_fon_p_[10][0];
    double m3_b = config_fon_p_[10][1];
    double m3_c = config_fon_p_[11][1];
    double m3_d = config_fon_q_[10][1];
    double m3_e = config_fon_q_[10][0];
    double m3_f = config_fon_q_[11][1];
    double sm3_a = std::sqrt(m3_a);
    double sm3_b = std::sqrt(m3_b);
    double sm3_c = std::sqrt(m3_c);
    double sm3_d = std::sqrt(m3_d);
    double sm3_e = std::sqrt(m3_e);
    double sm3_f = std::sqrt(m3_f);

    // OSS13 inter-pair FONs
    double m4_a = config_fon_p_[13][0];
    double m4_b = config_fon_p_[13][1];
    double m4_c = config_fon_p_[14][1];
    double m4_d = config_fon_q_[13][0];
    double m4_e = config_fon_q_[14][1];
    double m4_f = config_fon_q_[13][1];
    double sm4_a = std::sqrt(m4_a);
    double sm4_b = std::sqrt(m4_b);
    double sm4_c = std::sqrt(m4_c);
    double sm4_d = std::sqrt(m4_d);
    double sm4_e = std::sqrt(m4_e);
    double sm4_f = std::sqrt(m4_f);

    // OSS16 inter-pair FONs
    double m5_a = config_fon_p_[16][0];
    double m5_b = config_fon_p_[16][1];
    double m5_c = config_fon_p_[17][1];
    double m5_d = config_fon_q_[16][0];
    double m5_e = config_fon_q_[16][1];
    double m5_f = config_fon_q_[17][1];
    double sm5_a = std::sqrt(m5_a);
    double sm5_b = std::sqrt(m5_b);
    double sm5_c = std::sqrt(m5_c);
    double sm5_d = std::sqrt(m5_d);
    double sm5_e = std::sqrt(m5_e);
    double sm5_f = std::sqrt(m5_f);

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // ========================================================================
    // H[0][2]: PPS1-OSS2 coupling
    // ========================================================================
    double H0_2 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[0 * n + 2] = H[2 * n + 0] = H0_2;

    // ========================================================================
    // H[0][3]: PPS1-OSS3 coupling
    // ========================================================================
    double H0_3 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[0 * n + 3] = H[3 * n + 0] = H0_3;

    // ========================================================================
    // H[0][4]: PPS1-OSS4 coupling
    // ========================================================================
    double H0_4 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de;
    H[0 * n + 4] = H[4 * n + 0] = H0_4;

    // ========================================================================
    // H[0][5]: PPS1-OSS5 coupling
    // ========================================================================
    double H0_5 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de;
    H[0 * n + 5] = H[5 * n + 0] = H0_5;

    // ========================================================================
    // H[0][6]: PPS1-OSS6 coupling
    // ========================================================================
    double H0_6 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[0 * n + 6] = H[6 * n + 0] = H0_6;

    // ========================================================================
    // H[0][7]: PPS1-OSS7 coupling
    // ========================================================================
    double H0_7 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[0 * n + 7] = H[7 * n + 0] = H0_7;

    // ========================================================================
    // H[0][8]: PPS1-OSS8 coupling
    // ========================================================================
    double H0_8 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef;
    H[0 * n + 8] = H[8 * n + 0] = H0_8;

    // ========================================================================
    // H[0][9]: PPS1-OSS9 coupling
    // ========================================================================
    double H0_9 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef;
    H[0 * n + 9] = H[9 * n + 0] = H0_9;

    // ========================================================================
    // H[0][10]: PPS1-OSS10 coupling
    // ========================================================================
    double H0_10 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.ce_ef;
    H[0 * n + 10] = H[10 * n + 0] = H0_10;

    // ========================================================================
    // H[0][11]: PPS1-OSS11 coupling
    // ========================================================================
    double H0_11 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bf_df
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bf_df;
    H[0 * n + 11] = H[11 * n + 0] = H0_11;

    // ========================================================================
    // H[0][12]: PPS1-OSS12 coupling
    // ========================================================================
    double H0_12 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef;
    H[0 * n + 12] = H[12 * n + 0] = H0_12;

    // ========================================================================
    // H[0][13]: PPS1-OSS13 coupling
    // ========================================================================
    double H0_13 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cf_ef
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.cf_ef;
    H[0 * n + 13] = H[13 * n + 0] = H0_13;

    // ========================================================================
    // H[0][14]: PPS1-OSS14 coupling
    // ========================================================================
    double H0_14 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef;
    H[0 * n + 14] = H[14 * n + 0] = H0_14;

    // ========================================================================
    // H[0][15]: PPS1-OSS15 coupling
    // ========================================================================
    double H0_15 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ae_de
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df;
    H[0 * n + 15] = H[15 * n + 0] = H0_15;

    // ========================================================================
    // H[0][16]: PPS1-OSS16 coupling
    // ========================================================================
    double H0_16 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df;
    H[0 * n + 16] = H[16 * n + 0] = H0_16;

    // ========================================================================
    // H[0][17]: PPS1-OSS17 coupling
    // ========================================================================
    double H0_17 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[0 * n + 17] = H[17 * n + 0] = H0_17;

    // ========================================================================
    // H[0][18]: PPS1-OSS18 coupling
    // ========================================================================
    double H0_18 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df;
    H[0 * n + 18] = H[18 * n + 0] = H0_18;

    // H[0][19]: PPS1-DES1 = 0
    H[0 * n + 19] = H[19 * n + 0] = 0.0;

    // H[0][20]: PPS1-DES2 = 0
    H[0 * n + 20] = H[20 * n + 0] = 0.0;

    // H[0][21]: PPS1-DES3 = 0
    H[0 * n + 21] = H[21 * n + 0] = 0.0;

    // H[0][22]: PPS1-TOSS_SPS1_0 = 0
    H[0 * n + 22] = H[22 * n + 0] = 0.0;

    // H[0][24]: PPS1-TOSS_SPS1_2 = 0
    H[0 * n + 24] = H[24 * n + 0] = 0.0;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling
    // ========================================================================
    double H1_2 = -0.25 * std::sqrt(m0_a * m0_a * m0_b * m0_c) * delta.bc_de
                   - 0.25 * std::sqrt(m0_a * m0_a * m0_d * m0_e) * delta.bc_de
                   - 0.25 * std::sqrt(m0_b * m0_c * m0_f * m0_f) * delta.bc_de
                   - 0.25 * std::sqrt(m0_d * m0_e * m0_f * m0_f) * delta.bc_de
                   + 0.25 * std::sqrt(m0_a * m0_a * m0_b * m0_d) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_a * m0_a * m0_c * m0_e) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_b * m0_d * m0_f * m0_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_c * m0_e * m0_f * m0_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_a * m0_a * m0_b * m0_c) * delta.be_cd
                   - 0.25 * std::sqrt(m0_a * m0_a * m0_b * m0_d) * delta.be_cd
                   - 0.25 * std::sqrt(m0_a * m0_a * m0_c * m0_e) * delta.be_cd
                   + 0.25 * std::sqrt(m0_a * m0_a * m0_d * m0_e) * delta.be_cd
                   + 0.25 * std::sqrt(m0_b * m0_c * m0_f * m0_f) * delta.be_cd
                   - 0.25 * std::sqrt(m0_b * m0_d * m0_f * m0_f) * delta.be_cd
                   - 0.25 * std::sqrt(m0_c * m0_e * m0_f * m0_f) * delta.be_cd
                   + 0.25 * std::sqrt(m0_d * m0_e * m0_f * m0_f) * delta.be_cd;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;

    // ========================================================================
    // H[1][3]: OSS1-OSS3 coupling
    // ========================================================================
    double H1_3 = -0.25 * std::sqrt(m0_a * m0_b * m0_b * m0_c) * delta.ac_df
                   - 0.25 * std::sqrt(m0_a * m0_c * m0_e * m0_e) * delta.ac_df
                   - 0.25 * std::sqrt(m0_b * m0_b * m0_d * m0_f) * delta.ac_df
                   - 0.25 * std::sqrt(m0_d * m0_e * m0_e * m0_f) * delta.ac_df
                   + 0.25 * std::sqrt(m0_a * m0_b * m0_b * m0_d) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_a * m0_d * m0_e * m0_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_b * m0_b * m0_c * m0_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_c * m0_e * m0_e * m0_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_a * m0_b * m0_b * m0_c) * delta.af_cd
                   - 0.25 * std::sqrt(m0_a * m0_b * m0_b * m0_d) * delta.af_cd
                   + 0.25 * std::sqrt(m0_a * m0_c * m0_e * m0_e) * delta.af_cd
                   - 0.25 * std::sqrt(m0_a * m0_d * m0_e * m0_e) * delta.af_cd
                   - 0.25 * std::sqrt(m0_b * m0_b * m0_c * m0_f) * delta.af_cd
                   + 0.25 * std::sqrt(m0_b * m0_b * m0_d * m0_f) * delta.af_cd
                   - 0.25 * std::sqrt(m0_c * m0_e * m0_e * m0_f) * delta.af_cd
                   + 0.25 * std::sqrt(m0_d * m0_e * m0_e * m0_f) * delta.af_cd;
    H[1 * n + 3] = H[3 * n + 1] = H1_3;

    // ========================================================================
    // H[1][4]: OSS1-OSS4 coupling
    // ========================================================================
    double H1_4 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_b) * W_de
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_d) * W_de
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_f) * W_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_d) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_b) * delta.bd_be
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_d * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_b * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_d) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_f) * delta.cd_ce;
    H[1 * n + 4] = H[4 * n + 1] = H1_4;

    // ========================================================================
    // H[1][5]: OSS1-OSS5 coupling
    // ========================================================================
    double H1_5 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_c) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_e) * W_bc
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_c * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_e * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_c * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_e * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_a * m1_e) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_a * m1_c) * delta.be_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_e * m1_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_c * m1_f) * delta.be_ce;
    H[1 * n + 5] = H[5 * n + 1] = H1_5;

    // ========================================================================
    // H[1][6]: OSS1-OSS6 coupling
    // ========================================================================
    double H1_6 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_b * m1_c) * delta.ac_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_e) * delta.ac_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_d * m1_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_c) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m1_b * m1_c) * delta.af_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m1_d * m1_e) * delta.af_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m1_b * m1_c) * delta.af_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m1_d * m1_e) * delta.af_cd;
    H[1 * n + 6] = H[6 * n + 1] = H1_6;

    // ========================================================================
    // H[1][7]: OSS1-OSS7 coupling
    // ========================================================================
    double H1_7 = 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[116]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[117]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[118]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_f) * E_micro[119]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[130]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[131]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[135]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_e) * E_micro[136]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[13]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[14]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[15]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_a * m2_b) * E_micro[16]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[170]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[174]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[181]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[185]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[220]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[225]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_b * m2_e) * E_micro[234]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[239]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[25]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[26]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[279]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[27]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[280]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[285]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_a * m2_f) * E_micro[286]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_a * m2_b) * E_micro[28]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[303]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[304]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[305]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[306]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[332]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[333]
                   - 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[338]
                   + 0.125 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_b * m2_e) * E_micro[339]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[47]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[48]
                   - 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[49]
                   + 0.125 * std::sqrt(m0_a * m0_e) * std::sqrt(m2_e * m2_f) * E_micro[50]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[59]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[60]
                   + 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[61]
                   - 0.125 * std::sqrt(m0_b * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[62]
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[66]
                   + 0.5 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f) * E_micro[67]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[77]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[78]
                   - 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[82]
                   + 0.125 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_f) * E_micro[83]
                   + 0.5 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b) * E_micro[8]
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b) * E_micro[9];
    H[1 * n + 7] = H[7 * n + 1] = H1_7;

    // ========================================================================
    // H[1][8]: OSS1-OSS8 coupling
    // ========================================================================
    double H1_8 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_c) * delta.bc_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_c) * delta.bf_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_d) * delta.bf_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_e) * delta.bf_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_e) * delta.bf_cd;
    H[1 * n + 8] = H[8 * n + 1] = H1_8;

    // ========================================================================
    // H[1][9]: OSS1-OSS9 coupling
    // ========================================================================
    double H1_9 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_c) * delta.ac_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_f) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_c) * delta.ae_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_b * m2_d) * delta.ae_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_c * m2_f) * delta.ae_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_d * m2_f) * delta.ae_cd;
    H[1 * n + 9] = H[9 * n + 1] = H1_9;

    // ========================================================================
    // H[1][10]: OSS1-OSS10 coupling
    // ========================================================================
    double H1_10 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_b) * W_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_e) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_d * m3_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_a * m3_b) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_b * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_a * m3_d) * delta.de_ef
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_e) * delta.de_ef;
    H[1 * n + 10] = H[10 * n + 1] = H1_10;

    // ========================================================================
    // H[1][11]: OSS1-OSS11 coupling
    // ========================================================================
    double H1_11 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_c) * W_bc
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_e * m3_f) * W_bc
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_e) * delta.ab_ac
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_a * m3_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_e * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_a * m3_c) * delta.be_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_e * m3_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_a * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_c * m3_e) * delta.bf_cf;
    H[1 * n + 11] = H[11 * n + 1] = H1_11;

    // ========================================================================
    // H[1][12]: OSS1-OSS12 coupling
    // ========================================================================
    double H1_12 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_b * m3_c) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_d) * delta.ac_de
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_f) * delta.ac_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_f) * delta.ac_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m3_c * m3_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m3_b * m3_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd;
    H[1 * n + 12] = H[12 * n + 1] = H1_12;

    // ========================================================================
    // H[1][13]: OSS1-OSS13 coupling
    // ========================================================================
    double H1_13 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_b) * W_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_a * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_b) * delta.bd_be
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_d * m4_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_f) * delta.df_ef
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_b * m4_d) * delta.df_ef;
    H[1 * n + 13] = H[13 * n + 1] = H1_13;

    // ========================================================================
    // H[1][14]: OSS1-OSS14 coupling
    // ========================================================================
    double H1_14 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_c) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_d) * delta.bc_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_a * m4_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_d * m4_e) * delta.bf_cd;
    H[1 * n + 14] = H[14 * n + 1] = H1_14;

    // ========================================================================
    // H[1][15]: OSS1-OSS15 coupling
    // ========================================================================
    double H1_15 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_c) * W_ac
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_e * m4_f) * W_ac
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_b * m4_e) * delta.ab_bc
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_c * m4_f) * delta.ab_bc
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_e * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m4_b * m4_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m4_c * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m4_e * m4_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m4_b * m4_c) * delta.af_cf;
    H[1 * n + 15] = H[15 * n + 1] = H1_15;

    // ========================================================================
    // H[1][16]: OSS1-OSS16 coupling
    // ========================================================================
    double H1_16 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_b) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_e) * W_df
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_d) * W_df
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_e) * W_df
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_d) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_d * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_a * m5_b) * delta.ad_af
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_a * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_e) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_e) * delta.cd_cf;
    H[1 * n + 16] = H[16 * n + 1] = H1_16;

    // ========================================================================
    // H[1][17]: OSS1-OSS17 coupling
    // ========================================================================
    double H1_17 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_c) * delta.bc_de
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_c) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_d * m5_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_d * m5_f) * delta.be_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_d * m5_f) * delta.be_cd;
    H[1 * n + 17] = H[17 * n + 1] = H1_17;

    // ========================================================================
    // H[1][18]: OSS1-OSS18 coupling
    // ========================================================================
    double H1_18 = -0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_c) * W_ac
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_c * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_f) * W_ac
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_e * m5_f) * W_ac
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_c * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_e * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m5_b * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(m5_e * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(m5_b * m5_c) * delta.af_cf
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m5_c * m5_e) * delta.af_cf;
    H[1 * n + 18] = H[18 * n + 1] = H1_18;

    // ========================================================================
    // H[1][19]: OSS1-DES1 coupling
    // ========================================================================
    double H1_19 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[1 * n + 19] = H[19 * n + 1] = H1_19;

    // ========================================================================
    // H[1][20]: OSS1-DES2 coupling
    // ========================================================================
    double H1_20 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd;
    H[1 * n + 20] = H[20 * n + 1] = H1_20;

    // ========================================================================
    // H[1][21]: OSS1-DES3 coupling
    // ========================================================================
    double H1_21 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   + 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_a * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_cd
                   - 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m0_b * m0_f) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   - 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(n0_a * n0_d * n0_e) * W_cd;
    H[1 * n + 21] = H[21 * n + 1] = H1_21;

    // ========================================================================
    // H[1][22]: OSS1-TOSS_SPS1_0 coupling
    // ========================================================================
    double H1_22 = 0.5 * std::sqrt(m0_a * m0_e) * delta.ab_ef
                   + 0.5 * std::sqrt(m0_b * m0_f) * delta.ab_ef
                   - 0.5 * std::sqrt(m0_a * m0_b) * delta.ae_bf
                   - 0.5 * std::sqrt(m0_e * m0_f) * delta.ae_bf
                   + 0.5 * std::sqrt(m0_a * m0_b) * delta.af_be
                   - 0.5 * std::sqrt(m0_a * m0_e) * delta.af_be
                   - 0.5 * std::sqrt(m0_b * m0_f) * delta.af_be
                   + 0.5 * std::sqrt(m0_e * m0_f) * delta.af_be;
    H[1 * n + 22] = H[22 * n + 1] = H1_22;

    // H[1][23]: OSS1-TOSS_SPS1_1 = 0
    H[1 * n + 23] = H[23 * n + 1] = 0.0;

    // ========================================================================
    // H[1][24]: OSS1-TOSS_SPS1_2 coupling
    // ========================================================================
    double H1_24 = (std::sqrt(3.0) / 2.0) * std::sqrt(m0_a * m0_e) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_f) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_a * m0_b) * delta.ae_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_e * m0_f) * delta.ae_bf
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_a * m0_b) * delta.af_be
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_a * m0_e) * delta.af_be
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_b * m0_f) * delta.af_be
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_e * m0_f) * delta.af_be;
    H[1 * n + 24] = H[24 * n + 1] = H1_24;

    // H[1][25]: OSS1-TOSS_SPS1_3 = 0
    H[1 * n + 25] = H[25 * n + 1] = 0.0;

    // H[1][26]: OSS1-TOSS_SPS1_4 = 0
    H[1 * n + 26] = H[26 * n + 1] = 0.0;

    // ========================================================================
    // H[2][3]: OSS2-OSS3 coupling
    // ========================================================================
    double H2_3 = -0.25 * std::sqrt(m0_a * m0_b * m0_c * m0_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_a * m0_b * m0_d * m0_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_c * m0_c * m0_e * m0_f) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_d * m0_d * m0_e * m0_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m0_a * m0_c * m0_c * m0_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_a * m0_d * m0_d * m0_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_b * m0_c * m0_c * m0_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_b * m0_d * m0_d * m0_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_a * m0_b * m0_c * m0_c) * delta.af_be
                   + 0.25 * std::sqrt(m0_a * m0_b * m0_d * m0_d) * delta.af_be
                   - 0.25 * std::sqrt(m0_a * m0_c * m0_c * m0_e) * delta.af_be
                   - 0.25 * std::sqrt(m0_a * m0_d * m0_d * m0_e) * delta.af_be
                   - 0.25 * std::sqrt(m0_b * m0_c * m0_c * m0_f) * delta.af_be
                   - 0.25 * std::sqrt(m0_b * m0_d * m0_d * m0_f) * delta.af_be
                   + 0.25 * std::sqrt(m0_c * m0_c * m0_e * m0_f) * delta.af_be
                   + 0.25 * std::sqrt(m0_d * m0_d * m0_e * m0_f) * delta.af_be;
    H[2 * n + 3] = H[3 * n + 2] = H2_3;

    // ========================================================================
    // H[2][4]: OSS2-OSS4 coupling
    // ========================================================================
    double H2_4 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_b) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_d) * W_bc
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_f) * W_bc
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_d) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_d * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_b * m1_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_b) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_d) * delta.be_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_f) * delta.be_ce;
    H[2 * n + 4] = H[4 * n + 2] = H2_4;

    // ========================================================================
    // H[2][5]: OSS2-OSS5 coupling
    // ========================================================================
    double H2_5 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_c) * W_de
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_e) * W_de
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_c * m1_f) * W_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_e * m1_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_c) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_e) * delta.bd_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_c * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_e * m1_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_a * m1_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_a * m1_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_e * m1_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_c * m1_f) * delta.cd_ce;
    H[2 * n + 5] = H[5 * n + 2] = H2_5;

    // ========================================================================
    // H[2][6]: OSS2-OSS6 coupling
    // ========================================================================
    double H2_6 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_b * m1_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_d * m1_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m1_b * m1_c) * delta.af_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m1_d * m1_e) * delta.af_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m1_b * m1_c) * delta.af_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m1_d * m1_e) * delta.af_be;
    H[2 * n + 6] = H[6 * n + 2] = H2_6;

    // ========================================================================
    // H[2][7]: OSS2-OSS7 coupling
    // ========================================================================
    double H2_7 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_b) * delta.bc_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_e * m2_f) * delta.bc_de
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_b) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_e * m2_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_b) * delta.be_cd
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_b) * delta.be_cd
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_e * m2_f) * delta.be_cd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_e * m2_f) * delta.be_cd;
    H[2 * n + 7] = H[7 * n + 2] = H2_7;

    // ========================================================================
    // H[2][8]: OSS2-OSS8 coupling
    // ========================================================================
    double H2_8 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_c) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_d) * W_ef
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_e) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_e) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_c * m2_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_d * m2_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_a * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_a * m2_d) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_a * m2_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_a * m2_d) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_e) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_e) * delta.be_bf;
    H[2 * n + 8] = H[8 * n + 2] = H2_8;

    // ========================================================================
    // H[2][9]: OSS2-OSS9 coupling
    // ========================================================================
    double H2_9 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_b * m2_c) * W_ab
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_b * m2_d) * W_ab
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_f) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_f) * W_ab
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_b * m2_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_b * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_c * m2_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_d * m2_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m2_c * m2_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m2_d * m2_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m2_b * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m2_b * m2_d) * delta.af_bf;
    H[2 * n + 9] = H[9 * n + 2] = H2_9;

    // ========================================================================
    // H[2][10]: OSS2-OSS10 coupling
    // ========================================================================
    double H2_10 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_b) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_d) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_b) * delta.be_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_e) * delta.be_cf
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_d) * delta.bf_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_e) * delta.bf_ce;
    H[2 * n + 10] = H[10 * n + 2] = H2_10;

    // ========================================================================
    // H[2][11]: OSS2-OSS11 coupling
    // ========================================================================
    double H2_11 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_c) * W_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_e * m3_f) * W_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_c * m3_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_a * m3_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_a * m3_c) * delta.bd_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_e * m3_f) * delta.bd_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_e * m3_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_a * m3_f) * delta.df_ef
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_c * m3_e) * delta.df_ef;
    H[2 * n + 11] = H[11 * n + 2] = H2_11;

    // ========================================================================
    // H[2][12]: OSS2-OSS12 coupling
    // ========================================================================
    double H2_12 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_b * m3_c) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_f) * W_ab
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_c * m3_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_c * m3_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_b * m3_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m3_b * m3_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m3_d * m3_f) * delta.ae_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m3_d * m3_f) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m3_b * m3_c) * delta.af_bf;
    H[2 * n + 12] = H[12 * n + 2] = H2_12;

    // ========================================================================
    // H[2][13]: OSS2-OSS13 coupling
    // ========================================================================
    double H2_13 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_b) * W_bc
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_f) * W_bc
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_a * m4_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_a * m4_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_d * m4_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_b) * delta.be_ce
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_f) * delta.be_ce
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_b * m4_d) * delta.bf_cf;
    H[2 * n + 13] = H[13 * n + 2] = H2_13;

    // ========================================================================
    // H[2][14]: OSS2-OSS14 coupling
    // ========================================================================
    double H2_14 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_c) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_e) * W_ef
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_d * m4_e) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_a * m4_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_d * m4_e) * delta.be_bf
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_a * m4_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_c * m4_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_a * m4_e) * delta.de_df
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_d) * delta.de_df;
    H[2 * n + 14] = H[14 * n + 2] = H2_14;

    // ========================================================================
    // H[2][15]: OSS2-OSS15 coupling
    // ========================================================================
    double H2_15 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_b * m4_c) * delta.ab_de
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_e) * delta.ab_de
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_f) * delta.ab_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_e * m4_f) * delta.ab_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m4_b * m4_c) * delta.ad_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m4_e * m4_f) * delta.ad_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(m4_b * m4_e) * delta.ae_bd
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(m4_c * m4_f) * delta.ae_bd;
    H[2 * n + 15] = H[15 * n + 2] = H2_15;

    // ========================================================================
    // H[2][16]: OSS2-OSS16 coupling
    // ========================================================================
    double H2_16 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_b) * delta.bc_ef
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_b) * delta.be_cf
                   - 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_d) * delta.be_cf
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_e) * delta.be_cf;
    H[2 * n + 16] = H[16 * n + 2] = H2_16;

    // ========================================================================
    // H[2][17]: OSS2-OSS17 coupling
    // ========================================================================
    double H2_17 = -0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[101]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[102]
                   + 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c) * E_micro[10]
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c) * E_micro[11]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[12]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[13]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[15]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[161]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[163]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[167]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[176]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[177]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_c) * E_micro[17]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[195]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[197]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[201]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[203]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_d) * E_micro[207]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[212]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[228]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_c * m5_d) * E_micro[231]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[247]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[252]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_a * m5_f) * E_micro[256]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[317]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[318]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[323]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[324]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[329]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[330]
                   + 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[336]
                   - 0.125 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_c * m5_d) * E_micro[337]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[33]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[34]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[36]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[37]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[38]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_a * m5_c) * E_micro[39]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[41]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_d * m5_f) * E_micro[42]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[58]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[60]
                   - 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[62]
                   + 0.125 * std::sqrt(m0_c * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[63]
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[64]
                   + 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f) * E_micro[65]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[80]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[81]
                   + 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[89]
                   - 0.125 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_f) * E_micro[90]
                   + 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[95]
                   - 0.125 * std::sqrt(m0_a * m0_d) * std::sqrt(m5_a * m5_f) * E_micro[96];
    H[2 * n + 17] = H[17 * n + 2] = H2_17;

    // ========================================================================
    // H[2][18]: OSS2-OSS18 coupling
    // ========================================================================
    double H2_18 = -0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_b * m5_c) * delta.ab_de
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_e * m5_f) * delta.ab_de
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_b * m5_c) * delta.ad_be
                   - 0.5 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_c * m5_e) * delta.ad_be
                   - 0.5 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_b * m5_f) * delta.ad_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_e * m5_f) * delta.ad_be;
    H[2 * n + 18] = H[18 * n + 2] = H2_18;

    // ========================================================================
    // H[2][19]: OSS2-DES1 coupling
    // ========================================================================
    double H2_19 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be;
    H[2 * n + 19] = H[19 * n + 2] = H2_19;

    // ========================================================================
    // H[2][20]: OSS2-DES2 coupling
    // ========================================================================
    double H2_20 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[2 * n + 20] = H[20 * n + 2] = H2_20;

    // ========================================================================
    // H[2][21]: OSS2-DES3 coupling
    // ========================================================================
    double H2_21 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   + 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_a * m0_d) * std::sqrt(n0_d * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m0_c * m0_f) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   - 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(n0_a * n0_d * n0_e) * W_be;
    H[2 * n + 21] = H[21 * n + 2] = H2_21;

    // ========================================================================
    // H[2][22]: OSS2-TOSS_SPS1_0 coupling
    // ========================================================================
    double H2_22 = 0.5 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   + 0.5 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.5 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m0_a * m0_c) * delta.af_cd
                   - 0.5 * std::sqrt(m0_a * m0_d) * delta.af_cd
                   - 0.5 * std::sqrt(m0_c * m0_f) * delta.af_cd
                   + 0.5 * std::sqrt(m0_d * m0_f) * delta.af_cd;
    H[2 * n + 22] = H[22 * n + 2] = H2_22;

    // H[2][23]: OSS2-TOSS_SPS1_1 = 0
    H[2 * n + 23] = H[23 * n + 2] = 0.0;

    // H[2][24]: OSS2-TOSS_SPS1_2 = 0
    H[2 * n + 24] = H[24 * n + 2] = 0.0;

    // ========================================================================
    // H[2][25]: OSS2-TOSS_SPS1_3 coupling
    // ========================================================================
    double H2_25 = -0.5 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   - 0.5 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.5 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m0_d * m0_f) * delta.ad_cf
                   - 0.166667 * std::sqrt(m0_a * m0_c) * delta.af_cd
                   - 0.166667 * std::sqrt(m0_a * m0_d) * delta.af_cd
                   - 0.166667 * std::sqrt(m0_c * m0_f) * delta.af_cd
                   - 0.166667 * std::sqrt(m0_d * m0_f) * delta.af_cd;
    H[2 * n + 25] = H[25 * n + 2] = H2_25;

    // ========================================================================
    // H[2][26]: OSS2-TOSS_SPS1_4 coupling
    // ========================================================================
    double H2_26 = -0.707107 * std::sqrt(m0_a * m0_d) * delta.ac_df
                   - 0.707107 * std::sqrt(m0_c * m0_f) * delta.ac_df
                   - 0.707107 * std::sqrt(m0_a * m0_c) * delta.ad_cf
                   - 0.707107 * std::sqrt(m0_d * m0_f) * delta.ad_cf
                   - 0.235702 * std::sqrt(m0_a * m0_c) * delta.af_cd
                   - 0.235702 * std::sqrt(m0_a * m0_d) * delta.af_cd
                   - 0.235702 * std::sqrt(m0_c * m0_f) * delta.af_cd
                   - 0.235702 * std::sqrt(m0_d * m0_f) * delta.af_cd;
    H[2 * n + 26] = H[26 * n + 2] = H2_26;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling
    // ========================================================================
    double H3_4 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_d) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_b) * delta.af_ce
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_f) * delta.af_ce
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_d) * delta.af_ce
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_f) * delta.af_ce;
    H[3 * n + 4] = H[4 * n + 3] = H3_4;

    // ========================================================================
    // H[3][5]: OSS3-OSS5 coupling
    // ========================================================================
    double H3_5 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_c) * delta.ab_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_e * m1_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_e) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_a * m1_c) * delta.af_bd
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_f) * delta.af_bd
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_a * m1_e) * delta.af_bd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_e * m1_f) * delta.af_bd;
    H[3 * n + 5] = H[5 * n + 3] = H3_5;

    // ========================================================================
    // H[3][6]: OSS3-OSS6 coupling
    // ========================================================================
    double H3_6 = 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[132]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[133]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[140]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_e) * E_micro[142]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[147]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[148]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[152]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_e) * E_micro[154]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[162]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[165]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[168]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[175]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[179]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[192]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[196]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[198]
                   - 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[204]
                   + 0.125 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_c * m1_d) * E_micro[208]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[213]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[226]
                   + 0.5 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c) * E_micro[22]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_c * m1_d) * E_micro[232]
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c) * E_micro[23]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[245]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[24]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[250]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_b * m1_e) * E_micro[254]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[25]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[263]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[264]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[268]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[270]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[275]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[276]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[27]
                   - 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[281]
                   + 0.125 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_c * m1_d) * E_micro[283]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_b * m1_c) * E_micro[29]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[32]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[33]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[35]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[36]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[38]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_b * m1_c) * E_micro[40]
                   - 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[41]
                   + 0.125 * std::sqrt(m0_b * m0_d) * std::sqrt(m1_d * m1_e) * E_micro[43]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[46]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[47]
                   - 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[49]
                   + 0.125 * std::sqrt(m0_c * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[51]
                   + 0.5 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[52]
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e) * E_micro[53];
    H[3 * n + 6] = H[6 * n + 3] = H3_6;

    // ========================================================================
    // H[3][7]: OSS3-OSS7 coupling
    // ========================================================================
    double H3_7 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_b) * delta.ac_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_e * m2_f) * delta.ac_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_b) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_e * m2_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_e * m2_f) * delta.af_cd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_e * m2_f) * delta.af_cd;
    H[3 * n + 7] = H[7 * n + 3] = H3_7;

    // ========================================================================
    // H[3][8]: OSS3-OSS8 coupling
    // ========================================================================
    double H3_8 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_c) * W_ab
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_d) * W_ab
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_e) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_e) * W_ab
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_c * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_d * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_a * m2_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_a * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_a * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_a * m2_d) * delta.af_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_e) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_e) * delta.af_bf;
    H[3 * n + 8] = H[8 * n + 3] = H3_8;

    // ========================================================================
    // H[3][9]: OSS3-OSS9 coupling
    // ========================================================================
    double H3_9 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_b * m2_c) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_b * m2_d) * W_ef
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_f) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_f) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_b * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_b * m2_d) * delta.ae_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_c * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_d * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m2_c * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m2_d * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m2_b * m2_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m2_b * m2_d) * delta.be_bf;
    H[3 * n + 9] = H[9 * n + 3] = H3_9;

    // ========================================================================
    // H[3][10]: OSS3-OSS10 coupling
    // ========================================================================
    double H3_10 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_b) * W_ac
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_e) * W_ac
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_d) * delta.ab_bc
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_b * m3_e) * delta.ab_bc
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_d * m3_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_a * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_b) * delta.af_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_e) * delta.af_cf;
    H[3 * n + 10] = H[10 * n + 3] = H3_10;

    // ========================================================================
    // H[3][11]: OSS3-OSS11 coupling
    // ========================================================================
    double H3_11 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_c) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_e) * delta.ab_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_e * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_a * m3_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_e) * delta.ad_bf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_e * m3_f) * delta.af_bd;
    H[3 * n + 11] = H[11 * n + 3] = H3_11;

    // ========================================================================
    // H[3][12]: OSS3-OSS12 coupling
    // ========================================================================
    double H3_12 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_c) * W_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_f) * W_ef
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_c) * delta.ae_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_d * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_d * m3_f) * delta.be_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_b * m3_c) * delta.be_bf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m3_b * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m3_c * m3_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m3_b * m3_f) * delta.de_df
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m3_c * m3_d) * delta.de_df;
    H[3 * n + 12] = H[12 * n + 3] = H3_12;

    // ========================================================================
    // H[3][13]: OSS3-OSS13 coupling
    // ========================================================================
    double H3_13 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_b) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_d) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_d) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_f) * delta.af_ce;
    H[3 * n + 13] = H[13 * n + 3] = H3_13;

    // ========================================================================
    // H[3][14]: OSS3-OSS14 coupling
    // ========================================================================
    double H3_14 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_c) * W_ab
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_e) * W_ab
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_c * m4_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_e) * delta.ac_bc
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_c * m4_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_a * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_d * m4_e) * delta.ae_be
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_a * m4_c) * delta.ae_be
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_a * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_d * m4_e) * delta.af_bf;
    H[3 * n + 14] = H[14 * n + 3] = H3_14;

    // ========================================================================
    // H[3][15]: OSS3-OSS15 coupling
    // ========================================================================
    double H3_15 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_b * m4_c) * W_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_e * m4_f) * W_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_b * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_e * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m4_c * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m4_b * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_e * m4_f) * delta.cd_cf
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m4_b * m4_e) * delta.de_ef
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m4_c * m4_f) * delta.de_ef;
    H[3 * n + 15] = H[15 * n + 3] = H3_15;

    // ========================================================================
    // H[3][16]: OSS3-OSS16 coupling
    // ========================================================================
    double H3_16 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_b) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_d) * W_ac
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_e) * W_ac
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_a * m5_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_d * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_a * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_b) * delta.af_cf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_d) * delta.af_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_e) * delta.af_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_e) * delta.af_cf;
    H[3 * n + 16] = H[16 * n + 3] = H3_16;

    // ========================================================================
    // H[3][17]: OSS3-OSS17 coupling
    // ========================================================================
    double H3_17 = -0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_d * m5_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_a * m5_c) * delta.af_be
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_d * m5_f) * delta.af_be
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_a * m5_c) * delta.af_be
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_d * m5_f) * delta.af_be;
    H[3 * n + 17] = H[17 * n + 3] = H3_17;

    // ========================================================================
    // H[3][18]: OSS3-OSS18 coupling
    // ========================================================================
    double H3_18 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_c) * W_df
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_f) * W_df
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_c * m5_e) * W_df
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_e * m5_f) * W_df
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_c) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_c * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_e * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m5_b * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(m5_b * m5_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(m5_e * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m5_c * m5_e) * delta.cd_cf;
    H[3 * n + 18] = H[18 * n + 3] = H3_18;

    // ========================================================================
    // H[3][19]: OSS3-DES1 coupling
    // ========================================================================
    double H3_19 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af;
    H[3 * n + 19] = H[19 * n + 3] = H3_19;

    // ========================================================================
    // H[3][20]: OSS3-DES2 coupling
    // ========================================================================
    double H3_20 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   - 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_d * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   - 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_b * n0_d * n0_f) * W_af;
    H[3 * n + 20] = H[20 * n + 3] = H3_20;

    // ========================================================================
    // H[3][21]: OSS3-DES3 coupling
    // ========================================================================
    double H3_21 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m0_b * m0_d) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_c * m0_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[3 * n + 21] = H[21 * n + 3] = H3_21;

    // ========================================================================
    // H[3][22]: OSS3-TOSS_SPS1_0 coupling
    // ========================================================================
    double H3_22 = 0.5 * std::sqrt(m0_b * m0_d) * delta.bc_de
                   + 0.5 * std::sqrt(m0_c * m0_e) * delta.bc_de
                   - 0.5 * std::sqrt(m0_b * m0_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m0_d * m0_e) * delta.bd_ce
                   + 0.5 * std::sqrt(m0_b * m0_c) * delta.be_cd
                   - 0.5 * std::sqrt(m0_b * m0_d) * delta.be_cd
                   - 0.5 * std::sqrt(m0_c * m0_e) * delta.be_cd
                   + 0.5 * std::sqrt(m0_d * m0_e) * delta.be_cd;
    H[3 * n + 22] = H[22 * n + 3] = H3_22;

    // ========================================================================
    // H[3][23]: OSS3-TOSS_SPS1_1 coupling
    // ========================================================================
    double H3_23 = (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_d) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_c * m0_e) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_b * m0_c) * delta.bd_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m0_d * m0_e) * delta.bd_ce
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_b * m0_c) * delta.be_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_b * m0_d) * delta.be_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_c * m0_e) * delta.be_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m0_d * m0_e) * delta.be_cd;
    H[3 * n + 23] = H[23 * n + 3] = H3_23;

    // H[3][24]: OSS3-TOSS_SPS1_2 = 0
    H[3 * n + 24] = H[24 * n + 3] = 0.0;

    // H[3][25]: OSS3-TOSS_SPS1_3 = 0
    H[3 * n + 25] = H[25 * n + 3] = 0.0;

    // H[3][26]: OSS3-TOSS_SPS1_4 = 0
    H[3 * n + 26] = H[26 * n + 3] = 0.0;

    // ========================================================================
    // H[4][5]: OSS4-OSS5 coupling
    // ========================================================================
    double H4_5 = -0.25 * std::sqrt(m1_a * m1_a * m1_b * m1_c) * delta.bc_de
                   - 0.25 * std::sqrt(m1_a * m1_a * m1_d * m1_e) * delta.bc_de
                   - 0.25 * std::sqrt(m1_b * m1_c * m1_f * m1_f) * delta.bc_de
                   - 0.25 * std::sqrt(m1_d * m1_e * m1_f * m1_f) * delta.bc_de
                   + 0.25 * std::sqrt(m1_a * m1_a * m1_b * m1_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_a * m1_b * m1_e) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_a * m1_c * m1_d) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_a * m1_a * m1_d * m1_e) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_b * m1_c * m1_f * m1_f) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_b * m1_e * m1_f * m1_f) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_c * m1_d * m1_f * m1_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_d * m1_e * m1_f * m1_f) * delta.bd_ce;
    H[4 * n + 5] = H[5 * n + 4] = H4_5;

    // ========================================================================
    // H[4][6]: OSS4-OSS6 coupling
    // ========================================================================
    double H4_6 = -0.25 * std::sqrt(m1_a * m1_b * m1_b * m1_c) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_a * m1_c * m1_d * m1_d) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_b * m1_b * m1_e * m1_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_d * m1_d * m1_e * m1_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m1_a * m1_b * m1_b * m1_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_a * m1_d * m1_d * m1_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_b * m1_b * m1_c * m1_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_c * m1_d * m1_d * m1_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_a * m1_b * m1_b * m1_c) * delta.af_ce
                   - 0.25 * std::sqrt(m1_a * m1_b * m1_b * m1_e) * delta.af_ce
                   + 0.25 * std::sqrt(m1_a * m1_c * m1_d * m1_d) * delta.af_ce
                   - 0.25 * std::sqrt(m1_a * m1_d * m1_d * m1_e) * delta.af_ce
                   - 0.25 * std::sqrt(m1_b * m1_b * m1_c * m1_f) * delta.af_ce
                   + 0.25 * std::sqrt(m1_b * m1_b * m1_e * m1_f) * delta.af_ce
                   - 0.25 * std::sqrt(m1_c * m1_d * m1_d * m1_f) * delta.af_ce
                   + 0.25 * std::sqrt(m1_d * m1_d * m1_e * m1_f) * delta.af_ce;
    H[4 * n + 6] = H[6 * n + 4] = H4_6;

    // ========================================================================
    // H[4][7]: OSS4-OSS7 coupling
    // ========================================================================
    double H4_7 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_b) * W_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_e * m2_f) * W_de
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_a * m2_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_b) * delta.bd_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_e * m2_f) * delta.bd_be
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_e * m2_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_f) * delta.df_ef
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_b * m2_e) * delta.df_ef;
    H[4 * n + 7] = H[7 * n + 4] = H4_7;

    // ========================================================================
    // H[4][8]: OSS4-OSS8 coupling
    // ========================================================================
    double H4_8 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_c) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_d) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_a * m2_d) * delta.be_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_e) * delta.be_cf
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_a * m2_c) * delta.bf_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_e) * delta.bf_ce;
    H[4 * n + 8] = H[8 * n + 4] = H4_8;

    // ========================================================================
    // H[4][9]: OSS4-OSS9 coupling
    // ========================================================================
    double H4_9 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_c) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_f) * W_ac
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_b * m2_d) * delta.ab_bc
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_c * m2_f) * delta.ab_bc
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_c * m2_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m2_b * m2_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m2_d * m2_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m2_d * m2_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m2_b * m2_c) * delta.af_cf;
    H[4 * n + 9] = H[9 * n + 4] = H4_9;

    // ========================================================================
    // H[4][10]: OSS4-OSS10 coupling
    // ========================================================================
    double H4_10 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_b) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_d) * W_ef
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_e) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_e) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_d * m3_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_a * m3_b) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_a * m3_d) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_d) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_e) * delta.ce_cf;
    H[4 * n + 10] = H[10 * n + 4] = H4_10;

    // ========================================================================
    // H[4][11]: OSS4-OSS11 coupling
    // ========================================================================
    double H4_11 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_c) * delta.bc_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_e * m3_f) * delta.bc_de
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_a * m3_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_a * m3_c) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_e * m3_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_e * m3_f) * delta.bd_ce;
    H[4 * n + 11] = H[11 * n + 4] = H4_11;

    // ========================================================================
    // H[4][12]: OSS4-OSS12 coupling
    // ========================================================================
    double H4_12 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_c) * W_ac
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_c * m3_d) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_f) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_f) * W_ac
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_c * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_d * m3_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m3_b * m3_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m3_d * m3_f) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m3_b * m3_c) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m3_c * m3_d) * delta.af_cf;
    H[4 * n + 12] = H[12 * n + 4] = H4_12;

    // ========================================================================
    // H[4][13]: OSS4-OSS13 coupling
    // ========================================================================
    double H4_13 = 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[113]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[114]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[118]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_f) * E_micro[119]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[129]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[12]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[130]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[133]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[134]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[136]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_d) * E_micro[138]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[13]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[140]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_b) * E_micro[141]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[167]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[16]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[176]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[178]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[194]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[211]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[229]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_b * m4_d) * E_micro[231]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[247]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[276]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[277]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[278]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[280]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[281]
                   + 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_d * m4_f) * E_micro[282]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[285]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_a * m4_f) * E_micro[288]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[300]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[301]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[305]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[306]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[329]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[330]
                   - 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[334]
                   + 0.125 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_b * m4_d) * E_micro[335]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[342]
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[349]
                   + 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[350]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[58]
                   - 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[60]
                   + 0.125 * std::sqrt(m1_b * m1_f) * std::sqrt(m4_d * m4_f) * E_micro[61]
                   + 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b) * E_micro[68]
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b) * E_micro[69]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[80]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[81]
                   - 0.125 * std::sqrt(m1_a * m1_d) * std::sqrt(m4_a * m4_b) * E_micro[84]
                   - 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[87]
                   + 0.125 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_f) * E_micro[88];
    H[4 * n + 13] = H[13 * n + 4] = H4_13;

    // ========================================================================
    // H[4][14]: OSS4-OSS14 coupling
    // ========================================================================
    double H4_14 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_e) * delta.bc_ef
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_e) * delta.be_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_d) * delta.be_cf
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_c) * delta.bf_ce
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_e) * delta.bf_ce
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_d) * delta.bf_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_e) * delta.bf_ce;
    H[4 * n + 14] = H[14 * n + 4] = H4_14;

    // ========================================================================
    // H[4][15]: OSS4-OSS15 coupling
    // ========================================================================
    double H4_15 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_c) * delta.ac_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_e * m4_f) * delta.ac_de
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_c) * delta.ad_ce
                   - 0.5 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_b * m4_e) * delta.ad_ce
                   - 0.5 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_c * m4_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_e * m4_f) * delta.ad_ce;
    H[4 * n + 15] = H[15 * n + 4] = H4_15;

    // ========================================================================
    // H[4][16]: OSS4-OSS16 coupling
    // ========================================================================
    double H4_16 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_b) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_e) * W_ef
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_d * m5_e) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_a * m5_b) * delta.ae_af
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_b * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_e) * delta.ce_cf
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_a * m5_e) * delta.de_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_d) * delta.de_df;
    H[4 * n + 16] = H[16 * n + 4] = H4_16;

    // ========================================================================
    // H[4][17]: OSS4-OSS17 coupling
    // ========================================================================
    double H4_17 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_c) * W_bc
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_f) * W_bc
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_a * m5_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_a * m5_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_d * m5_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_c) * delta.be_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_d * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_a * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_c * m5_d) * delta.bf_cf;
    H[4 * n + 17] = H[17 * n + 4] = H4_17;

    // ========================================================================
    // H[4][18]: OSS4-OSS18 coupling
    // ========================================================================
    double H4_18 = -0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_b * m5_c) * delta.ac_de
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_e) * delta.ac_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_f) * delta.ac_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_e * m5_f) * delta.ac_de
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(m5_c * m5_e) * delta.ae_cd
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(m5_b * m5_f) * delta.ae_cd;
    H[4 * n + 18] = H[18 * n + 4] = H4_18;

    // ========================================================================
    // H[4][19]: OSS4-DES1 coupling
    // ========================================================================
    double H4_19 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de;
    H[4 * n + 19] = H[19 * n + 4] = H4_19;

    // ========================================================================
    // H[4][20]: OSS4-DES2 coupling
    // ========================================================================
    double H4_20 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de;
    H[4 * n + 20] = H[20 * n + 4] = H4_20;

    // ========================================================================
    // H[4][21]: OSS4-DES3 coupling
    // ========================================================================
    double H4_21 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_d * n0_e * n0_f) * W_ce
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_b * n0_c) * W_ce
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   + 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   - 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m1_a * m1_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m1_b * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_de
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de;
    H[4 * n + 21] = H[21 * n + 4] = H4_21;

    // ========================================================================
    // H[4][22]: OSS4-TOSS_SPS1_0 coupling
    // ========================================================================
    double H4_22 = -0.25 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   + 0.25 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   - 0.25 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   + 0.25 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   + 0.25 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   - 0.25 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 22] = H[22 * n + 4] = H4_22;

    // ========================================================================
    // H[4][23]: OSS4-TOSS_SPS1_1 coupling
    // ========================================================================
    double H4_23 = 0.433013 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   + 0.433013 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.433013 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.433013 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   + 0.433013 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   - 0.433013 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - 0.433013 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   + 0.433013 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 23] = H[23 * n + 4] = H4_23;

    // ========================================================================
    // H[4][24]: OSS4-TOSS_SPS1_2 coupling
    // ========================================================================
    double H4_24 = -0.433013 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.433013 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.433013 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.433013 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   - 0.144338 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   - 0.144338 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - 0.144338 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   - 0.144338 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 24] = H[24 * n + 4] = H4_24;

    // ========================================================================
    // H[4][25]: OSS4-TOSS_SPS1_3 coupling
    // ========================================================================
    double H4_25 = -0.25 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   - 0.25 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   - 0.25 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   - 0.25 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   - 0.083333 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   - 0.083333 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   - 0.083333 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   - 0.083333 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 25] = H[25 * n + 4] = H4_25;

    // ========================================================================
    // H[4][26]: OSS4-TOSS_SPS1_4 coupling
    // ========================================================================
    double H4_26 = 0.707107 * std::sqrt(m1_a * m1_d) * delta.ab_df
                   + 0.707107 * std::sqrt(m1_b * m1_f) * delta.ab_df
                   + 0.707107 * std::sqrt(m1_a * m1_b) * delta.ad_bf
                   + 0.707107 * std::sqrt(m1_d * m1_f) * delta.ad_bf
                   + 0.235702 * std::sqrt(m1_a * m1_b) * delta.af_bd
                   + 0.235702 * std::sqrt(m1_a * m1_d) * delta.af_bd
                   + 0.235702 * std::sqrt(m1_b * m1_f) * delta.af_bd
                   + 0.235702 * std::sqrt(m1_d * m1_f) * delta.af_bd;
    H[4 * n + 26] = H[26 * n + 4] = H4_26;

    // ========================================================================
    // H[5][6]: OSS5-OSS6 coupling
    // ========================================================================
    double H5_6 = -0.25 * std::sqrt(m1_a * m1_b * m1_c * m1_c) * delta.ab_df
                   - 0.25 * std::sqrt(m1_a * m1_b * m1_e * m1_e) * delta.ab_df
                   - 0.25 * std::sqrt(m1_c * m1_c * m1_d * m1_f) * delta.ab_df
                   - 0.25 * std::sqrt(m1_d * m1_e * m1_e * m1_f) * delta.ab_df
                   + 0.25 * std::sqrt(m1_a * m1_c * m1_c * m1_d) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_a * m1_d * m1_e * m1_e) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_b * m1_c * m1_c * m1_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_b * m1_e * m1_e * m1_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_a * m1_b * m1_c * m1_c) * delta.af_bd
                   + 0.25 * std::sqrt(m1_a * m1_b * m1_e * m1_e) * delta.af_bd
                   - 0.25 * std::sqrt(m1_a * m1_c * m1_c * m1_d) * delta.af_bd
                   - 0.25 * std::sqrt(m1_a * m1_d * m1_e * m1_e) * delta.af_bd
                   - 0.25 * std::sqrt(m1_b * m1_c * m1_c * m1_f) * delta.af_bd
                   - 0.25 * std::sqrt(m1_b * m1_e * m1_e * m1_f) * delta.af_bd
                   + 0.25 * std::sqrt(m1_c * m1_c * m1_d * m1_f) * delta.af_bd
                   + 0.25 * std::sqrt(m1_d * m1_e * m1_e * m1_f) * delta.af_bd;
    H[5 * n + 6] = H[6 * n + 5] = H5_6;

    // ========================================================================
    // H[5][7]: OSS5-OSS7 coupling
    // ========================================================================
    double H5_7 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_b) * W_bc
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_e * m2_f) * W_bc
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_e) * delta.ab_ac
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_a * m2_f) * delta.ab_ac
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_e * m2_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_a * m2_b) * delta.be_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_e * m2_f) * delta.be_ce
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_b * m2_e) * delta.bf_cf;
    H[5 * n + 7] = H[7 * n + 5] = H5_7;

    // ========================================================================
    // H[5][8]: OSS5-OSS8 coupling
    // ========================================================================
    double H5_8 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_c) * W_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_e) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_d * m2_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_a * m2_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_a * m2_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_c * m2_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_a * m2_d) * delta.de_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_e) * delta.de_ef;
    H[5 * n + 8] = H[8 * n + 5] = H5_8;

    // ========================================================================
    // H[5][9]: OSS5-OSS9 coupling
    // ========================================================================
    double H5_9 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_b * m2_c) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_d) * delta.ab_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_f) * delta.ab_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_f) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m2_b * m2_d) * delta.ad_be
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m2_c * m2_f) * delta.ad_be
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m2_b * m2_c) * delta.ae_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m2_d * m2_f) * delta.ae_bd;
    H[5 * n + 9] = H[9 * n + 5] = H5_9;

    // ========================================================================
    // H[5][10]: OSS5-OSS10 coupling
    // ========================================================================
    double H5_10 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_b) * delta.bc_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_e) * delta.bc_df
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_d) * delta.bd_cf
                   - 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_e) * delta.bd_cf;
    H[5 * n + 10] = H[10 * n + 5] = H5_10;

    // ========================================================================
    // H[5][11]: OSS5-OSS11 coupling
    // ========================================================================
    double H5_11 = -0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[100]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[101]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[102]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[13]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[14]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[163]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[164]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[165]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[166]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[170]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[174]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[17]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[186]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[191]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[198]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[199]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[200]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[201]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[202]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_e) * E_micro[203]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[204]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_c) * E_micro[205]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[215]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[219]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_c * m3_e) * E_micro[234]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[239]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[250]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_e * m3_f) * E_micro[251]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[252]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_a * m3_f) * E_micro[253]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[321]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[322]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[323]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[324]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[332]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[333]
                   + 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[340]
                   - 0.125 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_c * m3_e) * E_micro[341]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[342]
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[345]
                   + 0.5 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[346]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[59]
                   - 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[60]
                   + 0.125 * std::sqrt(m1_c * m1_f) * std::sqrt(m3_e * m3_f) * E_micro[63]
                   + 0.5 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c) * E_micro[72]
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c) * E_micro[73]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[77]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[78]
                   - 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_c) * E_micro[84]
                   + 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[85]
                   - 0.125 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_f) * E_micro[86]
                   + 0.125 * std::sqrt(m1_a * m1_e) * std::sqrt(m3_a * m3_f) * E_micro[99];
    H[5 * n + 11] = H[11 * n + 5] = H5_11;

    // ========================================================================
    // H[5][12]: OSS5-OSS12 coupling
    // ========================================================================
    double H5_12 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_b * m3_c) * delta.ab_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_f) * delta.ab_de
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_d) * delta.ad_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_f) * delta.ad_be
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_b * m3_c) * delta.ae_bd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_c * m3_d) * delta.ae_bd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_b * m3_f) * delta.ae_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_d * m3_f) * delta.ae_bd;
    H[5 * n + 12] = H[12 * n + 5] = H5_12;

    // ========================================================================
    // H[5][13]: OSS5-OSS13 coupling
    // ========================================================================
    double H5_13 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_b) * delta.bc_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_f) * delta.bc_de
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce;
    H[5 * n + 13] = H[13 * n + 5] = H5_13;

    // ========================================================================
    // H[5][14]: OSS5-OSS14 coupling
    // ========================================================================
    double H5_14 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_c) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_e) * W_df
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_d) * W_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_e) * W_df
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_c * m4_d) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_d * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_a * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_a * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_a * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_a * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_d * m4_e) * delta.bd_bf;
    H[5 * n + 14] = H[14 * n + 5] = H5_14;

    // ========================================================================
    // H[5][15]: OSS5-OSS15 coupling
    // ========================================================================
    double H5_15 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_b * m4_c) * W_ab
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_b * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_f) * W_ab
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_e * m4_f) * W_ab
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_b * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_b * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_c * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_e * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m4_c * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m4_e * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m4_b * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m4_b * m4_e) * delta.af_bf;
    H[5 * n + 15] = H[15 * n + 5] = H5_15;

    // ========================================================================
    // H[5][16]: OSS5-OSS16 coupling
    // ========================================================================
    double H5_16 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_b) * delta.bc_df
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_e) * delta.bc_df
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_d) * delta.bc_df
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_e) * delta.bc_df
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_e) * delta.bf_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_d) * delta.bf_cd;
    H[5 * n + 16] = H[16 * n + 5] = H5_16;

    // ========================================================================
    // H[5][17]: OSS5-OSS17 coupling
    // ========================================================================
    double H5_17 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_c) * W_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_f) * W_de
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_c * m5_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_a * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_a * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_d * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_d * m5_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_a * m5_f) * delta.df_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_c * m5_d) * delta.df_ef;
    H[5 * n + 17] = H[17 * n + 5] = H5_17;

    // ========================================================================
    // H[5][18]: OSS5-OSS18 coupling
    // ========================================================================
    double H5_18 = -0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_b * m5_c) * W_ab
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_e * m5_f) * W_ab
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_c * m5_e) * delta.ac_bc
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_b * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_e * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m5_c * m5_e) * delta.ae_be
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m5_b * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(m5_e * m5_f) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(m5_b * m5_c) * delta.af_bf;
    H[5 * n + 18] = H[18 * n + 5] = H5_18;

    // ========================================================================
    // H[5][19]: OSS5-DES1 coupling
    // ========================================================================
    double H5_19 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de;
    H[5 * n + 19] = H[19 * n + 5] = H5_19;

    // ========================================================================
    // H[5][20]: OSS5-DES2 coupling
    // ========================================================================
    double H5_20 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de;
    H[5 * n + 20] = H[20 * n + 5] = H5_20;

    // ========================================================================
    // H[5][21]: OSS5-DES3 coupling
    // ========================================================================
    double H5_21 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_b * n0_c) * W_bd
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   + 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m1_a * m1_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m1_c * m1_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de;
    H[5 * n + 21] = H[21 * n + 5] = H5_21;

    // ========================================================================
    // H[5][22]: OSS5-TOSS_SPS1_0 coupling
    // ========================================================================
    double H5_22 = -0.25 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   - 0.25 * std::sqrt(m1_a * m1_c) * delta.af_ce
                   + 0.25 * std::sqrt(m1_a * m1_e) * delta.af_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * delta.af_ce
                   - 0.25 * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 22] = H[22 * n + 5] = H5_22;

    // ========================================================================
    // H[5][23]: OSS5-TOSS_SPS1_1 coupling
    // ========================================================================
    double H5_23 = 0.433013 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   + 0.433013 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   - 0.433013 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   - 0.433013 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   + 0.433013 * std::sqrt(m1_a * m1_c) * delta.af_ce
                   - 0.433013 * std::sqrt(m1_a * m1_e) * delta.af_ce
                   - 0.433013 * std::sqrt(m1_c * m1_f) * delta.af_ce
                   + 0.433013 * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 23] = H[23 * n + 5] = H5_23;

    // ========================================================================
    // H[5][24]: OSS5-TOSS_SPS1_2 coupling
    // ========================================================================
    double H5_24 = -0.433013 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   - 0.433013 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   - 0.433013 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   - 0.433013 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   - 0.144338 * std::sqrt(m1_a * m1_c) * delta.af_ce
                   - 0.144338 * std::sqrt(m1_a * m1_e) * delta.af_ce
                   - 0.144338 * std::sqrt(m1_c * m1_f) * delta.af_ce
                   - 0.144338 * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 24] = H[24 * n + 5] = H5_24;

    // ========================================================================
    // H[5][25]: OSS5-TOSS_SPS1_3 coupling
    // ========================================================================
    double H5_25 = 0.75 * std::sqrt(m1_a * m1_e) * delta.ac_ef
                   + 0.75 * std::sqrt(m1_c * m1_f) * delta.ac_ef
                   + 0.75 * std::sqrt(m1_a * m1_c) * delta.ae_cf
                   + 0.75 * std::sqrt(m1_e * m1_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_a * m1_c) * delta.af_ce
                   + 0.25 * std::sqrt(m1_a * m1_e) * delta.af_ce
                   + 0.25 * std::sqrt(m1_c * m1_f) * delta.af_ce
                   + 0.25 * std::sqrt(m1_e * m1_f) * delta.af_ce;
    H[5 * n + 25] = H[25 * n + 5] = H5_25;

    // H[5][26]: OSS5-TOSS_SPS1_4 = 0
    H[5 * n + 26] = H[26 * n + 5] = 0.0;

    // ========================================================================
    // H[6][7]: OSS6-OSS7 coupling
    // ========================================================================
    double H6_7 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_b) * delta.ac_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_e) * delta.ac_df
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_f) * delta.ac_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_e * m2_f) * delta.ac_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_b) * delta.af_cd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_e * m2_f) * delta.af_cd;
    H[6 * n + 7] = H[7 * n + 6] = H6_7;

    // ========================================================================
    // H[6][8]: OSS6-OSS8 coupling
    // ========================================================================
    double H6_8 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_c) * W_ab
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_e) * W_ab
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_c * m2_e) * delta.ac_bc
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_d) * delta.ac_bc
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_d * m2_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_a * m2_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_c * m2_e) * delta.ae_be
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_a * m2_d) * delta.ae_be
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_a * m2_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_e) * delta.af_bf;
    H[6 * n + 8] = H[8 * n + 6] = H6_8;

    // ========================================================================
    // H[6][9]: OSS6-OSS9 coupling
    // ========================================================================
    double H6_9 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_b * m2_c) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_f) * W_ef
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_b * m2_c) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_d * m2_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m2_c * m2_f) * delta.be_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m2_b * m2_d) * delta.be_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_d * m2_f) * delta.ce_cf
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m2_b * m2_d) * delta.de_df
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m2_c * m2_f) * delta.de_df;
    H[6 * n + 9] = H[9 * n + 6] = H6_9;

    // ========================================================================
    // H[6][10]: OSS6-OSS10 coupling
    // ========================================================================
    double H6_10 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_b) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_e) * W_ac
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_d) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_e) * W_ac
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_a * m3_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_d * m3_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_a * m3_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_b) * delta.af_cf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_e) * delta.af_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_d) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_e) * delta.af_cf;
    H[6 * n + 10] = H[10 * n + 6] = H6_10;

    // ========================================================================
    // H[6][11]: OSS6-OSS11 coupling
    // ========================================================================
    double H6_11 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_c) * delta.ab_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_e * m3_f) * delta.ab_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_e * m3_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_c) * delta.ad_bf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_e * m3_f) * delta.af_bd
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_a * m3_c) * delta.af_bd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_e * m3_f) * delta.af_bd;
    H[6 * n + 11] = H[11 * n + 6] = H6_11;

    // ========================================================================
    // H[6][12]: OSS6-OSS12 coupling
    // ========================================================================
    double H6_12 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_c) * W_ef
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_f) * W_ef
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_c * m3_d) * W_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_f) * W_ef
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_c) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_c * m3_d) * delta.ae_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_d * m3_f) * delta.ae_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m3_b * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m3_b * m3_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m3_d * m3_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m3_c * m3_d) * delta.ce_cf;
    H[6 * n + 12] = H[12 * n + 6] = H6_12;

    // ========================================================================
    // H[6][13]: OSS6-OSS13 coupling
    // ========================================================================
    double H6_13 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_b) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_d * m4_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_b) * delta.af_ce
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_d * m4_f) * delta.af_ce
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_f) * delta.af_ce;
    H[6 * n + 13] = H[13 * n + 6] = H6_13;

    // ========================================================================
    // H[6][14]: OSS6-OSS14 coupling
    // ========================================================================
    double H6_14 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_c) * W_ab
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_d) * W_ab
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_e) * W_ab
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_c * m4_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_d * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_a * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_a * m4_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_a * m4_c) * delta.af_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_a * m4_e) * delta.af_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_d) * delta.af_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_d * m4_e) * delta.af_bf;
    H[6 * n + 14] = H[14 * n + 6] = H6_14;

    // ========================================================================
    // H[6][15]: OSS6-OSS15 coupling
    // ========================================================================
    double H6_15 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_b * m4_c) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_b * m4_e) * W_df
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_f) * W_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_e * m4_f) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_b * m4_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_b * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_c * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_e * m4_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m4_c * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m4_e * m4_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m4_b * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m4_b * m4_e) * delta.bd_bf;
    H[6 * n + 15] = H[15 * n + 6] = H6_15;

    // ========================================================================
    // H[6][16]: OSS6-OSS16 coupling
    // ========================================================================
    double H6_16 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_b) * W_ac
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_e) * W_ac
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_e) * delta.ab_bc
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_b * m5_d) * delta.ab_bc
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_a * m5_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_d * m5_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_b) * delta.af_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_e) * delta.af_cf;
    H[6 * n + 16] = H[16 * n + 6] = H6_16;

    // ========================================================================
    // H[6][17]: OSS6-OSS17 coupling
    // ========================================================================
    double H6_17 = -0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_c) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_a * m5_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_d) * delta.ae_bf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_a * m5_c) * delta.af_be
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_d * m5_f) * delta.af_be;
    H[6 * n + 17] = H[17 * n + 6] = H6_17;

    // ========================================================================
    // H[6][18]: OSS6-OSS18 coupling
    // ========================================================================
    double H6_18 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_c) * W_df
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_e * m5_f) * W_df
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_c) * delta.ad_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_e * m5_f) * delta.ad_af
                   + 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_e * m5_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_b * m5_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(m5_b * m5_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(m5_c * m5_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m1_b * m1_e) * std::sqrt(m5_b * m5_f) * delta.de_ef
                   - 0.25 * std::sqrt(m1_c * m1_d) * std::sqrt(m5_c * m5_e) * delta.de_ef;
    H[6 * n + 18] = H[18 * n + 6] = H6_18;

    // ========================================================================
    // H[6][19]: OSS6-DES1 coupling
    // ========================================================================
    double H6_19 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_d * n0_f) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_c * n0_e * n0_f) * W_af;
    H[6 * n + 19] = H[19 * n + 6] = H6_19;

    // ========================================================================
    // H[6][20]: OSS6-DES2 coupling
    // ========================================================================
    double H6_20 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_c * n0_e) * W_af
                   - 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_c * n0_e * n0_f) * W_af
                   - 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_b * n0_d) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_b * n0_d * n0_f) * W_af;
    H[6 * n + 20] = H[20 * n + 6] = H6_20;

    // ========================================================================
    // H[6][21]: OSS6-DES3 coupling
    // ========================================================================
    double H6_21 = 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_a * n0_b * n0_c) * W_af
                   + 0.25 * std::sqrt(m1_b * m1_c) * std::sqrt(n0_b * n0_c * n0_f) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_a * n0_d * n0_e) * W_af
                   + 0.25 * std::sqrt(m1_d * m1_e) * std::sqrt(n0_d * n0_e * n0_f) * W_af;
    H[6 * n + 21] = H[21 * n + 6] = H6_21;

    // ========================================================================
    // H[6][22]: OSS6-TOSS_SPS1_0 coupling
    // ========================================================================
    double H6_22 = 0.5 * std::sqrt(m1_b * m1_e) * delta.bc_de
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.bc_de
                   - 0.5 * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   - 0.5 * std::sqrt(m1_d * m1_e) * delta.bd_ce
                   + 0.5 * std::sqrt(m1_b * m1_c) * delta.be_cd
                   + 0.5 * std::sqrt(m1_d * m1_e) * delta.be_cd;
    H[6 * n + 22] = H[22 * n + 6] = H6_22;

    // ========================================================================
    // H[6][23]: OSS6-TOSS_SPS1_1 coupling
    // ========================================================================
    double H6_23 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_e) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c * m1_d) * delta.bc_de
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b * m1_c) * delta.bd_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b * m1_e) * delta.bd_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_c * m1_d) * delta.bd_ce
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_d * m1_e) * delta.bd_ce
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b * m1_c) * delta.be_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_d * m1_e) * delta.be_cd;
    H[6 * n + 23] = H[23 * n + 6] = H6_23;

    // H[6][24]: OSS6-TOSS_SPS1_2 = 0
    H[6 * n + 24] = H[24 * n + 6] = 0.0;

    // H[6][25]: OSS6-TOSS_SPS1_3 = 0
    H[6 * n + 25] = H[25 * n + 6] = 0.0;

    // ========================================================================
    // H[7][8]: OSS7-OSS8 coupling
    // ========================================================================
    double H7_8 = -0.25 * std::sqrt(m2_a * m2_a * m2_b * m2_c) * delta.bc_df
                   - 0.25 * std::sqrt(m2_a * m2_a * m2_d * m2_f) * delta.bc_df
                   - 0.25 * std::sqrt(m2_b * m2_c * m2_e * m2_e) * delta.bc_df
                   - 0.25 * std::sqrt(m2_d * m2_e * m2_e * m2_f) * delta.bc_df
                   + 0.25 * std::sqrt(m2_a * m2_a * m2_b * m2_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_a * m2_a * m2_c * m2_f) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_b * m2_d * m2_e * m2_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_c * m2_e * m2_e * m2_f) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_a * m2_a * m2_b * m2_c) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_a * m2_a * m2_b * m2_d) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_a * m2_a * m2_c * m2_f) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_a * m2_a * m2_d * m2_f) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_b * m2_c * m2_e * m2_e) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_b * m2_d * m2_e * m2_e) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_c * m2_e * m2_e * m2_f) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_d * m2_e * m2_e * m2_f) * delta.bf_cd;
    H[7 * n + 8] = H[8 * n + 7] = H7_8;

    // ========================================================================
    // H[7][9]: OSS7-OSS9 coupling
    // ========================================================================
    double H7_9 = -0.25 * std::sqrt(m2_a * m2_b * m2_b * m2_c) * delta.ac_de
                   - 0.25 * std::sqrt(m2_a * m2_c * m2_f * m2_f) * delta.ac_de
                   - 0.25 * std::sqrt(m2_b * m2_b * m2_d * m2_e) * delta.ac_de
                   - 0.25 * std::sqrt(m2_d * m2_e * m2_f * m2_f) * delta.ac_de
                   + 0.25 * std::sqrt(m2_a * m2_b * m2_b * m2_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_a * m2_d * m2_f * m2_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_b * m2_b * m2_c * m2_e) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_c * m2_e * m2_f * m2_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_a * m2_b * m2_b * m2_c) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_a * m2_b * m2_b * m2_d) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_a * m2_c * m2_f * m2_f) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_a * m2_d * m2_f * m2_f) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_b * m2_b * m2_c * m2_e) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_b * m2_b * m2_d * m2_e) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_c * m2_e * m2_f * m2_f) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_d * m2_e * m2_f * m2_f) * delta.ae_cd;
    H[7 * n + 9] = H[9 * n + 7] = H7_9;

    // ========================================================================
    // H[7][10]: OSS7-OSS10 coupling
    // ========================================================================
    double H7_10 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_b) * W_df
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_d) * W_df
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_e) * W_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_e) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_d) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_b) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_d * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_b * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_d) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_e) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_e) * delta.cd_cf;
    H[7 * n + 10] = H[10 * n + 7] = H7_10;

    // ========================================================================
    // H[7][11]: OSS7-OSS11 coupling
    // ========================================================================
    double H7_11 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_c) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_f) * W_bc
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_c * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_e * m3_f) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_c * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_e * m3_f) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_a * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_a * m3_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_e * m3_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_c * m3_e) * delta.bf_cf;
    H[7 * n + 11] = H[11 * n + 7] = H7_11;

    // ========================================================================
    // H[7][12]: OSS7-OSS12 coupling
    // ========================================================================
    double H7_12 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_b * m3_c) * delta.ac_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_f) * delta.ac_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_d * m3_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_c) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m3_b * m3_c) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m3_d * m3_f) * delta.ae_cd;
    H[7 * n + 12] = H[12 * n + 7] = H7_12;

    // ========================================================================
    // H[7][13]: OSS7-OSS13 coupling
    // ========================================================================
    double H7_13 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_b) * W_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_f) * W_de
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_d) * W_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_f) * W_de
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_d * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_a * m4_b) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_a * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_b) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_d) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_f) * delta.cd_ce;
    H[7 * n + 13] = H[13 * n + 7] = H7_13;

    // ========================================================================
    // H[7][14]: OSS7-OSS14 coupling
    // ========================================================================
    double H7_14 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_c) * delta.bc_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_e) * delta.bc_df
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_c) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_d * m4_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_a * m4_c) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_d * m4_e) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_d * m4_e) * delta.bf_cd;
    H[7 * n + 14] = H[14 * n + 7] = H7_14;

    // ========================================================================
    // H[7][15]: OSS7-OSS15 coupling
    // ========================================================================
    double H7_15 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_c) * W_ac
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_c * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_e) * W_ac
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_e * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_c * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_e) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_e * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m4_b * m4_e) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m4_e * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m4_b * m4_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m4_c * m4_f) * delta.ae_ce;
    H[7 * n + 15] = H[15 * n + 7] = H7_15;

    // ========================================================================
    // H[7][16]: OSS7-OSS16 coupling
    // ========================================================================
    double H7_16 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_b) * W_df
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_e) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_d) * delta.ad_af
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_a * m5_e) * delta.ad_af
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_b) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_d * m5_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_b) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_e) * delta.de_ef
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_b * m5_d) * delta.de_ef;
    H[7 * n + 16] = H[16 * n + 7] = H7_16;

    // ========================================================================
    // H[7][17]: OSS7-OSS17 coupling
    // ========================================================================
    double H7_17 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_c) * delta.bc_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_d) * delta.bc_de
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_f) * delta.bc_de
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_a * m5_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_d) * delta.bd_ce
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_a * m5_c) * delta.be_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_d * m5_f) * delta.be_cd;
    H[7 * n + 17] = H[17 * n + 7] = H7_17;

    // ========================================================================
    // H[7][18]: OSS7-OSS18 coupling
    // ========================================================================
    double H7_18 = -0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_c) * W_ac
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_e * m5_f) * W_ac
                   - 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_b * m5_f) * delta.ab_bc
                   - 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_c * m5_e) * delta.ab_bc
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_c) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_e * m5_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_a * m2_f) * std::sqrt(m5_e * m5_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_e) * std::sqrt(m5_b * m5_c) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(m5_b * m5_f) * delta.af_cf
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(m5_c * m5_e) * delta.af_cf;
    H[7 * n + 18] = H[18 * n + 7] = H7_18;

    // ========================================================================
    // H[7][19]: OSS7-DES1 coupling
    // ========================================================================
    double H7_19 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_c) * W_cd
                   + 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_cd;
    H[7 * n + 19] = H[19 * n + 7] = H7_19;

    // ========================================================================
    // H[7][20]: OSS7-DES2 coupling
    // ========================================================================
    double H7_20 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_a * n0_d * n0_e) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * W_cd;
    H[7 * n + 20] = H[20 * n + 7] = H7_20;

    // ========================================================================
    // H[7][21]: OSS7-DES3 coupling
    // ========================================================================
    double H7_21 = 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_a * m2_b) * std::sqrt(n0_b * n0_d * n0_f) * W_cd
                   - 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * W_cd
                   + 0.25 * std::sqrt(m2_e * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * W_cd;
    H[7 * n + 21] = H[21 * n + 7] = H7_21;

    // ========================================================================
    // H[7][22]: OSS7-TOSS_SPS1_0 coupling
    // ========================================================================
    double H7_22 = 0.5 * std::sqrt(m2_a * m2_f) * delta.ab_ef
                   + 0.5 * std::sqrt(m2_b * m2_e) * delta.ab_ef
                   - 0.5 * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_e * m2_f) * delta.ae_bf
                   + 0.5 * std::sqrt(m2_a * m2_b) * delta.af_be
                   + 0.5 * std::sqrt(m2_e * m2_f) * delta.af_be;
    H[7 * n + 22] = H[22 * n + 7] = H7_22;

    // H[7][23]: OSS7-TOSS_SPS1_1 = 0
    H[7 * n + 23] = H[23 * n + 7] = 0.0;

    // ========================================================================
    // H[7][24]: OSS7-TOSS_SPS1_2 coupling
    // ========================================================================
    double H7_24 = (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_f) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_b * m2_e) * delta.ab_ef
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_a * m2_b) * delta.ae_bf
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m2_a * m2_f) * delta.ae_bf
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m2_b * m2_e) * delta.ae_bf
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m2_e * m2_f) * delta.ae_bf
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m2_a * m2_b) * delta.af_be
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m2_e * m2_f) * delta.af_be;
    H[7 * n + 24] = H[24 * n + 7] = H7_24;

    // H[7][25]: OSS7-TOSS_SPS1_3 = 0
    H[7 * n + 25] = H[25 * n + 7] = 0.0;

    // H[7][26]: OSS7-TOSS_SPS1_4 = 0
    H[7 * n + 26] = H[26 * n + 7] = 0.0;

    // ========================================================================
    // H[8][9]: OSS8-OSS9 coupling
    // ========================================================================
    double H8_9 = -0.25 * std::sqrt(m2_a * m2_b * m2_c * m2_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_a * m2_b * m2_d * m2_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_c * m2_c * m2_e * m2_f) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_d * m2_d * m2_e * m2_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m2_a * m2_b * m2_c * m2_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_a * m2_b * m2_d * m2_d) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_a * m2_c * m2_c * m2_f) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_a * m2_d * m2_d * m2_f) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_b * m2_c * m2_c * m2_e) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_b * m2_d * m2_d * m2_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_c * m2_c * m2_e * m2_f) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_d * m2_d * m2_e * m2_f) * delta.ae_bf;
    H[8 * n + 9] = H[9 * n + 8] = H8_9;

    // ========================================================================
    // H[8][10]: OSS8-OSS10 coupling
    // ========================================================================
    double H8_10 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_b) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_d) * W_bc
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_e) * W_bc
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_d) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_d * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_b * m3_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_d) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_e) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_e) * delta.bf_cf;
    H[8 * n + 10] = H[10 * n + 8] = H8_10;

    // ========================================================================
    // H[8][11]: OSS8-OSS11 coupling
    // ========================================================================
    double H8_11 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_c) * W_df
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_f) * W_df
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_c * m3_e) * W_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_e * m3_f) * W_df
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_c * m3_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_e * m3_f) * delta.bd_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_a * m3_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_a * m3_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_e * m3_f) * delta.cd_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_c * m3_e) * delta.cd_cf;
    H[8 * n + 11] = H[11 * n + 8] = H8_11;

    // ========================================================================
    // H[8][12]: OSS8-OSS12 coupling
    // ========================================================================
    double H8_12 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_b * m3_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_f) * delta.ab_ef
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m3_b * m3_c) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_a * m2_d) * std::sqrt(m3_d * m3_f) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_c * m2_e) * std::sqrt(m3_b * m3_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m3_d * m3_f) * delta.ae_bf;
    H[8 * n + 12] = H[12 * n + 8] = H8_12;

    // ========================================================================
    // H[8][13]: OSS8-OSS13 coupling
    // ========================================================================
    double H8_13 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_b) * delta.bc_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_f) * delta.bc_ef
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_f) * delta.be_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_d) * delta.be_cf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_b) * delta.bf_ce
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_f) * delta.bf_ce
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_d) * delta.bf_ce
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_f) * delta.bf_ce;
    H[8 * n + 13] = H[13 * n + 8] = H8_13;

    // ========================================================================
    // H[8][14]: OSS8-OSS14 coupling
    // ========================================================================
    double H8_14 = -0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[101]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[162]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[165]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[168]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[175]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[179]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[192]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[196]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[198]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[205]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_d) * E_micro[209]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[210]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[214]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[227]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_c * m4_d) * E_micro[233]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[246]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[249]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[251]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_a * m4_e) * E_micro[255]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[316]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[317]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[321]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[323]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[328]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[329]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[32]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[331]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[332]
                   - 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[334]
                   + 0.125 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_c * m4_d) * E_micro[336]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[338]
                   - 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[33]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[340]
                   + 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[343]
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e) * E_micro[344]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[35]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[36]
                   + 0.125 * std::sqrt(m2_c * m2_e) * std::sqrt(m4_a * m4_c) * E_micro[39]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_d * m4_e) * E_micro[42]
                   + 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c) * E_micro[74]
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c) * E_micro[75]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[76]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[77]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[79]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[80]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[82]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_c) * E_micro[85]
                   - 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[87]
                   + 0.125 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_e) * E_micro[89]
                   - 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[94]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[95]
                   + 0.125 * std::sqrt(m2_a * m2_d) * std::sqrt(m4_a * m4_e) * E_micro[99];
    H[8 * n + 14] = H[14 * n + 8] = H8_14;

    // ========================================================================
    // H[8][15]: OSS8-OSS15 coupling
    // ========================================================================
    double H8_15 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_b * m4_c) * delta.ab_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_e * m4_f) * delta.ab_df
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_b * m4_c) * delta.ad_bf
                   - 0.5 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_c * m4_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_b * m4_e) * delta.ad_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_e * m4_f) * delta.ad_bf;
    H[8 * n + 15] = H[15 * n + 8] = H8_15;

    // ========================================================================
    // H[8][16]: OSS8-OSS16 coupling
    // ========================================================================
    double H8_16 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_b) * W_bc
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_e) * W_bc
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_a * m5_e) * delta.ab_ac
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_a * m5_b) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_d * m5_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_b * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_e) * delta.bf_cf;
    H[8 * n + 16] = H[16 * n + 8] = H8_16;

    // ========================================================================
    // H[8][17]: OSS8-OSS17 coupling
    // ========================================================================
    double H8_17 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_c) * W_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_f) * W_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_d * m5_f) * delta.ae_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_a * m5_c) * delta.ae_af
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_c) * delta.be_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_d * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_a * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_c * m5_d) * delta.ce_cf
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_a * m5_f) * delta.de_df
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_d) * delta.de_df;
    H[8 * n + 17] = H[17 * n + 8] = H8_17;

    // ========================================================================
    // H[8][18]: OSS8-OSS18 coupling
    // ========================================================================
    double H8_18 = -0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_b * m5_c) * delta.ab_df
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_f) * delta.ab_df
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_e) * delta.ab_df
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_e * m5_f) * delta.ab_df
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(m5_b * m5_f) * delta.af_bd
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(m5_c * m5_e) * delta.af_bd;
    H[8 * n + 18] = H[18 * n + 8] = H8_18;

    // ========================================================================
    // H[8][19]: OSS8-DES1 coupling
    // ========================================================================
    double H8_19 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_c) * W_bf
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef;
    H[8 * n + 19] = H[19 * n + 8] = H8_19;

    // ========================================================================
    // H[8][20]: OSS8-DES2 coupling
    // ========================================================================
    double H8_20 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   + 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef
                   - 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef;
    H[8 * n + 20] = H[20 * n + 8] = H8_20;

    // ========================================================================
    // H[8][21]: OSS8-DES3 coupling
    // ========================================================================
    double H8_21 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   - 0.25 * std::sqrt(m2_a * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m2_c * m2_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef;
    H[8 * n + 21] = H[21 * n + 8] = H8_21;

    // ========================================================================
    // H[8][22]: OSS8-TOSS_SPS1_0 coupling
    // ========================================================================
    double H8_22 = -0.25 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.25 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   + 0.25 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   + 0.25 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   - 0.25 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   + 0.25 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   - 0.25 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 22] = H[22 * n + 8] = H8_22;

    // ========================================================================
    // H[8][23]: OSS8-TOSS_SPS1_1 coupling
    // ========================================================================
    double H8_23 = -0.433013 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.433013 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.433013 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.433013 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   - 0.144338 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - 0.144338 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   - 0.144338 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   - 0.144338 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 23] = H[23 * n + 8] = H8_23;

    // ========================================================================
    // H[8][24]: OSS8-TOSS_SPS1_2 coupling
    // ========================================================================
    double H8_24 = 0.433013 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   + 0.433013 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.433013 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.433013 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   + 0.433013 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - 0.433013 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   - 0.433013 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   + 0.433013 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 24] = H[24 * n + 8] = H8_24;

    // ========================================================================
    // H[8][25]: OSS8-TOSS_SPS1_3 coupling
    // ========================================================================
    double H8_25 = -0.25 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   - 0.25 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   - 0.25 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   - 0.25 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   - 0.083333 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   - 0.083333 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   - 0.083333 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   - 0.083333 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 25] = H[25 * n + 8] = H8_25;

    // ========================================================================
    // H[8][26]: OSS8-TOSS_SPS1_4 coupling
    // ========================================================================
    double H8_26 = 0.707107 * std::sqrt(m2_a * m2_d) * delta.ac_de
                   + 0.707107 * std::sqrt(m2_c * m2_e) * delta.ac_de
                   + 0.707107 * std::sqrt(m2_a * m2_c) * delta.ad_ce
                   + 0.707107 * std::sqrt(m2_d * m2_e) * delta.ad_ce
                   + 0.235702 * std::sqrt(m2_a * m2_c) * delta.ae_cd
                   + 0.235702 * std::sqrt(m2_a * m2_d) * delta.ae_cd
                   + 0.235702 * std::sqrt(m2_c * m2_e) * delta.ae_cd
                   + 0.235702 * std::sqrt(m2_d * m2_e) * delta.ae_cd;
    H[8 * n + 26] = H[26 * n + 8] = H8_26;

    // ========================================================================
    // H[9][10]: OSS9-OSS10 coupling
    // ========================================================================
    double H9_10 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_e) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_e) * delta.ae_cf
                   - 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_d) * delta.ae_cf
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_e) * delta.ae_cf;
    H[9 * n + 10] = H[10 * n + 9] = H9_10;

    // ========================================================================
    // H[9][11]: OSS9-OSS11 coupling
    // ========================================================================
    double H9_11 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_c) * delta.ab_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_e * m3_f) * delta.ab_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_e) * delta.ad_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_f) * delta.ad_be
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_a * m3_c) * delta.ae_bd
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_e) * delta.ae_bd
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_a * m3_f) * delta.ae_bd
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_e * m3_f) * delta.ae_bd;
    H[9 * n + 11] = H[11 * n + 9] = H9_11;

    // ========================================================================
    // H[9][12]: OSS9-OSS12 coupling
    // ========================================================================
    double H9_12 = 0.5 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c) * E_micro[127]
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c) * E_micro[128]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[129]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[130]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[133]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[134]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[135]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_c) * E_micro[137]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[142]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_f) * E_micro[143]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[148]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[149]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[154]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_b * m3_f) * E_micro[155]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[161]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[163]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[167]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[176]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[177]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[195]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[197]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[201]
                   - 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[202]
                   + 0.125 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_c * m3_d) * E_micro[206]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[210]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[211]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[229]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_c * m3_d) * E_micro[230]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[248]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[249]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[253]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_b * m3_f) * E_micro[257]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[264]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[265]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[270]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[271]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[276]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[277]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[278]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[280]
                   + 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[283]
                   - 0.125 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_c * m3_d) * E_micro[284]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[286]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[289]
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[290]
                   + 0.5 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f) * E_micro[291]
                   - 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[33]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[34]
                   - 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[36]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[37]
                   + 0.125 * std::sqrt(m2_c * m2_f) * std::sqrt(m3_b * m3_c) * E_micro[40]
                   + 0.125 * std::sqrt(m2_b * m2_d) * std::sqrt(m3_d * m3_f) * E_micro[43];
    H[9 * n + 12] = H[12 * n + 9] = H9_12;

    // ========================================================================
    // H[9][13]: OSS9-OSS13 coupling
    // ========================================================================
    double H9_13 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_b) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_d) * W_ac
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_f) * W_ac
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_a * m4_b) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_d * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_a * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_d) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_f) * delta.ae_ce;
    H[9 * n + 13] = H[13 * n + 9] = H9_13;

    // ========================================================================
    // H[9][14]: OSS9-OSS14 coupling
    // ========================================================================
    double H9_14 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_c) * delta.ab_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_d * m4_e) * delta.ae_bf
                   - 0.5 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_d * m4_e) * delta.ae_bf;
    H[9 * n + 14] = H[14 * n + 9] = H9_14;

    // ========================================================================
    // H[9][15]: OSS9-OSS15 coupling
    // ========================================================================
    double H9_15 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_c) * W_de
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_e) * W_de
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_c * m4_f) * W_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_e * m4_f) * W_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_c * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_e * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m4_b * m4_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m4_b * m4_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m4_e * m4_f) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m4_c * m4_f) * delta.cd_ce;
    H[9 * n + 15] = H[15 * n + 9] = H9_15;

    // ========================================================================
    // H[9][16]: OSS9-OSS16 coupling
    // ========================================================================
    double H9_16 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_b) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_d) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_e) * delta.ac_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_e) * delta.ac_ef
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_d) * delta.af_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_e) * delta.af_ce;
    H[9 * n + 16] = H[16 * n + 9] = H9_16;

    // ========================================================================
    // H[9][17]: OSS9-OSS17 coupling
    // ========================================================================
    double H9_17 = -0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_c) * W_ab
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_f) * W_ab
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_c * m5_d) * delta.ac_bc
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_f) * delta.ac_bc
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_c * m5_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_a * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_a * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_d * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_d * m5_f) * delta.af_bf
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_a * m5_c) * delta.af_bf;
    H[9 * n + 17] = H[17 * n + 9] = H9_17;

    // ========================================================================
    // H[9][18]: OSS9-OSS18 coupling
    // ========================================================================
    double H9_18 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_b * m5_c) * W_de
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_e * m5_f) * W_de
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_b * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_e * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m5_c * m5_e) * delta.bd_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m5_b * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_c) * delta.cd_ce
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_e * m5_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(m5_b * m5_f) * delta.df_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(m5_c * m5_e) * delta.df_ef;
    H[9 * n + 18] = H[18 * n + 9] = H9_18;

    // ========================================================================
    // H[9][19]: OSS9-DES1 coupling
    // ========================================================================
    double H9_19 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_c) * W_ae
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_ef
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef;
    H[9 * n + 19] = H[19 * n + 9] = H9_19;

    // ========================================================================
    // H[9][20]: OSS9-DES2 coupling
    // ========================================================================
    double H9_20 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef;
    H[9 * n + 20] = H[20 * n + 9] = H9_20;

    // ========================================================================
    // H[9][21]: OSS9-DES3 coupling
    // ========================================================================
    double H9_21 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   + 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   + 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   + 0.25 * std::sqrt(m2_b * m2_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef
                   - 0.25 * std::sqrt(m2_c * m2_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   - 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef;
    H[9 * n + 21] = H[21 * n + 9] = H9_21;

    // ========================================================================
    // H[9][22]: OSS9-TOSS_SPS1_0 coupling
    // ========================================================================
    double H9_22 = -0.25 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   - 0.25 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   + 0.25 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   - 0.25 * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   - 0.25 * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[9 * n + 22] = H[22 * n + 9] = H9_22;

    // ========================================================================
    // H[9][23]: OSS9-TOSS_SPS1_1 coupling
    // ========================================================================
    double H9_23 = -0.433013 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   - 0.433013 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   - 0.433013 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   - 0.433013 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   - 0.144338 * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   - 0.144338 * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   - 0.144338 * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   - 0.144338 * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[9 * n + 23] = H[23 * n + 9] = H9_23;

    // ========================================================================
    // H[9][24]: OSS9-TOSS_SPS1_2 coupling
    // ========================================================================
    double H9_24 = 0.433013 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   + 0.433013 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   - 0.433013 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   - 0.433013 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   + 0.433013 * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   - 0.433013 * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   - 0.433013 * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   + 0.433013 * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[9 * n + 24] = H[24 * n + 9] = H9_24;

    // ========================================================================
    // H[9][25]: OSS9-TOSS_SPS1_3 coupling
    // ========================================================================
    double H9_25 = 0.75 * std::sqrt(m2_b * m2_d) * delta.bc_df
                   + 0.75 * std::sqrt(m2_c * m2_f) * delta.bc_df
                   + 0.75 * std::sqrt(m2_b * m2_c) * delta.bd_cf
                   + 0.75 * std::sqrt(m2_d * m2_f) * delta.bd_cf
                   + 0.25 * std::sqrt(m2_b * m2_c) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_b * m2_d) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_c * m2_f) * delta.bf_cd
                   + 0.25 * std::sqrt(m2_d * m2_f) * delta.bf_cd;
    H[9 * n + 25] = H[25 * n + 9] = H9_25;

    // H[9][26]: OSS9-TOSS_SPS1_4 = 0
    H[9 * n + 26] = H[26 * n + 9] = 0.0;

    // ========================================================================
    // H[10][11]: OSS10-OSS11 coupling
    // ========================================================================
    double H10_11 = -0.25 * std::sqrt(m3_a * m3_a * m3_b * m3_c) * delta.bc_df
                   - 0.25 * std::sqrt(m3_a * m3_a * m3_d * m3_f) * delta.bc_df
                   - 0.25 * std::sqrt(m3_b * m3_c * m3_e * m3_e) * delta.bc_df
                   - 0.25 * std::sqrt(m3_d * m3_e * m3_e * m3_f) * delta.bc_df
                   + 0.25 * std::sqrt(m3_a * m3_a * m3_b * m3_c) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_a * m3_a * m3_b * m3_f) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_a * m3_a * m3_c * m3_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_a * m3_a * m3_d * m3_f) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_b * m3_c * m3_e * m3_e) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_b * m3_e * m3_e * m3_f) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_c * m3_d * m3_e * m3_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_d * m3_e * m3_e * m3_f) * delta.bd_cf;
    H[10 * n + 11] = H[11 * n + 10] = H10_11;

    // ========================================================================
    // H[10][12]: OSS10-OSS12 coupling
    // ========================================================================
    double H10_12 = -0.25 * std::sqrt(m3_a * m3_b * m3_b * m3_c) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_a * m3_c * m3_d * m3_d) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_b * m3_b * m3_e * m3_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_d * m3_d * m3_e * m3_f) * delta.ac_ef
                   + 0.25 * std::sqrt(m3_a * m3_b * m3_b * m3_c) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_a * m3_b * m3_b * m3_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_a * m3_c * m3_d * m3_d) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_a * m3_d * m3_d * m3_f) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_b * m3_b * m3_c * m3_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_b * m3_b * m3_e * m3_f) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_c * m3_d * m3_d * m3_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_d * m3_d * m3_e * m3_f) * delta.ae_cf;
    H[10 * n + 12] = H[12 * n + 10] = H10_12;

    // ========================================================================
    // H[10][13]: OSS10-OSS13 coupling
    // ========================================================================
    double H10_13 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_b) * W_ef
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_f) * W_ef
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_d * m4_f) * delta.ae_af
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_a * m4_b) * delta.ae_af
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_f) * delta.be_bf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_b * m4_d) * delta.be_bf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_f) * delta.ce_cf
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_a * m4_f) * delta.de_df
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_d) * delta.de_df;
    H[10 * n + 13] = H[13 * n + 10] = H10_13;

    // ========================================================================
    // H[10][14]: OSS10-OSS14 coupling
    // ========================================================================
    double H10_14 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_c) * W_bc
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_e) * W_bc
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_d) * delta.ab_ac
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_a * m4_e) * delta.ab_ac
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_a * m4_c) * delta.bd_cd
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_d * m4_e) * delta.bd_cd
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_e) * delta.be_ce
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_c * m4_d) * delta.be_ce
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_a * m4_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_d * m4_e) * delta.bf_cf;
    H[10 * n + 14] = H[14 * n + 10] = H10_14;

    // ========================================================================
    // H[10][15]: OSS10-OSS15 coupling
    // ========================================================================
    double H10_15 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_b * m4_c) * delta.ac_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_f) * delta.ac_df
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_e) * delta.ac_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_e * m4_f) * delta.ac_df
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m4_b * m4_c) * delta.ad_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m4_e * m4_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(m4_c * m4_f) * delta.af_cd
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(m4_b * m4_e) * delta.af_cd;
    H[10 * n + 15] = H[15 * n + 10] = H10_15;

    // ========================================================================
    // H[10][16]: OSS10-OSS16 coupling
    // ========================================================================
    double H10_16 = -0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[112]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[113]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[116]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_e) * E_micro[118]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[132]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[133]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[139]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[141]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_b) * E_micro[143]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[168]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[175]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[180]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[193]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[213]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[226]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_b * m5_d) * E_micro[233]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[246]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[24]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[25]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[275]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[276]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[282]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_d * m5_e) * E_micro[284]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[287]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_d) * E_micro[28]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[299]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[300]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[303]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[305]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[328]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[329]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[331]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[332]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[335]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_b * m5_d) * E_micro[337]
                   + 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[339]
                   - 0.125 * std::sqrt(m3_b * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[341]
                   + 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[347]
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e) * E_micro[348]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[46]
                   - 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[47]
                   + 0.125 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_a * m5_e) * E_micro[50]
                   + 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b) * E_micro[70]
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b) * E_micro[71]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[76]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[77]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[79]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[80]
                   + 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[83]
                   - 0.125 * std::sqrt(m3_a * m3_d) * std::sqrt(m5_a * m5_b) * E_micro[86]
                   + 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[88]
                   - 0.125 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_e) * E_micro[90];
    H[10 * n + 16] = H[16 * n + 10] = H10_16;

    // ========================================================================
    // H[10][17]: OSS10-OSS17 coupling
    // ========================================================================
    double H10_17 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_f) * delta.bc_ef
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_c) * delta.be_cf
                   - 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_f) * delta.be_cf
                   - 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_d) * delta.be_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_f) * delta.be_cf;
    H[10 * n + 17] = H[17 * n + 10] = H10_17;

    // ========================================================================
    // H[10][18]: OSS10-OSS18 coupling
    // ========================================================================
    double H10_18 = -0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_c) * delta.ac_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_e * m5_f) * delta.ac_df
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_b * m5_f) * delta.ad_cf
                   - 0.5 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_c * m5_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_e * m5_f) * delta.ad_cf;
    H[10 * n + 18] = H[18 * n + 10] = H10_18;

    // ========================================================================
    // H[10][19]: OSS10-DES1 coupling
    // ========================================================================
    double H10_19 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_bf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.ce_ef;
    H[10 * n + 19] = H[19 * n + 10] = H10_19;

    // ========================================================================
    // H[10][20]: OSS10-DES2 coupling
    // ========================================================================
    double H10_20 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ce_ef
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ce_ef;
    H[10 * n + 20] = H[20 * n + 10] = H10_20;

    // ========================================================================
    // H[10][21]: OSS10-DES3 coupling
    // ========================================================================
    double H10_21 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_bf
                   - 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m3_a * m3_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ce_ef
                   + 0.25 * std::sqrt(m3_b * m3_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ce_ef;
    H[10 * n + 21] = H[21 * n + 10] = H10_21;

    // ========================================================================
    // H[10][22]: OSS10-TOSS_SPS1_0 coupling
    // ========================================================================
    double H10_22 = -0.25 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.25 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.5 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.5 * std::sqrt(m3_d * m3_e) * delta.ad_be
                   - 0.25 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_b * m3_e) * delta.ae_bd;
    H[10 * n + 22] = H[22 * n + 10] = H10_22;

    // ========================================================================
    // H[10][23]: OSS10-TOSS_SPS1_1 coupling
    // ========================================================================
    double H10_23 = -0.433013 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.433013 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   + 0.144338 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   + 0.144338 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[10 * n + 23] = H[23 * n + 10] = H10_23;

    // ========================================================================
    // H[10][24]: OSS10-TOSS_SPS1_2 coupling
    // ========================================================================
    double H10_24 = -0.433013 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.433013 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   + 0.144338 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   + 0.144338 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[10 * n + 24] = H[24 * n + 10] = H10_24;

    // ========================================================================
    // H[10][25]: OSS10-TOSS_SPS1_3 coupling
    // ========================================================================
    double H10_25 = 0.25 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   + 0.25 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.5 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.5 * std::sqrt(m3_d * m3_e) * delta.ad_be
                   + 0.333333 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   - 0.416667 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.416667 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   + 0.333333 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[10 * n + 25] = H[25 * n + 10] = H10_25;

    // ========================================================================
    // H[10][26]: OSS10-TOSS_SPS1_4 coupling
    // ========================================================================
    double H10_26 = -0.707107 * std::sqrt(m3_a * m3_d) * delta.ab_de
                   - 0.707107 * std::sqrt(m3_b * m3_e) * delta.ab_de
                   - 0.707107 * std::sqrt(m3_a * m3_b) * delta.ad_be
                   - 0.707107 * std::sqrt(m3_d * m3_e) * delta.ad_be
                   - 0.235702 * std::sqrt(m3_a * m3_b) * delta.ae_bd
                   - 0.235702 * std::sqrt(m3_a * m3_d) * delta.ae_bd
                   - 0.235702 * std::sqrt(m3_b * m3_e) * delta.ae_bd
                   - 0.235702 * std::sqrt(m3_d * m3_e) * delta.ae_bd;
    H[10 * n + 26] = H[26 * n + 10] = H10_26;

    // ========================================================================
    // H[11][12]: OSS11-OSS12 coupling
    // ========================================================================
    double H11_12 = -0.25 * std::sqrt(m3_a * m3_b * m3_c * m3_c) * delta.ab_de
                   - 0.25 * std::sqrt(m3_a * m3_b * m3_f * m3_f) * delta.ab_de
                   - 0.25 * std::sqrt(m3_c * m3_c * m3_d * m3_e) * delta.ab_de
                   - 0.25 * std::sqrt(m3_d * m3_e * m3_f * m3_f) * delta.ab_de
                   + 0.25 * std::sqrt(m3_a * m3_c * m3_c * m3_d) * delta.ad_be
                   + 0.25 * std::sqrt(m3_a * m3_d * m3_f * m3_f) * delta.ad_be
                   + 0.25 * std::sqrt(m3_b * m3_c * m3_c * m3_e) * delta.ad_be
                   + 0.25 * std::sqrt(m3_b * m3_e * m3_f * m3_f) * delta.ad_be
                   + 0.25 * std::sqrt(m3_a * m3_b * m3_c * m3_c) * delta.ae_bd
                   + 0.25 * std::sqrt(m3_a * m3_b * m3_f * m3_f) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_a * m3_c * m3_c * m3_d) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_a * m3_d * m3_f * m3_f) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_b * m3_c * m3_c * m3_e) * delta.ae_bd
                   - 0.25 * std::sqrt(m3_b * m3_e * m3_f * m3_f) * delta.ae_bd
                   + 0.25 * std::sqrt(m3_c * m3_c * m3_d * m3_e) * delta.ae_bd
                   + 0.25 * std::sqrt(m3_d * m3_e * m3_f * m3_f) * delta.ae_bd;
    H[11 * n + 12] = H[12 * n + 11] = H11_12;

    // ========================================================================
    // H[11][13]: OSS11-OSS13 coupling
    // ========================================================================
    double H11_13 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_b) * delta.bc_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_f) * delta.bc_de
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_d) * delta.bc_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_f) * delta.bc_de
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_b) * delta.bd_ce
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_f) * delta.bd_ce
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_f) * delta.be_cd
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_d) * delta.be_cd;
    H[11 * n + 13] = H[13 * n + 11] = H11_13;

    // ========================================================================
    // H[11][14]: OSS11-OSS14 coupling
    // ========================================================================
    double H11_14 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_c) * W_df
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_e) * W_df
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_c * m4_d) * delta.ad_af
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_a * m4_e) * delta.ad_af
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_a * m4_c) * delta.bd_bf
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_d * m4_e) * delta.bd_bf
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_c) * delta.cd_cf
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_d * m4_e) * delta.cd_cf
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_a * m4_e) * delta.de_ef
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_c * m4_d) * delta.de_ef;
    H[11 * n + 14] = H[14 * n + 11] = H11_14;

    // ========================================================================
    // H[11][15]: OSS11-OSS15 coupling
    // ========================================================================
    double H11_15 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_b * m4_c) * W_ab
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_e * m4_f) * W_ab
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_c * m4_f) * delta.ac_bc
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_e) * delta.ac_bc
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_b * m4_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_e * m4_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m4_e * m4_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m4_b * m4_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m4_c * m4_f) * delta.af_bf
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m4_b * m4_e) * delta.af_bf;
    H[11 * n + 15] = H[15 * n + 11] = H11_15;

    // ========================================================================
    // H[11][16]: OSS11-OSS16 coupling
    // ========================================================================
    double H11_16 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_b) * delta.bc_df
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_e) * delta.bc_df
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_b) * delta.bd_cf
                   - 0.5 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_d * m5_e) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_e) * delta.bd_cf;
    H[11 * n + 16] = H[16 * n + 11] = H11_16;

    // ========================================================================
    // H[11][17]: OSS11-OSS17 coupling
    // ========================================================================
    double H11_17 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_c) * W_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_f) * W_de
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_d) * W_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_f) * W_de
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_c * m5_d) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_d * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_a * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_a * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_a * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_a * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_d) * delta.bd_be
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_d * m5_f) * delta.bd_be;
    H[11 * n + 17] = H[17 * n + 11] = H11_17;

    // ========================================================================
    // H[11][18]: OSS11-OSS18 coupling
    // ========================================================================
    double H11_18 = -0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_b * m5_c) * W_ab
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_b * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_e) * W_ab
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_e * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_b * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_b * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_c * m5_e) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_e * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(m5_c * m5_e) * delta.ae_be
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(m5_e * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(m5_b * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(m5_b * m5_f) * delta.ae_be;
    H[11 * n + 18] = H[18 * n + 11] = H11_18;

    // ========================================================================
    // H[11][19]: OSS11-DES1 coupling
    // ========================================================================
    double H11_19 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * W_bd
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_ad
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_de
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.bf_df
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bf_df;
    H[11 * n + 19] = H[19 * n + 11] = H11_19;

    // ========================================================================
    // H[11][20]: OSS11-DES2 coupling
    // ========================================================================
    double H11_20 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_ad
                   - 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cd
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_de
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.bf_df
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.bf_df;
    H[11 * n + 20] = H[20 * n + 11] = H11_20;

    // ========================================================================
    // H[11][21]: OSS11-DES3 coupling
    // ========================================================================
    double H11_21 = 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bd
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * W_bd
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_ad
                   + 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.bc_cd
                   - 0.25 * std::sqrt(m3_a * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_de
                   + 0.25 * std::sqrt(m3_e * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_de
                   - 0.25 * std::sqrt(m3_a * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.bf_df
                   + 0.25 * std::sqrt(m3_c * m3_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bf_df;
    H[11 * n + 21] = H[21 * n + 11] = H11_21;

    // ========================================================================
    // H[11][22]: OSS11-TOSS_SPS1_0 coupling
    // ========================================================================
    double H11_22 = -0.25 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   + 0.25 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_a * m3_c) * delta.af_ce
                   - 0.25 * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 22] = H[22 * n + 11] = H11_22;

    // ========================================================================
    // H[11][23]: OSS11-TOSS_SPS1_1 coupling
    // ========================================================================
    double H11_23 = 0.433013 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   + 0.433013 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   - 0.433013 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   + 0.433013 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   + 0.433013 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   - 0.433013 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   + 0.433013 * std::sqrt(m3_a * m3_c) * delta.af_ce
                   + 0.433013 * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 23] = H[23 * n + 11] = H11_23;

    // ========================================================================
    // H[11][24]: OSS11-TOSS_SPS1_2 coupling
    // ========================================================================
    double H11_24 = -0.433013 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   - 0.433013 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   - 0.433013 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   + 0.144338 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   + 0.144338 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   - 0.433013 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   - 0.144338 * std::sqrt(m3_a * m3_c) * delta.af_ce
                   - 0.144338 * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 24] = H[24 * n + 11] = H11_24;

    // ========================================================================
    // H[11][25]: OSS11-TOSS_SPS1_3 coupling
    // ========================================================================
    double H11_25 = 0.75 * std::sqrt(m3_a * m3_f) * delta.ac_ef
                   + 0.75 * std::sqrt(m3_c * m3_e) * delta.ac_ef
                   + 0.75 * std::sqrt(m3_a * m3_c) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_a * m3_f) * delta.ae_cf
                   - 0.25 * std::sqrt(m3_c * m3_e) * delta.ae_cf
                   + 0.75 * std::sqrt(m3_e * m3_f) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_a * m3_c) * delta.af_ce
                   + 0.25 * std::sqrt(m3_e * m3_f) * delta.af_ce;
    H[11 * n + 25] = H[25 * n + 11] = H11_25;

    // H[11][26]: OSS11-TOSS_SPS1_4 = 0
    H[11 * n + 26] = H[26 * n + 11] = 0.0;

    // ========================================================================
    // H[12][13]: OSS12-OSS13 coupling
    // ========================================================================
    double H12_13 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_b) * W_ac
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_f) * W_ac
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_f) * delta.ab_bc
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_b * m4_d) * delta.ab_bc
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_d) * delta.ad_cd
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_a * m4_f) * delta.ad_cd
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_b) * delta.ae_ce
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_f) * delta.ae_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_b) * delta.af_cf
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_d * m4_f) * delta.af_cf;
    H[12 * n + 13] = H[13 * n + 12] = H12_13;

    // ========================================================================
    // H[12][14]: OSS12-OSS14 coupling
    // ========================================================================
    double H12_14 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_c) * delta.ab_ef
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_d) * delta.ab_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_e) * delta.ab_ef
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_a * m4_c) * delta.ae_bf
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_d * m4_e) * delta.ae_bf
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_a * m4_e) * delta.af_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_d) * delta.af_be;
    H[12 * n + 14] = H[14 * n + 12] = H12_14;

    // ========================================================================
    // H[12][15]: OSS12-OSS15 coupling
    // ========================================================================
    double H12_15 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_c) * W_de
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_e * m4_f) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_e * m4_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_e * m4_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_b * m4_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m4_b * m4_e) * delta.cd_ce
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m4_c * m4_f) * delta.cd_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m4_b * m4_e) * delta.df_ef
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m4_c * m4_f) * delta.df_ef;
    H[12 * n + 15] = H[15 * n + 12] = H12_15;

    // ========================================================================
    // H[12][16]: OSS12-OSS16 coupling
    // ========================================================================
    double H12_16 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_b) * delta.ac_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_e) * delta.ac_ef
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_b) * delta.ae_cf
                   - 0.5 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_d * m5_e) * delta.ae_cf
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_e) * delta.ae_cf;
    H[12 * n + 16] = H[16 * n + 12] = H12_16;

    // ========================================================================
    // H[12][17]: OSS12-OSS17 coupling
    // ========================================================================
    double H12_17 = -0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_c) * W_ab
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_d) * W_ab
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_f) * W_ab
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_c * m5_d) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_d * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_a * m5_c) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_a * m5_f) * delta.ad_bd
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_a * m5_c) * delta.ae_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_a * m5_f) * delta.ae_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_d) * delta.ae_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_d * m5_f) * delta.ae_be;
    H[12 * n + 17] = H[17 * n + 12] = H12_17;

    // ========================================================================
    // H[12][18]: OSS12-OSS18 coupling
    // ========================================================================
    double H12_18 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_b * m5_c) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_b * m5_f) * W_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_e) * W_de
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_e * m5_f) * W_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_b * m5_c) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_b * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_c * m5_e) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_e * m5_f) * delta.ad_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(m5_c * m5_e) * delta.bd_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(m5_e * m5_f) * delta.bd_be
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(m5_b * m5_c) * delta.bd_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(m5_b * m5_f) * delta.bd_be;
    H[12 * n + 18] = H[18 * n + 12] = H12_18;

    // ========================================================================
    // H[12][19]: OSS12-DES1 coupling
    // ========================================================================
    double H12_19 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ab_be
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_ef;
    H[12 * n + 19] = H[19 * n + 12] = H12_19;

    // ========================================================================
    // H[12][20]: OSS12-DES2 coupling
    // ========================================================================
    double H12_20 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ae
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_be
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_be
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_ce
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ad_de
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ad_de
                   - 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_ef
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_ef;
    H[12 * n + 20] = H[20 * n + 12] = H12_20;

    // ========================================================================
    // H[12][21]: OSS12-DES3 coupling
    // ========================================================================
    double H12_21 = 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ae
                   + 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ae
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_be
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_be
                   - 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_ce
                   + 0.25 * std::sqrt(m3_b * m3_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.ad_de
                   - 0.25 * std::sqrt(m3_c * m3_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.ad_de
                   + 0.25 * std::sqrt(m3_b * m3_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_ef
                   - 0.25 * std::sqrt(m3_d * m3_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_ef;
    H[12 * n + 21] = H[21 * n + 12] = H12_21;

    // ========================================================================
    // H[12][22]: OSS12-TOSS_SPS1_0 coupling
    // ========================================================================
    double H12_22 = -0.25 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   - 0.25 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   + 0.25 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   - 0.25 * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[12 * n + 22] = H[22 * n + 12] = H12_22;

    // ========================================================================
    // H[12][23]: OSS12-TOSS_SPS1_1 coupling
    // ========================================================================
    double H12_23 = -0.433013 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   - 0.433013 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   - 0.433013 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   + 0.144338 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   + 0.144338 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   - 0.433013 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   - 0.144338 * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   - 0.144338 * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[12 * n + 23] = H[23 * n + 12] = H12_23;

    // ========================================================================
    // H[12][24]: OSS12-TOSS_SPS1_2 coupling
    // ========================================================================
    double H12_24 = 0.433013 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   + 0.433013 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   - 0.433013 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   + 0.433013 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   + 0.433013 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   - 0.433013 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   + 0.433013 * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   + 0.433013 * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[12 * n + 24] = H[24 * n + 12] = H12_24;

    // ========================================================================
    // H[12][25]: OSS12-TOSS_SPS1_3 coupling
    // ========================================================================
    double H12_25 = 0.75 * std::sqrt(m3_b * m3_f) * delta.bc_df
                   + 0.75 * std::sqrt(m3_c * m3_d) * delta.bc_df
                   + 0.75 * std::sqrt(m3_b * m3_c) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_b * m3_f) * delta.bd_cf
                   - 0.25 * std::sqrt(m3_c * m3_d) * delta.bd_cf
                   + 0.75 * std::sqrt(m3_d * m3_f) * delta.bd_cf
                   + 0.25 * std::sqrt(m3_b * m3_c) * delta.bf_cd
                   + 0.25 * std::sqrt(m3_d * m3_f) * delta.bf_cd;
    H[12 * n + 25] = H[25 * n + 12] = H12_25;

    // H[12][26]: OSS12-TOSS_SPS1_4 = 0
    H[12 * n + 26] = H[26 * n + 12] = 0.0;

    // ========================================================================
    // H[13][14]: OSS13-OSS14 coupling
    // ========================================================================
    double H13_14 = -0.25 * std::sqrt(m4_a * m4_a * m4_b * m4_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m4_a * m4_a * m4_e * m4_f) * delta.bc_ef
                   - 0.25 * std::sqrt(m4_b * m4_c * m4_d * m4_d) * delta.bc_ef
                   - 0.25 * std::sqrt(m4_d * m4_d * m4_e * m4_f) * delta.bc_ef
                   + 0.25 * std::sqrt(m4_a * m4_a * m4_b * m4_e) * delta.be_cf
                   + 0.25 * std::sqrt(m4_a * m4_a * m4_c * m4_f) * delta.be_cf
                   + 0.25 * std::sqrt(m4_b * m4_d * m4_d * m4_e) * delta.be_cf
                   + 0.25 * std::sqrt(m4_c * m4_d * m4_d * m4_f) * delta.be_cf
                   + 0.25 * std::sqrt(m4_a * m4_a * m4_b * m4_c) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_a * m4_a * m4_b * m4_e) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_a * m4_a * m4_c * m4_f) * delta.bf_ce
                   + 0.25 * std::sqrt(m4_a * m4_a * m4_e * m4_f) * delta.bf_ce
                   + 0.25 * std::sqrt(m4_b * m4_c * m4_d * m4_d) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_b * m4_d * m4_d * m4_e) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_c * m4_d * m4_d * m4_f) * delta.bf_ce
                   + 0.25 * std::sqrt(m4_d * m4_d * m4_e * m4_f) * delta.bf_ce;
    H[13 * n + 14] = H[14 * n + 13] = H13_14;

    // ========================================================================
    // H[13][15]: OSS13-OSS15 coupling
    // ========================================================================
    double H13_15 = -0.25 * std::sqrt(m4_a * m4_b * m4_b * m4_c) * delta.ac_de
                   - 0.25 * std::sqrt(m4_a * m4_c * m4_f * m4_f) * delta.ac_de
                   - 0.25 * std::sqrt(m4_b * m4_b * m4_d * m4_e) * delta.ac_de
                   - 0.25 * std::sqrt(m4_d * m4_e * m4_f * m4_f) * delta.ac_de
                   + 0.25 * std::sqrt(m4_a * m4_b * m4_b * m4_c) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_a * m4_b * m4_b * m4_e) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_a * m4_c * m4_f * m4_f) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_a * m4_e * m4_f * m4_f) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_b * m4_b * m4_c * m4_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_b * m4_b * m4_d * m4_e) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_c * m4_d * m4_f * m4_f) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_d * m4_e * m4_f * m4_f) * delta.ad_ce;
    H[13 * n + 15] = H[15 * n + 13] = H13_15;

    // ========================================================================
    // H[13][16]: OSS13-OSS16 coupling
    // ========================================================================
    double H13_16 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_b) * W_ef
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_e) * W_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_d) * W_ef
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_e) * W_ef
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_b) * delta.be_bf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_d * m5_e) * delta.be_bf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_b * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_b) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_e) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_d) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_e) * delta.ce_cf;
    H[13 * n + 16] = H[16 * n + 13] = H13_16;

    // ========================================================================
    // H[13][17]: OSS13-OSS17 coupling
    // ========================================================================
    double H13_17 = -0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_c) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_f) * W_bc
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_c * m5_d) * W_bc
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_f) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_c) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_c * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_d * m5_f) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_a * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_a * m5_c) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_d * m5_f) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_c * m5_d) * delta.bf_cf;
    H[13 * n + 17] = H[17 * n + 13] = H13_17;

    // ========================================================================
    // H[13][18]: OSS13-OSS18 coupling
    // ========================================================================
    double H13_18 = -0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_b * m5_c) * delta.ac_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_e * m5_f) * delta.ac_de
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_a * m4_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce
                   - 0.5 * std::sqrt(m4_b * m4_d) * std::sqrt(m5_b * m5_c) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(m5_e * m5_f) * delta.ad_ce;
    H[13 * n + 18] = H[18 * n + 13] = H13_18;

    // ========================================================================
    // H[13][19]: OSS13-DES1 coupling
    // ========================================================================
    double H13_19 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_d) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_ae
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_be
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_be
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_de
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.cf_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.cf_ef;
    H[13 * n + 19] = H[19 * n + 13] = H13_19;

    // ========================================================================
    // H[13][20]: OSS13-DES2 coupling
    // ========================================================================
    double H13_20 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_c * n0_e) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ce
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_ae
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_be
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_de
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.cf_ef
                   - 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.cf_ef;
    H[13 * n + 20] = H[20 * n + 13] = H13_20;

    // ========================================================================
    // H[13][21]: OSS13-DES3 coupling
    // ========================================================================
    double H13_21 = 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_b * n0_c * n0_f) * W_ce
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ce
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_ae
                   + 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_be
                   - 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_be
                   - 0.25 * std::sqrt(m4_a * m4_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_de
                   + 0.25 * std::sqrt(m4_d * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_de
                   - 0.25 * std::sqrt(m4_a * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.cf_ef
                   + 0.25 * std::sqrt(m4_b * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.cf_ef;
    H[13 * n + 21] = H[21 * n + 13] = H13_21;

    // ========================================================================
    // H[13][22]: OSS13-TOSS_SPS1_0 coupling
    // ========================================================================
    double H13_22 = -0.25 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   + 0.25 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   - 0.25 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[13 * n + 22] = H[22 * n + 13] = H13_22;

    // ========================================================================
    // H[13][23]: OSS13-TOSS_SPS1_1 coupling
    // ========================================================================
    double H13_23 = 0.433013 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   + 0.433013 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.433013 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.433013 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.433013 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.433013 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   + 0.433013 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   + 0.433013 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[13 * n + 23] = H[23 * n + 13] = H13_23;

    // ========================================================================
    // H[13][24]: OSS13-TOSS_SPS1_2 coupling
    // ========================================================================
    double H13_24 = -0.433013 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.433013 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.433013 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.144338 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.144338 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.433013 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   - 0.144338 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   - 0.144338 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[13 * n + 24] = H[24 * n + 13] = H13_24;

    // ========================================================================
    // H[13][25]: OSS13-TOSS_SPS1_3 coupling
    // ========================================================================
    double H13_25 = -0.25 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   - 0.25 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   - 0.25 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   + 0.083333 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   + 0.083333 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   - 0.25 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   - 0.083333 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   - 0.083333 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[13 * n + 25] = H[25 * n + 13] = H13_25;

    // ========================================================================
    // H[13][26]: OSS13-TOSS_SPS1_4 coupling
    // ========================================================================
    double H13_26 = 0.707107 * std::sqrt(m4_a * m4_f) * delta.ab_df
                   + 0.707107 * std::sqrt(m4_b * m4_d) * delta.ab_df
                   + 0.707107 * std::sqrt(m4_a * m4_b) * delta.ad_bf
                   - 0.235702 * std::sqrt(m4_a * m4_f) * delta.ad_bf
                   - 0.235702 * std::sqrt(m4_b * m4_d) * delta.ad_bf
                   + 0.707107 * std::sqrt(m4_d * m4_f) * delta.ad_bf
                   + 0.235702 * std::sqrt(m4_a * m4_b) * delta.af_bd
                   + 0.235702 * std::sqrt(m4_d * m4_f) * delta.af_bd;
    H[13 * n + 26] = H[26 * n + 13] = H13_26;

    // ========================================================================
    // H[14][15]: OSS14-OSS15 coupling
    // ========================================================================
    double H14_15 = -0.25 * std::sqrt(m4_a * m4_b * m4_c * m4_c) * delta.ab_df
                   - 0.25 * std::sqrt(m4_a * m4_b * m4_e * m4_e) * delta.ab_df
                   - 0.25 * std::sqrt(m4_c * m4_c * m4_d * m4_f) * delta.ab_df
                   - 0.25 * std::sqrt(m4_d * m4_e * m4_e * m4_f) * delta.ab_df
                   + 0.25 * std::sqrt(m4_a * m4_b * m4_c * m4_c) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_a * m4_b * m4_e * m4_e) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_a * m4_c * m4_c * m4_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_a * m4_e * m4_e * m4_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_b * m4_c * m4_c * m4_d) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_b * m4_d * m4_e * m4_e) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_c * m4_c * m4_d * m4_f) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_d * m4_e * m4_e * m4_f) * delta.ad_bf;
    H[14 * n + 15] = H[15 * n + 14] = H14_15;

    // ========================================================================
    // H[14][16]: OSS14-OSS16 coupling
    // ========================================================================
    double H14_16 = -0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_b) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_e) * W_bc
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_d) * W_bc
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_e) * W_bc
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_b) * delta.be_ce
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_d * m5_e) * delta.be_ce
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_b * m5_d) * delta.be_ce
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_b) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_e) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_d) * delta.bf_cf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_e) * delta.bf_cf;
    H[14 * n + 16] = H[16 * n + 14] = H14_16;

    // ========================================================================
    // H[14][17]: OSS14-OSS17 coupling
    // ========================================================================
    double H14_17 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_c) * W_ef
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_f) * W_ef
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_c * m5_d) * W_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_f) * W_ef
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_c) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_c * m5_d) * delta.be_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_d * m5_f) * delta.be_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_a * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_a * m5_c) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_d * m5_f) * delta.ce_cf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_c * m5_d) * delta.ce_cf;
    H[14 * n + 17] = H[17 * n + 14] = H14_17;

    // ========================================================================
    // H[14][18]: OSS14-OSS18 coupling
    // ========================================================================
    double H14_18 = -0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_b * m5_c) * delta.ab_df
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_e * m5_f) * delta.ab_df
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_a * m4_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf
                   - 0.5 * std::sqrt(m4_c * m4_d) * std::sqrt(m5_b * m5_c) * delta.ad_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(m5_e * m5_f) * delta.ad_bf;
    H[14 * n + 18] = H[18 * n + 14] = H14_18;

    // ========================================================================
    // H[14][19]: OSS14-DES1 coupling
    // ========================================================================
    double H14_19 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_c * n0_e * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_c * n0_f) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.be_ef
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.be_ef;
    H[14 * n + 19] = H[19 * n + 14] = H14_19;

    // ========================================================================
    // H[14][20]: OSS14-DES2 coupling
    // ========================================================================
    double H14_20 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_af
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_af
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_d * n0_e * n0_f) * delta.bc_cf
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.bd_df
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.bd_df
                   + 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.be_ef
                   - 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.be_ef;
    H[14 * n + 20] = H[20 * n + 14] = H14_20;

    // ========================================================================
    // H[14][21]: OSS14-DES3 coupling
    // ========================================================================
    double H14_21 = 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * W_bf
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * W_bf
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_af
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_af
                   + 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_c * n0_e * n0_f) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_a * n0_b * n0_d) * delta.bc_cf
                   - 0.25 * std::sqrt(m4_a * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.bd_df
                   + 0.25 * std::sqrt(m4_c * m4_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.bd_df
                   - 0.25 * std::sqrt(m4_a * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.be_ef
                   + 0.25 * std::sqrt(m4_d * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.be_ef;
    H[14 * n + 21] = H[21 * n + 14] = H14_21;

    // ========================================================================
    // H[14][22]: OSS14-TOSS_SPS1_0 coupling
    // ========================================================================
    double H14_22 = -0.25 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   + 0.25 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.25 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   - 0.25 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 22] = H[22 * n + 14] = H14_22;

    // ========================================================================
    // H[14][23]: OSS14-TOSS_SPS1_1 coupling
    // ========================================================================
    double H14_23 = -0.433013 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.433013 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.433013 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.144338 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.144338 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.433013 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   - 0.144338 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   - 0.144338 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 23] = H[23 * n + 14] = H14_23;

    // ========================================================================
    // H[14][24]: OSS14-TOSS_SPS1_2 coupling
    // ========================================================================
    double H14_24 = 0.433013 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   + 0.433013 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.433013 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.433013 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.433013 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.433013 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   + 0.433013 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   + 0.433013 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 24] = H[24 * n + 14] = H14_24;

    // ========================================================================
    // H[14][25]: OSS14-TOSS_SPS1_3 coupling
    // ========================================================================
    double H14_25 = -0.25 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   - 0.25 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   - 0.25 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   + 0.083333 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   + 0.083333 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   - 0.25 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   - 0.083333 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   - 0.083333 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 25] = H[25 * n + 14] = H14_25;

    // ========================================================================
    // H[14][26]: OSS14-TOSS_SPS1_4 coupling
    // ========================================================================
    double H14_26 = 0.707107 * std::sqrt(m4_a * m4_e) * delta.ac_de
                   + 0.707107 * std::sqrt(m4_c * m4_d) * delta.ac_de
                   + 0.707107 * std::sqrt(m4_a * m4_c) * delta.ad_ce
                   - 0.235702 * std::sqrt(m4_a * m4_e) * delta.ad_ce
                   - 0.235702 * std::sqrt(m4_c * m4_d) * delta.ad_ce
                   + 0.707107 * std::sqrt(m4_d * m4_e) * delta.ad_ce
                   + 0.235702 * std::sqrt(m4_a * m4_c) * delta.ae_cd
                   + 0.235702 * std::sqrt(m4_d * m4_e) * delta.ae_cd;
    H[14 * n + 26] = H[26 * n + 14] = H14_26;

    // ========================================================================
    // H[15][16]: OSS15-OSS16 coupling
    // ========================================================================
    double H15_16 = -0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_b) * delta.ac_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_e) * delta.ac_df
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_b) * delta.ad_cf
                   - 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_e) * delta.ad_cf;
    H[15 * n + 16] = H[16 * n + 15] = H15_16;

    // ========================================================================
    // H[15][17]: OSS15-OSS17 coupling
    // ========================================================================
    double H15_17 = -0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_c) * delta.ab_de
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_f) * delta.ab_de
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_a * m5_c) * delta.ad_be
                   - 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_a * m5_f) * delta.ad_be
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_d * m5_f) * delta.ad_be;
    H[15 * n + 17] = H[17 * n + 15] = H15_17;

    // ========================================================================
    // H[15][18]: OSS15-OSS18 coupling
    // ========================================================================
    double H15_18 = 0.5 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c) * E_micro[125]
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c) * E_micro[126]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[130]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[131]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[137]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_c) * E_micro[138]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[139]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[152]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[153]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[154]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_b * m5_f) * E_micro[155]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[163]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[164]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[165]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[166]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[170]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[174]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[186]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[191]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[198]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[199]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[200]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[201]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[206]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_c * m5_e) * E_micro[207]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[208]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_c) * E_micro[209]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[220]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[225]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_c * m5_e) * E_micro[240]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[244]
                   + 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[254]
                   - 0.125 * std::sqrt(m4_b * m4_e) * std::sqrt(m5_e * m5_f) * E_micro[255]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[256]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_b * m5_f) * E_micro[257]
                   - 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[25]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[268]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[269]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[26]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[270]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[271]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[279]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[280]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[287]
                   - 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[288]
                   + 0.125 * std::sqrt(m4_c * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[289]
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[292]
                   + 0.5 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f) * E_micro[293]
                   + 0.125 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_f) * E_micro[29]
                   - 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[47]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[48]
                   + 0.125 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_c * m5_e) * E_micro[51];
    H[15 * n + 18] = H[18 * n + 15] = H15_18;

    // ========================================================================
    // H[15][19]: OSS15-DES1 coupling
    // ========================================================================
    double H15_19 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ab_bd
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_c) * delta.ae_de
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df;
    H[15 * n + 19] = H[19 * n + 15] = H15_19;

    // ========================================================================
    // H[15][20]: OSS15-DES2 coupling
    // ========================================================================
    double H15_20 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_a * n0_d * n0_e) * delta.ae_de
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ae_de
                   - 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df;
    H[15 * n + 20] = H[20 * n + 15] = H15_20;

    // ========================================================================
    // H[15][21]: OSS15-DES3 coupling
    // ========================================================================
    double H15_21 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ab_bd
                   - 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ab_bd
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   - 0.25 * std::sqrt(m4_b * m4_e) * std::sqrt(n0_b * n0_d * n0_f) * delta.ae_de
                   + 0.25 * std::sqrt(m4_c * m4_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ae_de
                   + 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df;
    H[15 * n + 21] = H[21 * n + 15] = H15_21;

    // ========================================================================
    // H[15][22]: OSS15-TOSS_SPS1_0 coupling
    // ========================================================================
    double H15_22 = -0.25 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.25 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.5 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   - 0.25 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.25 * std::sqrt(m4_c * m4_f) * delta.bf_ce;
    H[15 * n + 22] = H[22 * n + 15] = H15_22;

    // ========================================================================
    // H[15][23]: OSS15-TOSS_SPS1_1 coupling
    // ========================================================================
    double H15_23 = -0.433013 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.433013 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   + 0.144338 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   + 0.144338 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[15 * n + 23] = H[23 * n + 15] = H15_23;

    // ========================================================================
    // H[15][24]: OSS15-TOSS_SPS1_2 coupling
    // ========================================================================
    double H15_24 = -0.433013 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.433013 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   + 0.144338 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   + 0.144338 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[15 * n + 24] = H[24 * n + 15] = H15_24;

    // ========================================================================
    // H[15][25]: OSS15-TOSS_SPS1_3 coupling
    // ========================================================================
    double H15_25 = -0.75 * std::sqrt(m4_b * m4_e) * delta.bc_ef
                   - 0.75 * std::sqrt(m4_c * m4_f) * delta.bc_ef
                   - 0.5 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.5 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   - 0.333333 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.083333 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.083333 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   - 0.333333 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[15 * n + 25] = H[25 * n + 15] = H15_25;

    // ========================================================================
    // H[15][26]: OSS15-TOSS_SPS1_4 coupling
    // ========================================================================
    double H15_26 = -0.707107 * std::sqrt(m4_b * m4_c) * delta.be_cf
                   - 0.707107 * std::sqrt(m4_e * m4_f) * delta.be_cf
                   + 0.235702 * std::sqrt(m4_b * m4_c) * delta.bf_ce
                   - 0.471405 * std::sqrt(m4_b * m4_e) * delta.bf_ce
                   - 0.471405 * std::sqrt(m4_c * m4_f) * delta.bf_ce
                   + 0.235702 * std::sqrt(m4_e * m4_f) * delta.bf_ce;
    H[15 * n + 26] = H[26 * n + 15] = H15_26;

    // ========================================================================
    // H[16][17]: OSS16-OSS17 coupling
    // ========================================================================
    double H16_17 = -0.25 * std::sqrt(m5_a * m5_a * m5_b * m5_c) * delta.bc_ef
                   - 0.25 * std::sqrt(m5_a * m5_a * m5_e * m5_f) * delta.bc_ef
                   - 0.25 * std::sqrt(m5_b * m5_c * m5_d * m5_d) * delta.bc_ef
                   - 0.25 * std::sqrt(m5_d * m5_d * m5_e * m5_f) * delta.bc_ef
                   + 0.25 * std::sqrt(m5_a * m5_a * m5_b * m5_c) * delta.be_cf
                   - 0.5 * std::sqrt(m5_a * m5_a * m5_b * m5_f) * delta.be_cf
                   - 0.5 * std::sqrt(m5_a * m5_a * m5_c * m5_e) * delta.be_cf
                   + 0.25 * std::sqrt(m5_a * m5_a * m5_e * m5_f) * delta.be_cf
                   + 0.25 * std::sqrt(m5_b * m5_c * m5_d * m5_d) * delta.be_cf
                   - 0.5 * std::sqrt(m5_b * m5_d * m5_d * m5_f) * delta.be_cf
                   - 0.5 * std::sqrt(m5_c * m5_d * m5_d * m5_e) * delta.be_cf
                   + 0.25 * std::sqrt(m5_d * m5_d * m5_e * m5_f) * delta.be_cf;
    H[16 * n + 17] = H[17 * n + 16] = H16_17;

    // ========================================================================
    // H[16][18]: OSS16-OSS18 coupling
    // ========================================================================
    double H16_18 = -0.25 * std::sqrt(m5_a * m5_b * m5_b * m5_c) * delta.ac_df
                   - 0.25 * std::sqrt(m5_a * m5_c * m5_e * m5_e) * delta.ac_df
                   - 0.25 * std::sqrt(m5_b * m5_b * m5_d * m5_f) * delta.ac_df
                   - 0.25 * std::sqrt(m5_d * m5_e * m5_e * m5_f) * delta.ac_df
                   + 0.25 * std::sqrt(m5_a * m5_b * m5_b * m5_c) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_a * m5_b * m5_b * m5_f) * delta.ad_cf
                   + 0.25 * std::sqrt(m5_a * m5_c * m5_e * m5_e) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_a * m5_e * m5_e * m5_f) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_b * m5_b * m5_c * m5_d) * delta.ad_cf
                   + 0.25 * std::sqrt(m5_b * m5_b * m5_d * m5_f) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_c * m5_d * m5_e * m5_e) * delta.ad_cf
                   + 0.25 * std::sqrt(m5_d * m5_e * m5_e * m5_f) * delta.ad_cf;
    H[16 * n + 18] = H[18 * n + 16] = H16_18;

    // ========================================================================
    // H[16][19]: OSS16-DES1 coupling
    // ========================================================================
    double H16_19 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df;
    H[16 * n + 19] = H[19 * n + 16] = H16_19;

    // ========================================================================
    // H[16][20]: OSS16-DES2 coupling
    // ========================================================================
    double H16_20 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_c * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_b * n0_c) * W_cf
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_d * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_b * n0_d * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_af
                   - 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_d * n0_e) * delta.cd_df
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.cd_df
                   - 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_c * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.cd_df;
    H[16 * n + 20] = H[20 * n + 16] = H16_20;

    // ========================================================================
    // H[16][21]: OSS16-DES3 coupling
    // ========================================================================
    double H16_21 = 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_c * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_cf
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_d) * W_cf
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_cf
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_af
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_af
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_af
                   - 0.25 * std::sqrt(m5_a * m5_b) * std::sqrt(n0_b * n0_d * n0_f) * delta.cd_df
                   - 0.25 * std::sqrt(m5_a * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.cd_df
                   + 0.25 * std::sqrt(m5_b * m5_d) * std::sqrt(n0_a * n0_b * n0_c) * delta.cd_df
                   + 0.25 * std::sqrt(m5_d * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.cd_df;
    H[16 * n + 21] = H[21 * n + 16] = H16_21;

    // ========================================================================
    // H[16][22]: OSS16-TOSS_SPS1_0 coupling
    // ========================================================================
    double H16_22 = -0.25 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.25 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.5 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.25 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.25 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m5_d * m5_e) * delta.ad_be;
    H[16 * n + 22] = H[22 * n + 16] = H16_22;

    // ========================================================================
    // H[16][23]: OSS16-TOSS_SPS1_1 coupling
    // ========================================================================
    double H16_23 = -0.433013 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.433013 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.144338 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   - 0.144338 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[16 * n + 23] = H[23 * n + 16] = H16_23;

    // ========================================================================
    // H[16][24]: OSS16-TOSS_SPS1_2 coupling
    // ========================================================================
    double H16_24 = -0.433013 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.433013 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.144338 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   - 0.144338 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[16 * n + 24] = H[24 * n + 16] = H16_24;

    // ========================================================================
    // H[16][25]: OSS16-TOSS_SPS1_3 coupling
    // ========================================================================
    double H16_25 = 0.25 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   + 0.25 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.5 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.416667 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.416667 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m5_d * m5_e) * delta.ad_be
                   + 0.333333 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   + 0.333333 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[16 * n + 25] = H[25 * n + 16] = H16_25;

    // ========================================================================
    // H[16][26]: OSS16-TOSS_SPS1_4 coupling
    // ========================================================================
    double H16_26 = -0.707107 * std::sqrt(m5_a * m5_e) * delta.ab_de
                   - 0.707107 * std::sqrt(m5_b * m5_d) * delta.ab_de
                   - 0.707107 * std::sqrt(m5_a * m5_b) * delta.ad_be
                   + 0.235702 * std::sqrt(m5_a * m5_e) * delta.ad_be
                   + 0.235702 * std::sqrt(m5_b * m5_d) * delta.ad_be
                   - 0.707107 * std::sqrt(m5_d * m5_e) * delta.ad_be
                   - 0.235702 * std::sqrt(m5_a * m5_b) * delta.ae_bd
                   - 0.235702 * std::sqrt(m5_d * m5_e) * delta.ae_bd;
    H[16 * n + 26] = H[26 * n + 16] = H16_26;

    // ========================================================================
    // H[17][18]: OSS17-OSS18 coupling
    // ========================================================================
    double H17_18 = -0.25 * std::sqrt(m5_a * m5_b * m5_c * m5_c) * delta.ab_de
                   - 0.25 * std::sqrt(m5_a * m5_b * m5_f * m5_f) * delta.ab_de
                   - 0.25 * std::sqrt(m5_c * m5_c * m5_d * m5_e) * delta.ab_de
                   - 0.25 * std::sqrt(m5_d * m5_e * m5_f * m5_f) * delta.ab_de
                   + 0.25 * std::sqrt(m5_a * m5_b * m5_c * m5_c) * delta.ad_be
                   + 0.25 * std::sqrt(m5_a * m5_b * m5_f * m5_f) * delta.ad_be
                   - 0.5 * std::sqrt(m5_a * m5_c * m5_c * m5_e) * delta.ad_be
                   - 0.5 * std::sqrt(m5_a * m5_e * m5_f * m5_f) * delta.ad_be
                   - 0.5 * std::sqrt(m5_b * m5_c * m5_c * m5_d) * delta.ad_be
                   - 0.5 * std::sqrt(m5_b * m5_d * m5_f * m5_f) * delta.ad_be
                   + 0.25 * std::sqrt(m5_c * m5_c * m5_d * m5_e) * delta.ad_be
                   + 0.25 * std::sqrt(m5_d * m5_e * m5_f * m5_f) * delta.ad_be;
    H[17 * n + 18] = H[18 * n + 17] = H17_18;

    // ========================================================================
    // H[17][19]: OSS17-DES1 coupling
    // ========================================================================
    double H17_19 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_d * n0_e) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * W_be;
    H[17 * n + 19] = H[19 * n + 17] = H17_19;

    // ========================================================================
    // H[17][20]: OSS17-DES2 coupling
    // ========================================================================
    double H17_20 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * W_be
                   + 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_be;
    H[17 * n + 20] = H[20 * n + 17] = H17_20;

    // ========================================================================
    // H[17][21]: OSS17-DES3 coupling
    // ========================================================================
    double H17_21 = 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_a * m5_c) * std::sqrt(n0_c * n0_e * n0_f) * W_be
                   - 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * W_be
                   + 0.25 * std::sqrt(m5_d * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * W_be;
    H[17 * n + 21] = H[21 * n + 17] = H17_21;

    // ========================================================================
    // H[17][22]: OSS17-TOSS_SPS1_0 coupling
    // ========================================================================
    double H17_22 = 0.5 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   + 0.5 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.5 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   + 0.5 * std::sqrt(m5_a * m5_c) * delta.af_cd
                   + 0.5 * std::sqrt(m5_d * m5_f) * delta.af_cd;
    H[17 * n + 22] = H[22 * n + 17] = H17_22;

    // H[17][23]: OSS17-TOSS_SPS1_1 = 0
    H[17 * n + 23] = H[23 * n + 17] = 0.0;

    // H[17][24]: OSS17-TOSS_SPS1_2 = 0
    H[17 * n + 24] = H[24 * n + 17] = 0.0;

    // ========================================================================
    // H[17][25]: OSS17-TOSS_SPS1_3 coupling
    // ========================================================================
    double H17_25 = -0.5 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   - 0.5 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.5 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.166667 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.166667 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.5 * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   - 0.166667 * std::sqrt(m5_a * m5_c) * delta.af_cd
                   - 0.166667 * std::sqrt(m5_d * m5_f) * delta.af_cd;
    H[17 * n + 25] = H[25 * n + 17] = H17_25;

    // ========================================================================
    // H[17][26]: OSS17-TOSS_SPS1_4 coupling
    // ========================================================================
    double H17_26 = -0.707107 * std::sqrt(m5_a * m5_f) * delta.ac_df
                   - 0.707107 * std::sqrt(m5_c * m5_d) * delta.ac_df
                   - 0.707107 * std::sqrt(m5_a * m5_c) * delta.ad_cf
                   + 0.235702 * std::sqrt(m5_a * m5_f) * delta.ad_cf
                   + 0.235702 * std::sqrt(m5_c * m5_d) * delta.ad_cf
                   - 0.707107 * std::sqrt(m5_d * m5_f) * delta.ad_cf
                   - 0.235702 * std::sqrt(m5_a * m5_c) * delta.af_cd
                   - 0.235702 * std::sqrt(m5_d * m5_f) * delta.af_cd;
    H[17 * n + 26] = H[26 * n + 17] = H17_26;

    // ========================================================================
    // H[18][19]: OSS18-DES1 coupling
    // ========================================================================
    double H18_19 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df;
    H[18 * n + 19] = H[19 * n + 18] = H18_19;

    // ========================================================================
    // H[18][20]: OSS18-DES2 coupling
    // ========================================================================
    double H18_20 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_c * n0_e) * W_ad
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * W_ad
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_b * n0_c) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_d * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_c * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_b * n0_d) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_b * n0_c * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_c * n0_e * n0_f) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * delta.af_df
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_b * n0_c * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * delta.af_df;
    H[18 * n + 20] = H[20 * n + 18] = H18_20;

    // ========================================================================
    // H[18][21]: OSS18-DES3 coupling
    // ========================================================================
    double H18_21 = 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_c * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_d) * W_ad
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_c * n0_e * n0_f) * W_ad
                   + 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_d * n0_e) * W_ad
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_b * n0_d * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_a * n0_b * n0_c) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_d * n0_e * n0_f) * delta.ac_cd
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_a * n0_c * n0_e) * delta.ac_cd
                   + 0.25 * std::sqrt(m5_b * m5_c) * std::sqrt(n0_a * n0_b * n0_c) * delta.af_df
                   - 0.25 * std::sqrt(m5_b * m5_f) * std::sqrt(n0_b * n0_d * n0_f) * delta.af_df
                   + 0.25 * std::sqrt(m5_c * m5_e) * std::sqrt(n0_a * n0_c * n0_e) * delta.af_df
                   - 0.25 * std::sqrt(m5_e * m5_f) * std::sqrt(n0_d * n0_e * n0_f) * delta.af_df;
    H[18 * n + 21] = H[21 * n + 18] = H18_21;

    // ========================================================================
    // H[18][22]: OSS18-TOSS_SPS1_0 coupling
    // ========================================================================
    double H18_22 = -0.25 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.25 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.5 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.25 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.25 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m5_e * m5_f) * delta.be_cf;
    H[18 * n + 22] = H[22 * n + 18] = H18_22;

    // ========================================================================
    // H[18][23]: OSS18-TOSS_SPS1_1 coupling
    // ========================================================================
    double H18_23 = -0.433013 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.433013 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.144338 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   - 0.144338 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[18 * n + 23] = H[23 * n + 18] = H18_23;

    // ========================================================================
    // H[18][24]: OSS18-TOSS_SPS1_2 coupling
    // ========================================================================
    double H18_24 = -0.433013 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.433013 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.144338 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   - 0.144338 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[18 * n + 24] = H[24 * n + 18] = H18_24;

    // ========================================================================
    // H[18][25]: OSS18-TOSS_SPS1_3 coupling
    // ========================================================================
    double H18_25 = -0.75 * std::sqrt(m5_b * m5_f) * delta.bc_ef
                   - 0.75 * std::sqrt(m5_c * m5_e) * delta.bc_ef
                   - 0.5 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.083333 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.083333 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.5 * std::sqrt(m5_e * m5_f) * delta.be_cf
                   - 0.333333 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   - 0.333333 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[18 * n + 25] = H[25 * n + 18] = H18_25;

    // ========================================================================
    // H[18][26]: OSS18-TOSS_SPS1_4 coupling
    // ========================================================================
    double H18_26 = -0.707107 * std::sqrt(m5_b * m5_c) * delta.be_cf
                   + 0.471405 * std::sqrt(m5_b * m5_f) * delta.be_cf
                   + 0.471405 * std::sqrt(m5_c * m5_e) * delta.be_cf
                   - 0.707107 * std::sqrt(m5_e * m5_f) * delta.be_cf
                   + 0.235702 * std::sqrt(m5_b * m5_c) * delta.bf_ce
                   + 0.235702 * std::sqrt(m5_e * m5_f) * delta.bf_ce;
    H[18 * n + 26] = H[26 * n + 18] = H18_26;

    // H[19][20]: DES1-DES2 = 0
    H[19 * n + 20] = H[20 * n + 19] = 0.0;

    // H[19][21]: DES1-DES3 = 0
    H[19 * n + 21] = H[21 * n + 19] = 0.0;

    // H[19][22]: DES1-TOSS_SPS1_0 = 0
    H[19 * n + 22] = H[22 * n + 19] = 0.0;

    // H[19][23]: DES1-TOSS_SPS1_1 = 0
    H[19 * n + 23] = H[23 * n + 19] = 0.0;

    // H[19][24]: DES1-TOSS_SPS1_2 = 0
    H[19 * n + 24] = H[24 * n + 19] = 0.0;

    // H[19][25]: DES1-TOSS_SPS1_3 = 0
    H[19 * n + 25] = H[25 * n + 19] = 0.0;

    // H[19][26]: DES1-TOSS_SPS1_4 = 0
    H[19 * n + 26] = H[26 * n + 19] = 0.0;

    // H[21][23]: DES3-TOSS_SPS1_1 = 0
    H[21 * n + 23] = H[23 * n + 21] = 0.0;

    // H[21][24]: DES3-TOSS_SPS1_2 = 0
    H[21 * n + 24] = H[24 * n + 21] = 0.0;

    // H[21][25]: DES3-TOSS_SPS1_3 = 0
    H[21 * n + 25] = H[25 * n + 21] = 0.0;

    // H[21][26]: DES3-TOSS_SPS1_4 = 0
    H[21 * n + 26] = H[26 * n + 21] = 0.0;

    // ========================================================================
    // H[22][23]: TOSS_SPS1_0-TOSS_SPS1_1 coupling
    // ========================================================================
    double H22_23 = -(1.0 / std::sqrt(3.0)) * E_micro[172]
                   + 0.144338 * E_micro[173]
                   + (1.0 / std::sqrt(3.0)) * E_micro[183]
                   - 0.144338 * E_micro[184]
                   + (1.0 / std::sqrt(3.0)) * E_micro[221]
                   - 0.144338 * E_micro[222]
                   - (1.0 / std::sqrt(3.0)) * E_micro[235]
                   + 0.144338 * E_micro[236];
    H[22 * n + 23] = H[23 * n + 22] = H22_23;

    // ========================================================================
    // H[22][24]: TOSS_SPS1_0-TOSS_SPS1_2 coupling
    // ========================================================================
    double H22_24 = 0.144338 * E_micro[169]
                   - (1.0 / std::sqrt(3.0)) * E_micro[172]
                   - (1.0 / std::sqrt(3.0)) * E_micro[183]
                   + 0.144338 * E_micro[189]
                   - 0.144338 * E_micro[216]
                   + (1.0 / std::sqrt(3.0)) * E_micro[221]
                   + (1.0 / std::sqrt(3.0)) * E_micro[235]
                   - 0.144338 * E_micro[241];
    H[22 * n + 24] = H[24 * n + 22] = H22_24;

    // ========================================================================
    // H[22][25]: TOSS_SPS1_0-TOSS_SPS1_3 coupling
    // ========================================================================
    double H22_25 = -0.083333 * E_micro[171]
                   + 0.333333 * E_micro[172]
                   + 0.083333 * E_micro[182]
                   - 0.333333 * E_micro[183]
                   + 0.333333 * E_micro[221]
                   - 0.083333 * E_micro[223]
                   - 0.333333 * E_micro[235]
                   + 0.083333 * E_micro[237];
    H[22 * n + 25] = H[25 * n + 22] = H22_25;

    // ========================================================================
    // H[22][26]: TOSS_SPS1_0-TOSS_SPS1_4 coupling
    // ========================================================================
    double H22_26 = -0.117851 * E_micro[171]
                   + 0.471405 * E_micro[172]
                   + 0.117851 * E_micro[182]
                   - 0.471405 * E_micro[183]
                   + 0.471405 * E_micro[221]
                   - 0.117851 * E_micro[223]
                   - 0.471405 * E_micro[235]
                   + 0.117851 * E_micro[237];
    H[22 * n + 26] = H[26 * n + 22] = H22_26;

    // ========================================================================
    // H[23][24]: TOSS_SPS1_1-TOSS_SPS1_2 coupling
    // ========================================================================
    double H23_24 = -0.083333 * E_micro[171]
                   + 0.333333 * E_micro[172]
                   + 0.083333 * E_micro[182]
                   - 0.333333 * E_micro[183]
                   + 0.333333 * E_micro[221]
                   - 0.083333 * E_micro[223]
                   - 0.333333 * E_micro[235]
                   + 0.083333 * E_micro[237];
    H[23 * n + 24] = H[24 * n + 23] = H23_24;

    // ========================================================================
    // H[23][25]: TOSS_SPS1_1-TOSS_SPS1_3 coupling
    // ========================================================================
    double H23_25 = 0.144338 * E_micro[169]
                   - 0.096225 * E_micro[171]
                   - 0.19245 * E_micro[172]
                   - 0.096225 * E_micro[182]
                   - 0.19245 * E_micro[183]
                   + 0.7698 * E_micro[187]
                   - 0.048113 * E_micro[189]
                   + 0.048113 * E_micro[216]
                   - 0.7698 * E_micro[217]
                   + 0.19245 * E_micro[221]
                   + 0.096225 * E_micro[223]
                   + 0.19245 * E_micro[235]
                   + 0.096225 * E_micro[237]
                   - 0.144338 * E_micro[241];
    H[23 * n + 25] = H[25 * n + 23] = H23_25;

    // ========================================================================
    // H[23][26]: TOSS_SPS1_1-TOSS_SPS1_4 coupling
    // ========================================================================
    double H23_26 = 0.068041 * E_micro[171]
                   - 0.272166 * E_micro[172]
                   + 0.068041 * E_micro[182]
                   - 0.272166 * E_micro[183]
                   - 0.544331 * E_micro[187]
                   + 0.136083 * E_micro[189]
                   - 0.136083 * E_micro[216]
                   + 0.544331 * E_micro[217]
                   + 0.272166 * E_micro[221]
                   - 0.068041 * E_micro[223]
                   + 0.272166 * E_micro[235]
                   - 0.068041 * E_micro[237];
    H[23 * n + 26] = H[26 * n + 23] = H23_26;

    // ========================================================================
    // H[24][25]: TOSS_SPS1_2-TOSS_SPS1_3 coupling
    // ========================================================================
    double H24_25 = 0.096225 * E_micro[171]
                   - 0.19245 * E_micro[172]
                   - 0.048113 * E_micro[173]
                   - 0.096225 * E_micro[182]
                   + 0.19245 * E_micro[183]
                   + 0.048113 * E_micro[184]
                   + 0.19245 * E_micro[221]
                   - 0.144338 * E_micro[222]
                   - 0.096225 * E_micro[223]
                   + 0.7698 * E_micro[224]
                   - 0.19245 * E_micro[235]
                   + 0.144338 * E_micro[236]
                   + 0.096225 * E_micro[237]
                   - 0.7698 * E_micro[238];
    H[24 * n + 25] = H[25 * n + 24] = H24_25;

    // ========================================================================
    // H[24][26]: TOSS_SPS1_2-TOSS_SPS1_4 coupling
    // ========================================================================
    double H24_26 = -0.068041 * E_micro[171]
                   - 0.272166 * E_micro[172]
                   + 0.136083 * E_micro[173]
                   + 0.068041 * E_micro[182]
                   + 0.272166 * E_micro[183]
                   - 0.136083 * E_micro[184]
                   + 0.272166 * E_micro[221]
                   + 0.068041 * E_micro[223]
                   - 0.544331 * E_micro[224]
                   - 0.272166 * E_micro[235]
                   - 0.068041 * E_micro[237]
                   + 0.544331 * E_micro[238];
    H[24 * n + 26] = H[26 * n + 24] = H24_26;

    // ========================================================================
    // H[25][26]: TOSS_SPS1_3-TOSS_SPS1_4 coupling
    // ========================================================================
    double H25_26 = 0.039284 * E_micro[171]
                   + 0.157135 * E_micro[172]
                   - 0.078567 * E_micro[173]
                   + 0.039284 * E_micro[182]
                   + 0.157135 * E_micro[183]
                   - 0.078567 * E_micro[184]
                   - 0.31427 * E_micro[187]
                   - 0.078567 * E_micro[189]
                   + 0.628539 * E_micro[190]
                   - 0.078567 * E_micro[216]
                   - 0.31427 * E_micro[217]
                   + 0.157135 * E_micro[218]
                   + 0.157135 * E_micro[221]
                   + 0.039284 * E_micro[223]
                   - 0.31427 * E_micro[224]
                   + 0.157135 * E_micro[235]
                   + 0.039284 * E_micro[237]
                   - 0.31427 * E_micro[238];
    H[25 * n + 26] = H[26 * n + 25] = H25_26;
}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS66_Spin0_4SA_27SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS fractional occupation numbers
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = pairs_[2].fon_p;
    double n0_d = pairs_[2].fon_q;
    double n0_e = pairs_[1].fon_q;
    double n0_f = pairs_[0].fon_q;

    // OSS fractional occupation numbers
    double m0_a = config_fon_p_[1][0];
    double m0_b = config_fon_p_[1][1];
    double m0_c = config_fon_p_[2][1];
    double m0_d = config_fon_q_[2][1];
    double m0_e = config_fon_q_[1][1];
    double m0_f = config_fon_q_[1][0];
    double m1_a = config_fon_p_[4][0];
    double m1_b = config_fon_p_[4][1];
    double m1_c = config_fon_p_[5][1];
    double m1_d = config_fon_q_[4][1];
    double m1_e = config_fon_q_[5][1];
    double m1_f = config_fon_q_[4][0];
    double m2_a = config_fon_p_[7][0];
    double m2_b = config_fon_p_[7][1];
    double m2_c = config_fon_p_[8][1];
    double m2_d = config_fon_q_[8][1];
    double m2_e = config_fon_q_[7][0];
    double m2_f = config_fon_q_[7][1];
    double m3_a = config_fon_p_[10][0];
    double m3_b = config_fon_p_[10][1];
    double m3_c = config_fon_p_[11][1];
    double m3_d = config_fon_q_[10][1];
    double m3_e = config_fon_q_[10][0];
    double m3_f = config_fon_q_[11][1];
    double m4_a = config_fon_p_[13][0];
    double m4_b = config_fon_p_[13][1];
    double m4_c = config_fon_p_[14][1];
    double m4_d = config_fon_q_[13][0];
    double m4_e = config_fon_q_[14][1];
    double m4_f = config_fon_q_[13][1];
    double m5_a = config_fon_p_[16][0];
    double m5_b = config_fon_p_[16][1];
    double m5_c = config_fon_p_[17][1];
    double m5_d = config_fon_q_[16][0];
    double m5_e = config_fon_q_[16][1];
    double m5_f = config_fon_q_[17][1];
    // S[0][0]: PPS1
    double diag_0 = 0.12499999999999994 * n0_a * n0_b * n0_c
                    + 0.12499999999999994 * n0_a * n0_b * n0_d
                    + 0.12499999999999994 * n0_a * n0_c * n0_e
                    + 0.12499999999999994 * n0_a * n0_d * n0_e
                    + 0.12499999999999994 * n0_b * n0_c * n0_f
                    + 0.12499999999999994 * n0_b * n0_d * n0_f
                    + 0.12499999999999994 * n0_c * n0_e * n0_f
                    + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[0 * n + 0] = diag_0;
    // S[1][1]: OSS1
    double diag_1 = 0.25 * m0_a * m0_b
                    + 0.25 * m0_a * m0_e
                    + 0.25 * m0_b * m0_f
                    + 0.25 * m0_e * m0_f;
    S[1 * n + 1] = diag_1;
    // S[1][7]: OSS1-OSS7
    double S1_7 = 0.25 * std::sqrt(m0_a * m0_b) * std::sqrt(m2_a * m2_b)
                  + 0.25 * std::sqrt(m0_e * m0_f) * std::sqrt(m2_e * m2_f);
    S[1 * n + 7] = S[7 * n + 1] = S1_7;
    // S[2][2]: OSS2
    double diag_2 = 0.25 * m0_a * m0_c
                    + 0.25 * m0_a * m0_d
                    + 0.25 * m0_c * m0_f
                    + 0.25 * m0_d * m0_f;
    S[2 * n + 2] = diag_2;
    // S[2][17]: OSS2-OSS17
    double S2_17 = 0.25 * std::sqrt(m0_a * m0_c) * std::sqrt(m5_a * m5_c)
                   + 0.25 * std::sqrt(m0_d * m0_f) * std::sqrt(m5_d * m5_f);
    S[2 * n + 17] = S[17 * n + 2] = S2_17;
    // S[3][3]: OSS3
    double diag_3 = 0.25 * m0_b * m0_c
                    + 0.25 * m0_b * m0_d
                    + 0.25 * m0_c * m0_e
                    + 0.25 * m0_d * m0_e;
    S[3 * n + 3] = diag_3;
    // S[3][6]: OSS3-OSS6
    double S3_6 = 0.25 * std::sqrt(m0_b * m0_c) * std::sqrt(m1_b * m1_c)
                  + 0.25 * std::sqrt(m0_d * m0_e) * std::sqrt(m1_d * m1_e);
    S[3 * n + 6] = S[6 * n + 3] = S3_6;
    // S[4][4]: OSS4
    double diag_4 = 0.25 * m1_a * m1_b
                    + 0.25 * m1_a * m1_d
                    + 0.25 * m1_b * m1_f
                    + 0.25 * m1_d * m1_f;
    S[4 * n + 4] = diag_4;
    // S[4][13]: OSS4-OSS13
    double S4_13 = 0.25 * std::sqrt(m1_a * m1_b) * std::sqrt(m4_a * m4_b)
                   + 0.25 * std::sqrt(m1_d * m1_f) * std::sqrt(m4_d * m4_f);
    S[4 * n + 13] = S[13 * n + 4] = S4_13;
    // S[5][5]: OSS5
    double diag_5 = 0.25 * m1_a * m1_c
                    + 0.25 * m1_a * m1_e
                    + 0.25 * m1_c * m1_f
                    + 0.25 * m1_e * m1_f;
    S[5 * n + 5] = diag_5;
    // S[5][11]: OSS5-OSS11
    double S5_11 = 0.25 * std::sqrt(m1_a * m1_c) * std::sqrt(m3_a * m3_c)
                   + 0.25 * std::sqrt(m1_e * m1_f) * std::sqrt(m3_e * m3_f);
    S[5 * n + 11] = S[11 * n + 5] = S5_11;
    // S[6][6]: OSS6
    double diag_6 = 0.25 * m1_b * m1_c
                    + 0.25 * m1_b * m1_e
                    + 0.25 * m1_c * m1_d
                    + 0.25 * m1_d * m1_e;
    S[6 * n + 6] = diag_6;
    // S[7][7]: OSS7
    double diag_7 = 0.25 * m2_a * m2_b
                    + 0.25 * m2_a * m2_f
                    + 0.25 * m2_b * m2_e
                    + 0.25 * m2_e * m2_f;
    S[7 * n + 7] = diag_7;
    // S[8][8]: OSS8
    double diag_8 = 0.25 * m2_a * m2_c
                    + 0.25 * m2_a * m2_d
                    + 0.25 * m2_c * m2_e
                    + 0.25 * m2_d * m2_e;
    S[8 * n + 8] = diag_8;
    // S[8][14]: OSS8-OSS14
    double S8_14 = 0.25 * std::sqrt(m2_a * m2_c) * std::sqrt(m4_a * m4_c)
                   + 0.25 * std::sqrt(m2_d * m2_e) * std::sqrt(m4_d * m4_e);
    S[8 * n + 14] = S[14 * n + 8] = S8_14;
    // S[9][9]: OSS9
    double diag_9 = 0.25 * m2_b * m2_c
                    + 0.25 * m2_b * m2_d
                    + 0.25 * m2_c * m2_f
                    + 0.25 * m2_d * m2_f;
    S[9 * n + 9] = diag_9;
    // S[9][12]: OSS9-OSS12
    double S9_12 = 0.25 * std::sqrt(m2_b * m2_c) * std::sqrt(m3_b * m3_c)
                   + 0.25 * std::sqrt(m2_d * m2_f) * std::sqrt(m3_d * m3_f);
    S[9 * n + 12] = S[12 * n + 9] = S9_12;
    // S[10][10]: OSS10
    double diag_10 = 0.25 * m3_a * m3_b
                     + 0.25 * m3_a * m3_d
                     + 0.25 * m3_b * m3_e
                     + 0.25 * m3_d * m3_e;
    S[10 * n + 10] = diag_10;
    // S[10][16]: OSS10-OSS16
    double S10_16 = 0.25 * std::sqrt(m3_a * m3_b) * std::sqrt(m5_a * m5_b)
                    + 0.25 * std::sqrt(m3_d * m3_e) * std::sqrt(m5_d * m5_e);
    S[10 * n + 16] = S[16 * n + 10] = S10_16;
    // S[11][11]: OSS11
    double diag_11 = 0.25 * m3_a * m3_c
                     + 0.25 * m3_a * m3_f
                     + 0.25 * m3_c * m3_e
                     + 0.25 * m3_e * m3_f;
    S[11 * n + 11] = diag_11;
    // S[12][12]: OSS12
    double diag_12 = 0.25 * m3_b * m3_c
                     + 0.25 * m3_b * m3_f
                     + 0.25 * m3_c * m3_d
                     + 0.25 * m3_d * m3_f;
    S[12 * n + 12] = diag_12;
    // S[13][13]: OSS13
    double diag_13 = 0.25 * m4_a * m4_b
                     + 0.25 * m4_a * m4_f
                     + 0.25 * m4_b * m4_d
                     + 0.25 * m4_d * m4_f;
    S[13 * n + 13] = diag_13;
    // S[14][14]: OSS14
    double diag_14 = 0.25 * m4_a * m4_c
                     + 0.25 * m4_a * m4_e
                     + 0.25 * m4_c * m4_d
                     + 0.25 * m4_d * m4_e;
    S[14 * n + 14] = diag_14;
    // S[15][15]: OSS15
    double diag_15 = 0.25 * m4_b * m4_c
                     + 0.25 * m4_b * m4_e
                     + 0.25 * m4_c * m4_f
                     + 0.25 * m4_e * m4_f;
    S[15 * n + 15] = diag_15;
    // S[15][18]: OSS15-OSS18
    double S15_18 = 0.25 * std::sqrt(m4_b * m4_c) * std::sqrt(m5_b * m5_c)
                    + 0.25 * std::sqrt(m4_e * m4_f) * std::sqrt(m5_e * m5_f);
    S[15 * n + 18] = S[18 * n + 15] = S15_18;
    // S[16][16]: OSS16
    double diag_16 = 0.25 * m5_a * m5_b
                     + 0.25 * m5_a * m5_e
                     + 0.25 * m5_b * m5_d
                     + 0.25 * m5_d * m5_e;
    S[16 * n + 16] = diag_16;
    // S[17][17]: OSS17
    double diag_17 = 0.25 * m5_a * m5_c
                     + 0.25 * m5_a * m5_f
                     + 0.25 * m5_c * m5_d
                     + 0.25 * m5_d * m5_f;
    S[17 * n + 17] = diag_17;
    // S[18][18]: OSS18
    double diag_18 = 0.25 * m5_b * m5_c
                     + 0.25 * m5_b * m5_f
                     + 0.25 * m5_c * m5_e
                     + 0.25 * m5_e * m5_f;
    S[18 * n + 18] = diag_18;
    // S[19][19]: DES1
    double diag_19 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[19 * n + 19] = diag_19;
    // S[20][20]: DES2
    double diag_20 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[20 * n + 20] = diag_20;
    // S[21][21]: DES3
    double diag_21 = 0.12499999999999994 * n0_a * n0_b * n0_c
                     + 0.12499999999999994 * n0_a * n0_b * n0_d
                     + 0.12499999999999994 * n0_a * n0_c * n0_e
                     + 0.12499999999999994 * n0_a * n0_d * n0_e
                     + 0.12499999999999994 * n0_b * n0_c * n0_f
                     + 0.12499999999999994 * n0_b * n0_d * n0_f
                     + 0.12499999999999994 * n0_c * n0_e * n0_f
                     + 0.12499999999999994 * n0_d * n0_e * n0_f;
    S[21 * n + 21] = diag_21;
    // S[22][22]: TOSS_SPS1_0
    S[22 * n + 22] = 1.0;
    // S[23][23]: TOSS_SPS1_1
    S[23 * n + 23] = 1.0;
    // S[24][24]: TOSS_SPS1_2
    S[24 * n + 24] = 1.0;
    // S[25][25]: TOSS_SPS1_3
    S[25 * n + 25] = 1.0;
    // S[26][26]: TOSS_SPS1_4
    S[26 * n + 26] = 1.0;
}

void REKS66_Spin0_4SA_27SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 27SI-4SA-REKS(6,6) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS 1 (Perfectly Paired Singlet 1)= %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_OSS 1 (Open-Shell Singlet 1)    = %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);
    outfile->Printf("    E_DES 1 (Doubly Excited Singlet 1)= %20.12f Ha\n", si_result.hamiltonian[19 * n + 19]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_af (a,f pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_be (b,e pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_cd (c,d pair)                   = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_ae (a,e inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 27SI eigenvalues
    int n_print = std::min(27, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  27SI-4SA-REKS(6,6) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 2) {
        outfile->Printf("\n  Excitation Energies:\n");
        for (int i = 1; i < n_print && i < 4; ++i) {
            double exc_eV = (si_result.energies[i] - si_result.energies[0]) * 27.211386;
            outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                            i, si_result.energies[i] - si_result.energies[0], exc_eV);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
