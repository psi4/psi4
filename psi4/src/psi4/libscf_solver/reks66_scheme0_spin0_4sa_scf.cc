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
 * @file reks66_scheme0_spin0_4sa_scf.cc
 * @brief REKS(6,6) SA module: microstates, weights, weight derivatives (SCF only)
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"

#include <cmath>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS66_Scheme0_Spin0_4SA::REKS66_Scheme0_Spin0_4SA(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/6, /*n_orb=*/6,
                         /*n_micro=*/68, /*n_si=*/0, /*n_sa_micro=*/68,
                         /*n_sa_cfg=*/4, /*n_cfg=*/4, w_pps, /*scheme=*/0, include_hs) {
    n_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    m_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 5}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 4}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{2, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    units_ = {{2, {0, 5}, 0, 1}, {2, {1, 4}, 1, 1}, {2, {2, 3}, 2, 1}};
    lagrangian_pairs_ = {{0, 5}, {1, 4}, {2, 3}, {0, 4}, {1, 5}, {0, 1}, {4, 5}, {0, 3}, {2, 5}, {0, 2}, {3, 5}, {1, 3}, {2, 4}, {1, 2}, {3, 4}};
    init_microstates();
    finalize_hs();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS66_Scheme0_Spin0_4SA::init_microstates() {
    microstates_.resize(n_microstates());

    // --- Closed-shell (L=0-7) ---
    microstates_[0]  = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 1, 0, 0, 0}, "|a,a_,b,b_,c,c_|");
    microstates_[1]  = Microstate({1, 1, 0, 1, 0, 0}, {1, 1, 0, 1, 0, 0}, "|a,a_,b,b_,d,d_|");
    microstates_[2]  = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,c,c_,e,e_|");
    microstates_[3]  = Microstate({1, 0, 0, 1, 1, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,d,d_,e,e_|");
    microstates_[4]  = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 1, 0, 0, 1}, "|b,b_,c,c_,f,f_|");
    microstates_[5]  = Microstate({0, 1, 0, 1, 0, 1}, {0, 1, 0, 1, 0, 1}, "|b,b_,d,d_,f,f_|");
    microstates_[6]  = Microstate({0, 0, 1, 0, 1, 1}, {0, 0, 1, 0, 1, 1}, "|c,c_,e,e_,f,f_|");
    microstates_[7]  = Microstate({0, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 1}, "|d,d_,e,e_,f,f_|");

    // --- (L=8-9) ---
    microstates_[8]  = Microstate({1, 1, 1, 0, 0, 0}, {1, 1, 0, 1, 0, 0}, "|a,a_,b,b_,c,d_|");
    microstates_[9]  = Microstate({1, 1, 1, 1, 0, 0}, {1, 1, 0, 0, 0, 0}, "|a,a_,b,b_,c,d|");

    // --- (L=10-11) ---
    microstates_[10] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,b,c,c_,e_|");
    microstates_[11] = Microstate({1, 1, 1, 0, 1, 0}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c,c_,e|");

    // --- (L=12-17) ---
    microstates_[12] = Microstate({1, 1, 1, 1, 0, 0}, {1, 0, 0, 0, 1, 0}, "|a,a_,b,c,d,e_|");
    microstates_[13] = Microstate({1, 1, 1, 0, 0, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,c,d_,e_|");
    microstates_[14] = Microstate({1, 1, 1, 0, 1, 0}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,c,d_,e|");
    microstates_[15] = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 1, 0, 1, 0}, "|a,a_,b,c_,d,e_|");
    microstates_[16] = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 1, 0, 0, 0}, "|a,a_,b,c_,d,e|");
    microstates_[17] = Microstate({1, 1, 0, 0, 0, 0}, {1, 0, 1, 1, 1, 0}, "|a,a_,b,c_,d_,e_|");

    // --- (L=18-19) ---
    microstates_[18] = Microstate({1, 1, 0, 1, 0, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,b,d,d_,e_|");
    microstates_[19] = Microstate({1, 1, 0, 1, 1, 0}, {1, 0, 0, 1, 0, 0}, "|a,a_,b,d,d_,e|");

    // --- (L=20-21) ---
    microstates_[20] = Microstate({1, 0, 1, 1, 1, 0}, {1, 0, 0, 0, 1, 0}, "|a,a_,c,d,e,e_|");
    microstates_[21] = Microstate({1, 0, 1, 0, 1, 0}, {1, 0, 0, 1, 1, 0}, "|a,a_,c,d_,e,e_|");

    // --- (L=22-23) ---
    microstates_[22] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 1, 0, 0, 1}, "|a,b,b_,c,c_,f_|");
    microstates_[23] = Microstate({1, 1, 1, 0, 0, 1}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c,c_,f|");

    // --- (L=24-29) ---
    microstates_[24] = Microstate({1, 1, 1, 1, 0, 0}, {0, 1, 0, 0, 0, 1}, "|a,b,b_,c,d,f_|");
    microstates_[25] = Microstate({1, 1, 1, 0, 0, 0}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,c,d_,f_|");
    microstates_[26] = Microstate({1, 1, 1, 0, 0, 1}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,c,d_,f|");
    microstates_[27] = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 1, 0, 0, 1}, "|a,b,b_,c_,d,f_|");
    microstates_[28] = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 1, 0, 0, 0}, "|a,b,b_,c_,d,f|");
    microstates_[29] = Microstate({1, 1, 0, 0, 0, 0}, {0, 1, 1, 1, 0, 1}, "|a,b,b_,c_,d_,f_|");

    // --- (L=30-31) ---
    microstates_[30] = Microstate({1, 1, 0, 1, 0, 0}, {0, 1, 0, 1, 0, 1}, "|a,b,b_,d,d_,f_|");
    microstates_[31] = Microstate({1, 1, 0, 1, 0, 1}, {0, 1, 0, 1, 0, 0}, "|a,b,b_,d,d_,f|");

    // --- (L=32-34) ---
    microstates_[32] = Microstate({1, 1, 1, 0, 1, 0}, {0, 0, 1, 0, 0, 1}, "|a,b,c,c_,e,f_|");
    microstates_[33] = Microstate({1, 1, 1, 0, 0, 0}, {0, 0, 1, 0, 1, 1}, "|a,b,c,c_,e_,f_|");
    microstates_[34] = Microstate({1, 1, 1, 0, 0, 1}, {0, 0, 1, 0, 1, 0}, "|a,b,c,c_,e_,f|");

    // --- (L=35-37) ---
    microstates_[35] = Microstate({1, 1, 0, 1, 1, 0}, {0, 0, 0, 1, 0, 1}, "|a,b,d,d_,e,f_|");
    microstates_[36] = Microstate({1, 1, 0, 1, 0, 0}, {0, 0, 0, 1, 1, 1}, "|a,b,d,d_,e_,f_|");
    microstates_[37] = Microstate({1, 1, 0, 1, 0, 1}, {0, 0, 0, 1, 1, 0}, "|a,b,d,d_,e_,f|");

    // --- (L=38-40) ---
    microstates_[38] = Microstate({1, 0, 1, 0, 1, 0}, {0, 1, 1, 0, 0, 1}, "|a,b_,c,c_,e,f_|");
    microstates_[39] = Microstate({1, 0, 1, 0, 1, 1}, {0, 1, 1, 0, 0, 0}, "|a,b_,c,c_,e,f|");
    microstates_[40] = Microstate({1, 0, 1, 0, 0, 0}, {0, 1, 1, 0, 1, 1}, "|a,b_,c,c_,e_,f_|");

    // --- (L=41-43) ---
    microstates_[41] = Microstate({1, 0, 0, 1, 1, 0}, {0, 1, 0, 1, 0, 1}, "|a,b_,d,d_,e,f_|");
    microstates_[42] = Microstate({1, 0, 0, 1, 1, 1}, {0, 1, 0, 1, 0, 0}, "|a,b_,d,d_,e,f|");
    microstates_[43] = Microstate({1, 0, 0, 1, 0, 0}, {0, 1, 0, 1, 1, 1}, "|a,b_,d,d_,e_,f_|");

    // --- (L=44-45) ---
    microstates_[44] = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 1, 0, 1, 1}, "|a,c,c_,e,e_,f_|");
    microstates_[45] = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 1, 0, 1, 0}, "|a,c,c_,e,e_,f|");

    // --- (L=46-51) ---
    microstates_[46] = Microstate({1, 0, 1, 1, 1, 0}, {0, 0, 0, 0, 1, 1}, "|a,c,d,e,e_,f_|");
    microstates_[47] = Microstate({1, 0, 1, 0, 1, 0}, {0, 0, 0, 1, 1, 1}, "|a,c,d_,e,e_,f_|");
    microstates_[48] = Microstate({1, 0, 1, 0, 1, 1}, {0, 0, 0, 1, 1, 0}, "|a,c,d_,e,e_,f|");
    microstates_[49] = Microstate({1, 0, 0, 1, 1, 0}, {0, 0, 1, 0, 1, 1}, "|a,c_,d,e,e_,f_|");
    microstates_[50] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 1, 0, 1, 0}, "|a,c_,d,e,e_,f|");
    microstates_[51] = Microstate({1, 0, 0, 0, 1, 0}, {0, 0, 1, 1, 1, 1}, "|a,c_,d_,e,e_,f_|");

    // --- (L=52-53) ---
    microstates_[52] = Microstate({1, 0, 0, 1, 1, 0}, {0, 0, 0, 1, 1, 1}, "|a,d,d_,e,e_,f_|");
    microstates_[53] = Microstate({1, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 0}, "|a,d,d_,e,e_,f|");

    // --- (L=54-55) ---
    microstates_[54] = Microstate({0, 1, 1, 1, 0, 1}, {0, 1, 0, 0, 0, 1}, "|b,b_,c,d,f,f_|");
    microstates_[55] = Microstate({0, 1, 1, 0, 0, 1}, {0, 1, 0, 1, 0, 1}, "|b,b_,c,d_,f,f_|");

    // --- (L=56-57) ---
    microstates_[56] = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 1, 0, 0, 1}, "|b,c,c_,e,f,f_|");
    microstates_[57] = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 1, 0, 1, 1}, "|b,c,c_,e_,f,f_|");

    // --- (L=58-63) ---
    microstates_[58] = Microstate({0, 1, 1, 1, 0, 1}, {0, 0, 0, 0, 1, 1}, "|b,c,d,e_,f,f_|");
    microstates_[59] = Microstate({0, 1, 1, 0, 1, 1}, {0, 0, 0, 1, 0, 1}, "|b,c,d_,e,f,f_|");
    microstates_[60] = Microstate({0, 1, 1, 0, 0, 1}, {0, 0, 0, 1, 1, 1}, "|b,c,d_,e_,f,f_|");
    microstates_[61] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 1, 0, 0, 1}, "|b,c_,d,e,f,f_|");
    microstates_[62] = Microstate({0, 1, 0, 1, 0, 1}, {0, 0, 1, 0, 1, 1}, "|b,c_,d,e_,f,f_|");
    microstates_[63] = Microstate({0, 1, 0, 0, 0, 1}, {0, 0, 1, 1, 1, 1}, "|b,c_,d_,e_,f,f_|");

    // --- (L=64-65) ---
    microstates_[64] = Microstate({0, 1, 0, 1, 1, 1}, {0, 0, 0, 1, 0, 1}, "|b,d,d_,e,f,f_|");
    microstates_[65] = Microstate({0, 1, 0, 1, 0, 1}, {0, 0, 0, 1, 1, 1}, "|b,d,d_,e_,f,f_|");

    // --- (L=66-67) ---
    microstates_[66] = Microstate({0, 0, 1, 1, 1, 1}, {0, 0, 0, 0, 1, 1}, "|c,d,e,e_,f,f_|");
    microstates_[67] = Microstate({0, 0, 1, 0, 1, 1}, {0, 0, 0, 1, 1, 1}, "|c,d_,e,e_,f,f_|");
}

// --- Section 3: Configuration Weights ---

void REKS66_Scheme0_Spin0_4SA::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_OSS3(C_L); break;
        case 4: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS66_Scheme0_Spin0_4SA::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double f_interp_af = f_interp(n0_a * n0_f);
    const double f_interp_be = f_interp(n0_b * n0_e);
    const double f_interp_cd = f_interp(n0_c * n0_d);

    C_L[0] = 0.125 * n0_a * n0_b * n0_c;
    C_L[1] = 0.125 * n0_a * n0_b * n0_d;
    C_L[2] = 0.125 * n0_a * n0_c * n0_e;
    C_L[3] = 0.125 * n0_a * n0_d * n0_e;
    C_L[4] = 0.125 * n0_b * n0_c * n0_f;
    C_L[5] = 0.125 * n0_b * n0_d * n0_f;
    C_L[6] = 0.125 * n0_c * n0_e * n0_f;
    C_L[7] = 0.125 * n0_d * n0_e * n0_f;

    C_L[8]  = -0.25 * f_interp_cd * n0_a * n0_b;
    C_L[9]  = +0.25 * f_interp_cd * n0_a * n0_b;

    C_L[10] = -0.25 * f_interp_be * n0_a * n0_c;
    C_L[11] = +0.25 * f_interp_be * n0_a * n0_c;

    C_L[18] = -0.25 * f_interp_be * n0_a * n0_d;
    C_L[19] = +0.25 * f_interp_be * n0_a * n0_d;

    C_L[20] = +0.25 * f_interp_cd * n0_a * n0_e;
    C_L[21] = -0.25 * f_interp_cd * n0_a * n0_e;

    C_L[22] = -0.25 * f_interp_af * n0_b * n0_c;
    C_L[23] = +0.25 * f_interp_af * n0_b * n0_c;

    C_L[30] = -0.25 * f_interp_af * n0_b * n0_d;
    C_L[31] = +0.25 * f_interp_af * n0_b * n0_d;

    C_L[44] = -0.25 * f_interp_af * n0_c * n0_e;
    C_L[45] = +0.25 * f_interp_af * n0_c * n0_e;

    C_L[52] = -0.25 * f_interp_af * n0_d * n0_e;
    C_L[53] = +0.25 * f_interp_af * n0_d * n0_e;

    C_L[54] = +0.25 * f_interp_cd * n0_b * n0_f;
    C_L[55] = -0.25 * f_interp_cd * n0_b * n0_f;

    C_L[56] = +0.25 * f_interp_be * n0_c * n0_f;
    C_L[57] = -0.25 * f_interp_be * n0_c * n0_f;

    C_L[64] = +0.25 * f_interp_be * n0_d * n0_f;
    C_L[65] = -0.25 * f_interp_be * n0_d * n0_f;

    C_L[66] = +0.25 * f_interp_cd * n0_e * n0_f;
    C_L[67] = -0.25 * f_interp_cd * n0_e * n0_f;
}

void REKS66_Scheme0_Spin0_4SA::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;

    const double f_interp_be = f_interp(m0_b * m0_e);
    const double f_interp_cd = f_interp(m0_c * m0_d);

    C_L[22] = 0.5 * m0_b * m0_c;
    C_L[23] = -0.25 * m0_b * m0_c;

    C_L[24] = 0.25 * f_interp_cd * m0_b;
    C_L[25] = -0.25 * f_interp_cd * m0_b;
    C_L[27] = -0.25 * f_interp_cd * m0_b;
    C_L[29] = 0.25 * f_interp_cd * m0_b;

    C_L[30] = 0.5 * m0_b * m0_d;
    C_L[31] = -0.25 * m0_b * m0_d;

    C_L[32] = 0.25 * f_interp_be * m0_c;
    C_L[33] = -0.25 * f_interp_be * m0_c;

    C_L[35] = 0.25 * f_interp_be * m0_d;
    C_L[36] = -0.25 * f_interp_be * m0_d;

    C_L[38] = -0.25 * f_interp_be * m0_c;
    C_L[40] = 0.25 * f_interp_be * m0_c;

    C_L[41] = -0.25 * f_interp_be * m0_d;
    C_L[43] = 0.25 * f_interp_be * m0_d;

    C_L[44] = 0.5 * m0_c * m0_e;
    C_L[45] = -0.25 * m0_c * m0_e;

    C_L[46] = 0.25 * f_interp_cd * m0_e;
    C_L[47] = -0.25 * f_interp_cd * m0_e;
    C_L[49] = -0.25 * f_interp_cd * m0_e;
    C_L[51] = 0.25 * f_interp_cd * m0_e;

    C_L[52] = 0.5 * m0_d * m0_e;
    C_L[53] = -0.25 * m0_d * m0_e;
}

void REKS66_Scheme0_Spin0_4SA::compute_weights_OSS2(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;

    const double f_interp_af = f_interp(m0_a * m0_f);
    const double f_interp_cd = f_interp(m0_c * m0_d);

    C_L[10] = 0.5 * m0_a * m0_c;
    C_L[11] = -0.25 * m0_a * m0_c;

    C_L[12] = 0.25 * f_interp_cd * m0_a;
    C_L[13] = -0.25 * f_interp_cd * m0_a;
    C_L[15] = -0.25 * f_interp_cd * m0_a;
    C_L[17] = 0.25 * f_interp_cd * m0_a;

    C_L[18] = 0.5 * m0_a * m0_d;
    C_L[19] = -0.25 * m0_a * m0_d;

    C_L[33] = -0.25 * f_interp_af * m0_c;
    C_L[34] = 0.25 * f_interp_af * m0_c;

    C_L[36] = -0.25 * f_interp_af * m0_d;
    C_L[37] = 0.25 * f_interp_af * m0_d;

    C_L[38] = -0.25 * f_interp_af * m0_c;
    C_L[39] = 0.25 * f_interp_af * m0_c;

    C_L[41] = -0.25 * f_interp_af * m0_d;
    C_L[42] = 0.25 * f_interp_af * m0_d;

    C_L[56] = -0.25 * m0_c * m0_f;
    C_L[57] = 0.5 * m0_c * m0_f;

    C_L[58] = 0.25 * f_interp_cd * m0_f;
    C_L[60] = -0.25 * f_interp_cd * m0_f;
    C_L[62] = -0.25 * f_interp_cd * m0_f;
    C_L[63] = 0.25 * f_interp_cd * m0_f;

    C_L[64] = -0.25 * m0_d * m0_f;
    C_L[65] = 0.5 * m0_d * m0_f;
}

void REKS66_Scheme0_Spin0_4SA::compute_weights_OSS3(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;

    const double f_interp_af = f_interp(m0_a * m0_f);
    const double f_interp_be = f_interp(m0_b * m0_e);

    C_L[8]  = 0.5 * m0_a * m0_b;
    C_L[9]  = -0.25 * m0_a * m0_b;

    C_L[13] = -0.25 * f_interp_be * m0_a;
    C_L[14] = 0.25 * f_interp_be * m0_a;
    C_L[15] = -0.25 * f_interp_be * m0_a;
    C_L[16] = 0.25 * f_interp_be * m0_a;

    C_L[20] = -0.25 * m0_a * m0_e;
    C_L[21] = 0.5 * m0_a * m0_e;

    C_L[25] = -0.25 * f_interp_af * m0_b;
    C_L[26] = 0.25 * f_interp_af * m0_b;
    C_L[27] = -0.25 * f_interp_af * m0_b;
    C_L[28] = 0.25 * f_interp_af * m0_b;

    C_L[47] = -0.25 * f_interp_af * m0_e;
    C_L[48] = 0.25 * f_interp_af * m0_e;
    C_L[49] = -0.25 * f_interp_af * m0_e;
    C_L[50] = 0.25 * f_interp_af * m0_e;

    C_L[54] = -0.25 * m0_b * m0_f;
    C_L[55] = 0.5 * m0_b * m0_f;

    C_L[59] = 0.25 * f_interp_be * m0_f;
    C_L[60] = -0.25 * f_interp_be * m0_f;
    C_L[61] = 0.25 * f_interp_be * m0_f;
    C_L[62] = -0.25 * f_interp_be * m0_f;

    C_L[66] = -0.25 * m0_e * m0_f;
    C_L[67] = 0.5 * m0_e * m0_f;
}

// --- Section 4: Weight Derivatives w.r.t. n-layer FONs (PPS only; OSS stubs are zero) ---

// pair_idx: local pair index within main_scheme (range [0, pairs_per_scheme)).
// Corresponding geminal slot is n_geminals_[main_scheme * pairs_per_scheme + pair_idx].
void REKS66_Scheme0_Spin0_4SA::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        case 3: compute_weight_derivs_OSS3(dC, d2C, pair_idx); break;
        case 4: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;

    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    if (pair_idx == 0) {
        const double dx_dn_af = n0_f - n0_a;
        const double d2x_dn2_af = -2.0;
        const double df_dn_af = df_interp_af * dx_dn_af;
        const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

        dC_dfon[0] = 0.125 * n0_b * n0_c;
        dC_dfon[1] = 0.125 * n0_b * n0_d;
        dC_dfon[2] = 0.125 * n0_c * n0_e;
        dC_dfon[3] = 0.125 * n0_d * n0_e;
        dC_dfon[4] = -0.125 * n0_b * n0_c;
        dC_dfon[5] = -0.125 * n0_b * n0_d;
        dC_dfon[6] = -0.125 * n0_c * n0_e;
        dC_dfon[7] = -0.125 * n0_d * n0_e;

        dC_dfon[8] = -0.25 * f_interp_cd * n0_b;
        dC_dfon[9] = +0.25 * f_interp_cd * n0_b;

        dC_dfon[10] = -0.25 * f_interp_be * n0_c;
        dC_dfon[11] = +0.25 * f_interp_be * n0_c;

        dC_dfon[18] = -0.25 * f_interp_be * n0_d;
        dC_dfon[19] = +0.25 * f_interp_be * n0_d;

        dC_dfon[20] = +0.25 * f_interp_cd * n0_e;
        dC_dfon[21] = -0.25 * f_interp_cd * n0_e;

        dC_dfon[22] = -0.25 * df_dn_af * n0_b * n0_c;
        dC_dfon[23] = +0.25 * df_dn_af * n0_b * n0_c;
        d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_b * n0_c;
        d2C_dfon2[23] = +0.25 * d2f_dn2_af * n0_b * n0_c;

        dC_dfon[30] = -0.25 * df_dn_af * n0_b * n0_d;
        dC_dfon[31] = +0.25 * df_dn_af * n0_b * n0_d;
        d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_b * n0_d;
        d2C_dfon2[31] = +0.25 * d2f_dn2_af * n0_b * n0_d;

        dC_dfon[44] = -0.25 * df_dn_af * n0_c * n0_e;
        dC_dfon[45] = +0.25 * df_dn_af * n0_c * n0_e;
        d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_c * n0_e;
        d2C_dfon2[45] = +0.25 * d2f_dn2_af * n0_c * n0_e;

        dC_dfon[52] = -0.25 * df_dn_af * n0_d * n0_e;
        dC_dfon[53] = +0.25 * df_dn_af * n0_d * n0_e;
        d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_d * n0_e;
        d2C_dfon2[53] = +0.25 * d2f_dn2_af * n0_d * n0_e;

        dC_dfon[54] = -0.25 * f_interp_cd * n0_b;
        dC_dfon[55] = +0.25 * f_interp_cd * n0_b;

        dC_dfon[56] = -0.25 * f_interp_be * n0_c;
        dC_dfon[57] = +0.25 * f_interp_be * n0_c;

        dC_dfon[64] = -0.25 * f_interp_be * n0_d;
        dC_dfon[65] = +0.25 * f_interp_be * n0_d;

        dC_dfon[66] = -0.25 * f_interp_cd * n0_e;
        dC_dfon[67] = +0.25 * f_interp_cd * n0_e;

    } else if (pair_idx == 1) {
        const double dx_dn_be = n0_e - n0_b;
        const double d2x_dn2_be = -2.0;
        const double df_dn_be = df_interp_be * dx_dn_be;
        const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

        dC_dfon[0] = 0.125 * n0_a * n0_c;
        dC_dfon[1] = 0.125 * n0_a * n0_d;
        dC_dfon[2] = -0.125 * n0_a * n0_c;
        dC_dfon[3] = -0.125 * n0_a * n0_d;
        dC_dfon[4] = 0.125 * n0_c * n0_f;
        dC_dfon[5] = 0.125 * n0_d * n0_f;
        dC_dfon[6] = -0.125 * n0_c * n0_f;
        dC_dfon[7] = -0.125 * n0_d * n0_f;

        dC_dfon[8] = -0.25 * f_interp_cd * n0_a;
        dC_dfon[9] = +0.25 * f_interp_cd * n0_a;

        dC_dfon[10] = -0.25 * df_dn_be * n0_a * n0_c;
        dC_dfon[11] = +0.25 * df_dn_be * n0_a * n0_c;
        d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_a * n0_c;
        d2C_dfon2[11] = +0.25 * d2f_dn2_be * n0_a * n0_c;

        dC_dfon[18] = -0.25 * df_dn_be * n0_a * n0_d;
        dC_dfon[19] = +0.25 * df_dn_be * n0_a * n0_d;
        d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_a * n0_d;
        d2C_dfon2[19] = +0.25 * d2f_dn2_be * n0_a * n0_d;

        dC_dfon[20] = -0.25 * f_interp_cd * n0_a;
        dC_dfon[21] = +0.25 * f_interp_cd * n0_a;

        dC_dfon[22] = -0.25 * f_interp_af * n0_c;
        dC_dfon[23] = +0.25 * f_interp_af * n0_c;

        dC_dfon[30] = -0.25 * f_interp_af * n0_d;
        dC_dfon[31] = +0.25 * f_interp_af * n0_d;

        dC_dfon[44] = +0.25 * f_interp_af * n0_c;
        dC_dfon[45] = -0.25 * f_interp_af * n0_c;

        dC_dfon[52] = +0.25 * f_interp_af * n0_d;
        dC_dfon[53] = -0.25 * f_interp_af * n0_d;

        dC_dfon[54] = +0.25 * f_interp_cd * n0_f;
        dC_dfon[55] = -0.25 * f_interp_cd * n0_f;

        dC_dfon[56] = +0.25 * df_dn_be * n0_c * n0_f;
        dC_dfon[57] = -0.25 * df_dn_be * n0_c * n0_f;
        d2C_dfon2[56] = +0.25 * d2f_dn2_be * n0_c * n0_f;
        d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_c * n0_f;

        dC_dfon[64] = +0.25 * df_dn_be * n0_d * n0_f;
        dC_dfon[65] = -0.25 * df_dn_be * n0_d * n0_f;
        d2C_dfon2[64] = +0.25 * d2f_dn2_be * n0_d * n0_f;
        d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_d * n0_f;

        dC_dfon[66] = -0.25 * f_interp_cd * n0_f;
        dC_dfon[67] = +0.25 * f_interp_cd * n0_f;

    } else if (pair_idx == 2) {
        const double dx_dn_cd = n0_d - n0_c;
        const double d2x_dn2_cd = -2.0;
        const double df_dn_cd = df_interp_cd * dx_dn_cd;
        const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

        dC_dfon[0] = 0.125 * n0_a * n0_b;
        dC_dfon[1] = -0.125 * n0_a * n0_b;
        dC_dfon[2] = 0.125 * n0_a * n0_e;
        dC_dfon[3] = -0.125 * n0_a * n0_e;
        dC_dfon[4] = 0.125 * n0_b * n0_f;
        dC_dfon[5] = -0.125 * n0_b * n0_f;
        dC_dfon[6] = 0.125 * n0_e * n0_f;
        dC_dfon[7] = -0.125 * n0_e * n0_f;

        dC_dfon[8] = -0.25 * df_dn_cd * n0_a * n0_b;
        dC_dfon[9] = +0.25 * df_dn_cd * n0_a * n0_b;
        d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_a * n0_b;
        d2C_dfon2[9] = +0.25 * d2f_dn2_cd * n0_a * n0_b;

        dC_dfon[10] = -0.25 * f_interp_be * n0_a;
        dC_dfon[11] = +0.25 * f_interp_be * n0_a;

        dC_dfon[18] = +0.25 * f_interp_be * n0_a;
        dC_dfon[19] = -0.25 * f_interp_be * n0_a;

        dC_dfon[20] = +0.25 * df_dn_cd * n0_a * n0_e;
        dC_dfon[21] = -0.25 * df_dn_cd * n0_a * n0_e;
        d2C_dfon2[20] = +0.25 * d2f_dn2_cd * n0_a * n0_e;
        d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_a * n0_e;

        dC_dfon[22] = -0.25 * f_interp_af * n0_b;
        dC_dfon[23] = +0.25 * f_interp_af * n0_b;

        dC_dfon[30] = +0.25 * f_interp_af * n0_b;
        dC_dfon[31] = -0.25 * f_interp_af * n0_b;

        dC_dfon[44] = -0.25 * f_interp_af * n0_e;
        dC_dfon[45] = +0.25 * f_interp_af * n0_e;

        dC_dfon[52] = +0.25 * f_interp_af * n0_e;
        dC_dfon[53] = -0.25 * f_interp_af * n0_e;

        dC_dfon[54] = +0.25 * df_dn_cd * n0_b * n0_f;
        dC_dfon[55] = -0.25 * df_dn_cd * n0_b * n0_f;
        d2C_dfon2[54] = +0.25 * d2f_dn2_cd * n0_b * n0_f;
        d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_b * n0_f;

        dC_dfon[56] = +0.25 * f_interp_be * n0_f;
        dC_dfon[57] = -0.25 * f_interp_be * n0_f;

        dC_dfon[64] = -0.25 * f_interp_be * n0_f;
        dC_dfon[65] = +0.25 * f_interp_be * n0_f;

        dC_dfon[66] = +0.25 * df_dn_cd * n0_e * n0_f;
        dC_dfon[67] = -0.25 * df_dn_cd * n0_e * n0_f;
        d2C_dfon2[66] = +0.25 * d2f_dn2_cd * n0_e * n0_f;
        d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_e * n0_f;
    }
}

// OSS1: n-layer derivative is zero; m-layer derivative in OSS1_oss_fon().
void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS2: n-layer derivative is zero; m-layer derivative in OSS2_oss_fon().
void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS3: n-layer derivative is zero; m-layer derivative in OSS3_oss_fon().
void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS3(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// --- Section 5: Per-config FON derivatives (m-FON (OSS-style)) ---

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS1_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = m0_e - m0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[22] = 0.5 * m0_c;
    dC_dfon[23] = -0.25 * m0_c;

    dC_dfon[24] = 0.25 * f_interp_cd;
    dC_dfon[25] = -0.25 * f_interp_cd;
    dC_dfon[27] = -0.25 * f_interp_cd;
    dC_dfon[29] = 0.25 * f_interp_cd;

    dC_dfon[30] = 0.5 * m0_d;
    dC_dfon[31] = -0.25 * m0_d;

    dC_dfon[32] = 0.25 * df_dn_be * m0_c;
    dC_dfon[33] = -0.25 * df_dn_be * m0_c;
    d2C_dfon2[32] = 0.25 * d2f_dn2_be * m0_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_be * m0_c;

    dC_dfon[35] = 0.25 * df_dn_be * m0_d;
    dC_dfon[36] = -0.25 * df_dn_be * m0_d;
    d2C_dfon2[35] = 0.25 * d2f_dn2_be * m0_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_be * m0_d;

    dC_dfon[38] = -0.25 * df_dn_be * m0_c;
    dC_dfon[40] = 0.25 * df_dn_be * m0_c;
    d2C_dfon2[38] = -0.25 * d2f_dn2_be * m0_c;
    d2C_dfon2[40] = 0.25 * d2f_dn2_be * m0_c;

    dC_dfon[41] = -0.25 * df_dn_be * m0_d;
    dC_dfon[43] = 0.25 * df_dn_be * m0_d;
    d2C_dfon2[41] = -0.25 * d2f_dn2_be * m0_d;
    d2C_dfon2[43] = 0.25 * d2f_dn2_be * m0_d;

    dC_dfon[44] = -0.5 * m0_c;
    dC_dfon[45] = 0.25 * m0_c;

    dC_dfon[46] = -0.25 * f_interp_cd;
    dC_dfon[47] = 0.25 * f_interp_cd;
    dC_dfon[49] = 0.25 * f_interp_cd;
    dC_dfon[51] = -0.25 * f_interp_cd;

    dC_dfon[52] = -0.5 * m0_d;
    dC_dfon[53] = 0.25 * m0_d;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS1_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m0_d - m0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[22] = 0.5 * m0_b;
    dC_dfon[23] = -0.25 * m0_b;

    dC_dfon[24] = 0.25 * df_dn_cd * m0_b;
    dC_dfon[25] = -0.25 * df_dn_cd * m0_b;
    dC_dfon[27] = -0.25 * df_dn_cd * m0_b;
    dC_dfon[29] = 0.25 * df_dn_cd * m0_b;
    d2C_dfon2[24] = 0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[27] = -0.25 * d2f_dn2_cd * m0_b;
    d2C_dfon2[29] = 0.25 * d2f_dn2_cd * m0_b;

    dC_dfon[30] = -0.5 * m0_b;
    dC_dfon[31] = 0.25 * m0_b;

    dC_dfon[32] = 0.25 * f_interp_be;
    dC_dfon[33] = -0.25 * f_interp_be;

    dC_dfon[35] = -0.25 * f_interp_be;
    dC_dfon[36] = 0.25 * f_interp_be;

    dC_dfon[38] = -0.25 * f_interp_be;
    dC_dfon[40] = 0.25 * f_interp_be;

    dC_dfon[41] = 0.25 * f_interp_be;
    dC_dfon[43] = -0.25 * f_interp_be;

    dC_dfon[44] = 0.5 * m0_e;
    dC_dfon[45] = -0.25 * m0_e;

    dC_dfon[46] = 0.25 * df_dn_cd * m0_e;
    dC_dfon[47] = -0.25 * df_dn_cd * m0_e;
    dC_dfon[49] = -0.25 * df_dn_cd * m0_e;
    dC_dfon[51] = 0.25 * df_dn_cd * m0_e;
    d2C_dfon2[46] = 0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[49] = -0.25 * d2f_dn2_cd * m0_e;
    d2C_dfon2[51] = 0.25 * d2f_dn2_cd * m0_e;

    dC_dfon[52] = -0.5 * m0_e;
    dC_dfon[53] = 0.25 * m0_e;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS2_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = m0_f - m0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[10] = 0.5 * m0_c;
    dC_dfon[11] = -0.25 * m0_c;

    dC_dfon[12] = 0.25 * f_interp_cd;
    dC_dfon[13] = -0.25 * f_interp_cd;
    dC_dfon[15] = -0.25 * f_interp_cd;
    dC_dfon[17] = 0.25 * f_interp_cd;

    dC_dfon[18] = 0.5 * m0_d;
    dC_dfon[19] = -0.25 * m0_d;

    dC_dfon[33] = -0.25 * df_dn_af * m0_c;
    dC_dfon[34] = 0.25 * df_dn_af * m0_c;
    d2C_dfon2[33] = -0.25 * d2f_dn2_af * m0_c;
    d2C_dfon2[34] = 0.25 * d2f_dn2_af * m0_c;

    dC_dfon[36] = -0.25 * df_dn_af * m0_d;
    dC_dfon[37] = 0.25 * df_dn_af * m0_d;
    d2C_dfon2[36] = -0.25 * d2f_dn2_af * m0_d;
    d2C_dfon2[37] = 0.25 * d2f_dn2_af * m0_d;

    dC_dfon[38] = -0.25 * df_dn_af * m0_c;
    dC_dfon[39] = 0.25 * df_dn_af * m0_c;
    d2C_dfon2[38] = -0.25 * d2f_dn2_af * m0_c;
    d2C_dfon2[39] = 0.25 * d2f_dn2_af * m0_c;

    dC_dfon[41] = -0.25 * df_dn_af * m0_d;
    dC_dfon[42] = 0.25 * df_dn_af * m0_d;
    d2C_dfon2[41] = -0.25 * d2f_dn2_af * m0_d;
    d2C_dfon2[42] = 0.25 * d2f_dn2_af * m0_d;

    dC_dfon[56] = 0.25 * m0_c;
    dC_dfon[57] = -0.5 * m0_c;

    dC_dfon[58] = -0.25 * f_interp_cd;
    dC_dfon[60] = 0.25 * f_interp_cd;
    dC_dfon[62] = 0.25 * f_interp_cd;
    dC_dfon[63] = -0.25 * f_interp_cd;

    dC_dfon[64] = 0.25 * m0_d;
    dC_dfon[65] = -0.5 * m0_d;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS2_oss_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = m0_d - m0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[10] = 0.5 * m0_a;
    dC_dfon[11] = -0.25 * m0_a;

    dC_dfon[12] = 0.25 * df_dn_cd * m0_a;
    dC_dfon[13] = -0.25 * df_dn_cd * m0_a;
    dC_dfon[15] = -0.25 * df_dn_cd * m0_a;
    dC_dfon[17] = 0.25 * df_dn_cd * m0_a;
    d2C_dfon2[12] = 0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[15] = -0.25 * d2f_dn2_cd * m0_a;
    d2C_dfon2[17] = 0.25 * d2f_dn2_cd * m0_a;

    dC_dfon[18] = -0.5 * m0_a;
    dC_dfon[19] = 0.25 * m0_a;

    dC_dfon[33] = -0.25 * f_interp_af;
    dC_dfon[34] = 0.25 * f_interp_af;

    dC_dfon[36] = 0.25 * f_interp_af;
    dC_dfon[37] = -0.25 * f_interp_af;

    dC_dfon[38] = -0.25 * f_interp_af;
    dC_dfon[39] = 0.25 * f_interp_af;

    dC_dfon[41] = 0.25 * f_interp_af;
    dC_dfon[42] = -0.25 * f_interp_af;

    dC_dfon[56] = -0.25 * m0_f;
    dC_dfon[57] = 0.5 * m0_f;

    dC_dfon[58] = 0.25 * df_dn_cd * m0_f;
    dC_dfon[60] = -0.25 * df_dn_cd * m0_f;
    dC_dfon[62] = -0.25 * df_dn_cd * m0_f;
    dC_dfon[63] = 0.25 * df_dn_cd * m0_f;
    d2C_dfon2[58] = 0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[62] = -0.25 * d2f_dn2_cd * m0_f;
    d2C_dfon2[63] = 0.25 * d2f_dn2_cd * m0_f;

    dC_dfon[64] = 0.25 * m0_f;
    dC_dfon[65] = -0.5 * m0_f;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS3_oss_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_af = m0_f - m0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[8] = 0.5 * m0_b;
    dC_dfon[9] = -0.25 * m0_b;

    dC_dfon[13] = -0.25 * f_interp_be;
    dC_dfon[14] = 0.25 * f_interp_be;
    dC_dfon[15] = -0.25 * f_interp_be;
    dC_dfon[16] = 0.25 * f_interp_be;

    dC_dfon[20] = -0.25 * m0_e;
    dC_dfon[21] = 0.5 * m0_e;

    dC_dfon[25] = -0.25 * df_dn_af * m0_b;
    dC_dfon[26] = 0.25 * df_dn_af * m0_b;
    dC_dfon[27] = -0.25 * df_dn_af * m0_b;
    dC_dfon[28] = 0.25 * df_dn_af * m0_b;
    d2C_dfon2[25] = -0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[26] = 0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[27] = -0.25 * d2f_dn2_af * m0_b;
    d2C_dfon2[28] = 0.25 * d2f_dn2_af * m0_b;

    dC_dfon[47] = -0.25 * df_dn_af * m0_e;
    dC_dfon[48] = 0.25 * df_dn_af * m0_e;
    dC_dfon[49] = -0.25 * df_dn_af * m0_e;
    dC_dfon[50] = 0.25 * df_dn_af * m0_e;
    d2C_dfon2[47] = -0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[48] = 0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[49] = -0.25 * d2f_dn2_af * m0_e;
    d2C_dfon2[50] = 0.25 * d2f_dn2_af * m0_e;

    dC_dfon[54] = 0.25 * m0_b;
    dC_dfon[55] = -0.5 * m0_b;

    dC_dfon[59] = -0.25 * f_interp_be;
    dC_dfon[60] = 0.25 * f_interp_be;
    dC_dfon[61] = -0.25 * f_interp_be;
    dC_dfon[62] = 0.25 * f_interp_be;

    dC_dfon[66] = 0.25 * m0_e;
    dC_dfon[67] = -0.5 * m0_e;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS3_oss_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);

    const double dx_dn_be = m0_e - m0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[8] = 0.5 * m0_a;
    dC_dfon[9] = -0.25 * m0_a;

    dC_dfon[13] = -0.25 * df_dn_be * m0_a;
    dC_dfon[14] = 0.25 * df_dn_be * m0_a;
    dC_dfon[15] = -0.25 * df_dn_be * m0_a;
    dC_dfon[16] = 0.25 * df_dn_be * m0_a;
    d2C_dfon2[13] = -0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[14] = 0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[15] = -0.25 * d2f_dn2_be * m0_a;
    d2C_dfon2[16] = 0.25 * d2f_dn2_be * m0_a;

    dC_dfon[20] = 0.25 * m0_a;
    dC_dfon[21] = -0.5 * m0_a;

    dC_dfon[25] = -0.25 * f_interp_af;
    dC_dfon[26] = 0.25 * f_interp_af;
    dC_dfon[27] = -0.25 * f_interp_af;
    dC_dfon[28] = 0.25 * f_interp_af;

    dC_dfon[47] = 0.25 * f_interp_af;
    dC_dfon[48] = -0.25 * f_interp_af;
    dC_dfon[49] = 0.25 * f_interp_af;
    dC_dfon[50] = -0.25 * f_interp_af;

    dC_dfon[54] = -0.25 * m0_f;
    dC_dfon[55] = 0.5 * m0_f;

    dC_dfon[59] = 0.25 * df_dn_be * m0_f;
    dC_dfon[60] = -0.25 * df_dn_be * m0_f;
    dC_dfon[61] = 0.25 * df_dn_be * m0_f;
    dC_dfon[62] = -0.25 * df_dn_be * m0_f;
    d2C_dfon2[59] = 0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[60] = -0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[61] = 0.25 * d2f_dn2_be * m0_f;
    d2C_dfon2[62] = -0.25 * d2f_dn2_be * m0_f;

    dC_dfon[66] = 0.25 * m0_f;
    dC_dfon[67] = -0.5 * m0_f;
}

// --- Section 5: Per-config FON derivatives (n-FON (PPS-style)) ---

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_af(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double d2x_dn2_af = -2.0;
    const double df_dn_af = df_interp_af * dx_dn_af;
    const double d2f_dn2_af = d2f_interp_af * dx_dn_af * dx_dn_af + df_interp_af * d2x_dn2_af;

    dC_dfon[0] = 0.125 * n0_b * n0_c;
    dC_dfon[1] = 0.125 * n0_b * n0_d;
    dC_dfon[2] = 0.125 * n0_c * n0_e;
    dC_dfon[3] = 0.125 * n0_d * n0_e;
    dC_dfon[4] = -0.125 * n0_b * n0_c;
    dC_dfon[5] = -0.125 * n0_b * n0_d;
    dC_dfon[6] = -0.125 * n0_c * n0_e;
    dC_dfon[7] = -0.125 * n0_d * n0_e;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_b;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_b;

    dC_dfon[10] = -0.25 * f_interp_be * n0_c;
    dC_dfon[11] = 0.25 * f_interp_be * n0_c;

    dC_dfon[18] = -0.25 * f_interp_be * n0_d;
    dC_dfon[19] = 0.25 * f_interp_be * n0_d;

    dC_dfon[20] = 0.25 * f_interp_cd * n0_e;
    dC_dfon[21] = -0.25 * f_interp_cd * n0_e;

    dC_dfon[22] = -0.25 * df_dn_af * n0_b * n0_c;
    dC_dfon[23] = 0.25 * df_dn_af * n0_b * n0_c;
    d2C_dfon2[22] = -0.25 * d2f_dn2_af * n0_b * n0_c;
    d2C_dfon2[23] = 0.25 * d2f_dn2_af * n0_b * n0_c;

    dC_dfon[30] = -0.25 * df_dn_af * n0_b * n0_d;
    dC_dfon[31] = 0.25 * df_dn_af * n0_b * n0_d;
    d2C_dfon2[30] = -0.25 * d2f_dn2_af * n0_b * n0_d;
    d2C_dfon2[31] = 0.25 * d2f_dn2_af * n0_b * n0_d;

    dC_dfon[44] = -0.25 * df_dn_af * n0_c * n0_e;
    dC_dfon[45] = 0.25 * df_dn_af * n0_c * n0_e;
    d2C_dfon2[44] = -0.25 * d2f_dn2_af * n0_c * n0_e;
    d2C_dfon2[45] = 0.25 * d2f_dn2_af * n0_c * n0_e;

    dC_dfon[52] = -0.25 * df_dn_af * n0_d * n0_e;
    dC_dfon[53] = 0.25 * df_dn_af * n0_d * n0_e;
    d2C_dfon2[52] = -0.25 * d2f_dn2_af * n0_d * n0_e;
    d2C_dfon2[53] = 0.25 * d2f_dn2_af * n0_d * n0_e;

    dC_dfon[54] = -0.25 * f_interp_cd * n0_b;
    dC_dfon[55] = 0.25 * f_interp_cd * n0_b;

    dC_dfon[56] = -0.25 * f_interp_be * n0_c;
    dC_dfon[57] = 0.25 * f_interp_be * n0_c;

    dC_dfon[64] = -0.25 * f_interp_be * n0_d;
    dC_dfon[65] = 0.25 * f_interp_be * n0_d;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_e;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_e;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_be(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_be = n0_e - n0_b;
    const double d2x_dn2_be = -2.0;
    const double df_dn_be = df_interp_be * dx_dn_be;
    const double d2f_dn2_be = d2f_interp_be * dx_dn_be * dx_dn_be + df_interp_be * d2x_dn2_be;

    dC_dfon[0] = 0.125 * n0_a * n0_c;
    dC_dfon[1] = 0.125 * n0_a * n0_d;
    dC_dfon[2] = -0.125 * n0_a * n0_c;
    dC_dfon[3] = -0.125 * n0_a * n0_d;
    dC_dfon[4] = 0.125 * n0_c * n0_f;
    dC_dfon[5] = 0.125 * n0_d * n0_f;
    dC_dfon[6] = -0.125 * n0_c * n0_f;
    dC_dfon[7] = -0.125 * n0_d * n0_f;

    dC_dfon[8] = -0.25 * f_interp_cd * n0_a;
    dC_dfon[9] = 0.25 * f_interp_cd * n0_a;

    dC_dfon[10] = -0.25 * df_dn_be * n0_a * n0_c;
    dC_dfon[11] = 0.25 * df_dn_be * n0_a * n0_c;
    d2C_dfon2[10] = -0.25 * d2f_dn2_be * n0_a * n0_c;
    d2C_dfon2[11] = 0.25 * d2f_dn2_be * n0_a * n0_c;

    dC_dfon[18] = -0.25 * df_dn_be * n0_a * n0_d;
    dC_dfon[19] = 0.25 * df_dn_be * n0_a * n0_d;
    d2C_dfon2[18] = -0.25 * d2f_dn2_be * n0_a * n0_d;
    d2C_dfon2[19] = 0.25 * d2f_dn2_be * n0_a * n0_d;

    dC_dfon[20] = -0.25 * f_interp_cd * n0_a;
    dC_dfon[21] = 0.25 * f_interp_cd * n0_a;

    dC_dfon[22] = -0.25 * f_interp_af * n0_c;
    dC_dfon[23] = 0.25 * f_interp_af * n0_c;

    dC_dfon[30] = -0.25 * f_interp_af * n0_d;
    dC_dfon[31] = 0.25 * f_interp_af * n0_d;

    dC_dfon[44] = 0.25 * f_interp_af * n0_c;
    dC_dfon[45] = -0.25 * f_interp_af * n0_c;

    dC_dfon[52] = 0.25 * f_interp_af * n0_d;
    dC_dfon[53] = -0.25 * f_interp_af * n0_d;

    dC_dfon[54] = 0.25 * f_interp_cd * n0_f;
    dC_dfon[55] = -0.25 * f_interp_cd * n0_f;

    dC_dfon[56] = 0.25 * df_dn_be * n0_c * n0_f;
    dC_dfon[57] = -0.25 * df_dn_be * n0_c * n0_f;
    d2C_dfon2[56] = 0.25 * d2f_dn2_be * n0_c * n0_f;
    d2C_dfon2[57] = -0.25 * d2f_dn2_be * n0_c * n0_f;

    dC_dfon[64] = 0.25 * df_dn_be * n0_d * n0_f;
    dC_dfon[65] = -0.25 * df_dn_be * n0_d * n0_f;
    d2C_dfon2[64] = 0.25 * d2f_dn2_be * n0_d * n0_f;
    d2C_dfon2[65] = -0.25 * d2f_dn2_be * n0_d * n0_f;

    dC_dfon[66] = -0.25 * f_interp_cd * n0_f;
    dC_dfon[67] = 0.25 * f_interp_cd * n0_f;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_cd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double d2f_interp_af = d2f_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double d2f_interp_be = d2f_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);
    const double d2f_interp_cd = d2f_interp(fon_prod_cd);

    const double dx_dn_cd = n0_d - n0_c;
    const double d2x_dn2_cd = -2.0;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;
    const double d2f_dn2_cd = d2f_interp_cd * dx_dn_cd * dx_dn_cd + df_interp_cd * d2x_dn2_cd;

    dC_dfon[0] = 0.125 * n0_a * n0_b;
    dC_dfon[1] = -0.125 * n0_a * n0_b;
    dC_dfon[2] = 0.125 * n0_a * n0_e;
    dC_dfon[3] = -0.125 * n0_a * n0_e;
    dC_dfon[4] = 0.125 * n0_b * n0_f;
    dC_dfon[5] = -0.125 * n0_b * n0_f;
    dC_dfon[6] = 0.125 * n0_e * n0_f;
    dC_dfon[7] = -0.125 * n0_e * n0_f;

    dC_dfon[8] = -0.25 * df_dn_cd * n0_a * n0_b;
    dC_dfon[9] = 0.25 * df_dn_cd * n0_a * n0_b;
    d2C_dfon2[8] = -0.25 * d2f_dn2_cd * n0_a * n0_b;
    d2C_dfon2[9] = 0.25 * d2f_dn2_cd * n0_a * n0_b;

    dC_dfon[10] = -0.25 * f_interp_be * n0_a;
    dC_dfon[11] = 0.25 * f_interp_be * n0_a;

    dC_dfon[18] = 0.25 * f_interp_be * n0_a;
    dC_dfon[19] = -0.25 * f_interp_be * n0_a;

    dC_dfon[20] = 0.25 * df_dn_cd * n0_a * n0_e;
    dC_dfon[21] = -0.25 * df_dn_cd * n0_a * n0_e;
    d2C_dfon2[20] = 0.25 * d2f_dn2_cd * n0_a * n0_e;
    d2C_dfon2[21] = -0.25 * d2f_dn2_cd * n0_a * n0_e;

    dC_dfon[22] = -0.25 * f_interp_af * n0_b;
    dC_dfon[23] = 0.25 * f_interp_af * n0_b;

    dC_dfon[30] = 0.25 * f_interp_af * n0_b;
    dC_dfon[31] = -0.25 * f_interp_af * n0_b;

    dC_dfon[44] = -0.25 * f_interp_af * n0_e;
    dC_dfon[45] = 0.25 * f_interp_af * n0_e;

    dC_dfon[52] = 0.25 * f_interp_af * n0_e;
    dC_dfon[53] = -0.25 * f_interp_af * n0_e;

    dC_dfon[54] = 0.25 * df_dn_cd * n0_b * n0_f;
    dC_dfon[55] = -0.25 * df_dn_cd * n0_b * n0_f;
    d2C_dfon2[54] = 0.25 * d2f_dn2_cd * n0_b * n0_f;
    d2C_dfon2[55] = -0.25 * d2f_dn2_cd * n0_b * n0_f;

    dC_dfon[56] = 0.25 * f_interp_be * n0_f;
    dC_dfon[57] = -0.25 * f_interp_be * n0_f;

    dC_dfon[64] = -0.25 * f_interp_be * n0_f;
    dC_dfon[65] = 0.25 * f_interp_be * n0_f;

    dC_dfon[66] = 0.25 * df_dn_cd * n0_e * n0_f;
    dC_dfon[67] = -0.25 * df_dn_cd * n0_e * n0_f;
    d2C_dfon2[66] = 0.25 * d2f_dn2_cd * n0_e * n0_f;
    d2C_dfon2[67] = -0.25 * d2f_dn2_cd * n0_e * n0_f;
}

// --- Section 5b: Per-config FON mixed derivatives (m-FON) ---

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS1_oss_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS1 mixed derivative: d2C/(dm'_b * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_be = m0_b * m0_e;
    const double fon_prod_cd = m0_c * m0_d;
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_be = m0_e - m0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = m0_d - m0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[22] = 0.5;
    d2C_mixed[23] = -0.25;
    d2C_mixed[24] = 0.25 * df_dn_cd;
    d2C_mixed[25] = -0.25 * df_dn_cd;
    d2C_mixed[27] = -0.25 * df_dn_cd;
    d2C_mixed[29] = 0.25 * df_dn_cd;
    d2C_mixed[30] = -0.5;
    d2C_mixed[31] = 0.25;
    d2C_mixed[32] = 0.25 * df_dn_be;
    d2C_mixed[33] = -0.25 * df_dn_be;
    d2C_mixed[35] = -0.25 * df_dn_be;
    d2C_mixed[36] = 0.25 * df_dn_be;
    d2C_mixed[38] = -0.25 * df_dn_be;
    d2C_mixed[40] = 0.25 * df_dn_be;
    d2C_mixed[41] = 0.25 * df_dn_be;
    d2C_mixed[43] = -0.25 * df_dn_be;
    d2C_mixed[44] = -0.5;
    d2C_mixed[45] = 0.25;
    d2C_mixed[46] = -0.25 * df_dn_cd;
    d2C_mixed[47] = 0.25 * df_dn_cd;
    d2C_mixed[49] = 0.25 * df_dn_cd;
    d2C_mixed[51] = -0.25 * df_dn_cd;
    d2C_mixed[52] = 0.5;
    d2C_mixed[53] = -0.25;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS2_oss_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // OSS2 mixed derivative: d2C/(dm'_a * dm'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_c = m_geminals_[2].fon_p;
    const double m0_d = m_geminals_[2].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_cd = m0_c * m0_d;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = m0_f - m0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_cd = m0_d - m0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[10] = 0.5;
    d2C_mixed[11] = -0.25;
    d2C_mixed[12] = 0.25 * df_dn_cd;
    d2C_mixed[13] = -0.25 * df_dn_cd;
    d2C_mixed[15] = -0.25 * df_dn_cd;
    d2C_mixed[17] = 0.25 * df_dn_cd;
    d2C_mixed[18] = -0.5;
    d2C_mixed[19] = 0.25;
    d2C_mixed[33] = -0.25 * df_dn_af;
    d2C_mixed[34] = 0.25 * df_dn_af;
    d2C_mixed[36] = 0.25 * df_dn_af;
    d2C_mixed[37] = -0.25 * df_dn_af;
    d2C_mixed[38] = -0.25 * df_dn_af;
    d2C_mixed[39] = 0.25 * df_dn_af;
    d2C_mixed[41] = 0.25 * df_dn_af;
    d2C_mixed[42] = -0.25 * df_dn_af;
    d2C_mixed[56] = 0.25;
    d2C_mixed[57] = -0.5;
    d2C_mixed[58] = -0.25 * df_dn_cd;
    d2C_mixed[60] = 0.25 * df_dn_cd;
    d2C_mixed[62] = 0.25 * df_dn_cd;
    d2C_mixed[63] = -0.25 * df_dn_cd;
    d2C_mixed[64] = -0.25;
    d2C_mixed[65] = 0.5;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_OSS3_oss_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // OSS3 mixed derivative: d2C/(dm'_a * dm'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_f = m_geminals_[0].fon_q;
    const double m0_b = m_geminals_[1].fon_p;
    const double m0_e = m_geminals_[1].fon_q;
    const double fon_prod_af = m0_a * m0_f;
    const double fon_prod_be = m0_b * m0_e;
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);

    const double dx_dn_af = m0_f - m0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = m0_e - m0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    d2C_mixed[8] = 0.5;
    d2C_mixed[9] = -0.25;
    d2C_mixed[13] = -0.25 * df_dn_be;
    d2C_mixed[14] = 0.25 * df_dn_be;
    d2C_mixed[15] = -0.25 * df_dn_be;
    d2C_mixed[16] = 0.25 * df_dn_be;
    d2C_mixed[20] = 0.25;
    d2C_mixed[21] = -0.5;
    d2C_mixed[25] = -0.25 * df_dn_af;
    d2C_mixed[26] = 0.25 * df_dn_af;
    d2C_mixed[27] = -0.25 * df_dn_af;
    d2C_mixed[28] = 0.25 * df_dn_af;
    d2C_mixed[47] = 0.25 * df_dn_af;
    d2C_mixed[48] = -0.25 * df_dn_af;
    d2C_mixed[49] = 0.25 * df_dn_af;
    d2C_mixed[50] = -0.25 * df_dn_af;
    d2C_mixed[54] = 0.25;
    d2C_mixed[55] = -0.5;
    d2C_mixed[59] = -0.25 * df_dn_be;
    d2C_mixed[60] = 0.25 * df_dn_be;
    d2C_mixed[61] = -0.25 * df_dn_be;
    d2C_mixed[62] = 0.25 * df_dn_be;
    d2C_mixed[66] = -0.25;
    d2C_mixed[67] = 0.5;
}

// --- Section 5b: Per-config FON mixed derivatives (n-FON) ---

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_mixed_af_be(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_c;
    d2C_mixed[1] = 0.125 * n0_d;
    d2C_mixed[2] = -0.125 * n0_c;
    d2C_mixed[3] = -0.125 * n0_d;
    d2C_mixed[4] = -0.125 * n0_c;
    d2C_mixed[5] = -0.125 * n0_d;
    d2C_mixed[6] = 0.125 * n0_c;
    d2C_mixed[7] = 0.125 * n0_d;
    d2C_mixed[8] = -0.25 * f_interp_cd;
    d2C_mixed[9] = 0.25 * f_interp_cd;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[18] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[19] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[20] = -0.25 * f_interp_cd;
    d2C_mixed[21] = 0.25 * f_interp_cd;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[30] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[31] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[44] = 0.25 * df_dn_af * n0_c;
    d2C_mixed[45] = -0.25 * df_dn_af * n0_c;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_d;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_d;
    d2C_mixed[54] = -0.25 * f_interp_cd;
    d2C_mixed[55] = 0.25 * f_interp_cd;
    d2C_mixed[56] = -0.25 * df_dn_be * n0_c;
    d2C_mixed[57] = 0.25 * df_dn_be * n0_c;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_d;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_d;
    d2C_mixed[66] = 0.25 * f_interp_cd;
    d2C_mixed[67] = -0.25 * f_interp_cd;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_mixed_af_cd(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_a * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_b;
    d2C_mixed[1] = -0.125 * n0_b;
    d2C_mixed[2] = 0.125 * n0_e;
    d2C_mixed[3] = -0.125 * n0_e;
    d2C_mixed[4] = -0.125 * n0_b;
    d2C_mixed[5] = 0.125 * n0_b;
    d2C_mixed[6] = -0.125 * n0_e;
    d2C_mixed[7] = 0.125 * n0_e;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[10] = -0.25 * f_interp_be;
    d2C_mixed[11] = 0.25 * f_interp_be;
    d2C_mixed[18] = 0.25 * f_interp_be;
    d2C_mixed[19] = -0.25 * f_interp_be;
    d2C_mixed[20] = 0.25 * df_dn_cd * n0_e;
    d2C_mixed[21] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[22] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[23] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[30] = 0.25 * df_dn_af * n0_b;
    d2C_mixed[31] = -0.25 * df_dn_af * n0_b;
    d2C_mixed[44] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[45] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[52] = 0.25 * df_dn_af * n0_e;
    d2C_mixed[53] = -0.25 * df_dn_af * n0_e;
    d2C_mixed[54] = -0.25 * df_dn_cd * n0_b;
    d2C_mixed[55] = 0.25 * df_dn_cd * n0_b;
    d2C_mixed[56] = -0.25 * f_interp_be;
    d2C_mixed[57] = 0.25 * f_interp_be;
    d2C_mixed[64] = 0.25 * f_interp_be;
    d2C_mixed[65] = -0.25 * f_interp_be;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_e;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_e;
}

void REKS66_Scheme0_Spin0_4SA::compute_weight_derivs_PPS1_pps_fon_mixed_be_cd(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_b * dn'_c)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_f = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_e = n_geminals_[1].fon_q;
    const double n0_c = n_geminals_[2].fon_p;
    const double n0_d = n_geminals_[2].fon_q;
    const double fon_prod_af = n0_a * n0_f;
    const double fon_prod_be = n0_b * n0_e;
    const double fon_prod_cd = n0_c * n0_d;

    const double f_interp_af = f_interp(fon_prod_af);
    const double f_interp_be = f_interp(fon_prod_be);
    const double f_interp_cd = f_interp(fon_prod_cd);
    const double df_interp_af = df_interp(fon_prod_af);
    const double df_interp_be = df_interp(fon_prod_be);
    const double df_interp_cd = df_interp(fon_prod_cd);

    const double dx_dn_af = n0_f - n0_a;
    const double df_dn_af = df_interp_af * dx_dn_af;

    const double dx_dn_be = n0_e - n0_b;
    const double df_dn_be = df_interp_be * dx_dn_be;

    const double dx_dn_cd = n0_d - n0_c;
    const double df_dn_cd = df_interp_cd * dx_dn_cd;

    d2C_mixed[0] = 0.125 * n0_a;
    d2C_mixed[1] = -0.125 * n0_a;
    d2C_mixed[2] = -0.125 * n0_a;
    d2C_mixed[3] = 0.125 * n0_a;
    d2C_mixed[4] = 0.125 * n0_f;
    d2C_mixed[5] = -0.125 * n0_f;
    d2C_mixed[6] = -0.125 * n0_f;
    d2C_mixed[7] = 0.125 * n0_f;
    d2C_mixed[8] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[9] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[10] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[11] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[18] = 0.25 * df_dn_be * n0_a;
    d2C_mixed[19] = -0.25 * df_dn_be * n0_a;
    d2C_mixed[20] = -0.25 * df_dn_cd * n0_a;
    d2C_mixed[21] = 0.25 * df_dn_cd * n0_a;
    d2C_mixed[22] = -0.25 * f_interp_af;
    d2C_mixed[23] = 0.25 * f_interp_af;
    d2C_mixed[30] = 0.25 * f_interp_af;
    d2C_mixed[31] = -0.25 * f_interp_af;
    d2C_mixed[44] = 0.25 * f_interp_af;
    d2C_mixed[45] = -0.25 * f_interp_af;
    d2C_mixed[52] = -0.25 * f_interp_af;
    d2C_mixed[53] = 0.25 * f_interp_af;
    d2C_mixed[54] = 0.25 * df_dn_cd * n0_f;
    d2C_mixed[55] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[56] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[57] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[64] = -0.25 * df_dn_be * n0_f;
    d2C_mixed[65] = 0.25 * df_dn_be * n0_f;
    d2C_mixed[66] = -0.25 * df_dn_cd * n0_f;
    d2C_mixed[67] = 0.25 * df_dn_cd * n0_f;
}

// --- Per-geminal m-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::MWeightContribution>
REKS66_Scheme0_Spin0_4SA::compute_m_weight_derivs(int g) const {
    std::vector<MWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_OSS3_oss_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                MWeightContribution c;
                c.config_K = 1;
                compute_weight_derivs_OSS1_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_OSS3_oss_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                MWeightContribution c;
                c.config_K = 1;
                compute_weight_derivs_OSS1_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA::compute_m_weight_derivs: invalid m-geminal index");
    }
}

std::vector<REKSActiveSpace::MMixedContribution>
REKS66_Scheme0_Spin0_4SA::compute_m_mixed_weight_derivs(int g_i, int g_j) const {
    const int a = std::min(g_i, g_j);
    const int b = std::max(g_i, g_j);
    if (a == b) return {};
    std::vector<MMixedContribution> contribs;
    if (a == 0 && b == 1) {
        {
            MMixedContribution c;
            c.config_K = 3;
            compute_weight_derivs_OSS3_oss_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 0 && b == 2) {
        {
            MMixedContribution c;
            c.config_K = 2;
            compute_weight_derivs_OSS2_oss_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 1 && b == 2) {
        {
            MMixedContribution c;
            c.config_K = 1;
            compute_weight_derivs_OSS1_oss_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else {
        throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA::compute_m_mixed_weight_derivs: invalid m-geminal pair");
    }
    return contribs;
}

void REKS66_Scheme0_Spin0_4SA::compute_m_geminal_energy_derivs(
    int g,
    const std::vector<double>& w_configs,
    const std::vector<double>& E_micro,
    double& dE_dfon,
    double& d2E_dfon2) const {

    dE_dfon   = 0.0;
    d2E_dfon2 = 0.0;

    for (const auto& c : compute_m_weight_derivs(g)) {
        const double w = w_configs[c.config_K];
        for (int L = 0; L < n_microstates(); ++L) {
            dE_dfon   += w * c.dC[L]  * E_micro[L];
            d2E_dfon2 += w * c.d2C[L] * E_micro[L];
        }
    }
}

// --- Per-geminal n-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::NWeightContribution>
REKS66_Scheme0_Spin0_4SA::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_af(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_be(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_cd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA::compute_n_weight_derivs: invalid n-geminal index");
    }
}

std::vector<REKSActiveSpace::NMixedContribution>
REKS66_Scheme0_Spin0_4SA::compute_n_mixed_weight_derivs(int g_i, int g_j) const {
    const int a = std::min(g_i, g_j);
    const int b = std::max(g_i, g_j);
    if (a == b) return {};
    std::vector<NMixedContribution> contribs;
    if (a == 0 && b == 1) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_af_be(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 0 && b == 2) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_af_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 1 && b == 2) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_be_cd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else {
        throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA::compute_n_mixed_weight_derivs: invalid n-geminal pair");
    }
    return contribs;
}

void REKS66_Scheme0_Spin0_4SA::compute_n_geminal_energy_derivs(
    int g,
    const std::vector<double>& w_configs,
    const std::vector<double>& E_micro,
    double& dE_dfon,
    double& d2E_dfon2) const {

    dE_dfon   = 0.0;
    d2E_dfon2 = 0.0;

    for (const auto& c : compute_n_weight_derivs(g)) {
        const double w = w_configs[c.config_K];
        for (int L = 0; L < n_microstates(); ++L) {
            dE_dfon   += w * c.dC[L]  * E_micro[L];
            d2E_dfon2 += w * c.d2C[L] * E_micro[L];
        }
    }
}

// ============================================================================
// Pure-virtual SI methods inherited from REKSActiveSpace
// (SA module never executes the SI path; throw to fail loudly if called)
// ============================================================================

void REKS66_Scheme0_Spin0_4SA::fill_SI_hamiltonian(
    std::vector<double>& /*H*/, int /*n*/,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& /*lagrangians*/,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& /*active_eri*/) const {
    throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA: SA module has no SI Hamiltonian");
}

void REKS66_Scheme0_Spin0_4SA::print_si_results(
    const std::vector<double>& /*E_micro*/,
    const SIResult& /*si_result*/) const {
    throw PSIEXCEPTION("REKS66_Scheme0_Spin0_4SA: SA module has no SI results");
}

}  // namespace reks
}  // namespace psi
