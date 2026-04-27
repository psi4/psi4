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
 * @file reks44_scheme1_spin0_3sa_scf.cc
 * @brief REKS(4,4) SA module: microstates, weights, weight derivatives (SCF only)
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"

#include <cmath>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS44_Scheme1_Spin0_3SA::REKS44_Scheme1_Spin0_3SA(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/4, /*n_orb=*/4,
                         /*n_micro=*/18, /*n_si=*/0, /*n_sa_micro=*/18,
                         /*n_sa_cfg=*/3, /*n_cfg=*/3, w_pps, /*scheme=*/0, include_hs) {
    n_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    m_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    units_ = {{2, {0, 2}, 0, 1}, {2, {1, 3}, 1, 1}};
    lagrangian_pairs_ = {{0, 2}, {1, 3}, {0, 3}, {1, 2}, {0, 1}, {2, 3}};
    init_microstates();
    finalize_hs();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS44_Scheme1_Spin0_3SA::init_microstates() {
    microstates_.resize(n_microstates());

    // --- Closed-shell (L=0-3) ---
    microstates_[0]  = Microstate({1, 1, 0, 0}, {1, 1, 0, 0}, "|a,a_,b,b_|");
    microstates_[1]  = Microstate({1, 0, 0, 1}, {1, 0, 0, 1}, "|a,a_,d,d_|");
    microstates_[2]  = Microstate({0, 1, 1, 0}, {0, 1, 1, 0}, "|b,b_,c,c_|");
    microstates_[3]  = Microstate({0, 0, 1, 1}, {0, 0, 1, 1}, "|c,c_,d,d_|");

    // --- (L=4-5) ---
    microstates_[4]  = Microstate({1, 1, 0, 0}, {1, 0, 0, 1}, "|a,a_,b,d_|");
    microstates_[5]  = Microstate({1, 1, 0, 1}, {1, 0, 0, 0}, "|a,a_,b,d|");

    // --- (L=6-7) ---
    microstates_[6]  = Microstate({1, 1, 0, 0}, {0, 1, 1, 0}, "|a,b,b_,c_|");
    microstates_[7]  = Microstate({1, 1, 1, 0}, {0, 1, 0, 0}, "|a,b,b_,c|");

    // --- (L=8-13) ---
    microstates_[8]  = Microstate({1, 1, 1, 0}, {0, 0, 0, 1}, "|a,b,c,d_|");
    microstates_[9]  = Microstate({1, 1, 0, 0}, {0, 0, 1, 1}, "|a,b,c_,d_|");
    microstates_[10] = Microstate({1, 1, 0, 1}, {0, 0, 1, 0}, "|a,b,c_,d|");
    microstates_[11] = Microstate({1, 0, 1, 1}, {0, 1, 0, 0}, "|a,b_,c,d|");
    microstates_[12] = Microstate({1, 0, 0, 0}, {0, 1, 1, 1}, "|a,b_,c_,d_|");
    microstates_[13] = Microstate({1, 0, 0, 1}, {0, 1, 1, 0}, "|a,b_,c_,d|");

    // --- (L=14-15) ---
    microstates_[14] = Microstate({1, 0, 1, 1}, {0, 0, 0, 1}, "|a,c,d,d_|");
    microstates_[15] = Microstate({1, 0, 0, 1}, {0, 0, 1, 1}, "|a,c_,d,d_|");

    // --- (L=16-17) ---
    microstates_[16] = Microstate({0, 1, 1, 0}, {0, 0, 1, 1}, "|b,c,c_,d_|");
    microstates_[17] = Microstate({0, 1, 1, 1}, {0, 0, 1, 0}, "|b,c,c_,d|");
}

// --- Section 3: Configuration Weights ---

void REKS44_Scheme1_Spin0_3SA::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS44_Scheme1_Spin0_3SA::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;

    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bd = f_interp(n0_b * n0_d);

    C_L[0] = 0.25 * n0_a * n0_b;
    C_L[1] = 0.25 * n0_a * n0_d;
    C_L[2] = 0.25 * n0_b * n0_c;
    C_L[3] = 0.25 * n0_c * n0_d;

    C_L[4]  = -0.5 * f_interp_bd * n0_a;
    C_L[5]  = +0.5 * f_interp_bd * n0_a;

    C_L[6]  = -0.5 * f_interp_ac * n0_b;
    C_L[7]  = +0.5 * f_interp_ac * n0_b;

    C_L[14] = +0.5 * f_interp_ac * n0_d;
    C_L[15] = -0.5 * f_interp_ac * n0_d;

    C_L[16] = -0.5 * f_interp_bd * n0_c;
    C_L[17] = +0.5 * f_interp_bd * n0_c;
}

void REKS44_Scheme1_Spin0_3SA::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_d = m_geminals_[1].fon_q;
    const double f_interp_bd = f_interp(m0_b * m0_d);

    C_L[6]  = 1.0 * m0_b;
    C_L[7]  = -0.5 * m0_b;

    C_L[9]  = -0.5 * f_interp_bd;
    C_L[10] = 0.5 * f_interp_bd;
    C_L[12] = 0.5 * f_interp_bd;
    C_L[13] = -0.5 * f_interp_bd;

    C_L[14] = -0.5 * m0_d;
    C_L[15] = 1.0 * m0_d;
}

void REKS44_Scheme1_Spin0_3SA::compute_weights_OSS2(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_c = m_geminals_[0].fon_q;
    const double f_interp_ac = f_interp(m0_a * m0_c);

    C_L[4]  = 1.0 * m0_a;
    C_L[5]  = -0.5 * m0_a;

    C_L[8]  = 0.5 * f_interp_ac;
    C_L[9]  = -0.5 * f_interp_ac;
    C_L[11] = 0.5 * f_interp_ac;
    C_L[13] = -0.5 * f_interp_ac;

    C_L[16] = 1.0 * m0_c;
    C_L[17] = -0.5 * m0_c;
}

// --- Section 4: Weight Derivatives w.r.t. n-layer FONs (PPS only; OSS stubs are zero) ---

// pair_idx: local pair index within main_scheme (range [0, pairs_per_scheme)).
// Corresponding geminal slot is n_geminals_[main_scheme * pairs_per_scheme + pair_idx].
void REKS44_Scheme1_Spin0_3SA::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        case 3: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;

    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bd = n0_b * n0_d;

    const double f_interp_ac = f_interp(fon_prod_ac);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    if (pair_idx == 0) {
        const double dx_dn_ac = n0_c - n0_a;
        const double d2x_dn2_ac = -2.0;
        const double df_dn_ac = df_interp_ac * dx_dn_ac;
        const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac + df_interp_ac * d2x_dn2_ac;

        dC_dfon[0] = 0.25 * n0_b;
        dC_dfon[1] = 0.25 * n0_d;
        dC_dfon[2] = -0.25 * n0_b;
        dC_dfon[3] = -0.25 * n0_d;

        dC_dfon[4] = -0.5 * f_interp_bd;
        dC_dfon[5] = +0.5 * f_interp_bd;

        dC_dfon[6] = -0.5 * df_dn_ac * n0_b;
        dC_dfon[7] = +0.5 * df_dn_ac * n0_b;
        d2C_dfon2[6] = -0.5 * d2f_dn2_ac * n0_b;
        d2C_dfon2[7] = +0.5 * d2f_dn2_ac * n0_b;

        dC_dfon[14] = +0.5 * df_dn_ac * n0_d;
        dC_dfon[15] = -0.5 * df_dn_ac * n0_d;
        d2C_dfon2[14] = +0.5 * d2f_dn2_ac * n0_d;
        d2C_dfon2[15] = -0.5 * d2f_dn2_ac * n0_d;

        dC_dfon[16] = +0.5 * f_interp_bd;
        dC_dfon[17] = -0.5 * f_interp_bd;

    } else if (pair_idx == 1) {
        const double dx_dn_bd = n0_d - n0_b;
        const double d2x_dn2_bd = -2.0;
        const double df_dn_bd = df_interp_bd * dx_dn_bd;
        const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

        dC_dfon[0] = 0.25 * n0_a;
        dC_dfon[1] = -0.25 * n0_a;
        dC_dfon[2] = 0.25 * n0_c;
        dC_dfon[3] = -0.25 * n0_c;

        dC_dfon[4] = -0.5 * df_dn_bd * n0_a;
        dC_dfon[5] = +0.5 * df_dn_bd * n0_a;
        d2C_dfon2[4] = -0.5 * d2f_dn2_bd * n0_a;
        d2C_dfon2[5] = +0.5 * d2f_dn2_bd * n0_a;

        dC_dfon[6] = -0.5 * f_interp_ac;
        dC_dfon[7] = +0.5 * f_interp_ac;

        dC_dfon[14] = -0.5 * f_interp_ac;
        dC_dfon[15] = +0.5 * f_interp_ac;

        dC_dfon[16] = -0.5 * df_dn_bd * n0_c;
        dC_dfon[17] = +0.5 * df_dn_bd * n0_c;
        d2C_dfon2[16] = -0.5 * d2f_dn2_bd * n0_c;
        d2C_dfon2[17] = +0.5 * d2f_dn2_bd * n0_c;
    }
}

// OSS1: n-layer derivative is zero; m-layer derivative in OSS1_oss_fon().
void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS2: n-layer derivative is zero; m-layer derivative in OSS2_oss_fon().
void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// --- Section 5: Per-config FON derivatives (m-FON (OSS-style)) ---

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_OSS1_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_d = m_geminals_[1].fon_q;
    const double fon_prod_bd = m0_b * m0_d;

    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_bd = m0_d - m0_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[6] = 1.0;
    dC_dfon[7] = -0.5;

    dC_dfon[9]  = -0.5 * df_dn_bd;
    dC_dfon[10] = 0.5 * df_dn_bd;
    dC_dfon[12] = 0.5 * df_dn_bd;
    dC_dfon[13] = -0.5 * df_dn_bd;
    d2C_dfon2[9]  = -0.5 * d2f_dn2_bd;
    d2C_dfon2[10] = 0.5 * d2f_dn2_bd;
    d2C_dfon2[12] = 0.5 * d2f_dn2_bd;
    d2C_dfon2[13] = -0.5 * d2f_dn2_bd;

    dC_dfon[14] = 0.5;
    dC_dfon[15] = -1.0;
}

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_OSS2_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_c = m_geminals_[0].fon_q;
    const double fon_prod_ac = m0_a * m0_c;

    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);

    const double dx_dn_ac = m0_c - m0_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac + df_interp_ac * d2x_dn2_ac;

    dC_dfon[4] = 1.0;
    dC_dfon[5] = -0.5;

    dC_dfon[8]  = 0.5 * df_dn_ac;
    dC_dfon[9]  = -0.5 * df_dn_ac;
    dC_dfon[11] = 0.5 * df_dn_ac;
    dC_dfon[13] = -0.5 * df_dn_ac;
    d2C_dfon2[8]  = 0.5 * d2f_dn2_ac;
    d2C_dfon2[9]  = -0.5 * d2f_dn2_ac;
    d2C_dfon2[11] = 0.5 * d2f_dn2_ac;
    d2C_dfon2[13] = -0.5 * d2f_dn2_ac;

    dC_dfon[16] = -1.0;
    dC_dfon[17] = 0.5;
}

// --- Section 5: Per-config FON derivatives (n-FON (PPS-style)) ---

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_PPS1_pps_fon_ac(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;
    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bd = n0_b * n0_d;

    const double f_interp_ac = f_interp(fon_prod_ac);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_ac = n0_c - n0_a;
    const double d2x_dn2_ac = -2.0;
    const double df_dn_ac = df_interp_ac * dx_dn_ac;
    const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac + df_interp_ac * d2x_dn2_ac;

    dC_dfon[0] = 0.25 * n0_b;
    dC_dfon[1] = 0.25 * n0_d;
    dC_dfon[2] = -0.25 * n0_b;
    dC_dfon[3] = -0.25 * n0_d;

    dC_dfon[4] = -0.5 * f_interp_bd;
    dC_dfon[5] = 0.5 * f_interp_bd;

    dC_dfon[6] = -0.5 * df_dn_ac * n0_b;
    dC_dfon[7] = 0.5 * df_dn_ac * n0_b;
    d2C_dfon2[6] = -0.5 * d2f_dn2_ac * n0_b;
    d2C_dfon2[7] = 0.5 * d2f_dn2_ac * n0_b;

    dC_dfon[14] = 0.5 * df_dn_ac * n0_d;
    dC_dfon[15] = -0.5 * df_dn_ac * n0_d;
    d2C_dfon2[14] = 0.5 * d2f_dn2_ac * n0_d;
    d2C_dfon2[15] = -0.5 * d2f_dn2_ac * n0_d;

    dC_dfon[16] = 0.5 * f_interp_bd;
    dC_dfon[17] = -0.5 * f_interp_bd;
}

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_PPS1_pps_fon_bd(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;
    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bd = n0_b * n0_d;

    const double f_interp_ac = f_interp(fon_prod_ac);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);
    const double df_interp_bd = df_interp(fon_prod_bd);
    const double d2f_interp_bd = d2f_interp(fon_prod_bd);

    const double dx_dn_bd = n0_d - n0_b;
    const double d2x_dn2_bd = -2.0;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;
    const double d2f_dn2_bd = d2f_interp_bd * dx_dn_bd * dx_dn_bd + df_interp_bd * d2x_dn2_bd;

    dC_dfon[0] = 0.25 * n0_a;
    dC_dfon[1] = -0.25 * n0_a;
    dC_dfon[2] = 0.25 * n0_c;
    dC_dfon[3] = -0.25 * n0_c;

    dC_dfon[4] = -0.5 * df_dn_bd * n0_a;
    dC_dfon[5] = 0.5 * df_dn_bd * n0_a;
    d2C_dfon2[4] = -0.5 * d2f_dn2_bd * n0_a;
    d2C_dfon2[5] = 0.5 * d2f_dn2_bd * n0_a;

    dC_dfon[6] = -0.5 * f_interp_ac;
    dC_dfon[7] = 0.5 * f_interp_ac;

    dC_dfon[14] = -0.5 * f_interp_ac;
    dC_dfon[15] = 0.5 * f_interp_ac;

    dC_dfon[16] = -0.5 * df_dn_bd * n0_c;
    dC_dfon[17] = 0.5 * df_dn_bd * n0_c;
    d2C_dfon2[16] = -0.5 * d2f_dn2_bd * n0_c;
    d2C_dfon2[17] = 0.5 * d2f_dn2_bd * n0_c;
}

// --- Section 5b: Per-config FON mixed derivatives (n-FON) ---

void REKS44_Scheme1_Spin0_3SA::compute_weight_derivs_PPS1_pps_fon_mixed_ac_bd(
    std::vector<double>& d2C_mixed) const {
    // PPS1 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;
    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bd = n0_b * n0_d;

    const double f_interp_ac = f_interp(fon_prod_ac);
    const double f_interp_bd = f_interp(fon_prod_bd);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double df_interp_bd = df_interp(fon_prod_bd);

    const double dx_dn_ac = n0_c - n0_a;
    const double df_dn_ac = df_interp_ac * dx_dn_ac;

    const double dx_dn_bd = n0_d - n0_b;
    const double df_dn_bd = df_interp_bd * dx_dn_bd;

    d2C_mixed[0] = 0.25;
    d2C_mixed[1] = -0.25;
    d2C_mixed[2] = -0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[4] = -0.5 * df_dn_bd;
    d2C_mixed[5] = 0.5 * df_dn_bd;
    d2C_mixed[6] = -0.5 * df_dn_ac;
    d2C_mixed[7] = 0.5 * df_dn_ac;
    d2C_mixed[14] = -0.5 * df_dn_ac;
    d2C_mixed[15] = 0.5 * df_dn_ac;
    d2C_mixed[16] = 0.5 * df_dn_bd;
    d2C_mixed[17] = -0.5 * df_dn_bd;
}

// --- Per-geminal m-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::MWeightContribution>
REKS44_Scheme1_Spin0_3SA::compute_m_weight_derivs(int g) const {
    std::vector<MWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                MWeightContribution c;
                c.config_K = 1;
                compute_weight_derivs_OSS1_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            throw PSIEXCEPTION("REKS44_Scheme1_Spin0_3SA::compute_m_weight_derivs: invalid m-geminal index");
    }
}

void REKS44_Scheme1_Spin0_3SA::compute_m_geminal_energy_derivs(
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
REKS44_Scheme1_Spin0_3SA::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_ac(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 1: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            throw PSIEXCEPTION("REKS44_Scheme1_Spin0_3SA::compute_n_weight_derivs: invalid n-geminal index");
    }
}

std::vector<REKSActiveSpace::NMixedContribution>
REKS44_Scheme1_Spin0_3SA::compute_n_mixed_weight_derivs(int g_i, int g_j) const {
    const int a = std::min(g_i, g_j);
    const int b = std::max(g_i, g_j);
    if (a == b) return {};
    std::vector<NMixedContribution> contribs;
    if (a == 0 && b == 1) {
        {
            NMixedContribution c;
            c.config_K = 0;
            compute_weight_derivs_PPS1_pps_fon_mixed_ac_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else {
        throw PSIEXCEPTION("REKS44_Scheme1_Spin0_3SA::compute_n_mixed_weight_derivs: invalid n-geminal pair");
    }
    return contribs;
}

void REKS44_Scheme1_Spin0_3SA::compute_n_geminal_energy_derivs(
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

void REKS44_Scheme1_Spin0_3SA::fill_SI_hamiltonian(
    std::vector<double>& /*H*/, int /*n*/,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& /*lagrangians*/,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& /*active_eri*/) const {
    throw PSIEXCEPTION("REKS44_Scheme1_Spin0_3SA: SA module has no SI Hamiltonian");
}

void REKS44_Scheme1_Spin0_3SA::print_si_results(
    const std::vector<double>& /*E_micro*/,
    const SIResult& /*si_result*/) const {
    throw PSIEXCEPTION("REKS44_Scheme1_Spin0_3SA: SA module has no SI results");
}

}  // namespace reks
}  // namespace psi
