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
 * @file reks44_scheme1_spin0_18si_postscf.cc
 * @brief REKS(4,4) post-SCF: inter-pair FON optimization, Delta integrals, SI Hamiltonian, SI output
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS44_Scheme1_Spin0_18SI::REKS44_Scheme1_Spin0_18SI(double w_pps, bool include_hs)
    : REKSGeneratedSpace(/*n_elec=*/4, /*n_orb=*/4,
                         /*n_micro=*/37, /*n_si=*/18, /*n_sa_micro=*/18,
                         /*n_sa_cfg=*/3, /*n_cfg=*/18, w_pps, /*scheme=*/0, include_hs) {
    n_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{1, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    m_geminals_ = {
        Geminal{/*scheme=*/0, /*orbitals=*/{0, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/0, /*orbitals=*/{1, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{0, 3}, /*fon_p=*/1.0, /*fon_q=*/1.0},
        Geminal{/*scheme=*/1, /*orbitals=*/{1, 2}, /*fon_p=*/1.0, /*fon_q=*/1.0}
    };
    units_ = {{2, {0, 2}, 0, 1}, {2, {1, 3}, 1, 1}};
    lagrangian_pairs_ = {{0, 2}, {1, 3}, {0, 3}, {1, 2}, {0, 1}, {2, 3}};
    init_microstates();
    finalize_hs();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS44_Scheme1_Spin0_18SI::init_microstates() {
    microstates_.resize(n_microstates());

    // ========================================================================
    // SA microstates (L=0-17)
    // ========================================================================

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

    // ========================================================================
    // SI microstates (si_base_ + 0..18)
    // ========================================================================

    microstates_[si_base_] = Microstate({1, 0, 1, 0}, {1, 0, 1, 0}, "|a,a_,c,c_|");
    microstates_[si_base_ + 1] = Microstate({0, 1, 0, 1}, {0, 1, 0, 1}, "|b,b_,d,d_|");
    microstates_[si_base_ + 2] = Microstate({1, 1, 0, 0}, {1, 0, 1, 0}, "|a,a_,b,c_|");
    microstates_[si_base_ + 3] = Microstate({1, 1, 1, 0}, {1, 0, 0, 0}, "|a,a_,b,c|");
    microstates_[si_base_ + 4] = Microstate({1, 0, 1, 0}, {1, 0, 0, 1}, "|a,a_,c,d_|");
    microstates_[si_base_ + 5] = Microstate({1, 0, 1, 1}, {1, 0, 0, 0}, "|a,a_,c,d|");
    microstates_[si_base_ + 6] = Microstate({1, 1, 0, 0}, {0, 1, 0, 1}, "|a,b,b_,d_|");
    microstates_[si_base_ + 7] = Microstate({1, 1, 0, 1}, {0, 1, 0, 0}, "|a,b,b_,d|");
    microstates_[si_base_ + 8] = Microstate({1, 1, 1, 0}, {0, 0, 1, 0}, "|a,b,c,c_|");
    microstates_[si_base_ + 9] = Microstate({1, 1, 0, 1}, {0, 0, 0, 1}, "|a,b,d,d_|");
    microstates_[si_base_ + 10] = Microstate({1, 0, 1, 0}, {0, 1, 1, 0}, "|a,b_,c,c_|");
    microstates_[si_base_ + 11] = Microstate({1, 0, 1, 0}, {0, 1, 0, 1}, "|a,b_,c,d_|");
    microstates_[si_base_ + 12] = Microstate({1, 0, 0, 1}, {0, 1, 0, 1}, "|a,b_,d,d_|");
    microstates_[si_base_ + 13] = Microstate({1, 0, 1, 0}, {0, 0, 1, 1}, "|a,c,c_,d_|");
    microstates_[si_base_ + 14] = Microstate({1, 0, 1, 1}, {0, 0, 1, 0}, "|a,c,c_,d|");
    microstates_[si_base_ + 15] = Microstate({0, 1, 1, 0}, {0, 1, 0, 1}, "|b,b_,c,d_|");
    microstates_[si_base_ + 16] = Microstate({0, 1, 1, 1}, {0, 1, 0, 0}, "|b,b_,c,d|");
    microstates_[si_base_ + 17] = Microstate({0, 1, 1, 1}, {0, 0, 0, 1}, "|b,c,d,d_|");
    microstates_[si_base_ + 18] = Microstate({0, 1, 0, 1}, {0, 0, 1, 1}, "|b,c_,d,d_|");
}

// --- Section 3: Configuration Weights ---

void REKS44_Scheme1_Spin0_18SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_PPS2(C_L); break;
        case 4: compute_weights_OSS3(C_L); break;
        case 5: compute_weights_OSS4(C_L); break;
        case 6: compute_weights_DES1(C_L); break;
        case 7: compute_weights_DES2(C_L); break;
        case 8: compute_weights_DES3(C_L); break;
        case 9: compute_weights_DES4(C_L); break;
        case 10: compute_weights_OSS_DES1(C_L); break;
        case 11: compute_weights_OSS_DES2(C_L); break;
        case 12: compute_weights_OSS_DES3(C_L); break;
        case 13: compute_weights_OSS_DES4(C_L); break;
        case 14: compute_weights_DDES1(C_L); break;
        case 15: compute_weights_DDES2(C_L); break;
        case 16: compute_weights_DOSS_SPS1_0(C_L); break;
        case 17: compute_weights_DOSS_SPS1_1(C_L); break;
        case 18: compute_weights_HS(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_PPS1(std::vector<double>& C_L) const {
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

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS1(std::vector<double>& C_L) const {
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

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS2(std::vector<double>& C_L) const {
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

void REKS44_Scheme1_Spin0_18SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        case 18: compute_weight_derivs_HS(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS1(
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
void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// OSS2: n-layer derivative is zero; m-layer derivative in OSS2_oss_fon().
void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

// --- Section 5: Per-config FON derivatives (m-FON) ---

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS1_oss_fon(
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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS2_oss_fon(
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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[3].fon_p;
    const double m1_c = m_geminals_[3].fon_q;
    const double fon_prod_bc = m1_b * m1_c;

    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = m1_c - m1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[8]  = 0.5 * df_dn_bc;
    dC_dfon[9]  = -0.5 * df_dn_bc;
    dC_dfon[12] = 0.5 * df_dn_bc;
    d2C_dfon2[8]  = 0.5 * d2f_dn2_bc;
    d2C_dfon2[9]  = -0.5 * d2f_dn2_bc;
    d2C_dfon2[12] = 0.5 * d2f_dn2_bc;

    dC_dfon[si_base_ + 6] = 1.0;
    dC_dfon[si_base_ + 7] = -0.5;

    dC_dfon[si_base_ + 11] = -0.5 * df_dn_bc;
    d2C_dfon2[si_base_ + 11] = -0.5 * d2f_dn2_bc;

    dC_dfon[si_base_ + 13] = -1.0;
    dC_dfon[si_base_ + 14] = 0.5;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[2].fon_p;
    const double m1_d = m_geminals_[2].fon_q;
    const double fon_prod_ad = m1_a * m1_d;

    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);

    const double dx_dn_ad = m1_d - m1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[9]  = -0.5 * df_dn_ad;
    dC_dfon[10] = 0.5 * df_dn_ad;
    dC_dfon[11] = 0.5 * df_dn_ad;
    d2C_dfon2[9]  = -0.5 * d2f_dn2_ad;
    d2C_dfon2[10] = 0.5 * d2f_dn2_ad;
    d2C_dfon2[11] = 0.5 * d2f_dn2_ad;

    dC_dfon[si_base_ + 2] = 1.0;
    dC_dfon[si_base_ + 3] = -0.5;

    dC_dfon[si_base_ + 11] = -0.5 * df_dn_ad;
    d2C_dfon2[si_base_ + 11] = -0.5 * d2f_dn2_ad;

    dC_dfon[si_base_ + 17] = 0.5;
    dC_dfon[si_base_ + 18] = -1.0;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS_DES1_oss_fon(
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

    dC_dfon[4] = -1.0;
    dC_dfon[5] = 0.5;

    dC_dfon[8]  = -0.5 * df_dn_ac;
    dC_dfon[9]  = 0.5 * df_dn_ac;
    dC_dfon[11] = -0.5 * df_dn_ac;
    dC_dfon[13] = 0.5 * df_dn_ac;
    d2C_dfon2[8]  = -0.5 * d2f_dn2_ac;
    d2C_dfon2[9]  = 0.5 * d2f_dn2_ac;
    d2C_dfon2[11] = -0.5 * d2f_dn2_ac;
    d2C_dfon2[13] = 0.5 * d2f_dn2_ac;

    dC_dfon[16] = 1.0;
    dC_dfon[17] = -0.5;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS_DES2_oss_fon(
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

    dC_dfon[6] = -1.0;
    dC_dfon[7] = 0.5;

    dC_dfon[9]  = 0.5 * df_dn_bd;
    dC_dfon[10] = -0.5 * df_dn_bd;
    dC_dfon[12] = -0.5 * df_dn_bd;
    dC_dfon[13] = 0.5 * df_dn_bd;
    d2C_dfon2[9]  = 0.5 * d2f_dn2_bd;
    d2C_dfon2[10] = -0.5 * d2f_dn2_bd;
    d2C_dfon2[12] = -0.5 * d2f_dn2_bd;
    d2C_dfon2[13] = 0.5 * d2f_dn2_bd;

    dC_dfon[14] = -0.5;
    dC_dfon[15] = 1.0;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS_DES3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[2].fon_p;
    const double m1_d = m_geminals_[2].fon_q;
    const double fon_prod_ad = m1_a * m1_d;

    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);

    const double dx_dn_ad = m1_d - m1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[9]  = 0.5 * df_dn_ad;
    dC_dfon[10] = -0.5 * df_dn_ad;
    dC_dfon[11] = -0.5 * df_dn_ad;
    d2C_dfon2[9]  = 0.5 * d2f_dn2_ad;
    d2C_dfon2[10] = -0.5 * d2f_dn2_ad;
    d2C_dfon2[11] = -0.5 * d2f_dn2_ad;

    dC_dfon[si_base_ + 2] = -1.0;
    dC_dfon[si_base_ + 3] = 0.5;

    dC_dfon[si_base_ + 11] = 0.5 * df_dn_ad;
    d2C_dfon2[si_base_ + 11] = 0.5 * d2f_dn2_ad;

    dC_dfon[si_base_ + 17] = -0.5;
    dC_dfon[si_base_ + 18] = 1.0;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_OSS_DES4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[3].fon_p;
    const double m1_c = m_geminals_[3].fon_q;
    const double fon_prod_bc = m1_b * m1_c;

    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = m1_c - m1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[8]  = -0.5 * df_dn_bc;
    dC_dfon[9]  = 0.5 * df_dn_bc;
    dC_dfon[12] = -0.5 * df_dn_bc;
    d2C_dfon2[8]  = -0.5 * d2f_dn2_bc;
    d2C_dfon2[9]  = 0.5 * d2f_dn2_bc;
    d2C_dfon2[12] = -0.5 * d2f_dn2_bc;

    dC_dfon[si_base_ + 6] = -1.0;
    dC_dfon[si_base_ + 7] = 0.5;

    dC_dfon[si_base_ + 11] = 0.5 * df_dn_bc;
    d2C_dfon2[si_base_ + 11] = 0.5 * d2f_dn2_bc;

    dC_dfon[si_base_ + 13] = 1.0;
    dC_dfon[si_base_ + 14] = -0.5;
}

// --- Section 5: Per-config FON derivatives (n-FON) ---

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS1_pps_fon_ac(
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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS1_pps_fon_bd(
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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS2_pps_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[0]  = 0.25 * n1_b;
    dC_dfon[3]  = -0.25 * n1_c;
    dC_dfon[si_base_] = 0.25 * n1_c;
    dC_dfon[si_base_ + 1] = -0.25 * n1_b;

    dC_dfon[si_base_ + 2] = -0.5 * f_interp_bc;
    dC_dfon[si_base_ + 3] = 0.5 * f_interp_bc;

    dC_dfon[si_base_ + 6] = -0.5 * df_dn_ad * n1_b;
    dC_dfon[si_base_ + 7] = 0.5 * df_dn_ad * n1_b;
    d2C_dfon2[si_base_ + 6] = -0.5 * d2f_dn2_ad * n1_b;
    d2C_dfon2[si_base_ + 7] = 0.5 * d2f_dn2_ad * n1_b;

    dC_dfon[si_base_ + 13] = -0.5 * df_dn_ad * n1_c;
    dC_dfon[si_base_ + 14] = 0.5 * df_dn_ad * n1_c;
    d2C_dfon2[si_base_ + 13] = -0.5 * d2f_dn2_ad * n1_c;
    d2C_dfon2[si_base_ + 14] = 0.5 * d2f_dn2_ad * n1_c;

    dC_dfon[si_base_ + 17] = -0.5 * f_interp_bc;
    dC_dfon[si_base_ + 18] = 0.5 * f_interp_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS2_pps_fon_bc(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = n1_c - n1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[0]  = 0.25 * n1_a;
    dC_dfon[3]  = -0.25 * n1_d;
    dC_dfon[si_base_] = -0.25 * n1_a;
    dC_dfon[si_base_ + 1] = 0.25 * n1_d;

    dC_dfon[si_base_ + 2] = -0.5 * df_dn_bc * n1_a;
    dC_dfon[si_base_ + 3] = 0.5 * df_dn_bc * n1_a;
    d2C_dfon2[si_base_ + 2] = -0.5 * d2f_dn2_bc * n1_a;
    d2C_dfon2[si_base_ + 3] = 0.5 * d2f_dn2_bc * n1_a;

    dC_dfon[si_base_ + 6] = -0.5 * f_interp_ad;
    dC_dfon[si_base_ + 7] = 0.5 * f_interp_ad;

    dC_dfon[si_base_ + 13] = 0.5 * f_interp_ad;
    dC_dfon[si_base_ + 14] = -0.5 * f_interp_ad;

    dC_dfon[si_base_ + 17] = 0.5 * df_dn_bc * n1_d;
    dC_dfon[si_base_ + 18] = -0.5 * df_dn_bc * n1_d;
    d2C_dfon2[si_base_ + 17] = 0.5 * d2f_dn2_bc * n1_d;
    d2C_dfon2[si_base_ + 18] = -0.5 * d2f_dn2_bc * n1_d;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES1_pps_fon_ac(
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

    dC_dfon[0] = -0.25 * n0_b;
    dC_dfon[1] = -0.25 * n0_d;
    dC_dfon[2] = 0.25 * n0_b;
    dC_dfon[3] = 0.25 * n0_d;

    dC_dfon[4] = 0.5 * f_interp_bd;
    dC_dfon[5] = -0.5 * f_interp_bd;

    dC_dfon[6] = 0.5 * df_dn_ac * n0_b;
    dC_dfon[7] = -0.5 * df_dn_ac * n0_b;
    d2C_dfon2[6] = 0.5 * d2f_dn2_ac * n0_b;
    d2C_dfon2[7] = -0.5 * d2f_dn2_ac * n0_b;

    dC_dfon[14] = -0.5 * df_dn_ac * n0_d;
    dC_dfon[15] = 0.5 * df_dn_ac * n0_d;
    d2C_dfon2[14] = -0.5 * d2f_dn2_ac * n0_d;
    d2C_dfon2[15] = 0.5 * d2f_dn2_ac * n0_d;

    dC_dfon[16] = -0.5 * f_interp_bd;
    dC_dfon[17] = 0.5 * f_interp_bd;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES1_pps_fon_bd(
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

    dC_dfon[0] = 0.25 * n0_c;
    dC_dfon[1] = -0.25 * n0_c;
    dC_dfon[2] = 0.25 * n0_a;
    dC_dfon[3] = -0.25 * n0_a;

    dC_dfon[4] = -0.5 * df_dn_bd * n0_c;
    dC_dfon[5] = 0.5 * df_dn_bd * n0_c;
    d2C_dfon2[4] = -0.5 * d2f_dn2_bd * n0_c;
    d2C_dfon2[5] = 0.5 * d2f_dn2_bd * n0_c;

    dC_dfon[6] = 0.5 * f_interp_ac;
    dC_dfon[7] = -0.5 * f_interp_ac;

    dC_dfon[14] = 0.5 * f_interp_ac;
    dC_dfon[15] = -0.5 * f_interp_ac;

    dC_dfon[16] = -0.5 * df_dn_bd * n0_a;
    dC_dfon[17] = 0.5 * df_dn_bd * n0_a;
    d2C_dfon2[16] = -0.5 * d2f_dn2_bd * n0_a;
    d2C_dfon2[17] = 0.5 * d2f_dn2_bd * n0_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES2_pps_fon_ac(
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

    dC_dfon[0] = 0.25 * n0_d;
    dC_dfon[1] = 0.25 * n0_b;
    dC_dfon[2] = -0.25 * n0_d;
    dC_dfon[3] = -0.25 * n0_b;

    dC_dfon[4] = 0.5 * f_interp_bd;
    dC_dfon[5] = -0.5 * f_interp_bd;

    dC_dfon[6] = -0.5 * df_dn_ac * n0_d;
    dC_dfon[7] = 0.5 * df_dn_ac * n0_d;
    d2C_dfon2[6] = -0.5 * d2f_dn2_ac * n0_d;
    d2C_dfon2[7] = 0.5 * d2f_dn2_ac * n0_d;

    dC_dfon[14] = 0.5 * df_dn_ac * n0_b;
    dC_dfon[15] = -0.5 * df_dn_ac * n0_b;
    d2C_dfon2[14] = 0.5 * d2f_dn2_ac * n0_b;
    d2C_dfon2[15] = -0.5 * d2f_dn2_ac * n0_b;

    dC_dfon[16] = -0.5 * f_interp_bd;
    dC_dfon[17] = 0.5 * f_interp_bd;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES2_pps_fon_bd(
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

    dC_dfon[0] = -0.25 * n0_a;
    dC_dfon[1] = 0.25 * n0_a;
    dC_dfon[2] = -0.25 * n0_c;
    dC_dfon[3] = 0.25 * n0_c;

    dC_dfon[4] = 0.5 * df_dn_bd * n0_a;
    dC_dfon[5] = -0.5 * df_dn_bd * n0_a;
    d2C_dfon2[4] = 0.5 * d2f_dn2_bd * n0_a;
    d2C_dfon2[5] = -0.5 * d2f_dn2_bd * n0_a;

    dC_dfon[6] = 0.5 * f_interp_ac;
    dC_dfon[7] = -0.5 * f_interp_ac;

    dC_dfon[14] = 0.5 * f_interp_ac;
    dC_dfon[15] = -0.5 * f_interp_ac;

    dC_dfon[16] = 0.5 * df_dn_bd * n0_c;
    dC_dfon[17] = -0.5 * df_dn_bd * n0_c;
    d2C_dfon2[16] = 0.5 * d2f_dn2_bd * n0_c;
    d2C_dfon2[17] = -0.5 * d2f_dn2_bd * n0_c;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES3_pps_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[0]  = -0.25 * n1_b;
    dC_dfon[3]  = 0.25 * n1_c;
    dC_dfon[si_base_] = -0.25 * n1_c;
    dC_dfon[si_base_ + 1] = 0.25 * n1_b;

    dC_dfon[si_base_ + 2] = 0.5 * f_interp_bc;
    dC_dfon[si_base_ + 3] = -0.5 * f_interp_bc;

    dC_dfon[si_base_ + 6] = 0.5 * df_dn_ad * n1_b;
    dC_dfon[si_base_ + 7] = -0.5 * df_dn_ad * n1_b;
    d2C_dfon2[si_base_ + 6] = 0.5 * d2f_dn2_ad * n1_b;
    d2C_dfon2[si_base_ + 7] = -0.5 * d2f_dn2_ad * n1_b;

    dC_dfon[si_base_ + 13] = 0.5 * df_dn_ad * n1_c;
    dC_dfon[si_base_ + 14] = -0.5 * df_dn_ad * n1_c;
    d2C_dfon2[si_base_ + 13] = 0.5 * d2f_dn2_ad * n1_c;
    d2C_dfon2[si_base_ + 14] = -0.5 * d2f_dn2_ad * n1_c;

    dC_dfon[si_base_ + 17] = 0.5 * f_interp_bc;
    dC_dfon[si_base_ + 18] = -0.5 * f_interp_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES3_pps_fon_bc(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = n1_c - n1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[0]  = 0.25 * n1_d;
    dC_dfon[3]  = -0.25 * n1_a;
    dC_dfon[si_base_] = -0.25 * n1_d;
    dC_dfon[si_base_ + 1] = 0.25 * n1_a;

    dC_dfon[si_base_ + 2] = -0.5 * df_dn_bc * n1_d;
    dC_dfon[si_base_ + 3] = 0.5 * df_dn_bc * n1_d;
    d2C_dfon2[si_base_ + 2] = -0.5 * d2f_dn2_bc * n1_d;
    d2C_dfon2[si_base_ + 3] = 0.5 * d2f_dn2_bc * n1_d;

    dC_dfon[si_base_ + 6] = 0.5 * f_interp_ad;
    dC_dfon[si_base_ + 7] = -0.5 * f_interp_ad;

    dC_dfon[si_base_ + 13] = -0.5 * f_interp_ad;
    dC_dfon[si_base_ + 14] = 0.5 * f_interp_ad;

    dC_dfon[si_base_ + 17] = 0.5 * df_dn_bc * n1_a;
    dC_dfon[si_base_ + 18] = -0.5 * df_dn_bc * n1_a;
    d2C_dfon2[si_base_ + 17] = 0.5 * d2f_dn2_bc * n1_a;
    d2C_dfon2[si_base_ + 18] = -0.5 * d2f_dn2_bc * n1_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES4_pps_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[0]  = 0.25 * n1_c;
    dC_dfon[3]  = -0.25 * n1_b;
    dC_dfon[si_base_] = 0.25 * n1_b;
    dC_dfon[si_base_ + 1] = -0.25 * n1_c;

    dC_dfon[si_base_ + 2] = 0.5 * f_interp_bc;
    dC_dfon[si_base_ + 3] = -0.5 * f_interp_bc;

    dC_dfon[si_base_ + 6] = -0.5 * df_dn_ad * n1_c;
    dC_dfon[si_base_ + 7] = 0.5 * df_dn_ad * n1_c;
    d2C_dfon2[si_base_ + 6] = -0.5 * d2f_dn2_ad * n1_c;
    d2C_dfon2[si_base_ + 7] = 0.5 * d2f_dn2_ad * n1_c;

    dC_dfon[si_base_ + 13] = -0.5 * df_dn_ad * n1_b;
    dC_dfon[si_base_ + 14] = 0.5 * df_dn_ad * n1_b;
    d2C_dfon2[si_base_ + 13] = -0.5 * d2f_dn2_ad * n1_b;
    d2C_dfon2[si_base_ + 14] = 0.5 * d2f_dn2_ad * n1_b;

    dC_dfon[si_base_ + 17] = 0.5 * f_interp_bc;
    dC_dfon[si_base_ + 18] = -0.5 * f_interp_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES4_pps_fon_bc(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = n1_c - n1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[0]  = -0.25 * n1_a;
    dC_dfon[3]  = 0.25 * n1_d;
    dC_dfon[si_base_] = 0.25 * n1_a;
    dC_dfon[si_base_ + 1] = -0.25 * n1_d;

    dC_dfon[si_base_ + 2] = 0.5 * df_dn_bc * n1_a;
    dC_dfon[si_base_ + 3] = -0.5 * df_dn_bc * n1_a;
    d2C_dfon2[si_base_ + 2] = 0.5 * d2f_dn2_bc * n1_a;
    d2C_dfon2[si_base_ + 3] = -0.5 * d2f_dn2_bc * n1_a;

    dC_dfon[si_base_ + 6] = 0.5 * f_interp_ad;
    dC_dfon[si_base_ + 7] = -0.5 * f_interp_ad;

    dC_dfon[si_base_ + 13] = -0.5 * f_interp_ad;
    dC_dfon[si_base_ + 14] = 0.5 * f_interp_ad;

    dC_dfon[si_base_ + 17] = -0.5 * df_dn_bc * n1_d;
    dC_dfon[si_base_ + 18] = 0.5 * df_dn_bc * n1_d;
    d2C_dfon2[si_base_ + 17] = -0.5 * d2f_dn2_bc * n1_d;
    d2C_dfon2[si_base_ + 18] = 0.5 * d2f_dn2_bc * n1_d;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES1_pps_fon_ac(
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

    dC_dfon[0] = -0.25 * n0_d;
    dC_dfon[1] = -0.25 * n0_b;
    dC_dfon[2] = 0.25 * n0_d;
    dC_dfon[3] = 0.25 * n0_b;

    dC_dfon[4] = -0.5 * f_interp_bd;
    dC_dfon[5] = 0.5 * f_interp_bd;

    dC_dfon[6] = 0.5 * df_dn_ac * n0_d;
    dC_dfon[7] = -0.5 * df_dn_ac * n0_d;
    d2C_dfon2[6] = 0.5 * d2f_dn2_ac * n0_d;
    d2C_dfon2[7] = -0.5 * d2f_dn2_ac * n0_d;

    dC_dfon[14] = -0.5 * df_dn_ac * n0_b;
    dC_dfon[15] = 0.5 * df_dn_ac * n0_b;
    d2C_dfon2[14] = -0.5 * d2f_dn2_ac * n0_b;
    d2C_dfon2[15] = 0.5 * d2f_dn2_ac * n0_b;

    dC_dfon[16] = 0.5 * f_interp_bd;
    dC_dfon[17] = -0.5 * f_interp_bd;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES1_pps_fon_bd(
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

    dC_dfon[0] = -0.25 * n0_c;
    dC_dfon[1] = 0.25 * n0_c;
    dC_dfon[2] = -0.25 * n0_a;
    dC_dfon[3] = 0.25 * n0_a;

    dC_dfon[4] = 0.5 * df_dn_bd * n0_c;
    dC_dfon[5] = -0.5 * df_dn_bd * n0_c;
    d2C_dfon2[4] = 0.5 * d2f_dn2_bd * n0_c;
    d2C_dfon2[5] = -0.5 * d2f_dn2_bd * n0_c;

    dC_dfon[6] = -0.5 * f_interp_ac;
    dC_dfon[7] = 0.5 * f_interp_ac;

    dC_dfon[14] = -0.5 * f_interp_ac;
    dC_dfon[15] = 0.5 * f_interp_ac;

    dC_dfon[16] = 0.5 * df_dn_bd * n0_a;
    dC_dfon[17] = -0.5 * df_dn_bd * n0_a;
    d2C_dfon2[16] = 0.5 * d2f_dn2_bd * n0_a;
    d2C_dfon2[17] = -0.5 * d2f_dn2_bd * n0_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES2_pps_fon_ad(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[0]  = -0.25 * n1_c;
    dC_dfon[3]  = 0.25 * n1_b;
    dC_dfon[si_base_] = -0.25 * n1_b;
    dC_dfon[si_base_ + 1] = 0.25 * n1_c;

    dC_dfon[si_base_ + 2] = -0.5 * f_interp_bc;
    dC_dfon[si_base_ + 3] = 0.5 * f_interp_bc;

    dC_dfon[si_base_ + 6] = 0.5 * df_dn_ad * n1_c;
    dC_dfon[si_base_ + 7] = -0.5 * df_dn_ad * n1_c;
    d2C_dfon2[si_base_ + 6] = 0.5 * d2f_dn2_ad * n1_c;
    d2C_dfon2[si_base_ + 7] = -0.5 * d2f_dn2_ad * n1_c;

    dC_dfon[si_base_ + 13] = 0.5 * df_dn_ad * n1_b;
    dC_dfon[si_base_ + 14] = -0.5 * df_dn_ad * n1_b;
    d2C_dfon2[si_base_ + 13] = 0.5 * d2f_dn2_ad * n1_b;
    d2C_dfon2[si_base_ + 14] = -0.5 * d2f_dn2_ad * n1_b;

    dC_dfon[si_base_ + 17] = -0.5 * f_interp_bc;
    dC_dfon[si_base_ + 18] = 0.5 * f_interp_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES2_pps_fon_bc(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = n1_c - n1_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[0]  = -0.25 * n1_d;
    dC_dfon[3]  = 0.25 * n1_a;
    dC_dfon[si_base_] = 0.25 * n1_d;
    dC_dfon[si_base_ + 1] = -0.25 * n1_a;

    dC_dfon[si_base_ + 2] = 0.5 * df_dn_bc * n1_d;
    dC_dfon[si_base_ + 3] = -0.5 * df_dn_bc * n1_d;
    d2C_dfon2[si_base_ + 2] = 0.5 * d2f_dn2_bc * n1_d;
    d2C_dfon2[si_base_ + 3] = -0.5 * d2f_dn2_bc * n1_d;

    dC_dfon[si_base_ + 6] = -0.5 * f_interp_ad;
    dC_dfon[si_base_ + 7] = 0.5 * f_interp_ad;

    dC_dfon[si_base_ + 13] = 0.5 * f_interp_ad;
    dC_dfon[si_base_ + 14] = -0.5 * f_interp_ad;

    dC_dfon[si_base_ + 17] = -0.5 * df_dn_bc * n1_a;
    dC_dfon[si_base_ + 18] = 0.5 * df_dn_bc * n1_a;
    d2C_dfon2[si_base_ + 17] = -0.5 * d2f_dn2_bc * n1_a;
    d2C_dfon2[si_base_ + 18] = 0.5 * d2f_dn2_bc * n1_a;
}

// --- Section 5b: Per-config FON mixed derivatives (n-FON) ---

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS1_pps_fon_mixed_ac_bd(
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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_PPS2_pps_fon_mixed_ad_bc(
    std::vector<double>& d2C_mixed) const {
    // PPS2 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_bc = n1_c - n1_b;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = 0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[si_base_] = -0.25;
    d2C_mixed[si_base_ + 1] = -0.25;
    d2C_mixed[si_base_ + 2] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 3] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 6] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 7] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 13] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 14] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 17] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 18] = 0.5 * df_dn_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES1_pps_fon_mixed_ac_bd(
    std::vector<double>& d2C_mixed) const {
    // DES1 mixed derivative: d2C/(dn'_a * dn'_b)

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

    d2C_mixed[0] = -0.25;
    d2C_mixed[1] = 0.25;
    d2C_mixed[2] = 0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[4] = 0.5 * df_dn_bd;
    d2C_mixed[5] = -0.5 * df_dn_bd;
    d2C_mixed[6] = 0.5 * df_dn_ac;
    d2C_mixed[7] = -0.5 * df_dn_ac;
    d2C_mixed[14] = 0.5 * df_dn_ac;
    d2C_mixed[15] = -0.5 * df_dn_ac;
    d2C_mixed[16] = -0.5 * df_dn_bd;
    d2C_mixed[17] = 0.5 * df_dn_bd;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES2_pps_fon_mixed_ac_bd(
    std::vector<double>& d2C_mixed) const {
    // DES2 mixed derivative: d2C/(dn'_a * dn'_b)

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

    d2C_mixed[0] = -0.25;
    d2C_mixed[1] = 0.25;
    d2C_mixed[2] = 0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[4] = 0.5 * df_dn_bd;
    d2C_mixed[5] = -0.5 * df_dn_bd;
    d2C_mixed[6] = 0.5 * df_dn_ac;
    d2C_mixed[7] = -0.5 * df_dn_ac;
    d2C_mixed[14] = 0.5 * df_dn_ac;
    d2C_mixed[15] = -0.5 * df_dn_ac;
    d2C_mixed[16] = -0.5 * df_dn_bd;
    d2C_mixed[17] = 0.5 * df_dn_bd;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES3_pps_fon_mixed_ad_bc(
    std::vector<double>& d2C_mixed) const {
    // DES3 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_bc = n1_c - n1_b;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = -0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[si_base_] = 0.25;
    d2C_mixed[si_base_ + 1] = 0.25;
    d2C_mixed[si_base_ + 2] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 3] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 6] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 7] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 13] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 14] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 17] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 18] = -0.5 * df_dn_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DES4_pps_fon_mixed_ad_bc(
    std::vector<double>& d2C_mixed) const {
    // DES4 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_bc = n1_c - n1_b;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = -0.25;
    d2C_mixed[3] = -0.25;
    d2C_mixed[si_base_] = 0.25;
    d2C_mixed[si_base_ + 1] = 0.25;
    d2C_mixed[si_base_ + 2] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 3] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 6] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 7] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 13] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 14] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 17] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 18] = -0.5 * df_dn_bc;
}

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES1_pps_fon_mixed_ac_bd(
    std::vector<double>& d2C_mixed) const {
    // DDES1 mixed derivative: d2C/(dn'_a * dn'_b)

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

void REKS44_Scheme1_Spin0_18SI::compute_weight_derivs_DDES2_pps_fon_mixed_ad_bc(
    std::vector<double>& d2C_mixed) const {
    // DDES2 mixed derivative: d2C/(dn'_a * dn'_b)

    d2C_mixed.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;
    const double fon_prod_ad = n1_a * n1_d;
    const double fon_prod_bc = n1_b * n1_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);

    const double dx_dn_ad = n1_d - n1_a;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;

    const double dx_dn_bc = n1_c - n1_b;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = 0.25;
    d2C_mixed[3] = 0.25;
    d2C_mixed[si_base_] = -0.25;
    d2C_mixed[si_base_ + 1] = -0.25;
    d2C_mixed[si_base_ + 2] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 3] = 0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 6] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 7] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 13] = 0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 14] = -0.5 * df_dn_ad;
    d2C_mixed[si_base_ + 17] = -0.5 * df_dn_bc;
    d2C_mixed[si_base_ + 18] = 0.5 * df_dn_bc;
}

// ============================================================================
// Import SA state from SA module
// ============================================================================

void REKS44_Scheme1_Spin0_18SI::import_sa_state(const REKSActiveSpace& sa) {
    // Copy SA-owned geminal range [0, 2).
    for (int p = 0; p < 2; ++p) {
        n_geminals_[0 + p] = sa.n_geminal(p);
        m_geminals_[0 + p] = sa.m_geminal(p);
    }
    lagrangians_ = sa.get_lagrangians();
}

// ============================================================================
// SI-only Configuration Weights
// ============================================================================

void REKS44_Scheme1_Spin0_18SI::compute_weights_PPS2(std::vector<double>& C_L) const {
    // PPS2 (Perfectly Paired Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;

    const double f_interp_ad = f_interp(n1_a * n1_d);
    const double f_interp_bc = f_interp(n1_b * n1_c);

    C_L[0]  = 0.25 * n1_a * n1_b;
    C_L[3]  = 0.25 * n1_c * n1_d;
    C_L[si_base_] = 0.25 * n1_a * n1_c;
    C_L[si_base_ + 1] = 0.25 * n1_b * n1_d;

    C_L[si_base_ + 2] = -0.5 * f_interp_bc * n1_a;
    C_L[si_base_ + 3] = +0.5 * f_interp_bc * n1_a;

    C_L[si_base_ + 6] = -0.5 * f_interp_ad * n1_b;
    C_L[si_base_ + 7] = +0.5 * f_interp_ad * n1_b;

    C_L[si_base_ + 13] = -0.5 * f_interp_ad * n1_c;
    C_L[si_base_ + 14] = +0.5 * f_interp_ad * n1_c;

    C_L[si_base_ + 17] = +0.5 * f_interp_bc * n1_d;
    C_L[si_base_ + 18] = -0.5 * f_interp_bc * n1_d;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS3(std::vector<double>& C_L) const {
    // OSS3 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[3].fon_p;
    const double m1_c = m_geminals_[3].fon_q;
    const double f_interp_bc = f_interp(m1_b * m1_c);

    C_L[8]  = +0.5 * f_interp_bc;
    C_L[9]  = -0.5 * f_interp_bc;
    C_L[12] = +0.5 * f_interp_bc;

    C_L[si_base_ + 6] = 1.0 * m1_b;
    C_L[si_base_ + 7] = -0.5 * m1_b;

    C_L[si_base_ + 11] = -0.5 * f_interp_bc;

    C_L[si_base_ + 13] = 1.0 * m1_c;
    C_L[si_base_ + 14] = -0.5 * m1_c;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[2].fon_p;
    const double m1_d = m_geminals_[2].fon_q;
    const double f_interp_ad = f_interp(m1_a * m1_d);

    C_L[9]  = -0.5 * f_interp_ad;
    C_L[10] = +0.5 * f_interp_ad;
    C_L[11] = +0.5 * f_interp_ad;

    C_L[si_base_ + 2] = 1.0 * m1_a;
    C_L[si_base_ + 3] = -0.5 * m1_a;

    C_L[si_base_ + 11] = -0.5 * f_interp_ad;

    C_L[si_base_ + 17] = -0.5 * m1_d;
    C_L[si_base_ + 18] = 1.0 * m1_d;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;

    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bd = f_interp(n0_b * n0_d);

    C_L[0]  = 0.25 * n0_b * n0_c;
    C_L[1]  = 0.25 * n0_c * n0_d;
    C_L[2]  = 0.25 * n0_a * n0_b;
    C_L[3]  = 0.25 * n0_a * n0_d;

    C_L[4]  = -0.5 * f_interp_bd * n0_c;
    C_L[5]  = +0.5 * f_interp_bd * n0_c;

    C_L[6]  = +0.5 * f_interp_ac * n0_b;
    C_L[7]  = -0.5 * f_interp_ac * n0_b;

    C_L[14] = -0.5 * f_interp_ac * n0_d;
    C_L[15] = +0.5 * f_interp_ac * n0_d;

    C_L[16] = -0.5 * f_interp_bd * n0_a;
    C_L[17] = +0.5 * f_interp_bd * n0_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;

    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bd = f_interp(n0_b * n0_d);

    C_L[0]  = 0.25 * n0_a * n0_d;
    C_L[1]  = 0.25 * n0_a * n0_b;
    C_L[2]  = 0.25 * n0_c * n0_d;
    C_L[3]  = 0.25 * n0_b * n0_c;

    C_L[4]  = +0.5 * f_interp_bd * n0_a;
    C_L[5]  = -0.5 * f_interp_bd * n0_a;

    C_L[6]  = -0.5 * f_interp_ac * n0_d;
    C_L[7]  = +0.5 * f_interp_ac * n0_d;

    C_L[14] = +0.5 * f_interp_ac * n0_b;
    C_L[15] = -0.5 * f_interp_ac * n0_b;

    C_L[16] = +0.5 * f_interp_bd * n0_c;
    C_L[17] = -0.5 * f_interp_bd * n0_c;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DES3(std::vector<double>& C_L) const {
    // DES3 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;

    const double f_interp_ad = f_interp(n1_a * n1_d);
    const double f_interp_bc = f_interp(n1_b * n1_c);

    C_L[0]  = 0.25 * n1_b * n1_d;
    C_L[3]  = 0.25 * n1_a * n1_c;
    C_L[si_base_] = 0.25 * n1_c * n1_d;
    C_L[si_base_ + 1] = 0.25 * n1_a * n1_b;

    C_L[si_base_ + 2] = -0.5 * f_interp_bc * n1_d;
    C_L[si_base_ + 3] = +0.5 * f_interp_bc * n1_d;

    C_L[si_base_ + 6] = +0.5 * f_interp_ad * n1_b;
    C_L[si_base_ + 7] = -0.5 * f_interp_ad * n1_b;

    C_L[si_base_ + 13] = +0.5 * f_interp_ad * n1_c;
    C_L[si_base_ + 14] = -0.5 * f_interp_ad * n1_c;

    C_L[si_base_ + 17] = +0.5 * f_interp_bc * n1_a;
    C_L[si_base_ + 18] = -0.5 * f_interp_bc * n1_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DES4(std::vector<double>& C_L) const {
    // DES4 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;

    const double f_interp_ad = f_interp(n1_a * n1_d);
    const double f_interp_bc = f_interp(n1_b * n1_c);

    C_L[0]  = 0.25 * n1_a * n1_c;
    C_L[3]  = 0.25 * n1_b * n1_d;
    C_L[si_base_] = 0.25 * n1_a * n1_b;
    C_L[si_base_ + 1] = 0.25 * n1_c * n1_d;

    C_L[si_base_ + 2] = +0.5 * f_interp_bc * n1_a;
    C_L[si_base_ + 3] = -0.5 * f_interp_bc * n1_a;

    C_L[si_base_ + 6] = -0.5 * f_interp_ad * n1_c;
    C_L[si_base_ + 7] = +0.5 * f_interp_ad * n1_c;

    C_L[si_base_ + 13] = -0.5 * f_interp_ad * n1_b;
    C_L[si_base_ + 14] = +0.5 * f_interp_ad * n1_b;

    C_L[si_base_ + 17] = -0.5 * f_interp_bc * n1_d;
    C_L[si_base_ + 18] = +0.5 * f_interp_bc * n1_d;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS_DES1(std::vector<double>& C_L) const {
    // OSS_DES1 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m0_a = m_geminals_[0].fon_p;
    const double m0_c = m_geminals_[0].fon_q;
    const double f_interp_ac = f_interp(m0_a * m0_c);

    C_L[4]  = 1.0 * m0_c;
    C_L[5]  = -0.5 * m0_c;

    C_L[8]  = -0.5 * f_interp_ac;
    C_L[9]  = +0.5 * f_interp_ac;
    C_L[11] = -0.5 * f_interp_ac;
    C_L[13] = +0.5 * f_interp_ac;

    C_L[16] = 1.0 * m0_a;
    C_L[17] = -0.5 * m0_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS_DES2(std::vector<double>& C_L) const {
    // OSS_DES2 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m0_b = m_geminals_[1].fon_p;
    const double m0_d = m_geminals_[1].fon_q;
    const double f_interp_bd = f_interp(m0_b * m0_d);

    C_L[6]  = 1.0 * m0_d;
    C_L[7]  = -0.5 * m0_d;

    C_L[9]  = +0.5 * f_interp_bd;
    C_L[10] = -0.5 * f_interp_bd;
    C_L[12] = -0.5 * f_interp_bd;
    C_L[13] = +0.5 * f_interp_bd;

    C_L[14] = -0.5 * m0_b;
    C_L[15] = 1.0 * m0_b;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS_DES3(std::vector<double>& C_L) const {
    // OSS_DES3 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_a = m_geminals_[2].fon_p;
    const double m1_d = m_geminals_[2].fon_q;
    const double f_interp_ad = f_interp(m1_a * m1_d);

    C_L[9]  = +0.5 * f_interp_ad;
    C_L[10] = -0.5 * f_interp_ad;
    C_L[11] = -0.5 * f_interp_ad;

    C_L[si_base_ + 2] = 1.0 * m1_d;
    C_L[si_base_ + 3] = -0.5 * m1_d;

    C_L[si_base_ + 11] = +0.5 * f_interp_ad;

    C_L[si_base_ + 17] = -0.5 * m1_a;
    C_L[si_base_ + 18] = 1.0 * m1_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_OSS_DES4(std::vector<double>& C_L) const {
    // OSS_DES4 (Open-Shell Singlet) weighting factors.
    // Reads m-layer FONs (m_geminals_[g].fon_{p,q})

    C_L.assign(n_microstates(), 0.0);

    const double m1_b = m_geminals_[3].fon_p;
    const double m1_c = m_geminals_[3].fon_q;
    const double f_interp_bc = f_interp(m1_b * m1_c);

    C_L[8]  = -0.5 * f_interp_bc;
    C_L[9]  = +0.5 * f_interp_bc;
    C_L[12] = -0.5 * f_interp_bc;

    C_L[si_base_ + 6] = 1.0 * m1_c;
    C_L[si_base_ + 7] = -0.5 * m1_c;

    C_L[si_base_ + 11] = +0.5 * f_interp_bc;

    C_L[si_base_ + 13] = 1.0 * m1_b;
    C_L[si_base_ + 14] = -0.5 * m1_b;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DDES1(std::vector<double>& C_L) const {
    // DDES1 (DDES1) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = n_geminals_[0].fon_p;
    const double n0_c = n_geminals_[0].fon_q;
    const double n0_b = n_geminals_[1].fon_p;
    const double n0_d = n_geminals_[1].fon_q;

    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bd = f_interp(n0_b * n0_d);

    C_L[0]  = 0.25 * n0_c * n0_d;
    C_L[1]  = 0.25 * n0_b * n0_c;
    C_L[2]  = 0.25 * n0_a * n0_d;
    C_L[3]  = 0.25 * n0_a * n0_b;

    C_L[4]  = +0.5 * f_interp_bd * n0_c;
    C_L[5]  = -0.5 * f_interp_bd * n0_c;

    C_L[6]  = +0.5 * f_interp_ac * n0_d;
    C_L[7]  = -0.5 * f_interp_ac * n0_d;

    C_L[14] = -0.5 * f_interp_ac * n0_b;
    C_L[15] = +0.5 * f_interp_ac * n0_b;

    C_L[16] = +0.5 * f_interp_bd * n0_a;
    C_L[17] = -0.5 * f_interp_bd * n0_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DDES2(std::vector<double>& C_L) const {
    // DDES2 (DDES2) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n1_a = n_geminals_[2].fon_p;
    const double n1_d = n_geminals_[2].fon_q;
    const double n1_b = n_geminals_[3].fon_p;
    const double n1_c = n_geminals_[3].fon_q;

    const double f_interp_ad = f_interp(n1_a * n1_d);
    const double f_interp_bc = f_interp(n1_b * n1_c);

    C_L[0]  = 0.25 * n1_c * n1_d;
    C_L[3]  = 0.25 * n1_a * n1_b;
    C_L[si_base_] = 0.25 * n1_b * n1_d;
    C_L[si_base_ + 1] = 0.25 * n1_a * n1_c;

    C_L[si_base_ + 2] = +0.5 * f_interp_bc * n1_d;
    C_L[si_base_ + 3] = -0.5 * f_interp_bc * n1_d;

    C_L[si_base_ + 6] = +0.5 * f_interp_ad * n1_c;
    C_L[si_base_ + 7] = -0.5 * f_interp_ad * n1_c;

    C_L[si_base_ + 13] = +0.5 * f_interp_ad * n1_b;
    C_L[si_base_ + 14] = -0.5 * f_interp_ad * n1_b;

    C_L[si_base_ + 17] = -0.5 * f_interp_bc * n1_a;
    C_L[si_base_ + 18] = +0.5 * f_interp_bc * n1_a;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DOSS_SPS1_0(std::vector<double>& C_L) const {
    // DOSS_SPS1_0 (Double Open-Shell Singlet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[8]  = -0.5;
    C_L[9]  = 1.5;
    C_L[10] = -0.5;
    C_L[11] = -0.5;
    C_L[12] = -0.5;
    C_L[13] = 1.5;
}

void REKS44_Scheme1_Spin0_18SI::compute_weights_DOSS_SPS1_1(std::vector<double>& C_L) const {
    // DOSS_SPS1_1 (Double Open-Shell Singlet) weighting factors.
    // Constant weights (no FON dependence)

    C_L.assign(n_microstates(), 0.0);
    C_L[8]  = -0.5;
    C_L[9]  = 0.5;
    C_L[10] = -0.5;
    C_L[11] = -0.5;
    C_L[12] = -0.5;
    C_L[13] = 0.499999999999999;
    C_L[si_base_ + 11] = 1.999999999999998;
}

// --- Per-geminal m-FON energy derivatives (g-dispatch) ---

std::vector<REKSActiveSpace::MWeightContribution>
REKS44_Scheme1_Spin0_18SI::compute_m_weight_derivs(int g) const {
    std::vector<MWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                MWeightContribution c;
                c.config_K = 2;
                compute_weight_derivs_OSS2_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 10;
                compute_weight_derivs_OSS_DES1_oss_fon(c.dC, c.d2C);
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
            {
                MWeightContribution c;
                c.config_K = 11;
                compute_weight_derivs_OSS_DES2_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                MWeightContribution c;
                c.config_K = 5;
                compute_weight_derivs_OSS4_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 12;
                compute_weight_derivs_OSS_DES3_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 3: {
            {
                MWeightContribution c;
                c.config_K = 4;
                compute_weight_derivs_OSS3_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                MWeightContribution c;
                c.config_K = 13;
                compute_weight_derivs_OSS_DES4_oss_fon(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

void REKS44_Scheme1_Spin0_18SI::compute_m_geminal_energy_derivs(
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
REKS44_Scheme1_Spin0_18SI::compute_n_weight_derivs(int g) const {
    std::vector<NWeightContribution> contribs;
    switch (g) {
        case 0: {
            {
                NWeightContribution c;
                c.config_K = 0;
                compute_weight_derivs_PPS1_pps_fon_ac(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 6;
                compute_weight_derivs_DES1_pps_fon_ac(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 7;
                compute_weight_derivs_DES2_pps_fon_ac(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 14;
                compute_weight_derivs_DDES1_pps_fon_ac(c.dC, c.d2C);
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
            {
                NWeightContribution c;
                c.config_K = 6;
                compute_weight_derivs_DES1_pps_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 7;
                compute_weight_derivs_DES2_pps_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 14;
                compute_weight_derivs_DDES1_pps_fon_bd(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 2: {
            {
                NWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_PPS2_pps_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 8;
                compute_weight_derivs_DES3_pps_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 9;
                compute_weight_derivs_DES4_pps_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 15;
                compute_weight_derivs_DDES2_pps_fon_ad(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        case 3: {
            {
                NWeightContribution c;
                c.config_K = 3;
                compute_weight_derivs_PPS2_pps_fon_bc(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 8;
                compute_weight_derivs_DES3_pps_fon_bc(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 9;
                compute_weight_derivs_DES4_pps_fon_bc(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            {
                NWeightContribution c;
                c.config_K = 15;
                compute_weight_derivs_DDES2_pps_fon_bc(c.dC, c.d2C);
                contribs.push_back(std::move(c));
            }
            return contribs;
        }
        default:
            return {};
    }
}

std::vector<REKSActiveSpace::NMixedContribution>
REKS44_Scheme1_Spin0_18SI::compute_n_mixed_weight_derivs(int g_i, int g_j) const {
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
        {
            NMixedContribution c;
            c.config_K = 6;
            compute_weight_derivs_DES1_pps_fon_mixed_ac_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 7;
            compute_weight_derivs_DES2_pps_fon_mixed_ac_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 14;
            compute_weight_derivs_DDES1_pps_fon_mixed_ac_bd(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    else if (a == 2 && b == 3) {
        {
            NMixedContribution c;
            c.config_K = 3;
            compute_weight_derivs_PPS2_pps_fon_mixed_ad_bc(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 8;
            compute_weight_derivs_DES3_pps_fon_mixed_ad_bc(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 9;
            compute_weight_derivs_DES4_pps_fon_mixed_ad_bc(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
        {
            NMixedContribution c;
            c.config_K = 15;
            compute_weight_derivs_DDES2_pps_fon_mixed_ad_bc(c.d2C_mixed);
            contribs.push_back(std::move(c));
        }
    }
    return contribs;
}

void REKS44_Scheme1_Spin0_18SI::compute_n_geminal_energy_derivs(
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
// Full 18x18 SI Hamiltonian with Delta Integrals
// ============================================================================

namespace {

struct DeltaIntegrals {
    double ab_ac = 0.0;
    double ab_ad = 0.0;
    double ab_bc = 0.0;
    double ab_bd = 0.0;
    double ab_cd = 0.0;
    double ac_ad = 0.0;
    double ac_bc = 0.0;
    double ac_bd = 0.0;
    double ac_cd = 0.0;
    double ad_bc = 0.0;
    double ad_bd = 0.0;
    double ad_cd = 0.0;
    double bc_bd = 0.0;
    double bc_cd = 0.0;
    double bd_cd = 0.0;
};

DeltaIntegrals compute_deltas(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri) {

    DeltaIntegrals delta;

    delta.ab_ac = 0.5 * (
        + ((*F_beta_MO[6])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[6])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[7])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[7])(active_mo_indices[1], active_mo_indices[2])));
    // (b,a|c,a), L1=6, L2=7, common 'a' in alpha
    delta.ab_ad = 0.5 * (
        + ((*F_beta_MO[6])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[6])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[7])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[7])(active_mo_indices[1], active_mo_indices[3])));
    // (b,a|d,a), L1=6, L2=7, common 'a' in alpha
    delta.ab_bc = 0.5 * (
        + ((*F_beta_MO[4])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[4])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[5])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[5])(active_mo_indices[0], active_mo_indices[2])));
    // (a,b|c,b), L1=4, L2=5, common 'b' in alpha
    delta.ab_bd = 0.5 * (
        + ((*F_beta_MO[4])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[4])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[5])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[5])(active_mo_indices[0], active_mo_indices[3])));
    // (a,b|d,b), L1=4, L2=5, common 'b' in alpha
    delta.ab_cd = active_eri.at(0, 1, 2, 3);  // (a,b|c,d)
    delta.ac_ad = 0.5 * (
        + ((*F_beta_MO[6])(active_mo_indices[2], active_mo_indices[3])
           - (*F_alpha_MO[6])(active_mo_indices[2], active_mo_indices[3]))
        + ((*F_beta_MO[7])(active_mo_indices[2], active_mo_indices[3])
           - (*F_alpha_MO[7])(active_mo_indices[2], active_mo_indices[3])));
    // (c,a|d,a), L1=6, L2=7, common 'a' in alpha
    delta.ac_bc = 0.5 * (
        - ((*F_beta_MO[6])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[6])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[7])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[7])(active_mo_indices[0], active_mo_indices[1])));
    // (a,c|b,c), L1=6, L2=7, common 'c' in beta
    delta.ac_bd = active_eri.at(0, 2, 1, 3);  // (a,c|b,d)
    delta.ac_cd = 0.5 * (
        - ((*F_beta_MO[6])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[6])(active_mo_indices[0], active_mo_indices[3]))
        + ((*F_beta_MO[7])(active_mo_indices[0], active_mo_indices[3])
           - (*F_alpha_MO[7])(active_mo_indices[0], active_mo_indices[3])));
    // (a,c|d,c), L1=6, L2=7, common 'c' in beta
    delta.ad_bc = active_eri.at(0, 3, 1, 2);  // (a,d|b,c)
    delta.ad_bd = 0.5 * (
        - ((*F_beta_MO[4])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[4])(active_mo_indices[0], active_mo_indices[1]))
        + ((*F_beta_MO[5])(active_mo_indices[0], active_mo_indices[1])
           - (*F_alpha_MO[5])(active_mo_indices[0], active_mo_indices[1])));
    // (a,d|b,d), L1=4, L2=5, common 'd' in beta
    delta.ad_cd = 0.5 * (
        - ((*F_beta_MO[4])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[4])(active_mo_indices[0], active_mo_indices[2]))
        + ((*F_beta_MO[5])(active_mo_indices[0], active_mo_indices[2])
           - (*F_alpha_MO[5])(active_mo_indices[0], active_mo_indices[2])));
    // (a,d|c,d), L1=4, L2=5, common 'd' in beta
    delta.bc_bd = 0.5 * (
        + ((*F_beta_MO[4])(active_mo_indices[2], active_mo_indices[3])
           - (*F_alpha_MO[4])(active_mo_indices[2], active_mo_indices[3]))
        + ((*F_beta_MO[5])(active_mo_indices[2], active_mo_indices[3])
           - (*F_alpha_MO[5])(active_mo_indices[2], active_mo_indices[3])));
    // (c,b|d,b), L1=4, L2=5, common 'b' in alpha
    delta.bc_cd = 0.5 * (
        - ((*F_beta_MO[6])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[6])(active_mo_indices[1], active_mo_indices[3]))
        + ((*F_beta_MO[7])(active_mo_indices[1], active_mo_indices[3])
           - (*F_alpha_MO[7])(active_mo_indices[1], active_mo_indices[3])));
    // (b,c|d,c), L1=6, L2=7, common 'c' in beta
    delta.bd_cd = 0.5 * (
        - ((*F_beta_MO[4])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[4])(active_mo_indices[1], active_mo_indices[2]))
        + ((*F_beta_MO[5])(active_mo_indices[1], active_mo_indices[2])
           - (*F_alpha_MO[5])(active_mo_indices[1], active_mo_indices[2])));
    // (b,d|c,d), L1=4, L2=5, common 'd' in beta

    return delta;
}

}  // anonymous namespace
void REKS44_Scheme1_Spin0_18SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_ac = lagrangians[0];
    double W_bd = lagrangians[1];
    double W_ad = lagrangians.size() > 2 ? lagrangians[2] : 0.0;
    double W_bc = lagrangians.size() > 3 ? lagrangians[3] : 0.0;
    double W_ab = lagrangians.size() > 4 ? lagrangians[4] : 0.0;
    double W_cd = lagrangians.size() > 5 ? lagrangians[5] : 0.0;

    // Compute Delta integrals
    auto delta = compute_deltas(F_alpha_MO, F_beta_MO, active_mo_indices, active_eri);

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[0].fon_q;
    double n0_d = n_geminals_[1].fon_q;
    double n1_a = n_geminals_[2].fon_p;
    double n1_b = n_geminals_[3].fon_p;
    double n1_c = n_geminals_[3].fon_q;
    double n1_d = n_geminals_[2].fon_q;

    // OSS-layer FONs, scheme 0 (main)
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[0].fon_q;
    double m0_d = m_geminals_[1].fon_q;

    // OSS-layer FONs, scheme 1 (inter-pair)
    double m1_a = m_geminals_[2].fon_p;
    double m1_b = m_geminals_[3].fon_p;
    double m1_c = m_geminals_[3].fon_q;
    double m1_d = m_geminals_[2].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d) * W_ac;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // ========================================================================
    // H[0][2]: PPS1-OSS2 coupling
    // ========================================================================
    double H0_2 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d) * W_bd;
    H[0 * n + 2] = H[2 * n + 0] = H0_2;

    // ========================================================================
    // H[0][3]: PPS1-PPS2 coupling
    // ========================================================================
    double H0_3 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[0]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[14]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[15]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[16]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[17]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[7]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 9];
    H[0 * n + 3] = H[3 * n + 0] = H0_3;

    // ========================================================================
    // H[0][4]: PPS1-OSS3 coupling
    // ========================================================================
    double H0_4 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * delta.ac_cd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * delta.ac_cd;
    H[0 * n + 4] = H[4 * n + 0] = H0_4;

    // ========================================================================
    // H[0][5]: PPS1-OSS4 coupling
    // ========================================================================
    double H0_5 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * delta.bd_cd
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * delta.bd_cd;
    H[0 * n + 5] = H[5 * n + 0] = H0_5;

    // H[0][6]: PPS1-DES1 = 0
    H[0 * n + 6] = H[6 * n + 0] = 0.0;

    // H[0][7]: PPS1-DES2 = 0
    H[0 * n + 7] = H[7 * n + 0] = 0.0;

    // ========================================================================
    // H[0][8]: PPS1-DES3 coupling
    // ========================================================================
    double H0_8 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[0]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[14]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[15]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[16]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[17]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[7]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 9];
    H[0 * n + 8] = H[8 * n + 0] = H0_8;

    // ========================================================================
    // H[0][9]: PPS1-DES4 coupling
    // ========================================================================
    double H0_9 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[0]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[14]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[15]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[16]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[17]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[7]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 9];
    H[0 * n + 9] = H[9 * n + 0] = H0_9;

    // ========================================================================
    // H[0][10]: PPS1-OSS_DES1 coupling
    // ========================================================================
    double H0_10 = -0.5 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d) * W_bd;
    H[0 * n + 10] = H[10 * n + 0] = H0_10;

    // ========================================================================
    // H[0][11]: PPS1-OSS_DES2 coupling
    // ========================================================================
    double H0_11 = -0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c) * W_ac;
    H[0 * n + 11] = H[11 * n + 0] = H0_11;

    // ========================================================================
    // H[0][12]: PPS1-OSS_DES3 coupling
    // ========================================================================
    double H0_12 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * delta.bd_cd
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * delta.bd_cd;
    H[0 * n + 12] = H[12 * n + 0] = H0_12;

    // ========================================================================
    // H[0][13]: PPS1-OSS_DES4 coupling
    // ========================================================================
    double H0_13 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * delta.ac_cd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * delta.ac_cd;
    H[0 * n + 13] = H[13 * n + 0] = H0_13;

    // H[0][14]: PPS1-DDES1 = 0
    H[0 * n + 14] = H[14 * n + 0] = 0.0;

    // ========================================================================
    // H[0][15]: PPS1-DDES2 coupling
    // ========================================================================
    double H0_15 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[0]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[14]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[15]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[16]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[17]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[7]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 9];
    H[0 * n + 15] = H[15 * n + 0] = H0_15;

    // ========================================================================
    // H[0][16]: PPS1-DOSS_SPS1_0 coupling
    // ========================================================================
    double H0_16 = 0.5 * std::sqrt(n0_a * n0_d) * delta.ab_cd
                   + 0.5 * std::sqrt(n0_b * n0_c) * delta.ab_cd
                   + std::sqrt(n0_a * n0_b) * delta.ac_bd
                   - std::sqrt(n0_a * n0_d) * delta.ac_bd
                   - std::sqrt(n0_b * n0_c) * delta.ac_bd
                   + std::sqrt(n0_c * n0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n0_a * n0_b) * delta.ad_bc
                   - 0.5 * std::sqrt(n0_c * n0_d) * delta.ad_bc;
    H[0 * n + 16] = H[16 * n + 0] = H0_16;

    // ========================================================================
    // H[0][17]: PPS1-DOSS_SPS1_1 coupling
    // ========================================================================
    double H0_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_b * n0_c) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_b) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_c * n0_d) * delta.ad_bc;
    H[0 * n + 17] = H[17 * n + 0] = H0_17;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling
    // ========================================================================
    double H1_2 = -0.5 * std::sqrt(m0_a * m0_b) * delta.ab_cd
                   - 0.5 * std::sqrt(m0_c * m0_d) * delta.ab_cd
                   + std::sqrt(m0_a * m0_b) * delta.ac_bd
                   - std::sqrt(m0_a * m0_d) * delta.ac_bd
                   - std::sqrt(m0_b * m0_c) * delta.ac_bd
                   + std::sqrt(m0_c * m0_d) * delta.ac_bd
                   + 0.5 * std::sqrt(m0_a * m0_d) * delta.ad_bc
                   + 0.5 * std::sqrt(m0_b * m0_c) * delta.ad_bc;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;

    // ========================================================================
    // H[1][3]: OSS1-PPS2 coupling
    // ========================================================================
    double H1_3 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * delta.ad_cd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * delta.ad_cd;
    H[1 * n + 3] = H[3 * n + 1] = H1_3;

    // ========================================================================
    // H[1][4]: OSS1-OSS3 coupling
    // ========================================================================
    double H1_4 = 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * W_cd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * W_cd
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * delta.bc_bd;
    H[1 * n + 4] = H[4 * n + 1] = H1_4;

    // ========================================================================
    // H[1][5]: OSS1-OSS4 coupling
    // ========================================================================
    double H1_5 = -0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * W_ab
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * W_ab
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * delta.ad_bd;
    H[1 * n + 5] = H[5 * n + 1] = H1_5;

    // ========================================================================
    // H[1][6]: OSS1-DES1 coupling
    // ========================================================================
    double H1_6 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d) * W_ac;
    H[1 * n + 6] = H[6 * n + 1] = H1_6;

    // ========================================================================
    // H[1][7]: OSS1-DES2 coupling
    // ========================================================================
    double H1_7 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c) * W_ac;
    H[1 * n + 7] = H[7 * n + 1] = H1_7;

    // ========================================================================
    // H[1][8]: OSS1-DES3 coupling
    // ========================================================================
    double H1_8 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * delta.ad_cd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * delta.ad_cd;
    H[1 * n + 8] = H[8 * n + 1] = H1_8;

    // ========================================================================
    // H[1][9]: OSS1-DES4 coupling
    // ========================================================================
    double H1_9 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * delta.ad_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * delta.ad_cd;
    H[1 * n + 9] = H[9 * n + 1] = H1_9;

    // ========================================================================
    // H[1][10]: OSS1-OSS_DES1 coupling
    // ========================================================================
    double H1_10 = 0.5 * std::sqrt(m0_a * m0_d) * delta.ab_cd
                   - 0.5 * std::sqrt(m0_b * m0_c) * delta.ab_cd
                   + std::sqrt(m0_a * m0_b) * delta.ac_bd
                   - std::sqrt(m0_a * m0_d) * delta.ac_bd
                   + std::sqrt(m0_b * m0_c) * delta.ac_bd
                   - std::sqrt(m0_c * m0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(m0_a * m0_b) * delta.ad_bc
                   + 0.5 * std::sqrt(m0_c * m0_d) * delta.ad_bc;
    H[1 * n + 10] = H[10 * n + 1] = H1_10;

    // ========================================================================
    // H[1][11]: OSS1-OSS_DES2 coupling
    // ========================================================================
    double H1_11 = -0.25 * m0_b * E_micro[10]
                   + 0.25 * m0_d * E_micro[10]
                   - 0.25 * m0_b * E_micro[12]
                   + 0.25 * m0_d * E_micro[12]
                   + 0.25 * m0_b * E_micro[13]
                   - 0.25 * m0_d * E_micro[13]
                   + 0.5 * std::sqrt(m0_b * m0_d) * E_micro[14]
                   - std::sqrt(m0_b * m0_d) * E_micro[15]
                   + std::sqrt(m0_b * m0_d) * E_micro[6]
                   - 0.5 * std::sqrt(m0_b * m0_d) * E_micro[7]
                   + 0.25 * m0_b * E_micro[9]
                   - 0.25 * m0_d * E_micro[9];
    H[1 * n + 11] = H[11 * n + 1] = H1_11;

    // ========================================================================
    // H[1][12]: OSS1-OSS_DES3 coupling
    // ========================================================================
    double H1_12 = -0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * W_ab
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * W_ab
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * delta.ad_bd;
    H[1 * n + 12] = H[12 * n + 1] = H1_12;

    // ========================================================================
    // H[1][13]: OSS1-OSS_DES4 coupling
    // ========================================================================
    double H1_13 = 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * W_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * W_cd
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * delta.bc_bd;
    H[1 * n + 13] = H[13 * n + 1] = H1_13;

    // ========================================================================
    // H[1][14]: OSS1-DDES1 coupling
    // ========================================================================
    double H1_14 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c) * W_ac;
    H[1 * n + 14] = H[14 * n + 1] = H1_14;

    // ========================================================================
    // H[1][15]: OSS1-DDES2 coupling
    // ========================================================================
    double H1_15 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * delta.ad_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * delta.ad_cd;
    H[1 * n + 15] = H[15 * n + 1] = H1_15;

    // ========================================================================
    // H[1][16]: OSS1-DOSS_SPS1_0 coupling
    // ========================================================================
    double H1_16 = std::sqrt(m0_b) * W_bd
                   - std::sqrt(m0_d) * W_bd;
    H[1 * n + 16] = H[16 * n + 1] = H1_16;

    // ========================================================================
    // H[1][17]: OSS1-DOSS_SPS1_1 coupling
    // ========================================================================
    double H1_17 = -(1.0 / std::sqrt(3.0)) * std::sqrt(m0_b) * delta.ab_ad
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_d) * delta.ab_ad
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_b) * delta.bc_cd
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_d) * delta.bc_cd;
    H[1 * n + 17] = H[17 * n + 1] = H1_17;

    // ========================================================================
    // H[2][3]: OSS2-PPS2 coupling
    // ========================================================================
    double H2_3 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * delta.bc_cd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * delta.bc_cd;
    H[2 * n + 3] = H[3 * n + 2] = H2_3;

    // ========================================================================
    // H[2][4]: OSS2-OSS3 coupling
    // ========================================================================
    double H2_4 = -0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * W_ab
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * W_ab
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * delta.ad_bd;
    H[2 * n + 4] = H[4 * n + 2] = H2_4;

    // ========================================================================
    // H[2][5]: OSS2-OSS4 coupling
    // ========================================================================
    double H2_5 = 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * W_cd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * W_cd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * delta.bc_bd;
    H[2 * n + 5] = H[5 * n + 2] = H2_5;

    // ========================================================================
    // H[2][6]: OSS2-DES1 coupling
    // ========================================================================
    double H2_6 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d) * W_bd;
    H[2 * n + 6] = H[6 * n + 2] = H2_6;

    // ========================================================================
    // H[2][7]: OSS2-DES2 coupling
    // ========================================================================
    double H2_7 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d) * W_bd;
    H[2 * n + 7] = H[7 * n + 2] = H2_7;

    // ========================================================================
    // H[2][8]: OSS2-DES3 coupling
    // ========================================================================
    double H2_8 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * delta.bc_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * delta.bc_cd;
    H[2 * n + 8] = H[8 * n + 2] = H2_8;

    // ========================================================================
    // H[2][9]: OSS2-DES4 coupling
    // ========================================================================
    double H2_9 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * delta.bc_cd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * delta.bc_cd;
    H[2 * n + 9] = H[9 * n + 2] = H2_9;

    // ========================================================================
    // H[2][10]: OSS2-OSS_DES1 coupling
    // ========================================================================
    double H2_10 = -0.25 * m0_a * E_micro[11]
                   + 0.25 * m0_c * E_micro[11]
                   + 0.25 * m0_a * E_micro[13]
                   - 0.25 * m0_c * E_micro[13]
                   - std::sqrt(m0_a * m0_c) * E_micro[16]
                   + 0.5 * std::sqrt(m0_a * m0_c) * E_micro[17]
                   + std::sqrt(m0_a * m0_c) * E_micro[4]
                   - 0.5 * std::sqrt(m0_a * m0_c) * E_micro[5]
                   - 0.25 * m0_a * E_micro[8]
                   + 0.25 * m0_c * E_micro[8]
                   + 0.25 * m0_a * E_micro[9]
                   - 0.25 * m0_c * E_micro[9];
    H[2 * n + 10] = H[10 * n + 2] = H2_10;

    // ========================================================================
    // H[2][11]: OSS2-OSS_DES2 coupling
    // ========================================================================
    double H2_11 = -0.5 * std::sqrt(m0_a * m0_d) * delta.ab_cd
                   + 0.5 * std::sqrt(m0_b * m0_c) * delta.ab_cd
                   + std::sqrt(m0_a * m0_b) * delta.ac_bd
                   + std::sqrt(m0_a * m0_d) * delta.ac_bd
                   - std::sqrt(m0_b * m0_c) * delta.ac_bd
                   - std::sqrt(m0_c * m0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(m0_a * m0_b) * delta.ad_bc
                   + 0.5 * std::sqrt(m0_c * m0_d) * delta.ad_bc;
    H[2 * n + 11] = H[11 * n + 2] = H2_11;

    // ========================================================================
    // H[2][12]: OSS2-OSS_DES3 coupling
    // ========================================================================
    double H2_12 = 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * W_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * W_cd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * delta.bc_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * delta.bc_bd;
    H[2 * n + 12] = H[12 * n + 2] = H2_12;

    // ========================================================================
    // H[2][13]: OSS2-OSS_DES4 coupling
    // ========================================================================
    double H2_13 = -0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * W_ab
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * W_ab
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * delta.ad_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * delta.ad_bd;
    H[2 * n + 13] = H[13 * n + 2] = H2_13;

    // ========================================================================
    // H[2][14]: OSS2-DDES1 coupling
    // ========================================================================
    double H2_14 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d) * W_bd;
    H[2 * n + 14] = H[14 * n + 2] = H2_14;

    // ========================================================================
    // H[2][15]: OSS2-DDES2 coupling
    // ========================================================================
    double H2_15 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * delta.bc_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * delta.bc_cd;
    H[2 * n + 15] = H[15 * n + 2] = H2_15;

    // ========================================================================
    // H[2][16]: OSS2-DOSS_SPS1_0 coupling
    // ========================================================================
    double H2_16 = std::sqrt(m0_a) * W_ac
                   - std::sqrt(m0_c) * W_ac;
    H[2 * n + 16] = H[16 * n + 2] = H2_16;

    // ========================================================================
    // H[2][17]: OSS2-DOSS_SPS1_1 coupling
    // ========================================================================
    double H2_17 = -(1.0 / std::sqrt(3.0)) * std::sqrt(m0_a) * delta.ab_bc
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_c) * delta.ab_bc
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_a) * delta.ad_cd
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_c) * delta.ad_cd;
    H[2 * n + 17] = H[17 * n + 2] = H2_17;

    // ========================================================================
    // H[3][4]: PPS2-OSS3 coupling
    // ========================================================================
    double H3_4 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d) * W_ad;
    H[3 * n + 4] = H[4 * n + 3] = H3_4;

    // ========================================================================
    // H[3][5]: PPS2-OSS4 coupling
    // ========================================================================
    double H3_5 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d) * W_bc;
    H[3 * n + 5] = H[5 * n + 3] = H3_5;

    // ========================================================================
    // H[3][6]: PPS2-DES1 coupling
    // ========================================================================
    double H3_6 = 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[0]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[14]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[15]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[16]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[17]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[7]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 9];
    H[3 * n + 6] = H[6 * n + 3] = H3_6;

    // ========================================================================
    // H[3][7]: PPS2-DES2 coupling
    // ========================================================================
    double H3_7 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[0]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[14]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[15]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[16]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[17]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[7]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 9];
    H[3 * n + 7] = H[7 * n + 3] = H3_7;

    // H[3][8]: PPS2-DES3 = 0
    H[3 * n + 8] = H[8 * n + 3] = 0.0;

    // H[3][9]: PPS2-DES4 = 0
    H[3 * n + 9] = H[9 * n + 3] = 0.0;

    // ========================================================================
    // H[3][10]: PPS2-OSS_DES1 coupling
    // ========================================================================
    double H3_10 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * delta.bc_cd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * delta.bc_cd;
    H[3 * n + 10] = H[10 * n + 3] = H3_10;

    // ========================================================================
    // H[3][11]: PPS2-OSS_DES2 coupling
    // ========================================================================
    double H3_11 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * delta.ad_cd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * delta.ad_cd;
    H[3 * n + 11] = H[11 * n + 3] = H3_11;

    // ========================================================================
    // H[3][12]: PPS2-OSS_DES3 coupling
    // ========================================================================
    double H3_12 = -0.5 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c) * W_bc;
    H[3 * n + 12] = H[12 * n + 3] = H3_12;

    // ========================================================================
    // H[3][13]: PPS2-OSS_DES4 coupling
    // ========================================================================
    double H3_13 = -0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d) * W_ad;
    H[3 * n + 13] = H[13 * n + 3] = H3_13;

    // ========================================================================
    // H[3][14]: PPS2-DDES1 coupling
    // ========================================================================
    double H3_14 = 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[0]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[14]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[15]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[16]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[17]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[7]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 9];
    H[3 * n + 14] = H[14 * n + 3] = H3_14;

    // H[3][15]: PPS2-DDES2 = 0
    H[3 * n + 15] = H[15 * n + 3] = 0.0;

    // ========================================================================
    // H[3][16]: PPS2-DOSS_SPS1_0 coupling
    // ========================================================================
    double H3_16 = 0.5 * std::sqrt(n1_a * n1_c) * delta.ab_cd
                   + 0.5 * std::sqrt(n1_b * n1_d) * delta.ab_cd
                   + std::sqrt(n1_a * n1_b) * delta.ac_bd
                   + std::sqrt(n1_c * n1_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[3 * n + 16] = H[16 * n + 3] = H3_16;

    // ========================================================================
    // H[3][17]: PPS2-DOSS_SPS1_1 coupling
    // ========================================================================
    double H3_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[3 * n + 17] = H[17 * n + 3] = H3_17;

    // ========================================================================
    // H[4][5]: OSS3-OSS4 coupling
    // ========================================================================
    double H4_5 = -0.5 * std::sqrt(m1_a * m1_b) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_c * m1_d) * delta.ab_cd
                   + 0.5 * std::sqrt(m1_a * m1_c) * delta.ac_bd
                   + 0.5 * std::sqrt(m1_b * m1_d) * delta.ac_bd
                   + std::sqrt(m1_a * m1_b) * delta.ad_bc
                   - std::sqrt(m1_a * m1_c) * delta.ad_bc
                   - std::sqrt(m1_b * m1_d) * delta.ad_bc
                   + std::sqrt(m1_c * m1_d) * delta.ad_bc;
    H[4 * n + 5] = H[5 * n + 4] = H4_5;

    // ========================================================================
    // H[4][6]: OSS3-DES1 coupling
    // ========================================================================
    double H4_6 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * delta.ac_cd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * delta.ac_cd;
    H[4 * n + 6] = H[6 * n + 4] = H4_6;

    // ========================================================================
    // H[4][7]: OSS3-DES2 coupling
    // ========================================================================
    double H4_7 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * delta.ac_cd;
    H[4 * n + 7] = H[7 * n + 4] = H4_7;

    // ========================================================================
    // H[4][8]: OSS3-DES3 coupling
    // ========================================================================
    double H4_8 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d) * W_ad;
    H[4 * n + 8] = H[8 * n + 4] = H4_8;

    // ========================================================================
    // H[4][9]: OSS3-DES4 coupling
    // ========================================================================
    double H4_9 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d) * W_ad;
    H[4 * n + 9] = H[9 * n + 4] = H4_9;

    // ========================================================================
    // H[4][10]: OSS3-OSS_DES1 coupling
    // ========================================================================
    double H4_10 = -0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * W_ab
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * W_ab
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * delta.ad_bd;
    H[4 * n + 10] = H[10 * n + 4] = H4_10;

    // ========================================================================
    // H[4][11]: OSS3-OSS_DES2 coupling
    // ========================================================================
    double H4_11 = 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * W_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * W_cd
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * delta.bc_bd;
    H[4 * n + 11] = H[11 * n + 4] = H4_11;

    // ========================================================================
    // H[4][12]: OSS3-OSS_DES3 coupling
    // ========================================================================
    double H4_12 = 0.5 * std::sqrt(m1_a * m1_c) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_b * m1_d) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_a * m1_b) * delta.ac_bd
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.ac_bd
                   + std::sqrt(m1_a * m1_b) * delta.ad_bc
                   - std::sqrt(m1_a * m1_c) * delta.ad_bc
                   + std::sqrt(m1_b * m1_d) * delta.ad_bc
                   - std::sqrt(m1_c * m1_d) * delta.ad_bc;
    H[4 * n + 12] = H[12 * n + 4] = H4_12;

    // ========================================================================
    // H[4][13]: OSS3-OSS_DES4 coupling
    // ========================================================================
    double H4_13 = -0.25 * m1_b * E_micro[12]
                   + 0.25 * m1_c * E_micro[12]
                   - 0.25 * m1_b * E_micro[8]
                   + 0.25 * m1_c * E_micro[8]
                   + 0.25 * m1_b * E_micro[9]
                   - 0.25 * m1_c * E_micro[9]
                   + 0.25 * m1_b * E_micro[si_base_ + 11]
                   - 0.25 * m1_c * E_micro[si_base_ + 11]
                   - std::sqrt(m1_b * m1_c) * E_micro[si_base_ + 13]
                   + 0.5 * std::sqrt(m1_b * m1_c) * E_micro[si_base_ + 14]
                   + std::sqrt(m1_b * m1_c) * E_micro[si_base_ + 6]
                   - 0.5 * std::sqrt(m1_b * m1_c) * E_micro[si_base_ + 7];
    H[4 * n + 13] = H[13 * n + 4] = H4_13;

    // ========================================================================
    // H[4][14]: OSS3-DDES1 coupling
    // ========================================================================
    double H4_14 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * delta.ac_cd;
    H[4 * n + 14] = H[14 * n + 4] = H4_14;

    // ========================================================================
    // H[4][15]: OSS3-DDES2 coupling
    // ========================================================================
    double H4_15 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d) * W_ad;
    H[4 * n + 15] = H[15 * n + 4] = H4_15;

    // ========================================================================
    // H[4][16]: OSS3-DOSS_SPS1_0 coupling
    // ========================================================================
    double H4_16 = -0.5 * std::sqrt(m1_b) * W_bc
                   + 0.5 * std::sqrt(m1_c) * W_bc
                   - 0.5 * std::sqrt(m1_b) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_c) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_b) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_c) * delta.bd_cd;
    H[4 * n + 16] = H[16 * n + 4] = H4_16;

    // ========================================================================
    // H[4][17]: OSS3-DOSS_SPS1_1 coupling
    // ========================================================================
    double H4_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b) * W_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c) * W_bc
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b) * delta.ab_ac
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_c) * delta.ab_ac
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b) * delta.bd_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_c) * delta.bd_cd;
    H[4 * n + 17] = H[17 * n + 4] = H4_17;

    // ========================================================================
    // H[5][6]: OSS4-DES1 coupling
    // ========================================================================
    double H5_6 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * delta.bd_cd;
    H[5 * n + 6] = H[6 * n + 5] = H5_6;

    // ========================================================================
    // H[5][7]: OSS4-DES2 coupling
    // ========================================================================
    double H5_7 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * delta.bd_cd
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * delta.bd_cd;
    H[5 * n + 7] = H[7 * n + 5] = H5_7;

    // ========================================================================
    // H[5][8]: OSS4-DES3 coupling
    // ========================================================================
    double H5_8 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c) * W_bc;
    H[5 * n + 8] = H[8 * n + 5] = H5_8;

    // ========================================================================
    // H[5][9]: OSS4-DES4 coupling
    // ========================================================================
    double H5_9 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d) * W_bc;
    H[5 * n + 9] = H[9 * n + 5] = H5_9;

    // ========================================================================
    // H[5][10]: OSS4-OSS_DES1 coupling
    // ========================================================================
    double H5_10 = 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * W_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * W_cd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * delta.bc_bd;
    H[5 * n + 10] = H[10 * n + 5] = H5_10;

    // ========================================================================
    // H[5][11]: OSS4-OSS_DES2 coupling
    // ========================================================================
    double H5_11 = -0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * W_ab
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * W_ab
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * delta.ad_bd;
    H[5 * n + 11] = H[11 * n + 5] = H5_11;

    // ========================================================================
    // H[5][12]: OSS4-OSS_DES3 coupling
    // ========================================================================
    double H5_12 = -0.25 * m1_a * E_micro[10]
                   + 0.25 * m1_d * E_micro[10]
                   - 0.25 * m1_a * E_micro[11]
                   + 0.25 * m1_d * E_micro[11]
                   + 0.25 * m1_a * E_micro[9]
                   - 0.25 * m1_d * E_micro[9]
                   + 0.25 * m1_a * E_micro[si_base_ + 11]
                   - 0.25 * m1_d * E_micro[si_base_ + 11]
                   + 0.5 * std::sqrt(m1_a * m1_d) * E_micro[si_base_ + 17]
                   - std::sqrt(m1_a * m1_d) * E_micro[si_base_ + 18]
                   + std::sqrt(m1_a * m1_d) * E_micro[si_base_ + 2]
                   - 0.5 * std::sqrt(m1_a * m1_d) * E_micro[si_base_ + 3];
    H[5 * n + 12] = H[12 * n + 5] = H5_12;

    // ========================================================================
    // H[5][13]: OSS4-OSS_DES4 coupling
    // ========================================================================
    double H5_13 = -0.5 * std::sqrt(m1_a * m1_c) * delta.ab_cd
                   + 0.5 * std::sqrt(m1_b * m1_d) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_a * m1_b) * delta.ac_bd
                   + 0.5 * std::sqrt(m1_c * m1_d) * delta.ac_bd
                   + std::sqrt(m1_a * m1_b) * delta.ad_bc
                   + std::sqrt(m1_a * m1_c) * delta.ad_bc
                   - std::sqrt(m1_b * m1_d) * delta.ad_bc
                   - std::sqrt(m1_c * m1_d) * delta.ad_bc;
    H[5 * n + 13] = H[13 * n + 5] = H5_13;

    // ========================================================================
    // H[5][14]: OSS4-DDES1 coupling
    // ========================================================================
    double H5_14 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * delta.bd_cd;
    H[5 * n + 14] = H[14 * n + 5] = H5_14;

    // ========================================================================
    // H[5][15]: OSS4-DDES2 coupling
    // ========================================================================
    double H5_15 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c) * W_bc;
    H[5 * n + 15] = H[15 * n + 5] = H5_15;

    // ========================================================================
    // H[5][16]: OSS4-DOSS_SPS1_0 coupling
    // ========================================================================
    double H5_16 = -0.5 * std::sqrt(m1_a) * W_ad
                   + 0.5 * std::sqrt(m1_d) * W_ad
                   - 0.5 * std::sqrt(m1_a) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_d) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_a) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_d) * delta.ac_cd;
    H[5 * n + 16] = H[16 * n + 5] = H5_16;

    // ========================================================================
    // H[5][17]: OSS4-DOSS_SPS1_1 coupling
    // ========================================================================
    double H5_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a) * W_ad
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(m1_d) * W_ad
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_a) * delta.ab_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_d) * delta.ab_bd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_a) * delta.ac_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_d) * delta.ac_cd;
    H[5 * n + 17] = H[17 * n + 5] = H5_17;

    // H[6][7]: DES1-DES2 = 0
    H[6 * n + 7] = H[7 * n + 6] = 0.0;

    // ========================================================================
    // H[6][8]: DES1-DES3 coupling
    // ========================================================================
    double H6_8 = 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[0]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[14]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[15]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[16]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[17]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[7]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 9];
    H[6 * n + 8] = H[8 * n + 6] = H6_8;

    // ========================================================================
    // H[6][9]: DES1-DES4 coupling
    // ========================================================================
    double H6_9 = 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[0]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[14]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[15]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[16]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[17]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[7]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 9];
    H[6 * n + 9] = H[9 * n + 6] = H6_9;

    // ========================================================================
    // H[6][10]: DES1-OSS_DES1 coupling
    // ========================================================================
    double H6_10 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c) * W_bd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d) * W_bd;
    H[6 * n + 10] = H[10 * n + 6] = H6_10;

    // ========================================================================
    // H[6][11]: DES1-OSS_DES2 coupling
    // ========================================================================
    double H6_11 = -0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c) * W_ac;
    H[6 * n + 11] = H[11 * n + 6] = H6_11;

    // ========================================================================
    // H[6][12]: DES1-OSS_DES3 coupling
    // ========================================================================
    double H6_12 = -0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * delta.bd_cd
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * delta.bd_cd;
    H[6 * n + 12] = H[12 * n + 6] = H6_12;

    // ========================================================================
    // H[6][13]: DES1-OSS_DES4 coupling
    // ========================================================================
    double H6_13 = -0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * delta.ab_bd
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * delta.ac_cd;
    H[6 * n + 13] = H[13 * n + 6] = H6_13;

    // H[6][14]: DES1-DDES1 = 0
    H[6 * n + 14] = H[14 * n + 6] = 0.0;

    // ========================================================================
    // H[6][15]: DES1-DDES2 coupling
    // ========================================================================
    double H6_15 = 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[0]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[14]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[15]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[16]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[17]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[7]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 9];
    H[6 * n + 15] = H[15 * n + 6] = H6_15;

    // ========================================================================
    // H[6][16]: DES1-DOSS_SPS1_0 coupling
    // ========================================================================
    double H6_16 = -0.5 * std::sqrt(n0_a * n0_b) * delta.ab_cd
                   + 0.5 * std::sqrt(n0_c * n0_d) * delta.ab_cd
                   + std::sqrt(n0_a * n0_b) * delta.ac_bd
                   - std::sqrt(n0_a * n0_d) * delta.ac_bd
                   + std::sqrt(n0_b * n0_c) * delta.ac_bd
                   - std::sqrt(n0_c * n0_d) * delta.ac_bd
                   + 0.5 * std::sqrt(n0_a * n0_d) * delta.ad_bc
                   - 0.5 * std::sqrt(n0_b * n0_c) * delta.ad_bc;
    H[6 * n + 16] = H[16 * n + 6] = H6_16;

    // ========================================================================
    // H[6][17]: DES1-DOSS_SPS1_1 coupling
    // ========================================================================
    double H6_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_b) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_c * n0_d) * delta.ab_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_d) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_b * n0_c) * delta.ad_bc;
    H[6 * n + 17] = H[17 * n + 6] = H6_17;

    // ========================================================================
    // H[7][8]: DES2-DES3 coupling
    // ========================================================================
    double H7_8 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[0]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[14]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[15]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[16]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[17]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[7]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 9];
    H[7 * n + 8] = H[8 * n + 7] = H7_8;

    // ========================================================================
    // H[7][9]: DES2-DES4 coupling
    // ========================================================================
    double H7_9 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[0]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[14]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[15]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[16]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[17]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[7]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 9];
    H[7 * n + 9] = H[9 * n + 7] = H7_9;

    // ========================================================================
    // H[7][10]: DES2-OSS_DES1 coupling
    // ========================================================================
    double H7_10 = -0.5 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d) * W_bd;
    H[7 * n + 10] = H[10 * n + 7] = H7_10;

    // ========================================================================
    // H[7][11]: DES2-OSS_DES2 coupling
    // ========================================================================
    double H7_11 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d) * W_ac
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d) * W_ac;
    H[7 * n + 11] = H[11 * n + 7] = H7_11;

    // ========================================================================
    // H[7][12]: DES2-OSS_DES3 coupling
    // ========================================================================
    double H7_12 = -0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * delta.ab_ac
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b) * delta.bd_cd;
    H[7 * n + 12] = H[12 * n + 7] = H7_12;

    // ========================================================================
    // H[7][13]: DES2-OSS_DES4 coupling
    // ========================================================================
    double H7_13 = -0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * delta.ac_cd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * delta.ac_cd;
    H[7 * n + 13] = H[13 * n + 7] = H7_13;

    // H[7][14]: DES2-DDES1 = 0
    H[7 * n + 14] = H[14 * n + 7] = 0.0;

    // ========================================================================
    // H[7][15]: DES2-DDES2 coupling
    // ========================================================================
    double H7_15 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[0]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[14]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[15]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[16]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[17]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[7]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 9];
    H[7 * n + 15] = H[15 * n + 7] = H7_15;

    // ========================================================================
    // H[7][16]: DES2-DOSS_SPS1_0 coupling
    // ========================================================================
    double H7_16 = -0.5 * std::sqrt(n0_a * n0_b) * delta.ab_cd
                   + 0.5 * std::sqrt(n0_c * n0_d) * delta.ab_cd
                   + std::sqrt(n0_a * n0_b) * delta.ac_bd
                   + std::sqrt(n0_a * n0_d) * delta.ac_bd
                   - std::sqrt(n0_b * n0_c) * delta.ac_bd
                   - std::sqrt(n0_c * n0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n0_a * n0_d) * delta.ad_bc
                   + 0.5 * std::sqrt(n0_b * n0_c) * delta.ad_bc;
    H[7 * n + 16] = H[16 * n + 7] = H7_16;

    // ========================================================================
    // H[7][17]: DES2-DOSS_SPS1_1 coupling
    // ========================================================================
    double H7_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_b) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_c * n0_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_d) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n0_b * n0_c) * delta.ad_bc;
    H[7 * n + 17] = H[17 * n + 7] = H7_17;

    // H[8][9]: DES3-DES4 = 0
    H[8 * n + 9] = H[9 * n + 8] = 0.0;

    // ========================================================================
    // H[8][10]: DES3-OSS_DES1 coupling
    // ========================================================================
    double H8_10 = -0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * W_bd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * delta.bc_cd
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * delta.bc_cd;
    H[8 * n + 10] = H[10 * n + 8] = H8_10;

    // ========================================================================
    // H[8][11]: DES3-OSS_DES2 coupling
    // ========================================================================
    double H8_11 = -0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * delta.ab_bc
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * delta.ad_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * delta.ad_cd;
    H[8 * n + 11] = H[11 * n + 8] = H8_11;

    // ========================================================================
    // H[8][12]: DES3-OSS_DES3 coupling
    // ========================================================================
    double H8_12 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d) * W_bc;
    H[8 * n + 12] = H[12 * n + 8] = H8_12;

    // ========================================================================
    // H[8][13]: DES3-OSS_DES4 coupling
    // ========================================================================
    double H8_13 = -0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d) * W_ad;
    H[8 * n + 13] = H[13 * n + 8] = H8_13;

    // ========================================================================
    // H[8][14]: DES3-DDES1 coupling
    // ========================================================================
    double H8_14 = 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[0]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[14]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[15]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[16]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[17]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[7]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 12]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 13]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 18]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 2]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 3]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 4]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 7]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 9];
    H[8 * n + 14] = H[14 * n + 8] = H8_14;

    // H[8][15]: DES3-DDES2 = 0
    H[8 * n + 15] = H[15 * n + 8] = 0.0;

    // ========================================================================
    // H[8][16]: DES3-DOSS_SPS1_0 coupling
    // ========================================================================
    double H8_16 = -0.5 * std::sqrt(n1_a * n1_b) * delta.ab_cd
                   + 0.5 * std::sqrt(n1_c * n1_d) * delta.ab_cd
                   - std::sqrt(n1_a * n1_c) * delta.ac_bd
                   + std::sqrt(n1_b * n1_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[8 * n + 16] = H[16 * n + 8] = H8_16;

    // ========================================================================
    // H[8][17]: DES3-DOSS_SPS1_1 coupling
    // ========================================================================
    double H8_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[8 * n + 17] = H[17 * n + 8] = H8_17;

    // ========================================================================
    // H[9][10]: DES4-OSS_DES1 coupling
    // ========================================================================
    double H9_10 = -0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * delta.ab_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d) * delta.bc_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b) * delta.bc_cd;
    H[9 * n + 10] = H[10 * n + 9] = H9_10;

    // ========================================================================
    // H[9][11]: DES4-OSS_DES2 coupling
    // ========================================================================
    double H9_11 = -0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * W_ac
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * delta.ad_cd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * delta.ad_cd;
    H[9 * n + 11] = H[11 * n + 9] = H9_11;

    // ========================================================================
    // H[9][12]: DES4-OSS_DES3 coupling
    // ========================================================================
    double H9_12 = -0.5 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d) * W_bc
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c) * W_bc;
    H[9 * n + 12] = H[12 * n + 9] = H9_12;

    // ========================================================================
    // H[9][13]: DES4-OSS_DES4 coupling
    // ========================================================================
    double H9_13 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b) * W_ad
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c) * W_ad
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d) * W_ad;
    H[9 * n + 13] = H[13 * n + 9] = H9_13;

    // ========================================================================
    // H[9][14]: DES4-DDES1 coupling
    // ========================================================================
    double H9_14 = 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[0]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[14]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[15]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[16]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[17]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[7]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 10]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 14]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 15]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 16]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 17]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 5]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 6]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[si_base_ + 8]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[si_base_ + 9];
    H[9 * n + 14] = H[14 * n + 9] = H9_14;

    // H[9][15]: DES4-DDES2 = 0
    H[9 * n + 15] = H[15 * n + 9] = 0.0;

    // ========================================================================
    // H[9][16]: DES4-DOSS_SPS1_0 coupling
    // ========================================================================
    double H9_16 = -0.5 * std::sqrt(n1_a * n1_b) * delta.ab_cd
                   + 0.5 * std::sqrt(n1_c * n1_d) * delta.ab_cd
                   + std::sqrt(n1_a * n1_c) * delta.ac_bd
                   - std::sqrt(n1_b * n1_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   + 0.5 * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[9 * n + 16] = H[16 * n + 9] = H9_16;

    // ========================================================================
    // H[9][17]: DES4-DOSS_SPS1_1 coupling
    // ========================================================================
    double H9_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[9 * n + 17] = H[17 * n + 9] = H9_17;

    // ========================================================================
    // H[10][11]: OSS_DES1-OSS_DES2 coupling
    // ========================================================================
    double H10_11 = -0.5 * std::sqrt(m0_a * m0_b) * delta.ab_cd
                   - 0.5 * std::sqrt(m0_c * m0_d) * delta.ab_cd
                   + std::sqrt(m0_a * m0_b) * delta.ac_bd
                   + std::sqrt(m0_a * m0_d) * delta.ac_bd
                   + std::sqrt(m0_b * m0_c) * delta.ac_bd
                   + std::sqrt(m0_c * m0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(m0_a * m0_d) * delta.ad_bc
                   - 0.5 * std::sqrt(m0_b * m0_c) * delta.ad_bc;
    H[10 * n + 11] = H[11 * n + 10] = H10_11;

    // ========================================================================
    // H[10][12]: OSS_DES1-OSS_DES3 coupling
    // ========================================================================
    double H10_12 = -0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * W_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * W_cd
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_d) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_a) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_a) * delta.bc_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_d) * delta.bc_bd;
    H[10 * n + 12] = H[12 * n + 10] = H10_12;

    // ========================================================================
    // H[10][13]: OSS_DES1-OSS_DES4 coupling
    // ========================================================================
    double H10_13 = 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * W_ab
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * W_ab
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(m1_c) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(m1_b) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(m1_b) * delta.ad_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(m1_c) * delta.ad_bd;
    H[10 * n + 13] = H[13 * n + 10] = H10_13;

    // ========================================================================
    // H[10][14]: OSS_DES1-DDES1 coupling
    // ========================================================================
    double H10_14 = 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d) * W_bd;
    H[10 * n + 14] = H[14 * n + 10] = H10_14;

    // ========================================================================
    // H[10][15]: OSS_DES1-DDES2 coupling
    // ========================================================================
    double H10_15 = 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b) * W_bd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d) * W_bd
                   + 0.5 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c) * delta.ab_ad
                   - 0.5 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c) * delta.bc_cd
                   + 0.5 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d) * delta.bc_cd;
    H[10 * n + 15] = H[15 * n + 10] = H10_15;

    // ========================================================================
    // H[10][16]: OSS_DES1-DOSS_SPS1_0 coupling
    // ========================================================================
    double H10_16 = std::sqrt(m0_a) * W_ac
                   + std::sqrt(m0_c) * W_ac;
    H[10 * n + 16] = H[16 * n + 10] = H10_16;

    // ========================================================================
    // H[10][17]: OSS_DES1-DOSS_SPS1_1 coupling
    // ========================================================================
    double H10_17 = (1.0 / std::sqrt(3.0)) * std::sqrt(m0_a) * delta.ab_bc
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_c) * delta.ab_bc
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_a) * delta.ad_cd
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_c) * delta.ad_cd;
    H[10 * n + 17] = H[17 * n + 10] = H10_17;

    // ========================================================================
    // H[11][12]: OSS_DES2-OSS_DES3 coupling
    // ========================================================================
    double H11_12 = 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * W_ab
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * W_ab
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_a) * delta.ac_bc
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_d) * delta.ac_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_d) * delta.ad_bd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_a) * delta.ad_bd;
    H[11 * n + 12] = H[12 * n + 11] = H11_12;

    // ========================================================================
    // H[11][13]: OSS_DES2-OSS_DES4 coupling
    // ========================================================================
    double H11_13 = -0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * W_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * W_cd
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(m1_b) * delta.ac_ad
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(m1_c) * delta.ac_ad
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(m1_c) * delta.bc_bd
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(m1_b) * delta.bc_bd;
    H[11 * n + 13] = H[13 * n + 11] = H11_13;

    // ========================================================================
    // H[11][14]: OSS_DES2-DDES1 coupling
    // ========================================================================
    double H11_14 = 0.5 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d) * W_ac;
    H[11 * n + 14] = H[14 * n + 11] = H11_14;

    // ========================================================================
    // H[11][15]: OSS_DES2-DDES2 coupling
    // ========================================================================
    double H11_15 = 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b) * W_ac
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d) * W_ac
                   + 0.5 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d) * delta.ab_bc
                   - 0.5 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d) * delta.ad_cd
                   + 0.5 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c) * delta.ad_cd;
    H[11 * n + 15] = H[15 * n + 11] = H11_15;

    // ========================================================================
    // H[11][16]: OSS_DES2-DOSS_SPS1_0 coupling
    // ========================================================================
    double H11_16 = std::sqrt(m0_b) * W_bd
                   + std::sqrt(m0_d) * W_bd;
    H[11 * n + 16] = H[16 * n + 11] = H11_16;

    // ========================================================================
    // H[11][17]: OSS_DES2-DOSS_SPS1_1 coupling
    // ========================================================================
    double H11_17 = (1.0 / std::sqrt(3.0)) * std::sqrt(m0_b) * delta.ab_ad
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_d) * delta.ab_ad
                   - (1.0 / std::sqrt(3.0)) * std::sqrt(m0_b) * delta.bc_cd
                   + (1.0 / std::sqrt(3.0)) * std::sqrt(m0_d) * delta.bc_cd;
    H[11 * n + 17] = H[17 * n + 11] = H11_17;

    // ========================================================================
    // H[12][13]: OSS_DES3-OSS_DES4 coupling
    // ========================================================================
    double H12_13 = -0.5 * std::sqrt(m1_a * m1_b) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_c * m1_d) * delta.ab_cd
                   - 0.5 * std::sqrt(m1_a * m1_c) * delta.ac_bd
                   - 0.5 * std::sqrt(m1_b * m1_d) * delta.ac_bd
                   + std::sqrt(m1_a * m1_b) * delta.ad_bc
                   + std::sqrt(m1_a * m1_c) * delta.ad_bc
                   + std::sqrt(m1_b * m1_d) * delta.ad_bc
                   + std::sqrt(m1_c * m1_d) * delta.ad_bc;
    H[12 * n + 13] = H[13 * n + 12] = H12_13;

    // ========================================================================
    // H[12][14]: OSS_DES3-DDES1 coupling
    // ========================================================================
    double H12_14 = 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c) * delta.bd_cd;
    H[12 * n + 14] = H[14 * n + 12] = H12_14;

    // ========================================================================
    // H[12][15]: OSS_DES3-DDES2 coupling
    // ========================================================================
    double H12_15 = 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b) * W_bc
                   + 0.5 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d) * W_bc
                   + 0.5 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d) * W_bc;
    H[12 * n + 15] = H[15 * n + 12] = H12_15;

    // ========================================================================
    // H[12][16]: OSS_DES3-DOSS_SPS1_0 coupling
    // ========================================================================
    double H12_16 = -0.5 * std::sqrt(m1_a) * W_ad
                   - 0.5 * std::sqrt(m1_d) * W_ad
                   + 0.5 * std::sqrt(m1_a) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_d) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_a) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_d) * delta.ac_cd;
    H[12 * n + 16] = H[16 * n + 12] = H12_16;

    // ========================================================================
    // H[12][17]: OSS_DES3-DOSS_SPS1_1 coupling
    // ========================================================================
    double H12_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_a) * W_ad
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_d) * W_ad
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_a) * delta.ab_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_d) * delta.ab_bd
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_a) * delta.ac_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_d) * delta.ac_cd;
    H[12 * n + 17] = H[17 * n + 12] = H12_17;

    // ========================================================================
    // H[13][14]: OSS_DES4-DDES1 coupling
    // ========================================================================
    double H13_14 = 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c) * delta.ab_bd
                   - 0.5 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c) * delta.ac_cd
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d) * delta.ac_cd;
    H[13 * n + 14] = H[14 * n + 13] = H13_14;

    // ========================================================================
    // H[13][15]: OSS_DES4-DDES2 coupling
    // ========================================================================
    double H13_15 = 0.5 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b) * W_ad
                   + 0.5 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c) * W_ad
                   + 0.5 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d) * W_ad;
    H[13 * n + 15] = H[15 * n + 13] = H13_15;

    // ========================================================================
    // H[13][16]: OSS_DES4-DOSS_SPS1_0 coupling
    // ========================================================================
    double H13_16 = -0.5 * std::sqrt(m1_b) * W_bc
                   - 0.5 * std::sqrt(m1_c) * W_bc
                   + 0.5 * std::sqrt(m1_b) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_c) * delta.ab_ac
                   - 0.5 * std::sqrt(m1_b) * delta.bd_cd
                   + 0.5 * std::sqrt(m1_c) * delta.bd_cd;
    H[13 * n + 16] = H[16 * n + 13] = H13_16;

    // ========================================================================
    // H[13][17]: OSS_DES4-DOSS_SPS1_1 coupling
    // ========================================================================
    double H13_17 = (std::sqrt(3.0) / 2.0) * std::sqrt(m1_b) * W_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(m1_c) * W_bc
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b) * delta.ab_ac
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_c) * delta.ab_ac
                   - (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_b) * delta.bd_cd
                   + (1.0 / (2.0 * std::sqrt(3.0))) * std::sqrt(m1_c) * delta.bd_cd;
    H[13 * n + 17] = H[17 * n + 13] = H13_17;

    // ========================================================================
    // H[14][15]: DDES1-DDES2 coupling
    // ========================================================================
    double H14_15 = 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[0]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[14]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[15]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[16]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[17]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[5]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[6]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[7]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 10]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 12]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 13]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 14]
                   + 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 15]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 16]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 17]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 18]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 2]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 3]
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 4]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 5]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 6]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 7]
                   - 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d) * E_micro[si_base_ + 8]
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c) * E_micro[si_base_ + 9];
    H[14 * n + 15] = H[15 * n + 14] = H14_15;

    // ========================================================================
    // H[14][16]: DDES1-DOSS_SPS1_0 coupling
    // ========================================================================
    double H14_16 = -0.5 * std::sqrt(n0_a * n0_d) * delta.ab_cd
                   - 0.5 * std::sqrt(n0_b * n0_c) * delta.ab_cd
                   + std::sqrt(n0_a * n0_b) * delta.ac_bd
                   + std::sqrt(n0_a * n0_d) * delta.ac_bd
                   + std::sqrt(n0_b * n0_c) * delta.ac_bd
                   + std::sqrt(n0_c * n0_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n0_a * n0_b) * delta.ad_bc
                   - 0.5 * std::sqrt(n0_c * n0_d) * delta.ad_bc;
    H[14 * n + 16] = H[16 * n + 14] = H14_16;

    // ========================================================================
    // H[14][17]: DDES1-DOSS_SPS1_1 coupling
    // ========================================================================
    double H14_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_d) * delta.ab_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n0_b * n0_c) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_a * n0_b) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n0_c * n0_d) * delta.ad_bc;
    H[14 * n + 17] = H[17 * n + 14] = H14_17;

    // ========================================================================
    // H[15][16]: DDES2-DOSS_SPS1_0 coupling
    // ========================================================================
    double H15_16 = -0.5 * std::sqrt(n1_a * n1_c) * delta.ab_cd
                   - 0.5 * std::sqrt(n1_b * n1_d) * delta.ab_cd
                   + std::sqrt(n1_a * n1_b) * delta.ac_bd
                   + std::sqrt(n1_c * n1_d) * delta.ac_bd
                   - 0.5 * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   - 0.5 * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[15 * n + 16] = H[16 * n + 15] = H15_16;

    // ========================================================================
    // H[15][17]: DDES2-DOSS_SPS1_1 coupling
    // ========================================================================
    double H15_17 = -(std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ab_cd
                   - (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ab_cd
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_b) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_a * n1_c) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_b * n1_d) * delta.ad_bc
                   + (std::sqrt(3.0) / 2.0) * std::sqrt(n1_c * n1_d) * delta.ad_bc;
    H[15 * n + 17] = H[17 * n + 15] = H15_17;

    // ========================================================================
    // H[16][17]: DOSS_SPS1_0-DOSS_SPS1_1 coupling
    // ========================================================================
    double H16_17 = (std::sqrt(3.0) / 2.0) * E_micro[13]
                   - (std::sqrt(3.0) / 2.0) * E_micro[9];
    H[16 * n + 17] = H[17 * n + 16] = H16_17;
}

// ============================================================================
// H_kl^scaled = p1 * H_kl^bare * exp(-p2*(Ek-El)^4)
// ============================================================================

std::vector<std::pair<int,int>> REKS44_Scheme1_Spin0_18SI::get_b50_element_pairs() const {
    // 18SI indices: 0=PPS1, 1=OSS1, 2=OSS2, 3=PPS2, 4=OSS3, 5=OSS4, 6=DES1
    //              7=DES2, 8=DES3, 9=DES4, 10=OSS_DES1, 11=OSS_DES2
    //              12=OSS_DES3, 13=OSS_DES4, 14=DDES1, 15=DDES2
    //              16=DOSS_SPS1_0, 17=DOSS_SPS1_1
    //
    // These H[i,j] use 4-index ERIs instead of elements of XC kernel:
    return {
        {0, 16}, {0, 17},   // PPS1 - DOSS_SPS1_0, DOSS_SPS1_1
        {1, 2}, {1, 10},   // OSS1 - OSS2, OSS_DES1
        {2, 11},   // OSS2 - OSS_DES2
        {3, 16}, {3, 17},   // PPS2 - DOSS_SPS1_0, DOSS_SPS1_1
        {4, 5}, {4, 12},   // OSS3 - OSS4, OSS_DES3
        {5, 13},   // OSS4 - OSS_DES4
        {6, 16}, {6, 17},   // DES1 - DOSS_SPS1_0, DOSS_SPS1_1
        {7, 16}, {7, 17},   // DES2 - DOSS_SPS1_0, DOSS_SPS1_1
        {8, 16}, {8, 17},   // DES3 - DOSS_SPS1_0, DOSS_SPS1_1
        {9, 16}, {9, 17},   // DES4 - DOSS_SPS1_0, DOSS_SPS1_1
        {10, 11},   // OSS_DES1 - OSS_DES2
        {12, 13},   // OSS_DES3 - OSS_DES4
        {14, 16}, {14, 17},   // DDES1 - DOSS_SPS1_0, DOSS_SPS1_1
        {15, 16}, {15, 17}   // DDES2 - DOSS_SPS1_0, DOSS_SPS1_1
    };
}

// ============================================================================
// Active orbital pairs (k,l) for which compute_active_mo_eri must build
// a rank-1 J slot. Read by REKS::compute_si() prior to compute_deltas.
// ============================================================================

std::vector<std::pair<int,int>> REKS44_Scheme1_Spin0_18SI::get_active_eri_pairs() const {
    // pairs: b-c, b-d, c-d
    return {{1, 2}, {1, 3}, {2, 3}};
}

// ============================================================================
// Diabatic 1-RDM (off-diagonal blocks)
// ============================================================================

void REKS44_Scheme1_Spin0_18SI::fill_diabatic_RDM(
    std::vector<double>& rho, int n_si, int n_active) const {

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[0].fon_q;
    double n0_d = n_geminals_[1].fon_q;
    double n1_a = n_geminals_[2].fon_p;
    double n1_b = n_geminals_[3].fon_p;
    double n1_c = n_geminals_[3].fon_q;
    double n1_d = n_geminals_[2].fon_q;

    // OSS-layer FONs, scheme 0 (main)
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[0].fon_q;
    double m0_d = m_geminals_[1].fon_q;

    // OSS-layer FONs, scheme 1 (inter-pair)
    double m1_a = m_geminals_[2].fon_p;
    double m1_b = m_geminals_[3].fon_p;
    double m1_c = m_geminals_[3].fon_q;
    double m1_d = m_geminals_[2].fon_q;

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS1] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d);
        rho[((0 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 0) * n_active + 0) * n_active + 2] += t;
        rho[((0 * n_si + 1) * n_active + 2) * n_active + 0] += t;
        rho[((1 * n_si + 0) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d);
        rho[((0 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 0) * n_active + 1) * n_active + 3] += t;
        rho[((0 * n_si + 2) * n_active + 3) * n_active + 1] += t;
        rho[((2 * n_si + 0) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, PPS2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b);
        rho[((0 * n_si + 3) * n_active + 0) * n_active + 0] += t;
        rho[((3 * n_si + 0) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b);
        rho[((0 * n_si + 3) * n_active + 1) * n_active + 1] += t;
        rho[((3 * n_si + 0) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((0 * n_si + 3) * n_active + 2) * n_active + 2] += t;
        rho[((3 * n_si + 0) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((0 * n_si + 3) * n_active + 3) * n_active + 3] += t;
        rho[((3 * n_si + 0) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS3] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d);
        rho[((0 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 0) * n_active + 0) * n_active + 3] += t;
        rho[((0 * n_si + 4) * n_active + 3) * n_active + 0] += t;
        rho[((4 * n_si + 0) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS4] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d);
        rho[((0 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 0) * n_active + 1) * n_active + 2] += t;
        rho[((0 * n_si + 5) * n_active + 2) * n_active + 1] += t;
        rho[((5 * n_si + 0) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, DES3] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d);
        rho[((0 * n_si + 8) * n_active + 0) * n_active + 0] += t;
        rho[((8 * n_si + 0) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d);
        rho[((0 * n_si + 8) * n_active + 1) * n_active + 1] += t;
        rho[((8 * n_si + 0) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((0 * n_si + 8) * n_active + 2) * n_active + 2] += t;
        rho[((8 * n_si + 0) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((0 * n_si + 8) * n_active + 3) * n_active + 3] += t;
        rho[((8 * n_si + 0) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, DES4] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c);
        rho[((0 * n_si + 9) * n_active + 0) * n_active + 0] += t;
        rho[((9 * n_si + 0) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c);
        rho[((0 * n_si + 9) * n_active + 1) * n_active + 1] += t;
        rho[((9 * n_si + 0) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((0 * n_si + 9) * n_active + 2) * n_active + 2] += t;
        rho[((9 * n_si + 0) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((0 * n_si + 9) * n_active + 3) * n_active + 3] += t;
        rho[((9 * n_si + 0) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d);
        rho[((0 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 0) * n_active + 1) * n_active + 3] += t;
        rho[((0 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 0) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c);
        rho[((0 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 0) * n_active + 0) * n_active + 2] += t;
        rho[((0 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 0) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b);
        rho[((0 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 0) * n_active + 1) * n_active + 2] += t;
        rho[((0 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 0) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b);
        rho[((0 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 0) * n_active + 0) * n_active + 3] += t;
        rho[((0 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 0) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS1, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d);
        rho[((0 * n_si + 15) * n_active + 0) * n_active + 0] += t;
        rho[((15 * n_si + 0) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d);
        rho[((0 * n_si + 15) * n_active + 1) * n_active + 1] += t;
        rho[((15 * n_si + 0) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((0 * n_si + 15) * n_active + 2) * n_active + 2] += t;
        rho[((15 * n_si + 0) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((0 * n_si + 15) * n_active + 3) * n_active + 3] += t;
        rho[((15 * n_si + 0) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, PPS2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d);
        rho[((1 * n_si + 3) * n_active + 0) * n_active + 2] += t;
        rho[((3 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 3) * n_active + 2) * n_active + 0] += t;
        rho[((3 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_b)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_c);
        rho[((1 * n_si + 4) * n_active + 2) * n_active + 3] += t;
        rho[((4 * n_si + 1) * n_active + 2) * n_active + 3] += t;
        rho[((1 * n_si + 4) * n_active + 3) * n_active + 2] += t;
        rho[((4 * n_si + 1) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS4] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_a)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_d);
        rho[((1 * n_si + 5) * n_active + 0) * n_active + 1] += t;
        rho[((5 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 5) * n_active + 1) * n_active + 0] += t;
        rho[((5 * n_si + 1) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES1] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d);
        rho[((1 * n_si + 6) * n_active + 0) * n_active + 2] += t;
        rho[((6 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 6) * n_active + 2) * n_active + 0] += t;
        rho[((6 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d)
                   - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c);
        rho[((1 * n_si + 7) * n_active + 0) * n_active + 2] += t;
        rho[((7 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 7) * n_active + 2) * n_active + 0] += t;
        rho[((7 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES3] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c);
        rho[((1 * n_si + 8) * n_active + 0) * n_active + 2] += t;
        rho[((8 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 8) * n_active + 2) * n_active + 0] += t;
        rho[((8 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DES4] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d);
        rho[((1 * n_si + 9) * n_active + 0) * n_active + 2] += t;
        rho[((9 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 9) * n_active + 2) * n_active + 0] += t;
        rho[((9 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (b, b)
        double t = f_interp(m0_b * m0_d);
        rho[((1 * n_si + 11) * n_active + 1) * n_active + 1] += t;
        rho[((11 * n_si + 1) * n_active + 1) * n_active + 1] += t;
    }
    {   // (d, d)
        double t = -f_interp(m0_b * m0_d);
        rho[((1 * n_si + 11) * n_active + 3) * n_active + 3] += t;
        rho[((11 * n_si + 1) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_a);
        rho[((1 * n_si + 12) * n_active + 0) * n_active + 1] += t;
        rho[((12 * n_si + 1) * n_active + 0) * n_active + 1] += t;
        rho[((1 * n_si + 12) * n_active + 1) * n_active + 0] += t;
        rho[((12 * n_si + 1) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_b);
        rho[((1 * n_si + 13) * n_active + 2) * n_active + 3] += t;
        rho[((13 * n_si + 1) * n_active + 2) * n_active + 3] += t;
        rho[((1 * n_si + 13) * n_active + 3) * n_active + 2] += t;
        rho[((13 * n_si + 1) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c);
        rho[((1 * n_si + 14) * n_active + 0) * n_active + 2] += t;
        rho[((14 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 14) * n_active + 2) * n_active + 0] += t;
        rho[((14 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b);
        rho[((1 * n_si + 15) * n_active + 0) * n_active + 2] += t;
        rho[((15 * n_si + 1) * n_active + 0) * n_active + 2] += t;
        rho[((1 * n_si + 15) * n_active + 2) * n_active + 0] += t;
        rho[((15 * n_si + 1) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS1, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.5 * std::sqrt(m0_b)
                   - 0.5 * std::sqrt(m0_d);
        rho[((1 * n_si + 16) * n_active + 1) * n_active + 3] += t;
        rho[((16 * n_si + 1) * n_active + 1) * n_active + 3] += t;
        rho[((1 * n_si + 16) * n_active + 3) * n_active + 1] += t;
        rho[((16 * n_si + 1) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, PPS2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d);
        rho[((2 * n_si + 3) * n_active + 1) * n_active + 3] += t;
        rho[((3 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 3) * n_active + 3) * n_active + 1] += t;
        rho[((3 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS3] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_b)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_c);
        rho[((2 * n_si + 4) * n_active + 0) * n_active + 1] += t;
        rho[((4 * n_si + 2) * n_active + 0) * n_active + 1] += t;
        rho[((2 * n_si + 4) * n_active + 1) * n_active + 0] += t;
        rho[((4 * n_si + 2) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS4] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_a)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_d);
        rho[((2 * n_si + 5) * n_active + 2) * n_active + 3] += t;
        rho[((5 * n_si + 2) * n_active + 2) * n_active + 3] += t;
        rho[((2 * n_si + 5) * n_active + 3) * n_active + 2] += t;
        rho[((5 * n_si + 2) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c)
                   - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d);
        rho[((2 * n_si + 6) * n_active + 1) * n_active + 3] += t;
        rho[((6 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 6) * n_active + 3) * n_active + 1] += t;
        rho[((6 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d);
        rho[((2 * n_si + 7) * n_active + 1) * n_active + 3] += t;
        rho[((7 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 7) * n_active + 3) * n_active + 1] += t;
        rho[((7 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES3] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c);
        rho[((2 * n_si + 8) * n_active + 1) * n_active + 3] += t;
        rho[((8 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 8) * n_active + 3) * n_active + 1] += t;
        rho[((8 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DES4] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d);
        rho[((2 * n_si + 9) * n_active + 1) * n_active + 3] += t;
        rho[((9 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 9) * n_active + 3) * n_active + 1] += t;
        rho[((9 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = f_interp(m0_a * m0_c);
        rho[((2 * n_si + 10) * n_active + 0) * n_active + 0] += t;
        rho[((10 * n_si + 2) * n_active + 0) * n_active + 0] += t;
    }
    {   // (c, c)
        double t = -f_interp(m0_a * m0_c);
        rho[((2 * n_si + 10) * n_active + 2) * n_active + 2] += t;
        rho[((10 * n_si + 2) * n_active + 2) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_a);
        rho[((2 * n_si + 12) * n_active + 2) * n_active + 3] += t;
        rho[((12 * n_si + 2) * n_active + 2) * n_active + 3] += t;
        rho[((2 * n_si + 12) * n_active + 3) * n_active + 2] += t;
        rho[((12 * n_si + 2) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_c)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_b);
        rho[((2 * n_si + 13) * n_active + 0) * n_active + 1] += t;
        rho[((13 * n_si + 2) * n_active + 0) * n_active + 1] += t;
        rho[((2 * n_si + 13) * n_active + 1) * n_active + 0] += t;
        rho[((13 * n_si + 2) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DDES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d);
        rho[((2 * n_si + 14) * n_active + 1) * n_active + 3] += t;
        rho[((14 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 14) * n_active + 3) * n_active + 1] += t;
        rho[((14 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DDES2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b);
        rho[((2 * n_si + 15) * n_active + 1) * n_active + 3] += t;
        rho[((15 * n_si + 2) * n_active + 1) * n_active + 3] += t;
        rho[((2 * n_si + 15) * n_active + 3) * n_active + 1] += t;
        rho[((15 * n_si + 2) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS2, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.5 * std::sqrt(m0_a)
                   - 0.5 * std::sqrt(m0_c);
        rho[((2 * n_si + 16) * n_active + 0) * n_active + 2] += t;
        rho[((16 * n_si + 2) * n_active + 0) * n_active + 2] += t;
        rho[((2 * n_si + 16) * n_active + 2) * n_active + 0] += t;
        rho[((16 * n_si + 2) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS3] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 3) * n_active + 0) * n_active + 3] += t;
        rho[((3 * n_si + 4) * n_active + 3) * n_active + 0] += t;
        rho[((4 * n_si + 3) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS4] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 3) * n_active + 1) * n_active + 2] += t;
        rho[((3 * n_si + 5) * n_active + 2) * n_active + 1] += t;
        rho[((5 * n_si + 3) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, DES1] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 6) * n_active + 0) * n_active + 0] += t;
        rho[((6 * n_si + 3) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 6) * n_active + 1) * n_active + 1] += t;
        rho[((6 * n_si + 3) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 6) * n_active + 2) * n_active + 2] += t;
        rho[((6 * n_si + 3) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 6) * n_active + 3) * n_active + 3] += t;
        rho[((6 * n_si + 3) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, DES2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 7) * n_active + 0) * n_active + 0] += t;
        rho[((7 * n_si + 3) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 7) * n_active + 1) * n_active + 1] += t;
        rho[((7 * n_si + 3) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 7) * n_active + 2) * n_active + 2] += t;
        rho[((7 * n_si + 3) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 7) * n_active + 3) * n_active + 3] += t;
        rho[((7 * n_si + 3) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 3) * n_active + 1) * n_active + 3] += t;
        rho[((3 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 3) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 3) * n_active + 0) * n_active + 2] += t;
        rho[((3 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 3) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c);
        rho[((3 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 3) * n_active + 1) * n_active + 2] += t;
        rho[((3 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 3) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d);
        rho[((3 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 3) * n_active + 0) * n_active + 3] += t;
        rho[((3 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 3) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[PPS2, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 14) * n_active + 0) * n_active + 0] += t;
        rho[((14 * n_si + 3) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((3 * n_si + 14) * n_active + 1) * n_active + 1] += t;
        rho[((14 * n_si + 3) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 14) * n_active + 2) * n_active + 2] += t;
        rho[((14 * n_si + 3) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d);
        rho[((3 * n_si + 14) * n_active + 3) * n_active + 3] += t;
        rho[((14 * n_si + 3) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d);
        rho[((4 * n_si + 6) * n_active + 0) * n_active + 3] += t;
        rho[((6 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 6) * n_active + 3) * n_active + 0] += t;
        rho[((6 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES2] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c);
        rho[((4 * n_si + 7) * n_active + 0) * n_active + 3] += t;
        rho[((7 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 7) * n_active + 3) * n_active + 0] += t;
        rho[((7 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES3] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d);
        rho[((4 * n_si + 8) * n_active + 0) * n_active + 3] += t;
        rho[((8 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 8) * n_active + 3) * n_active + 0] += t;
        rho[((8 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c)
                   - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d);
        rho[((4 * n_si + 9) * n_active + 0) * n_active + 3] += t;
        rho[((9 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 9) * n_active + 3) * n_active + 0] += t;
        rho[((9 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_c)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_b);
        rho[((4 * n_si + 10) * n_active + 0) * n_active + 1] += t;
        rho[((10 * n_si + 4) * n_active + 0) * n_active + 1] += t;
        rho[((4 * n_si + 10) * n_active + 1) * n_active + 0] += t;
        rho[((10 * n_si + 4) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_b);
        rho[((4 * n_si + 11) * n_active + 2) * n_active + 3] += t;
        rho[((11 * n_si + 4) * n_active + 2) * n_active + 3] += t;
        rho[((4 * n_si + 11) * n_active + 3) * n_active + 2] += t;
        rho[((11 * n_si + 4) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (b, b)
        double t = f_interp(m1_b * m1_c);
        rho[((4 * n_si + 13) * n_active + 1) * n_active + 1] += t;
        rho[((13 * n_si + 4) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -f_interp(m1_b * m1_c);
        rho[((4 * n_si + 13) * n_active + 2) * n_active + 2] += t;
        rho[((13 * n_si + 4) * n_active + 2) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_b);
        rho[((4 * n_si + 14) * n_active + 0) * n_active + 3] += t;
        rho[((14 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 14) * n_active + 3) * n_active + 0] += t;
        rho[((14 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d);
        rho[((4 * n_si + 15) * n_active + 0) * n_active + 3] += t;
        rho[((15 * n_si + 4) * n_active + 0) * n_active + 3] += t;
        rho[((4 * n_si + 15) * n_active + 3) * n_active + 0] += t;
        rho[((15 * n_si + 4) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_b)
                   + 0.25 * std::sqrt(m1_c);
        rho[((4 * n_si + 16) * n_active + 1) * n_active + 2] += t;
        rho[((16 * n_si + 4) * n_active + 1) * n_active + 2] += t;
        rho[((4 * n_si + 16) * n_active + 2) * n_active + 1] += t;
        rho[((16 * n_si + 4) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS3, DOSS_SPS1_1] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.433012701892219 * std::sqrt(m1_b)
                   - 0.433012701892219 * std::sqrt(m1_c);
        rho[((4 * n_si + 17) * n_active + 1) * n_active + 2] += t;
        rho[((17 * n_si + 4) * n_active + 1) * n_active + 2] += t;
        rho[((4 * n_si + 17) * n_active + 2) * n_active + 1] += t;
        rho[((17 * n_si + 4) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES1] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d);
        rho[((5 * n_si + 6) * n_active + 1) * n_active + 2] += t;
        rho[((6 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 6) * n_active + 2) * n_active + 1] += t;
        rho[((6 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES2] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c);
        rho[((5 * n_si + 7) * n_active + 1) * n_active + 2] += t;
        rho[((7 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 7) * n_active + 2) * n_active + 1] += t;
        rho[((7 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d)
                   - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c);
        rho[((5 * n_si + 8) * n_active + 1) * n_active + 2] += t;
        rho[((8 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 8) * n_active + 2) * n_active + 1] += t;
        rho[((8 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DES4] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d);
        rho[((5 * n_si + 9) * n_active + 1) * n_active + 2] += t;
        rho[((9 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 9) * n_active + 2) * n_active + 1] += t;
        rho[((9 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_a);
        rho[((5 * n_si + 10) * n_active + 2) * n_active + 3] += t;
        rho[((10 * n_si + 5) * n_active + 2) * n_active + 3] += t;
        rho[((5 * n_si + 10) * n_active + 3) * n_active + 2] += t;
        rho[((10 * n_si + 5) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_a);
        rho[((5 * n_si + 11) * n_active + 0) * n_active + 1] += t;
        rho[((11 * n_si + 5) * n_active + 0) * n_active + 1] += t;
        rho[((5 * n_si + 11) * n_active + 1) * n_active + 0] += t;
        rho[((11 * n_si + 5) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = f_interp(m1_a * m1_d);
        rho[((5 * n_si + 12) * n_active + 0) * n_active + 0] += t;
        rho[((12 * n_si + 5) * n_active + 0) * n_active + 0] += t;
    }
    {   // (d, d)
        double t = -f_interp(m1_a * m1_d);
        rho[((5 * n_si + 12) * n_active + 3) * n_active + 3] += t;
        rho[((12 * n_si + 5) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DDES1] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_c * n0_d)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_b);
        rho[((5 * n_si + 14) * n_active + 1) * n_active + 2] += t;
        rho[((14 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 14) * n_active + 2) * n_active + 1] += t;
        rho[((14 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DDES2] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c);
        rho[((5 * n_si + 15) * n_active + 1) * n_active + 2] += t;
        rho[((15 * n_si + 5) * n_active + 1) * n_active + 2] += t;
        rho[((5 * n_si + 15) * n_active + 2) * n_active + 1] += t;
        rho[((15 * n_si + 5) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_a)
                   + 0.25 * std::sqrt(m1_d);
        rho[((5 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 5) * n_active + 0) * n_active + 3] += t;
        rho[((5 * n_si + 16) * n_active + 3) * n_active + 0] += t;
        rho[((16 * n_si + 5) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS4, DOSS_SPS1_1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.433012701892219 * std::sqrt(m1_a)
                   - 0.433012701892219 * std::sqrt(m1_d);
        rho[((5 * n_si + 17) * n_active + 0) * n_active + 3] += t;
        rho[((17 * n_si + 5) * n_active + 0) * n_active + 3] += t;
        rho[((5 * n_si + 17) * n_active + 3) * n_active + 0] += t;
        rho[((17 * n_si + 5) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, DES3] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
        rho[((6 * n_si + 8) * n_active + 0) * n_active + 0] += t;
        rho[((8 * n_si + 6) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
        rho[((6 * n_si + 8) * n_active + 1) * n_active + 1] += t;
        rho[((8 * n_si + 6) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((6 * n_si + 8) * n_active + 2) * n_active + 2] += t;
        rho[((8 * n_si + 6) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((6 * n_si + 8) * n_active + 3) * n_active + 3] += t;
        rho[((8 * n_si + 6) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, DES4] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
        rho[((6 * n_si + 9) * n_active + 0) * n_active + 0] += t;
        rho[((9 * n_si + 6) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
        rho[((6 * n_si + 9) * n_active + 1) * n_active + 1] += t;
        rho[((9 * n_si + 6) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((6 * n_si + 9) * n_active + 2) * n_active + 2] += t;
        rho[((9 * n_si + 6) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((6 * n_si + 9) * n_active + 3) * n_active + 3] += t;
        rho[((9 * n_si + 6) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d);
        rho[((6 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 6) * n_active + 1) * n_active + 3] += t;
        rho[((6 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 6) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_d)
                   - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_b * n0_c);
        rho[((6 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 6) * n_active + 0) * n_active + 2] += t;
        rho[((6 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 6) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_b * n0_c);
        rho[((6 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 6) * n_active + 1) * n_active + 2] += t;
        rho[((6 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 6) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_b * n0_c);
        rho[((6 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 6) * n_active + 0) * n_active + 3] += t;
        rho[((6 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 6) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES1, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
        rho[((6 * n_si + 15) * n_active + 0) * n_active + 0] += t;
        rho[((15 * n_si + 6) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
        rho[((6 * n_si + 15) * n_active + 1) * n_active + 1] += t;
        rho[((15 * n_si + 6) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((6 * n_si + 15) * n_active + 2) * n_active + 2] += t;
        rho[((15 * n_si + 6) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b);
        rho[((6 * n_si + 15) * n_active + 3) * n_active + 3] += t;
        rho[((15 * n_si + 6) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, DES3] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((7 * n_si + 8) * n_active + 0) * n_active + 0] += t;
        rho[((8 * n_si + 7) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((7 * n_si + 8) * n_active + 1) * n_active + 1] += t;
        rho[((8 * n_si + 7) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
        rho[((7 * n_si + 8) * n_active + 2) * n_active + 2] += t;
        rho[((8 * n_si + 7) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
        rho[((7 * n_si + 8) * n_active + 3) * n_active + 3] += t;
        rho[((8 * n_si + 7) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, DES4] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((7 * n_si + 9) * n_active + 0) * n_active + 0] += t;
        rho[((9 * n_si + 7) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((7 * n_si + 9) * n_active + 1) * n_active + 1] += t;
        rho[((9 * n_si + 7) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
        rho[((7 * n_si + 9) * n_active + 2) * n_active + 2] += t;
        rho[((9 * n_si + 7) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
        rho[((7 * n_si + 9) * n_active + 3) * n_active + 3] += t;
        rho[((9 * n_si + 7) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n0_b * n0_c)
                   - 0.25 * std::sqrt(m0_a) * std::sqrt(n0_c * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_a * n0_d);
        rho[((7 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 7) * n_active + 1) * n_active + 3] += t;
        rho[((7 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 7) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b)
                   - 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d);
        rho[((7 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 7) * n_active + 0) * n_active + 2] += t;
        rho[((7 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 7) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_a * n0_d);
        rho[((7 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 7) * n_active + 1) * n_active + 2] += t;
        rho[((7 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 7) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_a * n0_d);
        rho[((7 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 7) * n_active + 0) * n_active + 3] += t;
        rho[((7 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 7) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES2, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((7 * n_si + 15) * n_active + 0) * n_active + 0] += t;
        rho[((15 * n_si + 7) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((7 * n_si + 15) * n_active + 1) * n_active + 1] += t;
        rho[((15 * n_si + 7) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
        rho[((7 * n_si + 15) * n_active + 2) * n_active + 2] += t;
        rho[((15 * n_si + 7) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
        rho[((7 * n_si + 15) * n_active + 3) * n_active + 3] += t;
        rho[((15 * n_si + 7) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES3, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_b * n1_d);
        rho[((8 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 8) * n_active + 1) * n_active + 3] += t;
        rho[((8 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 8) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES3, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_b * n1_d);
        rho[((8 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 8) * n_active + 0) * n_active + 2] += t;
        rho[((8 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 8) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES3, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d)
                   - 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d);
        rho[((8 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 8) * n_active + 1) * n_active + 2] += t;
        rho[((8 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 8) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES3, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_c)
                   - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_b * n1_d);
        rho[((8 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 8) * n_active + 0) * n_active + 3] += t;
        rho[((8 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 8) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES3, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((8 * n_si + 14) * n_active + 0) * n_active + 0] += t;
        rho[((14 * n_si + 8) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
        rho[((8 * n_si + 14) * n_active + 1) * n_active + 1] += t;
        rho[((14 * n_si + 8) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c);
        rho[((8 * n_si + 14) * n_active + 2) * n_active + 2] += t;
        rho[((14 * n_si + 8) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c);
        rho[((8 * n_si + 14) * n_active + 3) * n_active + 3] += t;
        rho[((14 * n_si + 8) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES4, OSS_DES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_a * n1_c);
        rho[((9 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 9) * n_active + 1) * n_active + 3] += t;
        rho[((9 * n_si + 10) * n_active + 3) * n_active + 1] += t;
        rho[((10 * n_si + 9) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES4, OSS_DES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_a * n1_c);
        rho[((9 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 9) * n_active + 0) * n_active + 2] += t;
        rho[((9 * n_si + 11) * n_active + 2) * n_active + 0] += t;
        rho[((11 * n_si + 9) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES4, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_a) * std::sqrt(n1_b * n1_d)
                   - 0.25 * std::sqrt(m1_a) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_a * n1_c);
        rho[((9 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 9) * n_active + 1) * n_active + 2] += t;
        rho[((9 * n_si + 12) * n_active + 2) * n_active + 1] += t;
        rho[((12 * n_si + 9) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES4, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b)
                   - 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c)
                   - 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d);
        rho[((9 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 9) * n_active + 0) * n_active + 3] += t;
        rho[((9 * n_si + 13) * n_active + 3) * n_active + 0] += t;
        rho[((13 * n_si + 9) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DES4, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((9 * n_si + 14) * n_active + 0) * n_active + 0] += t;
        rho[((14 * n_si + 9) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
        rho[((9 * n_si + 14) * n_active + 1) * n_active + 1] += t;
        rho[((14 * n_si + 9) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = -0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d);
        rho[((9 * n_si + 14) * n_active + 2) * n_active + 2] += t;
        rho[((14 * n_si + 9) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = -0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d);
        rho[((9 * n_si + 14) * n_active + 3) * n_active + 3] += t;
        rho[((14 * n_si + 9) * n_active + 3) * n_active + 3] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES1, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = -0.25 * std::sqrt(m0_a) * std::sqrt(m1_a)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(m1_d);
        rho[((10 * n_si + 12) * n_active + 2) * n_active + 3] += t;
        rho[((12 * n_si + 10) * n_active + 2) * n_active + 3] += t;
        rho[((10 * n_si + 12) * n_active + 3) * n_active + 2] += t;
        rho[((12 * n_si + 10) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES1, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(m1_b)
                   - 0.25 * std::sqrt(m0_c) * std::sqrt(m1_c);
        rho[((10 * n_si + 13) * n_active + 0) * n_active + 1] += t;
        rho[((13 * n_si + 10) * n_active + 0) * n_active + 1] += t;
        rho[((10 * n_si + 13) * n_active + 1) * n_active + 0] += t;
        rho[((13 * n_si + 10) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES1, DDES1] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_a) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n0_c * n0_d);
        rho[((10 * n_si + 14) * n_active + 1) * n_active + 3] += t;
        rho[((14 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 14) * n_active + 3) * n_active + 1] += t;
        rho[((14 * n_si + 10) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES1, DDES2] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.25 * std::sqrt(m0_a) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m0_c) * std::sqrt(n1_c * n1_d);
        rho[((10 * n_si + 15) * n_active + 1) * n_active + 3] += t;
        rho[((15 * n_si + 10) * n_active + 1) * n_active + 3] += t;
        rho[((10 * n_si + 15) * n_active + 3) * n_active + 1] += t;
        rho[((15 * n_si + 10) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES1, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.5 * std::sqrt(m0_a)
                   + 0.5 * std::sqrt(m0_c);
        rho[((10 * n_si + 16) * n_active + 0) * n_active + 2] += t;
        rho[((16 * n_si + 10) * n_active + 0) * n_active + 2] += t;
        rho[((10 * n_si + 16) * n_active + 2) * n_active + 0] += t;
        rho[((16 * n_si + 10) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES2, OSS_DES3] block
    // ------------------------------------------------------------------
    {   // (a, b)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(m1_a)
                   - 0.25 * std::sqrt(m0_d) * std::sqrt(m1_d);
        rho[((11 * n_si + 12) * n_active + 0) * n_active + 1] += t;
        rho[((12 * n_si + 11) * n_active + 0) * n_active + 1] += t;
        rho[((11 * n_si + 12) * n_active + 1) * n_active + 0] += t;
        rho[((12 * n_si + 11) * n_active + 1) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES2, OSS_DES4] block
    // ------------------------------------------------------------------
    {   // (c, d)
        double t = -0.25 * std::sqrt(m0_b) * std::sqrt(m1_b)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(m1_c);
        rho[((11 * n_si + 13) * n_active + 2) * n_active + 3] += t;
        rho[((13 * n_si + 11) * n_active + 2) * n_active + 3] += t;
        rho[((11 * n_si + 13) * n_active + 3) * n_active + 2] += t;
        rho[((13 * n_si + 11) * n_active + 3) * n_active + 2] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES2, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m0_b) * std::sqrt(n0_b * n0_c)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_a * n0_d)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n0_c * n0_d);
        rho[((11 * n_si + 14) * n_active + 0) * n_active + 2] += t;
        rho[((14 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 14) * n_active + 2) * n_active + 0] += t;
        rho[((14 * n_si + 11) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES2, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, c)
        double t = 0.25 * std::sqrt(m0_b) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m0_d) * std::sqrt(n1_c * n1_d);
        rho[((11 * n_si + 15) * n_active + 0) * n_active + 2] += t;
        rho[((15 * n_si + 11) * n_active + 0) * n_active + 2] += t;
        rho[((11 * n_si + 15) * n_active + 2) * n_active + 0] += t;
        rho[((15 * n_si + 11) * n_active + 2) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES2, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (b, d)
        double t = 0.5 * std::sqrt(m0_b)
                   + 0.5 * std::sqrt(m0_d);
        rho[((11 * n_si + 16) * n_active + 1) * n_active + 3] += t;
        rho[((16 * n_si + 11) * n_active + 1) * n_active + 3] += t;
        rho[((11 * n_si + 16) * n_active + 3) * n_active + 1] += t;
        rho[((16 * n_si + 11) * n_active + 3) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES3, DDES1] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n0_c * n0_d);
        rho[((12 * n_si + 14) * n_active + 1) * n_active + 2] += t;
        rho[((14 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 14) * n_active + 2) * n_active + 1] += t;
        rho[((14 * n_si + 12) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES3, DDES2] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_a) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_d) * std::sqrt(n1_c * n1_d);
        rho[((12 * n_si + 15) * n_active + 1) * n_active + 2] += t;
        rho[((15 * n_si + 12) * n_active + 1) * n_active + 2] += t;
        rho[((12 * n_si + 15) * n_active + 2) * n_active + 1] += t;
        rho[((15 * n_si + 12) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES3, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = -0.25 * std::sqrt(m1_a)
                   - 0.25 * std::sqrt(m1_d);
        rho[((12 * n_si + 16) * n_active + 0) * n_active + 3] += t;
        rho[((16 * n_si + 12) * n_active + 0) * n_active + 3] += t;
        rho[((12 * n_si + 16) * n_active + 3) * n_active + 0] += t;
        rho[((16 * n_si + 12) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES3, DOSS_SPS1_1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.433012701892219 * std::sqrt(m1_a)
                   + 0.433012701892219 * std::sqrt(m1_d);
        rho[((12 * n_si + 17) * n_active + 0) * n_active + 3] += t;
        rho[((17 * n_si + 12) * n_active + 0) * n_active + 3] += t;
        rho[((12 * n_si + 17) * n_active + 3) * n_active + 0] += t;
        rho[((17 * n_si + 12) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES4, DDES1] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n0_a * n0_b)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n0_c * n0_d);
        rho[((13 * n_si + 14) * n_active + 0) * n_active + 3] += t;
        rho[((14 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 14) * n_active + 3) * n_active + 0] += t;
        rho[((14 * n_si + 13) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES4, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, d)
        double t = 0.25 * std::sqrt(m1_b) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(m1_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(m1_c) * std::sqrt(n1_c * n1_d);
        rho[((13 * n_si + 15) * n_active + 0) * n_active + 3] += t;
        rho[((15 * n_si + 13) * n_active + 0) * n_active + 3] += t;
        rho[((13 * n_si + 15) * n_active + 3) * n_active + 0] += t;
        rho[((15 * n_si + 13) * n_active + 3) * n_active + 0] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES4, DOSS_SPS1_0] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = -0.25 * std::sqrt(m1_b)
                   - 0.25 * std::sqrt(m1_c);
        rho[((13 * n_si + 16) * n_active + 1) * n_active + 2] += t;
        rho[((16 * n_si + 13) * n_active + 1) * n_active + 2] += t;
        rho[((13 * n_si + 16) * n_active + 2) * n_active + 1] += t;
        rho[((16 * n_si + 13) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[OSS_DES4, DOSS_SPS1_1] block
    // ------------------------------------------------------------------
    {   // (b, c)
        double t = 0.433012701892219 * std::sqrt(m1_b)
                   + 0.433012701892219 * std::sqrt(m1_c);
        rho[((13 * n_si + 17) * n_active + 1) * n_active + 2] += t;
        rho[((17 * n_si + 13) * n_active + 1) * n_active + 2] += t;
        rho[((13 * n_si + 17) * n_active + 2) * n_active + 1] += t;
        rho[((17 * n_si + 13) * n_active + 2) * n_active + 1] += t;
    }

    // ------------------------------------------------------------------
    // rho^[DDES1, DDES2] block
    // ------------------------------------------------------------------
    {   // (a, a)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((14 * n_si + 15) * n_active + 0) * n_active + 0] += t;
        rho[((15 * n_si + 14) * n_active + 0) * n_active + 0] += t;
    }
    {   // (b, b)
        double t = 0.5 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
        rho[((14 * n_si + 15) * n_active + 1) * n_active + 1] += t;
        rho[((15 * n_si + 14) * n_active + 1) * n_active + 1] += t;
    }
    {   // (c, c)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b);
        rho[((14 * n_si + 15) * n_active + 2) * n_active + 2] += t;
        rho[((15 * n_si + 14) * n_active + 2) * n_active + 2] += t;
    }
    {   // (d, d)
        double t = 0.5 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b);
        rho[((14 * n_si + 15) * n_active + 3) * n_active + 3] += t;
        rho[((15 * n_si + 14) * n_active + 3) * n_active + 3] += t;
    }

}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS44_Scheme1_Spin0_18SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS-layer FONs (n_geminals_)
    double n0_a = n_geminals_[0].fon_p;
    double n0_b = n_geminals_[1].fon_p;
    double n0_c = n_geminals_[0].fon_q;
    double n0_d = n_geminals_[1].fon_q;
    double n1_a = n_geminals_[2].fon_p;
    double n1_b = n_geminals_[3].fon_p;
    double n1_c = n_geminals_[3].fon_q;
    double n1_d = n_geminals_[2].fon_q;

    // ''OSS'' fractional occupation numbers
    double m0_a = m_geminals_[0].fon_p;
    double m0_b = m_geminals_[1].fon_p;
    double m0_c = m_geminals_[0].fon_q;
    double m0_d = m_geminals_[1].fon_q;
    double m1_a = m_geminals_[2].fon_p;
    double m1_b = m_geminals_[3].fon_p;
    double m1_c = m_geminals_[3].fon_q;
    double m1_d = m_geminals_[2].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.25 * n0_a * n0_b
                    + 0.25 * n0_a * n0_d
                    + 0.25 * n0_b * n0_c
                    + 0.25 * n0_c * n0_d;
    S[0 * n + 0] = diag_0;
    // S[0][3]: PPS1-PPS2
    double S0_3 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b)
                  + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
    S[0 * n + 3] = S[3 * n + 0] = S0_3;
    // S[0][8]: PPS1-DES3
    double S0_8 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d)
                  - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
    S[0 * n + 8] = S[8 * n + 0] = S0_8;
    // S[0][9]: PPS1-DES4
    double S0_9 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c)
                  - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
    S[0 * n + 9] = S[9 * n + 0] = S0_9;
    // S[0][15]: PPS1-DDES2
    double S0_15 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
    S[0 * n + 15] = S[15 * n + 0] = S0_15;
    // S[1][1]: OSS1
    double diag_1 = 0.5 * m0_b
                    + 0.5 * m0_d;
    S[1 * n + 1] = diag_1;
    // S[2][2]: OSS2
    double diag_2 = 0.5 * m0_a
                    + 0.5 * m0_c;
    S[2 * n + 2] = diag_2;
    // S[3][3]: PPS2
    double diag_3 = 0.25 * n1_a * n1_b
                    + 0.25 * n1_a * n1_c
                    + 0.25 * n1_b * n1_d
                    + 0.25 * n1_c * n1_d;
    S[3 * n + 3] = diag_3;
    // S[3][6]: PPS2-DES1
    double S3_6 = -0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d)
                  + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
    S[3 * n + 6] = S[6 * n + 3] = S3_6;
    // S[3][7]: PPS2-DES2
    double S3_7 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b)
                  - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
    S[3 * n + 7] = S[7 * n + 3] = S3_7;
    // S[3][14]: PPS2-DDES1
    double S3_14 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_c * n1_d)
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_b);
    S[3 * n + 14] = S[14 * n + 3] = S3_14;
    // S[4][4]: OSS3
    double diag_4 = 0.5 * m1_b
                    + 0.5 * m1_c;
    S[4 * n + 4] = diag_4;
    // S[5][5]: OSS4
    double diag_5 = 0.5 * m1_a
                    + 0.5 * m1_d;
    S[5 * n + 5] = diag_5;
    // S[6][6]: DES1
    double diag_6 = 0.25 * n0_a * n0_b
                    + 0.25 * n0_a * n0_d
                    + 0.25 * n0_b * n0_c
                    + 0.25 * n0_c * n0_d;
    S[6 * n + 6] = diag_6;
    // S[6][8]: DES1-DES3
    double S6_8 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c)
                  + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
    S[6 * n + 8] = S[8 * n + 6] = S6_8;
    // S[6][9]: DES1-DES4
    double S6_9 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d)
                  + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
    S[6 * n + 9] = S[9 * n + 6] = S6_9;
    // S[6][15]: DES1-DDES2
    double S6_15 = -0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_b)
                   + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_c * n1_d);
    S[6 * n + 15] = S[15 * n + 6] = S6_15;
    // S[7][7]: DES2
    double diag_7 = 0.25 * n0_a * n0_b
                    + 0.25 * n0_a * n0_d
                    + 0.25 * n0_b * n0_c
                    + 0.25 * n0_c * n0_d;
    S[7 * n + 7] = diag_7;
    // S[7][8]: DES2-DES3
    double S7_8 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_b * n1_d)
                  + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_c);
    S[7 * n + 8] = S[8 * n + 7] = S7_8;
    // S[7][9]: DES2-DES4
    double S7_9 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_a * n1_c)
                  + 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_b * n1_d);
    S[7 * n + 9] = S[9 * n + 7] = S7_9;
    // S[7][15]: DES2-DDES2
    double S7_15 = 0.25 * std::sqrt(n0_a * n0_d) * std::sqrt(n1_c * n1_d)
                   - 0.25 * std::sqrt(n0_b * n0_c) * std::sqrt(n1_a * n1_b);
    S[7 * n + 15] = S[15 * n + 7] = S7_15;
    // S[8][8]: DES3
    double diag_8 = 0.25 * n1_a * n1_b
                    + 0.25 * n1_a * n1_c
                    + 0.25 * n1_b * n1_d
                    + 0.25 * n1_c * n1_d;
    S[8 * n + 8] = diag_8;
    // S[8][14]: DES3-DDES1
    double S8_14 = -0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_c)
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_d);
    S[8 * n + 14] = S[14 * n + 8] = S8_14;
    // S[9][9]: DES4
    double diag_9 = 0.25 * n1_a * n1_b
                    + 0.25 * n1_a * n1_c
                    + 0.25 * n1_b * n1_d
                    + 0.25 * n1_c * n1_d;
    S[9 * n + 9] = diag_9;
    // S[9][14]: DES4-DDES1
    double S9_14 = -0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_d)
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_c);
    S[9 * n + 14] = S[14 * n + 9] = S9_14;
    // S[10][10]: OSS_DES1
    double diag_10 = 0.5 * m0_a
                     + 0.5 * m0_c;
    S[10 * n + 10] = diag_10;
    // S[11][11]: OSS_DES2
    double diag_11 = 0.5 * m0_b
                     + 0.5 * m0_d;
    S[11 * n + 11] = diag_11;
    // S[12][12]: OSS_DES3
    double diag_12 = 0.5 * m1_a
                     + 0.5 * m1_d;
    S[12 * n + 12] = diag_12;
    // S[13][13]: OSS_DES4
    double diag_13 = 0.5 * m1_b
                     + 0.5 * m1_c;
    S[13 * n + 13] = diag_13;
    // S[14][14]: DDES1
    double diag_14 = 0.25 * n0_a * n0_b
                     + 0.25 * n0_a * n0_d
                     + 0.25 * n0_b * n0_c
                     + 0.25 * n0_c * n0_d;
    S[14 * n + 14] = diag_14;
    // S[14][15]: DDES1-DDES2
    double S14_15 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b)
                    + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
    S[14 * n + 15] = S[15 * n + 14] = S14_15;
    // S[15][15]: DDES2
    double diag_15 = 0.25 * n1_a * n1_b
                     + 0.25 * n1_a * n1_c
                     + 0.25 * n1_b * n1_d
                     + 0.25 * n1_c * n1_d;
    S[15 * n + 15] = diag_15;
    // S[16][16]: DOSS_SPS1_0
    S[16 * n + 16] = 1.0;
    // S[17][17]: DOSS_SPS1_1
    S[17 * n + 17] = 1.0;
}

void REKS44_Scheme1_Spin0_18SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 18SI-3SA-REKS(4,4) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");
    print_microstate_energies(E_micro);

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS1 (Perfectly Paired Singlet) = %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_OSS1 (Open-Shell Singlet)       = %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);
    outfile->Printf("    E_OSS2 (Open-Shell Singlet)       = %20.12f Ha\n", si_result.hamiltonian[2 * n + 2]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_ac (a,c pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_bd (b,d pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_ad (a,d inter-pair)             = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_bc (b,c inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 18SI eigenvalues
    int n_print = std::min(18, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  18SI-3SA-REKS(4,4) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 2) {
        outfile->Printf("\n  Excitation Energies:\n");
        for (int i = 1; i < n_print && i < 4; ++i) {
            double exc_eV = (si_result.energies[i] - si_result.energies[0]) * 27.21138624598;
            outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                            i, si_result.energies[i] - si_result.energies[0], exc_eV);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
