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
 * @file reks44_scf.cc
 * @brief REKS(4,4) SCF: microstates, weights, weight derivatives, FON solvers
 */

#include "reks_active_space.h"
#include "reks_fon_solver.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS44Space::REKS44Space(double w_pps) {
    w_pps_ = w_pps;
    pairs_ = {GVBPair(0, 3, 1.0), GVBPair(1, 2, 1.0)};
    init_microstates();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS44Space::init_microstates() {
    microstates_.resize(37);

    // ========================================================================
    // SA microstates (L=0-17)
    // ========================================================================

    // --- Closed-shell (L=0-3) ---
    microstates_[0]  = Microstate({1, 1, 0, 0}, {1, 1, 0, 0});  // |a,a_,b,b_|
    microstates_[1]  = Microstate({1, 0, 1, 0}, {1, 0, 1, 0});  // |a,a_,c,c_|
    microstates_[2]  = Microstate({0, 1, 0, 1}, {0, 1, 0, 1});  // |b,b_,d,d_|
    microstates_[3]  = Microstate({0, 0, 1, 1}, {0, 0, 1, 1});  // |c,c_,d,d_|

    // --- (L=4-5) ---
    microstates_[4]  = Microstate({1, 1, 0, 0}, {1, 0, 1, 0});  // |a,a_,b,c_|
    microstates_[5]  = Microstate({1, 1, 1, 0}, {1, 0, 0, 0});  // |a,a_,b,c|

    // --- (L=6-7) ---
    microstates_[6]  = Microstate({1, 1, 0, 0}, {0, 1, 0, 1});  // |a,b,b_,d_|
    microstates_[7]  = Microstate({1, 1, 0, 1}, {0, 1, 0, 0});  // |a,b,b_,d|

    // --- (L=8-13) ---
    microstates_[8]  = Microstate({1, 1, 1, 0}, {0, 0, 0, 1});  // |a,b,c,d_|
    microstates_[9]  = Microstate({1, 1, 0, 0}, {0, 0, 1, 1});  // |a,b,c_,d_|
    microstates_[10] = Microstate({1, 1, 0, 1}, {0, 0, 1, 0});  // |a,b,c_,d|
    microstates_[11] = Microstate({1, 0, 1, 0}, {0, 1, 0, 1});  // |a,b_,c,d_|
    microstates_[12] = Microstate({1, 0, 1, 1}, {0, 1, 0, 0});  // |a,b_,c,d|
    microstates_[13] = Microstate({1, 0, 0, 0}, {0, 1, 1, 1});  // |a,b_,c_,d_|

    // --- (L=14-15) ---
    microstates_[14] = Microstate({1, 0, 1, 0}, {0, 0, 1, 1});  // |a,c,c_,d_|
    microstates_[15] = Microstate({1, 0, 1, 1}, {0, 0, 1, 0});  // |a,c,c_,d|

    // --- (L=16-17) ---
    microstates_[16] = Microstate({0, 1, 1, 1}, {0, 0, 0, 1});  // |b,c,d,d_|
    microstates_[17] = Microstate({0, 1, 0, 1}, {0, 0, 1, 1});  // |b,c_,d,d_|

    // ========================================================================
    // SI microstates (L=18-36)
    // ========================================================================

    microstates_[18] = Microstate({1, 0, 0, 1}, {1, 0, 0, 1});  // |a,a_,d,d_|
    microstates_[19] = Microstate({0, 1, 1, 0}, {0, 1, 1, 0});  // |b,b_,c,c_|
    microstates_[20] = Microstate({1, 1, 0, 0}, {1, 0, 0, 1});  // |a,a_,b,d_|
    microstates_[21] = Microstate({1, 1, 0, 1}, {1, 0, 0, 0});  // |a,a_,b,d|
    microstates_[22] = Microstate({1, 0, 1, 0}, {1, 0, 0, 1});  // |a,a_,c,d_|
    microstates_[23] = Microstate({1, 0, 1, 1}, {1, 0, 0, 0});  // |a,a_,c,d|
    microstates_[24] = Microstate({1, 1, 0, 0}, {0, 1, 1, 0});  // |a,b,b_,c_|
    microstates_[25] = Microstate({1, 1, 1, 0}, {0, 1, 0, 0});  // |a,b,b_,c|
    microstates_[26] = Microstate({1, 1, 1, 0}, {0, 0, 1, 0});  // |a,b,c,c_|
    microstates_[27] = Microstate({1, 1, 0, 1}, {0, 0, 0, 1});  // |a,b,d,d_|
    microstates_[28] = Microstate({1, 0, 1, 0}, {0, 1, 1, 0});  // |a,b_,c,c_|
    microstates_[29] = Microstate({1, 0, 0, 1}, {0, 1, 1, 0});  // |a,b_,c_,d|
    microstates_[30] = Microstate({1, 0, 0, 1}, {0, 1, 0, 1});  // |a,b_,d,d_|
    microstates_[31] = Microstate({1, 0, 1, 1}, {0, 0, 0, 1});  // |a,c,d,d_|
    microstates_[32] = Microstate({1, 0, 0, 1}, {0, 0, 1, 1});  // |a,c_,d,d_|
    microstates_[33] = Microstate({0, 1, 1, 0}, {0, 1, 0, 1});  // |b,b_,c,d_|
    microstates_[34] = Microstate({0, 1, 1, 1}, {0, 1, 0, 0});  // |b,b_,c,d|
    microstates_[35] = Microstate({0, 1, 1, 0}, {0, 0, 1, 1});  // |b,c,c_,d_|
    microstates_[36] = Microstate({0, 1, 1, 1}, {0, 0, 1, 0});  // |b,c,c_,d|
}

// --- Section 3: Configuration Weights ---

void REKS44Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_OSS3(C_L); break;
        case 4: compute_weights_OSS4(C_L); break;
        case 5: compute_weights_DES1(C_L); break;
        case 6: compute_weights_DES2(C_L); break;
        case 7: compute_weights_DOSS_SPS1_0(C_L); break;
        case 8: compute_weights_DOSS_SPS1_1(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS44Space::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double f_interp_ad = f_interp(n0_a * n0_d);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    C_L[0] = 0.25 * n0_a * n0_b;
    C_L[1] = 0.25 * n0_a * n0_c;
    C_L[2] = 0.25 * n0_b * n0_d;
    C_L[3] = 0.25 * n0_c * n0_d;

    C_L[4]  = -0.50 * f_interp_bc * n0_a;
    C_L[5]  = +0.50 * f_interp_bc * n0_a;

    C_L[6]  = -0.50 * f_interp_ad * n0_b;
    C_L[7]  = +0.50 * f_interp_ad * n0_b;

    C_L[14] = -0.50 * f_interp_ad * n0_c;
    C_L[15] = +0.50 * f_interp_ad * n0_c;

    C_L[16] = +0.50 * f_interp_bc * n0_d;
    C_L[17] = -0.50 * f_interp_bc * n0_d;
}

void REKS44Space::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_a = oss1_fon_a_;
    const double m0_d = oss1_fon_d_;
    const double f_interp_ad = f_interp(m0_a * m0_d);

    C_L[4]  = 1.00 * m0_a;
    C_L[5]  = -0.50 * m0_a;

    C_L[9]  = -0.50 * f_interp_ad;
    C_L[10] = 0.50 * f_interp_ad;
    C_L[11] = -0.50 * f_interp_ad;
    C_L[12] = 0.50 * f_interp_ad;

    C_L[16] = -0.50 * m0_d;
    C_L[17] = 1.00 * m0_d;
}

void REKS44Space::compute_weights_OSS2(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double m0_b = oss2_fon_b_;
    const double m0_c = oss2_fon_c_;
    const double f_interp_bc = f_interp(m0_b * m0_c);

    C_L[6]  = 1.00 * m0_b;
    C_L[7]  = -0.50 * m0_b;

    C_L[8]  = 0.50 * f_interp_bc;
    C_L[9]  = -0.50 * f_interp_bc;
    C_L[11] = -0.50 * f_interp_bc;
    C_L[13] = 0.50 * f_interp_bc;

    C_L[14] = 1.00 * m0_c;
    C_L[15] = -0.50 * m0_c;
}

// --- Section 4: Weight Derivatives (w.r.t. PPS FONs) ---

void REKS44Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS44Space::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double fon_prod_ad = n0_a * n0_d;
    const double fon_prod_bc = n0_b * n0_c;

    const double f_interp_ad = f_interp(fon_prod_ad);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    if (pair_idx == 0) {
        const double dx_dn_ad = n0_d - n0_a;
        const double d2x_dn2_ad = -2.0;
        const double df_dn_ad = df_interp_ad * dx_dn_ad;
        const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

        dC_dfon[0] = 0.25 * n0_b;
        dC_dfon[1] = 0.25 * n0_c;
        dC_dfon[2] = -0.25 * n0_b;
        dC_dfon[3] = -0.25 * n0_c;

        dC_dfon[4] = -0.50 * f_interp_bc;
        dC_dfon[5] = +0.50 * f_interp_bc;

        dC_dfon[6] = -0.50 * df_dn_ad * n0_b;
        dC_dfon[7] = +0.50 * df_dn_ad * n0_b;
        d2C_dfon2[6] = -0.50 * d2f_dn2_ad * n0_b;
        d2C_dfon2[7] = +0.50 * d2f_dn2_ad * n0_b;

        dC_dfon[14] = -0.50 * df_dn_ad * n0_c;
        dC_dfon[15] = +0.50 * df_dn_ad * n0_c;
        d2C_dfon2[14] = -0.50 * d2f_dn2_ad * n0_c;
        d2C_dfon2[15] = +0.50 * d2f_dn2_ad * n0_c;

        dC_dfon[16] = -0.50 * f_interp_bc;
        dC_dfon[17] = +0.50 * f_interp_bc;

    } else if (pair_idx == 1) {
        const double dx_dn_bc = n0_c - n0_b;
        const double d2x_dn2_bc = -2.0;
        const double df_dn_bc = df_interp_bc * dx_dn_bc;
        const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

        dC_dfon[0] = 0.25 * n0_a;
        dC_dfon[1] = -0.25 * n0_a;
        dC_dfon[2] = 0.25 * n0_d;
        dC_dfon[3] = -0.25 * n0_d;

        dC_dfon[4] = -0.50 * df_dn_bc * n0_a;
        dC_dfon[5] = +0.50 * df_dn_bc * n0_a;
        d2C_dfon2[4] = -0.50 * d2f_dn2_bc * n0_a;
        d2C_dfon2[5] = +0.50 * d2f_dn2_bc * n0_a;

        dC_dfon[6] = -0.50 * f_interp_ad;
        dC_dfon[7] = +0.50 * f_interp_ad;

        dC_dfon[14] = +0.50 * f_interp_ad;
        dC_dfon[15] = -0.50 * f_interp_ad;

        dC_dfon[16] = +0.50 * df_dn_bc * n0_d;
        dC_dfon[17] = -0.50 * df_dn_bc * n0_d;
        d2C_dfon2[16] = +0.50 * d2f_dn2_bc * n0_d;
        d2C_dfon2[17] = -0.50 * d2f_dn2_bc * n0_d;
    }
}

void REKS44Space::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS44Space::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS44Space::compute_config_weight_mixed_derivs(int K, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
    if (K != 0) return;

    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double fon_prod_ad = n0_a * n0_d;
    const double fon_prod_bc = n0_b * n0_c;
    const double df_interp_ad = df_interp(fon_prod_ad);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double dx_dn_ad = n0_d - n0_a;
    const double dx_dn_bc = n0_c - n0_b;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;

    d2C_mixed[0] = 0.25;
    d2C_mixed[1] = -0.25;
    d2C_mixed[2] = -0.25;
    d2C_mixed[3] = 0.25;

    d2C_mixed[4] = -0.50 * df_dn_bc;
    d2C_mixed[5] = +0.50 * df_dn_bc;
    d2C_mixed[6] = -0.50 * df_dn_ad;
    d2C_mixed[7] = +0.50 * df_dn_ad;
    d2C_mixed[14] = +0.50 * df_dn_ad;
    d2C_mixed[15] = -0.50 * df_dn_ad;
    d2C_mixed[16] = -0.50 * df_dn_bc;
    d2C_mixed[17] = +0.50 * df_dn_bc;
}

// --- Section 5: Per-config FON optimization ---

double REKS44Space::compute_gradient_OSS1(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro);
}

double REKS44Space::compute_gradient_OSS2(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro);
}

double REKS44Space::compute_hessian_OSS1(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS1_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro);
}

double REKS44Space::compute_hessian_OSS2(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS2_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro);
}

void REKS44Space::compute_weight_derivs_OSS1_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_a = oss1_fon_a_;
    const double m0_d = oss1_fon_d_;
    const double fon_prod_ad = m0_a * m0_d;

    const double df_interp_ad = df_interp(fon_prod_ad);
    const double d2f_interp_ad = d2f_interp(fon_prod_ad);

    const double dx_dn_ad = m0_d - m0_a;
    const double d2x_dn2_ad = -2.0;
    const double df_dn_ad = df_interp_ad * dx_dn_ad;
    const double d2f_dn2_ad = d2f_interp_ad * dx_dn_ad * dx_dn_ad + df_interp_ad * d2x_dn2_ad;

    dC_dfon[4] = 1.00;
    dC_dfon[5] = -0.50;

    dC_dfon[9]  = -0.50 * df_dn_ad;
    dC_dfon[10] = 0.50 * df_dn_ad;
    dC_dfon[11] = -0.50 * df_dn_ad;
    dC_dfon[12] = 0.50 * df_dn_ad;
    d2C_dfon2[9]  = -0.50 * d2f_dn2_ad;
    d2C_dfon2[10] = 0.50 * d2f_dn2_ad;
    d2C_dfon2[11] = -0.50 * d2f_dn2_ad;
    d2C_dfon2[12] = 0.50 * d2f_dn2_ad;

    dC_dfon[16] = 0.50;
    dC_dfon[17] = -1.00;
}

void REKS44Space::compute_weight_derivs_OSS2_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double m0_b = oss2_fon_b_;
    const double m0_c = oss2_fon_c_;
    const double fon_prod_bc = m0_b * m0_c;

    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    const double dx_dn_bc = m0_c - m0_b;
    const double d2x_dn2_bc = -2.0;
    const double df_dn_bc = df_interp_bc * dx_dn_bc;
    const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

    dC_dfon[6] = 1.00;
    dC_dfon[7] = -0.50;

    dC_dfon[8]  = 0.50 * df_dn_bc;
    dC_dfon[9]  = -0.50 * df_dn_bc;
    dC_dfon[11] = -0.50 * df_dn_bc;
    dC_dfon[13] = 0.50 * df_dn_bc;
    d2C_dfon2[8]  = 0.50 * d2f_dn2_bc;
    d2C_dfon2[9]  = -0.50 * d2f_dn2_bc;
    d2C_dfon2[11] = -0.50 * d2f_dn2_bc;
    d2C_dfon2[13] = 0.50 * d2f_dn2_bc;

    dC_dfon[14] = -1.00;
    dC_dfon[15] = 0.50;
}

// --- Section 6: FON Solver Hooks ---

void REKS44Space::optimize_config_fons(
    const std::vector<double>& E_micro, const FONSolverContext& ctx) {
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial m0_a=%.6f\n", get_oss1_fon_a());
    }

    optimize_1d_config_fon(
        get_oss1_fon_a(),
        [this](double f) { set_oss1_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS1(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS1(E_micro); },
        Config1DNR::scf_embedded_preset("OSS1", ctx.debug_level));

    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial m0_b=%.6f\n", get_oss2_fon_b());
    }

    optimize_1d_config_fon(
        get_oss2_fon_b(),
        [this](double f) { set_oss2_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS2(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS2(E_micro); },
        Config1DNR::scf_embedded_preset("OSS2", ctx.debug_level));

    if (ctx.debug_level >= 1) {
        outfile->Printf("  OSS1 FON: m0_a=%12.8f (m0_d=%12.8f)\n",
                        get_oss1_fon_a(), 2.0 - get_oss1_fon_a());
        outfile->Printf("  OSS2 FON: m0_b=%12.8f (m0_c=%12.8f)\n",
                        get_oss2_fon_b(), 2.0 - get_oss2_fon_b());
    }
}

}  // namespace reks
}  // namespace psi
