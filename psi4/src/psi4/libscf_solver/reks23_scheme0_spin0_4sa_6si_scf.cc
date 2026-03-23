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
 * @file reks23_scheme0_spin0_4sa_6si_scf.cc
 * @brief REKS(2,3) SCF: microstates, weights, weight derivatives
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include <cmath>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS23_Scheme0_Spin0_4SA_6SI::REKS23_Scheme0_Spin0_4SA_6SI(double w_pps)
    : REKSGeneratedSpace(/*n_elec=*/2, /*n_orb=*/3, /*n_pairs=*/2,
                         /*n_micro=*/9, /*n_si=*/6, /*n_sa_micro=*/9,
                         /*n_sa_cfg=*/4, /*n_cfg=*/6, w_pps) {
    pairs_ = {GVBPair(0, 1, 1.0), GVBPair(1, 2, 1.0)};
    units_ = {{2, {0, 1}, 0, 1}, {2, {1, 2}, 1, 1}};
    lagrangian_pairs_ = {{0, 1}, {0, 2}, {1, 2}};
    init_microstates();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS23_Scheme0_Spin0_4SA_6SI::init_microstates() {
    microstates_.resize(9);

    // --- Closed-shell (L=0-2) ---
    microstates_[0] = Microstate({1, 0, 0}, {1, 0, 0});  // |a,a_|
    microstates_[1] = Microstate({0, 1, 0}, {0, 1, 0});  // |b,b_|
    microstates_[2] = Microstate({0, 0, 1}, {0, 0, 1});  // |c,c_|

    // --- Open-shell (L=3-8) ---
    microstates_[3] = Microstate({1, 0, 0}, {0, 1, 0});  // |a,b_|
    microstates_[4] = Microstate({1, 1, 0}, {0, 0, 0});  // |a,b|
    microstates_[5] = Microstate({1, 0, 0}, {0, 0, 1});  // |a,c_|
    microstates_[6] = Microstate({1, 0, 1}, {0, 0, 0});  // |a,c|
    microstates_[7] = Microstate({0, 1, 0}, {0, 0, 1});  // |b,c_|
    microstates_[8] = Microstate({0, 1, 1}, {0, 0, 0});  // |b,c|
}

// --- Section 3: Configuration Weights ---

void REKS23_Scheme0_Spin0_4SA_6SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSSc1(C_L); break;
        case 2: compute_weights_OSSb1(C_L); break;
        case 3: compute_weights_OSSa1(C_L); break;
        case 4: compute_weights_DESb1(C_L); break;
        case 5: compute_weights_DESa1(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    const double f_interp_ab = f_interp(n0_a * n0_b);
    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    C_L[0] = 0.5 * n0_a;
    C_L[1] = 0.5 * n0_b;
    C_L[2] = 0.5 * n0_c;
    C_L[3] = -1.0 * f_interp_ab;
    C_L[4] = 1.0 * f_interp_ab;
    C_L[5] = -1.0 * f_interp_ac;
    C_L[6] = 1.0 * f_interp_ac;
    C_L[7] = 1.0 * f_interp_bc;
    C_L[8] = -1.0 * f_interp_bc;
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_OSSc1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[7] = 2.0;
    C_L[8] = -1.0;
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_OSSb1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[5] = 2.0;
    C_L[6] = -1.0;
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_OSSa1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[3] = 2.0;
    C_L[4] = -1.0;
}

// --- Section 4: Weight Derivatives (w.r.t. PPS FONs) ---

void REKS23_Scheme0_Spin0_4SA_6SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSSc1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSSb1(dC, d2C, pair_idx); break;
        case 3: compute_weight_derivs_OSSa1(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    const double fon_prod_ab = n0_a * n0_b;
    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bc = n0_b * n0_c;

    const double f_interp_ab = f_interp(fon_prod_ab);
    const double f_interp_ac = f_interp(fon_prod_ac);
    const double f_interp_bc = f_interp(fon_prod_bc);
    const double df_interp_ab = df_interp(fon_prod_ab);
    const double d2f_interp_ab = d2f_interp(fon_prod_ab);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);

    if (pair_idx == 0) {
        const double dx_dn_ab = n0_b;
        const double df_dn_ab = df_interp_ab * dx_dn_ab;
        const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab;
        const double dx_dn_ac = n0_c - n0_a;
        const double d2x_dn2_ac = -2.0;
        const double df_dn_ac = df_interp_ac * dx_dn_ac;
        const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac + df_interp_ac * d2x_dn2_ac;
        const double dx_dn_bc = -n0_b;
        const double df_dn_bc = df_interp_bc * dx_dn_bc;
        const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc;

        dC_dfon[0] = 0.5;
        dC_dfon[2] = -0.5;

        dC_dfon[3] = -1.0 * df_dn_ab;
        dC_dfon[4] = +1.0 * df_dn_ab;
        dC_dfon[5] = -1.0 * df_dn_ac;
        dC_dfon[6] = +1.0 * df_dn_ac;
        dC_dfon[7] = +1.0 * df_dn_bc;
        dC_dfon[8] = -1.0 * df_dn_bc;
        d2C_dfon2[3] = -1.0 * d2f_dn2_ab;
        d2C_dfon2[4] = +1.0 * d2f_dn2_ab;
        d2C_dfon2[5] = -1.0 * d2f_dn2_ac;
        d2C_dfon2[6] = +1.0 * d2f_dn2_ac;
        d2C_dfon2[7] = +1.0 * d2f_dn2_bc;
        d2C_dfon2[8] = -1.0 * d2f_dn2_bc;

    } else if (pair_idx == 1) {
        const double dx_dn_ab = n0_a;
        const double df_dn_ab = df_interp_ab * dx_dn_ab;
        const double d2f_dn2_ab = d2f_interp_ab * dx_dn_ab * dx_dn_ab;
        const double dx_dn_ac = -n0_a;
        const double df_dn_ac = df_interp_ac * dx_dn_ac;
        const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac;
        const double dx_dn_bc = n0_c - n0_b;
        const double d2x_dn2_bc = -2.0;
        const double df_dn_bc = df_interp_bc * dx_dn_bc;
        const double d2f_dn2_bc = d2f_interp_bc * dx_dn_bc * dx_dn_bc + df_interp_bc * d2x_dn2_bc;

        dC_dfon[1] = 0.5;
        dC_dfon[2] = -0.5;
        dC_dfon[3] = -1.0 * df_dn_ab;
        dC_dfon[4] = +1.0 * df_dn_ab;
        dC_dfon[5] = -1.0 * df_dn_ac;
        dC_dfon[6] = +1.0 * df_dn_ac;
        dC_dfon[7] = +1.0 * df_dn_bc;
        dC_dfon[8] = -1.0 * df_dn_bc;
        d2C_dfon2[3] = -1.0 * d2f_dn2_ab;
        d2C_dfon2[4] = +1.0 * d2f_dn2_ab;
        d2C_dfon2[5] = -1.0 * d2f_dn2_ac;
        d2C_dfon2[6] = +1.0 * d2f_dn2_ac;
        d2C_dfon2[7] = +1.0 * d2f_dn2_bc;
        d2C_dfon2[8] = -1.0 * d2f_dn2_bc;
    }
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weight_derivs_OSSc1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weight_derivs_OSSb1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weight_derivs_OSSa1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_config_weight_mixed_derivs(int K, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
    if (K != 0) return;

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    const double fon_prod_ab = n0_a * n0_b;
    const double fon_prod_ac = n0_a * n0_c;
    const double fon_prod_bc = n0_b * n0_c;

    const double df_interp_ab = df_interp(fon_prod_ab);
    const double d2f_interp_ab = d2f_interp(fon_prod_ab);
    const double df_interp_ac = df_interp(fon_prod_ac);
    const double d2f_interp_ac = d2f_interp(fon_prod_ac);
    const double df_interp_bc = df_interp(fon_prod_bc);
    const double d2f_interp_bc = d2f_interp(fon_prod_bc);
    const double d2f_mixed_ab = d2f_interp_ab * n0_b * n0_a + df_interp_ab;
    const double d2f_mixed_ac = d2f_interp_ac * (n0_c - n0_a) * -n0_a - df_interp_ac;
    const double d2f_mixed_bc = d2f_interp_bc * -n0_b * (n0_c - n0_b) - df_interp_bc;

    d2C_mixed[3] = -1.0 * d2f_mixed_ab;
    d2C_mixed[4] = +1.0 * d2f_mixed_ab;
    d2C_mixed[5] = -1.0 * d2f_mixed_ac;
    d2C_mixed[6] = +1.0 * d2f_mixed_ac;
    d2C_mixed[7] = +1.0 * d2f_mixed_bc;
    d2C_mixed[8] = -1.0 * d2f_mixed_bc;
}

}  // namespace reks
}  // namespace psi
