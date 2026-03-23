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
 * @file reks33_scheme0_spin1_2sa_3si_scf.cc
 * @brief REKS(3,3) SCF: microstates, weights, weight derivatives
 *
 * GVB(2,2) pair (a,c) + SOMO (b), doublet (S=1/2).
 * 6 microstates, 2 SA configs (PPS1, OSS1), 1 FON variable.
 * Source: ssr33-ref.txt Step 9
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include <cmath>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS33_Scheme0_Spin1_2SA_3SI::REKS33_Scheme0_Spin1_2SA_3SI(double w_pps)
    : REKSGeneratedSpace(/*n_elec=*/3, /*n_orb=*/3, /*n_pairs=*/1,
                         /*n_micro=*/6, /*n_si=*/3, /*n_sa_micro=*/6,
                         /*n_sa_cfg=*/2, /*n_cfg=*/3, w_pps) {
    pairs_ = {GVBPair(0, 2, 1.0)};
    units_ = {{2, {0, 2}, 0, 1}, {1, {1}, -1, 0}};
    lagrangian_pairs_ = {{0, 2}};
    init_microstates();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS33_Scheme0_Spin1_2SA_3SI::init_microstates() {
    microstates_.resize(6);

    // All open-shell (SOMO forces at least 1 unpaired electron)
    // Orbital order: a=0, b=1, c=2
    microstates_[0] = Microstate({1, 1, 0}, {1, 0, 0});  // |a,a_,b|
    microstates_[1] = Microstate({1, 1, 0}, {0, 0, 1});  // |a,b,c_|
    microstates_[2] = Microstate({1, 1, 1}, {0, 0, 0});  // |a,b,c|
    microstates_[3] = Microstate({1, 0, 0}, {0, 1, 1});  // |a,b_,c_|
    microstates_[4] = Microstate({1, 0, 1}, {0, 1, 0});  // |a,b_,c|
    microstates_[5] = Microstate({0, 1, 1}, {0, 0, 1});  // |b,c,c_|
}

// --- Section 3: Configuration Weights ---

void REKS33_Scheme0_Spin1_2SA_3SI::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS1(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_DES1(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS33_Scheme0_Spin1_2SA_3SI::compute_weights_PPS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_c = pairs_[0].fon_q;
    const double f_interp_ac = f_interp(n0_a * n0_c);

    C_L[0] = 0.50 * n0_a;
    C_L[1] = -0.50 * f_interp_ac;
    C_L[2] = 0.50 * f_interp_ac;
    C_L[3] = -0.50 * f_interp_ac;
    C_L[4] = 0.50 * f_interp_ac;
    C_L[5] = 0.50 * n0_c;
}

void REKS33_Scheme0_Spin1_2SA_3SI::compute_weights_OSS1(std::vector<double>& C_L) const {
    C_L.assign(n_microstates(), 0.0);

    C_L[1] = 1.00;
    C_L[2] = -0.50;
    C_L[3] = 1.00;
    C_L[4] = -0.50;
}

// --- Section 4: Weight Derivatives ---

void REKS33_Scheme0_Spin1_2SA_3SI::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS1(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS33_Scheme0_Spin1_2SA_3SI::compute_weight_derivs_PPS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    if (pair_idx == 0) {
        const double n0_a = pairs_[0].fon_p;
        const double n0_c = pairs_[0].fon_q;
        const double fon_prod_ac = n0_a * n0_c;

        const double df_interp_ac = df_interp(fon_prod_ac);
        const double d2f_interp_ac = d2f_interp(fon_prod_ac);

        const double dx_dn_ac = n0_c - n0_a;
        const double d2x_dn2_ac = -2.0;
        const double df_dn_ac = df_interp_ac * dx_dn_ac;
        const double d2f_dn2_ac = d2f_interp_ac * dx_dn_ac * dx_dn_ac + df_interp_ac * d2x_dn2_ac;

        dC_dfon[0] = 0.50;
        dC_dfon[5] = -0.50;
        dC_dfon[1] = -0.50 * df_dn_ac;
        dC_dfon[2] = 0.50 * df_dn_ac;
        dC_dfon[3] = -0.50 * df_dn_ac;
        dC_dfon[4] = 0.50 * df_dn_ac;

        d2C_dfon2[1] = -0.50 * d2f_dn2_ac;
        d2C_dfon2[2] = 0.50 * d2f_dn2_ac;
        d2C_dfon2[3] = -0.50 * d2f_dn2_ac;
        d2C_dfon2[4] = 0.50 * d2f_dn2_ac;
    }
}

void REKS33_Scheme0_Spin1_2SA_3SI::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS33_Scheme0_Spin1_2SA_3SI::compute_config_weight_mixed_derivs(int /*K*/, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
}

}  // namespace reks
}  // namespace psi
