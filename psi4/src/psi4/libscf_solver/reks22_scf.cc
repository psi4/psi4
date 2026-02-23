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
 * @file reks22_scf.cc
 * @brief REKS(2,2) SCF: microstates, weights, weight derivatives, FON symmetry
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include <cmath>

namespace psi {
namespace reks {

// --- Section 1: Constructor ---

REKS22Space::REKS22Space(double w_pps) {
    w_pps_ = w_pps;
    pairs_ = {GVBPair(0, 1, 1.0)};
    init_microstates();
    init_fon_solver_state();
}

// --- Section 2: Microstates ---

void REKS22Space::init_microstates() {
    // REKS(2,2): 4 microstates from SSR generator (S=0, Ms=0)
    //
    // Orbital ordering: a=0, b=1
    // GVB pair: (a,b) with n_a + n_b = 2

    microstates_.resize(4);

    // --- Closed-shell (L=0-1) ---
    microstates_[0] = Microstate({1, 0}, {1, 0});  // |a,a_|
    microstates_[1] = Microstate({0, 1}, {0, 1});  // |b,b_|

    // --- Open-shell (L=2-3) ---
    microstates_[2] = Microstate({1, 0}, {0, 1});  // |a,b_|
    microstates_[3] = Microstate({1, 1}, {0, 0});  // |a,b|
}

// --- Section 3: Configuration Weights ---

void REKS22Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_DES(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS22Space::compute_weights_PPS(std::vector<double>& C_L) const {
    // PPS (Perfectly Paired Singlet) weighting factors.
    // Source: SSR generator Step 9, S=0 Ms=0, PPS config

    C_L.assign(n_microstates(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_b = pairs_[0].fon_q;
    const double f_ab = f_interp(n_a * n_b);

    C_L[0] = n_a / 2.0;
    C_L[1] = n_b / 2.0;
    C_L[2] = -f_ab;
    C_L[3] = f_ab;
}

void REKS22Space::compute_weights_OSS1(std::vector<double>& C_L) const {
    // OSS1 (Open-Shell Singlet) weighting factors.
    // Constant weights, independent of FONs.
    // Source: SSR generator Step 9, S=0 Ms=0, OSS config

    C_L.assign(n_microstates(), 0.0);

    C_L[2] = 2.0;
    C_L[3] = -1.0;
}

// --- Section 4: Weight Derivatives ---

void REKS22Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS22Space::compute_weight_derivs_PPS(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // PPS weight derivatives w.r.t. n_a (n_b = 2 - n_a)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    if (pair_idx == 0) {
        const double n_a = pairs_[0].fon_p;
        const double n_b = pairs_[0].fon_q;
        const double x_ab = n_a * n_b;

        const double df_ab_dx = df_interp(x_ab);
        const double d2f_ab_dx2 = d2f_interp(x_ab);

        // Chain rule: x = n_a*(2-n_a), dx/dn_a = n_b - n_a, d2x/dn_a2 = -2
        const double dx_ab_dna = n_b - n_a;
        const double d2x_ab_dna2 = -2.0;
        const double df_ab_dna = df_ab_dx * dx_ab_dna;
        const double d2f_ab_dna2 = d2f_ab_dx2 * dx_ab_dna * dx_ab_dna + df_ab_dx * d2x_ab_dna2;

        // Closed-shell
        dC_dfon[0] = 0.5;
        dC_dfon[1] = -0.5;

        // Open-shell
        dC_dfon[2] = -df_ab_dna;
        dC_dfon[3] = df_ab_dna;
        d2C_dfon2[2] = -d2f_ab_dna2;
        d2C_dfon2[3] = d2f_ab_dna2;
    }
}

void REKS22Space::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int /*pair_idx*/) const {
    // OSS1 weights are constant (no FON dependence).
    // All derivatives w.r.t. PPS FON are zero.
    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS22Space::compute_config_weight_mixed_derivs(int /*K*/, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    // Single GVB pair: no cross-pair mixed derivatives
    d2C_mixed.assign(n_microstates(), 0.0);
}

}  // namespace reks
}  // namespace psi
