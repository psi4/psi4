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

// ============================================================================
// REKS22Space Implementation
// ============================================================================

namespace reks {

REKS22Space::REKS22Space(double w_pps, double w_oss) : w_pps_(w_pps), w_oss_(w_oss) {
    // Initialize GVB pair at symmetric occupation: n_r=1.0, n_s=1.0
    pairs_ = {GVBPair(0, 1, 1.0)};

    // Initialize FON solver state (base class)
    init_fon_solver_state();

    // Initialize microstate occupation patterns
    init_microstates();
}

void REKS22Space::init_microstates() {
    // 4 unique microstates for REKS(2,2)
    // Using spin symmetry: L=3=L=4, L=5=L=6
    //
    // Orbital indices: r=0, s=1
    //
    // From Filatov 2024, Table 2:
    //   L=0 (paper L=1): r doubly occupied  -> alpha={1,0}, beta={1,0}
    //   L=1 (paper L=2): s doubly occupied  -> alpha={0,1}, beta={0,1}
    //   L=2 (paper L=3): r-alpha, s-beta    -> alpha={1,0}, beta={0,1}
    //   L=3 (paper L=5): triplet-like       -> alpha={1,1}, beta={0,0}

    // L=0: r doubly occupied (closed-shell r)
    microstates_[0] = Microstate({1, 0}, {1, 0});

    // L=1: s doubly occupied (closed-shell s)
    microstates_[1] = Microstate({0, 1}, {0, 1});

    // L=2: r-alpha, s-beta (open-shell)
    microstates_[2] = Microstate({1, 0}, {0, 1});

    // L=3: triplet-like component (alpha on both r and s)
    microstates_[3] = Microstate({1, 1}, {0, 0});
}

void REKS22Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    C_L.assign(4, 0.0);

    double n_r = pairs_[0].fon_p;
    double n_s = pairs_[0].fon_q;

    if (K == 0) {
        // PPS weights
        double f = f_interp(n_r * n_s);
        C_L[0] = n_r / 2.0;
        C_L[1] = n_s / 2.0;
        C_L[2] = -f / 2.0;
        C_L[3] = f / 2.0;
    } else if (K == 1) {
        // OSS weights (constant, independent of FONs)
        C_L[2] = 1.0;
        C_L[3] = -0.5;
    } else if (K == 2) {
        // DES weights (PPS with r<->s swapped, f sign flipped)
        double f = f_interp(n_r * n_s);
        C_L[0] = n_s / 2.0;
        C_L[1] = n_r / 2.0;
        C_L[2] = f / 2.0;
        C_L[3] = -f / 2.0;
    }
}

void REKS22Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {

    dC.assign(4, 0.0);
    d2C.assign(4, 0.0);

    if (K == 1) return;  // OSS weights are constant w.r.t. n_r

    // PPS weight derivatives w.r.t. n_r
    double n_r = pairs_[0].fon_p;
    double n_s = pairs_[0].fon_q;
    double x = n_r * n_s;
    double df_dx = df_interp(x);
    double d2f_dx2 = d2f_interp(x);

    // Chain rule: x = n_r*(2-n_r), dx/dn_r = n_s - n_r = 2 - 2*n_r
    double dx_dnr = n_s - n_r;
    double df_dnr = df_dx * dx_dnr;
    double d2f_dnr2 = d2f_dx2 * dx_dnr * dx_dnr - 2.0 * df_dx;

    dC[0] = 0.5;
    dC[1] = -0.5;
    dC[2] = -0.5 * df_dnr;
    dC[3] = 0.5 * df_dnr;

    d2C[2] = -0.5 * d2f_dnr2;
    d2C[3] = 0.5 * d2f_dnr2;
}

// ---------------------------------------------------------------------------
// FON solver virtual hook: detect_fon_symmetry (REKS(2,2))
// ---------------------------------------------------------------------------

std::vector<bool> REKS22Space::detect_fon_symmetry(const std::vector<double>& E_micro) const {
    const double symmetry_threshold = 1.0e-3;
    double E_asymmetry = std::abs(E_micro[0] - E_micro[1]);
    return {E_asymmetry < symmetry_threshold};
}

}  // namespace reks

// ============================================================================
// REKS SCF Engine: REKS(2,2)-specific methods
// ============================================================================

namespace scf {}  // namespace scf
}  // namespace psi
