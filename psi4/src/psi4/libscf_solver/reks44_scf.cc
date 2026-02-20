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
 * @brief REKS(4,4) SCF: microstates, weights, weight derivatives, FON solvers, inter-pair optimization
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

REKS44Space::REKS44Space(double w_pps) : w_pps_(w_pps) {
    // Initialize two GVB pairs
    // Pair 0: (a, d) -> orbitals 0 and 3
    // Pair 1: (b, c) -> orbitals 1 and 2
    pairs_ = {GVBPair(0, 3, 1.0), GVBPair(1, 2, 1.0)};  // n_a=n_d=n_b=n_c=1.0

    init_microstates();

    // Initialize FON solver state (base class) + REKS44-specific defaults
    init_fon_solver_state();
    init_delay_ = 2;                       // Wait for localization
    branch_criterion_ = "AUTO";            // REKS44 default
    energy_tolerance_ = 0.01;              // REKS44 default
}

// --- Section 2: Microstates ---

void REKS44Space::init_microstates() {
    // REKS(4,4): 37 microstates from SSR generator (S=0, Ms=0)
    //
    // Orbital ordering: a=0, b=1, c=2, d=3
    // GVB pairs: (a,d) with n_a + n_d = 2, (b,c) with n_b + n_c = 2
    //
    // Index ordering matches generator output directly (gen L = code L).
    // SA microstates: L=0-17 (18 total, processed during SCF)
    // SI microstates: L=18-36 (19 total, computed post-SCF)
    //
    // Generator: SSR pipeline Step 9 (SA-REKS) + Step 10 (SI-SA-REKS)

    microstates_.resize(37);

    // ========================================================================
    // SA microstates (L=0-17): participate in SCF via config weights
    // ========================================================================

    // --- Closed-shell (L=0-3) ---
    microstates_[0]  = Microstate({1, 1, 0, 0}, {1, 1, 0, 0});  // |a,a_,b,b_|
    microstates_[1]  = Microstate({1, 0, 1, 0}, {1, 0, 1, 0});  // |a,a_,c,c_|
    microstates_[2]  = Microstate({0, 1, 0, 1}, {0, 1, 0, 1});  // |b,b_,d,d_|
    microstates_[3]  = Microstate({0, 0, 1, 1}, {0, 0, 1, 1});  // |c,c_,d,d_|

    // --- (b,c) pair with spectator a (L=4-5) ---
    microstates_[4]  = Microstate({1, 1, 0, 0}, {1, 0, 1, 0});  // |a,a_,b,c_|  bc singlet, spec a
    microstates_[5]  = Microstate({1, 1, 1, 0}, {1, 0, 0, 0});  // |a,a_,b,c|   bc triplet, spec a

    // --- (a,d) pair with spectator b (L=6-7) ---
    microstates_[6]  = Microstate({1, 1, 0, 0}, {0, 1, 0, 1});  // |a,b,b_,d_|  ad singlet, spec b
    microstates_[7]  = Microstate({1, 1, 0, 1}, {0, 1, 0, 0});  // |a,b,b_,d|   ad triplet, spec b

    // --- Four-open microstates (L=8-13) ---
    microstates_[8]  = Microstate({1, 1, 1, 0}, {0, 0, 0, 1});  // |a,b,c,d_|   Ms=+1
    microstates_[9]  = Microstate({1, 1, 0, 0}, {0, 0, 1, 1});  // |a,b,c_,d_|  Ms=0
    microstates_[10] = Microstate({1, 1, 0, 1}, {0, 0, 1, 0});  // |a,b,c_,d|   Ms=+1
    microstates_[11] = Microstate({1, 0, 1, 0}, {0, 1, 0, 1});  // |a,b_,c,d_|  Ms=0
    microstates_[12] = Microstate({1, 0, 1, 1}, {0, 1, 0, 0});  // |a,b_,c,d|   Ms=+1
    microstates_[13] = Microstate({1, 0, 0, 0}, {0, 1, 1, 1});  // |a,b_,c_,d_| Ms=-1

    // --- (a,d) pair with spectator c (L=14-15), un-FACTed ---
    microstates_[14] = Microstate({1, 0, 1, 0}, {0, 0, 1, 1});  // |a,c,c_,d_|  ad singlet, spec c
    microstates_[15] = Microstate({1, 0, 1, 1}, {0, 0, 1, 0});  // |a,c,c_,d|   ad triplet, spec c

    // --- (b,c) pair with spectator d (L=16-17), un-FACTed ---
    microstates_[16] = Microstate({0, 1, 1, 1}, {0, 0, 0, 1});  // |b,c,d,d_|   bc triplet, spec d
    microstates_[17] = Microstate({0, 1, 0, 1}, {0, 0, 1, 1});  // |b,c_,d,d_|  bc singlet, spec d

    // ========================================================================
    // SI microstates (L=18-36): computed post-SCF for SI Hamiltonian
    // ========================================================================

    microstates_[18] = Microstate({1, 0, 0, 1}, {1, 0, 0, 1});  // |a,a_,d,d_|  CS
    microstates_[19] = Microstate({0, 1, 1, 0}, {0, 1, 1, 0});  // |b,b_,c,c_|  CS
    microstates_[20] = Microstate({1, 1, 0, 0}, {1, 0, 0, 1});  // |a,a_,b,d_|  bd singlet
    microstates_[21] = Microstate({1, 1, 0, 1}, {1, 0, 0, 0});  // |a,a_,b,d|   bd triplet
    microstates_[22] = Microstate({1, 0, 1, 0}, {1, 0, 0, 1});  // |a,a_,c,d_|  cd singlet
    microstates_[23] = Microstate({1, 0, 1, 1}, {1, 0, 0, 0});  // |a,a_,c,d|   cd triplet
    microstates_[24] = Microstate({1, 1, 0, 0}, {0, 1, 1, 0});  // |a,b,b_,c_|  bc singlet, spec b
    microstates_[25] = Microstate({1, 1, 1, 0}, {0, 1, 0, 0});  // |a,b,b_,c|   bc triplet, spec b
    microstates_[26] = Microstate({1, 1, 1, 0}, {0, 0, 1, 0});  // |a,b,c,c_|   cross
    microstates_[27] = Microstate({1, 1, 0, 1}, {0, 0, 0, 1});  // |a,b,d,d_|   cross
    microstates_[28] = Microstate({1, 0, 1, 0}, {0, 1, 1, 0});  // |a,b_,c,c_|  cross
    microstates_[29] = Microstate({1, 0, 0, 1}, {0, 1, 1, 0});  // |a,b_,c_,d|  cross
    microstates_[30] = Microstate({1, 0, 0, 1}, {0, 1, 0, 1});  // |a,b_,d,d_|  cross
    microstates_[31] = Microstate({1, 0, 1, 1}, {0, 0, 0, 1});  // |a,c,d,d_|   cross
    microstates_[32] = Microstate({1, 0, 0, 1}, {0, 0, 1, 1});  // |a,c_,d,d_|  ad singlet, spec c
    microstates_[33] = Microstate({0, 1, 1, 0}, {0, 1, 0, 1});  // |b,b_,c,d_|  cd singlet
    microstates_[34] = Microstate({0, 1, 1, 1}, {0, 1, 0, 0});  // |b,b_,c,d|   cd triplet
    microstates_[35] = Microstate({0, 1, 1, 0}, {0, 0, 1, 1});  // |b,c,c_,d_|  cross
    microstates_[36] = Microstate({0, 1, 1, 1}, {0, 0, 1, 0});  // |b,c,c_,d|   cross
}

// --- Section 3: Configuration Weights ---

void REKS44Space::compute_config_weights(int K, std::vector<double>& C_L) const {
    switch (K) {
        case 0: compute_weights_PPS(C_L); break;
        case 1: compute_weights_OSS1(C_L); break;
        case 2: compute_weights_OSS2(C_L); break;
        case 3: compute_weights_OSS3(C_L); break;
        case 4: compute_weights_OSS4(C_L); break;
        case 5: compute_weights_DOSS(C_L); break;
        case 6: compute_weights_DSPS(C_L); break;
        case 7: compute_weights_DES1(C_L); break;
        case 8: compute_weights_DES2(C_L); break;
        default: C_L.assign(n_microstates(), 0.0); break;
    }
}

void REKS44Space::compute_weights_PPS(std::vector<double>& C_L) const {
    // PPS (Perfectly Paired Singlet) weighting factors.
    // Exact product-GVB weights: C_4electron = C_pair1 * C_pair2
    //
    // Source: SSR generator Step 9, S=0 Ms=0, PPS1 config

    C_L.assign(n_microstates(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell: (n_p/2) * (n_q/2)
    C_L[0] = 0.25 * n_a * n_b;
    C_L[1] = 0.25 * n_a * n_c;
    C_L[2] = 0.25 * n_b * n_d;
    C_L[3] = 0.25 * n_c * n_d;

    // (b,c) pair coupling with spectator a: (-f_bc) * (n_a/2)
    C_L[4]  = -0.50 * f_bc * n_a;
    C_L[5]  = +0.50 * f_bc * n_a;

    // (a,d) pair coupling with spectator b: (-f_ad) * (n_b/2)
    C_L[6]  = -0.50 * f_ad * n_b;
    C_L[7]  = +0.50 * f_ad * n_b;

    // (a,d) pair coupling with spectator c: (-f_ad) * (n_c/2)
    C_L[14] = -0.50 * f_ad * n_c;
    C_L[15] = +0.50 * f_ad * n_c;

    // (b,c) pair coupling with spectator d: (+f_bc) * (n_d/2)
    // Note: L16 = bc triplet (positive), L17 = bc singlet (negative)
    C_L[16] = +0.50 * f_bc * n_d;
    C_L[17] = -0.50 * f_bc * n_d;
}

void REKS44Space::compute_weights_OSS1(std::vector<double>& C_L) const {
    // OSS1: Open-Shell Singlet with excitation in (b,c) pair
    // Un-collapsed: four-open coupling via separate microstates L9-L12
    //
    // Source: SSR generator Step 9, S=0 Ms=0, OSS1 config
    //
    // FONs: m0_a = na', m0_d = 2-na' (optimized), b,c fixed at OSS

    C_L.assign(n_microstates(), 0.0);

    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;
    const double f_ad_prime = f_interp(na_prime * nd_prime);

    // (b,c) singlet/triplet with spectator a
    C_L[4]  = +1.0 * na_prime;
    C_L[5]  = -0.5 * na_prime;

    // Four-open (a,d) coupling
    C_L[9]  = -0.5 * f_ad_prime;
    C_L[10] = +0.5 * f_ad_prime;
    C_L[11] = -0.5 * f_ad_prime;
    C_L[12] = +0.5 * f_ad_prime;

    // (b,c) triplet/singlet with spectator d
    C_L[16] = -0.5 * nd_prime;
    C_L[17] = +1.0 * nd_prime;
}

void REKS44Space::compute_weights_OSS2(std::vector<double>& C_L) const {
    // OSS2: Open-Shell Singlet with excitation in (a,d) pair
    // Un-collapsed: four-open coupling via separate microstates L8,L9,L11,L13
    //
    // Source: SSR generator Step 9, S=0 Ms=0, OSS2 config
    //
    // FONs: m0_b = nb', m0_c = 2-nb' (optimized), a,d fixed at OSS

    C_L.assign(n_microstates(), 0.0);

    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;
    const double f_bc_prime = f_interp(nb_prime * nc_prime);

    // (a,d) singlet/triplet with spectator b
    C_L[6]  = +1.0 * nb_prime;
    C_L[7]  = -0.5 * nb_prime;

    // Four-open (b,c) coupling
    C_L[8]  = +0.5 * f_bc_prime;
    C_L[9]  = -0.5 * f_bc_prime;
    C_L[11] = -0.5 * f_bc_prime;
    C_L[13] = +0.5 * f_bc_prime;

    // (a,d) singlet/triplet with spectator c
    C_L[14] = +1.0 * nc_prime;
    C_L[15] = -0.5 * nc_prime;
}

void REKS44Space::compute_weights_DOSS(std::vector<double>& C_L) const {
    // DOSS: Double Open-Shell Singlet (Configuration K=5)
    // Both GVB pairs in OSS coupling, all FONs = 1

    C_L.assign(n_microstates(), 0.0);

    // For DOSS with all FONs = 1: f(1) = 1
    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (b,c) coupling
    C_L[4] = -f_bc / 2.0;
    C_L[5] = +f_bc / 2.0;

    // (a,d) coupling
    C_L[6] = -f_ad / 2.0;
    C_L[7] = +f_ad / 2.0;
}

void REKS44Space::compute_weights_DSPS(std::vector<double>& C_L) const {
    // DSPS: Double Single-Pair Singlet (Configuration K=6)
    // Both GVB pairs in triplet coupling, all FONs = 1. Quintet (S=2).

    C_L.assign(n_microstates(), 0.0);

    const double f_ad = f_interp(1.0);
    const double f_bc = f_interp(1.0);

    // (b,c) coupling
    C_L[4] = +f_bc / 2.0;
    C_L[5] = -f_bc / 2.0;

    // (a,d) coupling
    C_L[6] = +f_ad / 2.0;
    C_L[7] = -f_ad / 2.0;

    // Ms=+1 component
    C_L[8] = 0.2;
    // TODO: Ms=+2 component (L11 in gen) not yet in microstate basis
}

void REKS44Space::compute_weights_OSS3(std::vector<double>& C_L) const {
    // OSS3: Open-Shell Singlet with inter-pair (a,c)/(b,d) pairing
    // (a,c) OSS pair (fixed at 1), (b,d) GVB pair (optimized)

    C_L.assign(n_microstates(), 0.0);

    // OSS3 FONs: (a,c) fixed at 1, (b,d) optimized
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;
    const double f_bd = f_interp(mb * md);

    // Closed-shell: only L=2 (bb_dd_) compatible with OSS3
    C_L[2] = md / 4.0;

    // (a,c) coupling: OSS configuration
    C_L[32] = mb / 2.0 + 1.0;
    C_L[12] = -1.0;

    // (b,d) coupling: GVB pair
    C_L[20] = -f_bd;
    C_L[21] = +f_bd;
}

void REKS44Space::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4: Open-Shell Singlet with inter-pair (b,d)/(a,c) pairing
    // (b,d) OSS pair (fixed at 1), (a,c) GVB pair (optimized)

    C_L.assign(n_microstates(), 0.0);

    // OSS4 FONs: (b,d) fixed at 1, (a,c) optimized
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;
    const double f_ac = f_interp(ma * mc);

    // Closed-shell: only L=1 (aa_cc_) compatible with OSS4
    C_L[1] = mc / 4.0;

    // (a,c) coupling: GVB pair
    C_L[32] = -f_ac;
    C_L[12] = +f_ac;

    // (b,d) coupling: OSS configuration
    C_L[20] = ma / 2.0 + 1.0;
    C_L[21] = -1.0;
}

void REKS44Space::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1: Doubly Excited Singlet type 1
    // Uses PPS FONs but different weight formulas (swapped CS, flipped bc sign)

    C_L.assign(n_microstates(), 0.0);
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights
    C_L[0] = n_a * n_c / 4.0;
    C_L[1] = n_a * n_b / 4.0;
    C_L[2] = n_c * n_d / 4.0;
    C_L[3] = n_b * n_d / 4.0;

    // (b,c) pair coupling
    C_L[4] = +f_bc;
    C_L[5] = -f_bc;

    // (a,d) pair coupling
    C_L[6] = -f_ad;
    C_L[7] = +f_ad;
}

void REKS44Space::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2: Doubly Excited Singlet type 2
    // Uses PPS FONs but different weight formulas

    C_L.assign(n_microstates(), 0.0);

    // Use PPS FONs
    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double f_ad = f_interp(n_a * n_d);
    const double f_bc = f_interp(n_b * n_c);

    // Closed-shell weights
    C_L[0] = n_b * n_d / 4.0;
    C_L[1] = n_c * n_d / 4.0;
    C_L[2] = n_a * n_b / 4.0;
    C_L[3] = n_a * n_c / 4.0;

    // (b,c) pair coupling
    C_L[4] = -f_bc;
    C_L[5] = +f_bc;

    // (a,d) pair coupling
    C_L[6] = +f_ad;
    C_L[7] = -f_ad;
}

double REKS44Space::compute_gradient_OSS3(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro);
}

double REKS44Space::compute_gradient_OSS4(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);
    return compute_config_energy(dC, E_micro);
}

double REKS44Space::compute_hessian_OSS3(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS3_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro);
}

double REKS44Space::compute_hessian_OSS4(const std::vector<double>& E_micro) const {
    std::vector<double> dC(n_microstates()), d2C(n_microstates());
    compute_weight_derivs_OSS4_oss_fon(dC, d2C);
    return compute_config_energy(d2C, E_micro);
}

double REKS44Space::optimize_oss3_fon(const std::vector<double>& E_micro) {
    return optimize_1d_config_fon(
        oss3_fon_b_,
        [this](double f) { set_oss3_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS3(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS3(E_micro); },
        Config1DNR::post_scf_preset());
}

double REKS44Space::optimize_oss4_fon(const std::vector<double>& E_micro) {
    return optimize_1d_config_fon(
        oss4_fon_a_,
        [this](double f) { set_oss4_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS4(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS4(E_micro); },
        Config1DNR::post_scf_preset());
}

void REKS44Space::compute_weight_derivs_OSS3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS3 weight derivatives w.r.t. m_b
    // (a,c) OSS pair (fixed), (b,d) GVB pair (optimized)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    // OSS3 FONs
    const double mb = oss3_fon_b_;
    const double md = oss3_fon_d_;

    // x = m_b * m_d, dx/dm_b = m_d - m_b (since m_d = 2 - m_b)
    const double x = mb * md;
    const double dx_dmb = md - mb;          // = (2 - m_b) - m_b = 2 - 2*m_b
    const double d2x_dmb2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dmb = df_dx * dx_dmb;
    const double d2f_dmb2 = d2f_dx2 * dx_dmb * dx_dmb + df_dx * d2x_dmb2;

    // (a,c) coupling: L32 singlet (C = mb/2 + 1), L12 triplet (constant)
    dC_dfon[32] = 0.5;

    // (b,d) coupling
    dC_dfon[20] = -df_dmb;
    dC_dfon[21] = +df_dmb;
    d2C_dfon2[20] = -d2f_dmb2;
    d2C_dfon2[21] = +d2f_dmb2;

    // Closed-shell L=2: C_2 = m_d/4 = (2-m_b)/4
    dC_dfon[2] = -0.25;
}

void REKS44Space::compute_weight_derivs_OSS4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m_a
    // (b,d) OSS pair (fixed), (a,c) GVB pair (optimized)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    // OSS4 FONs
    const double ma = oss4_fon_a_;
    const double mc = oss4_fon_c_;

    // x = m_a * m_c, dx/dm_a = m_c - m_a (since m_c = 2 - m_a)
    const double x = ma * mc;
    const double dx_dma = mc - ma;          // = (2 - m_a) - m_a = 2 - 2*m_a
    const double d2x_dma2 = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double df_dma = df_dx * dx_dma;
    const double d2f_dma2 = d2f_dx2 * dx_dma * dx_dma + df_dx * d2x_dma2;

    // (a,c) coupling
    dC_dfon[32] = -df_dma;
    dC_dfon[12] = +df_dma;
    d2C_dfon2[32] = -d2f_dma2;
    d2C_dfon2[12] = +d2f_dma2;

    // (b,d) coupling: L20 singlet (C = ma/2 + 1), L21 triplet (constant)
    dC_dfon[20] = 0.5;

    // Closed-shell L1: C = m_c/4 = (2-m_a)/4
    dC_dfon[1] = -0.25;
}

// --- Section 4: Weight Derivatives (w.r.t. PPS FONs) ---

void REKS44Space::compute_config_weight_derivs(int K, int pair_idx,
    std::vector<double>& dC, std::vector<double>& d2C) const {
    switch (K) {
        case 0: compute_weight_derivs_PPS(dC, d2C, pair_idx); break;
        case 1: compute_weight_derivs_OSS1(dC, d2C, pair_idx); break;
        case 2: compute_weight_derivs_OSS2(dC, d2C, pair_idx); break;
        default:
            dC.assign(n_microstates(), 0.0);
            d2C.assign(n_microstates(), 0.0);
            break;
    }
}

void REKS44Space::compute_weight_derivs_PPS(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // PPS weight derivatives (exact product-GVB, un-FACTed)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double x_ad = n_a * n_d;
    const double x_bc = n_b * n_c;

    const double f_ad = f_interp(x_ad);
    const double f_bc = f_interp(x_bc);
    const double df_ad_dx = df_interp(x_ad);
    const double d2f_ad_dx2 = d2f_interp(x_ad);
    const double df_bc_dx = df_interp(x_bc);
    const double d2f_bc_dx2 = d2f_interp(x_bc);

    if (pair_idx == 0) {
        // Derivatives w.r.t. n_a (n_d = 2 - n_a)
        const double dx_ad_dna = n_d - n_a;
        const double d2x_ad_dna2 = -2.0;
        const double df_ad_dna = df_ad_dx * dx_ad_dna;
        const double d2f_ad_dna2 = d2f_ad_dx2 * dx_ad_dna * dx_ad_dna + df_ad_dx * d2x_ad_dna2;

        // Closed-shell (unchanged)
        dC_dfon[0] = +n_b / 4.0;
        dC_dfon[1] = +n_c / 4.0;
        dC_dfon[2] = -n_b / 4.0;
        dC_dfon[3] = -n_c / 4.0;

        // L4,L5: d/dn_a of (+-0.50 * f_bc * n_a) = +-0.50 * f_bc
        dC_dfon[4] = -0.50 * f_bc;
        dC_dfon[5] = +0.50 * f_bc;

        // L6,L7: d/dn_a of (+-0.50 * f_ad * n_b) = +-0.50 * df_ad/dn_a * n_b
        dC_dfon[6] = -0.50 * df_ad_dna * n_b;
        dC_dfon[7] = +0.50 * df_ad_dna * n_b;
        d2C_dfon2[6] = -0.50 * d2f_ad_dna2 * n_b;
        d2C_dfon2[7] = +0.50 * d2f_ad_dna2 * n_b;

        // L14,L15: d/dn_a of (+-0.50 * f_ad * n_c) = +-0.50 * df_ad/dn_a * n_c
        dC_dfon[14] = -0.50 * df_ad_dna * n_c;
        dC_dfon[15] = +0.50 * df_ad_dna * n_c;
        d2C_dfon2[14] = -0.50 * d2f_ad_dna2 * n_c;
        d2C_dfon2[15] = +0.50 * d2f_ad_dna2 * n_c;

        // L16,L17: d/dn_a of (+-0.50 * f_bc * n_d) = +-0.50 * f_bc * (-1)
        dC_dfon[16] = -0.50 * f_bc;
        dC_dfon[17] = +0.50 * f_bc;

    } else if (pair_idx == 1) {
        // Derivatives w.r.t. n_b (n_c = 2 - n_b)
        const double dx_bc_dnb = n_c - n_b;
        const double d2x_bc_dnb2 = -2.0;
        const double df_bc_dnb = df_bc_dx * dx_bc_dnb;
        const double d2f_bc_dnb2 = d2f_bc_dx2 * dx_bc_dnb * dx_bc_dnb + df_bc_dx * d2x_bc_dnb2;

        // Closed-shell (unchanged)
        dC_dfon[0] = +n_a / 4.0;
        dC_dfon[1] = -n_a / 4.0;
        dC_dfon[2] = +n_d / 4.0;
        dC_dfon[3] = -n_d / 4.0;

        // L4,L5: d/dn_b of (+-0.50 * f_bc * n_a) = +-0.50 * df_bc/dn_b * n_a
        dC_dfon[4] = -0.50 * df_bc_dnb * n_a;
        dC_dfon[5] = +0.50 * df_bc_dnb * n_a;
        d2C_dfon2[4] = -0.50 * d2f_bc_dnb2 * n_a;
        d2C_dfon2[5] = +0.50 * d2f_bc_dnb2 * n_a;

        // L6,L7: d/dn_b of (+-0.50 * f_ad * n_b) = +-0.50 * f_ad
        dC_dfon[6] = -0.50 * f_ad;
        dC_dfon[7] = +0.50 * f_ad;

        // L14,L15: d/dn_b of (+-0.50 * f_ad * (2-n_b)) = +/-0.50 * f_ad
        dC_dfon[14] = +0.50 * f_ad;
        dC_dfon[15] = -0.50 * f_ad;

        // L16,L17: d/dn_b of (+-0.50 * f_bc * n_d) = +-0.50 * df_bc/dn_b * n_d
        dC_dfon[16] = +0.50 * df_bc_dnb * n_d;
        dC_dfon[17] = -0.50 * df_bc_dnb * n_d;
        d2C_dfon2[16] = +0.50 * d2f_bc_dnb2 * n_d;
        d2C_dfon2[17] = -0.50 * d2f_bc_dnb2 * n_d;
    }
}

void REKS44Space::compute_weight_derivs_OSS1(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS1 uses its OWN FONs (n'_a, n'_d) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS1 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS44Space::compute_weight_derivs_OSS2(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2,
    int pair_idx) const {

    // OSS2 uses its OWN FONs (n'_b, n'_c) that are separate from PPS FONs (n_a, n_b).
    // For PPS FON optimization (pair_idx = 0 or 1), OSS2 weights are independent.
    // All derivatives w.r.t. n_a and n_b are zero.

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);
}

void REKS44Space::compute_config_weight_mixed_derivs(int K, int /*pair_i*/, int /*pair_j*/,
    std::vector<double>& d2C_mixed) const {
    d2C_mixed.assign(n_microstates(), 0.0);
    if (K != 0) return;  // Only PPS (K=0) has non-zero cross-derivatives

    const double n_a = pairs_[0].fon_p;
    const double n_d = pairs_[0].fon_q;
    const double n_b = pairs_[1].fon_p;
    const double n_c = pairs_[1].fon_q;

    const double x_ad = n_a * n_d;
    const double x_bc = n_b * n_c;
    const double df_ad_dna = df_interp(x_ad) * (n_d - n_a);
    const double df_bc_dnb = df_interp(x_bc) * (n_c - n_b);

    // CS: d2C/(dn_a dn_b)
    d2C_mixed[0] = +1.0 / 4.0;
    d2C_mixed[1] = -1.0 / 4.0;
    d2C_mixed[2] = -1.0 / 4.0;
    d2C_mixed[3] = +1.0 / 4.0;

    // OS: d2/(dn_a dn_b) of PPS product-GVB weights
    // L4,L5: d2/(dn_a dn_b) of (+-0.50 * f_bc * n_a) = +-0.50 * df_bc/dn_b
    d2C_mixed[4] = -0.50 * df_bc_dnb;
    d2C_mixed[5] = +0.50 * df_bc_dnb;
    // L6,L7: d2/(dn_a dn_b) of (+-0.50 * f_ad * n_b) = +-0.50 * df_ad/dn_a
    d2C_mixed[6] = -0.50 * df_ad_dna;
    d2C_mixed[7] = +0.50 * df_ad_dna;
    // L14,L15: d2/(dn_a dn_b) of (+-0.50 * f_ad * (2-n_b)) = +/-0.50 * df_ad/dn_a
    d2C_mixed[14] = +0.50 * df_ad_dna;
    d2C_mixed[15] = -0.50 * df_ad_dna;
    // L16,L17: d2/(dn_a dn_b) of (+-0.50 * f_bc * (2-n_a)) = -/+0.50 * df_bc/dn_b
    d2C_mixed[16] = -0.50 * df_bc_dnb;
    d2C_mixed[17] = +0.50 * df_bc_dnb;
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
    // Derivatives of OSS1 weights w.r.t. n'_a (oss1_fon_a_)
    // OSS1 weights: L4=+na', L5=-0.5*na', L9/L11=-0.5*f_ad', L10/L12=+0.5*f_ad',
    //               L16=-0.5*nd', L17=+nd'

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double na_prime = oss1_fon_a_;
    const double nd_prime = oss1_fon_d_;  // = 2 - na_prime
    const double x = na_prime * nd_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    const double dx_dna = nd_prime - na_prime;
    const double d2x_dna2 = -2.0;
    const double df_dna = df_dx * dx_dna;
    const double d2f_dna2 = d2f_dx2 * dx_dna * dx_dna + df_dx * d2x_dna2;

    // L4: d/dna' of (+1.0 * na') = +1.0
    dC_dfon[4] = +1.0;
    // L5: d/dna' of (-0.5 * na') = -0.5
    dC_dfon[5] = -0.5;

    // Four-open (a,d) coupling: L9,L10,L11,L12
    dC_dfon[9]  = -0.5 * df_dna;
    dC_dfon[10] = +0.5 * df_dna;
    dC_dfon[11] = -0.5 * df_dna;
    dC_dfon[12] = +0.5 * df_dna;
    d2C_dfon2[9]  = -0.5 * d2f_dna2;
    d2C_dfon2[10] = +0.5 * d2f_dna2;
    d2C_dfon2[11] = -0.5 * d2f_dna2;
    d2C_dfon2[12] = +0.5 * d2f_dna2;

    // L16: d/dna' of (-0.5 * (2-na')) = +0.5
    dC_dfon[16] = +0.5;
    // L17: d/dna' of (+1.0 * (2-na')) = -1.0
    dC_dfon[17] = -1.0;
}

void REKS44Space::compute_weight_derivs_OSS2_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // Derivatives of OSS2 weights w.r.t. n'_b (oss2_fon_b_)
    // OSS2 weights: L6=+nb', L7=-0.5*nb', L8/L13=+0.5*f_bc', L9/L11=-0.5*f_bc',
    //               L14=+nc', L15=-0.5*nc'

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double nb_prime = oss2_fon_b_;
    const double nc_prime = oss2_fon_c_;  // = 2 - nb_prime
    const double x = nb_prime * nc_prime;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);

    const double dx_dnb = nc_prime - nb_prime;
    const double d2x_dnb2 = -2.0;
    const double df_dnb = df_dx * dx_dnb;
    const double d2f_dnb2 = d2f_dx2 * dx_dnb * dx_dnb + df_dx * d2x_dnb2;

    // L6: d/dnb' of (+1.0 * nb') = +1.0
    dC_dfon[6] = +1.0;
    // L7: d/dnb' of (-0.5 * nb') = -0.5
    dC_dfon[7] = -0.5;

    // Four-open (b,c) coupling: L8,L9,L11,L13
    dC_dfon[8]  = +0.5 * df_dnb;
    dC_dfon[9]  = -0.5 * df_dnb;
    dC_dfon[11] = -0.5 * df_dnb;
    dC_dfon[13] = +0.5 * df_dnb;
    d2C_dfon2[8]  = +0.5 * d2f_dnb2;
    d2C_dfon2[9]  = -0.5 * d2f_dnb2;
    d2C_dfon2[11] = -0.5 * d2f_dnb2;
    d2C_dfon2[13] = +0.5 * d2f_dnb2;

    // L14: d/dnb' of (+1.0 * (2-nb')) = -1.0
    dC_dfon[14] = -1.0;
    // L15: d/dnb' of (-0.5 * (2-nb')) = +0.5
    dC_dfon[15] = +0.5;
}

// --- Section 6: FON Solver Hooks ---

void REKS44Space::configure_fon_solver(const FONSolverConfig& config) {
    REKSActiveSpace::configure_fon_solver(config);
    coupling_threshold_ = config.coupling_threshold;
}

std::vector<bool> REKS44Space::detect_fon_symmetry(
    const std::vector<double>& E_micro) const {
    const double symmetry_threshold = 1.0e-3;
    double E_ad_asymmetry = std::abs((E_micro[0] + E_micro[1]) - (E_micro[2] + E_micro[3]));
    double E_bc_asymmetry = std::abs((E_micro[0] + E_micro[2]) - (E_micro[1] + E_micro[3]));
    return {E_ad_asymmetry < symmetry_threshold, E_bc_asymmetry < symmetry_threshold};
}

void REKS44Space::apply_pre_optimization_constraints(
    const std::vector<double>& E_micro, std::vector<double>& fon) {
    if (coupling_threshold_ > 0.0 && static_cast<int>(E_micro.size()) >= 8) {
        double E_closed = (E_micro[0] + E_micro[1] + E_micro[2] + E_micro[3]) / 4.0;
        double E_coup_ad = (E_micro[4] + E_micro[5]) / 2.0;
        double E_coup_bc = (E_micro[6] + E_micro[7]) / 2.0;

        double dad = std::abs(E_coup_ad - E_closed);
        double dbc = std::abs(E_coup_bc - E_closed);

        if (dad < coupling_threshold_) {
            fon[0] = 2.0;
            set_pair_fon(0, 2.0);
        }
        if (dbc < coupling_threshold_) {
            fon[1] = 2.0;
            set_pair_fon(1, 2.0);
        }
    }
}

void REKS44Space::optimize_config_fons(
    const std::vector<double>& E_micro, const FONSolverContext& ctx) {
    // OSS1 FON Optimization
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", get_oss1_fon_a());
    }

    optimize_1d_config_fon(
        get_oss1_fon_a(),
        [this](double f) { set_oss1_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS1(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS1(E_micro); },
        Config1DNR::scf_embedded_preset("OSS1", ctx.debug_level));

    // OSS2 FON Optimization
    if (ctx.debug_level >= 1) {
        outfile->Printf("\n  === OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", get_oss2_fon_b());
    }

    optimize_1d_config_fon(
        get_oss2_fon_b(),
        [this](double f) { set_oss2_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS2(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS2(E_micro); },
        Config1DNR::scf_embedded_preset("OSS2", ctx.debug_level));

    if (ctx.debug_level >= 1) {
        outfile->Printf("  OSS1 FON: n'_a=%12.8f (n'_d=%12.8f)\n",
                        get_oss1_fon_a(), 2.0 - get_oss1_fon_a());
        outfile->Printf("  OSS2 FON: n'_b=%12.8f (n'_c=%12.8f)\n",
                        get_oss2_fon_b(), 2.0 - get_oss2_fon_b());
    }
}

void REKS44Space::optimize_inter_pair_fons(const std::vector<double>& E_micro,
                                            int debug_level) {
    if (inter_pair_fons_optimized_) return;

    // Save initial FONs for reporting
    double mb_init = get_oss3_fon_b();
    double ma_init = get_oss4_fon_a();

    // Optimize OSS3 FON (m_b)
    double mb_opt = optimize_oss3_fon(E_micro);

    // Optimize OSS4 FON (m_a)
    double ma_opt = optimize_oss4_fon(E_micro);

    if (debug_level >= 1) {
        outfile->Printf("\n  OSS3/OSS4 FON Optimization (POST-SCF):\n");
        outfile->Printf("    OSS3: m_b = %.6f -> %.6f (m_d = %.6f)\n",
                        mb_init, mb_opt, 2.0 - mb_opt);
        outfile->Printf("    OSS4: m_a = %.6f -> %.6f (m_c = %.6f)\n",
                        ma_init, ma_opt, 2.0 - ma_opt);

        outfile->Printf("    E_OSS3 = %.10f Ha\n", compute_energy_for_config(3, E_micro));
        outfile->Printf("    E_OSS4 = %.10f Ha\n", compute_energy_for_config(4, E_micro));
    }

    inter_pair_fons_optimized_ = true;

    if (debug_level >= 1) {
        outfile->Printf("    W_ac = %.10f\n", lagrangians_[2]);
        outfile->Printf("    W_bd = %.10f\n", lagrangians_[3]);
    }
}

}  // namespace reks
}  // namespace psi
