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
 * @file reks44_postscf.cc
 * @brief REKS(4,4) post-SCF: inter-pair FON optimization, Delta integrals, SI Hamiltonian, SI output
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
// SI-only Configuration Weights (K=3..8)
// ============================================================================

void REKS44Space::compute_weights_OSS3(std::vector<double>& C_L) const {
    // OSS3: A[Psi_0(a,c) * Psi_1(b,d)]
    // (a,c) GVB pair (optimized m'_a), (b,d) OSS pair (fixed at 1)
    // Source: ssr44f.txt lines 859-867

    C_L.assign(n_microstates(), 0.0);

    const double ma = oss3_fon_a_;
    const double mc = oss3_fon_c_;
    const double f = f_interp(ma * mc);

    // (a,c) GVB pair microstates
    C_L[20] = +ma;
    C_L[21] = -ma / 2.0;
    C_L[35] = +mc;
    C_L[36] = -mc / 2.0;

    // (b,d) OSS coupling microstates (through f_interp)
    C_L[9]  = -f / 2.0;
    C_L[8]  = +f / 2.0;
    C_L[29] = -f / 2.0;
    C_L[12] = +f / 2.0;
}

void REKS44Space::compute_weights_OSS4(std::vector<double>& C_L) const {
    // OSS4: A[Psi_1(a,c) * Psi_0(b,d)]
    // (b,d) GVB pair (optimized m'_b), (a,c) OSS pair (fixed at 1)
    // Source: ssr44f.txt lines 965-973

    C_L.assign(n_microstates(), 0.0);

    const double mb = oss4_fon_b_;
    const double md = oss4_fon_d_;
    const double f = f_interp(mb * md);

    // (b,d) GVB pair microstates
    C_L[24] = +mb;
    C_L[25] = -mb / 2.0;
    C_L[32] = +md;
    C_L[31] = -md / 2.0;

    // (a,c) OSS coupling microstates (through f_interp)
    C_L[9]  = -f / 2.0;
    C_L[10] = +f / 2.0;
    C_L[29] = -f / 2.0;
    C_L[13] = +f / 2.0;
}

void REKS44Space::compute_weights_DOSS(std::vector<double>& C_L) const {
    // DOSS: Double Open-Shell Singlet (Configuration K=5)
    // Fully open-shell microstates, constant weights (all FONs = 1)
    // Reference: ssr44f.txt lines 1801-1807, C_L^[DOSS_SPS1_0, DOSS_SPS1_0]

    C_L.assign(n_microstates(), 0.0);

    C_L[8]  = -0.50;   // |a,b,c,d_|
    C_L[9]  = +1.50;   // |a,b,c_,d_|
    C_L[10] = -0.50;   // |a,b,c_,d|
    C_L[11] = +1.50;   // |a,b_,c,d_|
    C_L[12] = -0.50;   // |a,b_,c,d|
    C_L[13] = -0.50;   // |a,b_,c_,d_|
}

void REKS44Space::compute_weights_DSPS(std::vector<double>& C_L) const {
    // DSPS: Double Single-Pair Singlet (Configuration K=6)
    // Reference: ssr44f.txt lines 1811-1818 (DOSS_SPS1_1 diagonal)
    // Uses fully open-shell microstates L8-L13 plus cross-pair L29.
    // All coefficients are constants (no FON dependence).

    C_L.assign(n_microstates(), 0.0);

    C_L[8]  = -0.50;   // |a,b,c,d_|
    C_L[9]  = +0.50;   // |a,b,c_,d_|
    C_L[10] = -0.50;   // |a,b,c_,d|
    C_L[11] = +0.50;   // |a,b_,c,d_|
    C_L[12] = -0.50;   // |a,b_,c,d|
    C_L[13] = -0.50;   // |a,b_,c_,d_|
    C_L[29] = +2.00;   // |a,b_,c_,d|
}

void REKS44Space::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1: Doubly Excited Singlet type 1
    // Uses PPS FONs but different weight formulas (swapped CS, flipped bc sign)

    C_L.assign(n_microstates(), 0.0);
    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double f_interp_ad = f_interp(n0_a * n0_d);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    // Closed-shell weights
    C_L[0] = n0_a * n0_c / 4.0;
    C_L[1] = n0_a * n0_b / 4.0;
    C_L[2] = n0_c * n0_d / 4.0;
    C_L[3] = n0_b * n0_d / 4.0;

    // (b,c) pair coupling
    C_L[4] = +0.50 * f_interp_bc * n0_a;
    C_L[5] = -0.50 * f_interp_bc * n0_a;

    // (a,d) pair coupling
    C_L[6] = -0.50 * f_interp_ad * n0_c;
    C_L[7] = +0.50 * f_interp_ad * n0_c;

    // Cross-pair OS microstates
    C_L[14] = -0.50 * f_interp_ad * n0_b;
    C_L[15] = +0.50 * f_interp_ad * n0_b;
    C_L[16] = -0.50 * f_interp_bc * n0_d;
    C_L[17] = +0.50 * f_interp_bc * n0_d;
}

void REKS44Space::compute_weights_DES2(std::vector<double>& C_L) const {
    // DES2: Doubly Excited Singlet type 2
    // Uses PPS FONs but different weight formulas

    C_L.assign(n_microstates(), 0.0);

    // Use PPS FONs
    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double f_interp_ad = f_interp(n0_a * n0_d);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    // Closed-shell weights
    C_L[0] = n0_b * n0_d / 4.0;
    C_L[1] = n0_c * n0_d / 4.0;
    C_L[2] = n0_a * n0_b / 4.0;
    C_L[3] = n0_a * n0_c / 4.0;

    // (b,c) pair coupling
    C_L[4] = -0.50 * f_interp_bc * n0_d;
    C_L[5] = +0.50 * f_interp_bc * n0_d;

    // (a,d) pair coupling
    C_L[6] = +0.50 * f_interp_ad * n0_b;
    C_L[7] = -0.50 * f_interp_ad * n0_b;

    // Cross-pair OS microstates
    C_L[14] = +0.50 * f_interp_ad * n0_c;
    C_L[15] = -0.50 * f_interp_ad * n0_c;
    C_L[16] = +0.50 * f_interp_bc * n0_a;
    C_L[17] = -0.50 * f_interp_bc * n0_a;
}

// ============================================================================
// Inter-pair FON Optimization (OSS3/OSS4, post-SCF)
// ============================================================================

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
        oss3_fon_a_,
        [this](double f) { set_oss3_fon_a(f); },
        [this, &E_micro]() { return compute_gradient_OSS3(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS3(E_micro); },
        Config1DNR::post_scf_preset());
}

double REKS44Space::optimize_oss4_fon(const std::vector<double>& E_micro) {
    return optimize_1d_config_fon(
        oss4_fon_b_,
        [this](double f) { set_oss4_fon_b(f); },
        [this, &E_micro]() { return compute_gradient_OSS4(E_micro); },
        [this, &E_micro]() { return compute_hessian_OSS4(E_micro); },
        Config1DNR::post_scf_preset());
}

void REKS44Space::compute_weight_derivs_OSS3_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS3 weight derivatives w.r.t. m'_a
    // (a,c) GVB pair (optimized m'_a), (b,d) OSS pair (fixed)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double ma = oss3_fon_a_;
    const double mc = oss3_fon_c_;

    // x = m'_a * m'_c, dx/dm'_a = m'_c - m'_a (since m'_c = 2 - m'_a)
    const double x = ma * mc;
    const double dx = mc - ma;              // = 2 - 2*m'_a
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    // (a,c) GVB pair: L20(+ma), L21(-ma/2), L35(+mc), L36(-mc/2)
    dC_dfon[20] = +1.0;
    dC_dfon[21] = -0.5;
    dC_dfon[35] = -1.0;        // d(mc)/d(ma) = -1
    dC_dfon[36] = +0.5;        // d(-mc/2)/d(ma) = +0.5

    // (b,d) OSS coupling: L9(-f/2), L8(+f/2), L29(-f/2), L12(+f/2)
    dC_dfon[9]  = -dF / 2.0;
    dC_dfon[8]  = +dF / 2.0;
    dC_dfon[29] = -dF / 2.0;
    dC_dfon[12] = +dF / 2.0;

    d2C_dfon2[9]  = -d2F / 2.0;
    d2C_dfon2[8]  = +d2F / 2.0;
    d2C_dfon2[29] = -d2F / 2.0;
    d2C_dfon2[12] = +d2F / 2.0;
}

void REKS44Space::compute_weight_derivs_OSS4_oss_fon(
    std::vector<double>& dC_dfon,
    std::vector<double>& d2C_dfon2) const {
    // OSS4 weight derivatives w.r.t. m'_b
    // (b,d) GVB pair (optimized m'_b), (a,c) OSS pair (fixed)

    dC_dfon.assign(n_microstates(), 0.0);
    d2C_dfon2.assign(n_microstates(), 0.0);

    const double mb = oss4_fon_b_;
    const double md = oss4_fon_d_;

    // x = m'_b * m'_d, dx/dm'_b = m'_d - m'_b (since m'_d = 2 - m'_b)
    const double x = mb * md;
    const double dx = md - mb;              // = 2 - 2*m'_b
    const double d2x = -2.0;

    const double df_dx = df_interp(x);
    const double d2f_dx2 = d2f_interp(x);
    const double dF = df_dx * dx;
    const double d2F = d2f_dx2 * dx * dx + df_dx * d2x;

    // (b,d) GVB pair: L24(+mb), L25(-mb/2), L32(+md), L31(-md/2)
    dC_dfon[24] = +1.0;
    dC_dfon[25] = -0.5;
    dC_dfon[32] = -1.0;        // d(md)/d(mb) = -1
    dC_dfon[31] = +0.5;        // d(-md/2)/d(mb) = +0.5

    // (a,c) OSS coupling: L9(-f/2), L10(+f/2), L29(-f/2), L13(+f/2)
    dC_dfon[9]  = -dF / 2.0;
    dC_dfon[10] = +dF / 2.0;
    dC_dfon[29] = -dF / 2.0;
    dC_dfon[13] = +dF / 2.0;

    d2C_dfon2[9]  = -d2F / 2.0;
    d2C_dfon2[10] = +d2F / 2.0;
    d2C_dfon2[29] = -d2F / 2.0;
    d2C_dfon2[13] = +d2F / 2.0;
}

void REKS44Space::optimize_inter_pair_fons(const std::vector<double>& E_micro,
                                            int debug_level) {
    if (inter_pair_fons_optimized_) return;

    // Save initial FONs for reporting
    double ma_init = get_oss3_fon_a();
    double mb_init = get_oss4_fon_b();

    // Optimize OSS3 FON (m'_a for (a,c) GVB pair)
    double ma_opt = optimize_oss3_fon(E_micro);

    // Optimize OSS4 FON (m'_b for (b,d) GVB pair)
    double mb_opt = optimize_oss4_fon(E_micro);

    if (debug_level >= 1) {
        outfile->Printf("\n  OSS3/OSS4 FON Optimization (POST-SCF):\n");
        outfile->Printf("    OSS3: m'_a = %.6f -> %.6f (m'_c = %.6f)\n",
                        ma_init, ma_opt, 2.0 - ma_opt);
        outfile->Printf("    OSS4: m'_b = %.6f -> %.6f (m'_d = %.6f)\n",
                        mb_init, mb_opt, 2.0 - mb_opt);

        outfile->Printf("    E_OSS3 = %.10f Ha\n", compute_energy_for_config(3, E_micro));
        outfile->Printf("    E_OSS4 = %.10f Ha\n", compute_energy_for_config(4, E_micro));
    }

    inter_pair_fons_optimized_ = true;

    if (debug_level >= 1) {
        outfile->Printf("    W_ac = %.10f\n", lagrangians_[2]);
        outfile->Printf("    W_bd = %.10f\n", lagrangians_[3]);
    }
}

// ============================================================================
// Full 9x9 SI Hamiltonian with Delta Integrals
// ============================================================================

REKS44Space::DeltaIntegrals3 REKS44Space::compute_delta_integrals_3(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices) const {

    // ========================================================================
    // 3-index Delta integrals: differences of alpha/beta Fock matrix elements
    // for specific microstates. Used in off-diagonal SI Hamiltonian elements.
    //
    // Delta_pq,rs = 1/2 * sum_L [ -F^a_L[i,j] + F^b_L[i,j] ]
    // where L runs over microstates specific to each orbital pair combination,
    // and (i,j) are the relevant active orbital indices.
    //
    // Microstate indices follow gen ordering (see init_microstates).
    // ========================================================================

    DeltaIntegrals3 delta;

    // Extract active orbital indices (0-indexed within active space)
    // Note: These are MO indices, but we access them as indices into the
    // submatrix of active orbitals only
    if (active_mo_indices.size() < 4) {
        return delta;  // Return zeros if indices not provided
    }

    // Active orbitals: a=0, b=1, c=2, d=3 in the active space
    // The Fock matrices F_alpha_MO[L]->get(i,j) are indexed in MO basis
    const int a = active_mo_indices[0];
    const int b = active_mo_indices[1];
    const int c = active_mo_indices[2];
    const int d = active_mo_indices[3];

    // Verify we have enough microstates
    if (F_alpha_MO.size() < 37 || F_beta_MO.size() < 37) {
        // Not enough microstates for Delta integrals, return simplified version
        return delta;
    }

    // Helper lambda to safely access Fock matrix elements from SharedMatrix
    auto F_a = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_alpha_MO.size())) return 0.0;
        if (!F_alpha_MO[L]) return 0.0;
        if (i >= F_alpha_MO[L]->rowspi()[0] || j >= F_alpha_MO[L]->colspi()[0]) return 0.0;
        return F_alpha_MO[L]->get(i, j);
    };

    auto F_b = [&](int L, int i, int j) -> double {
        if (L >= static_cast<int>(F_beta_MO.size())) return 0.0;
        if (!F_beta_MO[L]) return 0.0;
        if (i >= F_beta_MO[L]->rowspi()[0] || j >= F_beta_MO[L]->colspi()[0]) return 0.0;
        return F_beta_MO[L]->get(i, j);
    };

    // Delta_ab,ad: L6 (ad singlet, spec b) + L7 (ad triplet, spec b), element [b,d]
    delta.ab_ad = 0.5 * (
        -F_a(6, b, d) - F_a(7, b, d)
        +F_b(6, b, d) + F_b(7, b, d));

    // Delta_ab,bc: L4 (bc singlet, spec a) + L5 (bc triplet, spec a), element [a,c]
    delta.ab_bc = 0.5 * (
        -F_a(4, a, c) - F_a(5, a, c)
        +F_b(4, a, c) + F_b(5, a, c));

    // Delta_ab,ac: L9 (|a,b,c_,d_|) + L29 (|a,b_,c_,d|), element [b,c]
    delta.ab_ac = 0.5 * (
        -F_a(9, b, c) - F_a(29, b, c)
        +F_b(9, b, c) + F_b(29, b, c));

    // Delta_ab,bd: L24 (|a,b,b_,c_|) + L6 (ad singlet, spec b), element [a,c]
    delta.ab_bd = 0.5 * (
        -F_a(24, a, c) + F_b(24, a, c)
        -F_a(6, a, c) + F_b(6, a, c));

    // Delta_ad,bd: L20 (bd singlet) + L21 (bd triplet), element [a,c]
    delta.ad_bd = 0.5 * (
        -F_a(20, a, c) - F_a(21, a, c)
        +F_b(20, a, c) + F_b(21, a, c));

    // Delta_ad,bc: L9 (|a,b,c_,d_|) + L29 (|a,b_,c_,d|), element [a,b]
    delta.ad_bc = 0.5 * (
        -F_a(9, a, b) - F_a(29, a, b)
        +F_b(9, a, b) + F_b(29, a, b));

    // Delta_ad,cd: L14 (ad singlet, spec c) + L6 (ad singlet, spec b), element [a,b]
    delta.ad_cd = 0.5 * (
        -F_a(14, a, b) - F_a(6, a, b)
        +F_b(14, a, b) + F_b(6, a, b));

    // Delta_ac,ad: L32 (ac singlet) + L12 (ac triplet), element [b,d]
    delta.ac_ad = 0.5 * (
        -F_a(32, b, d) - F_a(12, b, d)
        +F_b(32, b, d) + F_b(12, b, d));

    // Delta_ac,bc: L4 (bc singlet, spec a) + L17 (bc singlet, spec d), element [b,d]
    delta.ac_bc = 0.5 * (
        -F_a(4, b, d) - F_a(17, b, d)
        +F_b(4, b, d) + F_b(17, b, d));

    // Delta_ac,bd: L29 (|a,b_,c_,d|) + L9 (|a,b,c_,d_|), element [a,d]
    delta.ac_bd = 0.5 * (
        -F_a(29, a, d) - F_a(9, a, d)
        +F_b(29, a, d) + F_b(9, a, d));

    // Delta_ab,cd: L9 (|a,b,c_,d_|) + L29 (|a,b_,c_,d|), element [c,d]
    delta.ab_cd = 0.5 * (
        -F_a(9, c, d) - F_a(29, c, d)
        +F_b(9, c, d) + F_b(29, c, d));

    // Delta_ac,cd: L32 (ac singlet) + L12 (ac triplet), element [a,b]
    delta.ac_cd = 0.5 * (
        -F_a(32, a, b) - F_a(12, a, b)
        +F_b(32, a, b) + F_b(12, a, b));

    // Delta_bc,bd: L17 (bc singlet, spec d) + L4 (bc singlet, spec a), element [a,d]
    delta.bc_bd = 0.5 * (
        -F_a(17, a, d) - F_a(4, a, d)
        +F_b(17, a, d) + F_b(4, a, d));

    // Delta_bc,cd: L35 (|b,c,c_,d_|) + L17 (bc singlet, spec d), element [a,b]
    delta.bc_cd = 0.5 * (
        -F_a(35, a, b) - F_a(17, a, b)
        +F_b(35, a, b) + F_b(17, a, b));

    // Delta_bd,cd: L20 (bd singlet) + L21 (bd triplet), element [a,b]
    delta.bd_cd = 0.5 * (
        -F_a(20, a, b) - F_a(21, a, b)
        +F_b(20, a, b) + F_b(21, a, b));

    return delta;
}

REKSActiveSpace::SIResult REKS44Space::compute_SI_energies(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    int n_si_states) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_ad = lagrangians[0];
    double W_bc = lagrangians[1];
    double W_ac = lagrangians.size() > 2 ? lagrangians[2] : 0.0;
    double W_bd = lagrangians.size() > 3 ? lagrangians[3] : 0.0;
    double W_ab = lagrangians.size() > 4 ? lagrangians[4] : 0.0;
    double W_cd = lagrangians.size() > 5 ? lagrangians[5] : 0.0;

    // Full 9x9 SI Hamiltonian: off-diagonal elements use Lagrange multipliers
    // (epsilon terms) and 3-index Delta integrals from microstate Fock matrices.

    SIResult result;
    n_si_states = std::min(n_si_states, 9);
    result.n_states = n_si_states;

    // Compute Delta integrals
    DeltaIntegrals3 delta = compute_delta_integrals_3(F_alpha_MO, F_beta_MO, active_mo_indices);

    // Get PPS FONs
    double n0_a = pairs_[0].fon_p;  // (a,d) pair
    double n0_d = pairs_[0].fon_q;
    double n0_b = pairs_[1].fon_p;  // (b,c) pair
    double n0_c = pairs_[1].fon_q;

    // Get OSS1 FONs (m0_a, m0_d for (a,d) pair in OSS1)
    double m0_a = oss1_fon_a_;
    double m0_d = oss1_fon_d_;

    // Get OSS2 FONs (m0_b, m0_c for (b,c) pair in OSS2)
    double m0_b = oss2_fon_b_;
    double m0_c = oss2_fon_c_;

    // OSS3 inter-pair FONs (a,c GVB pair)
    double m1_a = oss3_fon_a_;
    double m1_c = oss3_fon_c_;
    double sm1_a = std::sqrt(m1_a);
    double sm1_c = std::sqrt(m1_c);

    // OSS4 inter-pair FONs (b,d GVB pair)
    double m1_b = oss4_fon_b_;
    double m1_d = oss4_fon_d_;
    double sm1_b = std::sqrt(m1_b);
    double sm1_d = std::sqrt(m1_d);

    // Compute all 9 diagonal energies
    double diag[9];
    for (int K = 0; K < 9; ++K) {
        diag[K] = compute_energy_for_config(K, E_micro);
    }

    // Build 9x9 Hamiltonian (row-major)
    double H[81];
    std::fill(H, H + 81, 0.0);

    // Diagonal elements
    for (int i = 0; i < 9; ++i) {
        H[i * 9 + i] = diag[i];
    }

    // ========================================================================
    // H[0][1]: PPS-OSS1 coupling (pure epsilon)
    // H_01 = 1/2*(sqrt(n0_a*m0_a) + sqrt(n0_d*m0_d))*(sqrt(n0_b) - sqrt(n0_c))*eps_bc
    // ========================================================================
    double H01 = 0.5 * (std::sqrt(n0_a * m0_a) + std::sqrt(n0_d * m0_d))
               * (std::sqrt(n0_b) - std::sqrt(n0_c)) * W_bc;
    H[0 * 9 + 1] = H[1 * 9 + 0] = H01;

    // ========================================================================
    // H[0][2]: PPS-OSS2 coupling (pure epsilon)
    // H_02 = 1/2*(sqrt(n0_b*m0_b) + sqrt(n0_c*m0_c))*(sqrt(n0_a) - sqrt(n0_d))*eps_ad
    // ========================================================================
    double H02 = 0.5 * (std::sqrt(n0_b * m0_b) + std::sqrt(n0_c * m0_c))
               * (std::sqrt(n0_a) - std::sqrt(n0_d)) * W_ad;
    H[0 * 9 + 2] = H[2 * 9 + 0] = H02;

    // ========================================================================
    // H[0][3]: PPS-OSS3 coupling (mixed: eps_bd + Delta, full m' dependence)
    // Group1 *= sm1_a, Group2 *= sm1_c
    // ========================================================================
    double H03 = 0.5 * sm1_a * (
        std::sqrt(n0_a * n0_b) * W_bd
        - std::sqrt(n0_a * n0_c) * delta.bc_cd
        + std::sqrt(n0_b * n0_d) * delta.ab_ad)
      - 0.5 * sm1_c * (
        std::sqrt(n0_c * n0_d) * W_bd
        - std::sqrt(n0_a * n0_c) * delta.ab_ad
        + std::sqrt(n0_b * n0_d) * delta.bc_cd);
    H[0 * 9 + 3] = H[3 * 9 + 0] = H03;

    // ========================================================================
    // H[0][4]: PPS-OSS4 coupling (mixed: eps_ac + Delta, full m' dependence)
    // Group1 *= sm1_b, Group2 *= sm1_d
    // ========================================================================
    double H04 = 0.5 * sm1_b * (
        std::sqrt(n0_a * n0_b) * W_ac
        + std::sqrt(n0_a * n0_c) * delta.ab_bc
        - std::sqrt(n0_b * n0_d) * delta.ad_cd)
      - 0.5 * sm1_d * (
        std::sqrt(n0_c * n0_d) * W_ac
        + std::sqrt(n0_a * n0_c) * delta.ad_cd
        - std::sqrt(n0_b * n0_d) * delta.ab_bc);
    H[0 * 9 + 4] = H[4 * 9 + 0] = H04;

    // ========================================================================
    // H[0][5]: PPS-DOSS coupling (exact Delta formula)
    // H_05 = 1/2*(sqrt(n0_a*n0_b) + sqrt(n0_c*n0_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      - 1/2*(sqrt(n0_a*n0_c) + sqrt(n0_b*n0_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H05 = 0.5 * (std::sqrt(n0_a * n0_b) + std::sqrt(n0_c * n0_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               - 0.5 * (std::sqrt(n0_a * n0_c) + std::sqrt(n0_b * n0_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[0 * 9 + 5] = H[5 * 9 + 0] = H05;

    // ========================================================================
    // H[0][6]: PPS-DSPS coupling (exact Delta formula from ssr44f.txt lines 456-467)
    // 6 K2c integrals: 3 normal + 3 cross (cross = 2*normal for same-pair,
    //   K2c(a,d|b_,c_) is inherently cross with no normal counterpart)
    // H_06 = 5/(2*sqrt(3)) * (snab+sncd) * delta.ac_bd
    //       + 1/sqrt(3) * (snab+snac+snbd+sncd) * delta.ad_bc
    //       + 5/(2*sqrt(3)) * (snac+snbd) * delta.ab_cd
    // ========================================================================
    double sqrt3_half = std::sqrt(3.0) / 2.0;
    double c_5_2s3 = 5.0 / (2.0 * std::sqrt(3.0));  // 5/(2*sqrt(3)) = 1.44338
    double c_1_s3 = 1.0 / std::sqrt(3.0);             // 1/sqrt(3)     = 0.57735
    double snab = std::sqrt(n0_a * n0_b), sncd = std::sqrt(n0_c * n0_d);
    double snac = std::sqrt(n0_a * n0_c), snbd = std::sqrt(n0_b * n0_d);
    double H06 = c_5_2s3 * (snab + sncd) * delta.ac_bd
               + c_1_s3 * (snab + snac + snbd + sncd) * delta.ad_bc
               + c_5_2s3 * (snac + snbd) * delta.ab_cd;
    H[0 * 9 + 6] = H[6 * 9 + 0] = H06;

    // ========================================================================
    // H[0][7]: PPS-DES1 coupling (pure epsilon)
    // H_07 = 1/2*(sqrt(n0_a*m0_d) - sqrt(n0_d*m0_a))*(sqrt(n0_b) - sqrt(n0_c))*eps_bc
    // Ref: ssr44f.txt lines 395-399 (L4, L17 epsilon terms)
    // ========================================================================
    double H07 = 0.5 * (std::sqrt(n0_a * m0_d) - std::sqrt(n0_d * m0_a))
               * (std::sqrt(n0_b) - std::sqrt(n0_c)) * W_bc;
    H[0 * 9 + 7] = H[7 * 9 + 0] = H07;

    // ========================================================================
    // H[0][8]: PPS-DES2 coupling (pure epsilon)
    // H_08 = 1/2*(sqrt(n0_b*m0_c) - sqrt(n0_c*m0_b))*(sqrt(n0_a) - sqrt(n0_d))*eps_ad
    // Ref: ssr44f.txt lines 400-404 (L6, L14 epsilon terms)
    // ========================================================================
    double H08 = 0.5 * (std::sqrt(n0_b * m0_c) - std::sqrt(n0_c * m0_b))
               * (std::sqrt(n0_a) - std::sqrt(n0_d)) * W_ad;
    H[0 * 9 + 8] = H[8 * 9 + 0] = H08;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling (exact Delta formula)
    // H_12 = 1/2*(sqrt(m0_a*m0_b) + sqrt(m0_d*m0_c))*(2*Delta_ad,bc - Delta_ab,cd)
    //      - 1/2*(sqrt(m0_a*m0_c) + sqrt(m0_d*m0_b))*(2*Delta_ad,bc - Delta_ac,bd)
    // Note: Delta subscripts swapped vs H[0][5]
    // ========================================================================
    double H12 = 0.5 * (std::sqrt(m0_a * m0_b) + std::sqrt(m0_d * m0_c))
               * (2.0 * delta.ad_bc - delta.ab_cd)
               - 0.5 * (std::sqrt(m0_a * m0_c) + std::sqrt(m0_d * m0_b))
               * (2.0 * delta.ad_bc - delta.ac_bd);
    H[1 * 9 + 2] = H[2 * 9 + 1] = H12;

    // ========================================================================
    // H[1][3]: OSS1-OSS3 coupling (epsilon W_cd + K2b deltas)
    // Microstates L20, L35. Ref: ssr44f.txt lines 650-656.
    // ========================================================================
    double H13 = 0.5 * (std::sqrt(m0_a * m1_a) - std::sqrt(m0_d * m1_c)) * W_cd
               + 0.5 * (std::sqrt(m0_a * m1_a) + std::sqrt(m0_d * m1_c)) * delta.bc_bd
               + 0.5 * (std::sqrt(m0_a * m1_c) + std::sqrt(m0_d * m1_a)) * delta.ac_ad;
    H[1 * 9 + 3] = H[3 * 9 + 1] = H13;

    // ========================================================================
    // H[1][4]: OSS1-OSS4 coupling (epsilon W_ab + K2b deltas)
    // Microstates L24, L32. Ref: ssr44f.txt lines 657-663.
    // ========================================================================
    double H14 = 0.5 * (std::sqrt(m0_d * m1_d) - std::sqrt(m0_a * m1_b)) * W_ab
               + 0.5 * (std::sqrt(m0_a * m1_d) + std::sqrt(m0_d * m1_b)) * delta.ad_bd
               + 0.5 * (std::sqrt(m0_a * m1_b) + std::sqrt(m0_d * m1_d)) * delta.ac_bc;
    H[1 * 9 + 4] = H[4 * 9 + 1] = H14;

    // ========================================================================
    // H[2][3]: OSS2-OSS3 coupling (epsilon W_ab + K2b deltas)
    // Microstates L20, L35. Ref: ssr44f.txt lines 759-765.
    // ========================================================================
    double H23 = 0.5 * (std::sqrt(m0_c * m1_c) - std::sqrt(m0_b * m1_a)) * W_ab
               + 0.5 * (std::sqrt(m0_b * m1_a) + std::sqrt(m0_c * m1_c)) * delta.ad_bd
               + 0.5 * (std::sqrt(m0_b * m1_c) + std::sqrt(m0_c * m1_a)) * delta.ac_bc;
    H[2 * 9 + 3] = H[3 * 9 + 2] = H23;

    // ========================================================================
    // H[2][4]: OSS2-OSS4 coupling (epsilon W_cd + K2b deltas)
    // Microstates L24, L32. Ref: ssr44f.txt lines 766-772.
    // ========================================================================
    double H24 = 0.5 * (std::sqrt(m0_b * m1_b) - std::sqrt(m0_c * m1_d)) * W_cd
               + 0.5 * (std::sqrt(m0_b * m1_d) + std::sqrt(m0_c * m1_b)) * delta.bc_bd
               + 0.5 * (std::sqrt(m0_b * m1_b) + std::sqrt(m0_c * m1_d)) * delta.ac_ad;
    H[2 * 9 + 4] = H[4 * 9 + 2] = H24;

    // ========================================================================
    // H[1][5]: OSS1-DOSS coupling (pure epsilon)
    // H_15 = (sqrt(m0_a) - sqrt(m0_d)) * eps_ad
    // ========================================================================
    double H15 = (std::sqrt(m0_a) - std::sqrt(m0_d)) * W_ad;
    H[1 * 9 + 5] = H[5 * 9 + 1] = H15;

    // ========================================================================
    // H[1][6]: OSS1-DSPS coupling (pure Delta)
    // H_16 = 1/sqrt(3)*(sqrt(m0_a) + sqrt(m0_d))*(Delta_ac,cd - Delta_ab,bd)
    // ========================================================================
    double H16 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(m0_a) + std::sqrt(m0_d))
               * (delta.ac_cd - delta.ab_bd);
    H[1 * 9 + 6] = H[6 * 9 + 1] = H16;

    // ========================================================================
    // H[1][7]: OSS1-DES1 coupling (pure E_L microstate energies)
    // H_17 = sqrt(m0_a*m0_d)*(E[4]-E[17]) + 0.5*sqrt(m0_a*m0_d)*(E[16]-E[5])
    //       + 0.25*(m0_a - m0_d)*(E[9] - E[10] + E[11] - E[12])
    // Ref: ssr44f.txt lines 688-700 (L4,L5,L9,L10,L11,L12,L16,L17)
    // ========================================================================
    double sm_ad = std::sqrt(m0_a * m0_d);
    double H17 = sm_ad * (E_micro[4] - E_micro[17])
               + 0.5 * sm_ad * (E_micro[16] - E_micro[5])
               + 0.25 * (m0_a - m0_d) * (E_micro[9] - E_micro[10] + E_micro[11] - E_micro[12]);
    H[1 * 9 + 7] = H[7 * 9 + 1] = H17;

    // ========================================================================
    // H[1][8]: OSS1-DES2 coupling (pure epsilon)
    // H_18 = 1/2*(sqrt(n0_d*m0_a) - sqrt(n0_a*m0_d))*(sqrt(n0_b) - sqrt(n0_c))*eps_bc
    // ========================================================================
    double H18 = 0.5 * (std::sqrt(n0_d * m0_a) - std::sqrt(n0_a * m0_d))
               * (std::sqrt(n0_b) - std::sqrt(n0_c)) * W_bc;
    H[1 * 9 + 8] = H[8 * 9 + 1] = H18;

    // ========================================================================
    // H[2][5]: OSS2-DOSS coupling (pure epsilon)
    // H_25 = (sqrt(m0_b) - sqrt(m0_c)) * eps_bc
    // ========================================================================
    double H25 = (std::sqrt(m0_b) - std::sqrt(m0_c)) * W_bc;
    H[2 * 9 + 5] = H[5 * 9 + 2] = H25;

    // ========================================================================
    // H[2][6]: OSS2-DSPS coupling (pure Delta)
    // H_26 = 1/sqrt(3)*(sqrt(m0_b) + sqrt(m0_c))*(Delta_bd,cd - Delta_ab,ac)
    // ========================================================================
    double H26 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(m0_b) + std::sqrt(m0_c))
               * (delta.bd_cd - delta.ab_ac);
    H[2 * 9 + 6] = H[6 * 9 + 2] = H26;

    // ========================================================================
    // H[2][7]: OSS2-DES1 coupling (pure epsilon)
    // H_27 = 1/2*(sqrt(n0_c*m0_b) - sqrt(n0_b*m0_c))*(sqrt(n0_a) - sqrt(n0_d))*eps_ad
    // ========================================================================
    double H27 = 0.5 * (std::sqrt(n0_c * m0_b) - std::sqrt(n0_b * m0_c))
               * (std::sqrt(n0_a) - std::sqrt(n0_d)) * W_ad;
    H[2 * 9 + 7] = H[7 * 9 + 2] = H27;

    // ========================================================================
    // H[2][8]: OSS2-DES2 coupling (pure E_L microstate energies)
    // H_28 = sqrt(m0_b*m0_c)*(E[6]-E[14]) + 0.5*sqrt(m0_b*m0_c)*(E[15]-E[7])
    //       + 0.25*(m0_b - m0_c)*(E[9] - E[8] + E[11] - E[13])
    // Ref: ssr44f.txt lines 806-818 (L6,L7,L8,L9,L11,L13,L14,L15)
    // ========================================================================
    double sm_bc = std::sqrt(m0_b * m0_c);
    double H28 = sm_bc * (E_micro[6] - E_micro[14])
               + 0.5 * sm_bc * (E_micro[15] - E_micro[7])
               + 0.25 * (m0_b - m0_c) * (E_micro[9] - E_micro[8] + E_micro[11] - E_micro[13]);
    H[2 * 9 + 8] = H[8 * 9 + 2] = H28;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling (exact Delta formula, full m' dependence)
    // H_34 = 1/2*(sqrt(m1_a*m1_b)+sqrt(m1_c*m1_d))*(2*Delta_ac,bd - Delta_ab,cd)
    //      - 1/2*(sqrt(m1_a*m1_d)+sqrt(m1_b*m1_c))*(2*Delta_ac,bd - Delta_ad,bc)
    // ========================================================================
    double H34 = 0.5 * (sm1_a * sm1_b + sm1_c * sm1_d) * (2.0 * delta.ac_bd - delta.ab_cd)
               - 0.5 * (sm1_a * sm1_d + sm1_b * sm1_c) * (2.0 * delta.ac_bd - delta.ad_bc);
    H[3 * 9 + 4] = H[4 * 9 + 3] = H34;

    // ========================================================================
    // H[3][5]: OSS3-DOSS coupling (eps_ac + Delta, full m' dependence)
    // H_35 = -0.5*(sm1_a - sm1_c)*W_ac + 0.5*(sm1_a + sm1_c)*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H35 = -0.5 * (sm1_a - sm1_c) * W_ac
               + 0.5 * (sm1_a + sm1_c) * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 5] = H[5 * 9 + 3] = H35;

    // ========================================================================
    // H[3][6]: OSS3-DSPS coupling (eps_ac + Delta, full m' dependence)
    // H_36 = sqrt(3)/2*(sm1_a - sm1_c)*W_ac + 1/(2*sqrt(3))*(sm1_a + sm1_c)*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H36 = sqrt3_half * (sm1_a - sm1_c) * W_ac
               + (1.0 / (2.0 * std::sqrt(3.0))) * (sm1_a + sm1_c) * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 6] = H[6 * 9 + 3] = H36;

    // ========================================================================
    // H[3][7]: OSS3-DES1 coupling (mixed: eps_bd + Delta, full m' dependence)
    // Group1 *= sm1_a, Group2 *= sm1_c
    // ========================================================================
    double H37 = 0.5 * sm1_a * (
        std::sqrt(n0_a * n0_c) * W_bd
        + std::sqrt(n0_a * n0_b) * delta.bc_cd
        + std::sqrt(n0_c * n0_d) * delta.ab_ad)
      + 0.5 * sm1_c * (
        std::sqrt(n0_b * n0_d) * W_bd
        - std::sqrt(n0_a * n0_b) * delta.ab_ad
        - std::sqrt(n0_c * n0_d) * delta.bc_cd);
    H[3 * 9 + 7] = H[7 * 9 + 3] = H37;

    // ========================================================================
    // H[3][8]: OSS3-DES2 coupling (mixed: eps_bd + Delta, full m' dependence)
    // Group1 *= sm1_a, Group2 *= sm1_c (swapped groups vs H37)
    // ========================================================================
    double H38 = 0.5 * sm1_a * (
        std::sqrt(n0_b * n0_d) * W_bd
        - std::sqrt(n0_a * n0_b) * delta.ab_ad
        - std::sqrt(n0_c * n0_d) * delta.bc_cd)
      + 0.5 * sm1_c * (
        std::sqrt(n0_a * n0_c) * W_bd
        + std::sqrt(n0_a * n0_b) * delta.bc_cd
        + std::sqrt(n0_c * n0_d) * delta.ab_ad);
    H[3 * 9 + 8] = H[8 * 9 + 3] = H38;

    // ========================================================================
    // H[4][5]: OSS4-DOSS coupling (eps_bd + Delta, full m' dependence)
    // H_45 = -0.5*(sm1_b - sm1_d)*W_bd + 0.5*(sm1_b + sm1_d)*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H45 = -0.5 * (sm1_b - sm1_d) * W_bd
               + 0.5 * (sm1_b + sm1_d) * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 5] = H[5 * 9 + 4] = H45;

    // ========================================================================
    // H[4][6]: OSS4-DSPS coupling (eps_bd + Delta, full m' dependence)
    // H_46 = sqrt(3)/2*(sm1_b - sm1_d)*W_bd + 1/(2*sqrt(3))*(sm1_b + sm1_d)*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H46 = sqrt3_half * (sm1_b - sm1_d) * W_bd
               + (1.0 / (2.0 * std::sqrt(3.0))) * (sm1_b + sm1_d) * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 6] = H[6 * 9 + 4] = H46;

    // ========================================================================
    // H[4][7]: OSS4-DES1 coupling (mixed: eps_ac + Delta, full m' dependence)
    // Group1 *= sm1_b, Group2 *= sm1_d
    // ========================================================================
    double H47 = 0.5 * sm1_b * (
        std::sqrt(n0_a * n0_c) * W_ac
        - std::sqrt(n0_a * n0_b) * delta.ab_bc
        - std::sqrt(n0_c * n0_d) * delta.ad_cd)
      + 0.5 * sm1_d * (
        std::sqrt(n0_b * n0_d) * W_ac
        + std::sqrt(n0_a * n0_b) * delta.ad_cd
        + std::sqrt(n0_c * n0_d) * delta.ab_bc);
    H[4 * 9 + 7] = H[7 * 9 + 4] = H47;

    // ========================================================================
    // H[4][8]: OSS4-DES2 coupling (mixed: eps_ac + Delta, full m' dependence)
    // Group1 *= sm1_b, Group2 *= sm1_d (swapped groups vs H47)
    // ========================================================================
    double H48 = 0.5 * sm1_b * (
        std::sqrt(n0_b * n0_d) * W_ac
        + std::sqrt(n0_a * n0_b) * delta.ad_cd
        + std::sqrt(n0_c * n0_d) * delta.ab_bc)
      + 0.5 * sm1_d * (
        std::sqrt(n0_a * n0_c) * W_ac
        - std::sqrt(n0_a * n0_b) * delta.ab_bc
        - std::sqrt(n0_c * n0_d) * delta.ad_cd);
    H[4 * 9 + 8] = H[8 * 9 + 4] = H48;

    // ========================================================================
    // H[5][6]: DOSS-DSPS coupling (pure E[] microstate energies)
    // H_56 = sqrt(3)/2 * (E_L11 - E_L9)
    // where L9 = |a,b,c_,d_| and L11 = |a,b_,c,d_|
    // Source: ssr44.txt Step 8 Phase 2, line 9761-9763
    // ========================================================================
    double H56 = (std::sqrt(3.0) / 2.0) * (E_micro[11] - E_micro[9]);
    H[5 * 9 + 6] = H[6 * 9 + 5] = H56;

    // ========================================================================
    // H[5][7]: DOSS-DES1 coupling (pure epsilon)
    // H_57 = (sqrt(m0_a) + sqrt(m0_d)) * eps_ad
    // Ref: ssr44f.txt lines 1558-1562 (L9+L11 epsilon, all additive)
    // ========================================================================
    double H57 = (std::sqrt(m0_a) + std::sqrt(m0_d)) * W_ad;
    H[5 * 9 + 7] = H[7 * 9 + 5] = H57;

    // ========================================================================
    // H[5][8]: DOSS-DES2 coupling (pure epsilon)
    // H_58 = (sqrt(m0_b) + sqrt(m0_c)) * eps_bc
    // Ref: ssr44f.txt lines 1607-1611 (L9+L11 epsilon, all additive)
    // ========================================================================
    double H58 = (std::sqrt(m0_b) + std::sqrt(m0_c)) * W_bc;
    H[5 * 9 + 8] = H[8 * 9 + 5] = H58;

    // ========================================================================
    // H[6][7]: DSPS-DES1 coupling (exact Delta formula from ssr44f.txt lines 1190-1201)
    // H_67 = 5/(2*sqrt(3)) * A * delta.ac_bd
    //       + 1/sqrt(3) * (A-B) * delta.ad_bc
    //       - 5/(2*sqrt(3)) * B * delta.ab_cd
    //   where A = snac-snbd, B = snab-sncd
    // ========================================================================
    double A67 = std::sqrt(n0_a * n0_c) - std::sqrt(n0_b * n0_d);  // snac - snbd
    double B67 = std::sqrt(n0_a * n0_b) - std::sqrt(n0_c * n0_d);  // snab - sncd
    double H67 = c_5_2s3 * A67 * delta.ac_bd
               + c_1_s3 * (A67 - B67) * delta.ad_bc
               - c_5_2s3 * B67 * delta.ab_cd;
    H[6 * 9 + 7] = H[7 * 9 + 6] = H67;

    // ========================================================================
    // H[6][8]: DSPS-DES2 coupling (exact Delta formula from ssr44f.txt lines 1330-1341)
    // H_68 = -5/(2*sqrt(3)) * A * delta.ac_bd
    //        - 1/sqrt(3) * (A+B) * delta.ad_bc
    //        - 5/(2*sqrt(3)) * B * delta.ab_cd
    //   where A = snac-snbd, B = snab-sncd (same as H67)
    // ========================================================================
    double H68 = -c_5_2s3 * A67 * delta.ac_bd
                - c_1_s3 * (A67 + B67) * delta.ad_bc
                - c_5_2s3 * B67 * delta.ab_cd;
    H[6 * 9 + 8] = H[8 * 9 + 6] = H68;

    // Store full Hamiltonian in result
    result.hamiltonian.assign(H, H + 81);

    // ========================================================================
    // Diagonalize 9x9 symmetric Hamiltonian using Jacobi rotations
    // ========================================================================

    std::vector<double> eigenvalues, eigenvectors;
    jacobi_diagonalize(H, 9, eigenvalues, eigenvectors);

    // Store results (only up to n_si_states)
    result.energies.resize(n_si_states);
    result.coeffs.resize(n_si_states * n_si_states);

    for (int i = 0; i < n_si_states; ++i) {
        result.energies[i] = eigenvalues[i];
        for (int j = 0; j < n_si_states; ++j) {
            result.coeffs[i * n_si_states + j] = eigenvectors[j * 9 + i];
        }
    }

    return result;
}

void REKS44Space::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 9SI-3SA-REKS(4,4) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS  (Perfectly Paired Singlet) = %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_OSS1 (Open-Shell Singlet 1)     = %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);
    outfile->Printf("    E_DES1 (Doubly Excited Singlet 1) = %20.12f Ha\n", si_result.hamiltonian[7 * n + 7]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_ad (a,d pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_bc (b,c pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_ac (a,c inter-pair)             = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_bd (b,d inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 9SI eigenvalues
    int n_print = std::min(9, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  9SI-3SA-REKS(4,4) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 3) {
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
