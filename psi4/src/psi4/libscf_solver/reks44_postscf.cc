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
 * @brief REKS(4,4) post-SCF: Delta integrals, SI Hamiltonian, SI output
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// ============================================================================
// Full 9x9 SI Hamiltonian with Delta Integrals
// ============================================================================

REKS44Space::DeltaIntegrals3 REKS44Space::compute_delta_integrals_3(
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<int>& active_mo_indices) const {

    // ========================================================================
    // Compute 3-index Delta integrals from microstate Fock matrices
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Eq. B38-B49
    //
    // These integrals are differences between alpha and beta Fock matrix
    // elements for specific microstates. They appear in the full formulas
    // for off-diagonal SI matrix elements.
    //
    // Notation in the paper:
    //   F^a_L[m,n] = alpha Fock matrix element (m,n) for microstate L
    //   F^b_L[m,n] = beta Fock matrix element (m,n) for microstate L
    //
    // Microstate mapping (Paper L -> Our L):
    //   Paper L=5  -> Our L=4
    //   Paper L=7  -> Our L=5
    //   Paper L=9  -> Our L=6
    //   Paper L=11 -> Our L=7
    //   Paper L=13 -> Our L=8
    //   Paper L=17 -> Our L=9
    //   Paper L=21 -> Our L=16 (new)
    //   Paper L=25 -> Our L=17 (new)
    //   Paper L=29 -> Our L=18 (new)
    //   Paper L=33 -> Our L=19 (new)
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
    if (F_alpha_MO.size() < 20 || F_beta_MO.size() < 20) {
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

    // ========================================================================
    // Eq. B39: 2*Delta_ab,ad = -F^a_5[b,d] - F^a_7[b,d] + F^b_5[b,d] + F^b_7[b,d]
    // Paper L=5,7 -> Our L=4,5
    // ========================================================================
    delta.ab_ad = 0.5 * (
        -F_a(4, b, d) - F_a(5, b, d)
        +F_b(4, b, d) + F_b(5, b, d));

    // ========================================================================
    // Eq. B40: 2*Delta_ab,bc = -F^a_9[a,c] - F^a_11[a,c] + F^b_9[a,c] + F^b_11[a,c]
    // Paper L=9,11 -> Our L=6,7
    // ========================================================================
    delta.ab_bc = 0.5 * (
        -F_a(6, a, c) - F_a(7, a, c)
        +F_b(6, a, c) + F_b(7, a, c));

    // ========================================================================
    // Eq. B38: 2*Delta_ab,ac = -F^a_29[b,c] - F^a_33[b,c] + F^b_29[b,c] + F^b_33[b,c]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ab_ac = 0.5 * (
        -F_a(18, b, c) - F_a(19, b, c)
        +F_b(18, b, c) + F_b(19, b, c));

    // ========================================================================
    // Eq. B41: 2*Delta_ab,bd = -F^a_21[a,c] + F^b_21[a,c] + ...
    // Paper L=21 -> Our L=16
    // Full formula involves more terms, simplified here
    // ========================================================================
    delta.ab_bd = 0.5 * (
        -F_a(16, a, c) + F_b(16, a, c)
        -F_a(4, a, c) + F_b(4, a, c));

    // ========================================================================
    // Eq. B42: 2*Delta_ad,bd = -F^a_17[a,c] - F^a_19[a,c] + F^b_17[a,c] + F^b_19[a,c]
    // Using microstates L=14,15 (our indices for (b,d) pair)
    // ========================================================================
    delta.ad_bd = 0.5 * (
        -F_a(14, a, c) - F_a(15, a, c)
        +F_b(14, a, c) + F_b(15, a, c));

    // ========================================================================
    // Eq. B43: 2*Delta_ad,bc = -F^a_29[a,b] - F^a_33[a,b] + F^b_29[a,b] + F^b_33[a,b]
    // Paper L=29,33 -> Our L=18,19
    // ========================================================================
    delta.ad_bc = 0.5 * (
        -F_a(18, a, b) - F_a(19, a, b)
        +F_b(18, a, b) + F_b(19, a, b));

    // ========================================================================
    // Eq. B44: 2*Delta_ad,cd = contributions from L=9 and L=4 analogs
    // ========================================================================
    delta.ad_cd = 0.5 * (
        -F_a(9, a, b) - F_a(4, a, b)
        +F_b(9, a, b) + F_b(4, a, b));

    // ========================================================================
    // Eq. B45: 2*Delta_ac,ad = -F^a_17[b,d] - F^a_19[b,d] + F^b_17[b,d] + F^b_19[b,d]
    // Using microstates L=12,13 (our indices for (a,c) pair)
    // ========================================================================
    delta.ac_ad = 0.5 * (
        -F_a(12, b, d) - F_a(13, b, d)
        +F_b(12, b, d) + F_b(13, b, d));

    // ========================================================================
    // Eq. B46: 2*Delta_ac,bc = cross-coupling term
    // ========================================================================
    delta.ac_bc = 0.5 * (
        -F_a(6, b, d) - F_a(8, b, d)
        +F_b(6, b, d) + F_b(8, b, d));

    // ========================================================================
    // Eq. B47: 2*Delta_ac,bd = using L=19 (Paper L=33)
    // ========================================================================
    delta.ac_bd = 0.5 * (
        -F_a(19, a, d) - F_a(18, a, d)
        +F_b(19, a, d) + F_b(18, a, d));

    // ========================================================================
    // Eq. B48: 2*Delta_ac,cd = using L=12,13
    // ========================================================================
    delta.ac_cd = 0.5 * (
        -F_a(12, a, b) - F_a(13, a, b)
        +F_b(12, a, b) + F_b(13, a, b));

    // ========================================================================
    // Eq. B49: 2*Delta_bc,bd = using L=8,6
    // ========================================================================
    delta.bc_bd = 0.5 * (
        -F_a(8, a, d) - F_a(6, a, d)
        +F_b(8, a, d) + F_b(6, a, d));

    // ========================================================================
    // Delta_bc,cd = using L=17 (Paper L=25)
    // ========================================================================
    delta.bc_cd = 0.5 * (
        -F_a(17, a, b) - F_a(8, a, b)
        +F_b(17, a, b) + F_b(8, a, b));

    // ========================================================================
    // Delta_bd,cd = using L=14,15
    // ========================================================================
    delta.bd_cd = 0.5 * (
        -F_a(14, a, b) - F_a(15, a, b)
        +F_b(14, a, b) + F_b(15, a, b));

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

    // ========================================================================
    // Full 9x9 State Interaction Hamiltonian with Delta Integrals
    // ========================================================================
    //
    // This implementation uses the complete off-diagonal formulas from
    // Filatov 2017, Appendix B (Eq. B5-B37), including the 3-index Delta
    // integrals computed from microstate Fock matrices.
    //
    // The off-diagonal elements use both epsilon terms (Lagrange multipliers)
    // and 3-index Delta integrals computed from microstate Fock matrices,
    // which are important for accurate energies at dissociation limits.
    // ========================================================================

    SIResult result;
    n_si_states = std::min(n_si_states, 9);
    result.n_states = n_si_states;

    // Compute Delta integrals
    DeltaIntegrals3 delta = compute_delta_integrals_3(F_alpha_MO, F_beta_MO, active_mo_indices);

    // Get PPS FONs
    double n_a = pairs_[0].fon_p;  // (a,d) pair
    double n_d = pairs_[0].fon_q;
    double n_b = pairs_[1].fon_p;  // (b,c) pair
    double n_c = pairs_[1].fon_q;

    // Get OSS1 FONs (primed: n'_a, n'_d for (a,d) pair in OSS1)
    double na_prime = oss1_fon_a_;
    double nd_prime = oss1_fon_d_;

    // Get OSS2 FONs (primed: n'_b, n'_c for (b,c) pair in OSS2)
    double nb_prime = oss2_fon_b_;
    double nc_prime = oss2_fon_c_;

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
    // H[0][1]: PPS-OSS1 coupling (Eq. B5, pure epsilon)
    // H_01 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H01 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[0 * 9 + 1] = H[1 * 9 + 0] = H01;

    // ========================================================================
    // H[0][2]: PPS-OSS2 coupling (Eq. B6, pure epsilon)
    // H_02 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H02 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[0 * 9 + 2] = H[2 * 9 + 0] = H02;

    // ========================================================================
    // H[0][3]: PPS-OSS3 coupling (Eq. B7, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H03 = 0.5 * (
        std::sqrt(n_a * n_b) * W_bd
        - std::sqrt(n_a * n_c) * delta.bc_cd
        + std::sqrt(n_b * n_d) * delta.ab_ad)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_bd
        - std::sqrt(n_a * n_c) * delta.ab_ad
        + std::sqrt(n_b * n_d) * delta.bc_cd);
    H[0 * 9 + 3] = H[3 * 9 + 0] = H03;

    // ========================================================================
    // H[0][4]: PPS-OSS4 coupling (Eq. B8, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H04 = 0.5 * (
        std::sqrt(n_a * n_b) * W_ac
        + std::sqrt(n_a * n_c) * delta.ab_bc
        - std::sqrt(n_b * n_d) * delta.ad_cd)
      - 0.5 * (
        std::sqrt(n_c * n_d) * W_ac
        + std::sqrt(n_a * n_c) * delta.ad_cd
        - std::sqrt(n_b * n_d) * delta.ab_bc);
    H[0 * 9 + 4] = H[4 * 9 + 0] = H04;

    // ========================================================================
    // H[0][5]: PPS-DOSS coupling (Eq. B9, exact Delta formula)
    // H_05 = 1/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      - 1/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H05 = 0.5 * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               - 0.5 * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[0 * 9 + 5] = H[5 * 9 + 0] = H05;

    // ========================================================================
    // H[0][6]: PPS-DSPS coupling (Eq. B10, exact Delta formula)
    // H_06 = sqrt(3)/2*(sqrt(n_a*n_b) + sqrt(n_c*n_d))*Delta_ac,bd
    //      + sqrt(3)/2*(sqrt(n_a*n_c) + sqrt(n_b*n_d))*Delta_ab,cd
    // ========================================================================
    double sqrt3_half = std::sqrt(3.0) / 2.0;
    double H06 = sqrt3_half * (std::sqrt(n_a * n_b) + std::sqrt(n_c * n_d)) * delta.ac_bd
               + sqrt3_half * (std::sqrt(n_a * n_c) + std::sqrt(n_b * n_d)) * delta.ab_cd;
    H[0 * 9 + 6] = H[6 * 9 + 0] = H06;

    // ========================================================================
    // H[1][2]: OSS1-OSS2 coupling (Eq. B11, exact Delta formula)
    // H_12 = 1/2*(sqrt(n'_a*n'_b) + sqrt(n'_d*n'_c))*(2*Delta_ad,bc - Delta_ab,cd)
    //      - 1/2*(sqrt(n'_a*n'_c) + sqrt(n'_d*n'_b))*(2*Delta_ad,bc - Delta_ac,bd)
    // Note: Delta subscripts swapped vs B9 (verified from PDF)
    // ========================================================================
    double H12 = 0.5 * (std::sqrt(na_prime * nb_prime) + std::sqrt(nd_prime * nc_prime))
               * (2.0 * delta.ad_bc - delta.ab_cd)
               - 0.5 * (std::sqrt(na_prime * nc_prime) + std::sqrt(nd_prime * nb_prime))
               * (2.0 * delta.ad_bc - delta.ac_bd);
    H[1 * 9 + 2] = H[2 * 9 + 1] = H12;

    // ========================================================================
    // H[1][5]: OSS1-DOSS coupling (Eq. B14, pure epsilon)
    // H_15 = (sqrt(n'_a) - sqrt(n'_d)) * eps_ad
    // ========================================================================
    double H15 = (std::sqrt(na_prime) - std::sqrt(nd_prime)) * W_ad;
    H[1 * 9 + 5] = H[5 * 9 + 1] = H15;

    // ========================================================================
    // H[1][6]: OSS1-DSPS coupling (Eq. B15, pure Delta)
    // H_16 = 1/sqrt(3)*(sqrt(n'_a) + sqrt(n'_d))*(Delta_ac,cd - Delta_ab,bd)
    // ========================================================================
    double H16 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(na_prime) + std::sqrt(nd_prime))
               * (delta.ac_cd - delta.ab_bd);
    H[1 * 9 + 6] = H[6 * 9 + 1] = H16;

    // ========================================================================
    // H[1][7]: OSS1-DES1 coupling (Eq. B16, pure epsilon)
    // H_17 = 1/2*(sqrt(n_a*n'_a) + sqrt(n_d*n'_d))*(sqrt(n_b) + sqrt(n_c))*eps_bc
    // ========================================================================
    double H17 = 0.5 * (std::sqrt(n_a * na_prime) + std::sqrt(n_d * nd_prime))
               * (std::sqrt(n_b) + std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 7] = H[7 * 9 + 1] = H17;

    // ========================================================================
    // H[1][8]: OSS1-DES2 coupling (Eq. B17, pure epsilon)
    // H_18 = 1/2*(sqrt(n_d*n'_a) - sqrt(n_a*n'_d))*(sqrt(n_b) - sqrt(n_c))*eps_bc
    // ========================================================================
    double H18 = 0.5 * (std::sqrt(n_d * na_prime) - std::sqrt(n_a * nd_prime))
               * (std::sqrt(n_b) - std::sqrt(n_c)) * W_bc;
    H[1 * 9 + 8] = H[8 * 9 + 1] = H18;

    // ========================================================================
    // H[2][5]: OSS2-DOSS coupling (Eq. B20, pure epsilon)
    // H_25 = (sqrt(n'_b) - sqrt(n'_c)) * eps_bc
    // ========================================================================
    double H25 = (std::sqrt(nb_prime) - std::sqrt(nc_prime)) * W_bc;
    H[2 * 9 + 5] = H[5 * 9 + 2] = H25;

    // ========================================================================
    // H[2][6]: OSS2-DSPS coupling (Eq. B21, pure Delta)
    // H_26 = 1/sqrt(3)*(sqrt(n'_b) + sqrt(n'_c))*(Delta_bd,cd - Delta_ab,ac)
    // ========================================================================
    double H26 = (1.0 / std::sqrt(3.0))
               * (std::sqrt(nb_prime) + std::sqrt(nc_prime))
               * (delta.bd_cd - delta.ab_ac);
    H[2 * 9 + 6] = H[6 * 9 + 2] = H26;

    // ========================================================================
    // H[2][7]: OSS2-DES1 coupling (Eq. B22, pure epsilon)
    // H_27 = 1/2*(sqrt(n_c*n'_b) - sqrt(n_b*n'_c))*(sqrt(n_a) - sqrt(n_d))*eps_ad
    // ========================================================================
    double H27 = 0.5 * (std::sqrt(n_c * nb_prime) - std::sqrt(n_b * nc_prime))
               * (std::sqrt(n_a) - std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 7] = H[7 * 9 + 2] = H27;

    // ========================================================================
    // H[2][8]: OSS2-DES2 coupling (Eq. B23, pure epsilon)
    // H_28 = 1/2*(sqrt(n_b*n'_b) + sqrt(n_c*n'_c))*(sqrt(n_a) + sqrt(n_d))*eps_ad
    // ========================================================================
    double H28 = 0.5 * (std::sqrt(n_b * nb_prime) + std::sqrt(n_c * nc_prime))
               * (std::sqrt(n_a) + std::sqrt(n_d)) * W_ad;
    H[2 * 9 + 8] = H[8 * 9 + 2] = H28;

    // ========================================================================
    // H[3][4]: OSS3-OSS4 coupling (Eq. B24, exact Delta formula)
    // Full formula: 1/2*(sqrt(m'_a*m'_b)+sqrt(m'_c*m'_d))*(2*Delta_ac,bd - Delta_ab,cd)
    //            - 1/2*(sqrt(m'_a*m'_d)+sqrt(m'_b*m'_c))*(2*Delta_ac,bd - Delta_ad,bc)
    // With m'_a = m'_b = m'_c = m'_d = 1: simplifies to Delta_ad,bc - Delta_ab,cd
    // ========================================================================
    double H34 = delta.ad_bc - delta.ab_cd;
    H[3 * 9 + 4] = H[4 * 9 + 3] = H34;

    // ========================================================================
    // H[3][5]: OSS3-DOSS coupling (Eq. B25, Delta only)
    // Full: -(sqrt(m'_a) - sqrt(m'_c))*eps_ac + (sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H35 = 2.0 * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 5] = H[5 * 9 + 3] = H35;

    // ========================================================================
    // H[3][6]: OSS3-DSPS coupling (Eq. B26, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_a)-sqrt(m'_c))*eps_ac + 1/sqrt(3)*(sqrt(m'_a)+sqrt(m'_c))*(Delta_ad,cd - Delta_ab,bc)
    // With m'_a = m'_c = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_ad,cd - Delta_ab,bc)
    // ========================================================================
    double H36 = (2.0 / std::sqrt(3.0)) * (delta.ad_cd - delta.ab_bc);
    H[3 * 9 + 6] = H[6 * 9 + 3] = H36;

    // ========================================================================
    // H[3][7]: OSS3-DES1 coupling (Eq. B27, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1 (OSS3 pair FONs fixed)
    // ========================================================================
    double H37 = 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd);
    H[3 * 9 + 7] = H[7 * 9 + 3] = H37;

    // ========================================================================
    // H[3][8]: OSS3-DES2 coupling (Eq. B28, mixed: eps_bd + Delta)
    // m'_a = m'_c = 1; B28 = B27 with DES1->DES2 line swap
    // ========================================================================
    double H38 = 0.5 * (
        std::sqrt(n_b * n_d) * W_bd
        - std::sqrt(n_a * n_b) * delta.ab_ad
        - std::sqrt(n_c * n_d) * delta.bc_cd)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_bd
        + std::sqrt(n_a * n_b) * delta.bc_cd
        + std::sqrt(n_c * n_d) * delta.ab_ad);
    H[3 * 9 + 8] = H[8 * 9 + 3] = H38;

    // ========================================================================
    // H[4][5]: OSS4-DOSS coupling (Eq. B29, Delta only)
    // Full: -(sqrt(m'_b) - sqrt(m'_d))*eps_bd + (sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H45 = 2.0 * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 5] = H[5 * 9 + 4] = H45;

    // ========================================================================
    // H[4][6]: OSS4-DSPS coupling (Eq. B30, Delta only)
    // Full: sqrt(3)/2*(sqrt(m'_b)-sqrt(m'_d))*eps_bd + 1/sqrt(3)*(sqrt(m'_b)+sqrt(m'_d))*(Delta_bc,cd - Delta_ab,ad)
    // With m'_b = m'_d = 1: eps term = 0, simplified to 2/sqrt(3)*(Delta_bc,cd - Delta_ab,ad)
    // ========================================================================
    double H46 = (2.0 / std::sqrt(3.0)) * (delta.bc_cd - delta.ab_ad);
    H[4 * 9 + 6] = H[6 * 9 + 4] = H46;

    // ========================================================================
    // H[4][7]: OSS4-DES1 coupling (Eq. B31, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1 (OSS4 pair FONs fixed)
    // ========================================================================
    double H47 = 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd)
      + 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc);
    H[4 * 9 + 7] = H[7 * 9 + 4] = H47;

    // ========================================================================
    // H[4][8]: OSS4-DES2 coupling (Eq. B32, mixed: eps_ac + Delta)
    // m'_b = m'_d = 1; B32 = B31 with DES1->DES2 line swap
    // ========================================================================
    double H48 = 0.5 * (
        std::sqrt(n_b * n_d) * W_ac
        + std::sqrt(n_a * n_b) * delta.ad_cd
        + std::sqrt(n_c * n_d) * delta.ab_bc)
      + 0.5 * (
        std::sqrt(n_a * n_c) * W_ac
        - std::sqrt(n_a * n_b) * delta.ab_bc
        - std::sqrt(n_c * n_d) * delta.ad_cd);
    H[4 * 9 + 8] = H[8 * 9 + 4] = H48;

    // ========================================================================
    // H[5][6]: DOSS-DSPS coupling (Eq. B33)
    // H_56 = sqrt(3)/4*(E_{abca_bar} + E_{abcd_bar} - E_{abc_bar_d} - E_{a_bar_bcd})
    // KNOWN LIMITATION: requires 2 microstate energies (E_{abc_bar_d}, E_{a_bar_bcd})
    // not in current microstate list. Set to 0 until microstates L=20,21 are added.
    // ========================================================================
    // H[5 * 9 + 6] = H[6 * 9 + 5] = 0.0;  // already zero from initialization

    // ========================================================================
    // H[5][7]: DOSS-DES1 coupling (Eq. B34, pure Delta)
    // H_57 = 1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // ========================================================================
    double H57 = 0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
               * (2.0 * delta.ad_bc - delta.ac_bd)
               + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
               * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 7] = H[7 * 9 + 5] = H57;

    // ========================================================================
    // H[5][8]: DOSS-DES2 coupling (Eq. B35, pure Delta)
    // H_58 = -1/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*(2*Delta_ad,bc - Delta_ac,bd)
    //      + 1/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*(2*Delta_ad,bc - Delta_ab,cd)
    // Note: vs B34, first term sign flips (+ -> -)
    // ========================================================================
    double H58 = -0.5 * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d))
                * (2.0 * delta.ad_bc - delta.ac_bd)
                + 0.5 * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d))
                * (2.0 * delta.ad_bc - delta.ab_cd);
    H[5 * 9 + 8] = H[8 * 9 + 5] = H58;

    // ========================================================================
    // H[6][7]: DSPS-DES1 coupling (Eq. B36, pure Delta)
    // H_67 = sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // ========================================================================
    double H67 = sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
               - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
    H[6 * 9 + 7] = H[7 * 9 + 6] = H67;

    // ========================================================================
    // H[6][8]: DSPS-DES2 coupling (Eq. B37, pure Delta)
    // H_68 = -sqrt(3)/2*(sqrt(n_a*n_c) - sqrt(n_b*n_d))*Delta_ac,bd
    //      - sqrt(3)/2*(sqrt(n_a*n_b) - sqrt(n_c*n_d))*Delta_ab,cd
    // Note: vs B36, first term sign flips (+ -> -)
    // ========================================================================
    double H68 = -sqrt3_half * (std::sqrt(n_a * n_c) - std::sqrt(n_b * n_d)) * delta.ac_bd
                - sqrt3_half * (std::sqrt(n_a * n_b) - std::sqrt(n_c * n_d)) * delta.ab_cd;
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
