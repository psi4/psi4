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
 * @file reks23_scheme0_spin0_4sa_6si_postscf.cc
 * @brief REKS(2,3) post-SCF: inter-pair FON optimization, Delta integrals, SI Hamiltonian, SI output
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
// SI-only Configuration Weights
// ============================================================================

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_DESb1(std::vector<double>& C_L) const {
    // DESb1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    const double f_interp_ab = f_interp(n0_a * n0_b);
    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    // C-matrix for GVB(2,3) group (a,b,c), scheme 0
    double a_s0 = std::sqrt(n0_a * 0.5);
    double b_s0 = std::sqrt(n0_b * 0.5);
    double c_s0 = std::sqrt(n0_c * 0.5);
    double s_s0 = std::sqrt(b_s0*b_s0 + c_s0*c_s0);
    double cs_c1[3] = {s_s0/a_s0, a_s0/s_s0, a_s0/s_s0};
    double cs_c2[3] = {0.0, -c_s0/(s_s0*b_s0), b_s0/(s_s0*c_s0)};

    C_L[0] = 0.5 * cs_c2[0] * cs_c2[0] * n0_a;
    C_L[1] = 0.5 * cs_c2[1] * cs_c2[1] * n0_b;
    C_L[2] = 0.5 * cs_c2[2] * cs_c2[2] * n0_c;
    C_L[3] = +1.0 * cs_c2[0] * cs_c2[1] * f_interp_ab;
    C_L[4] = -1.0 * cs_c2[0] * cs_c2[1] * f_interp_ab;
    C_L[5] = +1.0 * cs_c2[0] * cs_c2[2] * f_interp_ac;
    C_L[6] = -1.0 * cs_c2[0] * cs_c2[2] * f_interp_ac;
    C_L[7] = +1.0 * cs_c2[1] * cs_c2[2] * f_interp_bc;
    C_L[8] = -1.0 * cs_c2[1] * cs_c2[2] * f_interp_bc;
}

void REKS23_Scheme0_Spin0_4SA_6SI::compute_weights_DESa1(std::vector<double>& C_L) const {
    // DESa1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    const double f_interp_ab = f_interp(n0_a * n0_b);
    const double f_interp_ac = f_interp(n0_a * n0_c);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    // C-matrix for GVB(2,3) group (a,b,c), scheme 0
    double a_s0 = std::sqrt(n0_a * 0.5);
    double b_s0 = std::sqrt(n0_b * 0.5);
    double c_s0 = std::sqrt(n0_c * 0.5);
    double s_s0 = std::sqrt(b_s0*b_s0 + c_s0*c_s0);
    double cs_c1[3] = {s_s0/a_s0, a_s0/s_s0, a_s0/s_s0};
    double cs_c2[3] = {0.0, -c_s0/(s_s0*b_s0), b_s0/(s_s0*c_s0)};

    C_L[0] = 0.5 * cs_c1[0] * cs_c1[0] * n0_a;
    C_L[1] = 0.5 * cs_c1[1] * cs_c1[1] * n0_b;
    C_L[2] = 0.5 * cs_c1[2] * cs_c1[2] * n0_c;
    C_L[3] = +1.0 * cs_c1[0] * cs_c1[1] * f_interp_ab;
    C_L[4] = -1.0 * cs_c1[0] * cs_c1[1] * f_interp_ab;
    C_L[5] = +1.0 * cs_c1[0] * cs_c1[2] * f_interp_ac;
    C_L[6] = -1.0 * cs_c1[0] * cs_c1[2] * f_interp_ac;
    C_L[7] = +1.0 * cs_c1[1] * cs_c1[2] * f_interp_bc;
    C_L[8] = -1.0 * cs_c1[1] * cs_c1[2] * f_interp_bc;
}

// ============================================================================
// Full 6x6 SI Hamiltonian with Delta Integrals
// ============================================================================

namespace {

struct DeltaIntegrals {
    double ab_ac = 0.0;
    double ab_bc = 0.0;
    double ac_bc = 0.0;
};

DeltaIntegrals compute_deltas(
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& active_eri) {

    DeltaIntegrals delta;

    const int N = 3;
    const int N2 = 9;
    const int N3 = 27;
    delta.ab_ac = active_eri[1*N3 + 0*N2 + 2*N + 0];  // (b,a|c,a)
    delta.ab_bc = active_eri[0*N3 + 1*N2 + 2*N + 1];  // (a,b|c,b)
    delta.ac_bc = active_eri[0*N3 + 2*N2 + 1*N + 2];  // (a,c|b,c)

    return delta;
}

}  // anonymous namespace
void REKS23_Scheme0_Spin0_4SA_6SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& F_alpha_MO,
    const std::vector<SharedMatrix>& F_beta_MO,
    const std::vector<double>& lagrangians,
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& active_eri) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())
    double W_ab = lagrangians[0];
    double W_ac = lagrangians[1];
    double W_bc = lagrangians.size() > 2 ? lagrangians[2] : 0.0;

    // Compute Delta integrals
    auto delta = compute_deltas(F_alpha_MO, F_beta_MO, active_mo_indices, active_eri);

    // Get PPS FONs (pair-level: orbital determines source)
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    // C-matrix for GVB(2,3) group (a,b,c), scheme 0
    double a_s0 = std::sqrt(n0_a * 0.5);
    double b_s0 = std::sqrt(n0_b * 0.5);
    double c_s0 = std::sqrt(n0_c * 0.5);
    double s_s0 = std::sqrt(b_s0*b_s0 + c_s0*c_s0);
    double cs_c1[3] = {s_s0/a_s0, a_s0/s_s0, a_s0/s_s0};
    double cs_c2[3] = {0.0, -c_s0/(s_s0*b_s0), b_s0/(s_s0*c_s0)};

    // ========================================================================
    // H[0][1]: PPS1-OSSc1 coupling
    // ========================================================================
    double H0_1 = -std::sqrt(n0_b) * W_bc
                   - std::sqrt(n0_c) * W_bc
                   + std::sqrt(n0_a) * delta.ab_ac;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // ========================================================================
    // H[0][2]: PPS1-OSSb1 coupling
    // ========================================================================
    double H0_2 = std::sqrt(n0_a) * W_ac
                   - std::sqrt(n0_c) * W_ac
                   - std::sqrt(n0_b) * delta.ab_bc;
    H[0 * n + 2] = H[2 * n + 0] = H0_2;

    // ========================================================================
    // H[0][3]: PPS1-OSSa1 coupling
    // ========================================================================
    double H0_3 = std::sqrt(n0_a) * W_ab
                   - std::sqrt(n0_b) * W_ab
                   - std::sqrt(n0_c) * delta.ac_bc;
    H[0 * n + 3] = H[3 * n + 0] = H0_3;

    // H[0][4]: PPS1-DESb1 = 0
    H[0 * n + 4] = H[4 * n + 0] = 0.0;

    // H[0][5]: PPS1-DESa1 = 0
    H[0 * n + 5] = H[5 * n + 0] = 0.0;

    // ========================================================================
    // H[1][2]: OSSc1-OSSb1 coupling
    // ========================================================================
    double H1_2 = W_ab
                   + delta.ac_bc;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;

    // ========================================================================
    // H[1][3]: OSSc1-OSSa1 coupling
    // ========================================================================
    double H1_3 = W_ac
                   + delta.ab_bc;
    H[1 * n + 3] = H[3 * n + 1] = H1_3;

    // ========================================================================
    // H[1][4]: OSSc1-DESb1 coupling
    // ========================================================================
    double H1_4 = cs_c2[1] * std::sqrt(n0_b) * W_bc
                   + cs_c2[2] * std::sqrt(n0_c) * W_bc
                   + cs_c2[0] * std::sqrt(n0_a) * delta.ab_ac;
    H[1 * n + 4] = H[4 * n + 1] = H1_4;

    // ========================================================================
    // H[1][5]: OSSc1-DESa1 coupling
    // ========================================================================
    double H1_5 = cs_c1[1] * std::sqrt(n0_b) * W_bc
                   + cs_c1[2] * std::sqrt(n0_c) * W_bc
                   + cs_c1[0] * std::sqrt(n0_a) * delta.ab_ac;
    H[1 * n + 5] = H[5 * n + 1] = H1_5;

    // ========================================================================
    // H[2][3]: OSSb1-OSSa1 coupling
    // ========================================================================
    double H2_3 = W_bc
                   + delta.ab_ac;
    H[2 * n + 3] = H[3 * n + 2] = H2_3;

    // ========================================================================
    // H[2][4]: OSSb1-DESb1 coupling
    // ========================================================================
    double H2_4 = cs_c2[0] * std::sqrt(n0_a) * W_ac
                   + cs_c2[2] * std::sqrt(n0_c) * W_ac
                   + cs_c2[1] * std::sqrt(n0_b) * delta.ab_bc;
    H[2 * n + 4] = H[4 * n + 2] = H2_4;

    // ========================================================================
    // H[2][5]: OSSb1-DESa1 coupling
    // ========================================================================
    double H2_5 = cs_c1[0] * std::sqrt(n0_a) * W_ac
                   + cs_c1[2] * std::sqrt(n0_c) * W_ac
                   + cs_c1[1] * std::sqrt(n0_b) * delta.ab_bc;
    H[2 * n + 5] = H[5 * n + 2] = H2_5;

    // ========================================================================
    // H[3][4]: OSSa1-DESb1 coupling
    // ========================================================================
    double H3_4 = cs_c2[0] * std::sqrt(n0_a) * W_ab
                   + cs_c2[1] * std::sqrt(n0_b) * W_ab
                   + cs_c2[2] * std::sqrt(n0_c) * delta.ac_bc;
    H[3 * n + 4] = H[4 * n + 3] = H3_4;

    // ========================================================================
    // H[3][5]: OSSa1-DESa1 coupling
    // ========================================================================
    double H3_5 = cs_c1[0] * std::sqrt(n0_a) * W_ab
                   + cs_c1[1] * std::sqrt(n0_b) * W_ab
                   + cs_c1[2] * std::sqrt(n0_c) * delta.ac_bc;
    H[3 * n + 5] = H[5 * n + 3] = H3_5;

    // H[4][5]: DESb1-DESa1 = 0
    H[4 * n + 5] = H[5 * n + 4] = 0.0;
}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS23_Scheme0_Spin0_4SA_6SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS fractional occupation numbers
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = 2.0 - pairs_[0].fon_p - pairs_[1].fon_p;

    // C-matrix for GVB(2,3) group (a,b,c), scheme 0
    double a_s0 = std::sqrt(n0_a * 0.5);
    double b_s0 = std::sqrt(n0_b * 0.5);
    double c_s0 = std::sqrt(n0_c * 0.5);
    double s_s0 = std::sqrt(b_s0*b_s0 + c_s0*c_s0);
    double cs_c1[3] = {s_s0/a_s0, a_s0/s_s0, a_s0/s_s0};
    double cs_c2[3] = {0.0, -c_s0/(s_s0*b_s0), b_s0/(s_s0*c_s0)};
    // S[0][0]: PPS1
    double diag_0 = 0.5 * n0_a
                    + 0.5 * n0_b
                    + 0.5 * n0_c;
    S[0 * n + 0] = diag_0;
    // S[0][4]: PPS1-DESb1
    double S0_4 = 0.5 * cs_c2[0] * n0_a
                  - 0.5 * cs_c2[1] * n0_b
                  - 0.5 * cs_c2[2] * n0_c;
    S[0 * n + 4] = S[4 * n + 0] = S0_4;
    // S[0][5]: PPS1-DESa1
    double S0_5 = 0.5 * cs_c1[0] * n0_a
                  - 0.5 * cs_c1[1] * n0_b
                  - 0.5 * cs_c1[2] * n0_c;
    S[0 * n + 5] = S[5 * n + 0] = S0_5;
    // S[1][1]: OSSc1
    S[1 * n + 1] = 1.0;
    // S[2][2]: OSSb1
    S[2 * n + 2] = 1.0;
    // S[3][3]: OSSa1
    S[3 * n + 3] = 1.0;
    // S[4][4]: DESb1
    double diag_4 = 0.5 * cs_c2[0] * cs_c2[0] * n0_a
                    + 0.5 * cs_c2[1] * cs_c2[1] * n0_b
                    + 0.5 * cs_c2[2] * cs_c2[2] * n0_c;
    S[4 * n + 4] = diag_4;
    // S[4][5]: DESb1-DESa1
    double S4_5 = 0.5 * cs_c1[0] * cs_c2[0] * n0_a
                  + 0.5 * cs_c1[1] * cs_c2[1] * n0_b
                  + 0.5 * cs_c1[2] * cs_c2[2] * n0_c;
    S[4 * n + 5] = S[5 * n + 4] = S4_5;
    // S[5][5]: DESa1
    double diag_5 = 0.5 * cs_c1[0] * cs_c1[0] * n0_a
                    + 0.5 * cs_c1[1] * cs_c1[1] * n0_b
                    + 0.5 * cs_c1[2] * cs_c1[2] * n0_c;
    S[5 * n + 5] = diag_5;
}

void REKS23_Scheme0_Spin0_4SA_6SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 6SI-4SA-REKS(2,3) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS 1 (Perfectly Paired Singlet 1)= %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_OSSc1 1 (Open-Shell Singlet 1)  = %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);
    outfile->Printf("    E_OSSb1 1 (Open-Shell Singlet 1)  = %20.12f Ha\n", si_result.hamiltonian[2 * n + 2]);
    outfile->Printf("    E_OSSa1 1 (Open-Shell Singlet 1)  = %20.12f Ha\n", si_result.hamiltonian[3 * n + 3]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_ab (a,b pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_ac (a,c pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_bc (b,c inter-pair)             = %20.12f Ha\n", lagrangians_[2]);

    // 6SI eigenvalues
    int n_print = std::min(6, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  6SI-4SA-REKS(2,3) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 2) {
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
