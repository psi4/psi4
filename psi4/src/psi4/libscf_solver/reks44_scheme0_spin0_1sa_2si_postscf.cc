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
 * @file reks44_scheme0_spin0_1sa_2si_postscf.cc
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
// SI-only Configuration Weights
// ============================================================================

void REKS44_Scheme0_Spin0_1SA_2SI::compute_weights_PPS2(std::vector<double>& C_L) const {

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_d = pairs_[0].fon_q;
    const double n0_b = pairs_[1].fon_p;
    const double n0_c = pairs_[1].fon_q;

    const double f_interp_ad = f_interp(n0_a * n0_d);
    const double f_interp_bc = f_interp(n0_b * n0_c);

    C_L[0]  = 0.25 * n0_a * n0_b;
    C_L[3]  = 0.25 * n0_c * n0_d;
    C_L[12] = 0.25 * n0_a * n0_c;
    C_L[13] = 0.25 * n0_b * n0_d;

    C_L[14] = -0.50 * f_interp_bc * n0_a;
    C_L[15] = +0.50 * f_interp_bc * n0_a;

    C_L[18] = -0.50 * f_interp_ad * n0_b;
    C_L[19] = +0.50 * f_interp_ad * n0_b;

    C_L[24] = +0.50 * f_interp_ad * n0_c;
    C_L[25] = -0.50 * f_interp_ad * n0_c;

    C_L[28] = -0.50 * f_interp_bc * n0_d;
    C_L[29] = +0.50 * f_interp_bc * n0_d;
}
void REKS44_Scheme0_Spin0_1SA_2SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& /*lagrangians*/,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& /*active_eri*/) const {

    // Unpack Lagrangians for readability (indices match get_lagrangian_pairs())

    // Get PPS FONs (pair-level: orbital determines source)
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = pairs_[1].fon_q;
    double n0_d = pairs_[0].fon_q;
    double n1_a = pairs_[0].fon_p;
    double n1_b = pairs_[1].fon_p;
    double n1_c = pairs_[1].fon_q;
    double n1_d = pairs_[0].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-PPS2 coupling
    // ========================================================================
    double H0_1 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b) * E_micro[0]
                   + 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[10]
                   - 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[11]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_d) * E_micro[14]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_d) * E_micro[15]
                   + 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_a * n1_d) * E_micro[16]
                   - 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_a * n1_d) * E_micro[17]
                   - 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_c) * E_micro[18]
                   + 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_b * n1_c) * E_micro[19]
                   - 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_b * n1_c) * E_micro[20]
                   - 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_a * n1_d) * E_micro[21]
                   + 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_b * n1_c) * E_micro[22]
                   + 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_a * n1_d) * E_micro[23]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_d) * E_micro[24]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_a * n1_d) * E_micro[25]
                   + 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_b * n1_c) * E_micro[26]
                   - 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_b * n1_c) * E_micro[27]
                   - 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_c) * E_micro[28]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_b * n1_c) * E_micro[29]
                   + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d) * E_micro[3]
                   - 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[4]
                   + 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_a * n1_b) * E_micro[5]
                   - 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[6]
                   + 0.25 * std::sqrt(n0_b * n0_d) * std::sqrt(n1_a * n1_b) * E_micro[7]
                   - 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[8]
                   + 0.25 * std::sqrt(n0_a * n0_c) * std::sqrt(n1_c * n1_d) * E_micro[9];
    H[0 * n + 1] = H[1 * n + 0] = H0_1;
}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS44_Scheme0_Spin0_1SA_2SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS fractional occupation numbers
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[1].fon_p;
    double n0_c = pairs_[1].fon_q;
    double n0_d = pairs_[0].fon_q;
    double n1_a = pairs_[0].fon_p;
    double n1_b = pairs_[1].fon_p;
    double n1_c = pairs_[1].fon_q;
    double n1_d = pairs_[0].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.25 * n0_a * n0_b
                    + 0.25 * n0_a * n0_c
                    + 0.25 * n0_b * n0_d
                    + 0.25 * n0_c * n0_d;
    S[0 * n + 0] = diag_0;
    // S[0][1]: PPS1-PPS2
    double S0_1 = 0.25 * std::sqrt(n0_a * n0_b) * std::sqrt(n1_a * n1_b)
                  + 0.25 * std::sqrt(n0_c * n0_d) * std::sqrt(n1_c * n1_d);
    S[0 * n + 1] = S[1 * n + 0] = S0_1;
    // S[1][1]: PPS2
    double diag_1 = 0.25 * n1_a * n1_b
                    + 0.25 * n1_a * n1_d
                    + 0.25 * n1_b * n1_c
                    + 0.25 * n1_c * n1_d;
    S[1 * n + 1] = diag_1;
}

void REKS44_Scheme0_Spin0_1SA_2SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                 2SI-1SA-REKS(4,4) State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal configuration energies (from Hamiltonian diagonal)
    int n = si_result.n_states;
    outfile->Printf("\n  Diagonal Configuration Energies:\n");
    outfile->Printf("    E_PPS 1 (Perfectly Paired Singlet 1)= %20.12f Ha\n", si_result.hamiltonian[0 * n + 0]);
    outfile->Printf("    E_PPS 2 (Perfectly Paired Singlet 2)= %20.12f Ha\n", si_result.hamiltonian[1 * n + 1]);

    // Lagrangian couplings
    outfile->Printf("\n  Response Lagrangians:\n");
    outfile->Printf("    W_ad (a,d pair)                   = %20.12f Ha\n", lagrangians_[0]);
    outfile->Printf("    W_bc (b,c pair)                   = %20.12f Ha\n", lagrangians_[1]);
    outfile->Printf("    W_ac (a,c inter-pair)             = %20.12f Ha\n", lagrangians_[2]);
    outfile->Printf("    W_bd (b,d inter-pair)             = %20.12f Ha\n", lagrangians_[3]);

    // 2SI eigenvalues
    int n_print = std::min(2, static_cast<int>(si_result.energies.size()));
    outfile->Printf("\n  2SI-1SA-REKS(4,4) Adiabatic State Energies:\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si_result.energies[i]);
    }

    // Excitation energies
    if (si_result.energies.size() >= 2) {
        outfile->Printf("\n  Excitation Energies:\n");
        for (int i = 1; i < n_print && i < 2; ++i) {
            double exc_eV = (si_result.energies[i] - si_result.energies[0]) * 27.211386;
            outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                            i, si_result.energies[i] - si_result.energies[0], exc_eV);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
