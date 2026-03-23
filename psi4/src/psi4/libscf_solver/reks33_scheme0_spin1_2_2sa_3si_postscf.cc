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
 * @file reks33_scheme0_spin1_2_2sa_3si_postscf.cc
 * @brief REKS(3,3) post-SCF: State Interaction Hamiltonian and SI output
 */

#include "reks_active_space.h"
#include "reks_math.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <cmath>
#include <string>

namespace psi {
namespace reks {

// ============================================================================
// SI-only Configuration Weights
// ============================================================================

void REKS33_Scheme0_Spin1_2_2SA_3SI::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_c = pairs_[0].fon_q;
    const double f_interp_ac = f_interp(n0_a * n0_c);

    C_L[0] = 0.5 * n0_c;
    C_L[1] = +0.5 * f_interp_ac;
    C_L[2] = -0.5 * f_interp_ac;
    C_L[3] = +0.5 * f_interp_ac;
    C_L[4] = -0.5 * f_interp_ac;
    C_L[5] = 0.5 * n0_a;
}

// ============================================================================
// State Interaction Hamiltonian
// ============================================================================

void REKS33_Scheme0_Spin1_2_2SA_3SI::fill_SI_hamiltonian(
    std::vector<double>& H, int n,
    const std::vector<double>& /*E_micro*/,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& lagrangians,
    const std::vector<int>& /*active_mo_indices*/,
    const std::vector<double>& /*active_eri*/) const {

    // REKS(3,3) off-diagonal SI: pure epsilon couplings, no Delta integrals
    double W_ac = lagrangians[0];

    // Get PPS FONs (pair-level: orbital determines source)
    double n0_a = pairs_[0].fon_p;
    double n0_c = pairs_[0].fon_q;

    // ========================================================================
    // H[0][1]: PPS1-OSS1 coupling
    // ========================================================================
    double H0_1 = std::sqrt(n0_a) * W_ac
                   - std::sqrt(n0_c) * W_ac;
    H[0 * n + 1] = H[1 * n + 0] = H0_1;

    // H[0][2]: PPS1-DES1 = 0
    H[0 * n + 2] = H[2 * n + 0] = 0.0;

    // ========================================================================
    // H[1][2]: OSS1-DES1 coupling
    // ========================================================================
    double H1_2 = std::sqrt(n0_a) * W_ac
                   + std::sqrt(n0_c) * W_ac;
    H[1 * n + 2] = H[2 * n + 1] = H1_2;
}

// ============================================================================
// State Interaction Overlap Matrix
// ============================================================================

void REKS33_Scheme0_Spin1_2_2SA_3SI::fill_SI_overlap(
    std::vector<double>& S, int n) const {

    std::fill(S.begin(), S.end(), 0.0);

    // PPS fractional occupation numbers
    double n0_a = pairs_[0].fon_p;
    double n0_c = pairs_[0].fon_q;
    // S[0][0]: PPS1
    double diag_0 = 0.5 * n0_a
                    + 0.5 * n0_c;
    S[0 * n + 0] = diag_0;
    // S[1][1]: OSS1
    S[1 * n + 1] = 1.0;
    // S[2][2]: DES1
    double diag_2 = 0.5 * n0_a
                    + 0.5 * n0_c;
    S[2 * n + 2] = diag_2;
}

void REKS33_Scheme0_Spin1_2_2SA_3SI::print_si_results(
    const std::vector<double>& E_micro,
    const SIResult& si_result) const {

    double W_ac = lagrangians_[0];
    double W_b = lagrangians_[1];
    const auto& si = si_result;

    outfile->Printf("\n  ============================================================\n");
    outfile->Printf("                    SI-SA-REKS State Energies\n");
    outfile->Printf("  ------------------------------------------------------------\n");

    // Diagonal elements (from Hamiltonian diagonal)
    outfile->Printf("\n  Diagonal State Energies:\n");
    outfile->Printf("    E_PPS (Perfectly Paired Singlet)  = %20.12f Ha\n", si.hamiltonian[0]);
    outfile->Printf("    E_OSS (Open-Shell Singlet)        = %20.12f Ha\n", si.hamiltonian[4]);
    outfile->Printf("    E_DES (Doubly Excited Singlet)    = %20.12f Ha\n", si.hamiltonian[8]);

    // Off-diagonal coupling
    outfile->Printf("\n  Off-diagonal Coupling:\n");
    outfile->Printf("    W_ac (Lagrange multiplier)         = %20.12f Ha\n", W_ac);
    outfile->Printf("    W_b (Lagrange multiplier)         = %20.12f Ha\n", W_b);
    outfile->Printf("    H_12 = W_ac*(+0.50*sqrt(n0_a)+0.50*sqrt(n0_a)-0.50*sqrt(n0_c)-0.50*sqrt(n0_c))         = %20.12f Ha\n", si.hamiltonian[1]);
    outfile->Printf("    H_23 = W_ac*(+0.50*sqrt(n0_a)+0.50*sqrt(n0_a)+0.50*sqrt(n0_c)+0.50*sqrt(n0_c))         = %20.12f Ha\n", si.hamiltonian[5]);

    // 3SI-2SA eigenvalues
    outfile->Printf("\n  3SI-2SA-REKS State Energies:\n");
    outfile->Printf("    %-20s %22s %14s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS", "C_DES");
    outfile->Printf("    %s\n", std::string(84, '-').c_str());
    for (int i = 0; i < 3; ++i) {
        outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f %14.8f\n", i, si.energies[i],
                        si.coeffs[i * 3 + 0], si.coeffs[i * 3 + 1], si.coeffs[i * 3 + 2]);
    }

    // Excitation energy
    double excitation_eV = (si.energies[1] - si.energies[0]) * 27.211386;
    outfile->Printf("\n  S0 -> S1 Excitation Energy:\n");
    outfile->Printf("    Delta E = %20.12f Ha = %12.6f eV\n", si.energies[1] - si.energies[0], excitation_eV);

    outfile->Printf("  ============================================================\n\n");
}

}  // namespace reks
}  // namespace psi
