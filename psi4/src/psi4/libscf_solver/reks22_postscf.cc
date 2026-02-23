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
 * @file reks22_postscf.cc
 * @brief REKS(2,2) post-SCF: State Interaction Hamiltonian and SI output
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

void REKS22Space::compute_weights_DES1(std::vector<double>& C_L) const {
    // DES1 (Doubly Excited Singlet) weighting factors.
    // PPS with a<->b swapped, f sign flipped.
    // Source: SSR generator Step 10 diagonal, S=0 Ms=0, DES config

    C_L.assign(n_microstates(), 0.0);

    const double n0_a = pairs_[0].fon_p;
    const double n0_b = pairs_[0].fon_q;
    const double f_interp_ab = f_interp(n0_a * n0_b);

    C_L[0] = n0_b / 2.0;
    C_L[1] = n0_a / 2.0;
    C_L[2] = f_interp_ab;
    C_L[3] = -f_interp_ab;
}

// ============================================================================
// State Interaction Hamiltonian
// ============================================================================

REKSActiveSpace::SIResult REKS22Space::compute_SI_energies(const std::vector<double>& E_micro,
                                                           const std::vector<double>& lagrangians) const {
    // SI-SA-REKS: build and diagonalize 3x3 state interaction Hamiltonian
    // Couples PPS, OSS, and DES states

    SIResult result;
    result.n_states = 3;

    double W_ab = lagrangians[0];
    double n0_a = pairs_[0].fon_p;
    double n0_b = pairs_[0].fon_q;

    // Diagonal energies from canonical weight functions
    double E_PPS = compute_energy_for_config(0, E_micro);
    double E_OSS = compute_energy_for_config(1, E_micro);
    double E_DES = compute_energy_for_config(2, E_micro);

    // Off-diagonal coupling elements (K1-type: FON factors * Lagrange multiplier)
    // Filatov 2015 eq (29), 2019 eq (6): H_PPS_OSS = (sqrt(n0_a) - sqrt(n0_b)) * epsilon_ab
    double H_12 = W_ab * (std::sqrt(n0_a) - std::sqrt(n0_b));

    // H_OSS_DES = (sqrt(n0_a) + sqrt(n0_b)) * epsilon_ab
    double H_23 = W_ab * (std::sqrt(n0_a) + std::sqrt(n0_b));

    // 3SI: 3x3 symmetric matrix
    // H = | E_PPS   H_12    0    |
    //     | H_12    E_OSS   H_23 |
    //     |   0     H_23  E_DES  |
    result.hamiltonian = {E_PPS, H_12,  0.0,
                          H_12,  E_OSS, H_23,
                          0.0,   H_23,  E_DES};

    double H_mat[9];
    std::copy(result.hamiltonian.begin(), result.hamiltonian.end(), H_mat);
    std::vector<double> evals, evecs;
    jacobi_diagonalize(H_mat, 3, evals, evecs);

    result.energies = std::move(evals);
    result.coeffs.resize(9);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            result.coeffs[i * 3 + j] = evecs[j * 3 + i];
        }
    }

    return result;
}

REKSActiveSpace::SIResult REKS22Space::compute_SI_energies(
    const std::vector<double>& E_micro,
    const std::vector<SharedMatrix>& /*F_alpha_MO*/,
    const std::vector<SharedMatrix>& /*F_beta_MO*/,
    const std::vector<double>& lagrangians,
    const std::vector<int>& /*active_mo_indices*/,
    int /*n_si_states*/) const {
    // REKS(2,2): no Delta integrals needed, delegate to 3-param version
    return compute_SI_energies(E_micro, lagrangians);
}

void REKS22Space::print_si_results(const std::vector<double>& E_micro, const SIResult& si_result) const {
    double W_ab = lagrangians_[0];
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
    outfile->Printf("    W_ab (Lagrange multiplier)         = %20.12f Ha\n", W_ab);
    outfile->Printf("    H_12 = W_ab*(sqrt(n0_a)-sqrt(n0_b))         = %20.12f Ha\n", si.hamiltonian[1]);
    outfile->Printf("    H_23 = W_ab*(sqrt(n0_a)+sqrt(n0_b))         = %20.12f Ha\n", si.hamiltonian[5]);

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
