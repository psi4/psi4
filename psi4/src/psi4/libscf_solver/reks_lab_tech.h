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

#pragma once

#include "reks_active_space.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"

namespace psi {
namespace reks {
namespace lab_tech {

/// Per-state natural occupations + orbitals from the active-block 1-RDM.
/// For each adiabatic state k:
///   rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho_diab[I,J]
/// where sir.coeffs is row-major (c_I^(k) = coeffs[k*n_si + I]); the
/// matrix is then Jacobi-diagonalized and sorted with descending occupations.
///
/// Byte-identical port of REKSActiveSpace::compute_state_natural_orbitals
/// (reks_active_space.cc:1649-1697). Returns an empty result when
/// sir.n_states < 1 (mirrors legacy guard). Output uses the existing
/// REKSActiveSpace::StateNaturalOrbitals struct to share downstream
/// print_state_natural / register_natural_wfn_variables paths with legacy.
REKSActiveSpace::StateNaturalOrbitals
naturals(const arch::StudioRef& studio,
         const arch::Reel&      reel,
         const arch::Cassette&  edit_list,
         const REKSActiveSpace::SIResult& sir);

/// Adiabatic SI eigenstate energies (S0..S_{n-1}), one per line.
/// No-op when sir.energies.empty().
void print_adiabatic_energies(const REKSActiveSpace::SIResult& sir);

/// S0 -> Si excitation energies (Ha + eV). No-op when n_states < 2.
void print_excitation_energies(const REKSActiveSpace::SIResult& sir);

}  // namespace lab_tech
}  // namespace reks
}  // namespace psi
