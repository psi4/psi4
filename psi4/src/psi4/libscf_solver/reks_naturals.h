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

#include "reks_si_types.h"
#include "reks_cassette.h"
#include "reks_reel.h"

namespace psi {
namespace reks {
namespace naturals {

/// Per-state natural occupations + orbitals from the active-block 1-RDM.
/// For each adiabatic state k:
///   rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho_diab[I,J]
/// where sir.coeffs is row-major (c_I^(k) = coeffs[k*n_si + I]) and rho_diab is
/// the prebuilt diabatic tensor (from rdm::diabatic); the matrix is then
/// Jacobi-diagonalized and sorted with descending occupations.
///
/// Returns an empty result when sir.n_states < 1. Output uses the
/// StateNaturalOrbitals struct consumed by the print_state_natural /
/// register_natural_wfn_variables paths.
reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_diab,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir);

}  // namespace naturals
}  // namespace reks
}  // namespace psi
