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
/// For each physical state k in [0, sir.n_physical) (null-space states dropped):
///   rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho_diab[I,J]
/// rho^(k) and each rho_diab[I,J] are N x N active blocks (N = n_active_orbitals);
/// c_I^(k) = sir.coeffs[k*sir.n_states + I], I,J over config space [0, sir.n_states).
/// Result is sized to n_physical states; occupations sorted descending.
///
/// Returns an empty result when sir.n_states < 1.
reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_diab,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir);

}  // namespace naturals
}  // namespace reks
}  // namespace psi
