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

namespace psi {
namespace reks {
namespace naturals {

/// Per-state natural occupations + orbitals from the active-block 1-RDM.
/// For each reported state k in [0, sir.n_report()) (null-space and capped states
/// dropped):
///   rho^(k) = rho_adiab[k,k]
/// rho_adiab is the adiabatic 1-RDM from rdm::adiabatic, block-row stride n_report:
///   rho_adiab[(I*n_report + J)*N*N + p*N + q], N = n_active_orbitals.
/// Result is sized to n_report states; occupations sorted descending.
///
/// Returns an empty result when sir.n_states < 1 or n_report() < 1.
/// Throws when rho_adiab is not sized n_report^2 * N^2.
reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_adiab,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir);

}  // namespace naturals
}  // namespace reks
}  // namespace psi
