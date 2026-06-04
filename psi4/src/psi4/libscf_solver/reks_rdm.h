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
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"

#include <vector>

namespace psi {
namespace reks {
namespace rdm {

/// Diabatic 1-RDM tensor in the active orbital basis. Layout
///   rho[((i*n_si + j)*n_active + p)*n_active + q]
/// where (i, j) index into si_cassette.K_indices. Diagonal blocks are
///   rho^(KK)_{pp} = sum_M C_M^(K)(fons) * (alpha[p] + beta[p]),
/// with p != q entries inside K = L identically zero in REKS.
std::vector<double> diabatic(const studio::Reel&      reel,
                                 const studio::Cassette&  si_cassette);

/// Adiabatic cross-state 1-RDM tensor in the active orbital basis. Layout
///   rho_adiab[((I*n_si + J)*n_active + p)*n_active + q]
///   rho_adiab[I,J,p,q] = sum_{K,L} c_I^K c_J^L rho_diab[K,L,p,q]
/// where sir.coeffs is row-major c_I^K = coeffs[I*n_si + K] and n_si =
/// sir.n_states is the block stride. Only the physical prefix I,J in
/// [0, sir.n_physical) is contracted; null-space suffix blocks stay zero.
/// Physical diagonal blocks I == J are the per-state active-block 1-RDM rho^(I).
/// Returns empty vector when sir.n_states < 1.
std::vector<double> adiabatic(const std::vector<double>& rho_diab,
                                  const studio::Cassette&  si_cassette,
                                  const reks::SIResult& sir);

}  // namespace rdm
}  // namespace reks
}  // namespace psi
