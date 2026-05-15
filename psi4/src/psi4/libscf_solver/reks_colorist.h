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

#include <vector>

namespace psi {
namespace reks {
namespace colorist {

/// Diabatic 1-RDM tensor in the active orbital basis. Layout
///   rho[((i*n_si + j)*n_active + p)*n_active + q]
/// where (i, j) index into edit_list.K_indices. Off-diagonal blocks come
/// from studio.fns->fill_SI_RDM, which writes into the canonical SI block
/// [0..n_si-1, 0..n_si-1]; this matches edit_list construction in
/// REKS::reks_common_init where K_indices = [0..n_si-1]. Diagonal blocks
/// fill rho^(KK)_{pp} = sum_M C_M^(K)(fons) * (alpha[p] + beta[p]); p != q
/// entries inside K = L are identically zero in REKS.
///
/// Byte-identical port of REKSActiveSpace::build_diabatic_RDM_tensor
/// (reks_active_space.cc:1586-1614) using Studio data instead of legacy
/// REKSActiveSpace member accessors.
std::vector<double> diabatic_rdm(const arch::StudioRef& studio,
                                 const arch::Reel&      reel,
                                 const arch::Cassette&  edit_list);

/// Adiabatic cross-state 1-RDM tensor in the active orbital basis. Layout
///   rho_adiab[((I*n_si + J)*n_active + p)*n_active + q]
/// built by contracting the diabatic tensor with SI eigenvectors:
///   rho_adiab[I,J,p,q] = sum_{K,L} c_I^K c_J^L rho_diab[K,L,p,q]
/// where sir.coeffs is row-major c_I^K = coeffs[I*n_si + K]. Diagonal
/// blocks I == J are the per-state active-block 1-RDM rho^(I).
///
/// Byte-identical port of REKSActiveSpace::compute_cross_state_RDM
/// (reks_active_space.cc:1617-1646). Returns empty vector when
/// sir.n_states < 1 (mirrors legacy guard).
std::vector<double> adiabatic_rdm(const arch::StudioRef& studio,
                                  const arch::Reel&      reel,
                                  const arch::Cassette&  edit_list,
                                  const REKSActiveSpace::SIResult& sir);

}  // namespace colorist
}  // namespace reks
}  // namespace psi
