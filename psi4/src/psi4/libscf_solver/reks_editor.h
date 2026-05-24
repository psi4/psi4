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
#include "psi4/libmints/typedefs.h"

#include <vector>

namespace psi {
namespace reks { class ActiveEriTiles; }
namespace reks {
namespace editor {

/// Build the n x n SI Hamiltonian over edit_list.K_indices via Studio
/// dispatch. Diagonal H[i,i] = sum_L C_L(K_i) * E_micro[L]; off-diagonal via
/// compute_H_offdiag. The deltas vector is built from studio.data->delta_specs
/// (length n_delta_specs; empty for variants without off-diagonal delta
/// integrals such as REKS(2,2)). B50 scaling fires when hf_exchange_fraction
/// is below 1. H is resized to n*n; n_out returns edit_list.K_indices.size().
void compute_SI_hamiltonian(const arch::StudioRef&            studio,
                            const arch::Reel&                 reel,
                            const arch::Cassette&             edit_list,
                            const std::vector<double>&        E_micro,
                            const std::vector<SharedMatrix>&  F_alpha_MO,
                            const std::vector<SharedMatrix>&  F_beta_MO,
                            const std::vector<double>&        lagrangians,
                            const std::vector<int>&           active_mo_indices,
                            const ActiveEriTiles&             active_eri,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            int&                              n_out);

/// Build the n x n SI overlap over edit_list.K_indices via per-pair
/// Studio compute_S_overlap (mirrors compute_SI_hamiltonian). S is resized
/// to n*n; n_out returns edit_list.K_indices.size().
void compute_SI_overlap(const arch::StudioRef& studio,
                        const arch::Reel&      reel,
                        const arch::Cassette&  edit_list,
                        std::vector<double>&   S,
                        int&                   n_out);

/// Solve the n x n SI eigenproblem H c = E S c. Branches to standard Jacobi
/// when S == I (off-diagonal magnitude below 1e-12) and to regularized
/// generalized diagonalization (Tikhonov + penalty) otherwise. Logs the
/// SI eigenvalue composition (|w_j| > 5%, w_j = c_j*(Sc)_j) using
/// studio.data->si_config_names when available, with edit_list.K_indices
/// providing the j -> config index mapping (J selects K = edit_list.K_indices[j]).
///
/// H and S are consumed; the returned SIResult retains copies in
/// .hamiltonian / .overlap. Body byte-identical to the legacy
/// REKSActiveSpace::diagonalize_hamiltonian (reks_active_space.cc:969-1072),
/// without the implicit `this->reel_` dependency.
REKSActiveSpace::SIResult diagonalize_H_S(const arch::StudioRef& studio,
                                          const arch::Cassette&  edit_list,
                                          std::vector<double>    H,
                                          std::vector<double>    S,
                                          int                    n);

}  // namespace editor
}  // namespace reks
}  // namespace psi
