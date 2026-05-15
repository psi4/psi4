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

/// Build the n x n SI overlap via Studio fill_SI_overlap. The dimension n
/// is passed in by the caller (matched with compute_SI_hamiltonian's n_out).
/// S is resized to n*n. fill_SI_overlap depends only on the FONSnapshot,
/// so no Cassette argument is needed.
void compute_SI_overlap(const arch::StudioRef& studio,
                        const arch::Reel&      reel,
                        std::vector<double>&   S,
                        int                    n);

}  // namespace editor
}  // namespace reks
}  // namespace psi
