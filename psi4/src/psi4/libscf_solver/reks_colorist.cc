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

#include "reks_colorist.h"

#include "psi4/libpsi4util/exception.h"

#include <cstddef>
#include <string>

namespace psi {
namespace reks {
namespace colorist {

std::vector<double> diabatic_rdm(const arch::StudioRef& studio,
                                 const arch::Reel&      reel,
                                 const arch::Cassette&  edit_list) {
    const int    n_si    = static_cast<int>(edit_list.K_indices.size());
    const int    N_act   = studio.data->n_active_orbitals;
    const int    n_mic   = studio.data->n_microstates;
    const size_t N2      = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);
    const size_t n_pair  = static_cast<size_t>(n_si) * static_cast<size_t>(n_si);

    std::vector<double> rho(n_pair * N2, 0.0);
    if (n_si < 1) return rho;

#ifdef REKS_STUDIO_SELFCHECK
    // fill_SI_RDM writes into canonical SI block [0..n_si-1, 0..n_si-1].
    // edit_list.K_indices must be canonical for that mapping to be correct.
    // REKS::reks_common_init constructs edit_lists_ as [0..n_si-1] (see
    // reks.cc:2483); assert it.
    for (int i = 0; i < n_si; ++i) {
        if (edit_list.K_indices[i] != i) {
            throw PSIEXCEPTION(
                "colorist::diabatic_rdm: edit_list.K_indices must be canonical "
                "[0..n_si-1] for the fill_SI_RDM tensor mapping; got K_indices[" +
                std::to_string(i) + "]=" +
                std::to_string(edit_list.K_indices[i]));
        }
    }
#endif

    // Off-diagonal blocks (K_i != K_j) via codegen-emitted Studio function.
    studio.fns->fill_SI_RDM(reel.fon_state, rho.data(), n_si, N_act);

    // Diagonal blocks: rho^(KK)_{pp} = sum_M C_M^(K) * (alpha + beta).
    // Mirrors REKSActiveSpace::build_diabatic_RDM_tensor (reks_active_space.cc:1598-1611).
    std::vector<double> C_M(static_cast<size_t>(n_mic));
    for (int i = 0; i < n_si; ++i) {
        const int K = edit_list.K_indices[i];
        studio.fns->compute_C_L(K, reel.fon_state, C_M);
        double* block =
            &rho[(static_cast<size_t>(i) * n_si + i) * N2];
        for (int p = 0; p < N_act; ++p) {
            double n_p = 0.0;
            for (int M = 0; M < n_mic; ++M) {
                n_p += C_M[M] * static_cast<double>(
                    studio.data->microstates[M].alpha[p] +
                    studio.data->microstates[M].beta[p]);
            }
            block[static_cast<size_t>(p) * N_act + p] = n_p;
        }
    }

    return rho;
}

std::vector<double> adiabatic_rdm(const arch::StudioRef& studio,
                                  const arch::Reel&      reel,
                                  const arch::Cassette&  edit_list,
                                  const REKSActiveSpace::SIResult& sir) {
    if (sir.n_states < 1) return {};

    const int    n_si  = sir.n_states;
    const int    N_act = studio.data->n_active_orbitals;
    const size_t N2    = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);

    std::vector<double> rho_diab = diabatic_rdm(studio, reel, edit_list);
    if (static_cast<int>(edit_list.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "colorist::adiabatic_rdm: edit_list.K_indices size (" +
            std::to_string(edit_list.K_indices.size()) +
            ") must match sir.n_states (" + std::to_string(n_si) + ")");
    }

    // rho_adiab[I,J] = sum_{K,L} c_I^K c_J^L rho_diab[K,L]
    // Mirrors REKSActiveSpace::compute_cross_state_RDM (reks_active_space.cc:1627-1644).
    std::vector<double> rho_adiab(
        static_cast<size_t>(n_si) * n_si * N2, 0.0);
    for (int I = 0; I < n_si; ++I) {
        for (int J = 0; J < n_si; ++J) {
            double* out_blk =
                &rho_adiab[(static_cast<size_t>(I) * n_si + J) * N2];
            for (int K = 0; K < n_si; ++K) {
                const double cI_K =
                    sir.coeffs[static_cast<size_t>(I) * n_si + K];
                if (cI_K == 0.0) continue;
                for (int L = 0; L < n_si; ++L) {
                    const double w = cI_K *
                        sir.coeffs[static_cast<size_t>(J) * n_si + L];
                    if (w == 0.0) continue;
                    const double* in_blk =
                        &rho_diab[(static_cast<size_t>(K) * n_si + L) * N2];
                    for (size_t pq = 0; pq < N2; ++pq) {
                        out_blk[pq] += w * in_blk[pq];
                    }
                }
            }
        }
    }
    return rho_adiab;
}

}  // namespace colorist
}  // namespace reks
}  // namespace psi
