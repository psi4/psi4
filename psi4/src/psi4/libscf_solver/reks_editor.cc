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

#include "reks_editor.h"
#include "reks_active_space.h"
#include "psi4/libmints/matrix.h"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace psi {
namespace reks {
namespace editor {

namespace {

// Build the deltas vector in DELTA_SPECS order. Length = n_delta_specs;
// empty when the variant has no off-diagonal delta integrals (e.g. REKS(2,2)).
//
// K2b_Fock: 0.5 * (sign * D[L1] + D[L2])(p, q)
//     where D[L] = F_beta_MO[L] - F_alpha_MO[L] in MO basis,
//     (p, q) = (active_mo_indices[fock_orbs[0]], active_mo_indices[fock_orbs[1]]),
//     sign = +1 when the common active orbital lives in alpha of L1,
//            -1 when it lives in beta. See Filatov 2017 eqs. B2 + B38-B49.
//
// K2c_ERI: active_eri.at(eri_idx[0], eri_idx[1], eri_idx[2], eri_idx[3]).
std::vector<double> compute_studio_deltas(
    const arch::StudioRef&            studio,
    const std::vector<SharedMatrix>&  F_alpha_MO,
    const std::vector<SharedMatrix>&  F_beta_MO,
    const std::vector<int>&           active_mo_indices,
    const ActiveEriTiles&             active_eri) {
    const int n_specs = studio.data->n_delta_specs;
    std::vector<double> deltas(static_cast<size_t>(n_specs), 0.0);

    for (int i = 0; i < n_specs; ++i) {
        const arch::DeltaSpec& spec = studio.data->delta_specs[i];
        switch (spec.kind) {
            case arch::DeltaKind::K2b_Fock: {
                const int p = active_mo_indices[spec.fock_orbs[0]];
                const int q = active_mo_indices[spec.fock_orbs[1]];
                const int L1 = spec.L1;
                const int L2 = spec.L2;
                const double D_L1 = (*F_beta_MO[L1])(p, q) - (*F_alpha_MO[L1])(p, q);
                const double D_L2 = (*F_beta_MO[L2])(p, q) - (*F_alpha_MO[L2])(p, q);
                deltas[i] = 0.5 * (spec.sign * D_L1 + D_L2);
                break;
            }
            case arch::DeltaKind::K2c_ERI: {
                deltas[i] = active_eri.at(spec.eri_idx[0], spec.eri_idx[1],
                                          spec.eri_idx[2], spec.eri_idx[3]);
                break;
            }
            case arch::DeltaKind::K2b_ERI: {
                throw std::runtime_error(
                    "REKS Studio editor::compute_studio_deltas: K2b_ERI kind "
                    "is not emitted by any registered variant; spec label='" +
                    std::string(spec.label ? spec.label : "?") + "'");
            }
        }
    }
    return deltas;
}

}  // namespace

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
                            int&                              n_out) {
    const int n = static_cast<int>(edit_list.K_indices.size());
    n_out = n;
    H.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    const int n_micro_studio = studio.data->n_microstates;
    thread_local std::vector<double> C_K;
    if (static_cast<int>(C_K.size()) < n_micro_studio) C_K.resize(n_micro_studio);

    for (int i = 0; i < n; ++i) {
        const int K_i = edit_list.K_indices[i];
        studio.fns->compute_C_L(K_i, reel.fon_state, C_K);
        double E_K = 0.0;
        for (int L : studio.data->diag_deps[K_i].microstate_writes)
            E_K += C_K[L] * E_micro[L];
        H[i * n + i] = E_K;
    }

    const std::vector<double> deltas = compute_studio_deltas(
        studio, F_alpha_MO, F_beta_MO, active_mo_indices, active_eri);

    for (int i = 0; i < n; ++i) {
        const int K_i = edit_list.K_indices[i];
        for (int j = i + 1; j < n; ++j) {
            const int K_j = edit_list.K_indices[j];
            const double H_ij = studio.fns->compute_H_offdiag(
                K_i, K_j, reel.fon_state, E_micro, deltas, lagrangians);
            H[i * n + j] = H_ij;
            H[j * n + i] = H_ij;
        }
    }

    // B50 scaling matches the legacy gate at reks_active_space.cc:1451; only
    // applied for fractional HF exchange and only for pairs flagged by
    // has_b50_pair.
    if (hf_exchange_fraction < 1.0 - 1e-10) {
        constexpr double p1 = 0.619;
        constexpr double p2 = 3.27;
        for (int i = 0; i < n; ++i) {
            const int K_i = edit_list.K_indices[i];
            for (int j = i + 1; j < n; ++j) {
                const int K_j = edit_list.K_indices[j];
                if (!studio.fns->has_b50_pair(K_i, K_j)) continue;
                const double dE = H[i * n + i] - H[j * n + j];
                const double dE4 = dE * dE * dE * dE;
                const double scale = p1 * std::exp(-p2 * dE4);
                H[i * n + j] *= scale;
                H[j * n + i] *= scale;
            }
        }
    }
}

void compute_SI_overlap(const arch::StudioRef& studio,
                        const arch::Reel&      reel,
                        const arch::Cassette&  edit_list,
                        std::vector<double>&   S,
                        int&                   n_out) {
    const int n = static_cast<int>(edit_list.K_indices.size());
    n_out = n;
    S.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    for (int i = 0; i < n; ++i) {
        const int K_i = edit_list.K_indices[i];
        S[i * n + i] = studio.fns->compute_S_overlap(K_i, K_i, reel.fon_state);
        for (int j = i + 1; j < n; ++j) {
            const int K_j = edit_list.K_indices[j];
            const double S_ij = studio.fns->compute_S_overlap(K_i, K_j, reel.fon_state);
            S[i * n + j] = S_ij;
            S[j * n + i] = S_ij;
        }
    }
}

}  // namespace editor
}  // namespace reks
}  // namespace psi
