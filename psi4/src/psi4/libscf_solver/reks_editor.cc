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

#include <cmath>
#include <cstddef>

namespace psi {
namespace reks {
namespace editor {

void compute_SI_hamiltonian(const arch::StudioRef&     studio,
                            const arch::Reel&          reel,
                            const arch::Cassette&      edit_list,
                            const std::vector<double>& E_micro,
                            const std::vector<double>& lagrangians,
                            double                     hf_exchange_fraction,
                            std::vector<double>&       H,
                            int&                       n_out) {
    const int n = static_cast<int>(edit_list.K_indices.size());
    n_out = n;
    H.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    const int n_micro_studio = studio.data->n_microstates;
    std::vector<double> C_K(n_micro_studio);

    // Diagonal H[i,i] = sum_L C_L(K_i) * E_micro[L]. Mirrors the legacy
    // compute_energy_for_config(K, E_micro) which routes through
    // compute_config_weights(K, C) -> dot with E_micro.
    for (int i = 0; i < n; ++i) {
        const int K_i = edit_list.K_indices[i];
        studio.fns->compute_C_L(K_i, reel.fon_state, C_K);
        double E_K = 0.0;
        for (int L = 0; L < n_micro_studio; ++L) E_K += C_K[L] * E_micro[L];
        H[i * n + i] = E_K;
    }

    // Off-diagonal H[i,j] via Studio compute_H_offdiag. For REKS22 deltas
    // is unused; (4,4)/(6,6) will need a real deltas vector when those
    // Studios are registered (out of scope for Phase 2.2).
    const std::vector<double> deltas;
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

    // B50 scaling: only when HF exchange is fractional, matching the legacy
    // gate at reks_active_space.cc:1451. Per-pair check via has_b50_pair.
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
                        std::vector<double>&   S,
                        int                    n) {
    S.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    studio.fns->fill_SI_overlap(reel.fon_state, S, n);
}

}  // namespace editor
}  // namespace reks
}  // namespace psi
