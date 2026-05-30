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

#include "reks_rdm.h"

#include "psi4/libpsi4util/exception.h"

#include <cstddef>
#include <string>

namespace psi {
namespace reks {
namespace rdm {

std::vector<double> diabatic(const studio::Reel&      reel,
                                 const studio::Cassette&  si_cassette) {
    const int    n_si    = static_cast<int>(si_cassette.K_indices.size());
    const int    N_act   = si_cassette.n_active_orbitals();
    const int    n_mic   = si_cassette.n_catalog_microstates();
    const size_t N2      = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);
    const size_t n_pair  = static_cast<size_t>(n_si) * static_cast<size_t>(n_si);

    std::vector<double> rho(n_pair * N2, 0.0);
    if (n_si < 1) return rho;

    // Off-diagonal blocks (K_i != K_j) via the per-pair cassette formula,
    // iterating si_cassette.K_indices as si::build_overlap does.
    for (int i = 0; i < n_si; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (int j = 0; j < n_si; ++j) {
            if (i == j) continue;
            const int K_j = si_cassette.K_indices[j];
            double* block =
                &rho[(static_cast<size_t>(i) * n_si + j) * N2];
            si_cassette.compute_RDM_block(K_i, K_j, reel.fon_state,
                                          block, N_act);
        }
    }

    // Diagonal blocks: rho^(KK)_{pp} = sum_M C_M^(K) * (alpha + beta).
    std::vector<double> C_K(static_cast<size_t>(n_mic));
    for (int i = 0; i < n_si; ++i) {
        const int K = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K, reel.fon_state, C_K);
        double* block =
            &rho[(static_cast<size_t>(i) * n_si + i) * N2];
        for (int p = 0; p < N_act; ++p) {
            double n_p = 0.0;
            for (int M : si_cassette.config_microstate_writes(K)) {
                const auto& m = si_cassette.microstate(M);
                n_p += C_K[M] * static_cast<double>(m.alpha[p] + m.beta[p]);
            }
            block[static_cast<size_t>(p) * N_act + p] = n_p;
        }
    }

    return rho;
}

std::vector<double> adiabatic(const std::vector<double>& rho_diab,
                                  const studio::Cassette&  si_cassette,
                                  const reks::SIResult& sir) {
    if (sir.n_states < 1) return {};

    const int    n_si  = sir.n_states;      // config-space dimension (coeffs / block stride)
    const int    n_phys = sir.n_physical;   // physical states; null-space blocks not contracted
    const int    N_act = si_cassette.n_active_orbitals();
    const size_t N2    = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);

    if (static_cast<int>(si_cassette.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: si_cassette.K_indices size (" +
            std::to_string(si_cassette.K_indices.size()) +
            ") must match sir.n_states (" + std::to_string(n_si) + ")");
    }

    // rho_adiab[I,J] = sum_{K,L} c_I^K c_J^L rho_diab[K,L]. State indices (I,J) span the
    // physical prefix only; block stride stays n_si so the null-space suffix blocks remain
    // zero and consumers read with the same n_si stride.
    std::vector<double> rho_adiab(
        static_cast<size_t>(n_si) * n_si * N2, 0.0);
    for (int I = 0; I < n_phys; ++I) {
        for (int J = 0; J < n_phys; ++J) {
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

}  // namespace rdm
}  // namespace reks
}  // namespace psi
