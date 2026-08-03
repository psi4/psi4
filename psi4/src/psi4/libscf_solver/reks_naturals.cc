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

#include "reks_naturals.h"

#include "reks_math.h"

#include <cstddef>
#include <vector>

namespace psi {
namespace reks {
namespace naturals {

reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_IJ,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir) {
    reks::StateNaturalOrbitals out;
    if (sir.n_states < 1) return out;

    const int n_cfg = sir.n_states;     // config-space dimension (coeffs / rho_IJ stride)
    const int n_st  = sir.n_physical;   // physical states only; null-space suffix dropped
    const int N    = si_cassette.n_active_orbitals();
    const int N2   = N * N;

    out.n_states = n_st;
    out.n_active = N;
    out.occupations.assign(static_cast<size_t>(n_st) * N,  0.0);
    out.orbitals  .assign(static_cast<size_t>(n_st) * N2, 0.0);
    out.rdm       .assign(static_cast<size_t>(n_st) * N2, 0.0);

    // rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho_IJ[I,J], c^(k) = sir.coeffs row k.
    // Zero-weight (I,J) pairs are skipped.
    for (int k = 0; k < n_st; ++k) {
        const double* c =
            &sir.coeffs[static_cast<size_t>(k) * n_cfg];
        double* rho_k = &out.rdm[static_cast<size_t>(k) * N2];
        for (int I = 0; I < n_cfg; ++I) {
            for (int J = 0; J < n_cfg; ++J) {
                const double w = c[I] * c[J];
                if (w == 0.0) continue;
                const double* blk =
                    &rho_IJ[(static_cast<size_t>(I) * n_cfg + J) * N2];
                for (int pq = 0; pq < N2; ++pq) {
                    rho_k[pq] += w * blk[pq];
                }
            }
        }
    }

    // Natural-orbital eigenproblem rho^(k) v_alpha = n_alpha v_alpha: n_alpha is the
    // natural occupation, v_alpha the natural orbital (active MO basis).
    // lapack_diagonalize returns n_alpha ascending; reversed here for descending occupations.
    std::vector<double> evals;
    std::vector<double> evecs;
    for (int k = 0; k < n_st; ++k) {
        lapack_diagonalize(&out.rdm[static_cast<size_t>(k) * N2], N, evals, evecs);
        for (int alpha = 0; alpha < N; ++alpha) {
            const int src = N - 1 - alpha;
            out.occupations[static_cast<size_t>(k) * N + alpha] = evals[src];
            for (int p = 0; p < N; ++p) {
                out.orbitals[static_cast<size_t>(k) * N2 + p * N + alpha]
                    = evecs[p * N + src];
            }
        }
    }

    return out;
}

}  // namespace naturals
}  // namespace reks
}  // namespace psi
