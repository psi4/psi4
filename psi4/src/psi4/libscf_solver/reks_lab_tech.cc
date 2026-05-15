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

#include "reks_lab_tech.h"

#include "reks_colorist.h"
#include "reks_math.h"

#include <cstddef>
#include <cstring>

namespace psi {
namespace reks {
namespace lab_tech {

REKSActiveSpace::StateNaturalOrbitals
naturals(const arch::StudioRef& studio,
         const arch::Reel&      reel,
         const arch::Cassette&  edit_list,
         const REKSActiveSpace::SIResult& sir) {
    REKSActiveSpace::StateNaturalOrbitals out;
    if (sir.n_states < 1) return out;

    const int n_si = sir.n_states;
    const int N    = studio.data->n_active_orbitals;
    const int N2   = N * N;

    out.n_states = n_si;
    out.n_active = N;
    out.occupations.assign(static_cast<size_t>(n_si) * N,  0.0);
    out.orbitals  .assign(static_cast<size_t>(n_si) * N2, 0.0);
    out.rdm       .assign(static_cast<size_t>(n_si) * N2, 0.0);

    // Diabatic rho^(IJ). Mirrors legacy build_diabatic_RDM_tensor(n_si).
    std::vector<double> rho_IJ =
        colorist::diabatic_rdm(studio, reel, edit_list);

    // Per-state rho^(k) = sum_{I,J} c_I^(k) c_J^(k) rho^(IJ).
    // Byte-identical to REKSActiveSpace::compute_state_natural_orbitals
    // (reks_active_space.cc:1665-1677).
    for (int k = 0; k < n_si; ++k) {
        const double* c =
            &sir.coeffs[static_cast<size_t>(k) * n_si];
        double* rho_k = &out.rdm[static_cast<size_t>(k) * N2];
        for (int I = 0; I < n_si; ++I) {
            for (int J = 0; J < n_si; ++J) {
                const double w = c[I] * c[J];
                if (w == 0.0) continue;
                const double* blk =
                    &rho_IJ[(static_cast<size_t>(I) * n_si + J) * N2];
                for (int pq = 0; pq < N2; ++pq) {
                    rho_k[pq] += w * blk[pq];
                }
            }
        }
    }

    // Jacobi sorts ascending; reverse so occupations are descending.
    std::vector<double> work(static_cast<size_t>(N2));
    std::vector<double> evals;
    std::vector<double> evecs;
    for (int k = 0; k < n_si; ++k) {
        std::memcpy(work.data(),
                    &out.rdm[static_cast<size_t>(k) * N2],
                    static_cast<size_t>(N2) * sizeof(double));
        jacobi_diagonalize(work.data(), N, evals, evecs);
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

}  // namespace lab_tech
}  // namespace reks
}  // namespace psi
