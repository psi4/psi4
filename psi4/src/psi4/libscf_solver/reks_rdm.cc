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
#include "psi4/libqt/qt.h"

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

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // Off-diagonal blocks (K_i != K_j).
    for (int i = 0; i < n_si; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (int j = 0; j < n_si; ++j) {
            if (i == j) continue;
            const int K_j = si_cassette.K_indices[j];
            double* block =
                &rho[(static_cast<size_t>(i) * n_si + j) * N2];
            si_cassette.compute_RDM_block(K_i, K_j, fons,
                                          block, N_act);
        }
    }

    // Diagonal blocks: only p==p written (off-diagonal stays at the 0.0 init);
    // the M sum runs over config_microstate_writes(K), not all n_mic microstates.
    std::vector<double> C_K(static_cast<size_t>(n_mic));
    for (int i = 0; i < n_si; ++i) {
        const int K = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K, fons, C_K);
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

    const int    n_si  = sir.n_states;
    const int    n_phys = sir.n_physical;
    const int    N_act = si_cassette.n_active_orbitals();
    const size_t N2    = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);

    if (static_cast<int>(si_cassette.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: si_cassette.K_indices size (" +
            std::to_string(si_cassette.K_indices.size()) +
            ") must match sir.n_states (" + std::to_string(n_si) + ")");
    }

    // Precondition the GEMMs read on: n_physical <= n_states and coeffs is the
    // n_states x n_states eigenvector matrix (rows 0..n_phys-1 read at stride n_si).
    if (n_phys > n_si ||
        sir.coeffs.size() != static_cast<size_t>(n_si) * n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: expects n_physical <= n_states and coeffs sized "
            "n_states^2 (got n_physical=" + std::to_string(n_phys) +
            ", n_states=" + std::to_string(n_si) +
            ", coeffs=" + std::to_string(sir.coeffs.size()) + ")");
    }

    // Two-sided transform rho_adiab^(IJ)_pq = Sum_{K,L} c_I^K c_J^L rho_diab^(KL)_pq
    // factored into two row-major GEMMs over the flattened (L,pq) / pq trailing axes:
    //   T[I][L][pq]         = Sum_K c[I][K] rho_diab[K][L][pq]   (one GEMM, rho_diab as n_si x row)
    //   rho_adiab[I][J][pq] = Sum_L c[J][L] T[I][L][pq]          (one GEMM per I, T_I as n_si x N2)
    // Null-space rows/blocks (I or J >= n_phys) stay at the 0.0 init.
    std::vector<double> rho_adiab(
        static_cast<size_t>(n_si) * n_si * N2, 0.0);
    if (n_phys < 1 || N2 == 0) return rho_adiab;

    const int row = n_si * static_cast<int>(N2);
    double* coeffs = const_cast<double*>(sir.coeffs.data());  // C_DGEMM needs non-const; not modified.
    std::vector<double> T(static_cast<size_t>(n_phys) * row);
    C_DGEMM('N', 'N', n_phys, row, n_si, 1.0, coeffs, n_si,
            const_cast<double*>(rho_diab.data()), row, 0.0, T.data(), row);
    for (int I = 0; I < n_phys; ++I) {
        C_DGEMM('N', 'N', n_phys, static_cast<int>(N2), n_si, 1.0, coeffs, n_si,
                T.data() + static_cast<size_t>(I) * row, static_cast<int>(N2),
                0.0, &rho_adiab[static_cast<size_t>(I) * row],
                static_cast<int>(N2));
    }
    return rho_adiab;
}

}  // namespace rdm
}  // namespace reks
}  // namespace psi
