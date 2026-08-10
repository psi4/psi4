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

#include "reks_studio_eval.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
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

    // FON factors depend only on the snapshot, not on the block; cache once.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.fon_pool(), si_cassette.n_fon_pool(),
                            si_cassette.fon_slot_pool(), si_cassette.fon_slot_idx(),
                            fons, &f_interp, fon_cache);

    // Off-diagonal blocks (K_i != K_j): the catalog's rdm_elems index lists exactly the
    // live (key_i <= key_j) blocks, so blocks absent from it keep the 0.0 rho was
    // allocated with. Diagonal rows are skipped, the loop below owns those blocks.
    const studio::BlockRow* rdm_rows = si_cassette.rdm_elems();
    for (int r = 0; r < si_cassette.n_rdm_elems(); ++r) {
        const studio::BlockRow& br = rdm_rows[r];
        if (br.key_i == br.key_j) continue;
        const int i = si_cassette.local_index(br.key_i);
        const int j = si_cassette.local_index(br.key_j);
        if (i < 0 || j < 0) continue;
        double* block_ij = &rho[(static_cast<size_t>(i) * n_si + j) * N2];
        si_cassette.compute_RDM_row(br, fons, block_ij, N_act, fon_cache.data());
        std::copy(block_ij, block_ij + N2,
                  &rho[(static_cast<size_t>(j) * n_si + i) * N2]);
    }

    // Diagonal blocks (p == q only); M restricted to config_microstate_writes(K).
    std::vector<double> C_K(static_cast<size_t>(n_mic));
    for (int i = 0; i < n_si; ++i) {
        const int K = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K, fons, C_K, fon_cache.data());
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
    const int    n_rep = sir.n_report();
    const int    N_act = si_cassette.n_active_orbitals();
    const size_t N2    = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);

    if (static_cast<int>(si_cassette.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: si_cassette.K_indices size (" +
            std::to_string(si_cassette.K_indices.size()) +
            ") must match sir.n_states (" + std::to_string(n_si) + ")");
    }

    // Precondition for the GEMM below: n_physical <= n_states, and coeffs is the
    // n_states x n_states eigenvector matrix (rows 0..n_rep-1 read at stride n_si).
    if (sir.n_physical > n_si ||
        sir.coeffs.size() != static_cast<size_t>(n_si) * n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: expects n_physical <= n_states and coeffs sized "
            "n_states^2 (got n_physical=" + std::to_string(sir.n_physical) +
            ", n_states=" + std::to_string(n_si) +
            ", coeffs=" + std::to_string(sir.coeffs.size()) + ")");
    }

    // Two-sided transform rho_adiab^(IJ)_pq = sum_{K,L} c_I^K c_J^L rho_diab^(KL)_pq
    // factored into two contractions over the flattened (L,pq) / pq trailing axes:
    //   T[L][I][pq]         = sum_K c[I][K] rho_diab[K][L][pq]   (sparse over CSR rows of rho_diab)
    //   rho_adiab[J][I][pq] = sum_L c[J][L] T[L][I][pq]          (one GEMM, T as n_si x n_rep*N2)
    // rho_diab^(KL) == rho_diab^(LK), so rho_adiab is symmetric under I <-> J and the GEMM's
    // [J][I] output is the wanted [I][J] array; that argument holds only while both axes
    // carry the same bound, so out_row and the GEMM's row count move together. Only the
    // reported states carry a transform, so the result is stored at block-row stride n_rep.
    const size_t out_row = static_cast<size_t>(n_rep) * N2;
    std::vector<double> rho_adiab(static_cast<size_t>(n_rep) * out_row, 0.0);
    if (n_rep < 1 || N2 == 0) return rho_adiab;

    const int row = n_si * static_cast<int>(N2);
    double* coeffs = const_cast<double*>(sir.coeffs.data());  // C_DGEMM needs non-const; not modified.

    // rho_diab is sparse; build CSR over K-rows, splitting each column into its (L, pq)
    // halves so the scatter below needs no division.
    std::vector<size_t> nz_row(static_cast<size_t>(n_si) + 1, 0);
    for (int K = 0; K < n_si; ++K) {
        const double* r = &rho_diab[static_cast<size_t>(K) * row];
        size_t cnt = 0;
        for (int c = 0; c < row; ++c)
            if (r[c] != 0.0) ++cnt;
        nz_row[K + 1] = nz_row[K] + cnt;
    }
    std::vector<int>    nz_L(nz_row[n_si]);
    std::vector<int>    nz_pq(nz_row[n_si]);
    std::vector<double> nz_val(nz_row[n_si]);
    for (int K = 0; K < n_si; ++K) {
        const double* r = &rho_diab[static_cast<size_t>(K) * row];
        size_t z = nz_row[K];
        for (int c = 0; c < row; ++c)
            if (r[c] != 0.0) {
                nz_L[z]   = c / static_cast<int>(N2);
                nz_pq[z]  = c % static_cast<int>(N2);
                nz_val[z] = r[c];
                ++z;
            }
    }

    std::vector<double> T(static_cast<size_t>(n_si) * out_row, 0.0);
    for (int I = 0; I < n_rep; ++I) {
        const double* ci = coeffs + static_cast<size_t>(I) * n_si;
        const size_t base = static_cast<size_t>(I) * N2;
        for (int K = 0; K < n_si; ++K) {
            const double a = ci[K];
            if (a == 0.0) continue;
            for (size_t z = nz_row[K]; z < nz_row[K + 1]; ++z)
                T[static_cast<size_t>(nz_L[z]) * out_row + base + nz_pq[z]] += a * nz_val[z];
        }
    }

    C_DGEMM('N', 'N', n_rep, static_cast<int>(out_row), n_si, 1.0, coeffs, n_si,
            T.data(), static_cast<int>(out_row), 0.0, rho_adiab.data(),
            static_cast<int>(out_row));
    return rho_adiab;
}

}  // namespace rdm
}  // namespace reks
}  // namespace psi
