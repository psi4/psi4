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

#include "reks_si.h"
#include "reks_si_types.h"
#include "reks_math.h"
#include "reks_report_level.h"
#include "reks_studio_eval.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace si {

using report::reports;

void build_hamiltonian(const studio::Reel&                 reel,
                            const studio::Cassette&             si_cassette,
                            const studio::SelectorPacks&      packs,
                            const std::vector<double>&        E_L,
                            const std::vector<double>&        lagrangians,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            int&                              n_out,
                            const ActiveEriTiles*             active_eri) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    n_out = n;
    H.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // Per-thread C_L window; compute_C_L sizes it on first touch in each thread.
    thread_local std::vector<double> C_K;

    // FON factors depend only on the snapshot, not on the config or pair; cache once.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.fon_pool(), si_cassette.n_fon_pool(),
                            si_cassette.fon_slot_pool(), si_cassette.fon_slot_idx(),
                            fons, &f_interp, fon_cache);

    // H[i,i] = sum_L C_L(K_i) * E_L[L]; L ranges over config_microstate_writes(K_i).
    // Rows are independent and equal-cost, so a static split balances them.
    double* const H_data = H.data();
    const size_t stride = static_cast<size_t>(n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, fons, C_K, fon_cache.data());
        double E_K = 0.0;
        for (int L : si_cassette.config_microstate_writes(K_i))
            E_K += C_K[L] * E_L[L];
        H_data[static_cast<size_t>(i) * stride + i] = E_K;
    }

    // Off-diagonals: walk the catalog's CSR pair rows for this cassette's configs. Pairs are
    // stored once, in the row of the lower global key, so visiting row K_i for each cassette
    // entry reaches every coupled pair exactly once whatever order K_indices happens to be in.
    // Uncoupled (i,j) keep the 0.0 from assign(). B50 damping uses only the diagonal (already
    // filled above) and the pair's has_scaling flag.
    const bool b50_active = hf_exchange_fraction < 1.0 - 1e-10;
    constexpr double b50_p1 = 0.619;
    constexpr double b50_p2 = 3.27;

    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();
    // A pair's value channels are varint-coded in the blob and decoded where they are
    // read; one buffer serves every pair of this build.
    thread_local std::vector<int> win_scratch;

    // Rows are independent: the CSR partitions the pairs, so a pair is reached once and
    // writes only its own (i,j) and (j,i). Row lengths span 604 to 10868 pairs on the
    // (10,10) catalog, hence dynamic scheduling.
#pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        double* const H_row_i = H_data + static_cast<size_t>(i) * stride;
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const int j = si_cassette.local_index(key_j[p]);
            if (j < 0) continue;

            const studio::coupling::PairRef pr = si_cassette.pair_ref(p);
            double H_ij = studio::coupling::eval_pair_H(
                si_cassette.pair_values(p, win_scratch), si_cassette.fon_pool(),
                si_cassette.fon_idx(),
                si_cassette.fon_slot_pool(), si_cassette.fon_slot_idx(),
                si_cassette.coeff_pool(), si_cassette.e_val_pool(),
                si_cassette.fock_idxpart(), si_cassette.fock_valpart(),
                packs.fock.data(),
                si_cassette.eri_idxpart(), si_cassette.eri_valpart(),
                packs.eri.data(),
                si_cassette.lagr_row_pool(), fons, E_L,
                reel.fock_aa_row, reel.fock_aa, si_cassette.n_active_orbitals(),
                *active_eri, lagrangians, fon_cache.data());

            // H_ij *= p1 * exp(-p2 * dE^4), dE = H_ii - H_jj. Both diagonals come from the
            // earlier loop and are final here.
            if (b50_active && pr.sh->has_scaling) {
                const double dE = H_row_i[i] - H_data[static_cast<size_t>(j) * stride + j];
                const double dE4 = dE * dE * dE * dE;
                H_ij *= b50_p1 * std::exp(-b50_p2 * dE4);
            }

            H_row_i[j] = H_ij;
            H_data[static_cast<size_t>(j) * stride + i] = H_ij;
        }
    }
}

void build_overlap(const studio::Reel&      reel,
                        const studio::Cassette&  si_cassette,
                        std::vector<double>&   S,
                        int&                   n_out) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    n_out = n;
    S.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // S_KK = 1 by normalization.
    double* const S_data = S.data();
    const size_t stride = static_cast<size_t>(n);
    for (int i = 0; i < n; ++i) S_data[static_cast<size_t>(i) * stride + i] = 1.0;

    // Off-diagonals: only configs joined by a catalog pair can overlap, a few percent of
    // the (i,j) grid. Walk the CSR pair rows for this cassette's configs.
    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();
    thread_local std::vector<int> win_scratch;

    // FON factors depend only on the snapshot, not on the pair; cache once.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.fon_pool(), si_cassette.n_fon_pool(),
                            si_cassette.fon_slot_pool(), si_cassette.fon_slot_idx(),
                            fons, &f_interp, fon_cache);

    // Same partitioning argument as build_hamiltonian: one visit per pair, disjoint writes.
#pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        double* const S_row_i = S_data + static_cast<size_t>(i) * stride;
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const int j = si_cassette.local_index(key_j[p]);
            if (j < 0) continue;
            const double S_ij = studio::coupling::eval_pair_S(
                si_cassette.pair_values(p, win_scratch).s_idx, si_cassette.fon_pool(),
                si_cassette.fon_idx(), si_cassette.fon_slot_pool(),
                si_cassette.fon_slot_idx(), si_cassette.coeff_pool(),
                si_cassette.s_row_pool(), fons, fon_cache.data());
            S_row_i[j] = S_ij;
            S_data[static_cast<size_t>(j) * stride + i] = S_ij;
        }
    }
}

reks::SIResult diagonalize(const studio::Cassette&  si_cassette,
                                          std::vector<double>    H,
                                          std::vector<double>    S,
                                          int                    n) {
    reks::SIResult result;
    result.n_states    = n;
    result.report_cap  = si_cassette.report_states;

    // Triangular sweep over n^2 entries: rows shorten with i, so guided scheduling.
    double max_offdiag = 0.0;
#pragma omp parallel for schedule(guided) reduction(max : max_offdiag)
    for (int i = 0; i < n; ++i) {
        const double* const S_row_i = S.data() + static_cast<size_t>(i) * n;
        double row_max = 0.0;
        for (int j = i + 1; j < n; ++j) row_max = std::max(row_max, std::abs(S_row_i[j]));
        max_offdiag = std::max(max_offdiag, row_max);
    }

    // H c = E S c: standard diagonalization when S == I (max_offdiag ~ 0), else
    // rank-revealing Lowdin generalized diagonalization (reks_math.h).
    std::vector<double> evals, evecs;
    if (max_offdiag < 1e-12) {
        if (reports(2))
            outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        lapack_diagonalize(H.data(), n, evals, evecs);
        result.n_physical = n;  // S == I: full rank, every state physical.
    } else {
        std::pair<std::vector<double>, std::vector<double>> s_eig;
        // S is block-diagonal: only configs joined by a catalog pair overlap, so each
        // block diagonalizes independently and exactly.
        lapack_diagonalize_blocked(S.data(), n, s_eig.first, s_eig.second);
        const std::vector<double>& s_evals = s_eig.first;

        constexpr double sigma = 1e-10;
        constexpr double mu    = 10.0;
        double s_min = *std::min_element(s_evals.begin(), s_evals.end());
        double s_max = *std::max_element(s_evals.begin(), s_evals.end());
        int n_near_null = 0;
        for (int i = 0; i < n; ++i) {
            if (s_evals[i] < sigma) ++n_near_null;
        }

        if (reports(2)) {
            outfile->Printf("\n  SI Eigenproblem: generalized (S != I), dimension %d\n", n);
            outfile->Printf("  Regularization: rank-revealing Lowdin, null-space truncation + "
                            "sentinel penalty (sigma = %.0e, mu = %.0e, E_penalty = %.0f)\n",
                            sigma, mu, mu / sigma);
        }
        if (reports(4)) {
            outfile->Printf("  Overlap S eigenvalues:\n");
            for (int i = 0; i < n; ++i) {
                const char* flag = (s_evals[i] < sigma) ? "  [NULL-SPACE]" : "";
                outfile->Printf("    s[%2d] = %14.6e%s\n", i, s_evals[i], flag);
            }
        }
        if (reports(2)) {
            outfile->Printf("  Physical: %d / %d states, null-space: %d (s < sigma)\n",
                            n - n_near_null, n, n_near_null);
            outfile->Printf("  s_min = %.6e, s_max = %.6e\n", s_min, s_max);
        }

        // n_physical = rank of S (eigenvalues >= sigma).
        result.n_physical = n - n_near_null;

        generalized_diagonalize(H.data(), S.data(), n, evals, evecs, sigma, mu, &s_eig);
    }

    result.energies = std::move(evals);

    // Invariant: physical roots occupy the prefix [0, n_physical); the suffix carries
    // the mu/sigma sentinel. A broken ordering would silently clip or leak states --
    // fail loud instead.
    {
        constexpr double kSentinelFloor = 1e10;  // physical SI energies ~ -2 Ha; sentinel = mu/sigma = 1e11.
        for (int i = 0; i < result.n_physical; ++i)
            if (!(result.energies[i] < kSentinelFloor))
                throw std::runtime_error("reks::si::diagonalize: physical state " +
                    std::to_string(i) + " carries sentinel energy -- ordering invariant broken");
        for (int i = result.n_physical; i < n; ++i)
            if (!(result.energies[i] > kSentinelFloor))
                throw std::runtime_error("reks::si::diagonalize: null-space state " +
                    std::to_string(i) + " lacks sentinel energy -- ordering invariant broken");
    }

    // Transpose evecs (columns) to row-major rows. Rows are states, and no reader goes past
    // the presented ones, so the transpose stops at n_show.
    const int n_show = result.n_show(n);
    result.coeffs.resize(static_cast<size_t>(n_show) * n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n_show; ++i) {
        double* const c_row_i = result.coeffs.data() + static_cast<size_t>(i) * n;
        const double* const ev = evecs.data() + i;
        for (int j = 0; j < n; ++j) c_row_i[j] = ev[static_cast<size_t>(j) * n];
    }

    // The composition table is the only reader of Sc, so the whole block -- product
    // included -- sits behind the level gate.
    if (reports(2)) {
        // |c^T S c| ~ 1: physical eigenvector; ~ 0: null-space artifact.
        outfile->Printf("  SI eigenvalues and composition (|w_j| > 5%%, w_j = c_j*(Sc)_j):\n");
        // ScAll[i*n+j] = sum_k S[j][k] c_i[k] = (S c_i)_j, over the rows coeffs carries.
        // transb='T' reads rows of S, assumes no symmetry.
        std::vector<double> ScAll(static_cast<size_t>(n_show) * n, 0.0);
        if (n_show > 0)
            C_DGEMM('N', 'T', n_show, n, n, 1.0, result.coeffs.data(), n, S.data(), n,
                    0.0, ScAll.data(), n);

        for (int i = 0; i < n_show; ++i) {
            const double* Sc = ScAll.data() + static_cast<size_t>(i) * n;
            const double cSc = C_DDOT(n, &result.coeffs[static_cast<size_t>(i) * n], 1, Sc, 1);

            const char* flag = (std::abs(cSc) < 0.5) ? "  [null-space]" : "";
            outfile->Printf("    E[%2d] = %20.12f%s  ", i, result.energies[i], flag);

            if (std::abs(cSc) < 0.5) {
                outfile->Printf("[c^T S c = %.2e]\n", cSc);
                continue;
            }

            std::vector<std::pair<double, int>> contribs;
            const double* const c_row_i = result.coeffs.data() + static_cast<size_t>(i) * n;
            for (int j = 0; j < n; ++j) {
                double w = c_row_i[j] * Sc[j];
                if (std::abs(w) > 0.05) contribs.push_back({w, j});
            }
            std::sort(contribs.begin(), contribs.end(),
                      [](const auto& a, const auto& b) {
                          return std::abs(a.first) > std::abs(b.first);
                      });
            for (const auto& [w, j] : contribs) {
                const int K = (j >= 0 && j < static_cast<int>(si_cassette.K_indices.size()))
                                  ? si_cassette.K_indices[j] : j;
                const char* name = si_cassette.si_config_name(K);
                std::string fallback;
                if (!name) {
                    fallback = "cfg" + std::to_string(K);
                    name = fallback.c_str();
                }
                outfile->Printf(" %s(%+3.0f%%)", name, w * 100.0);
            }
            outfile->Printf("\n");
        }
    }

    // Neither solver writes into H or S, so the buffers built above are handed over as they
    // stand once every read of them is done.
    result.hamiltonian = std::move(H);
    result.overlap     = std::move(S);

    return result;
}

}  // namespace si
}  // namespace reks
}  // namespace psi
