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
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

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

// Build the deltas vector in DELTA_SPECS order. Length = n_delta_specs;
// empty when the variant has no off-diagonal delta integrals (e.g. REKS(2,2)).
//
// K2b_Fock: 0.5 * (sign * D[L1] + D[L2])(p, q)
//     where D[L] = F_beta_MO[L] - F_alpha_MO[L] (MO basis), read from the active
//     rows: arows[fock_orbs[0]][q] = F_MO(p, q),
//     (p, q) = (active_mo_indices[fock_orbs[0]], active_mo_indices[fock_orbs[1]]),
//     sign = +1 when the common active orbital lives in alpha of L1,
//            -1 when it lives in beta. See Filatov 2017 eqs. B2 + B38-B49.
//
// K2c_ERI: active_eri.at(eri_idx[0], eri_idx[1], eri_idx[2], eri_idx[3]).
// F_arows_*_L hold the active rows of the per-L MO Fock (row a_idx = MO
// active_mo_indices[a_idx]). K2b_Fock deltas read only active x active elements.
std::vector<double> build_delta_pool(
    const studio::Cassette&             spec_cassette,
    const std::vector<int>&           delta_keys,
    const std::vector<SharedMatrix>&  F_arows_a_L,
    const std::vector<SharedMatrix>&  F_arows_b_L,
    const std::vector<int>&           active_mo_indices,
    const ActiveEriTiles&             active_eri) {
    const int n_specs = spec_cassette.n_delta_specs();
    std::vector<double> deltas(static_cast<size_t>(n_specs), 0.0);

    // Compute only the deltas listed in delta_keys (the cassette-union of
    // deltas_active); the rest stay 0.0. active_eri is scoped to the union ERI
    // pairs, so every K2c spec here has a tile. deltas stays full-size (n_specs)
    // so compute_H_offdiag's spec-indexed reads land correctly. The spec table
    // is variant-global, so spec_cassette may be any cassette of the run.
    for (int i : delta_keys) {
        const studio::DeltaSpec& spec = spec_cassette.delta_spec(i);
        switch (spec.kind) {
            case studio::DeltaKind::K2b_Fock: {
                // Active-row index = fock_orbs[0] (active order); column = MO
                // index of active orbital fock_orbs[1]. F_MO is symmetric, so
                // arows[fock_orbs[0]][q] = F_MO(p, q) with p = MO of fock_orbs[0].
                const int r  = spec.fock_orbs[0];
                const int q  = active_mo_indices[spec.fock_orbs[1]];
                const int L1 = spec.L1;
                const int L2 = spec.L2;
                const double D_L1 = (*F_arows_b_L[L1])(r, q) - (*F_arows_a_L[L1])(r, q);
                const double D_L2 = (*F_arows_b_L[L2])(r, q) - (*F_arows_a_L[L2])(r, q);
                deltas[i] = 0.5 * (spec.sign * D_L1 + D_L2);
                break;
            }
            case studio::DeltaKind::K2c_ERI: {
                deltas[i] = active_eri.at(spec.eri_idx[0], spec.eri_idx[1],
                                          spec.eri_idx[2], spec.eri_idx[3]);
                break;
            }
            case studio::DeltaKind::K2b_ERI: {
                throw std::runtime_error(
                    "REKS Studio si::build_delta_pool: K2b_ERI kind "
                    "is not emitted by any registered variant; spec label='" +
                    std::string(spec.label ? spec.label : "?") + "'");
            }
        }
    }
    return deltas;
}

void build_hamiltonian(const studio::Reel&                 reel,
                            const studio::Cassette&             si_cassette,
                            const std::vector<double>&        E_L,
                            const std::vector<double>&        deltas,
                            const std::vector<double>&        lagrangians,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            int&                              n_out) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    n_out = n;
    H.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    const int n_micro_studio = si_cassette.n_catalog_microstates();
    thread_local std::vector<double> C_K;
    if (static_cast<int>(C_K.size()) < n_micro_studio) C_K.resize(n_micro_studio);

    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, reel.fon_state, C_K);
        double E_K = 0.0;
        for (int L : si_cassette.config_microstate_writes(K_i))
            E_K += C_K[L] * E_L[L];
        H[i * n + i] = E_K;
    }

    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (int j = i + 1; j < n; ++j) {
            const int K_j = si_cassette.K_indices[j];
            const double H_ij = si_cassette.compute_H_offdiag(
                K_i, K_j, reel.fon_state, E_L, deltas, lagrangians);
            H[i * n + j] = H_ij;
            H[j * n + i] = H_ij;
        }
    }

    // B50 scaling: applied only for fractional HF exchange and only for pairs
    // flagged by has_b50_pair.
    if (hf_exchange_fraction < 1.0 - 1e-10) {
        constexpr double p1 = 0.619;
        constexpr double p2 = 3.27;
        for (int i = 0; i < n; ++i) {
            const int K_i = si_cassette.K_indices[i];
            for (int j = i + 1; j < n; ++j) {
                const int K_j = si_cassette.K_indices[j];
                if (!si_cassette.has_b50_pair(K_i, K_j)) continue;
                const double dE = H[i * n + i] - H[j * n + j];
                const double dE4 = dE * dE * dE * dE;
                const double scale = p1 * std::exp(-p2 * dE4);
                H[i * n + j] *= scale;
                H[j * n + i] *= scale;
            }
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

    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        S[i * n + i] = si_cassette.compute_S_overlap(K_i, K_i, reel.fon_state);
        for (int j = i + 1; j < n; ++j) {
            const int K_j = si_cassette.K_indices[j];
            const double S_ij = si_cassette.compute_S_overlap(K_i, K_j, reel.fon_state);
            S[i * n + j] = S_ij;
            S[j * n + i] = S_ij;
        }
    }
}

reks::SIResult diagonalize(const studio::Cassette&  si_cassette,
                                          std::vector<double>    H,
                                          std::vector<double>    S,
                                          int                    n) {
    reks::SIResult result;
    result.n_states    = n;
    result.hamiltonian = H;
    result.overlap     = S;

    double max_offdiag = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            max_offdiag = std::max(max_offdiag, std::abs(S[i * n + j]));

    std::vector<double> evals, evecs;
    if (max_offdiag < 1e-12) {
        outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        jacobi_diagonalize(H.data(), n, evals, evecs);
        result.n_physical = n;  // S == I: full rank, every state physical.
    } else {
        std::vector<double> S_diag(S);
        std::vector<double> s_evals, s_evecs;
        jacobi_diagonalize(S_diag.data(), n, s_evals, s_evecs);

        constexpr double sigma = 1e-10;
        constexpr double mu    = 10.0;
        double s_min = *std::min_element(s_evals.begin(), s_evals.end());
        double s_max = *std::max_element(s_evals.begin(), s_evals.end());
        int n_near_null = 0;
        for (int i = 0; i < n; ++i) {
            if (s_evals[i] < sigma) ++n_near_null;
        }

        outfile->Printf("\n  SI Eigenproblem: generalized (S != I), dimension %d\n", n);
        outfile->Printf("  Regularization: rank-revealing Lowdin, null-space truncation + sentinel "
                        "penalty (sigma = %.0e, mu = %.0e, E_penalty = %.0f)\n",
                        sigma, mu, mu / sigma);
        outfile->Printf("  Overlap S eigenvalues:\n");
        for (int i = 0; i < n; ++i) {
            const char* flag = (s_evals[i] < sigma) ? "  [NULL-SPACE]" : "";
            outfile->Printf("    s[%2d] = %14.6e%s\n", i, s_evals[i], flag);
        }
        outfile->Printf("  Physical: %d / %d states, null-space: %d (s < sigma)\n",
                        n - n_near_null, n, n_near_null);
        outfile->Printf("  s_min = %.6e, s_max = %.6e\n", s_min, s_max);

        // Physical states = rank of S; null-space roots get the mu/sigma sentinel
        // energy and occupy the suffix [n_physical, n_states) (generalized_diagonalize
        // sorts physical roots first).
        result.n_physical = n - n_near_null;

        generalized_diagonalize(H.data(), S.data(), n, evals, evecs, sigma, mu);
    }

    result.energies = std::move(evals);

    // Invariant: physical roots occupy the prefix [0, n_physical); the suffix carries
    // the mu/sigma sentinel. Per-state consumers truncate on n_physical, so a broken
    // ordering would silently clip or leak states -- fail loud instead.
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

    // Transpose evecs (columns) to row-major rows.
    result.coeffs.resize(static_cast<size_t>(n) * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            result.coeffs[i * n + j] = evecs[j * n + i];

    // SI composition with Mulliken weights w_j = c_j*(Sc)_j; |c^T S c|~1 = physical
    // eigenvector, ~0 = Tikhonov null-space artifact (positive E is OK on its own).
    outfile->Printf("  SI eigenvalues and composition (|w_j| > 5%%, w_j = c_j*(Sc)_j):\n");
    std::vector<double> Sc(n);
    for (int i = 0; i < n; ++i) {
        std::fill(Sc.begin(), Sc.end(), 0.0);
        double cSc = 0.0;
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k)
                Sc[j] += result.overlap[j * n + k] * result.coeffs[i * n + k];
            cSc += result.coeffs[i * n + j] * Sc[j];
        }

        const char* flag = (std::abs(cSc) < 0.5) ? "  [null-space]" : "";
        outfile->Printf("    E[%2d] = %20.12f%s  ", i, result.energies[i], flag);

        if (std::abs(cSc) < 0.5) {
            outfile->Printf("[c^T S c = %.2e]\n", cSc);
            continue;
        }

        std::vector<std::pair<double, int>> contribs;
        for (int j = 0; j < n; ++j) {
            double w = result.coeffs[i * n + j] * Sc[j];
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

    return result;
}

}  // namespace si
}  // namespace reks
}  // namespace psi
