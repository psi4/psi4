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

#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace lab_tech {

// =============================================================================
// Display label helpers
// =============================================================================

std::string orbital_label(int p) {
    if (p < 0) return "?";
    return std::string(1, static_cast<char>('a' + p));
}

std::string microstate_label(const arch::StudioData& studio, int L) {
    if (L < 0 || L >= studio.n_microstates) return "";
    const auto& ms = studio.microstates[L];
    const int N = studio.n_active_orbitals;
    std::string s = "|";
    bool first = true;
    for (int i = 0; i < N; ++i) {
        if (ms.alpha[i]) {
            if (!first) s += ",";
            s += orbital_label(i);
            first = false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (ms.beta[i]) {
            if (!first) s += ",";
            s += orbital_label(i);
            s += "_";
            first = false;
        }
    }
    s += "|";
    return s;
}

std::string si_config_name(const arch::StudioData& studio, int K) {
    if (studio.si_config_names != nullptr &&
        K >= 0 && K < studio.n_configs &&
        studio.si_config_names[K] != nullptr) {
        return studio.si_config_names[K];
    }
    return "cfg" + std::to_string(K);
}

std::string method_label(const arch::StudioData& studio, int n_sa, int n_si) {
    // Assumes REKS(N,N): n_electrons == n_active_orbitals. True for all current
    // variants. If future REKS(N,M) with N != M is added, StudioData must
    // expose n_electrons explicitly (single int field, generator extension).
    const int M = studio.n_active_orbitals;
    std::string s;
    if (n_si > 0 && n_si != n_sa) s = std::to_string(n_si) + "SI-";
    s += std::to_string(n_sa) + "SA-REKS(" + std::to_string(M) + "," +
         std::to_string(M) + ")";
    return s;
}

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

void print_adiabatic_energies(const REKSActiveSpace::SIResult& sir) {
    const int n_print = static_cast<int>(sir.energies.size());
    if (n_print < 1) return;

    outfile->Printf("\n    Adiabatic State Energies\n");
    outfile->Printf("    ------------------------\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("      SSR State S%-2d  %20.12f Ha\n", i, sir.energies[i]);
    }
    outfile->Printf("    ------------------------\n");
}

void print_excitation_energies(const REKSActiveSpace::SIResult& sir) {
    const int n_print = static_cast<int>(sir.energies.size());
    if (n_print < 2) return;

    outfile->Printf("\n    Excitation Energies (from S0)\n");
    outfile->Printf("    -----------------------------\n");
    for (int i = 1; i < n_print; ++i) {
        const double dE = sir.energies[i] - sir.energies[0];
        outfile->Printf("      S0 -> S%-2d: Delta E = %12.6f Ha = %12.6f eV\n",
                        i, dE, dE * 27.21138624598);
    }
    outfile->Printf("    -----------------------------\n");
}

void print_microstate_energies(const arch::StudioData&    studio,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_micro) {
    const int n = static_cast<int>(studio_L_indices.size());
    if (n == 0 || static_cast<int>(E_micro.size()) < n) return;

    std::vector<std::string> labels(n);
    int max_w = 0;
    for (int k = 0; k < n; ++k) {
        labels[k] = microstate_label(studio, studio_L_indices[k]);
        max_w = std::max(max_w, static_cast<int>(labels[k].size()));
    }

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return E_micro[a] < E_micro[b]; });

    outfile->Printf("    Microstate Energies (sorted by energy)\n");
    outfile->Printf("    --------------------------------------\n");
    for (int k : order) {
        outfile->Printf("      E[%-*s] = %20.12f Ha\n",
                        max_w, labels[k].c_str(), E_micro[k]);
    }
    outfile->Printf("    --------------------------------------\n\n");
}

void print_lagrangian_eri_table(const arch::StudioData&             studio,
                                const std::vector<arch::LagrangianPair>& lagrangian_pairs,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris) {
    const int N = studio.n_active_orbitals;
    if (N < 2) return;

    auto orb_label_at = [](int p) { return orbital_label(p); };

    std::vector<std::pair<int,int>> pairs;
    pairs.reserve(static_cast<size_t>(N) * (N - 1) / 2);
    for (int p = 0; p < N; ++p)
        for (int q = p + 1; q < N; ++q) pairs.emplace_back(p, q);
    const int M = static_cast<int>(pairs.size());

    std::vector<std::string> pair_label(M);
    for (int i = 0; i < M; ++i)
        pair_label[i] = orb_label_at(pairs[i].first) + orb_label_at(pairs[i].second);

    std::vector<double> eps_orb(static_cast<size_t>(N) * N, 0.0);
    for (size_t k = 0; k < lagrangian_pairs.size() && k < lagrangians.size(); ++k) {
        const int i = lagrangian_pairs[k].orb_from;
        const int j = lagrangian_pairs[k].orb_to;
        if (i < 0 || j < 0 || i >= N || j >= N) continue;
        eps_orb[i * N + j] = lagrangians[k];
        eps_orb[j * N + i] = lagrangians[k];
    }

    const bool have_eris = !pair_eris.empty() && pair_eris.n_active() == N;

    const int eri_cell_w = 11;
    const int header_w = 2 + 4 + 4 + 10 + 3 + eri_cell_w * M + 1;
    const int rule_w = std::max(85, header_w);
    std::string rule(rule_w, '-');

    outfile->Printf("\n    Lagrangian eps_pq and ERI (pq|st) for building SSR(%d,%d) Hamiltonian matrix\n",
                    N, N);
    outfile->Printf("    %s\n", rule.c_str());
    outfile->Printf("      pq      eps_pq    st:");
    for (int j = 0; j < M; ++j) outfile->Printf(" %10s", pair_label[j].c_str());
    outfile->Printf("\n");
    outfile->Printf("    %s\n", rule.c_str());
    for (int i = 0; i < M; ++i) {
        const int p = pairs[i].first;
        const int q = pairs[i].second;
        const double eps_pq = eps_orb[p * N + q];
        outfile->Printf("      %-2s  %10.6f      ", pair_label[i].c_str(), eps_pq);
        for (int j = 0; j < M; ++j) {
            if (i == j) {
                outfile->Printf("     --    ");
            } else if (have_eris) {
                const int s = pairs[j].first;
                const int t = pairs[j].second;
                const double v = pair_eris.at(p, q, s, t);
                outfile->Printf(" %10.6f", v);
            } else {
                outfile->Printf("        - ");
            }
        }
        outfile->Printf("\n");
    }
    outfile->Printf("    %s\n", rule.c_str());
    if (!have_eris) {
        outfile->Printf("    (ERI (pq|st) not provided; showing eps_pq column only)\n");
    }
}

void print_si_matrix(const arch::StudioData&    studio,
                     const char*                title,
                     const std::vector<double>& M,
                     int                        nsi,
                     const std::vector<int>&    K_indices) {
    if (nsi <= 0 || static_cast<int>(M.size()) < nsi * nsi) return;

    const int ncol = std::max(1, REKSActiveSpace::kSIBlockColumns);
    const int nblocks = (nsi + ncol - 1) / ncol;
    const bool use_slice = static_cast<int>(K_indices.size()) == nsi;

    auto label_at = [&](int i) -> std::string {
        const int K = use_slice ? K_indices[i] : i;
        return si_config_name(studio, K);
    };

    outfile->Printf("\n    %s (%dx%d)\n", title, nsi, nsi);
    outfile->Printf("    -----------------------------------------\n");
    for (int b = 0; b < nblocks; ++b) {
        const int j0 = b * ncol;
        const int j1 = std::min(j0 + ncol, nsi);
        outfile->Printf("      %-12s", "");
        for (int j = j0; j < j1; ++j) {
            outfile->Printf("  %12s", label_at(j).c_str());
        }
        outfile->Printf("\n");
        for (int i = 0; i < nsi; ++i) {
            outfile->Printf("      %-12s", label_at(i).c_str());
            for (int j = j0; j < j1; ++j) {
                outfile->Printf("  %+12.6f", M[i * nsi + j]);
            }
            outfile->Printf("\n");
        }
        if (b + 1 < nblocks) outfile->Printf("\n");
    }
    outfile->Printf("    -----------------------------------------\n");
}

}  // namespace lab_tech
}  // namespace reks
}  // namespace psi
