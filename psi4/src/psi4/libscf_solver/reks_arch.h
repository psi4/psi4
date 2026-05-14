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

#pragma once

#include <array>
#include <cstdint>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace arch {

enum class Variant {
    Reks22_Scheme0_Spin0,
    Reks44_Scheme0_Spin0,
    Reks44_Scheme1_Spin0,
    Reks66_Scheme0_Spin0
};

struct GeminalFON {
    double p = 1.0;   // occupation of orbital p of the geminal pair
    double q = 1.0;   // occupation of orbital q of the geminal pair
};

struct FONSnapshot {
    std::vector<GeminalFON> n_fons;   // size = n_n_geminals (PPS layer)
    std::vector<GeminalFON> m_fons;   // size = n_m_geminals (OSS layer)
};

using DeltaKey      = int;
using LagrangianKey = int;

struct DiagDeps {
    std::vector<int> microstate_writes;
    std::vector<int> n_geminal_reads;
    std::vector<int> m_geminal_reads;
};

struct PairDeps {
    std::vector<int>           microstate_reads;   // L indices read from E_micro[L]
    std::vector<int>           n_geminal_reads;
    std::vector<int>           m_geminal_reads;
    std::vector<DeltaKey>      delta_reads;
    std::vector<LagrangianKey> lagrangian_reads;
};

struct SCFExtras {
    bool   hs_active       = false;
    double hs_weight       = 0.0;
    int    hs_microstate_L = -1;
};

inline constexpr int kMaxActiveOrb = 8;  // covers REKS up to (8,8)

struct Microstate {
    std::array<int8_t, kMaxActiveOrb> alpha{};
    std::array<int8_t, kMaxActiveOrb> beta{};
    const char* label = nullptr;
};

struct GeminalTemplate {
    int                scheme = 0;
    std::array<int, 2> orbitals{};
};

struct LagrangianPair {
    int orb_from = 0;
    int orb_to   = 0;
};

struct StudioData {
    int n_microstates;
    int n_configs;
    int n_n_geminals;
    int n_m_geminals;
    int n_lagrangian_pairs;
    int n_active_orbitals;

    const Microstate*       microstates;
    const GeminalTemplate*  n_geminal_templates;
    const GeminalTemplate*  m_geminal_templates;
    const LagrangianPair*   lagrangian_pairs;
    const DiagDeps*         diag_deps;
};

struct StudioFns {
    void   (*compute_C_L)(int K,
                          const FONSnapshot& fons,
                          std::vector<double>& C_L);

    void   (*compute_n_weight_derivs)(int K, int g,
                                      const FONSnapshot& fons,
                                      std::vector<double>& dC,
                                      std::vector<double>& d2C);

    void   (*compute_m_weight_derivs)(int K, int g,
                                      const FONSnapshot& fons,
                                      std::vector<double>& dC,
                                      std::vector<double>& d2C);

    const PairDeps* (*pair_deps_lookup)(int K_i, int K_j);

    double (*compute_H_offdiag)(int K_i, int K_j,
                                const FONSnapshot& fons,
                                const std::vector<double>& E_micro,
                                const std::vector<double>& deltas,
                                const std::vector<double>& lagrangians);

    void   (*compute_RDM_block)(int K_i, int K_j,
                                const FONSnapshot& fons,
                                double* block_out, int N);

    bool   (*has_b50_pair)(int K_i, int K_j);

    // SI overlap S(fons), n x n row-major.
    void   (*fill_SI_overlap)(const FONSnapshot& fons,
                              std::vector<double>& S, int n);

    // Off-diagonal transition 1-RDM tensor rho[i,j,p,q],
    // shape [n_si][n_si][n_active][n_active] row-major; diagonal i==j stays zero.
    void   (*fill_SI_RDM)(const FONSnapshot& fons,
                          double* rho, int n_si, int n_active);

    // Active orbital pairs (k < l) needing (ij|kl) tiles for the SI Hamiltonian.
    std::vector<std::pair<int,int>> (*get_active_eri_pairs)();

    // d^2 C_L[K] / (dn_{g_i} dn_{g_j}) within the n-layer; zero when g_i == g_j.
    void   (*compute_n_mixed_weight_derivs)(int K, int g_i, int g_j,
                                            const FONSnapshot& fons,
                                            std::vector<double>& d2C_mixed);
    // d^2 C_L[K] / (dm_{g_i} dm_{g_j}) within the m-layer; zero when g_i == g_j.
    void   (*compute_m_mixed_weight_derivs)(int K, int g_i, int g_j,
                                            const FONSnapshot& fons,
                                            std::vector<double>& d2C_mixed);
};

struct StudioRef {
    Variant            variant;
    const StudioData*  data;
    const StudioFns*   fns;
};

StudioRef make_studio(int N, int M, int scheme, int spin);

// Driver-side gate: returns true iff make_studio(N,M,scheme,spin) is registered.
// Driver consults this before calling make_studio; unsupported variants fall
// back to legacy-only execution without throwing.
bool variant_supported(int N, int M, int scheme, int spin);

}  // namespace arch
}  // namespace reks
}  // namespace psi
