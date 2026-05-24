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

struct Cassette;  // forward-declared; full definition in reks_cassette.h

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

struct EriPair {
    int p = -1;
    int q = -1;
};
inline constexpr bool operator==(const EriPair& a, const EriPair& b) {
    return a.p == b.p && a.q == b.q;
}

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
    std::vector<EriPair>       eri_reads;          // active-orbital ERI pairs (i<=j)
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

enum class DeltaKind : int {
    K2b_Fock = 0,   // Filatov 2017 eqs. B2 + B38-B49 Fock-difference form
    K2b_ERI  = 1,   // ERI fallback when no clean (L1, L2) microstate pair exists
    K2c_ERI  = 2    // 4-distinct-orbital ERI
};

struct DeltaSpec {
    DeltaKind   kind;
    int         fock_orbs[2];  // (p_active, q_active) for K2b_Fock; else {-1, -1}
    int         L1;            // clean Ms=0 microstate (K2b_Fock); else -1
    int         L2;            // clean Ms=+1 microstate (K2b_Fock); else -1
    int         sign;          // +1 if common in alpha of L1; -1 if in beta; 0 for ERI kinds
    int         eri_idx[4];    // (i1, i2, i3, i4) active-orbital indices for ERI kinds; else {-1, -1, -1, -1}
    const char* label;         // canonical "<pair1>_<pair2>", e.g. "ab_ad"; debug/diff only
};

struct StudioData {
    int n_microstates;
    int n_configs;
    int n_n_geminals;
    int n_m_geminals;
    int n_lagrangian_pairs;
    int n_active_orbitals;
    int n_orbitals_per_geminal;  // 2 for all current N/M-geminal variants; future 3-orbital codegen sets 3

    const Microstate*       microstates;
    const GeminalTemplate*  n_geminal_templates;
    const GeminalTemplate*  m_geminal_templates;
    const LagrangianPair*   lagrangian_pairs;
    const DiagDeps*         diag_deps;

    int                     n_delta_specs;            // 0 if the variant has no off-diagonal delta integrals
    const DeltaSpec*        delta_specs;              // length n_delta_specs
    int                     n_fock_microstate_Ls;     // sorted-unique L1/L2 from K2b_Fock specs
    const int*              fock_microstate_Ls;       // length n_fock_microstate_Ls

    // Jagged SI-walk coverage: row K spans [si_cov_offsets[K], si_cov_offsets[K+1]).
    // Union of DIAG_DEPS[K].microstate_writes, E-term L's involving row K, and
    // FOCK_MICROSTATE_LS when any K2 term involves row K.
    const int*              si_cov_data;
    const int*              si_cov_offsets;           // length n_configs + 1

    // (K_i, K_j) pairs (K_i < K_j) that need a B50 ERI tile.
    int                     n_b50_pairs;
    const std::pair<int,int>* b50_pairs;

    // SI config display names, length = n_configs.
    const char* const* si_config_names;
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

    // SI overlap element S[K_i, K_j] from FONs (mirrors compute_H_offdiag /
    // compute_RDM_block per-pair API). Valid for any i,j including i==j;
    // editor assembles the n x n overlap by iterating over edit_list.K_indices.
    double (*compute_S_overlap)(int K_i, int K_j,
                                const FONSnapshot& fons);

    // Off-diagonal transition 1-RDM block rho^(K_i, K_j)[p, q] in active space,
    // N_active x N_active row-major (mirrors compute_S_overlap / RDM_block
    // per-pair API). Diagonal (K_i == K_j) is computed by the editor via
    // compute_C_L; this entry is only invoked for i != j.
    void   (*compute_SI_RDM_block)(int K_i, int K_j,
                                   const FONSnapshot& fons,
                                   double* block_out, int N_active);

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

// Canonical SA pool indices per variant. Hand-rolled switch over s.variant
// since the codegen K-ordering places the SA prefix at the start of config_names
// and the count is variant-fixed (REKS22: 2, REKS44: 3, REKS66: 4).
std::vector<int> default_sa_indices(const StudioRef& s);

// Default SI edit_lists: single edit_list containing all K indices in [0, n_configs).
std::vector<std::vector<int>> default_si_indices(const StudioRef& s);

// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
// vector when n <= 0.
std::vector<double> uniform_weights(int n);

// Validate SA-REKS extras list. Returns 1 when extras == [[1]*M + [0]*M]
// (canonical HS overlay activates), 0 when extras is empty (no HS).
// Throws PSIEXCEPTION on size > 1, mismatched inner length, or non-canonical
// pattern.
int validate_extras_for_hs(const StudioRef& s,
                           const std::vector<std::vector<int>>& extras);

// Diabatic-RDM availability per variant: a const that mirrors the SI codegen
// override. true for the four currently-registered variants because each
// emits fill_diabatic_RDM; a future variant without diabatic RDM would add a
// branch returning false.
bool has_diabatic_rdm(Variant v);

// Cassette-driven active-orbital ERI pairs needed by editor::compute_SI_hamiltonian
// off-diagonal K2c_ERI deltas. Walks the cassette's delta and lagrangian
// dependencies; returns canonical (k<=l) pairs sorted lexicographically.
// Empty when the cassette references no K2c_ERI specs.
std::vector<std::pair<int,int>> collect_eri_pairs(const StudioRef&  studio,
                                                  const Cassette&   cassette);

// Materialize studio.data->lagrangian_pairs into a vector for downstream
// consumers (printers, registration paths) that expect vector ownership.
std::vector<LagrangianPair> lagrangian_pairs_view(const StudioData& sd);

}  // namespace arch
}  // namespace reks
}  // namespace psi
