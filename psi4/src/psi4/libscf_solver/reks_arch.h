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
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

struct Cassette;  // forward-declared; full definition in reks_cassette.h

enum class Variant {
    Reks22_Scheme0_Spin0,
    Reks44_Scheme0_Spin0,
    Reks44_Scheme1_Spin0,
    Reks66_Scheme0_Spin0
};

// Maximum number of FON generations (openness orders) the runtime stores:
// n, m, u, v, w -> REKS up to (10,10). Beyond this raises at catalog build.
inline constexpr int kMaxGen = 5;

struct GeminalFON {
    double p = 1.0;   // occupation of orbital p of the geminal pair
    double q = 1.0;   // occupation of orbital q of the geminal pair
};

struct FONSnapshot {
    // Generation-indexed FON storage: layers[gen][g] is the FON of geminal slot
    // g in generation gen (gen = openness order: 0=n PPS, 1=m OSS, 2=u DOSS, ...).
    // Each generation is an independent variational set on the same geminal slots.
    std::array<std::vector<GeminalFON>, kMaxGen> layers;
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
    std::vector<int>                          microstate_writes;
    std::array<std::vector<int>, kMaxGen>     geminal_reads;   // [gen] -> slots read
};

struct PairDeps {
    // Complete F_MO[L] footprint of this pair's off-diagonal element: the L read from
    // E_L[L] plus the L1/L2 carriers of its K2b_Fock deltas, pre-unioned by codegen.
    std::vector<int>                       fock_footprint;
    std::array<std::vector<int>, kMaxGen>  geminal_reads;   // [gen] -> slots read
    std::vector<DeltaKey>      delta_reads;
    std::vector<LagrangianKey> lagrangian_reads;
    std::vector<EriPair>       eri_reads;          // active-orbital ERI pairs (i<=j)
};

inline constexpr int kMaxActiveOrb = 8;  // covers REKS up to (8,8)

struct Microstate {
    std::array<int8_t, kMaxActiveOrb> alpha{};
    std::array<int8_t, kMaxActiveOrb> beta{};
    const char* label = nullptr;
};

/// Occupation bitmask of a microstate's alpha (beta=false) or beta string:
/// sum_i occ[i] << i over the n_active active orbitals. This is the single key
/// into reel.base_densities; all Fock/XC builders index base densities through
/// it so the bit convention lives in one place.
inline int base_density_index(const Microstate& m, int n_active, bool beta) {
    int idx = 0;
    for (int i = 0; i < n_active; ++i)
        idx += static_cast<int>(beta ? m.beta[i] : m.alpha[i]) << i;
    return idx;
}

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

struct CatalogData {
    int n_microstates;
    int n_configs;
    int n_geminals;              // geminal slots per generation (templates are generation-independent)
    int n_generations;           // number of FON generations = pairs M/2 (reks22:1 n, reks44:2 n,m, reks66:3 n,m,u)
    int n_lagrangian_pairs;
    int n_active_orbitals;
    int n_electrons;             // active electrons; N==M variants have n_electrons == n_active_orbitals
    int scheme;                  // variant scheme selector (0 = default); reks44 has scheme 0 and 1
    int n_orbitals_per_geminal;  // 2 for all current N/M-geminal variants; future 3-orbital codegen sets 3

    const Microstate*       microstates;
    const GeminalTemplate*  geminal_templates;   // length n_geminals; shared across generations
    const LagrangianPair*   lagrangian_pairs;
    const DiagDeps*         diag_deps;

    int                     n_delta_specs;            // 0 if the variant has no off-diagonal delta integrals
    const DeltaSpec*        delta_specs;              // length n_delta_specs

    // (K_i, K_j) pairs (K_i < K_j) that need a B50 ERI tile.
    int                     n_b50_pairs;
    const std::pair<int,int>* b50_pairs;

    // SI config display names, length = n_configs.
    const char* const* si_config_names;

    // SI config wavefunction def strings, parallel to si_config_names
    // (length = n_configs). nullptr for variants not yet regenerated.
    const char* const* si_config_defs;
};

struct CatalogFns {
    void   (*compute_C_L)(int K,
                          const FONSnapshot& fons,
                          std::vector<double>& C_L);

    // dC_L/dn_g and d2C_L/dn_g^2 within generation gen; slot gen is the
    // generation index (0=n, 1=m, 2=u, ...). Slots >= n_generations are nullptr.
    void   (*compute_weight_derivs[kMaxGen])(int K, int g,
                                             const FONSnapshot& fons,
                                             std::vector<double>& dC,
                                             std::vector<double>& d2C);

    const PairDeps* (*pair_deps_lookup)(int K_i, int K_j);

    double (*compute_H_offdiag)(int K_i, int K_j,
                                const FONSnapshot& fons,
                                const std::vector<double>& E_L,
                                const std::vector<double>& deltas,
                                const std::vector<double>& lagrangians);

    void   (*compute_RDM_block)(int K_i, int K_j,
                                const FONSnapshot& fons,
                                double* block_out, int N);

    bool   (*has_b50_pair)(int K_i, int K_j);

    // SI overlap element S[K_i, K_j] from FONs; same per-pair (K_i, K_j, fons)
    // signature as compute_H_offdiag / compute_RDM_block. Valid for any i,j
    // including i==j; the si crew assembles the n x n overlap by iterating
    // si_cassette.K_indices.
    double (*compute_S_overlap)(int K_i, int K_j,
                                const FONSnapshot& fons);

    // d^2 C_L[K] / (dx_{g_i} dx_{g_j}) within generation gen (x = that
    // generation's FON); zero when g_i == g_j. Cross-generation mixed second
    // derivatives are identically zero (block-diagonal Hessian), so there is one
    // builder per generation, indexed by gen; slots >= n_generations are nullptr.
    void   (*compute_mixed_weight_derivs[kMaxGen])(int K, int g_i, int g_j,
                                                   const FONSnapshot& fons,
                                                   std::vector<double>& d2C_mixed);
};

struct Catalog {
    Variant            variant;
    const CatalogData*  data;
    const CatalogFns*   fns;
};

Catalog make_catalog(int N, int M, int scheme, int spin);

// Display letter for a FON generation index: 0->'n', 1->'m', 2->'u', 3->'v',
// 4->'w'. Storage and logic are generation-indexed; this is for printers/labels
// only. Throws if gen is outside [0, kMaxGen).
char generation_letter(int gen);

// Wavefunction array-variable base name for a FON generation, used by READ-guess
// persistence/restore and the per-SI-state FON export: gen 0 -> "REKS FON",
// gen >= 1 -> "REKS <LETTER>_FON" (M_FON, U_FON, V_FON, W_FON).
std::string fon_array_name(int gen);

// Driver-side gate: returns true iff make_catalog(N,M,scheme,spin) is registered.
// The driver consults this before make_catalog and throws on an unregistered variant.
bool variant_supported(int N, int M, int scheme, int spin);

// Default SI si_cassettes: single si_cassette containing all K indices in [0, n_configs).
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

// si_config_names display name -> global config index K (case-insensitive).
// Throws with the valid-name list on miss.
int config_index_by_name(const Catalog& s, const std::string& name);

// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
// vector when n <= 0.
std::vector<double> uniform_weights(int n);

// Diabatic-RDM availability per variant: true for the four registered variants
// because each emits fill_diabatic_RDM; a variant without diabatic RDM returns
// false.
bool has_diabatic_rdm(Variant v);

// Cassette-driven active-orbital ERI pairs needed by si::build_hamiltonian
// off-diagonal K2c_ERI deltas. Walks the cassette's delta and lagrangian
// dependencies; returns canonical (k<=l) pairs sorted lexicographically.
// Empty when the cassette references no K2c_ERI specs.
std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&   cassette);

// Materialize catalog.data->lagrangian_pairs into a vector for downstream
// consumers (printers, registration paths) that expect vector ownership.
std::vector<LagrangianPair> lagrangian_pairs_view(const CatalogData& sd);

}  // namespace studio
}  // namespace reks
}  // namespace psi
