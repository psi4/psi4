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

struct Cassette;

enum class Variant {
    Reks22_Spin0,
    Reks44_Spin0,
    Reks66_Spin0
};

/// Maximum FON generations (openness orders): n, m, u, v, w; covers REKS up to (10,10).
inline constexpr int kMaxGen = 5;

struct GeminalFON {
    double p = 1.0;   ///< occupation of orbital p of the geminal pair
    double q = 1.0;   ///< occupation of orbital q of the geminal pair
};

struct FONSnapshot {
    /// Generation-indexed FON storage: layers[gen][g] is the FON of geminal slot
    /// g in generation gen (gen = openness order: 0=n PPS, 1=m OSS, 2=u DOSS, ...).
    std::array<std::vector<GeminalFON>, kMaxGen> layers;
};

using DeltaKey = int;

struct DiagDeps {
    std::vector<int>                          microstate_writes;
    std::array<std::vector<int>, kMaxGen>     geminal_reads;   ///< [gen] -> slots read
};

/// Non-owning view of a run of ints.
struct IntSpan {
    const int* data = nullptr;
    int        n    = 0;
    constexpr const int* begin() const noexcept { return data; }
    constexpr const int* end()   const noexcept { return data + n; }
    constexpr bool       empty() const noexcept { return n == 0; }
    constexpr int        size()  const noexcept { return n; }
};

struct PairDeps {
    /// Microstate indices L whose F_MO[L] this off-diagonal element reads.
    IntSpan fock_footprint;
    IntSpan geminal_reads[kMaxGen];   ///< [gen] -> slots read; index == absolute FON generation
    IntSpan delta_reads;
};

inline constexpr int kMaxActiveOrb = 8;  ///< covers REKS up to (8,8)

struct Microstate {
    std::array<int8_t, kMaxActiveOrb> alpha{};
    std::array<int8_t, kMaxActiveOrb> beta{};
    const char* label = nullptr;
};

/// Occupation bitmask of a microstate's alpha (beta=false) or beta string:
/// sum_i occ[i] << i over the n_active active orbitals.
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

// Off-diagonal integral forms. Equation/appendix numbers refer to M. Filatov,
// T. J. Martinez, K. S. Kim, J. Chem. Phys. 147, 064104 (2017).
enum class DeltaKind : int {
    K2b_Fock = 0,   ///< Fock-difference form, Eqs. B2 + B38-B49
    K2b_ERI  = 1,   ///< ERI fallback when no clean (L1, L2) microstate pair exists
    K2c_ERI  = 2    ///< 4-distinct-orbital ERI
};

struct DeltaSpec {
    DeltaKind   kind;
    int         fock_orbs[2];  ///< (p_active, q_active) for K2b_Fock; else {-1, -1}
    int         L1;            ///< clean Ms=0 microstate (K2b_Fock); else -1
    int         L2;            ///< clean Ms=+1 microstate (K2b_Fock); else -1
    int         sign;          ///< +1 if common in alpha of L1; -1 if in beta; 0 for ERI kinds
    int         eri_idx[4];    ///< (i1, i2, i3, i4) active-orbital indices for ERI kinds; else {-1, -1, -1, -1}
    const char* label;         ///< canonical "<pair1>_<pair2>", e.g. "ab_ad"
};

// Value-formula IR: each element (H off-diagonal, 1-RDM cell, overlap, config weight)
// is a signed sum of terms, each coeff * product(FON factors) * optional payload.

enum FonKind : int {
    kFonLinear    = 0,   // * (use_q ? q : p)
    kFonSqrtGroup = 1,   // * sqrt( prod over radicand window of (use_q ? q : p) )
    kFonFinterp   = 2    // * f_interp(p * q)
};

struct FonSlot {         // one geminal read: fons.layers[gen][g].p (or .q)
    int gen;             // FON generation (n=0, m=1, u=2, v=3, w=4)
    int g;               // global geminal slot
    int use_q;           // read .q instead of .p (LINEAR / SQRT radicand only)
};

struct FonFactor {       // one multiplicative factor of a term
    int kind;            // FonKind
    int slot;            // kFonLinear / kFonFinterp: index into the FonSlot pool
    int rad_off;         // kFonSqrtGroup: window [rad_off, rad_off+rad_n) into FonSlot pool
    int rad_n;           // kFonSqrtGroup: radicand length (>=1); 0 for non-group kinds
};

struct Term {            // coeff * prod(fon[fon_off .. fon_off+fon_n])
    double coeff;
    int    fon_off;      // window into the FonFactor pool
    int    fon_n;
};

// Block / vector output: RDM (cells over (p,q)) AND weights (cells over (config, L)).
struct Cell   { int p, q; int term_off, term_n; };   // RDM: out[p*N+q]; weight: p=L, q=-1
struct BlockRow {
    int key_i, key_j;            // RDM: (K_i,K_j);  weight: key_i=K, key_j=-1
    int cell_off, cell_n;        // window into the Cell pool
    const FonFactor* fon_pool;
    const FonSlot*   slot_pool;
    const Cell*      cells;
    const Term*      terms;
};

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 5-channel decomposition
// (energy, Fock, Lagrangian, ERI, overlap-FON). fon_off/fon_n window into
// CatalogData fon_pool; FonFactor.slot indexes CatalogData fon_slot_pool.
namespace coupling {

// coeff * prod(fons) * E_L[L]
struct ETerm   { int L; double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * F^spin_L[p, q]   (spin: 0 = alpha, 1 = beta)
struct FockTerm{ int L; int spin; int p; int q;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * W[w]   (SA-ensemble lagrangian read; w indexes
// reel.lagrangians / lagrangian_pair(w)).
struct LagrTerm{ int w; double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI.
struct EriTerm { int p; int q; int r; int s;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons)   (pure-FON overlap term)
struct STerm   { double coeff; int fon_off; int fon_n; };

// e_terms / s_terms are inline per-pair typed Term* arrays; fock_idx / lagr_idx /
// eri_idx are int* windows of indices into the per-family DISTINCT-row pools
// (CatalogData.fock_row_pool / lagr_row_pool / eri_row_pool).
struct PairCoupling {
    int K_i, K_j;            // config pair, energy-catalog K-order, K_i < K_j
    int has_scaling;         // element carries an empirical damping header
    const ETerm*    e_terms;  int n_e;
    const int*      fock_idx; int n_fock;
    const int*      lagr_idx; int n_lagr;
    const int*      eri_idx;  int n_eri;
    const STerm*    s_terms;  int n_s;
    PairDeps        deps;     // SI active-set footprint: fock/geminal/delta reads
};

}  // namespace coupling

struct CatalogData {
    int n_microstates;
    int n_configs;
    int n_geminals;              ///< slot g names a (scheme, pair), generation-independent
    int n_generations;           ///< number of FON generations = active pairs M/2
    int n_lagrangian_pairs;
    int n_active_orbitals;
    int n_electrons;             ///< active electrons; N==M variants have n_electrons == n_active_orbitals
    int scheme;                  ///< variant scheme selector (0 = default; multi-scheme variants use higher values)
    int n_orbitals_per_geminal;

    const Microstate*       microstates;
    const GeminalTemplate*  geminal_templates;   ///< length n_geminals; shared across generations
    const LagrangianPair*   lagrangian_pairs;
    const DiagDeps*         diag_deps;

    int                     n_delta_specs;            ///< 0 if the variant has no off-diagonal delta integrals
    const DeltaSpec*        delta_specs;              ///< length n_delta_specs

    /// Sorted (K_i <= K_j) pairs taking the Eq. B50 empirical off-diagonal damping
    /// under fractional HF exchange (Filatov, Martinez, Kim, J. Chem. Phys. 147,
    /// 064104 (2017)).
    int                     n_b50_pairs;
    const std::pair<int,int>* b50_pairs;

    /// SI config display names, length = n_configs.
    const char* const* si_config_names;

    /// SI config wavefunction def strings, parallel to si_config_names
    /// (length = n_configs); nullptr when the variant supplies none.
    const char* const* si_config_defs;

    /// Off-diagonal (K_i < K_j) coupling entries for the SI-Hamiltonian VALUE.
    int                            n_pairs;
    const coupling::PairCoupling*  pairs;       // length n_pairs
    /// Global product-interned FON-factor pool; coupling terms index it via
    /// (fon_off, fon_n). Variants with no off-diagonal coupling: {0, nullptr}.
    int                            n_fon_pool;
    const FonFactor*               fon_pool;     // length n_fon_pool

    /// Global per-family DISTINCT-row pools for the interned coupling channels;
    /// PairCoupling.fock_idx / eri_idx / lagr_idx index these. {0, nullptr} when
    /// the variant has no terms of that family.
    int                            n_fock_pool;
    const coupling::FockTerm*      fock_row_pool;   // length n_fock_pool
    int                            n_eri_pool;
    const coupling::EriTerm*       eri_row_pool;    // length n_eri_pool
    int                            n_lagr_pool;
    const coupling::LagrTerm*      lagr_row_pool;   // length n_lagr_pool

    /// Config weights and diabatic 1-RDM blocks; each BlockRow carries its own
    /// fon_pool/slot_pool/cells/terms inline (not the CatalogData-level shared pools).
    const BlockRow*                weight_elems;   // length n_weight_elems
    int                            n_weight_elems;
    const BlockRow*                rdm_elems;      // length n_rdm_elems
    int                            n_rdm_elems;

    /// FonSlot pool indexed by FonFactor.slot in coupling terms. {nullptr, 0} when no coupling.
    const FonSlot*                 fon_slot_pool;  // length n_fon_slot_pool
    int                            n_fon_slot_pool;
};

struct Catalog {
    Variant            variant;
    const CatalogData* data;
};

Catalog make_catalog(int N, int M, int spin);

/// Display letter for a FON generation index: 0->'n', 1->'m', 2->'u', 3->'v',
/// 4->'w'. Throws if gen is outside [0, kMaxGen).
char generation_letter(int gen);

/// Wavefunction array-variable base name for a FON generation: gen 0 -> "REKS FON",
/// gen >= 1 -> "REKS <LETTER>_FON" (M_FON, U_FON, V_FON, W_FON).
std::string fon_array_name(int gen);

/// True iff make_catalog(N, M, spin) is a registered variant.
bool variant_supported(int N, int M, int spin);

/// Registered variants formatted as "[N,M,S], ...".
std::string supported_variants_str();

/// Default SI si_cassettes: single si_cassette containing all K indices in [0, n_configs).
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// si_config_names display name -> global config index K (case-insensitive),
/// or -1 if the name is not in the catalog.
int find_config_index(const Catalog& s, const std::string& name);

/// si_config_names joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// find_config_index, throwing PsiException with the valid-name list on miss.
int config_index_by_name(const Catalog& s, const std::string& name);

/// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
/// vector when n <= 0.
std::vector<double> uniform_weights(int n);

/// True iff the variant provides a diabatic RDM.
bool has_diabatic_rdm(Variant v);

/// Active-orbital ERI pairs of the cassette's K2c_ERI deltas, canonical (k<=l)
/// and sorted lexicographically. Empty when the cassette references no K2c_ERI specs.
std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&   cassette);

/// Owning-vector copy of sd.lagrangian_pairs (length sd.n_lagrangian_pairs).
std::vector<LagrangianPair> lagrangian_pairs_view(const CatalogData& sd);

}  // namespace studio
}  // namespace reks
}  // namespace psi
