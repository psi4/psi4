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

// TERM_POOL column-store: Term splits into coeff (TermCoeff) and window (TermWin),
// each a distinct-value sub-pool; the row is a (coeff_id, win_id) pack entry.
struct TermCoeff { double coeff; };
struct TermWin   { int fon_off, fon_n; };

// Block / vector output: RDM (cells over (p,q)) AND weights (cells over (config, L)).
struct Cell   { int p, q; int term_off, term_n; };   // RDM: out[p*N+q]; weight: p=L, q=-1

// CELL_POOL column-store: a distinct Cell splits into its leading (p, q) index part and
// the (term_off, term_n) window, each interned into its own distinct-value sub-pool;
// the row is a (pq_id, win_id) pack entry.
struct CellPq  { int p, q; };
struct CellWin { int term_off, term_n; };

struct BlockRow {
    int key_i, key_j;            // RDM: (K_i,K_j);  weight: key_i=K, key_j=-1
    int cell_off, cell_n;        // window into the Cell pool
    const FonFactor* fon_pool;   // shared FON_VALUE_POOL; fon_idx selects the row
    const int*       fon_idx;    // FON_VALUE_POOL row selector (offset-preserving)
    const FonSlot*   slot_pool;  // shared FON_SLOT_VALUE_POOL; fon_slot_idx selects the row
    const int*       fon_slot_idx;  // FON_SLOT_VALUE_POOL row selector (offset-preserving)
    const CellPq*    cell_pq;     // CELL_POOL column-store: (p, q) sub-pool
    const CellWin*   cell_win;    //                        (term_off, term_n) sub-pool
    const int*       cell_pack;   //                        (pq_id, win_id) per cell
    const TermCoeff* term_coeff;  // TERM_POOL column-store: coeff sub-pool
    const TermWin*   term_win;    //                        (fon_off, fon_n) sub-pool
    const int*       term_pack;   //                        (coeff_id, win_id) per term
};

// Reassemble Cell c from the BlockRow's CELL_POOL sub-pools: (p, q) from
// cell_pq, the (term_off, term_n) window from cell_win, selected by the
// (pq_id, win_id) pack entry.
inline Cell load_cell(const BlockRow& w, int c) {
    const CellPq&  pq = w.cell_pq[w.cell_pack[2 * c]];
    const CellWin& wn = w.cell_win[w.cell_pack[2 * c + 1]];
    return Cell{pq.p, pq.q, wn.term_off, wn.term_n};
}

// Reassemble Term t from the BlockRow's TERM_POOL sub-pools: coeff from term_coeff,
// the (fon_off, fon_n) window from term_win, selected by the (coeff_id, win_id) pack entry.
inline Term load_term(const BlockRow& w, int t) {
    const TermCoeff& cf = w.term_coeff[w.term_pack[2 * t]];
    const TermWin&   wn = w.term_win[w.term_pack[2 * t + 1]];
    return Term{cf.coeff, wn.fon_off, wn.fon_n};
}

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 5-channel decomposition
// (energy, Fock, Lagrangian, ERI, overlap-FON).
namespace coupling {

// Value part of an E row; L stays inline in E_PACK_INTS (one (L, val_id) pack
// entry per row, into ETERM_VAL_POOL).
struct ETermVal{ double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * (F^alpha_L - F^beta_L)[p, q]
struct FockTerm{ int L; int p; int q;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * W[w];  w = lagrangian_pairs index.
struct LagrTerm{ int w; double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI.
struct EriTerm { int p; int q; int r; int s;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons)   (pure-FON overlap term)
struct STerm   { double coeff; int fon_off; int fon_n; };

// FockTerm split: (L,p,q) -> FockIdxPart, (coeff,fon_off,fon_n) -> FockValPart; each distinct-value interned; row = (idxpart_id, valpart_id).
struct FockIdxPart { int L; int p; int q; };
struct FockValPart { double coeff; int fon_off; int fon_n; };

inline FockTerm gather_fock(const FockIdxPart* idxpart, const FockValPart* valpart,
                            const int* pack, int t) {
    const FockIdxPart& ip = idxpart[pack[2 * t]];
    const FockValPart& vp = valpart[pack[2 * t + 1]];
    return FockTerm{ip.L, ip.p, ip.q, vp.coeff, vp.fon_off, vp.fon_n};
}

// ERI row column-store: a distinct EriTerm row splits into an index part
// (p, q, r, s) and a value part (coeff, fon_off, fon_n), each interned into its
// own distinct-value sub-pool; the row is a (idxpart_id, valpart_id) pack entry.
struct EriIdxPart { int p; int q; int r; int s; };
struct EriValPart { double coeff; int fon_off; int fon_n; };

inline EriTerm gather_eri(const EriIdxPart* idxpart, const EriValPart* valpart,
                          const int* pack, int t) {
    const EriIdxPart& ip = idxpart[pack[2 * t]];
    const EriValPart& vp = valpart[pack[2 * t + 1]];
    return EriTerm{ip.p, ip.q, ip.r, ip.s, vp.coeff, vp.fon_off, vp.fon_n};
}

// e_pack / fock_idx / lagr_idx / eri_idx / s_idx are int* windows.  e_pack holds
// n_e (L, val_id) pairs into ETERM_VAL_POOL; fock_idx / eri_idx select a row t
// gathered from the FOCK / ERI sub-pools (idxpart/valpart via the pack); lagr_idx /
// s_idx index CatalogData.lagr_row_pool / s_row_pool.
struct PairCoupling {
    int K_i, K_j;            // config pair, energy-catalog K-order, K_i < K_j
    int has_scaling;         // element carries an empirical damping header
    const int*      e_pack;   int n_e;   // n_e (L, val_id) pairs into E_PACK_INTS
    const int*      fock_idx; int n_fock;
    const int*      lagr_idx; int n_lagr;
    const int*      eri_idx;  int n_eri;
    const int*      s_idx;    int n_s;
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
    /// Global distinct-row FonFactor VALUE pool (FON_VALUE_POOL). Access:
    /// fon_pool[fon_idx[fon_off + k]]; fon_idx (FON_IDX) is the per-element row
    /// selector (offset-preserving). n_fon_pool = pool length (never iterated).
    int                            n_fon_pool;
    const FonFactor*               fon_pool;     // length n_fon_pool (FON_VALUE_POOL)
    int                            n_fon_idx;
    const int*                     fon_idx;      // length n_fon_idx (coupling row selector)

    /// Global per-family distinct-row pools for the interned coupling channels.
    /// {0, nullptr} when the variant has no terms of that family.
    /// FOCK and ERI are column-decomposed: *_idx selects row t; pack entry
    /// (*_pack[2t], *_pack[2t+1]) names the idx/val sub-pool rows. n_*_pack == 2 * n_*_rows.
    int                            n_fock_idxpart;
    const coupling::FockIdxPart*   fock_idxpart;    // length n_fock_idxpart
    int                            n_fock_valpart;
    const coupling::FockValPart*   fock_valpart;    // length n_fock_valpart
    int                            n_fock_pack;
    const int*                     fock_pack;       // length n_fock_pack (2 ints/row)
    int                            n_eri_idxpart;
    const coupling::EriIdxPart*    eri_idxpart;     // length n_eri_idxpart
    int                            n_eri_valpart;
    const coupling::EriValPart*    eri_valpart;     // length n_eri_valpart
    int                            n_eri_pack;
    const int*                     eri_pack;        // length n_eri_pack (2 ints/row)
    int                            n_lagr_pool;
    const coupling::LagrTerm*      lagr_row_pool;   // length n_lagr_pool

    /// E channel global value pool; val_id from (L, val_id) e_pack entries indexes this.
    /// {0, nullptr} when the variant has no E terms.
    int                            n_e_val_pool;
    const coupling::ETermVal*      e_val_pool;      // length n_e_val_pool

    /// S channel global distinct-row pool; plain whole-row intern, no column-store.
    /// {0, nullptr} when the variant has no S terms.
    int                            n_s_row_pool;
    const coupling::STerm*         s_row_pool;      // length n_s_row_pool

    /// Config weights and diabatic 1-RDM blocks; each BlockRow carries its own
    /// fon_pool/slot_pool/cells/terms inline (not the CatalogData-level shared pools).
    const BlockRow*                weight_elems;   // length n_weight_elems
    int                            n_weight_elems;
    const BlockRow*                rdm_elems;      // length n_rdm_elems
    int                            n_rdm_elems;

    /// Global distinct-row FonSlot VALUE pool (FON_SLOT_VALUE_POOL): distinct {gen,g,use_q}
    /// rows. Access: sp[fon_slot_idx[slot]] (LINEAR/FINTERP) or sp[fon_slot_idx[rad_off+j]]
    /// (SQRT radicand). n_fon_slot_pool = pool length (never iterated);
    /// n_fon_slot_idx = row-selector length (offset-preserving).
    const FonSlot*                 fon_slot_pool;  // length n_fon_slot_pool (FON_SLOT_VALUE_POOL)
    int                            n_fon_slot_pool;
    const int*                     fon_slot_idx;   // length n_fon_slot_idx (row selector)
    int                            n_fon_slot_idx;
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
