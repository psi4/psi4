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

#include "reks_arch.h"

#include <cstdint>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

/// The two pool roles, fixed at make_cassette time. SA = the SCF ensemble
/// (diagonal H[K,K] only); SI = a state-interaction pool (also the
/// off-diagonal H[K_i,K_j] entries).
enum class CassetteRole { SA, SI };

struct Cassette {
    Variant                    variant;
    std::vector<int>           K_indices;
    std::vector<double>        K_weights;     ///< SCF ensemble weights; empty for an SI pool

    /// Derived dependency unions over K_indices.
    std::vector<int>           microstates_active;
    /// Active geminal slots per FON generation: geminals_active[gen] are the
    /// slots this pool varies in generation gen (gen=0 n, 1 m, 2 u, ...). Only
    /// [0, n_generations()) are populated.
    std::array<std::vector<int>, kMaxGen>  geminals_active;
    std::vector<DeltaKey>      deltas_active;

    std::vector<std::int8_t>   active_L;               ///< global-L -> is-active in this pool; size n_total_microstates
    std::vector<double>        w_configs;             ///< size n_configs

    /// Runtime SA-only extra determinants: occupation records and constant
    /// weights for global L in [n_catalog_microstates, n_total_microstates).
    /// Empty for an SI pool (SI never sees extra) and for the default SA pool.
    std::vector<Microstate>    extra_microstates;
    std::vector<double>        extra_weights;

    void compute_C_L(int K, const FONSnapshot& fons,
                     std::vector<double>& C_L) const;
    /// dC_L/dx_g and d2C_L/dx_g^2 within generation gen (x = that generation's
    /// FON).
    void compute_weight_derivs(int gen, int K, int g, const FONSnapshot& fons,
                               std::vector<double>& dC,
                               std::vector<double>& d2C) const;
    void compute_mixed_weight_derivs(int gen, int K, int g_i, int g_j,
                                     const FONSnapshot& fons,
                                     std::vector<double>& d2C_mixed) const;

    /// SI per-pair formulas. Valid for any (K_i, K_j).
    double compute_S_overlap(int K_i, int K_j, const FONSnapshot& fons) const;
    void   compute_RDM_block(int K_i, int K_j, const FONSnapshot& fons,
                             double* block_out, int N_active) const;
    bool   has_b50_pair(int K_i, int K_j) const;

    /// Diagonal H[K,K] dependencies of config K: the microstate-write indices
    /// (global L) and, via diag_deps, also the per-generation geminal-read slots.
    const std::vector<int>& config_microstate_writes(int K) const;
    const DiagDeps&         diag_deps(int K) const;
    /// Sole occupation dispatcher over the global-L space: catalog records for
    /// L < n_catalog_microstates, runtime extra determinants beyond.
    const Microstate&       microstate(int L) const;
    const LagrangianPair&   lagrangian_pair(int p) const;
    std::vector<LagrangianPair> lagrangian_pairs_view() const;
    /// Geminal templates: one table shared across all FON generations (geometry
    /// is generation-independent). Length n_geminals().
    const GeminalTemplate*  geminal_templates() const;

    /// Catalog dimensions. n_catalog_microstates sizes global-L bookkeeping
    /// buffers; it is a sizing dimension, not a work-loop bound.
    int n_catalog_microstates() const;
    int n_active_orbitals()     const;
    int n_geminals()            const;   ///< total geminal slots in the catalog, generation-independent
    int n_generations()         const;   ///< FON generations = active pairs = M/2
    int n_lagrangian_pairs()    const;
    int n_configs()             const;
    int n_electrons()           const;
    int scheme()                const;
    int n_orbitals_per_geminal() const;

    /// Off-diagonal SI-Hamiltonian coupling tables: pair coupling records,
    /// FON-factor pool, and the FonSlot pool indexed by the factors.
    int n_pairs() const;
    const coupling::PairCoupling* pairs() const;
    const FonFactor*              fon_pool() const;
    const int*                    fon_idx() const { return catalog_.data->fon_idx; }
    const FonSlot* fon_slot_pool() const { return catalog_.data->fon_slot_pool; }
    const int*     fon_slot_idx()  const { return catalog_.data->fon_slot_idx; }

    /// Global per-family DISTINCT-row pools; PairCoupling.fock_idx/eri_idx/lagr_idx
    /// index these. nullptr when the variant has no terms of that family.
    /// FOCK and ERI are column-decomposed into idx/val sub-pools + a per-row pack
    /// (gather_fock / gather_eri reassemble the term).
    const coupling::FockIdxPart* fock_idxpart() const { return catalog_.data->fock_idxpart; }
    const coupling::FockValPart* fock_valpart() const { return catalog_.data->fock_valpart; }
    const int*                   fock_pack()    const { return catalog_.data->fock_pack; }
    const coupling::EriIdxPart*  eri_idxpart()  const { return catalog_.data->eri_idxpart; }
    const coupling::EriValPart*  eri_valpart()  const { return catalog_.data->eri_valpart; }
    const int*                   eri_pack()     const { return catalog_.data->eri_pack; }
    const coupling::LagrTerm* lagr_row_pool() const { return catalog_.data->lagr_row_pool; }
    /// E channel global value pool; PairCoupling.e_pack holds (L, val_id) pairs into it.
    const coupling::ETermVal*    e_val_pool()   const { return catalog_.data->e_val_pool; }
    /// S channel global DISTINCT-row pool; PairCoupling.s_idx indexes it.
    const coupling::STerm*       s_row_pool()   const { return catalog_.data->s_row_pool; }

    const std::vector<int>& geminals_active_gen(int gen) const {
        return geminals_active[gen];
    }
    /// Total active FON degrees of freedom = sum over generations of the active
    /// slot count.
    int n_active_geminals() const {
        int total = 0;
        for (int gen = 0; gen < n_generations(); ++gen)
            total += static_cast<int>(geminals_active[gen].size());
        return total;
    }

    /// Off-diagonal delta-integral specs; n_delta_specs() == 0 for variants with
    /// no off-diagonal delta integrals.
    int               n_delta_specs()      const;
    const DeltaSpec&  delta_spec(int i)    const;

    /// SI config display name for config K; nullptr if the variant has no names
    /// or K is out of range.
    const char*       si_config_name(int K) const;

    /// SI config wavefunction def string for config K; nullptr if the variant
    /// has no def strings or K is out of range.
    const char*       si_config_def(int K) const;

    /// Config index for a display name (case-insensitive); throws if absent.
    int               config_index_by_name(const std::string& name) const;

    /// The active-microstate work list (global L).
    const std::vector<int>& microstates()  const { return microstates_active; }
    int                     n_microstates_active() const {
        return static_cast<int>(microstates_active.size());
    }
    bool active(int L) const { return active_L[L] != 0; }

    /// Runtime extra-determinant counts. n_total_microstates is the calculation's
    /// global-L extent (catalog + extra). n_catalog_microstates stays the
    /// immutable catalog dimension.
    int n_extra_microstates() const {
        return static_cast<int>(extra_microstates.size());
    }
    int n_total_microstates() const {
        return n_catalog_microstates() + n_extra_microstates();
    }

   private:
    Catalog catalog_{};

    friend Cassette make_cassette(Catalog, std::vector<int>, std::vector<double>,
                                  CassetteRole, std::vector<Microstate>,
                                  std::vector<double>);
};

Cassette make_cassette(Catalog                 catalog,
                       std::vector<int>          K_indices,
                       std::vector<double>       K_weights,
                       CassetteRole              role,
                       std::vector<Microstate>   extra_microstates = {},
                       std::vector<double>       extra_weights     = {});

/// Run-wide active set, computed once at init from the cassettes' dependency
/// unions. Indices are GLOBAL catalog L; there is no remap. This is the
/// allocation ceiling: matrices are allocated for active L, base densities for
/// referenced bitmasks, and the rest stay null.
///
///   sa_active     = sa_cassette.microstates_active                       (SCF live set)
///   si_sa_active  = sort_unique(sa_active U_e si_cassettes[e].microstates_active)
///   referenced_bitmask = sort_unique{ alpha_bitmask(L), beta_bitmask(L)
///                                     : L in si_sa_active }       (<= 2^M)
///
/// si_sa_active never grows after init; its SI-only matrices are filled at the
/// SCF->PostSCF boundary (staged allocation), but the SET is fixed here.
struct CallSheet {
    std::vector<int>  sa_active;
    std::vector<int>  si_sa_active;
    std::vector<int>  referenced_bitmask;
    /// SCF live base-density patterns (over sa_active only) and the SI-only gap
    /// (referenced_bitmask \ sa_referenced_bitmask). SCF iterations fill the SA
    /// patterns each form_D; the gap is filled once at the PostSCF boundary.
    std::vector<int>  sa_referenced_bitmask;
    std::vector<int>  si_only_bitmask;
    /// Union over the SI cassettes of the FON-independent inputs their SI
    /// Hamiltonians dereference: active-orbital ERI pairs (canonical k<=l,
    /// sorted-unique).
    std::vector<std::pair<int,int>>  eri_pairs;
};

/// Build the CallSheet from the SA cassette and the SI cassettes. Pure
/// function: no allocation, no side effects.
CallSheet build_call_sheet(const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes);

}  // namespace studio
}  // namespace reks
}  // namespace psi
