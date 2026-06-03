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

// The two pool roles, fixed at make_cassette time (never a runtime branch
// downstream). SA = the SCF ensemble (diagonal H[K,K] only); SI = a PostSCF
// state-interaction pool (also the off-diagonal H[K_i,K_j] entries). The role
// is given explicitly, never inferred from "are the weights empty?".
enum class CassetteRole { SA, SI };

struct Cassette {
    Variant                    variant;
    std::vector<int>           K_indices;
    std::vector<double>        K_weights;     // SCF ensemble weights; empty for an SI pool

    // Derived deps unions (built once by make_cassette)
    std::vector<int>           microstates_active;
    // Active geminal slots per FON generation: geminals_active[gen] are the
    // slots this pool varies in generation gen (gen=0 n, 1 m, 2 u, ...). Only
    // [0, n_generations()) are populated.
    std::array<std::vector<int>, kMaxGen>  geminals_active;
    std::vector<DeltaKey>      deltas_active;

    // Convenience views
    std::vector<std::int8_t>   active_L;               // global-L -> is-active in this pool; size n_total_microstates
    std::vector<double>        w_configs;             // size n_configs

    // Runtime SA-only extra determinants: occupation records and constant
    // weights for global L in [n_catalog_microstates, n_total_microstates).
    // Empty for an SI pool (SI never sees extra) and for the default SA pool.
    std::vector<Microstate>    extra_microstates;
    std::vector<double>        extra_weights;

    // ----- Capability forwarders ----------------------------------------------
    // The cassette is the SOLE holder of the Catalog and the SOLE authority on
    // every size, membership, and index range. Consumers (Crew) talk only to the
    // cassette; they never name Catalog. These are plain forwarders to the
    // catalog's stateless value formulas and dimensions -- NO runtime membership
    // asserts (membership safety is the structural null contract).

    // Stateless value formulas (the catalog's "how").
    void compute_C_L(int K, const FONSnapshot& fons,
                     std::vector<double>& C_L) const;
    // dC_L/dx_g and d2C_L/dx_g^2 within generation gen (x = that generation's
    // FON). The named per-generation leaf dispatchers are reached through the
    // catalog's per-gen function array.
    void compute_weight_derivs(int gen, int K, int g, const FONSnapshot& fons,
                               std::vector<double>& dC,
                               std::vector<double>& d2C) const;
    void compute_mixed_weight_derivs(int gen, int K, int g_i, int g_j,
                                     const FONSnapshot& fons,
                                     std::vector<double>& d2C_mixed) const;

    // SI per-pair formulas (PostSCF). Valid for any (K_i, K_j); the si crew
    // iterates an SI cassette's K_indices to assemble the n x n H / overlap.
    double compute_H_offdiag(int K_i, int K_j, const FONSnapshot& fons,
                             const std::vector<double>& E_L,
                             const std::vector<double>& deltas,
                             const std::vector<double>& lagrangians) const;
    double compute_S_overlap(int K_i, int K_j, const FONSnapshot& fons) const;
    void   compute_RDM_block(int K_i, int K_j, const FONSnapshot& fons,
                             double* block_out, int N_active) const;
    bool   has_b50_pair(int K_i, int K_j) const;

    // Catalog structure the pool was built from (read through the cassette,
    // never from Catalog): per-config microstate support and microstate records.
    const std::vector<int>& config_microstate_writes(int K) const;
    const DiagDeps&         diag_deps(int K) const;
    // Sole occupation dispatcher over the global-L space: catalog records for
    // L < n_catalog_microstates, runtime extra determinants beyond. Every
    // consumer that iterates microstates()/microstates_active reads occupation
    // through this.
    const Microstate&       microstate(int L) const;
    const LagrangianPair&   lagrangian_pair(int p) const;
    std::vector<LagrangianPair> lagrangian_pairs_view() const;
    // Geminal templates: one table shared across all FON generations (geometry
    // is generation-independent). Length n_geminals().
    const GeminalTemplate*  geminal_templates() const;

    // Catalog dimensions. n_catalog_microstates sizes global-L bookkeeping
    // buffers (KB, full-size by design); it is NOT a work-
    // loop bound (those iterate microstates()).
    int n_catalog_microstates() const;
    int n_active_orbitals()     const;
    int n_geminals()            const;   // geminal slots per generation
    int n_generations()         const;   // FON generations = pairs M/2 (reks22:1, reks44:2, reks66:3)
    int n_lagrangian_pairs()    const;
    int n_configs()             const;
    int n_electrons()           const;
    int scheme()                const;
    int n_orbitals_per_geminal() const;

    // Active geminal slots in generation gen (the slots this pool varies in
    // that generation). Empty for gen >= n_generations().
    const std::vector<int>& geminals_active_gen(int gen) const {
        return geminals_active[gen];
    }
    // Total active FON degrees of freedom = sum over generations of the active
    // slot count. This is the FON contribution to the joint optimizer vector.
    int n_active_geminals() const {
        int total = 0;
        for (int gen = 0; gen < n_generations(); ++gen)
            total += static_cast<int>(geminals_active[gen].size());
        return total;
    }

    // Off-diagonal delta-integral specs (PostSCF si crew); n_delta_specs() == 0
    // for variants with no off-diagonal delta integrals.
    int               n_delta_specs()      const;
    const DeltaSpec&  delta_spec(int i)    const;

    // SI config display name for config K; nullptr if the variant has no names
    // or K is out of range.
    const char*       si_config_name(int K) const;

    // SI config wavefunction def string for config K; nullptr if the variant
    // has no def strings (not regenerated) or K is out of range.
    const char*       si_config_def(int K) const;

    // Config index for a display name (case-insensitive); throws if absent.
    int               config_index_by_name(const std::string& name) const;

    // The recorded pool: the active microstate work list (global L) and O(1)
    // membership. Iterate microstates(), never [0, n_catalog_microstates).
    const std::vector<int>& microstates()  const { return microstates_active; }
    int                     n_microstates_active() const {
        return static_cast<int>(microstates_active.size());
    }
    bool active(int L) const { return active_L[L] != 0; }

    // Runtime extra-determinant counts. n_total_microstates is the calculation's
    // global-L extent (catalog + extra) -- the size the Reel allocates per-L
    // storage to. n_catalog_microstates stays the immutable catalog dimension.
    int n_extra_microstates() const {
        return static_cast<int>(extra_microstates.size());
    }
    int n_total_microstates() const {
        return n_catalog_microstates() + n_extra_microstates();
    }

   private:
    Catalog catalog_{};  // set by make_cassette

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
/// unions. Indices are GLOBAL catalog L; there is no
/// remap. This is the allocation ceiling and the membership authority the Reel
/// uses to allocate active-only (matrices for active L, base densities for
/// referenced bitmasks); the rest stay null.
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
    // SCF live base-density patterns (over sa_active only) and the SI-only gap
    // (referenced_bitmask \ sa_referenced_bitmask). SCF iterations fill the SA
    // patterns each form_D; the gap is filled once at the PostSCF boundary.
    std::vector<int>  sa_referenced_bitmask;
    std::vector<int>  si_only_bitmask;
    // Union over the SI cassettes of the FON-independent inputs their SI
    // Hamiltonians dereference: active-orbital ERI pairs (canonical k<=l,
    // sorted-unique, the compute_active_mo_eri invariant) and delta-spec keys.
    // The PostSCF si crew builds the ERI/delta pool once over these unions.
    std::vector<std::pair<int,int>>  eri_pairs;
    std::vector<int>                 delta_keys;
};

/// Build the CallSheet from the SA cassette and the SI cassettes. Pure
/// function: walks each cassette's microstates_active and decodes occupation
/// bitmasks through sa_cassette.microstate(L) (dispatches extra determinants).
/// No allocation, no side effects.
CallSheet build_call_sheet(const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes);

}  // namespace studio
}  // namespace reks
}  // namespace psi
