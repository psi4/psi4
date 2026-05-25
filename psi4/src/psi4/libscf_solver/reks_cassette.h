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
namespace arch {

struct Cassette {
    Variant                    variant;
    std::vector<int>           K_indices;
    std::vector<double>        K_weights;     // empty => not SA-mode

    // Derived deps unions (built once by make_cassette)
    std::vector<int>           microstates_to_build_F_MO;
    std::vector<int>           n_geminals_active;
    std::vector<int>           m_geminals_active;
    std::vector<DeltaKey>      deltas_to_compute;
    std::vector<LagrangianKey> lagrangians_to_accumulate;

    // Convenience views
    std::vector<std::int8_t>   is_active_microstate;  // size n_microstates
    std::vector<double>        w_configs;             // size n_configs

    bool operator==(const Cassette& o) const {
        return variant   == o.variant
            && K_indices == o.K_indices
            && K_weights == o.K_weights;
    }

    // ----- Capability forwarders ----------------------------------------------
    // The cassette is the SOLE holder of the StudioRef and the SOLE authority on
    // every size, membership, and index range. Consumers (Crew) talk only to the
    // cassette; they never name StudioRef. These are plain forwarders to the
    // catalog's stateless value formulas and dimensions -- NO runtime membership
    // asserts (membership safety is the structural null contract).

    // Stateless value formulas (the catalog's "how").
    void compute_C_L(int K, const FONSnapshot& fons,
                     std::vector<double>& C_L) const;
    void compute_n_weight_derivs(int K, int g, const FONSnapshot& fons,
                                 std::vector<double>& dC,
                                 std::vector<double>& d2C) const;
    void compute_n_mixed_weight_derivs(int K, int g_i, int g_j,
                                       const FONSnapshot& fons,
                                       std::vector<double>& d2C_mixed) const;
    void compute_m_weight_derivs(int K, int g, const FONSnapshot& fons,
                                 std::vector<double>& dC,
                                 std::vector<double>& d2C) const;
    void compute_m_mixed_weight_derivs(int K, int g_i, int g_j,
                                       const FONSnapshot& fons,
                                       std::vector<double>& d2C_mixed) const;

    // SI per-pair formulas (PostSCF). Valid for any (K_i, K_j); the editor
    // iterates an SI cassette's K_indices to assemble the n x n H / overlap.
    double compute_H_offdiag(int K_i, int K_j, const FONSnapshot& fons,
                             const std::vector<double>& E_micro,
                             const std::vector<double>& deltas,
                             const std::vector<double>& lagrangians) const;
    double compute_S_overlap(int K_i, int K_j, const FONSnapshot& fons) const;
    void   compute_SI_RDM_block(int K_i, int K_j, const FONSnapshot& fons,
                                double* block_out, int N_active) const;
    bool   has_b50_pair(int K_i, int K_j) const;

    // Catalog structure the pool was built from (read through the cassette,
    // never from Studio): per-config microstate support and microstate records.
    const std::vector<int>& config_microstate_writes(int K) const;
    const DiagDeps&         diag_deps(int K) const;
    const Microstate&       microstate(int L) const;
    const LagrangianPair&   lagrangian_pair(int p) const;
    const GeminalTemplate*  n_geminal_templates() const;
    const GeminalTemplate*  m_geminal_templates() const;

    // Catalog dimensions. n_catalog_microstates sizes global-L bookkeeping
    // buffers (KB, full-size by design); it is NOT a work-
    // loop bound (those iterate microstates()).
    int n_catalog_microstates() const;
    int n_active_orbitals()     const;
    int n_n_geminals()          const;
    int n_lagrangian_pairs()    const;

    // Off-diagonal delta-integral specs (PostSCF editor); n_delta_specs() == 0
    // for variants with no off-diagonal delta integrals.
    int               n_delta_specs()      const;
    const DeltaSpec&  delta_spec(int i)    const;

    // SI config display name for config K; nullptr if the variant has no names
    // or K is out of range.
    const char*       si_config_name(int K) const;

    // The recorded pool: the active microstate work list (global L) and O(1)
    // membership. Iterate microstates(), never [0, n_catalog_microstates).
    const std::vector<int>& microstates()  const { return microstates_to_build_F_MO; }
    int                     n_run_microstates() const {
        return static_cast<int>(microstates_to_build_F_MO.size());
    }
    bool active(int L) const { return is_active_microstate[L] != 0; }

    // Studio handle for make_cassette_from_microstates (post-SCF SI Fock fill).
    const StudioRef& studio() const { return studio_; }

   private:
    StudioRef studio_{};  // set by make_cassette / make_cassette_from_microstates

    friend Cassette make_cassette(StudioRef, std::vector<int>, std::vector<double>);
    friend Cassette make_cassette_from_microstates(StudioRef, std::vector<int>);
};

Cassette make_cassette(StudioRef           studio,
                       std::vector<int>    K_indices,
                       std::vector<double> K_weights = {});

/// Run-wide active set, computed once at init from the cassettes' dependency
/// unions. Indices are GLOBAL catalog L; there is no
/// remap. This is the allocation ceiling and the membership authority the Reel
/// uses to allocate active-only (matrices for active L, base densities for
/// referenced bitmasks); the rest stay null.
///
///   sa_active     = program.run_microstates                       (SCF live set)
///   si_sa_active  = sort_unique(sa_active U_e edit_lists[e].run_microstates)
///   active_L[L]   = (L in si_sa_active); size = studio.data->n_microstates
///   referenced_bitmask = sort_unique{ alpha_bitmask(L), beta_bitmask(L)
///                                     : L in si_sa_active }       (<= 2^M)
///
/// si_sa_active never grows after init; its SI-only matrices are filled at the
/// SCF->PostSCF boundary (staged allocation), but the SET is fixed here.
struct RunPlan {
    std::vector<int>  sa_active;
    std::vector<int>  si_sa_active;
    std::vector<char> active_L;
    std::vector<int>  referenced_bitmask;
};

/// Build the RunPlan from the SA cassette (program) and the SI cassettes
/// (edit_lists). Pure function: walks each cassette's run_microstates
/// (microstates_to_build_F_MO) and decodes occupation bitmasks from
/// studio.data->microstates. No allocation, no behavior side effects.
RunPlan build_run_plan(StudioRef                    studio,
                       const Cassette&              program,
                       const std::vector<Cassette>& edit_lists);

/// Synthesise a Cassette whose only populated dep is
/// microstates_to_build_F_MO = L_set (sorted ascending, unique). K_indices /
/// K_weights / geminal / delta / lagrangian deps are empty. Intended for
/// post-SCF batch fill: director::build_microstate_xc and
/// director::build_sa_focks_MO only read microstates_to_build_F_MO from the
/// cassette, so this is the minimal payload they need.
Cassette make_cassette_from_microstates(StudioRef          studio,
                                        std::vector<int>   L_set);

}  // namespace arch
}  // namespace reks
}  // namespace psi
