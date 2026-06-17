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

#ifndef REKS_SYMMETRY_H
#define REKS_SYMMETRY_H

/// @file reks_symmetry.h
/// @brief Spatial point-group projector for REKS orbitals: projects the MOs onto the
/// molecule's real Abelian irreps, removing the symmetry-breaking mode (e.g. pi_x<->pi_y
/// in linear molecules).

#include <memory>
#include <string>
#include <vector>

#include "psi4/libmints/typedefs.h"

namespace psi {
class BasisSet;
class Options;

namespace reks {

/// Projects orbital coefficient columns onto the molecule's real point-group irreps.
/// The real point group is recovered from the geometry (the live REKS calculation is
/// forced to C1); the AO->SO map is built on the live basis via a transient point-group
/// swap, so the SO rows align with the calculation's S metric and Ca_ rows.
class OrbitalSymmetrizer {
   public:
    /// Build the projector. The live `basis`/`S` define the AO(SO) metric; the molecule
    /// must already sit in the canonical symmetry frame (omit no_reorient or place the
    /// molecule canonically) -- a non-canonical frame throws. A C1 geometry yields an
    /// inactive (no-op) symmetrizer.
    OrbitalSymmetrizer(const std::shared_ptr<BasisSet>& basis, const SharedMatrix& S,
                       Options& options, int debug);

    /// True when the geometry has spatial symmetry beyond C1.
    bool active() const { return active_; }
    /// Schoenflies symbol of the detected real point group.
    const std::string& point_group() const { return pg_symbol_; }
    /// SO count per irrep.
    const std::vector<int>& irrep_dims() const { return nso_h_; }
    /// Mulliken labels per irrep.
    const std::vector<std::string>& irrep_labels() const { return irrep_labels_; }

    /// Project the columns of C onto spatial irreps, in place. Occupied-class boundaries
    /// (core [0,ncore), active [ncore,ncore+nactive), virtual [ncore+nactive,nmo)) are
    /// preserved: count-constrained per-MO irrep assignment, then per-(irrep x class)
    /// Loewdin orthonormalization in the S metric. No-op when inactive.
    void project(const SharedMatrix& C, int ncore, int nactive) const;

    /// S-metric residual ||project(C) - C||_S (Frobenius over columns). ~0 on a
    /// symmetric, S-orthonormal C (idempotency check).
    double idempotency_residual(const SharedMatrix& C, int ncore, int nactive) const;

   private:
    bool active_ = false;
    int nso_ = 0;
    int nirrep_ = 0;
    int debug_ = 0;
    std::string pg_symbol_ = "C1";
    SharedMatrix S_;                          ///< AO/SO overlap (nso x nso)
    std::vector<SharedMatrix> Q_;             ///< per irrep: SO coefficients (nso x nso_h)
    std::vector<SharedMatrix> Pi_;            ///< per irrep: S-projector Q Ginv Q^T S (nso x nso)
    std::vector<int> nso_h_;                  ///< SOs per irrep
    std::vector<std::string> irrep_labels_;   ///< Mulliken symbols

    /// occupied-class index of column j: 0 core, 1 active, 2 virtual.
    static int occ_class(int j, int ncore, int nactive);
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_SYMMETRY_H
