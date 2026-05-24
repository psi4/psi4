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
};

Cassette make_cassette(StudioRef           studio,
                       std::vector<int>    K_indices,
                       std::vector<double> K_weights = {});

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
