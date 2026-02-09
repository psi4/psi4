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

/**
 * @file reks_active_space.cc
 * @brief Implementation of REKS active space classes
 *
 * Contains:
 * - REKSActiveSpace factory methods
 * - REKSActiveSpace base class helpers (SA/SI split)
 *
 * Active space implementations are in separate files:
 * - reks22_scf.cc: REKS22Space (2 electrons in 2 orbitals)
 * - reks44_scf.cc: REKS44Space (4 electrons in 4 orbitals)
 */

#include "reks_active_space.h"
#include "psi4/libmints/matrix.h"
#include <stdexcept>
#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

// ============================================================================
// Factory Methods
// ============================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_2_2(double w_pps, double w_oss) {
    return std::make_unique<REKS22Space>(w_pps, w_oss);
}

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_4_4(double w_pps) {
    return std::make_unique<REKS44Space>(w_pps);
}

// ============================================================================
// REKSActiveSpace Base Class: SA/SI Split
// ============================================================================

std::vector<int> REKSActiveSpace::sa_base_patterns() const {
    // Collect unique base density patterns used by SA microstates (L=0..n_sa-1).
    // Uses std::set for automatic sorting and deduplication.
    std::set<int> patterns;
    int n_sa = n_sa_microstates();
    for (int L = 0; L < n_sa; ++L) {
        patterns.insert(get_alpha_base_idx(L));
        patterns.insert(get_beta_base_idx(L));
    }
    return {patterns.begin(), patterns.end()};
}

int REKSActiveSpace::sa_pattern_to_jk(int pattern) const {
    if (!sa_jk_map_initialized_) {
        sa_jk_map_.assign(n_base_densities(), -1);
        auto pats = sa_base_patterns();
        for (int i = 0; i < static_cast<int>(pats.size()); ++i) {
            sa_jk_map_[pats[i]] = i;
        }
        sa_jk_map_initialized_ = true;
    }
    if (pattern < 0 || pattern >= static_cast<int>(sa_jk_map_.size())) return -1;
    return sa_jk_map_[pattern];
}


}  // namespace reks
}  // namespace psi
