/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#ifndef REKS_INPUT_H
#define REKS_INPUT_H

#include "reks_arch.h"

#include <string>
#include <utility>
#include <vector>

namespace psi {

class Options;

namespace reks {

/// REKS pool options resolved against the (N, M) catalog: run sectors, SA pool, SI cassettes.
struct InputPlan {
    std::vector<int> run_to_blob;          ///< run sector s -> blob sector; sectors ascend in 2S
    std::vector<int> blob_to_run_sector;   ///< blob sector b -> run sector, -1 outside the run
    std::vector<int> declared_2S;          ///< run sector s -> 2S of its manifold
    std::vector<int> sa_Ks;                ///< SA pool, global K, blocks by ascending manifold
    std::vector<double> sa_weights;        ///< weight of each sa_Ks entry
    std::vector<int> sa_sector_counts;     ///< run sector s -> its number of SA configs
    std::vector<studio::Microstate> extra_microstates;  ///< SA extra determinants [alpha(M) | beta(M)]
    std::vector<double> extra_weights;     ///< weight of each extra determinant
    std::vector<std::vector<int>> si_lists;  ///< SI cassette i -> global K
    std::vector<int> si_sectors;           ///< SI cassette i -> run sector
    std::vector<int> si_report;            ///< SI cassette i -> reported-state cap; empty when unset
};

/// Print detail in a framed banner (with the REKS input templates if show_usage) and throw PsiException.
[[noreturn]] void input_error(const std::string& detail, bool show_usage = true);

/// Active space [N, M] of option REKS: REKS(N,N), N even >= 2, multiplicity 1, C1, catalog installed.
std::pair<int, int> parse_active_space(Options& options, int multiplicity, int nirrep);

/// SA_REKS_* / SI_REKS_* options (or their REKS_SA_* / REKS_SI_* aliases) resolved against cat, the (N, M)
/// catalog; an invalid input ends in input_error.
InputPlan resolve_input(Options& options, const studio::Catalog& cat, int N, int M);

}  // namespace reks
}  // namespace psi

#endif  // REKS_INPUT_H
