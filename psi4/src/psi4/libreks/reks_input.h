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
#include <vector>

namespace psi {
namespace reks {

/// Print detail in a framed banner (with the REKS input templates if show_usage) and throw PsiException.
[[noreturn]] void input_error(const std::string& detail, bool show_usage = true);

namespace studio {

/// Default SI si_cassettes: single si_cassette holding the bound sector's config block,
/// [config_start, config_start + config_count) in GLOBAL config indices.
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// si_config_names display name -> global config index K (case-insensitive),
/// or -1 if the name is not in the catalog.
int find_config_index(const Catalog& s, const std::string& name);

/// si_config_names joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// Config type of a display name: the name minus its trailing running index
/// (_?[0-9]+). "PPS1"->"PPS", "DOSS_SPS_0"->"DOSS_SPS".
std::string config_type_of(const std::string& name);

/// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..."
/// in first-occurrence catalog order.
std::string config_types_csv(const Catalog& s);

/// Bulk token (grammar: option SA_REKS_CONFIGS) -> the bound sector's global config indices in catalog
/// order; empty for an unknown type, throws on a malformed scheme token.
std::vector<int> expand_config_token(const Catalog& s, const std::string& token);

/// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
/// vector when n <= 0.
std::vector<double> uniform_weights(int n);

}  // namespace studio

}  // namespace reks
}  // namespace psi

#endif  // REKS_INPUT_H
