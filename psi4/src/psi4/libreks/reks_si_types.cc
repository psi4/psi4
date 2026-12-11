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

#include "reks_si_types.h"

namespace psi {
namespace reks {

ActiveEriTiles::ActiveEriTiles(int N, const std::vector<std::pair<int,int>>& canonical_keys)
    : N_(N) {
    tiles_.assign(canonical_keys.size() * static_cast<size_t>(N_) * N_, 0.0);

    tile_of_.assign(static_cast<size_t>(N_) * N_, -1);
    for (size_t p = 0; p < canonical_keys.size(); ++p) {
        const auto& kv = canonical_keys[p];
        tile_of_[static_cast<size_t>(kv.first) * N_ + kv.second] = static_cast<int>(p);
        tile_of_[static_cast<size_t>(kv.second) * N_ + kv.first] = static_cast<int>(p);
    }
}

}  // namespace reks
}  // namespace psi
