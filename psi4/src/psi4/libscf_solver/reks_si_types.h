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

#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

/// Max columns per block when printing wide SI matrices (lab_tech::print_si_matrix).
inline constexpr int kSIBlockColumns = 18;

/// SI Hamiltonian result. 2SI-2SA: 2x2 (PPS, OSS); 3SI-2SA: 3x3 (+ DES); etc.
struct SIResult {
    int n_states;                    ///< Matrix dimension (= number of SI configs)
    std::vector<double> energies;    ///< Eigenvalues (adiabatic state energies) [n_states]
    std::vector<double> coeffs;      ///< Eigenvectors, row-major [n_states * n_states]
    std::vector<double> hamiltonian; ///< H matrix, row-major [n_states * n_states]
    std::vector<double> overlap;     ///< S matrix, row-major [n_states * n_states]
    /// Mulliken weight w_i = c_i^T S c_i per state. |w| ~ 1 = physical;
    /// |w| < ~0.5 = null-space artifact whose energy reflects the
    /// regularization penalty mu/sigma, not physics.
    std::vector<double> mulliken_weights;

    /// True iff state `s` is a physical eigenpair (|c^T S c| above threshold).
    [[nodiscard]] bool is_physical(int s, double threshold = 0.5) const {
        return s >= 0 && s < static_cast<int>(mulliken_weights.size()) &&
               std::abs(mulliken_weights[s]) >= threshold;
    }
};

/// Per-state natural occupations + orbitals (active basis), row-major:
///   occupations[k*N + alpha]          descending occ
///   orbitals   [k*N*N + p*N + alpha]  column alpha = u_alpha
///   rdm        [k*N*N + p*N + q]      pre-diag rho^(k)
struct StateNaturalOrbitals {
    int n_states = 0;
    int n_active = 0;
    std::vector<double> occupations;
    std::vector<double> orbitals;
    std::vector<double> rdm;
};

/// Sparse-by-pair, dense-within-tile storage for active-space (ij|kl) tiles.
/// Each canonical pair (k <= l) owns one contiguous N*N row-major tile;
/// at(i,j,k,l) normalizes (k,l) -> (min,max) and binary-searches keys_.
/// Default-constructed instance is empty (n_pairs()==0).
class ActiveEriTiles {
    int N_ = 0;
    /// Canonical (k<=l) keys, lexicographically sorted; parallel to tiles_.
    std::vector<std::pair<int,int>> keys_;
    /// tiles_[p][i*N + j] == (ij|kl) for keys_[p]; size N*N row-major.
    std::vector<std::vector<double>> tiles_;

   public:
    ActiveEriTiles() = default;
    ActiveEriTiles(int N, std::vector<std::pair<int,int>> canonical_keys);

    bool empty() const { return tiles_.empty(); }
    int n_active() const { return N_; }
    int n_pairs() const { return static_cast<int>(keys_.size()); }
    const std::vector<std::pair<int,int>>& keys() const { return keys_; }

    /// Read (ij|kl). Accepts either canonical or non-canonical (k,l); internally
    /// normalizes to (min,max). Throws std::out_of_range if pair not registered.
    [[nodiscard]] double at(int i, int j, int k, int l) const;

    /// Whether canonical or non-canonical (k,l) is registered.
    [[nodiscard]] bool has_pair(int k, int l) const;

    /// Mutable tile pointer of size N*N row-major (tiles_[p][0]).
    /// Throws std::out_of_range if pair not registered.
    double* tile_data(int k, int l);
};

}  // namespace reks
}  // namespace psi
