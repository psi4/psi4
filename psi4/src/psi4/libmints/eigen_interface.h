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

#pragma once

#include "psi4/libmints/matrix.h"

#include <eigen3/Eigen/Core>

#include <optional>

namespace psi {
class BasisSet;
namespace linalg {

using RowMatrixXd = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

/// Map a single-irrep Psi4 Matrix onto its underlying data.
PSI_API Eigen::Map<RowMatrixXd> eigen_map(Matrix& matrix);

/// Map each irrep block of a Psi4 Matrix onto its underlying data.
PSI_API std::vector<Eigen::Map<RowMatrixXd>> eigen_maps(Matrix& matrix);

Matrix matrix_from_eigen(const Eigen::MatrixXd& eigen_mat, const std::string& name = "");

/// Generates the PermutationMatrix that transforms AOs from Gaussian to CCA/standard order.
/// Returns std::nullopt when no reordering is required (standard ordering or Cartesian basis).
std::optional<Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic>> generate_permutation_to_cca(const BasisSet& basis);

/// Run self-tests for the Eigen interface.
/// eigen reduces to NumPy after pybinding, so direct pytests are not viable. Hence this solution.
void test_eigen_interface();

}  // namespace linalg
}  // namespace psi
