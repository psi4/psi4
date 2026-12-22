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

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/eigen_interface.h"

#include <libint2/config.h>

namespace psi {
namespace linalg {

Eigen::Map<RowMatrixXd> eigen_map(Matrix& matrix) {
    if (matrix.nirrep() > 1) {
        std::string message = "linalg::eigen_map() called, but matrix has multiple irreps! ";
        message += "Use linalg::eigen_maps() instead.";
        throw PSIEXCEPTION(message);
    }
    else if (matrix.nirrep() == 0) {
        std::string message = "linalg::eigen_map() called, but matrix has no irreps! ";
        throw PSIEXCEPTION(message);
    }

    return Eigen::Map<RowMatrixXd>(matrix.get_pointer(), matrix.nrow(), matrix.ncol());
}

std::vector<Eigen::Map<RowMatrixXd>> eigen_maps(Matrix& matrix) {
    std::vector<Eigen::Map<RowMatrixXd>> maps;
    maps.reserve(matrix.nirrep());

    for (int h = 0; h != matrix.nirrep(); ++h) {
        maps.emplace_back(matrix.get_pointer(h), matrix.rowdim(h), matrix.coldim(h ^ matrix.symmetry()));
    }

    return maps;
}

Matrix matrix_from_eigen(const Eigen::MatrixXd& eigen_mat, const std::string& name) {
    Matrix new_matrix(name, static_cast<int>(eigen_mat.rows()), static_cast<int>(eigen_mat.cols()) );
    // Eigen auto-magically handles the row/column-major layout swap here.
    eigen_map(new_matrix) = eigen_mat;
    return new_matrix;
}

std::optional<Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic>> generate_permutation_to_cca(const BasisSet& basis) {
#if psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_STANDARD
    (void)basis;
    return std::nullopt;
#elif psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_GAUSSIAN
    #error "unknown value of macro psi4_SHGSHELL_ORDERING"
#else
    // Gaussian AO ordering differs from CCA ordering only for spherical shells.
    if (!basis.has_puream()) {
        return std::nullopt;
    }

    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permutation_matrix(basis.nbf());

    // maps a shell-local index in Gaussian order (0, 1, 2, ...) to the magnetic
    // quantum number m of that function (0, +1, -1, ...); m + l is its CCA index
    std::vector<int> cca_integral_order(2*basis.max_am() + 1, 0);

    size_t idx = 1;
    for (int l = 1; l <= basis.max_am(); idx += 2, ++l) {
        cca_integral_order[idx] = l;
        cca_integral_order[idx + 1] = -l;
    }

    for (int ish = 0, ibf = 0; ish != basis.nshell(); ++ish) {
        auto& sh = basis.shell(ish);
        if (!sh.is_pure()) {
            throw PSIEXCEPTION("generate_permutation_to_cca: basis sets mixing spherical and Cartesian shells "
                               "are not supported.");
        }
        auto am = sh.am();

        auto ibf_base = ibf;
        for (int ishbf = 0; ishbf != 2*am + 1; ++ishbf, ++ibf) {
            permutation_matrix.indices()[ibf] = ibf_base + cca_integral_order[ishbf] + am;
        }
    }

    return permutation_matrix;
#endif
}

void test_eigen_interface() {
    // eigen_map maps a single-irrep Matrix, and matrix multiplication through
    // the maps must match multiplication of the underlying Matrix objects.
    Matrix P("P", 3, 5);
    Matrix Q("Q", 5, 2);
    for (int i = 0; i != P.nrow(); ++i) {
        for (int j = 0; j != P.ncol(); ++j) {
            P.set(i, j, 1.0 + 2.0 * i - 3.0 * j + 0.25 * i * j);
        }
    }
    for (int i = 0; i != Q.nrow(); ++i) {
        for (int j = 0; j != Q.ncol(); ++j) {
            Q.set(i, j, -2.0 + i - 0.5 * j + 0.1 * i * j);
        }
    }
    Matrix PQ = doublet(P, Q);
    RowMatrixXd expected_product = eigen_map(P) * eigen_map(Q);
    if (!expected_product.isApprox(eigen_map(PQ), 1.0e-12)) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_map product does not match Matrix product.");
    }

    // Edits through eigen_map must mutate the mapped Matrix.
    Matrix M("M", 3, 5);
    eigen_map(M)(2, 4) = 42.0;
    if (M.get(2, 4) != 42.0) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_map edit did not propagate to the Matrix.");
    }

    // eigen_map must reject matrices without exactly one irrep.
    bool eigen_map_threw = false;
    try {
        Matrix no_irreps;
        (void)eigen_map(no_irreps);
    } catch (const PsiException&) {
        eigen_map_threw = true;
    }
    if (!eigen_map_threw) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_map did not throw for a 0-irrep Matrix.");
    }
    eigen_map_threw = false;
    try {
        Matrix multiple_irreps("multiple_irreps", Dimension(std::vector<int>{1, 1}),
                               Dimension(std::vector<int>{1, 1}));
        (void)eigen_map(multiple_irreps);
    } catch (const PsiException&) {
        eigen_map_threw = true;
    }
    if (!eigen_map_threw) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_map did not throw for a multi-irrep Matrix.");
    }

    // The same checks for eigen_maps, with multiple irreps and non-square blocks.
    const Dimension rowdims(std::vector<int>{2, 3});
    const Dimension coldims(std::vector<int>{4, 5});
    const Dimension qcoldims(std::vector<int>{3, 2});
    Matrix block_P("block_P", rowdims, coldims);
    Matrix block_Q("block_Q", coldims, qcoldims);
    for (int h = 0; h != block_P.nirrep(); ++h) {
        for (int i = 0; i != block_P.rowdim(h); ++i) {
            for (int j = 0; j != block_P.coldim(h); ++j) {
                block_P.set(h, i, j, 1.0 + h + 2.0 * i - 3.0 * j + 0.25 * i * j);
            }
        }
    }
    for (int h = 0; h != block_Q.nirrep(); ++h) {
        for (int i = 0; i != block_Q.rowdim(h); ++i) {
            for (int j = 0; j != block_Q.coldim(h); ++j) {
                block_Q.set(h, i, j, -1.0 + 0.5 * h + i - 0.5 * j + 0.1 * i * j);
            }
        }
    }
    Matrix block_PQ = doublet(block_P, block_Q);
    auto P_maps = eigen_maps(block_P);
    auto Q_maps = eigen_maps(block_Q);
    auto PQ_maps = eigen_maps(block_PQ);
    if (P_maps.size() != static_cast<size_t>(block_P.nirrep())) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_maps returned the wrong number of blocks.");
    }
    for (int h = 0; h != block_P.nirrep(); ++h) {
        RowMatrixXd expected_block_product = P_maps[h] * Q_maps[h];
        if (!expected_block_product.isApprox(PQ_maps[h], 1.0e-12)) {
            throw PSIEXCEPTION("test_eigen_interface: eigen_maps block product does not match Matrix product.");
        }
    }

    // Edits through an irrep block from eigen_maps must mutate the corresponding Matrix block.
    Matrix block_M("block_M", rowdims, coldims);
    auto M_maps = eigen_maps(block_M);
    if (M_maps.size() != static_cast<size_t>(block_M.nirrep())) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_maps returned the wrong number of blocks.");
    }
    M_maps[1](2, 4) = 42.0;
    if (block_M.get(1, 2, 4) != 42.0) {
        throw PSIEXCEPTION("test_eigen_interface: eigen_maps edit did not propagate to the Matrix.");
    }

    // The same checks for a non-totally-symmetric matrix. For C = P * Q,
    // block h of C is P[h] * Q[h ^ P.symmetry()]. The dimensions also include
    // empty blocks where colspi_[h] differs from colspi_[h ^ symmetry_].
    const Dimension sym_rowdims(std::vector<int>{2, 0});
    const Dimension sym_coldims(std::vector<int>{0, 3});
    const Dimension sym_qcoldims(std::vector<int>{4, 2});
    Matrix sym_P("sym_P", sym_rowdims, sym_coldims, 1);
    Matrix sym_Q("sym_Q", sym_coldims, sym_qcoldims, 1);
    for (int h = 0; h != sym_P.nirrep(); ++h) {
        for (int i = 0; i != sym_P.rowdim(h); ++i) {
            for (int j = 0; j != sym_P.coldim(h ^ sym_P.symmetry()); ++j) {
                sym_P.set(h, i, j, 1.0 + h + 2.0 * i - 3.0 * j + 0.25 * i * j);
            }
        }
    }
    for (int h = 0; h != sym_Q.nirrep(); ++h) {
        for (int i = 0; i != sym_Q.rowdim(h); ++i) {
            for (int j = 0; j != sym_Q.coldim(h ^ sym_Q.symmetry()); ++j) {
                sym_Q.set(h, i, j, -1.0 + 0.5 * h + i - 0.5 * j + 0.1 * i * j);
            }
        }
    }
    Matrix sym_PQ = doublet(sym_P, sym_Q);
    auto sym_P_maps = eigen_maps(sym_P);
    auto sym_Q_maps = eigen_maps(sym_Q);
    auto sym_PQ_maps = eigen_maps(sym_PQ);
    for (int h = 0; h != sym_P.nirrep(); ++h) {
        RowMatrixXd expected_block_product = sym_P_maps[h] * sym_Q_maps[h ^ sym_P.symmetry()];
        if (!expected_block_product.isApprox(sym_PQ_maps[h], 1.0e-12)) {
            throw PSIEXCEPTION(
                "test_eigen_interface: eigen_maps block product does not match Matrix product for a "
                "non-totally-symmetric matrix.");
        }
    }

    Matrix sym_M("sym_M", sym_rowdims, sym_coldims, 1);
    auto sym_M_maps = eigen_maps(sym_M);
    sym_M_maps[0](1, 2) = 42.0;
    if (sym_M.get(0, 1, 2) != 42.0) {
        throw PSIEXCEPTION(
            "test_eigen_interface: eigen_maps edit did not propagate to a non-totally-symmetric Matrix.");
    }

    // matrix_from_eigen must copy the Eigen data into a new Matrix.
    Eigen::MatrixXd eigen_mat(3, 5);
    for (int i = 0; i != eigen_mat.rows(); ++i) {
        for (int j = 0; j != eigen_mat.cols(); ++j) {
            eigen_mat(i, j) = 1.0 + 2.0 * i - 3.0 * j + 0.25 * i * j;
        }
    }
    Matrix expected_matrix("expected", 3, 5);
    for (int i = 0; i != expected_matrix.nrow(); ++i) {
        for (int j = 0; j != expected_matrix.ncol(); ++j) {
            expected_matrix.set(i, j, eigen_mat(i, j));
        }
    }
    Matrix converted = matrix_from_eigen(eigen_mat, "from_eigen");
    if (converted.nirrep() != 1 || converted.nrow() != 3 || converted.ncol() != 5 ||
        converted.name() != "from_eigen") {
        throw PSIEXCEPTION("test_eigen_interface: matrix_from_eigen returned a Matrix with the wrong shape or name.");
    }
    if (!eigen_map(converted).isApprox(eigen_map(expected_matrix), 1.0e-12)) {
        throw PSIEXCEPTION("test_eigen_interface: matrix_from_eigen data does not match the Eigen source.");
    }

    // Changing the source Eigen matrix must not change the copied Psi4 Matrix.
    eigen_mat(1, 2) = -99.0;
    if (!eigen_map(converted).isApprox(eigen_map(expected_matrix), 1.0e-12)) {
        throw PSIEXCEPTION("test_eigen_interface: matrix_from_eigen did not make an independent copy.");
    }
}

}  // namespace linalg
}  // namespace psi
