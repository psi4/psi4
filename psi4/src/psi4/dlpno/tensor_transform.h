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
#ifndef PSI4_SRC_DLPNO_TENSOR_TRANSFORM_H_
#define PSI4_SRC_DLPNO_TENSOR_TRANSFORM_H_

#include "psi4/libqt/qt.h"

#include <Einsums/Tensor.hpp>

#include <cstddef>
#include <string>
#include <utility>

namespace psi {
namespace dlpno {

/// Transform every index of a tensor with the same matrix, e.g. for rank 3
/// A'[i,j,k] = X[i,I] X[j,J] X[k,K] A[I,J,K], where X is (dim_new x dim_old) and row-major.
/// Each GEMM contracts the leading index and appends the transformed one at the end. After
/// as many GEMMs as there are indices, the original index order is restored, so that no
/// explicit transposes are needed. At most two work buffers are alive at any time.
template <size_t Rank>
einsums::Tensor<double, Rank> transform_all_indices(const std::string& name, const einsums::Tensor<double, Rank>& A,
                                                    double* X, int dim_old, int dim_new) {
    static_assert(Rank == 3 || Rank == 4, "transform_all_indices: only ranks 3 and 4 are supported");

    // Product of all dimensions except the leading, not yet transformed one
    size_t rest = 1;
    for (size_t dim = 1; dim < Rank; ++dim) rest *= dim_old;

    einsums::Tensor<double, 2> work;
    const double* source = A.data();
    for (size_t step = 0; step + 1 < Rank; ++step) {
        einsums::Tensor<double, 2> next("partially transformed tensor", rest, dim_new);
        if (rest && dim_new) {
            // Psi4's BLAS wrapper takes non-const input pointers. GEMM only writes to next.
            C_DGEMM('T', 'T', rest, dim_new, dim_old, 1.0, const_cast<double*>(source), rest,
                    X, dim_old, 0.0, next.data(), dim_new);
        }
        work = std::move(next);
        source = work.data();
        if (dim_old > 0) rest = rest / dim_old * dim_new;
    }

    einsums::Dim<Rank> dims;
    dims.fill(dim_new);
    einsums::Tensor<double, Rank> result(dims);
    result.set_name(name);
    if (rest && dim_new) {
        C_DGEMM('T', 'T', rest, dim_new, dim_old, 1.0, work.data(), rest, X, dim_old, 0.0, result.data(), dim_new);
    } else if (dim_new > 0) {
        // Contracting over an empty input space gives zero in every output element.
        result.zero();
    }
    return result;
}

}  // namespace dlpno
}  // namespace psi

#endif  // PSI4_SRC_DLPNO_TENSOR_TRANSFORM_H_
