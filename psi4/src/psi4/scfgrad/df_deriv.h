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

#ifndef DF_DERIV_H
#define DF_DERIV_H

#include "psi4/pragma.h"
#include "psi4/libmints/typedefs.h"

#include <memory>
#include <utility>
#include <vector>

namespace psi {

class BasisSet;
class TwoBodyAOInt;

namespace scfgrad {

/**
 * First-derivative density-fitting intermediates, shared by the analytic Hessian and by the
 * Fock-matrix derivatives on the right-hand side of the CPHF/CPKS equations.
 *
 * With B[Q] = Minv[Q][A] (A|mn), Coulomb and exchange need the derivatives only through
 *
 *      w[x][A]     = (A|mn)^x D[m][n] - (A|Q)^x d[Q]            d[Q] = B[Q][mn] D[m][n]
 *      W[x][A][ij] = (A|ij)^x         - (A|Q)^x B[Q][ij]        (one per spin)
 *
 * which are produced here for one auxiliary shell at a time, so no derivative quantity with two
 * AO indices is ever stored for more than one shell. Derivatives with respect to the auxiliary
 * center follow from translational invariance.
 */
class DFDerivBlocks {
   public:
    /**
     * @param primary orbital basis
     * @param auxiliary fitting basis
     * @param condition relative eigenvalue cutoff for the inverse of the fitting metric
     * @param Dt total (spin-summed) AO density
     * @param Cocc occupied orbitals, one matrix per distinct spin
     * @param do_K are the exchange intermediates needed?
     * @param do_fock will fock_derivatives be called?
     * @param nthread number of threads (and of integral engines)
     */
    DFDerivBlocks(std::shared_ptr<BasisSet> primary, std::shared_ptr<BasisSet> auxiliary, double condition,
                  SharedMatrix Dt, std::vector<SharedMatrix> Cocc, bool do_K, bool do_fock, int nthread);

    /// Form the derivative integrals of auxiliary shell P. The *_block functions refer to the last shell computed.
    void compute_shell(int P);
    /// w[A] for perturbation x and all A in the current shell
    void coulomb_block(int x, double* w) const;
    /// W[A][ij] for perturbation x, spin s and all A in the current shell
    void exchange_block(int x, int s, double* W) const;

    /// (dJ/dx - Kscale dK/dx)[m][n] C[n][i] for each spin, stored as [x][m,i]. Orbitals and density are held fixed.
    std::vector<SharedMatrix> fock_derivatives(double Kscale);

    /// X[A][k], with X X^T the inverse of the fitting metric
    SharedMatrix metric_inverse_root() const { return X_; }
    /// d[Q]
    const std::vector<double>& d() const { return d_; }
    /// B[Q][i,j]
    SharedMatrix Bij(int s) const { return Bij_[s]; }
    /// Shell pairs surviving the Schwarz screening, first >= second
    const std::vector<std::pair<int, int>>& shell_pairs() const;
    /// Doubles held by this object
    size_t memory() const;

   private:
    std::shared_ptr<BasisSet> primary_, auxiliary_;
    SharedMatrix Dt_;
    std::vector<SharedMatrix> C_;
    bool do_K_, do_fock_;
    int nthread_, nso_, naux_;
    /// First basis function on each atom (natom + 1 entries)
    std::vector<int> so_start_, aux_start_;

    SharedMatrix X_;
    std::vector<double> d_;
    /// B[m][Q,i] (only for fock_derivatives) and B[Q][i,j]
    std::vector<SharedMatrix> Bmi_, Bij_;

    /// Per-thread first-derivative engines
    std::vector<std::shared_ptr<TwoBodyAOInt>> Amn_ints_, AQ_ints_;

    /// Current shell: size, offset and center
    int nP_, oP_, centerP_;
    /// (A|m^x n), the derivative acting on m only: [x][A,m][n]
    std::vector<SharedMatrix> dAmn_;
    /// (A^x|Q): [x][A][Q]
    std::vector<SharedMatrix> dAQ_;
    /// (A|m^x n) C[n][i] and C[m][j] (A|m^x n) C[n][i]: [s][x][A,m][i], [s][x][A][j,i]
    std::vector<std::vector<SharedMatrix>> dAmi_, dAij_;
};

}  // namespace scfgrad
}  // namespace psi

#endif
