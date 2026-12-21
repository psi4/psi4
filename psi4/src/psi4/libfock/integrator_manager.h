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

#ifndef LIBFOCK_INTEGRATOR_MANAGER_H
#define LIBFOCK_INTEGRATOR_MANAGER_H

#include "psi4/libmints/matrix.h"
#include "psi4/pragma.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace psi {
class BasisSet;
class Molecule;
class Options;
class SuperFunctional;

/// A DensityFunctionalIntegratorManager performs an integration of a density functional on a
/// grid. 'Density functional' here means that it takes in a density matrix and outputs a number.
/// While Kohn-Sham exchange-correlation functionals are the most obvious application, the
/// technology is not limited to this. For example, the map from a density to the x-component of
/// the electric dipole is also a valid density functional.
/// Ultimately, this technology should probably replace NumIntHelper.

class PSI_API DensityFunctionalIntegratorManager {
   protected:
    /// Options object, used to build grid
    Options& options_;
    /// Basis set used in the integration
    std::shared_ptr<BasisSet> primary_;
    /// Number of AO basis functions
    size_t nbf_;
    /// Quadrature values obtained during integration
    std::map<std::string, double> quad_values_;
    /// Vector of C1 D matrices (built by USO2AO)
    std::vector<SharedMatrix> D_AO_;
    /// Vector of C1 occupied-orbital coefficient matrices supplied by the SCF driver
    std::vector<SharedMatrix> Cocc_AO_;
    /// AO2USO matrix (if not C1)
    SharedMatrix AO2USO_;
    SharedMatrix USO2AO_;

   public:
    DensityFunctionalIntegratorManager(std::shared_ptr<BasisSet> primary, Options& options);
    virtual ~DensityFunctionalIntegratorManager() = default;
    void set_D(std::vector<SharedMatrix> Dvec);
    /// Supply occupied orbitals to integrations that require more than the density.
    /// Unlike set_D, the coefficients must already be in the C1/AO basis; no USO->AO
    /// transform is performed, and a non-C1 input is rejected.
    virtual void set_Cocc(std::vector<SharedMatrix> Coccvec);
    virtual void initialize() = 0;
    virtual void print_header() const = 0;
    virtual std::string get_name() const = 0;
    virtual std::string get_timer_name() const = 0;

    /// Must be implemented for any manager. Computes KS energy and potential (derivative w.r.t D matrix elts).
    virtual std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) = 0;
    // The optional computations below throw unless overridden; a manager that overrides one
    // must also override the matching can_compute_*() to return true.
    /// Computes derivative of functional w.r.t nuclear centers.
    virtual SharedMatrix compute_gradient();
    /// Computes matrix-vector products where the matrix is the second derivative of KS energy w.r.t. D matrix elts.
    virtual void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret);
    /// Computes matrix-vector products, spin-adapted for triplets. This is *only* meaningful for closed-shell
    /// references and should never be defined otherwise.
    virtual void compute_Vx_triplet(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret);
    /// Computes second derivative of functional w.r.t. nuclear centers.
    virtual SharedMatrix compute_hessian();
    /// Computes first derivative of KS potential w.r.t. nuclear coordinates.
    virtual std::vector<SharedMatrix> compute_fock_derivatives();
    /// Sets the bulk asymptotic shift for GRAC.
    virtual void set_grac_shift(double value);
    std::shared_ptr<Molecule> molecule() const;
    virtual bool can_compute_gradient() const { return false; }
    virtual bool can_compute_Vx() const { return false; }
    virtual bool can_compute_Vx_triplet() const { return false; }
    virtual bool can_compute_hessian() const { return false; }
    virtual bool can_compute_fock_derivatives() const { return false; }
    virtual bool can_compute_grac() const { return false; }
    const std::map<std::string, double>& quadrature_values() const { return quad_values_; }

    /// Size of collocation matrices. Default to 0, which means no information.
    virtual size_t collocation_size() const { return 0; }

    const std::vector<SharedMatrix>& Dao() const { return D_AO_; }
    const std::vector<SharedMatrix>& Coccao() const { return Cocc_AO_; }
    std::shared_ptr<BasisSet> basis() const { return primary_; }

    // Return the functional object, if any.
    virtual std::shared_ptr<SuperFunctional> functional() const { return nullptr; }
};

}

#endif

