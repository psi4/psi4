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

#ifndef LIBFOCK_GAUXC_INT_H
#define LIBFOCK_GAUXC_INT_H
#ifdef USING_gauxc
#include <gauxc/xc_integrator.hpp>
#include <eigen3/Eigen/Core>

#include <optional>
#include <utility>

#include "integrator_manager.h"

namespace psi {

class GauXCBase : public DensityFunctionalIntegratorManager {
   protected:
    std::shared_ptr<SuperFunctional> functional_;
    /// Integrator object for GauXC based integration
    std::shared_ptr<GauXC::XCIntegrator<Eigen::MatrixXd>> integrator_;
    bool use_gpu_ = false;
    /// Model, index, and compute capability of the GPU in use, when use_gpu_ and known
    std::string device_desc_;
    /// Gaussian -> CCA AO reordering, or std::nullopt when GauXC can take Psi4's order as-is
    std::optional<Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic>> permutation_;

    /// Copy a C1 AO matrix into GauXC's (CCA) AO order.
    Eigen::MatrixXd to_gauxc(Matrix& M) const;
    /// Copy a GauXC-ordered AO matrix back into Psi4's AO order.
    SharedMatrix from_gauxc(const Eigen::MatrixXd& E) const;
    /// Store a GauXC-ordered AO result into ret, symmetrizing if ret is in the SO basis.
    void store(const Eigen::MatrixXd& E, SharedMatrix ret) const;
    /// Bring a (possibly SO) trial density to the AO basis and symmetrize it.
    SharedMatrix ao_hermitian(SharedMatrix Dx) const;
    /// GauXC returns no density integrals; record the functional value and zero the rest.
    void set_quadrature_values(double functional);
    /// (Da + Db, Da - Db), GauXC's spin-polarized density representation.
    static std::pair<SharedMatrix, SharedMatrix> spin_sum_difference(SharedMatrix Da, SharedMatrix Db);

   public:
    GauXCBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options) : DensityFunctionalIntegratorManager(primary, options), functional_(functional) {};
    std::shared_ptr<SuperFunctional> functional() const override { return functional_; }
    void initialize() override;
    virtual ExchCXX::Spin spin() const = 0;

    void print_header() const override;
    std::string get_name() const override { return "GauXC"; }

};

class GauRV : public GauXCBase {
    using GauXCBase::GauXCBase;

    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    bool can_compute_gradient() const override { return true; }
    SharedMatrix compute_gradient() override;
    bool can_compute_Vx() const override { return true; }
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override;
    ExchCXX::Spin spin() const override { return ExchCXX::Spin::Unpolarized; };
    std::string get_timer_name() const override { return "GauRV"; }
};

class GauUV : public GauXCBase {
    using GauXCBase::GauXCBase;

    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    bool can_compute_gradient() const override { return true; }
    SharedMatrix compute_gradient() override;
    bool can_compute_Vx() const override { return true; }
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override;
    ExchCXX::Spin spin() const override { return ExchCXX::Spin::Polarized; };
    std::string get_timer_name() const override { return "GauUV"; }
};
}

#endif
#endif
