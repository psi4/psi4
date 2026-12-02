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
    /// Resolved model file of a learned (OneDFT) functional; empty for a LibXC functional
    std::string onedft_model_path_;

    /// OneDFT V and gradient. GauXC's OneDFT path is UKS-only, so RKS enters as Ds = 2 Da, Dz = 0.
    std::map<std::string, double> compute_V_onedft(std::vector<SharedMatrix> ret);
    SharedMatrix compute_gradient_onedft();

   public:
    GauXCBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options) : DensityFunctionalIntegratorManager(primary, options), functional_(functional) {};
    std::shared_ptr<SuperFunctional> functional() const override { return functional_; }
    void initialize() override;
    virtual ExchCXX::Spin spin() const = 0;
    bool is_onedft() const { return !onedft_model_path_.empty(); }

    void print_header() const override;
    std::string get_name() const override { return "GauXC"; }

};

class GauRV : public GauXCBase {
    using GauXCBase::GauXCBase;

    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    bool can_compute_gradient() override { return true; };
    SharedMatrix compute_gradient() override;
    bool can_compute_Vx() override { return !is_onedft(); };
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override;
    ExchCXX::Spin spin() const override { return ExchCXX::Spin::Unpolarized; };
    std::string get_timer_name() const override { return "GauRV"; }
};

class GauUV : public GauXCBase {
    using GauXCBase::GauXCBase;

    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    bool can_compute_gradient() override { return true; };
    SharedMatrix compute_gradient() override;
    bool can_compute_Vx() override { return !is_onedft(); };
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret);
    ExchCXX::Spin spin() const override { return ExchCXX::Spin::Polarized; };
    std::string get_timer_name() const override { return "GauUV"; }
};
}

#endif
#endif
