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

#ifdef USING_gauxc

#include "gauxc_int.h"

#include "psi4/libfunctional/LibXCfunctional.h"
#include "psi4/libfunctional/superfunctional.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/eigen_interface.h"
#include "psi4/libmints/molecule.h"

#include "psi4/liboptions/liboptions.h"

#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include "psi4/libqt/qt.h"

#include <gauxc/molecular_weights.hpp>
#include <gauxc/molgrid/defaults.hpp>
#include <gauxc/xc_integrator/integrator_factory.hpp>

#include "gauxc_device.h"

#include <utility>

namespace psi {

void GauXCBase::initialize() {
    // No VV10 support: https://github.com/wavefunction91/GauXC/pull/210
    if (functional_->needs_vv10())
        throw PSIEXCEPTION("GauXC does not support VV10 just yet.");
    if (functional_->needs_grac())
        throw PSIEXCEPTION("GauXC does not support GRAC shifts.");
    if (functional_->is_x_lrc() and options_["DFT_OMEGA"].has_changed())
        throw PSIEXCEPTION("GauXC does not support omega customization.");

    use_gpu_ = options_.get_bool("GAUXC_USE_GPU");
    device_desc_ = use_gpu_ ? gauxc_device::check("GAUXC_USE_GPU") : std::string();
    // Device setup and the first kernel launches happen below; run them so failures get explained
    auto on_device = [this](auto&& step) { gauxc_device::run(use_gpu_, "GAUXC_USE_GPU", device_desc_, step); };

    const auto gauxc_execspace = use_gpu_ ? GauXC::ExecutionSpace::Device : GauXC::ExecutionSpace::Host;
    GauXC::LoadBalancerFactory lb_factory(gauxc_execspace, options_.get_str("GAUXC_LOAD_BALANCER_KERNEL"));
    std::unique_ptr<GauXC::RuntimeEnvironment> rt = nullptr;
 #ifdef GAUXC_HAS_DEVICE
    if (use_gpu_) {
        on_device([&] {
            rt = std::make_unique<GauXC::DeviceRuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD,) 0.01*options_.get_int("GAUXC_GPU_MEM"));
        });
    } else {
        rt = std::make_unique<GauXC::RuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD) );
    }
#else
        rt = std::make_unique<GauXC::RuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD) );
#endif
    // Gaussian -> CCA AO reordering for GauXC; std::nullopt when none is needed
    permutation_ = linalg::generate_permutation_to_cca(*primary_);
    auto gauxc_mol = primary_->molecule()->to_gauxc_molecule();

    std::unordered_map<std::string, GauXC::PruningScheme> pruning_scheme_map = {
      {"ROBUST", GauXC::PruningScheme::Robust},
      {"TREUTLER", GauXC::PruningScheme::Treutler},
      {"NONE", GauXC::PruningScheme::Unpruned}
    };
    if (!options_["GAUXC_PRUNING_SCHEME"].has_changed()) {
	auto it = pruning_scheme_map.find(options_.get_str("GAUXC_PRUNING_SCHEME"));
        std::string result = (it != pruning_scheme_map.end()) ? it->first : "ROBUST";
	options_.set_str("SCF", "GAUXC_PRUNING_SCHEME", result);
	options_.get("GAUXC_PRUNING_SCHEME").dechanged();
    }
    auto pruning_scheme = options_.get_str("GAUXC_PRUNING_SCHEME");

    // generate map for radial quadrature schemes 
    std::unordered_map<std::string, GauXC::RadialQuad> radial_scheme_map = { 
      {"TREUTLER", GauXC::RadialQuad::TreutlerAhlrichs},
      {"MURA", GauXC::RadialQuad::MuraKnowles},
      {"EM", GauXC::RadialQuad::MurrayHandyLaming}
    };
    if (!options_["GAUXC_RADIAL_SCHEME"].has_changed()) {
	auto it = radial_scheme_map.find(options_.get_str("GAUXC_RADIAL_SCHEME"));
        std::string result = (it != radial_scheme_map.end()) ? it->first : "TREUTLER";
	options_.set_str("SCF", "GAUXC_RADIAL_SCHEME", result);
	options_.get("GAUXC_RADIAL_SCHEME").dechanged();
    }
    auto radial_scheme = options_.get_str("GAUXC_RADIAL_SCHEME");

    // generate map for radial quadrature schemes 
    std::unordered_map<std::string, GauXC::XCWeightAlg> nuclear_weight_scheme_map = { 
      {"BECKE", GauXC::XCWeightAlg::Becke},
      {"STRATMANN", GauXC::XCWeightAlg::SSF},
    };
    if (!options_["GAUXC_NUCLEAR_SCHEME"].has_changed()) {
	auto it = nuclear_weight_scheme_map.find(options_.get_str("GAUXC_NUCLEAR_SCHEME"));
        std::string result = (it != nuclear_weight_scheme_map.end()) ? it->first : "STRATMANN";
	options_.set_str("SCF", "GAUXC_NUCLEAR_SCHEME", result);
	options_.get("GAUXC_NUCLEAR_SCHEME").dechanged();
    }
    auto nuclear_scheme = options_.get_str("GAUXC_NUCLEAR_SCHEME");

    auto grid_batch_size = options_.get_int("GAUXC_GRID_BATCH_SIZE");
    if (!options_["GAUXC_RADIAL_POINTS"].has_changed()) {
	options_.set_int("SCF", "GAUXC_RADIAL_POINTS", options_.get_int("DFT_RADIAL_POINTS"));
	options_.get("GAUXC_RADIAL_POINTS").dechanged();
    }
    if (!options_["GAUXC_SPHERICAL_POINTS"].has_changed()) {
	options_.set_int("SCF", "GAUXC_SPHERICAL_POINTS", options_.get_int("DFT_SPHERICAL_POINTS"));
	options_.get("GAUXC_SPHERICAL_POINTS").dechanged();
    }
    if (!options_["GAUXC_BASIS_TOLERANCE"].has_changed()) {
	options_.set_double("SCF", "GAUXC_BASIS_TOLERANCE", options_.get_double("DFT_BASIS_TOLERANCE"));
	options_.get("GAUXC_BASIS_TOLERANCE").dechanged();
    }
    auto radial_points = options_.get_int("GAUXC_RADIAL_POINTS");
    auto spherical_points = options_.get_int("GAUXC_SPHERICAL_POINTS");
    auto basis_tolerance = options_.get_double("GAUXC_BASIS_TOLERANCE");

    auto gauxc_grid = GauXC::MolGridFactory::create_default_molgrid(
        gauxc_mol, 
        pruning_scheme_map[pruning_scheme],
        GauXC::BatchSize(grid_batch_size),
        radial_scheme_map[radial_scheme], 
        GauXC::RadialSize(radial_points),
        GauXC::AngularSize(spherical_points)
    );
    auto gauxc_primary = primary_->to_gauxc_basisset<double>(basis_tolerance, false);
    std::shared_ptr<GauXC::LoadBalancer> load_balancer;
    on_device([&] {
        load_balancer = lb_factory.get_shared_instance(*rt, gauxc_mol, gauxc_grid, gauxc_primary);
        GauXC::MolecularWeightsFactory mw_factory(gauxc_execspace, "Default",
                                          GauXC::MolecularWeightsSettings{nuclear_weight_scheme_map[nuclear_scheme], false});
        auto mw = mw_factory.get_instance();
        mw.modify_weights(*load_balancer);
    });

    // TODO: Allow for more options here. This is quick-and-dirty.
    GauXC::XCIntegratorFactory<Eigen::MatrixXd> integrator_factory(
          gauxc_execspace, "Replicated", "Default", "Default", "Default");
    std::vector<std::pair<double, ExchCXX::XCKernel>> init_vec;

    for (const auto functionalComponent: functional_->x_functionals()) {
        auto xcfunc = dynamic_pointer_cast<LibXCFunctional>(functionalComponent);
        if (xcfunc == nullptr) {
            throw PSIEXCEPTION("GauXC integration requires LibXC functionals.");
        }
        if (xcfunc->user_omega() || xcfunc->user_tweaked()) {
            throw PSIEXCEPTION("GauXC does not support customized LibXC parameters (" + xcfunc->name() + ").");
        }
        auto name = xcfunc->name();
        auto alpha = xcfunc->alpha();
        init_vec.emplace_back(alpha, ExchCXX::XCKernel(ExchCXX::libxc_name_string(name), this->spin()));
    }
    for (const auto functionalComponent: functional_->c_functionals()) {
        auto xcfunc = dynamic_pointer_cast<LibXCFunctional>(functionalComponent);
        if (xcfunc == nullptr) {
            throw PSIEXCEPTION("GauXC integration requires LibXC functionals.");
        }
        if (xcfunc->user_omega() || xcfunc->user_tweaked()) {
            throw PSIEXCEPTION("GauXC does not support customized LibXC parameters (" + xcfunc->name() + ").");
        }
        auto name = xcfunc->name();
        auto alpha = xcfunc->alpha();
        init_vec.emplace_back(alpha, ExchCXX::XCKernel(ExchCXX::libxc_name_string(name), this->spin()));
    }
    auto gxc_func = std::make_shared<GauXC::functional_type>(init_vec);
    integrator_ =
          integrator_factory.get_shared_instance(gxc_func, load_balancer);
}

void GauXCBase::print_header() const {
    outfile->Printf("  ===> DFT Potential <===\n\n");
    functional_->print("outfile", options_.get_int("PRINT"));
    outfile->Printf("   => GauXC Quadrature <=\n\n");
    outfile->Printf("    Execution Space        = %14s\n", use_gpu_ ? "Device (GPU)" : "Host (CPU)");
    if (use_gpu_ && !device_desc_.empty()) outfile->Printf("    GPU Device             = %s\n", device_desc_.c_str());
    outfile->Printf("    Radial Scheme          = %14s\n", options_.get_str("GAUXC_RADIAL_SCHEME").c_str());
    outfile->Printf("    Pruning Scheme         = %14s\n", options_.get_str("GAUXC_PRUNING_SCHEME").c_str());
    outfile->Printf("    Nuclear Scheme         = %14s\n", options_.get_str("GAUXC_NUCLEAR_SCHEME").c_str());
    outfile->Printf("\n");
    outfile->Printf("    Radial Points          = %14d\n", options_.get_int("GAUXC_RADIAL_POINTS"));
    outfile->Printf("    Spherical Points       = %14d\n", options_.get_int("GAUXC_SPHERICAL_POINTS"));
    outfile->Printf("    Grid Batch Size        = %14d\n", options_.get_int("GAUXC_GRID_BATCH_SIZE"));
    outfile->Printf("    Basis Tolerance        = %14.2e\n", options_.get_double("GAUXC_BASIS_TOLERANCE"));
    outfile->Printf("\n");
    outfile->Printf("\n");

}

Eigen::MatrixXd GauXCBase::to_gauxc(Matrix& M) const {
    Eigen::MatrixXd E = linalg::eigen_map(M);
    if (permutation_) E = (*permutation_) * E * permutation_->transpose();
    return E;
}

SharedMatrix GauXCBase::from_gauxc(const Eigen::MatrixXd& E) const {
    auto M = std::make_shared<Matrix>("GauXC AO result", static_cast<int>(E.rows()), static_cast<int>(E.cols()));
    if (permutation_) {
        linalg::eigen_map(*M) = permutation_->transpose() * E * (*permutation_);
    } else {
        linalg::eigen_map(*M) = E;
    }
    return M;
}

void GauXCBase::store(const Eigen::MatrixXd& E, SharedMatrix ret) const {
    auto ao = from_gauxc(E);
    if (ret->nirrep() != 1) {
        ret->apply_symmetry(ao, AO2USO_);
    } else {
        ret->copy(ao);
    }
}

void GauXCBase::set_quadrature_values(double functional) {
    quad_values_["VV10"] = 0.0;
    quad_values_["FUNCTIONAL"] = functional;
    for (const auto& key : {"RHO_A", "RHO_AX", "RHO_AY", "RHO_AZ", "RHO_B", "RHO_BX", "RHO_BY", "RHO_BZ"}) {
        quad_values_[key] = 0.0;
    }
}

std::pair<SharedMatrix, SharedMatrix> GauXCBase::spin_sum_difference(SharedMatrix Da, SharedMatrix Db) {
    auto Ds = Da->clone();
    Ds->add(Db);
    auto Dz = Da->clone();
    Dz->subtract(Db);
    return {Ds, Dz};
}

std::map<std::string, double> GauRV::compute_V(std::vector<SharedMatrix> ret) {
    timer_on(get_timer_name() + ": Form V");
    auto [e_xc, v_xc] = integrator_->eval_exc_vxc(to_gauxc(*D_AO_[0]));
    store(v_xc, ret[0]);
    set_quadrature_values(e_xc);
    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
}

std::map<std::string, double> GauUV::compute_V(std::vector<SharedMatrix> ret) {
    timer_on(get_timer_name() + ": Form V");
    auto [Ds, Dz] = spin_sum_difference(D_AO_[0], D_AO_[1]);
    auto [e_xc, v_s, v_z] = integrator_->eval_exc_vxc(to_gauxc(*Ds), to_gauxc(*Dz));
    store(v_s + v_z, ret[0]);
    store(v_s - v_z, ret[1]);
    set_quadrature_values(e_xc);
    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
}

SharedMatrix GauRV::compute_gradient() {
    timer_on(get_timer_name() + ": Form gradient");
    auto grad_xc = integrator_->eval_exc_grad(to_gauxc(*D_AO_[0]));

    int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    G->copy_into_irrep(grad_xc.data());

    set_quadrature_values(0.0);
    timer_off(get_timer_name() + ": Form gradient");
    return G;
}

SharedMatrix GauUV::compute_gradient() {
    timer_on(get_timer_name() + ": Form gradient");
    auto [Ds, Dz] = spin_sum_difference(D_AO_[0], D_AO_[1]);
    auto grad_xc = integrator_->eval_exc_grad(to_gauxc(*Ds), to_gauxc(*Dz));

    int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    G->copy_into_irrep(grad_xc.data());

    set_quadrature_values(0.0);
    timer_off(get_timer_name() + ": Form gradient");
    return G;
}

SharedMatrix GauXCBase::ao_hermitian(SharedMatrix Dx) const {
    SharedMatrix ao;
    if (Dx->nirrep() != 1) {
        ao = std::make_shared<Matrix>("Dx AO temp", nbf_, nbf_);
        ao->remove_symmetry(Dx, USO2AO_);
    } else {
        ao = Dx->clone();
    }
    ao->hermitivitize();
    return ao;
}

void GauRV::compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    // Validation
    if (D_AO_.size() != 1) {
        throw PSIEXCEPTION("Vx: RKS should have only one D Matrix");
    }
    if ((Dx.size() != ret.size())) {
        throw PSIEXCEPTION("Vx: RKS input and output sizes should be the same.");
    }
    if (Dx.size() == 0) {
        throw PSIEXCEPTION("Vx: Can't compute with matrix-vector products with no vectors.");
    }

    timer_on(get_timer_name() + ": Form Vx");
    const auto eigen_d = to_gauxc(*D_AO_[0]);
    for (size_t i = 0; i < Dx.size(); i++) {
        auto vx = integrator_->eval_fxc_contraction(eigen_d, to_gauxc(*ao_hermitian(Dx[i])));
        store(vx, ret[i]);
        ret[i]->scale(0.5);
    }
    timer_off(get_timer_name() + ": Form Vx");
}

void GauUV::compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    // Validation
    if (D_AO_.size() != 2) {
        throw PSIEXCEPTION("Vx: UKS should have two D Matrices");
    }
    if ((Dx.size() != ret.size())) {
        throw PSIEXCEPTION("Vx: UKS input and output sizes should be the same.");
    }
    if (Dx.size() == 0) {
        throw PSIEXCEPTION("Vx: Can't compute with matrix-vector products with no vectors.");
    }
    if (Dx.size() % 2) {
        throw PSIEXCEPTION("Vx: Need an even number of pseudo-densities (alpha, beta pairs).");
    }

    timer_on(get_timer_name() + ": Form Vx");
    auto [Ds, Dz] = spin_sum_difference(D_AO_[0], D_AO_[1]);
    const auto eigen_ds = to_gauxc(*Ds);
    const auto eigen_dz = to_gauxc(*Dz);
    for (size_t i = 0; i < Dx.size() / 2; i++) {
        auto [Dxs, Dxz] = spin_sum_difference(Dx[2 * i], Dx[2 * i + 1]);
        auto [vxs, vxz] = integrator_->eval_fxc_contraction(eigen_ds, eigen_dz, to_gauxc(*ao_hermitian(Dxs)),
                                                            to_gauxc(*ao_hermitian(Dxz)));
        store(vxs + vxz, ret[2 * i]);
        store(vxs - vxz, ret[2 * i + 1]);
    }
    timer_off(get_timer_name() + ": Form Vx");
}

} // namespace psi

#endif
