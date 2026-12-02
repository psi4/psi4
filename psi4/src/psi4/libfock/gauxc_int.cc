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

#include <filesystem>

#include <gauxc/molecular_weights.hpp>
#include <gauxc/molgrid/defaults.hpp>
#include <gauxc/xc_integrator/integrator_factory.hpp>

#include "gauxc_device.h"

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
	auto it = radial_scheme_map.find(options_.get_str("GAUXC_PRUNING_SCHEME"));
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

    if (functional_->is_onedft()) {
#ifdef GAUXC_HAS_ONEDFT
        // A model file is sought in GAUXC_ONEDFT_MODEL_DIR, then as given, then in GauXC's model directories
        namespace fs = std::filesystem;
        const std::string model = functional_->onedft_model();
        const std::string user_dir = options_.get_str("GAUXC_ONEDFT_MODEL_DIR");
        std::vector<fs::path> candidates;
        if (!user_dir.empty()) candidates.push_back(fs::path(user_dir) / model);
        candidates.push_back(fs::path(model));
        candidates.push_back(fs::path(GAUXC_ONEDFT_MODEL_PATH_INSTALL) / model);
        candidates.push_back(fs::path(GAUXC_ONEDFT_MODEL_PATH) / model);
        for (const auto& candidate : candidates) {
            if (fs::is_regular_file(candidate)) {
                onedft_model_path_ = candidate.string();
                break;
            }
        }
        if (onedft_model_path_.empty()) {
            throw PSIEXCEPTION("GauXC: model file '" + model + "' for learned functional " + functional_->name() +
                               " not found in GAUXC_ONEDFT_MODEL_DIR (" + (user_dir.empty() ? "unset" : user_dir) +
                               ") nor in GauXC's model directory (" + GAUXC_ONEDFT_MODEL_PATH_INSTALL + ").");
        }

        // GauXC's OneDFT path takes its XC from the model, not from this functional, but the
        //   integrator factory requires one, so hand it a placeholder.
        auto gxc_func = std::make_shared<GauXC::functional_type>(ExchCXX::Backend::builtin, ExchCXX::Functional::PBE0,
                                                                 ExchCXX::Spin::Polarized);
        on_device([&] { integrator_ = integrator_factory.get_shared_instance(gxc_func, load_balancer); });
        return;
#else
        throw PSIEXCEPTION("GauXC: learned functional " + functional_->name() +
                           " requires a GauXC built with OneDFT support (gauxc_ENABLE_ONEDFT).");
#endif
    }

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
    if (is_onedft()) outfile->Printf("    OneDFT Model File      = %s\n", onedft_model_path_.c_str());
    outfile->Printf("\n");
    outfile->Printf("\n");

}

namespace {
/// Spin-summed and spin-difference AO densities, in GauXC's (CCA) shell ordering.
///   One D (RKS, alpha): Ds = 2 Da, Dz = 0. Two D (UKS): Ds = Da + Db, Dz = Da - Db.
std::pair<Eigen::MatrixXd, Eigen::MatrixXd> onedft_densities(const std::vector<SharedMatrix>& D_AO,
                                                             const BasisSet& primary) {
    Eigen::MatrixXd da = psi::linalg::eigen_map(*D_AO[0]);
    Eigen::MatrixXd ds, dz;
    if (D_AO.size() == 1) {
        ds = 2.0 * da;
        dz = Eigen::MatrixXd::Zero(da.rows(), da.cols());
    } else {
        Eigen::MatrixXd db = psi::linalg::eigen_map(*D_AO[1]);
        ds = da + db;
        dz = da - db;
    }
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary.has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(primary);
        ds = permuter * ds * permuter.transpose();
        dz = permuter * dz * permuter.transpose();
    }
#endif
    return {ds, dz};
}
}  // namespace

std::map<std::string, double> GauXCBase::compute_V_onedft(std::vector<SharedMatrix> ret) {
#ifdef GAUXC_HAS_ONEDFT
    timer_on(get_timer_name() + ": Form V");
    auto [eigen_ds, eigen_dz] = onedft_densities(D_AO_, *primary_);
    GauXC::OneDFTSettings settings;
    settings.model = onedft_model_path_;
    Eigen::MatrixXd v_s, v_z;
    double e_xc;
    gauxc_device::run(use_gpu_, "GAUXC_USE_GPU", device_desc_,
                      [&] { std::tie(e_xc, v_s, v_z) = integrator_->eval_exc_vxc_onedft(eigen_ds, eigen_dz, settings); });
    Eigen::MatrixXd v_a = v_s + v_z;
    Eigen::MatrixXd v_b = v_s - v_z;
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        v_a = permuter.transpose() * v_a * permuter;
        v_b = permuter.transpose() * v_b * permuter;
    }
#endif

    // RKS takes only the alpha potential, which equals the beta one for Dz = 0
    auto ao_a = psi::linalg::matrix_from_eigen(v_a);
    auto ao_b = psi::linalg::matrix_from_eigen(v_b);
    const Matrix* ao[2] = {&ao_a, &ao_b};
    for (size_t i = 0; i < ret.size(); i++) {
        if (AO2USO_) {
            ret[i]->apply_symmetry(*ao[i], *AO2USO_);
        } else {
            ret[i]->copy(*ao[i]);
        }
    }

    quad_values_["VV10"] = 0.0;
    quad_values_["FUNCTIONAL"] = e_xc;
    for (const auto* key : {"RHO_A", "RHO_AX", "RHO_AY", "RHO_AZ", "RHO_B", "RHO_BX", "RHO_BY", "RHO_BZ"})
        quad_values_[key] = 0.0;
    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
#else
    throw PSIEXCEPTION("GauXC: learned functionals require a GauXC built with OneDFT support (gauxc_ENABLE_ONEDFT).");
#endif
}

SharedMatrix GauXCBase::compute_gradient_onedft() {
#ifdef GAUXC_HAS_ONEDFT
    timer_on(get_timer_name() + ": Form gradient");
    auto [eigen_ds, eigen_dz] = onedft_densities(D_AO_, *primary_);
    GauXC::OneDFTSettings settings;
    settings.model = onedft_model_path_;
    std::vector<double> grad_xc;
    gauxc_device::run(use_gpu_, "GAUXC_USE_GPU", device_desc_,
                      [&] { grad_xc = integrator_->eval_exc_grad_onedft(eigen_ds, eigen_dz, settings); });

    int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    G->copy_from(grad_xc.data());

    quad_values_["FUNCTIONAL"] = 0.0;
    for (const auto* key : {"RHO_A", "RHO_AX", "RHO_AY", "RHO_AZ", "RHO_B", "RHO_BX", "RHO_BY", "RHO_BZ"})
        quad_values_[key] = 0.0;
    timer_off(get_timer_name() + ": Form gradient");
    return G;
#else
    throw PSIEXCEPTION("GauXC: learned functionals require a GauXC built with OneDFT support (gauxc_ENABLE_ONEDFT).");
#endif
}

std::map<std::string, double> GauRV::compute_V(std::vector<SharedMatrix> ret) {
    if (is_onedft()) return compute_V_onedft(ret);
    timer_on(get_timer_name() + ": Form V");
    Eigen::MatrixXd eigen_d = psi::linalg::eigen_map(*D_AO_[0]);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_d = permuter * eigen_d * permuter.transpose();
    }
#endif
    auto [e_xc, v_xc] = integrator_->eval_exc_vxc(eigen_d);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        v_xc = permuter.transpose() * v_xc * permuter;
    }
#endif

    // Set the result
    auto ao_result = psi::linalg::matrix_from_eigen(v_xc);
    if (AO2USO_) {
        (*ret[0]).apply_symmetry(ao_result, *AO2USO_);
    } else {
        (*ret[0]).copy(ao_result);
    }

    quad_values_["VV10"] = 0.0;
    quad_values_["FUNCTIONAL"] = e_xc;
    quad_values_["RHO_A"] = 0.0;
    quad_values_["RHO_AX"] = 0.0;
    quad_values_["RHO_AY"] = 0.0;
    quad_values_["RHO_AZ"] = 0.0;
    quad_values_["RHO_B"] = 0.0;
    quad_values_["RHO_BX"] = 0.0;
    quad_values_["RHO_BY"] = 0.0;
    quad_values_["RHO_BZ"] = 0.0;
    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
}

std::map<std::string, double> GauUV::compute_V(std::vector<SharedMatrix> ret) {
    if (is_onedft()) return compute_V_onedft(ret);
    timer_on(get_timer_name() + ": Form V");
    auto Ds = D_AO_[0]->clone();
    Ds->add(D_AO_[1]);
    auto Dz = D_AO_[0]->clone();
    Dz->subtract(D_AO_[1]);
    Eigen::MatrixXd eigen_ds = psi::linalg::eigen_map(*Ds);
    Eigen::MatrixXd eigen_dz = psi::linalg::eigen_map(*Dz);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_ds = permuter * eigen_ds * permuter.transpose();
        eigen_dz = permuter * eigen_dz * permuter.transpose();
    }
#endif
    auto [e_xc, v_s, v_z] = integrator_->eval_exc_vxc(eigen_ds, eigen_dz);
    auto v_a = static_cast<Eigen::MatrixXd>(v_s + v_z);
    auto v_b = static_cast<Eigen::MatrixXd>(v_s - v_z);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        v_a = permuter.transpose() * v_a * permuter;
        v_b = permuter.transpose() * v_b * permuter;
    }
#endif

    // Set the result
    auto ao_a = psi::linalg::matrix_from_eigen(v_a);
    auto ao_b = psi::linalg::matrix_from_eigen(v_b);
    if (AO2USO_) {
        ret[0]->apply_symmetry(ao_a, *AO2USO_);
        ret[1]->apply_symmetry(ao_b, *AO2USO_);
    } else {
        ret[0]->copy(ao_a);
        ret[1]->copy(ao_b);
    }

    quad_values_["VV10"] = 0.0;
    quad_values_["FUNCTIONAL"] = e_xc;
    quad_values_["RHO_A"] = 0.0;
    quad_values_["RHO_AX"] = 0.0;
    quad_values_["RHO_AY"] = 0.0;
    quad_values_["RHO_AZ"] = 0.0;
    quad_values_["RHO_B"] = 0.0;
    quad_values_["RHO_BX"] = 0.0;
    quad_values_["RHO_BY"] = 0.0;
    quad_values_["RHO_BZ"] = 0.0;

    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
}

SharedMatrix GauRV::compute_gradient() {
    if (is_onedft()) return compute_gradient_onedft();
    timer_on(get_timer_name() + ": Form gradient");
    Eigen::MatrixXd eigen_d = psi::linalg::eigen_map(*D_AO_[0]);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_d = permuter * eigen_d * permuter.transpose();
    }
#endif
    auto grad_xc = integrator_->eval_exc_grad(eigen_d);

    int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);

    G->copy_from(grad_xc.data());

    quad_values_["FUNCTIONAL"] = 0.0;
    quad_values_["RHO_A"] = 0.0;
    quad_values_["RHO_AX"] = 0.0;
    quad_values_["RHO_AY"] = 0.0;
    quad_values_["RHO_AZ"] = 0.0;
    quad_values_["RHO_B"] = 0.0;
    quad_values_["RHO_BX"] = 0.0;
    quad_values_["RHO_BY"] = 0.0;
    quad_values_["RHO_BZ"] = 0.0;

    timer_off(get_timer_name() + ": Form gradient");
    return G;
}

SharedMatrix GauUV::compute_gradient() {
    if (is_onedft()) return compute_gradient_onedft();
    timer_on(get_timer_name() + ": Form gradient");
    auto Ds = D_AO_[0]->clone();
    Ds->add(D_AO_[1]);
    auto Dz = D_AO_[0]->clone();
    Dz->subtract(D_AO_[1]);
    Eigen::MatrixXd eigen_ds = psi::linalg::eigen_map(*Ds);
    Eigen::MatrixXd eigen_dz = psi::linalg::eigen_map(*Dz);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_ds = permuter * eigen_ds * permuter.transpose();
        eigen_dz = permuter * eigen_dz * permuter.transpose();
    }
#endif
    auto grad_xc = integrator_->eval_exc_grad(eigen_ds, eigen_dz);

    int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);

    G->copy_from(grad_xc.data());

    quad_values_["FUNCTIONAL"] = 0.0;
    quad_values_["RHO_A"] = 0.0;
    quad_values_["RHO_AX"] = 0.0;
    quad_values_["RHO_AY"] = 0.0;
    quad_values_["RHO_AZ"] = 0.0;
    quad_values_["RHO_B"] = 0.0;
    quad_values_["RHO_BX"] = 0.0;
    quad_values_["RHO_BY"] = 0.0;
    quad_values_["RHO_BZ"] = 0.0;

    timer_off(get_timer_name() + ": Form gradient");
    return G;
}

void GauRV::compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    timer_on(get_timer_name() + ": Form Vx");

    // Validation
    if (D_AO_.size() != 1) {
        throw PSIEXCEPTION("Vx: RKS should have only one D Matrix");
    }
    if ((Dx.size() != ret.size())) {
        throw PSIEXCEPTION("Vx: RKS input and output sizes should be the same.");
    }
    if (Dx.size() == 0) {
        throw PSIEXCEPTION("Vx: Can't compute with matrix-vector prodcuts with no vectors.");
    }

    Eigen::MatrixXd eigen_d = psi::linalg::eigen_map(*D_AO_[0]);
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permuter;
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_d = permuter * eigen_d * permuter.transpose();
    }
#endif

    for (size_t i = 0; i < Dx.size(); i++) {
        SharedMatrix AO_TDMh;
        if (Dx[i]->nirrep() != 1) {
            AO_TDMh = std::make_shared<Matrix>("D AO temp", nbf_, nbf_);
            AO_TDMh->remove_symmetry(Dx[i], USO2AO_);
        } else {
            AO_TDMh = Dx[i]->clone();
        }
        AO_TDMh->hermitivitize();
        Eigen::MatrixXd eigen_dx = psi::linalg::eigen_map(*AO_TDMh);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
        if (primary_->has_puream()) {
            eigen_dx = permuter * eigen_dx * permuter.transpose();
        }
#endif

        auto vx = integrator_->eval_fxc_contraction(eigen_d, eigen_dx);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
        if (primary_->has_puream()) {
            vx = permuter.transpose() * vx * permuter;
        }
#endif
        // Set the result
        auto ao = psi::linalg::matrix_from_eigen(vx);
        if (ret[i]->nirrep() != 1) {
            (*ret[i]).apply_symmetry(ao, *AO2USO_);
        } else {
            (*ret[i]).copy(ao);
        }
        ret[i]->scale(0.5);
    }
    timer_off(get_timer_name() + ": Form Vx");
}

void GauUV::compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    timer_on(get_timer_name() + ": Form Vx");

    // Validation
    if (D_AO_.size() != 2) {
        throw PSIEXCEPTION("Vx: UKS should have only one D Matrix");
    }
    if ((Dx.size() != ret.size())) {
        throw PSIEXCEPTION("Vx: UKS input and output sizes should be the same.");
    }
    if (Dx.size() == 0) {
        throw PSIEXCEPTION("Vx: Can't compute with matrix-vector prodcuts with no vectors.");
    }
    if (Dx.size() % 2) {
        throw PSIEXCEPTION("Vx: Need an even number of pseudo-densities (alpha, beta pairs).");
    }
    auto num_pairs = Dx.size() / 2;

    auto Ds = D_AO_[0]->clone();
    Ds->add(D_AO_[1]);
    auto Dz = D_AO_[0]->clone();
    Dz->subtract(D_AO_[1]);
    Eigen::MatrixXd eigen_ds = psi::linalg::eigen_map(*Ds);
    Eigen::MatrixXd eigen_dz = psi::linalg::eigen_map(*Dz);
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permuter;
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        permuter = linalg::generate_permutation_to_cca(*primary_);
        eigen_ds = permuter * eigen_ds * permuter.transpose();
        eigen_dz = permuter * eigen_dz * permuter.transpose();
    }
#endif

    for (size_t i = 0; i < num_pairs; i++) {
        auto Ds = Dx[2*i]->clone();
        Ds->add(Dx[2*i+1]);
        auto Dz = Dx[2*i]->clone();
        Dz->subtract(Dx[2*i+1]);
        SharedMatrix AO_TDMhs;
        SharedMatrix AO_TDMhz;
        if (Ds->nirrep() != 1) {
            AO_TDMhs = std::make_shared<Matrix>("Ds AO temp", nbf_, nbf_);
            AO_TDMhs->remove_symmetry(Ds, USO2AO_);
            AO_TDMhz = std::make_shared<Matrix>("Dz AO temp", nbf_, nbf_);
            AO_TDMhz->remove_symmetry(Dz, USO2AO_);
        } else {
            AO_TDMhs = Ds;
            AO_TDMhz = Dz;
        }
        AO_TDMhs->hermitivitize();
        AO_TDMhz->hermitivitize();
        Eigen::MatrixXd eigen_dxs = psi::linalg::eigen_map(*AO_TDMhs);
        Eigen::MatrixXd eigen_dxz = psi::linalg::eigen_map(*AO_TDMhz);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
        if (primary_->has_puream()) {
            eigen_dxs = permuter * eigen_dxs * permuter.transpose();
            eigen_dxz = permuter * eigen_dxz * permuter.transpose();
        }
#endif
        auto [vxs, vxz] = integrator_->eval_fxc_contraction(eigen_ds, eigen_dz, eigen_dxs, eigen_dxz);
        auto vx_a = static_cast<Eigen::MatrixXd>(vxs + vxz);
        auto vx_b = static_cast<Eigen::MatrixXd>(vxs - vxz);
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
        if (primary_->has_puream()) {
            vx_a = permuter.transpose() * vx_a * permuter;
            vx_b = permuter.transpose() * vx_b * permuter;
        }
#endif

        // Set the result
        auto ao_a = psi::linalg::matrix_from_eigen(vx_a);
        auto ao_b = psi::linalg::matrix_from_eigen(vx_b);
        if (ret[2*i]->nirrep() != 1) {
            (*ret[2*i]).apply_symmetry(ao_a, *AO2USO_);
        } else {
            (*ret[2*i]).copy(ao_a);
        }
        if (ret[2*i+1]->nirrep() != 1) {
            (*ret[2*i+1]).apply_symmetry(ao_b, *AO2USO_);
        } else {
            (*ret[2*i+1]).copy(ao_b);
        }
    }
    timer_off(get_timer_name() + ": Form Vx");
}

} // namespace psi

#endif
