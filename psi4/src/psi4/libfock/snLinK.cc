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

#include "jk.h"
#include "SplitJK.h"
#include "gauxc_device.h"
#include "psi4/libqt/qt.h"
#include "psi4/libfock/cubature.h"
#include "psi4/libfock/points.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/electrostatic.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/matrix_eigen.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/pointgrp.h"
#include "psi4/libmints/integral.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/lib3index/dftensor.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/pybind11.h"

#include <algorithm>
#include <iostream>
#include <map>
#include <tuple>
#include <unordered_set>
#include <variant>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <libint2.hpp>

using namespace psi;
namespace py = pybind11;

namespace psi {

// ==> GauXC-specific functions go here <== //

#ifdef USING_gauxc

// creates maps for translating Psi4 option inputs to GauXC enums
std::tuple<
    std::unordered_map<std::string, GauXC::PruningScheme>, 
    std::unordered_map<std::string, GauXC::RadialQuad> 
> snLinK::generate_enum_mappings() {
    // generate map for grid pruning schemes 
    std::unordered_map<std::string, GauXC::PruningScheme> pruning_scheme_map; 
    pruning_scheme_map["ROBUST"] = GauXC::PruningScheme::Robust;
    pruning_scheme_map["TREUTLER"] = GauXC::PruningScheme::Treutler;
    pruning_scheme_map["NONE"] = GauXC::PruningScheme::Unpruned;

    // generate map for radial quadrature schemes 
    std::unordered_map<std::string, GauXC::RadialQuad> radial_scheme_map; 
    radial_scheme_map["TREUTLER"] = GauXC::RadialQuad::TreutlerAhlrichs;
    radial_scheme_map["MURA"] = GauXC::RadialQuad::MuraKnowles;
    // The Murray, Handy, Laming literature reference is mentioned in cubature.cc
    // with association to this keyword
    radial_scheme_map["EM"] = GauXC::RadialQuad::MurrayHandyLaming; 

    // we are done
    return std::make_tuple(pruning_scheme_map, radial_scheme_map);
}

// constructs a permutation matrix for converting matrices to and from GauXC's integral ordering standard 
Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> snLinK::generate_permutation_matrix(
    const std::shared_ptr<BasisSet> psi4_basisset) {

    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> permutation_matrix(psi4_basisset->nbf());

    // general array for how to reorder integrals
    // size by the basis, not gauxc_max_am_: GauXC's limit differs between host and device, and
    // every AM up to and including the basis maximum needs an entry
    const int max_am = psi4_basisset->max_am();
    std::vector<int> cca_integral_order(2*max_am + 1, 0);

    // p shells or larger
    size_t idx = 1;
    for (int l = 1; l <= max_am; idx += 2, ++l) {
        cca_integral_order[idx] = l;
        cca_integral_order[idx + 1] = -l;
    }

    // actually construct permutation matrix
    for (int ish = 0, ibf = 0; ish != psi4_basisset->nshell(); ++ish) {
        auto& sh = psi4_basisset->shell(ish);
        auto am = sh.am();
  
        auto ibf_base = ibf;
        for (int ishbf = 0; ishbf != 2*am + 1; ++ishbf, ++ibf) {
            permutation_matrix.indices()[ibf] = ibf_base + cca_integral_order[ishbf] + am;
        }
    }
   
    // we are done
    return permutation_matrix;
}

// converts a Psi4::Molecule object to a GauXC::Molecule object
GauXC::Molecule snLinK::psi4_to_gauxc_molecule(std::shared_ptr<Molecule> psi4_molecule) {
    GauXC::Molecule gauxc_molecule;

    for (size_t iatom = 0; iatom != psi4_molecule->natom(); ++iatom) {
        auto atomic_number = psi4_molecule->true_atomic_number(iatom);
        auto x_coord = psi4_molecule->x(iatom);
        auto y_coord = psi4_molecule->y(iatom);
        auto z_coord = psi4_molecule->z(iatom);
        
        gauxc_molecule.emplace_back(GauXC::AtomicNumber(atomic_number), x_coord, y_coord, z_coord);
    }

    return gauxc_molecule;
}

// converts a Psi4::BasisSet object to a GauXC::BasisSet object
template <typename T>
GauXC::BasisSet<T> snLinK::psi4_to_gauxc_basisset(std::shared_ptr<BasisSet> psi4_basisset, double basis_tol, bool force_cartesian) {
    using prim_array = typename GauXC::Shell<T>::prim_array;
    using cart_array = typename GauXC::Shell<T>::cart_array;

    GauXC::BasisSet<T> gauxc_basisset(psi4_basisset->nshell());
 
    for (size_t ishell = 0; ishell != psi4_basisset->nshell(); ++ishell) {
        auto psi4_shell = psi4_basisset->shell(ishell);
       
        const auto nprim = GauXC::PrimSize(psi4_shell.nprimitive());
        prim_array alpha; 
        prim_array coeff;

        for (size_t iprim = 0; iprim != psi4_shell.nprimitive(); ++iprim) {
            alpha.at(iprim) = psi4_shell.exp(iprim);
            coeff.at(iprim) = psi4_shell.coef(iprim);
        }

        auto psi4_shell_center = psi4_shell.center();
        cart_array center = { psi4_shell_center[0], psi4_shell_center[1], psi4_shell_center[2] };

        gauxc_basisset[ishell] = GauXC::Shell(
            nprim,
            GauXC::AngularMomentum(psi4_shell.am()), 
            (force_cartesian ? GauXC::SphericalType(false) : GauXC::SphericalType( !(psi4_shell.is_cartesian()) ) ),
            alpha,
            coeff,
            center,
            false // do not normalize shell via GauXC; it is normalized via Psi4
        );
    }
    
    for (auto& sh : gauxc_basisset) {
        sh.set_shell_tolerance(basis_tol); 
    }

    return gauxc_basisset;
}

#endif 

// ==> SplitJK-inherited functions go here <== //

snLinK::snLinK(std::shared_ptr<BasisSet> primary, Options& options) : SplitJK(primary, options) {

#ifdef USING_gauxc
    timer_on("snLinK: Setup");
    
    // => Part #1: Options Processing <= //
    timer_on("snLinK: Options Processing");

    // validate GPU memory percentage
    const int gpu_mem = options_.get_int("SNLINK_GPU_MEM");
    if (gpu_mem < 1 || gpu_mem > 100) {
        throw PSIEXCEPTION("Invalid input for option SNLINK_GPU_MEM (" + std::to_string(gpu_mem) +
                           "). SNLINK_GPU_MEM is the percentage of available GPU memory to allocate "
                           "to snLinK and must be between 1 and 100.");
    }

    // set a few Psi4-specific parameters
    incfock_iter_ = false;
  
    basis_tol_ = options.get_double("SNLINK_BASIS_TOLERANCE");

    pruning_scheme_ = options_.get_str("SNLINK_PRUNING_SCHEME");
    radial_scheme_ = options_.get_str("SNLINK_RADIAL_SCHEME");
 
#if psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_STANDARD
    is_cca_ = true;
#elif psi4_SHGSHELL_ORDERING == LIBINT_SHGSHELL_ORDERING_GAUSSIAN
    is_cca_ = false;
#else
    #error "unknown value of macro psi4_SHGSHELL_ORDERING"
#endif

    format_ = Eigen::IOFormat(4, 0, ", ", "\n", "[", "]");
    
    // create mappings for GauXC pruning and radial scheme enums
    auto [ pruning_scheme_map, radial_scheme_map ] = generate_enum_mappings();

    // define runtime environment and execution space
    use_gpu_ = options_.get_bool("SNLINK_USE_GPU"); 
    device_desc_ = use_gpu_ ? gauxc_device::check("SNLINK_USE_GPU") : std::string();
    // Device setup and the first kernel launches happen below; run them so failures get explained
    auto on_device = [this](auto&& step) { return gauxc_device::run(use_gpu_, "SNLINK_USE_GPU", device_desc_, step); };
    auto ex = use_gpu_ ? GauXC::ExecutionSpace::Device : GauXC::ExecutionSpace::Host;  

    std::unique_ptr<GauXC::RuntimeEnvironment> rt = nullptr; 
#ifdef GAUXC_HAS_DEVICE 
    if (use_gpu_) {
        on_device([&] {
            rt = std::make_unique<GauXC::DeviceRuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD,) 0.01*gpu_mem);
        });
    } else { 
        rt = std::make_unique<GauXC::RuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD) );
    }
#else
        rt = std::make_unique<GauXC::RuntimeEnvironment>( GAUXC_MPI_CODE(MPI_COMM_WORLD) );
#endif

    // get maximum supported AM for this GauXC instance
    gauxc_max_am_ = GauXC::gauxc_max_am(ex, GauXC::SupportedAlg::SNLINK);

    // basis set shouldn't have higher AM shells than GauXC instance supports 
    if (primary_->max_am() > gauxc_max_am_) {
        std::string error_message = "Selected basis set has higher-AM shells (Max AM = "; 
        error_message += std::to_string(primary_->max_am());
        error_message += ") than supported by current GauXC instance (Max AM = ";
        error_message += std::to_string(gauxc_max_am_);
        error_message += ")!\n";
        error_message += "Either reduce the size of your basis set, or use a GauXC install with a higher supported AM.";

        throw PSIEXCEPTION(error_message);
    }

    // cross-check supported L2 and GauXC AMs
    // yoinking L2 AM from psi4/driver/p4util/util.py's libint2_configuration() function 
    auto p4util = py::module::import("psi4").attr("p4util"); // from psi4 import p4util
    auto libint2_configuration = p4util.attr("libint2_configuration")(); // p4util.libint2_configuration
    int l2_max_am = libint2_configuration["eri"][py::int_(0)].cast<int>();

    if (l2_max_am < gauxc_max_am_) {
        std::string error_message = "Libint2 (Max AM = "; 
        error_message += std::to_string(l2_max_am);
        error_message += ") and GauXC (Max AM = ";
        error_message += std::to_string(gauxc_max_am_);
        error_message += ") do not have compatible AM support!\n";
        error_message += "Adjust your Psi4 build dependencies so that Libint2 max AM >= GauXC max AM.";

        throw PSIEXCEPTION(error_message);
    }

    // set whether we force use of cartesian coordinates or not
    // this is required for GPU execution when using spherical harmonic basis sets
    auto force_cartesian = options_.get_bool("SNLINK_FORCE_CARTESIAN"); 
    if (use_gpu_ && !force_cartesian && primary_->has_puream()) {
        outfile->Printf("    INFO: GPU snLinK must be executed with SNLINK_FORCE_CARTESIAN=true when using spherical harmonic basis sets!\n");  
        outfile->Printf("    Enabling forced spherical-to-Cartesian transform...\n\n");  
        force_cartesian = true; 
    } else if (force_cartesian && !(primary_->has_puream())) {
        outfile->Printf("    INFO: SNLINK_FORCE_CARTESIAN=true has no effect when using Cartesian basis sets!\n");  
        //outfile->Printf("    Enabling forced spherical-to-Cartesian transform...\n\n");  
        force_cartesian = false; 
    }

    // create ERI ordering permutation matrix to handle integral ordering
    if (!is_cca_ && primary_->has_puream()) {
        permutation_matrix_ = std::make_optional<Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic> >(
            generate_permutation_matrix(primary_)
        );
    } else {
        permutation_matrix_ = std::nullopt;
    }

    // create matrix for spherical-to-cartesian matrix transformations
    if (force_cartesian && primary_->has_puream()) {
        MintsHelper helper(primary_, options_, 0);
        cartao_to_ao_matrix_ = helper.cartao_to_ao_transform();

        // SNLINK_FORCE_CARTESIAN only works with C1 symmetry currently
        // TODO: Fix this!
        if (cartao_to_ao_matrix_->nirrep() != 1) {
            auto point_group = primary_->molecule()->point_group();
            std::string message = "SNLINK_FORCE_CARTESIAN only works with C1 symmetry! ";
            message += "Current molecular point group is ";
            message += point_group->symbol();   

            throw PSIEXCEPTION(message);
        }

        // if needed, we also need to transform the Spherical part of the permutation matrix itself
        // For whatever reason, psi4_to_eigen_map doesnt seem to work specifically in the constructor
        // this is the work-around 
        if (permutation_matrix_.has_value()) { 
            auto permutation_dense = permutation_matrix_.value().toDenseMatrix();
            auto sph_to_cart_permute = std::make_shared<Matrix>(permutation_dense.rows(), permutation_dense.cols());
            
            auto ptr = sph_to_cart_permute->pointer();
            for (int irow = 0; irow != permutation_dense.rows(); ++irow) {
                for (int icol = 0; icol != permutation_dense.cols(); ++icol) {  
                    ptr[irow][icol] = permutation_dense(irow, icol);
                } 
            }
            cartao_to_ao_matrix_ = linalg::doublet(sph_to_cart_permute, cartao_to_ao_matrix_->to_block_sharedmatrix());
        }
    } else {
        cartao_to_ao_matrix_ = nullptr;
    }
    timer_off("snLinK: Options Processing");
    
    // => Part #2: Construct GauXC Factories <= //
    timer_on("snLinK: Construct GauXC Factories");
    
    // construct load balancer and molecular weights factory factories
    const std::string load_balancer_kernel = options_.get_str("SNLINK_LOAD_BALANCER_KERNEL"); 
    gauxc_load_balancer_factory_ = std::make_unique<GauXC::LoadBalancerFactory>(ex, load_balancer_kernel);

    const std::string mol_weights_kernel = options_.get_str("SNLINK_MOL_WEIGHTS_KERNEL");
    gauxc_mol_weights_factory_ = std::make_unique<GauXC::MolecularWeightsFactory>(ex, mol_weights_kernel, GauXC::MolecularWeightsSettings{});

    // set integrator ERI screening options 
    bool do_no_screen = options.get_str("SCREENING") == "NONE";
    integrator_settings_.screen_ek = (do_no_screen || cutoff_ == 0.0) ? false : true;

    auto ints_tol = options.get_double("SNLINK_INTS_TOLERANCE");
    integrator_settings_.energy_tol = ints_tol; 
    integrator_settings_.k_tol = ints_tol;

    // set other integrator options
    const std::string integrator_input_type = "Replicated";
    const std::string integrator_kernel = options_.get_str("SNLINK_INTEGRATOR_KERNEL");  
    const std::string reduction_kernel = options_.get_str("SNLINK_REDUCTION_KERNEL");  
    const std::string lwd_kernel = options_.get_str("SNLINK_LWD_KERNEL");  

    // construct integrator factory 
    integrator_factory_ = std::make_unique<GauXC::XCIntegratorFactory<matrix_type> >(ex, integrator_input_type, integrator_kernel, lwd_kernel, reduction_kernel);
 
    timer_off("snLinK: Construct GauXC Factories");
    
    // => Part #3: Construct GauXC Integrator <= //
    timer_on("snLinK: Construct GauXC Integrator");

    radial_points_ = options_.get_int("SNLINK_RADIAL_POINTS");
    spherical_points_ = options_.get_int("SNLINK_SPHERICAL_POINTS");

    // convert Psi4 fundamental quantities to GauXC 
    auto gauxc_mol = psi4_to_gauxc_molecule(primary_->molecule());
    auto gauxc_primary = psi4_to_gauxc_basisset<double>(primary_, basis_tol_, force_cartesian);

    // create snLinK grid for GauXC
    auto grid_batch_size = options_.get_int("SNLINK_GRID_BATCH_SIZE");
    auto use_debug_grid = options_.get_bool("SNLINK_USE_DEBUG_GRID");

    auto gauxc_grid = !use_debug_grid ? GauXC::MolGridFactory::create_default_molgrid(
        gauxc_mol, 
        pruning_scheme_map[pruning_scheme_],
        GauXC::BatchSize(grid_batch_size), 
        radial_scheme_map[radial_scheme_], 
        GauXC::RadialSize(radial_points_),
        GauXC::AngularSize(spherical_points_)
    ) :
    GauXC::MolGridFactory::create_default_molgrid(
        gauxc_mol, 
        pruning_scheme_map[pruning_scheme_],
        GauXC::BatchSize(grid_batch_size), 
        radial_scheme_map[radial_scheme_], 
        GauXC::AtomicGridSizeDefault::UltraFineGrid
    );
   
    // construct load balancer
    //const size_t quad_pad_value = 1;
    //auto gauxc_load_balancer = gauxc_load_balancer_factory_->get_instance(*rt, gauxc_mol, gauxc_grid, gauxc_primary, quad_pad_value);
    auto gauxc_load_balancer = on_device([&] {
        auto load_balancer = gauxc_load_balancer_factory_->get_instance(*rt, gauxc_mol, gauxc_grid, gauxc_primary);

        // construct weights module
        auto gauxc_mol_weights = gauxc_mol_weights_factory_->get_instance();

        // apply partition weights
        gauxc_mol_weights.modify_weights(load_balancer);
        return load_balancer;
    });

    // construct dummy functional
    // note that the snLinK used by the eventually-called eval_exx function is agnostic to the input functional!
    const std::string dummy_func_str = "B3LYP";

    // technically, spin polarization is irrelevant here
    // but lets be clear about it anyway 
    std::array<std::string, 3> spin_polarized_refs = { "UHF", "ROHF", "UKS" };
    bool is_spin_polarized = std::any_of(
      spin_polarized_refs.cbegin(),
      spin_polarized_refs.cend(),
      [&](std::string spin_polarized_ref) { return options_.get_str("REFERENCE") == spin_polarized_ref; }
    );
 
    auto spin = is_spin_polarized ? ExchCXX::Spin::Polarized : ExchCXX::Spin::Unpolarized;
    
    ExchCXX::Functional dummy_func_key = ExchCXX::functional_map.value(dummy_func_str);
    ExchCXX::XCFunctional dummy_func = { ExchCXX::Backend::builtin, dummy_func_key, spin };  

    // construct integrator (on the GPU this builds GauXC's device work driver and buffers)
    integrator_ = on_device([&] { return integrator_factory_->get_shared_instance(dummy_func, gauxc_load_balancer); });
 
    timer_off("snLinK: Construct GauXC Integrator");
    
    timer_off("snLinK: Setup");

#else
    throw PSIEXCEPTION("snLinK was requested in SCF_TYPE, but GauXC is not installed! Please recompile Psi4 with ENABLE_gauxc=ON.");
#endif
}

snLinK::~snLinK() {}

void snLinK::print_header() const {

#ifdef USING_gauxc
    if (print_) {
        outfile->Printf("\n");
        outfile->Printf("  ==> snLinK: GauXC Semi-Numerical Linear Exchange K <==\n\n");
        
        outfile->Printf("    K Execution Space: %s\n", (use_gpu_) ? "Device (GPU)" : "Host (CPU)");
        if (use_gpu_ && !device_desc_.empty()) outfile->Printf("    K GPU Device: %s\n", device_desc_.c_str());
        outfile->Printf("    K Grid Radial Points: %i\n", radial_points_);
        outfile->Printf("    K Grid Spherical/Angular Points: %i\n\n", spherical_points_);
        outfile->Printf("    K Screening?:     %s\n", (integrator_settings_.screen_ek) ? "Yes" : "No");
        outfile->Printf("    K Ints Cutoff:     %11.0E\n", integrator_settings_.energy_tol);
        outfile->Printf("    K Basis Cutoff:     %11.0E\n", basis_tol_);
        if (debug_) {
            outfile->Printf("\n");    
            outfile->Printf("    (Debug) K Grid Pruning Scheme:     %s\n", pruning_scheme_.c_str());
            outfile->Printf("    (Debug) K Radial Quadrature Scheme:     %s\n", radial_scheme_.c_str());
            outfile->Printf("    (Debug) K Grid Batch Size:     %i\n\n", options_.get_int("SNLINK_GRID_BATCH_SIZE"));
            
            outfile->Printf("    (Debug) K Load Balancer Kernel:     %s\n", options_.get_str("SNLINK_LOAD_BALANCER_KERNEL").c_str());
            outfile->Printf("    (Debug) K Mol. Weights Kernel:     %s\n\n", options_.get_str("SNLINK_MOL_WEIGHTS_KERNEL").c_str());
            
            outfile->Printf("    (Debug) K Integrator Type:     %s\n", "Replicated");
            outfile->Printf("    (Debug) K Integrator Kernel:     %s\n", options_.get_str("SNLINK_INTEGRATOR_KERNEL").c_str());
            outfile->Printf("    (Debug) K Reduction Kernel:     %s\n", options_.get_str("SNLINK_REDUCTION_KERNEL").c_str());
            outfile->Printf("    (Debug) K LWD Kernel:     %s\n\n", options_.get_str("SNLINK_LWD_KERNEL").c_str());
        }
    }
#endif

    return;
}

// build the K matrix using Ochsenfeld's sn-LinK algorithm
// Implementation is provided by the external GauXC library 
void snLinK::build_G_component(std::vector<std::shared_ptr<Matrix>>& D, std::vector<std::shared_ptr<Matrix>>& K,
    std::vector<std::shared_ptr<TwoBodyAOInt> >& eri_computers) {

#ifdef USING_gauxc
    // we need to know if we are using a spherical harmonic basis
    // much of the behavior here is influenced by this
    auto do_reorder = permutation_matrix_.has_value(); 
    auto force_cartesian = (cartao_to_ao_matrix_ != nullptr);

    // compute K for density Di using GauXC
    for (int iD = 0; iD != D.size(); ++iD) {
        timer_on("snLinK: Transform D");

        auto Did_eigen = linalg::eigen_map(*D[iD]);
        auto Kid_eigen = linalg::eigen_map(*K[iD]);
       
        // need to reorder Psi4 density matrix to CCA ordering if in spherical harmonics
        if (do_reorder) {
            auto permutation_matrix_val = permutation_matrix_.value();
            auto D_eigen_permute = linalg::eigen_map(*D[iD]);
            D_eigen_permute = permutation_matrix_val * D_eigen_permute * permutation_matrix_val.transpose();
        }
            
        // map Psi4 density matrix to Eigen matrix map
        // also need to transform D to cartesian coordinates if requested/required
        SharedMatrix D_buffer = nullptr; 
        if (force_cartesian) {
            D_buffer = std::make_shared<Matrix>();
            D_buffer->transform(D[iD], cartao_to_ao_matrix_);
        } else {
            D_buffer = D[iD];
        }
        auto D_buffer_eigen = linalg::eigen_map(*D_buffer);
        
        timer_off("snLinK: Transform D");
        
        timer_on("snLinK: Transform K");
        
        // need to reorder Psi4 exchange matrix to CCA ordering if in spherical harmonics
        if (do_reorder) { 
            auto permutation_matrix_val = permutation_matrix_.value();
            auto K_eigen_permute = linalg::eigen_map(*K[iD]);
            K_eigen_permute = permutation_matrix_val * K_eigen_permute * permutation_matrix_val.transpose();
        }
            
        // map Psi4 exchange matrix buffer to Eigen matrix map
        // also need to transform D to cartesian coordinates if requested/required
        SharedMatrix K_buffer = nullptr; 
        if (force_cartesian) { 
            K_buffer = std::make_shared<Matrix>();
            K_buffer->transform(K[iD], cartao_to_ao_matrix_);
        } else {
            K_buffer = K[iD];
        }
        auto K_buffer_eigen = linalg::eigen_map(*K_buffer);
        
        timer_off("snLinK: Transform K");
        
        timer_on("snLinK: Execute integrator");
        // GauXC's sn-LinK kernels and cuBLAS calls launch here, so explain GPU failures
        auto eval_exx = [&] {
            return gauxc_device::run(use_gpu_, "SNLINK_USE_GPU", device_desc_,
                                     [&] { return integrator_->eval_exx(D_buffer_eigen, integrator_settings_); });
        };
        // compute delta K if incfock iteration... 
        if (incfock_iter_) { 
            // K buffer (i.e., delta K) must be back-transformed and added to Psi4 K separately if cartesian transformation is forced...
            if (force_cartesian) {
                K_buffer_eigen = eval_exx();
                //K_buffer_eigen = K_buffer_eigen; 
                K_buffer->back_transform(cartao_to_ao_matrix_);
                K[iD]->add(K_buffer);
            // ... otherwise the computation and addition can be bundled together 
            } else {
                K_buffer_eigen += eval_exx();
                //K_buffer_eigen += K_buffer_eigen; 
            }

        // ... else compute full K 
        } else {
            K_buffer_eigen = eval_exx();        
            //K_buffer_eigen = K_buffer_eigen; 
            if (force_cartesian) {
                K[iD]->back_transform(K_buffer, cartao_to_ao_matrix_);
            }
        }
        timer_off("snLinK: Execute integrator");

        // now we need to reverse the CCA reordering previously performed
        timer_on("snLinK: Back-transform D and K");
        if (do_reorder) {
            auto permutation_matrix_val = permutation_matrix_.value();
            auto D_eigen_permute = linalg::eigen_map(*D[iD]);
            D_eigen_permute = permutation_matrix_val.transpose() * D_eigen_permute * permutation_matrix_val; 

            auto K_eigen_permute = linalg::eigen_map(*K[iD]);
            K_eigen_permute = permutation_matrix_val.transpose() * K_eigen_permute * permutation_matrix_val; 
        }
        timer_off("snLinK: Back-transform D and K");
    }
#endif

    return;
}

}  // namespace psi
