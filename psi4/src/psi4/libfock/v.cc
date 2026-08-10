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

#include "v.h"
#include "cubature.h"
#include "points.h"
#include "dft_integrators.h"
#include "sap.h"

#include "psi4/libfunctional/LibXCfunctional.h"
#include "psi4/libfunctional/functional.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/petitelist.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"

#include <cstdlib>
#include <numeric>
#include <sstream>
#include <string>
#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef USING_BrianQC

#include <use_brian_wrapper.h>
#include <brian_macros.h>
#include <brian_common.h>
#include <brian_scf.h>

extern void checkBrian();
extern BrianCookie brianCookie;
extern bool brianEnable;
extern bool brianEnableDFT;

struct brianGrid {
    std::vector<brianInt> atomBlockCounts;
    std::vector<brianInt> atomBlockOffsets;

    std::vector<brianInt> blockRadialCounts;
    std::vector<brianInt> blockRadialOffsets;
    std::vector<double> radialCoordinates;
    std::vector<double> radialWeights;

    std::vector<brianInt> blockAngularCounts;
    std::vector<brianInt> blockAngularOffsets;
    std::vector<double> angularCoordinates;
    std::vector<double> angularWeights;

    std::vector<double> atomRotationMatrices;
};

extern bool brianBuildingNLCGrid;

#endif

namespace psi {

VBase::VBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options)
    : options_(options), primary_(primary), functional_(functional) {
    common_init();
}
VBase::~VBase() {}
void VBase::common_init() {
    print_ = options_.get_int("PRINT");
    debug_ = options_.get_int("DEBUG");
    if (options_["DFT_V2_RHO_CUTOFF"].has_changed()) {
        v2_rho_cutoff_ = options_.get_double("DFT_V2_RHO_CUTOFF");
        if (v2_rho_cutoff_ > functional_->density_tolerance()) {
            throw PSIEXCEPTION("DFT_V2_RHO_CUTOFF must never exceed DFT_DENSITY_TOLERANCE.");
        }
    } else {
        v2_rho_cutoff_ = functional_->density_tolerance();
    }
    vv10_rho_cutoff_ = options_.get_double("DFT_VV10_RHO_CUTOFF");
    grid_response_ = options_.get_bool("DFT_GRID_RESPONSE");
    grac_initialized_ = false;
    cache_map_deriv_ = -1;
    num_threads_ = 1;
#ifdef _OPENMP
    num_threads_ = omp_get_max_threads();
#endif
}
std::shared_ptr<VBase> VBase::build_V(std::shared_ptr<BasisSet> primary, std::shared_ptr<SuperFunctional> functional,
                                      Options& options, const std::string& type) {
    std::shared_ptr<VBase> v;
    if (type == "RV") {
        if (!functional->is_unpolarized()) {
            throw PSIEXCEPTION("Passed in functional was polarized for RV reference.");
        }
        v = std::make_shared<RV>(functional, primary, options);
    } else if (type == "UV") {
        if (functional->is_unpolarized()) {
            throw PSIEXCEPTION("Passed in functional was unpolarized for UV reference.");
        }
        v = std::make_shared<UV>(functional, primary, options);
    } else if (type == "SAP") {
        v = std::make_shared<SAP>(functional, primary, options);
    } else {
        throw PSIEXCEPTION("V: V type is not recognized");
    }

    return v;
}
void VBase::set_D(std::vector<SharedMatrix> Dvec) {
    if (Dvec.size() > 2) {
        throw PSIEXCEPTION("VBase::set_D: Can only set up to two D vectors.");
    }

    // Build AO2USO matrix, if needed
    if (!AO2USO_ && (Dvec[0]->nirrep() != 1)) {
        auto integral = std::make_shared<IntegralFactory>(primary_);
        PetiteList pet(primary_, integral);
        AO2USO_ = SharedMatrix(pet.aotoso());
        USO2AO_ = AO2USO_->transpose();
    }

    if (AO2USO_) {
        nbf_ = AO2USO_->rowspi()[0];
    } else {
        nbf_ = Dvec[0]->rowspi()[0];
    }

    // Allocate the densities
    if (D_AO_.size() != Dvec.size()) {
        D_AO_.clear();
        for (size_t i = 0; i < Dvec.size(); i++) {
            D_AO_.push_back(std::make_shared<Matrix>("D AO temp", nbf_, nbf_));
        }
    }

    // Copy over the AO
    for (size_t i = 0; i < Dvec.size(); i++) {
        if (Dvec[i]->nirrep() != 1) {
            D_AO_[i]->remove_symmetry(Dvec[i], USO2AO_);
        } else {
            D_AO_[i]->copy(Dvec[i]);
        }
    }
}
void VBase::initialize() {
    timer_on("V: Grid");
    grid_ = std::make_shared<DFTGrid>(primary_->molecule(), primary_, options_);
    timer_off("V: Grid");

    for (size_t i = 0; i < num_threads_; i++) {
        // Need a functional worker per thread
        functional_workers_.push_back(functional_->build_worker());
    }
    
#ifdef USING_BrianQC
    if (brianEnable and brianEnableDFT)
    {
        static const std::map<std::string, brianInt> functionalIDMap = {
            {"XC_GGA_X_AIRY", BRIAN_FUNCTIONAL_GGA_AIRY_X},
            {"XC_GGA_X_AK13", BRIAN_FUNCTIONAL_GGA_AK13_X},
            {"XC_GGA_C_AM05", BRIAN_FUNCTIONAL_GGA_AM05_C},
            {"XC_GGA_X_AM05", BRIAN_FUNCTIONAL_GGA_AM05_X},
            {"XC_GGA_C_APBE", BRIAN_FUNCTIONAL_GGA_APBE_C},
            {"XC_GGA_X_APBE", BRIAN_FUNCTIONAL_GGA_APBE_X},
            {"XC_GGA_X_B86_MGC", BRIAN_FUNCTIONAL_GGA_B86_MGC_X},
            {"XC_GGA_X_B86_R", BRIAN_FUNCTIONAL_GGA_B86_R_X},
            {"XC_GGA_X_B86", BRIAN_FUNCTIONAL_GGA_B86_X},
            {"XC_GGA_X_B88M", BRIAN_FUNCTIONAL_GGA_B88M_X},
            {"XC_GGA_X_B88", BRIAN_FUNCTIONAL_GGA_B88_X},
            {"XC_GGA_XC_B97_D", BRIAN_FUNCTIONAL_GGA_B97_D3_XC},
            {"XC_GGA_XC_B97_D", BRIAN_FUNCTIONAL_GGA_B97_D_XC},
            {"XC_GGA_XC_B97_GGA1", BRIAN_FUNCTIONAL_GGA_B97_GGA1_XC},
            {"XC_GGA_X_BAYESIAN", BRIAN_FUNCTIONAL_GGA_BAYESIAN_X},
            {"XC_GGA_C_BCGP", BRIAN_FUNCTIONAL_GGA_BCGP_C},
            {"XC_GGA_X_BCGP", BRIAN_FUNCTIONAL_GGA_BCGP_X},
            {"XC_GGA_X_BEEFVDW", BRIAN_FUNCTIONAL_GGA_BEEFVDW_X},
            {"XC_GGA_XC_BEEFVDW", BRIAN_FUNCTIONAL_GGA_BEEFVDW_XC},
            {"XC_GGA_C_BMK", BRIAN_FUNCTIONAL_GGA_BMK_C},
            {"XC_GGA_X_BPCCAC", BRIAN_FUNCTIONAL_GGA_BPCCAC_X},
            {"XC_GGA_X_C09X", BRIAN_FUNCTIONAL_GGA_C09X_X},
            {"XC_GGA_X_CAP", BRIAN_FUNCTIONAL_GGA_CAP_X},
            {"XC_GGA_X_CHACHIYO", BRIAN_FUNCTIONAL_GGA_CHACHIYO_X},
            {"XC_GGA_C_CS1", BRIAN_FUNCTIONAL_GGA_CS1_C},
            {"XC_GGA_X_DK87_R1", BRIAN_FUNCTIONAL_GGA_DK87_R1_X},
            {"XC_GGA_X_DK87_R2", BRIAN_FUNCTIONAL_GGA_DK87_R2_X},
            {"XC_GGA_X_EB88", BRIAN_FUNCTIONAL_GGA_EB88_X},
            {"XC_GGA_XC_EDF1", BRIAN_FUNCTIONAL_GGA_EDF1_XC},
            {"XC_GGA_X_EV93", BRIAN_FUNCTIONAL_GGA_EV93_X},
            {"XC_GGA_X_FT97_A", BRIAN_FUNCTIONAL_GGA_FT97_A_X},
            {"XC_GGA_X_FT97_B", BRIAN_FUNCTIONAL_GGA_FT97_B_X},
            {"XC_GGA_C_FT97", BRIAN_FUNCTIONAL_GGA_FT97_C},
            {"XC_GGA_X_G96", BRIAN_FUNCTIONAL_GGA_G96_X},
            {"XC_GGA_X_GAM", BRIAN_FUNCTIONAL_GGA_GAM_X},
            {"XC_GGA_C_GAPC", BRIAN_FUNCTIONAL_GGA_GAPC_C},
            {"XC_GGA_C_GAPLOC", BRIAN_FUNCTIONAL_GGA_GAPLOC_C},
            {"XC_GGA_X_GG99", BRIAN_FUNCTIONAL_GGA_GG99_X},
            {"XC_GGA_XC_HCTH_120", BRIAN_FUNCTIONAL_GGA_HCTH_120_XC},
            {"XC_GGA_XC_HCTH_147", BRIAN_FUNCTIONAL_GGA_HCTH_147_XC},
            {"XC_GGA_XC_HCTH_407P", BRIAN_FUNCTIONAL_GGA_HCTH_407P_XC},
            {"XC_GGA_XC_HCTH_407", BRIAN_FUNCTIONAL_GGA_HCTH_407_XC},
            {"XC_GGA_XC_HCTH_93", BRIAN_FUNCTIONAL_GGA_HCTH_93_XC},
            {"XC_GGA_C_HCTH_A", BRIAN_FUNCTIONAL_GGA_HCTH_A_C},
            {"XC_GGA_X_HCTH_A", BRIAN_FUNCTIONAL_GGA_HCTH_A_X},
            {"XC_GGA_XC_HCTH_P14", BRIAN_FUNCTIONAL_GGA_HCTH_P14_XC},
            {"XC_GGA_XC_HCTH_P76", BRIAN_FUNCTIONAL_GGA_HCTH_P76_XC},
            {"XC_GGA_X_HERMAN", BRIAN_FUNCTIONAL_GGA_HERMAN_X},
            {"XC_GGA_X_HJS_B88_V2", BRIAN_FUNCTIONAL_GGA_HJS_B88_V2_X},
            {"XC_GGA_X_HJS_B88", BRIAN_FUNCTIONAL_GGA_HJS_B88_X},
            {"XC_GGA_X_HJS_B97X", BRIAN_FUNCTIONAL_GGA_HJS_B97X_X},
            {"XC_GGA_X_HJS_PBE_SOL", BRIAN_FUNCTIONAL_GGA_HJS_PBE_SOL_X},
            {"XC_GGA_X_HJS_PBE", BRIAN_FUNCTIONAL_GGA_HJS_PBE_X},
            {"XC_GGA_XC_HLE16", BRIAN_FUNCTIONAL_GGA_HLE16_XC},
            {"XC_GGA_X_HTBS", BRIAN_FUNCTIONAL_GGA_HTBS_X},
            {"XC_GGA_C_HYB_TAU_HCTH", BRIAN_FUNCTIONAL_GGA_HYB_TAU_HCTH_C},
            {"XC_GGA_X_ITYH", BRIAN_FUNCTIONAL_GGA_ITYH_X},
            {"XC_GGA_X_KGG99", BRIAN_FUNCTIONAL_GGA_KGG99_X},
            {"XC_GGA_X_KT1", BRIAN_FUNCTIONAL_GGA_KT1_X},
            {"XC_GGA_XC_KT1", BRIAN_FUNCTIONAL_GGA_KT1_XC},
            {"XC_GGA_XC_KT2", BRIAN_FUNCTIONAL_GGA_KT2_XC},
            {"XC_GGA_X_LAG", BRIAN_FUNCTIONAL_GGA_LAG_X},
            {"XC_GGA_X_LAMBDA_CH_N", BRIAN_FUNCTIONAL_GGA_LAMBDA_CH_N_X},
            {"XC_GGA_X_LAMBDA_LO_N", BRIAN_FUNCTIONAL_GGA_LAMBDA_LO_N_X},
            {"XC_GGA_X_LAMBDA_OC2_N", BRIAN_FUNCTIONAL_GGA_LAMBDA_OC2_N_X},
            {"XC_GGA_X_LBM", BRIAN_FUNCTIONAL_GGA_LBM_X},
            {"XC_GGA_X_LB", BRIAN_FUNCTIONAL_GGA_LB_X},
            {"XC_GGA_X_LG93", BRIAN_FUNCTIONAL_GGA_LG93_X},
            {"XC_GGA_C_LM", BRIAN_FUNCTIONAL_GGA_LM_C},
            {"XC_GGA_X_LV_RPW86", BRIAN_FUNCTIONAL_GGA_LV_RPW86_X},
            {"XC_GGA_C_LYP", BRIAN_FUNCTIONAL_GGA_LYP_C},
            {"XC_GGA_X_MB88", BRIAN_FUNCTIONAL_GGA_MB88_X},
            {"XC_GGA_XC_MOHLYP2", BRIAN_FUNCTIONAL_GGA_MOHLYP2_XC},
            {"XC_GGA_XC_MOHLYP", BRIAN_FUNCTIONAL_GGA_MOHLYP_XC},
            {"XC_GGA_X_MPBE", BRIAN_FUNCTIONAL_GGA_MPBE_X},
            {"XC_GGA_X_MPW91", BRIAN_FUNCTIONAL_GGA_MPW91_X},
            {"XC_GGA_XC_MPWLYP1W", BRIAN_FUNCTIONAL_GGA_MPWLYP1W_XC},
            {"XC_GGA_C_N12", BRIAN_FUNCTIONAL_GGA_N12_C},
            {"XC_GGA_C_N12_SX", BRIAN_FUNCTIONAL_GGA_N12_SX_C},
            {"XC_GGA_X_N12", BRIAN_FUNCTIONAL_GGA_N12_X},
            {"XC_GGA_XC_OBLYP_D", BRIAN_FUNCTIONAL_GGA_OBLYP_D_XC},
            {"XC_GGA_X_OL2", BRIAN_FUNCTIONAL_GGA_OL2_X},
            {"XC_GGA_XC_OPBE_D", BRIAN_FUNCTIONAL_GGA_OPBE_D_XC},
            {"XC_GGA_X_OPTB88_VDW", BRIAN_FUNCTIONAL_GGA_OPTB88_VDW_X},
            {"XC_GGA_C_OPTC", BRIAN_FUNCTIONAL_GGA_OPTC_C},
            {"XC_GGA_X_OPTPBE_VDW", BRIAN_FUNCTIONAL_GGA_OPTPBE_VDW_X},
            {"XC_GGA_X_OPTX", BRIAN_FUNCTIONAL_GGA_OPTX_X},
            {"XC_GGA_XC_OPWLYP_D", BRIAN_FUNCTIONAL_GGA_OPWLYP_D_XC},
            {"XC_GGA_C_OP_B88", BRIAN_FUNCTIONAL_GGA_OP_B88_C},
            {"XC_GGA_C_OP_G96", BRIAN_FUNCTIONAL_GGA_OP_G96_C},
            {"XC_GGA_C_OP_PBE", BRIAN_FUNCTIONAL_GGA_OP_PBE_C},
            {"XC_GGA_C_OP_PW91", BRIAN_FUNCTIONAL_GGA_OP_PW91_C},
            {"XC_GGA_C_OP_XALPHA", BRIAN_FUNCTIONAL_GGA_OP_XALPHA_C},
            {"XC_GGA_C_P86", BRIAN_FUNCTIONAL_GGA_P86_C},
            {"XC_GGA_XC_PBE1W", BRIAN_FUNCTIONAL_GGA_PBE1W_XC},
            {"XC_GGA_X_PBEA", BRIAN_FUNCTIONAL_GGA_PBEA_X},
            {"XC_GGA_C_PBEFE", BRIAN_FUNCTIONAL_GGA_PBEFE_C},
            {"XC_GGA_X_PBEFE", BRIAN_FUNCTIONAL_GGA_PBEFE_X},
            {"XC_GGA_C_PBEINT", BRIAN_FUNCTIONAL_GGA_PBEINT_C},
            {"XC_GGA_X_PBEINT", BRIAN_FUNCTIONAL_GGA_PBEINT_X},
            {"XC_GGA_X_PBEK1_VDW", BRIAN_FUNCTIONAL_GGA_PBEK1_VDW_X},
            {"XC_GGA_C_PBELOC", BRIAN_FUNCTIONAL_GGA_PBELOC_C},
            {"XC_GGA_XC_PBELYP1W", BRIAN_FUNCTIONAL_GGA_PBELYP1W_XC},
            {"XC_GGA_X_PBEPOW", BRIAN_FUNCTIONAL_GGA_PBEPOW_X},
            {"XC_GGA_X_PBETRANS", BRIAN_FUNCTIONAL_GGA_PBETRANS_X},
            {"XC_GGA_C_PBE", BRIAN_FUNCTIONAL_GGA_PBE_C},
            {"XC_GGA_C_PBE_JRGX", BRIAN_FUNCTIONAL_GGA_PBE_JRGX_C},
            {"XC_GGA_X_PBE_JSJR", BRIAN_FUNCTIONAL_GGA_PBE_JSJR_X},
            {"XC_GGA_C_PBE_MOL", BRIAN_FUNCTIONAL_GGA_PBE_MOL_C},
            {"XC_GGA_X_PBE_MOL", BRIAN_FUNCTIONAL_GGA_PBE_MOL_X},
            {"XC_GGA_X_PBE_R", BRIAN_FUNCTIONAL_GGA_PBE_R_X},
            {"XC_GGA_C_PBE_SOL", BRIAN_FUNCTIONAL_GGA_PBE_SOL_C},
            {"XC_GGA_X_PBE_SOL", BRIAN_FUNCTIONAL_GGA_PBE_SOL_X},
            {"XC_GGA_X_PBE_TCA", BRIAN_FUNCTIONAL_GGA_PBE_TCA_X},
            {"XC_GGA_X_PBE", BRIAN_FUNCTIONAL_GGA_PBE_X},
            {"XC_GGA_X_PW86", BRIAN_FUNCTIONAL_GGA_PW86_X},
            {"XC_GGA_C_PW91", BRIAN_FUNCTIONAL_GGA_PW91_C},
            {"XC_GGA_X_PW91", BRIAN_FUNCTIONAL_GGA_PW91_X},
            {"XC_GGA_C_Q2D", BRIAN_FUNCTIONAL_GGA_Q2D_C},
            {"XC_GGA_X_Q2D", BRIAN_FUNCTIONAL_GGA_Q2D_X},
            {"XC_GGA_C_REGTPSS", BRIAN_FUNCTIONAL_GGA_REGTPSS_C},
            {"XC_GGA_C_REVTCA", BRIAN_FUNCTIONAL_GGA_REVTCA_C},
            {"XC_GGA_C_RGE2", BRIAN_FUNCTIONAL_GGA_RGE2_C},
            {"XC_GGA_X_RGE2", BRIAN_FUNCTIONAL_GGA_RGE2_X},
            {"XC_GGA_X_RPBE", BRIAN_FUNCTIONAL_GGA_RPBE_X},
            {"XC_GGA_X_RPW86", BRIAN_FUNCTIONAL_GGA_RPW86_X},
            {"XC_GGA_C_SCAN_E0", BRIAN_FUNCTIONAL_GGA_SCAN_E0_C},
            {"XC_GGA_X_SFAT", BRIAN_FUNCTIONAL_GGA_SFAT_X},
            {"XC_GGA_C_SG4", BRIAN_FUNCTIONAL_GGA_SG4_C},
            {"XC_GGA_X_SG4", BRIAN_FUNCTIONAL_GGA_SG4_X},
            {"XC_GGA_C_SOGGA11", BRIAN_FUNCTIONAL_GGA_SOGGA11_C},
            {"XC_GGA_X_SOGGA11", BRIAN_FUNCTIONAL_GGA_SOGGA11_X},
            {"XC_GGA_C_SOGGA11_X", BRIAN_FUNCTIONAL_GGA_SOGGA11_X_C},
            {"XC_GGA_X_SOGGA", BRIAN_FUNCTIONAL_GGA_SOGGA_X},
            {"XC_GGA_C_SPBE", BRIAN_FUNCTIONAL_GGA_SPBE_C},
            {"XC_GGA_X_SSB_D", BRIAN_FUNCTIONAL_GGA_SSB_D_X},
            {"XC_GGA_X_SSB_SW", BRIAN_FUNCTIONAL_GGA_SSB_SW_X},
            {"XC_GGA_X_SSB", BRIAN_FUNCTIONAL_GGA_SSB_X},
            {"XC_GGA_C_TAU_HCTH", BRIAN_FUNCTIONAL_GGA_TAU_HCTH_C},
            {"XC_GGA_C_TCA", BRIAN_FUNCTIONAL_GGA_TCA_C},
            {"XC_GGA_XC_TH1", BRIAN_FUNCTIONAL_GGA_TH1_XC},
            {"XC_GGA_XC_TH2", BRIAN_FUNCTIONAL_GGA_TH2_XC},
            {"XC_GGA_XC_TH3", BRIAN_FUNCTIONAL_GGA_TH3_XC},
            {"XC_GGA_XC_TH4", BRIAN_FUNCTIONAL_GGA_TH4_XC},
            {"XC_GGA_XC_TH_FCFO", BRIAN_FUNCTIONAL_GGA_TH_FCFO_XC},
            {"XC_GGA_XC_TH_FCO", BRIAN_FUNCTIONAL_GGA_TH_FCO_XC},
            {"XC_GGA_XC_TH_FC", BRIAN_FUNCTIONAL_GGA_TH_FC_XC},
            {"XC_GGA_XC_TH_FL", BRIAN_FUNCTIONAL_GGA_TH_FL_XC},
            {"XC_GGA_C_TM_LYP", BRIAN_FUNCTIONAL_GGA_TM_LYP_C},
            {"XC_GGA_C_TM_PBE", BRIAN_FUNCTIONAL_GGA_TM_PBE_C},
            {"XC_GGA_X_VMT84_GE", BRIAN_FUNCTIONAL_GGA_VMT84_GE_X},
            {"XC_GGA_X_VMT84_PBE", BRIAN_FUNCTIONAL_GGA_VMT84_PBE_X},
            {"XC_GGA_X_VMT_GE", BRIAN_FUNCTIONAL_GGA_VMT_GE_X},
            {"XC_GGA_X_VMT_PBE", BRIAN_FUNCTIONAL_GGA_VMT_PBE_X},
            {"XC_GGA_XC_VV10", BRIAN_FUNCTIONAL_GGA_VV10_XC},
            {"XC_GGA_C_W94", BRIAN_FUNCTIONAL_GGA_W94_C},
            {"XC_GGA_X_WC", BRIAN_FUNCTIONAL_GGA_WC_X},
            {"XC_GGA_C_WI0", BRIAN_FUNCTIONAL_GGA_WI0_C},
            {"XC_GGA_C_WI", BRIAN_FUNCTIONAL_GGA_WI_C},
            {"XC_GGA_C_WL", BRIAN_FUNCTIONAL_GGA_WL_C},
            {"XC_GGA_X_WPBEH", BRIAN_FUNCTIONAL_GGA_WPBEH_X},
            {"XC_GGA_XC_XLYP", BRIAN_FUNCTIONAL_GGA_XLYP_XC},
            {"XC_GGA_C_XPBE", BRIAN_FUNCTIONAL_GGA_XPBE_C},
            {"XC_GGA_X_XPBE", BRIAN_FUNCTIONAL_GGA_XPBE_X},
            {"XC_GGA_C_ZPBEINT", BRIAN_FUNCTIONAL_GGA_ZPBEINT_C},
            {"XC_GGA_C_ZPBESOL", BRIAN_FUNCTIONAL_GGA_ZPBESOL_C},
            {"XC_GGA_C_ZVPBEINT", BRIAN_FUNCTIONAL_GGA_ZVPBEINT_C},
            {"XC_GGA_C_ZVPBESOL", BRIAN_FUNCTIONAL_GGA_ZVPBESOL_C},
            {"XC_HYB_GGA_XC_B1LYP", BRIAN_FUNCTIONAL_HGGA_B1LYP_XC},
            {"XC_HYB_GGA_XC_B1PW91", BRIAN_FUNCTIONAL_HGGA_B1PW91_XC},
            {"XC_HYB_GGA_XC_B1WC", BRIAN_FUNCTIONAL_HGGA_B1WC_XC},
            {"XC_HYB_GGA_XC_B3LYP5", BRIAN_FUNCTIONAL_HGGA_B3LYP5_XC},
            {"XC_HYB_GGA_XC_B3LYPS", BRIAN_FUNCTIONAL_HGGA_B3LYPS_XC},
            {"XC_HYB_GGA_XC_B3LYP", BRIAN_FUNCTIONAL_HGGA_B3LYP_XC},
            {"XC_HYB_GGA_XC_B3P86", BRIAN_FUNCTIONAL_HGGA_B3P86_XC},
            {"XC_HYB_GGA_XC_B3PW91", BRIAN_FUNCTIONAL_HGGA_B3PW91_XC},
            {"XC_HYB_GGA_XC_B5050LYP", BRIAN_FUNCTIONAL_HGGA_B5050LYP_XC},
            {"XC_HYB_GGA_XC_B97_1P", BRIAN_FUNCTIONAL_HGGA_B97_1P_XC},
            {"XC_HYB_GGA_XC_B97_1", BRIAN_FUNCTIONAL_HGGA_B97_1_XC},
            {"XC_HYB_GGA_XC_B97_2", BRIAN_FUNCTIONAL_HGGA_B97_2_XC},
            {"XC_HYB_GGA_XC_B97_3", BRIAN_FUNCTIONAL_HGGA_B97_3_XC},
            {"XC_HYB_GGA_XC_B97_K", BRIAN_FUNCTIONAL_HGGA_B97_K_XC},
            {"XC_HYB_GGA_XC_B97", BRIAN_FUNCTIONAL_HGGA_B97_XC},
            {"XC_HYB_GGA_XC_BHANDHLYP", BRIAN_FUNCTIONAL_HGGA_BHANDHLYP_XC},
            {"XC_HYB_GGA_XC_BHANDH", BRIAN_FUNCTIONAL_HGGA_BHANDH_XC},
            {"XC_HYB_GGA_XC_CAMY_B3LYP", BRIAN_FUNCTIONAL_HGGA_CAMY_B3LYP_XC},
            {"XC_HYB_GGA_XC_CAMY_BLYP", BRIAN_FUNCTIONAL_HGGA_CAMY_BLYP_XC},
            {"XC_HYB_GGA_XC_CAM_B3LYP", BRIAN_FUNCTIONAL_HGGA_CAM_B3LYP_XC},
            {"XC_HYB_GGA_XC_CAM_QTP_01", BRIAN_FUNCTIONAL_HGGA_CAM_QTP_01_XC},
            {"XC_HYB_GGA_XC_CAP0", BRIAN_FUNCTIONAL_HGGA_CAP0_XC},
            {"XC_HYB_GGA_XC_EDF2", BRIAN_FUNCTIONAL_HGGA_EDF2_XC},
            {"XC_HYB_GGA_XC_HJS_B88", BRIAN_FUNCTIONAL_HGGA_HJS_B88_XC},
            {"XC_HYB_GGA_XC_HJS_B97X", BRIAN_FUNCTIONAL_HGGA_HJS_B97X_XC},
            {"XC_HYB_GGA_XC_HJS_PBE_SOL", BRIAN_FUNCTIONAL_HGGA_HJS_PBE_SOL_XC},
            {"XC_HYB_GGA_XC_HJS_PBE", BRIAN_FUNCTIONAL_HGGA_HJS_PBE_XC},
            {"XC_HYB_GGA_XC_HSE03", BRIAN_FUNCTIONAL_HGGA_HSE03_XC},
            {"XC_HYB_GGA_XC_HSE06", BRIAN_FUNCTIONAL_HGGA_HSE06_XC},
            {"XC_HYB_GGA_XC_HSE12S", BRIAN_FUNCTIONAL_HGGA_HSE12S_XC},
            {"XC_HYB_GGA_XC_HSE12", BRIAN_FUNCTIONAL_HGGA_HSE12_XC},
            {"XC_HYB_GGA_XC_HSE_SOL", BRIAN_FUNCTIONAL_HGGA_HSE_SOL_XC},
            {"XC_HYB_GGA_XC_KMLYP", BRIAN_FUNCTIONAL_HGGA_KMLYP_XC},
            {"XC_HYB_GGA_XC_LCY_BLYP", BRIAN_FUNCTIONAL_HGGA_LCY_BLYP_XC},
            {"XC_HYB_GGA_XC_LCY_PBE", BRIAN_FUNCTIONAL_HGGA_LCY_PBE_XC},
            {"XC_HYB_GGA_XC_LC_VV10", BRIAN_FUNCTIONAL_HGGA_LC_VV10_XC},
            {"XC_HYB_GGA_XC_LC_WPBE", BRIAN_FUNCTIONAL_HGGA_LC_WPBE_XC},
            {"XC_HYB_GGA_XC_LRC_WPBEH", BRIAN_FUNCTIONAL_HGGA_LRC_WPBEH_XC},
            {"XC_HYB_GGA_XC_LRC_WPBE", BRIAN_FUNCTIONAL_HGGA_LRC_WPBE_XC},
            {"XC_HYB_GGA_XC_MB3LYP_RC04", BRIAN_FUNCTIONAL_HGGA_MB3LYP_RC04_XC},
            {"XC_HYB_GGA_XC_MPW1K", BRIAN_FUNCTIONAL_HGGA_MPW1K_XC},
            {"XC_HYB_GGA_XC_MPW1LYP", BRIAN_FUNCTIONAL_HGGA_MPW1LYP_XC},
            {"XC_HYB_GGA_XC_MPW1PBE", BRIAN_FUNCTIONAL_HGGA_MPW1PBE_XC},
            {"XC_HYB_GGA_XC_MPW1PW", BRIAN_FUNCTIONAL_HGGA_MPW1PW_XC},
            {"XC_HYB_GGA_XC_MPW3LYP", BRIAN_FUNCTIONAL_HGGA_MPW3LYP_XC},
            {"XC_HYB_GGA_XC_MPW3PW", BRIAN_FUNCTIONAL_HGGA_MPW3PW_XC},
            {"XC_HYB_GGA_XC_MPWLYP1M", BRIAN_FUNCTIONAL_HGGA_MPWLYP1M_XC},
            {"XC_HYB_GGA_X_N12_SX", BRIAN_FUNCTIONAL_HGGA_N12_SX_X},
            {"XC_HYB_GGA_XC_O3LYP", BRIAN_FUNCTIONAL_HGGA_O3LYP_XC},
            {"XC_HYB_GGA_XC_PBE0_13", BRIAN_FUNCTIONAL_HGGA_PBE0_13_XC},
            {"XC_HYB_GGA_XC_PBE50", BRIAN_FUNCTIONAL_HGGA_PBE50_XC},
            {"XC_HYB_GGA_XC_PBEB0", BRIAN_FUNCTIONAL_HGGA_PBEB0_XC},
            {"XC_HYB_GGA_XC_PBEH", BRIAN_FUNCTIONAL_HGGA_PBEH_XC},
            {"XC_HYB_GGA_XC_PBE_MOL0", BRIAN_FUNCTIONAL_HGGA_PBE_MOL0_XC},
            {"XC_HYB_GGA_XC_PBE_MOLB0", BRIAN_FUNCTIONAL_HGGA_PBE_MOLB0_XC},
            {"XC_HYB_GGA_XC_PBE_SOL0", BRIAN_FUNCTIONAL_HGGA_PBE_SOL0_XC},
            {"XC_HYB_GGA_XC_REVB3LYP", BRIAN_FUNCTIONAL_HGGA_REVB3LYP_XC},
            {"XC_HYB_GGA_XC_SB98_1A", BRIAN_FUNCTIONAL_HGGA_SB98_1A_XC},
            {"XC_HYB_GGA_XC_SB98_1B", BRIAN_FUNCTIONAL_HGGA_SB98_1B_XC},
            {"XC_HYB_GGA_XC_SB98_1C", BRIAN_FUNCTIONAL_HGGA_SB98_1C_XC},
            {"XC_HYB_GGA_XC_SB98_2A", BRIAN_FUNCTIONAL_HGGA_SB98_2A_XC},
            {"XC_HYB_GGA_XC_SB98_2B", BRIAN_FUNCTIONAL_HGGA_SB98_2B_XC},
            {"XC_HYB_GGA_XC_SB98_2C", BRIAN_FUNCTIONAL_HGGA_SB98_2C_XC},
            {"XC_HYB_GGA_X_SOGGA11_X", BRIAN_FUNCTIONAL_HGGA_SOGGA11_X_X},
            {"XC_HYB_GGA_XC_TUNED_CAM_B3LYP", BRIAN_FUNCTIONAL_HGGA_TUNED_CAM_B3LYP_XC},
            {"XC_HYB_GGA_XC_WB97X_D", BRIAN_FUNCTIONAL_HGGA_WB97X_D_XC},
            {"XC_HYB_GGA_XC_WB97X_V", BRIAN_FUNCTIONAL_HGGA_WB97X_V_XC},
            {"XC_HYB_GGA_XC_WB97X", BRIAN_FUNCTIONAL_HGGA_WB97X_XC},
            {"XC_HYB_GGA_XC_WB97", BRIAN_FUNCTIONAL_HGGA_WB97_XC},
            {"XC_HYB_GGA_XC_X3LYP", BRIAN_FUNCTIONAL_HGGA_X3LYP_XC},
            {"XC_HYB_MGGA_XC_B86B95", BRIAN_FUNCTIONAL_HMGGA_B86B95_XC},
            {"XC_HYB_MGGA_XC_B88B95", BRIAN_FUNCTIONAL_HMGGA_B88B95_XC},
            {"XC_HYB_MGGA_XC_BB1K", BRIAN_FUNCTIONAL_HMGGA_BB1K_XC},
            {"XC_HYB_MGGA_X_BMK", BRIAN_FUNCTIONAL_HMGGA_BMK_X},
            {"XC_HYB_MGGA_X_DLDF", BRIAN_FUNCTIONAL_HMGGA_DLDF_X},
            {"XC_HYB_MGGA_X_M05_2X", BRIAN_FUNCTIONAL_HMGGA_M05_2X_X},
            {"XC_HYB_MGGA_X_M05", BRIAN_FUNCTIONAL_HMGGA_M05_X},
            {"XC_HYB_MGGA_X_M06_2X", BRIAN_FUNCTIONAL_HMGGA_M06_2X_X},
            {"XC_HYB_MGGA_X_M06_HF", BRIAN_FUNCTIONAL_HMGGA_M06_HF_X},
            {"XC_HYB_MGGA_X_M06", BRIAN_FUNCTIONAL_HMGGA_M06_X},
            {"XC_HYB_MGGA_X_M08_HX", BRIAN_FUNCTIONAL_HMGGA_M08_HX_X},
            {"XC_HYB_MGGA_X_M08_SO", BRIAN_FUNCTIONAL_HMGGA_M08_SO_X},
            {"XC_HYB_MGGA_X_M11", BRIAN_FUNCTIONAL_HMGGA_M11_X},
            {"XC_HYB_MGGA_X_MN12_SX", BRIAN_FUNCTIONAL_HMGGA_MN12_SX_X},
            {"XC_HYB_MGGA_X_MN15", BRIAN_FUNCTIONAL_HMGGA_MN15_X},
            {"XC_HYB_MGGA_XC_MPW1B95", BRIAN_FUNCTIONAL_HMGGA_MPW1B95_XC},
            {"XC_HYB_MGGA_XC_MPWB1K", BRIAN_FUNCTIONAL_HMGGA_MPWB1K_XC},
            {"XC_HYB_MGGA_X_MS2H", BRIAN_FUNCTIONAL_HMGGA_MS2H_X},
            {"XC_HYB_MGGA_X_MVSH", BRIAN_FUNCTIONAL_HMGGA_MVSH_X},
            {"XC_HYB_MGGA_XC_PW6B95", BRIAN_FUNCTIONAL_HMGGA_PW6B95_XC},
            {"XC_HYB_MGGA_XC_PW86B95", BRIAN_FUNCTIONAL_HMGGA_PW86B95_XC},
            {"XC_HYB_MGGA_XC_PWB6K", BRIAN_FUNCTIONAL_HMGGA_PWB6K_XC},
            {"XC_HYB_MGGA_X_REVSCAN0", BRIAN_FUNCTIONAL_HMGGA_REVSCAN0_X},
            {"XC_HYB_MGGA_XC_REVTPSSH", BRIAN_FUNCTIONAL_HMGGA_REVTPSSH_XC},
            {"XC_HYB_MGGA_X_SCAN0", BRIAN_FUNCTIONAL_HMGGA_SCAN0_X},
            {"XC_HYB_MGGA_X_TAU_HCTH", BRIAN_FUNCTIONAL_HMGGA_TAU_HCTH_X},
            {"XC_HYB_MGGA_XC_TPSSH", BRIAN_FUNCTIONAL_HMGGA_TPSSH_XC},
            {"XC_HYB_MGGA_XC_WB97M_V", BRIAN_FUNCTIONAL_HMGGA_WB97M_V_XC},
            {"XC_HYB_MGGA_XC_X1B95", BRIAN_FUNCTIONAL_HMGGA_X1B95_XC},
            {"XC_HYB_MGGA_XC_XB1K", BRIAN_FUNCTIONAL_HMGGA_XB1K_XC},
            {"XC_LDA_C_BR78", BRIAN_FUNCTIONAL_LDA_BR78_C},
            {"XC_LDA_C_CHACHIYO", BRIAN_FUNCTIONAL_LDA_CHACHIYO_C},
            {"XC_LDA_X_ERF", BRIAN_FUNCTIONAL_LDA_ERF_X},
            {"XC_LDA_XC_GDSMFB", BRIAN_FUNCTIONAL_LDA_GDSMFB_XC},
            {"XC_LDA_C_GK72", BRIAN_FUNCTIONAL_LDA_GK72_C},
            {"XC_LDA_C_GL", BRIAN_FUNCTIONAL_LDA_GL_C},
            {"XC_LDA_C_GOMBAS", BRIAN_FUNCTIONAL_LDA_GOMBAS_C},
            {"XC_LDA_C_HL", BRIAN_FUNCTIONAL_LDA_HL_C},
            {"XC_LDA_C_KARASIEV", BRIAN_FUNCTIONAL_LDA_KARASIEV_C},
            {"XC_LDA_XC_KSDT", BRIAN_FUNCTIONAL_LDA_KSDT_XC},
            {"XC_LDA_C_LP96", BRIAN_FUNCTIONAL_LDA_LP96_C},
            {"XC_LDA_XC_LP_A", BRIAN_FUNCTIONAL_LDA_LP_A_XC},
            {"XC_LDA_XC_LP_B", BRIAN_FUNCTIONAL_LDA_LP_B_XC},
            {"XC_LDA_C_MCWEENY", BRIAN_FUNCTIONAL_LDA_MCWEENY_C},
            {"XC_LDA_C_ML1", BRIAN_FUNCTIONAL_LDA_ML1_C},
            {"XC_LDA_C_ML2", BRIAN_FUNCTIONAL_LDA_ML2_C},
            {"XC_LDA_C_OB_PW", BRIAN_FUNCTIONAL_LDA_OB_PW_C},
            {"XC_LDA_C_OB_PZ", BRIAN_FUNCTIONAL_LDA_OB_PZ_C},
            {"XC_LDA_C_OW", BRIAN_FUNCTIONAL_LDA_OW_C},
            {"XC_LDA_C_OW_LYP", BRIAN_FUNCTIONAL_LDA_OW_LYP_C},
            {"XC_LDA_C_PK09", BRIAN_FUNCTIONAL_LDA_PK09_C},
            {"XC_LDA_C_PW", BRIAN_FUNCTIONAL_LDA_PW_C},
            {"XC_LDA_C_PW_MOD", BRIAN_FUNCTIONAL_LDA_PW_MOD_C},
            {"XC_LDA_C_PW_RPA", BRIAN_FUNCTIONAL_LDA_PW_RPA_C},
            {"XC_LDA_C_PZ", BRIAN_FUNCTIONAL_LDA_PZ_C},
            {"XC_LDA_C_PZ_MOD", BRIAN_FUNCTIONAL_LDA_PZ_MOD_C},
            {"XC_LDA_X_RAE", BRIAN_FUNCTIONAL_LDA_RAE_X},
            {"XC_LDA_C_RC04", BRIAN_FUNCTIONAL_LDA_RC04_C},
            {"XC_LDA_X_REL", BRIAN_FUNCTIONAL_LDA_REL_X},
            {"XC_LDA_C_RPA", BRIAN_FUNCTIONAL_LDA_RPA_C},
            {"XC_LDA_X", BRIAN_FUNCTIONAL_LDA_SLATER_X},
            {"XC_LDA_XC_TETER93", BRIAN_FUNCTIONAL_LDA_TETER93_XC},
            {"XC_LDA_C_VBH", BRIAN_FUNCTIONAL_LDA_VBH_C},
            {"XC_LDA_C_VWN_RPA", BRIAN_FUNCTIONAL_LDA_VWN1RPA_C},
            {"XC_LDA_C_VWN_1", BRIAN_FUNCTIONAL_LDA_VWN1_C},
            {"XC_LDA_C_VWN_RPA", BRIAN_FUNCTIONAL_LDA_VWN5RPA_C},
            {"XC_LDA_C_VWN", BRIAN_FUNCTIONAL_LDA_VWN5_C},
            {"XC_LDA_C_VWN_1", BRIAN_FUNCTIONAL_LDA_VWN_1_C},
            {"XC_LDA_C_VWN_2", BRIAN_FUNCTIONAL_LDA_VWN_2_C},
            {"XC_LDA_C_VWN_3", BRIAN_FUNCTIONAL_LDA_VWN_3_C},
            {"XC_LDA_C_VWN_4", BRIAN_FUNCTIONAL_LDA_VWN_4_C},
            {"XC_LDA_C_VWN", BRIAN_FUNCTIONAL_LDA_VWN_C},
            {"XC_LDA_C_VWN_RPA", BRIAN_FUNCTIONAL_LDA_VWN_RPA_C},
            {"XC_LDA_C_WIGNER", BRIAN_FUNCTIONAL_LDA_WIGNER_C},
            {"XC_LDA_C_XALPHA", BRIAN_FUNCTIONAL_LDA_XALPHA_C},
            {"XC_LDA_XC_ZLP", BRIAN_FUNCTIONAL_LDA_ZLP_XC},
            {"XC_MGGA_C_B88", BRIAN_FUNCTIONAL_MGGA_B88_C},
            {"XC_MGGA_XC_B97M_V", BRIAN_FUNCTIONAL_MGGA_B97M_V_XC},
            {"XC_MGGA_C_BC95", BRIAN_FUNCTIONAL_MGGA_BC95_C},
            {"XC_MGGA_X_BLOC", BRIAN_FUNCTIONAL_MGGA_BLOC_X},
            {"XC_MGGA_C_DLDF", BRIAN_FUNCTIONAL_MGGA_DLDF_C},
            {"XC_MGGA_X_GVT4", BRIAN_FUNCTIONAL_MGGA_GVT4_X},
            {"XC_MGGA_X_GX", BRIAN_FUNCTIONAL_MGGA_GX_X},
            {"XC_MGGA_XC_HLE17", BRIAN_FUNCTIONAL_MGGA_HLE17_XC},
            {"XC_MGGA_X_LTA", BRIAN_FUNCTIONAL_MGGA_LTA_X},
            {"XC_MGGA_C_M05_2X", BRIAN_FUNCTIONAL_MGGA_M05_2X_C},
            {"XC_MGGA_C_M05", BRIAN_FUNCTIONAL_MGGA_M05_C},
            {"XC_MGGA_C_M06_2X", BRIAN_FUNCTIONAL_MGGA_M06_2X_C},
            {"XC_MGGA_C_M06", BRIAN_FUNCTIONAL_MGGA_M06_C},
            {"XC_MGGA_C_M06_HF", BRIAN_FUNCTIONAL_MGGA_M06_HF_C},
            {"XC_MGGA_C_M06_L", BRIAN_FUNCTIONAL_MGGA_M06_L_C},
            {"XC_MGGA_X_M06_L", BRIAN_FUNCTIONAL_MGGA_M06_L_X},
            {"XC_MGGA_C_M08_HX", BRIAN_FUNCTIONAL_MGGA_M08_HX_C},
            {"XC_MGGA_C_M08_SO", BRIAN_FUNCTIONAL_MGGA_M08_SO_C},
            {"XC_MGGA_C_M11", BRIAN_FUNCTIONAL_MGGA_M11_C},
            {"XC_MGGA_C_M11_L", BRIAN_FUNCTIONAL_MGGA_M11_L_C},
            {"XC_MGGA_X_M11_L", BRIAN_FUNCTIONAL_MGGA_M11_L_X},
            {"XC_MGGA_X_MBEEFVDW", BRIAN_FUNCTIONAL_MGGA_MBEEFVDW_X},
            {"XC_MGGA_X_MBEEF", BRIAN_FUNCTIONAL_MGGA_MBEEF_X},
            {"XC_MGGA_C_MN12_L", BRIAN_FUNCTIONAL_MGGA_MN12_L_C},
            {"XC_MGGA_X_MN12_L", BRIAN_FUNCTIONAL_MGGA_MN12_L_X},
            {"XC_MGGA_C_MN12_SX", BRIAN_FUNCTIONAL_MGGA_MN12_SX_C},
            {"XC_MGGA_C_MN15", BRIAN_FUNCTIONAL_MGGA_MN15_C},
            {"XC_MGGA_C_MN15_L", BRIAN_FUNCTIONAL_MGGA_MN15_L_C},
            {"XC_MGGA_X_MN15_L", BRIAN_FUNCTIONAL_MGGA_MN15_L_X},
            {"XC_MGGA_X_MODTPSS", BRIAN_FUNCTIONAL_MGGA_MODTPSS_X},
            {"XC_MGGA_X_MS0", BRIAN_FUNCTIONAL_MGGA_MS0_X},
            {"XC_MGGA_X_MS1", BRIAN_FUNCTIONAL_MGGA_MS1_X},
            {"XC_MGGA_X_MS2", BRIAN_FUNCTIONAL_MGGA_MS2_X},
            {"XC_MGGA_X_MVS", BRIAN_FUNCTIONAL_MGGA_MVS_X},
            {"XC_MGGA_XC_OTPSS_D", BRIAN_FUNCTIONAL_MGGA_OTPSS_D_XC},
            {"XC_MGGA_X_PBE_GX", BRIAN_FUNCTIONAL_MGGA_PBE_GX_X},
            {"XC_MGGA_C_PKZB", BRIAN_FUNCTIONAL_MGGA_PKZB_C},
            {"XC_MGGA_X_PKZB", BRIAN_FUNCTIONAL_MGGA_PKZB_X},
            {"XC_MGGA_C_REVM06_L", BRIAN_FUNCTIONAL_MGGA_REVM06_L_C},
            {"XC_MGGA_X_REVM06_L", BRIAN_FUNCTIONAL_MGGA_REVM06_L_X},
            {"XC_MGGA_C_REVSCAN", BRIAN_FUNCTIONAL_MGGA_REVSCAN_C},
            {"XC_MGGA_C_REVSCAN_VV10", BRIAN_FUNCTIONAL_MGGA_REVSCAN_VV10_C},
            {"XC_MGGA_X_REVSCAN", BRIAN_FUNCTIONAL_MGGA_REVSCAN_X},
            {"XC_MGGA_C_REVTPSS", BRIAN_FUNCTIONAL_MGGA_REVTPSS_C},
            {"XC_MGGA_X_REVTPSS", BRIAN_FUNCTIONAL_MGGA_REVTPSS_X},
            {"XC_MGGA_X_SA_TPSS", BRIAN_FUNCTIONAL_MGGA_SA_TPSS_X},
            {"XC_MGGA_C_SCAN", BRIAN_FUNCTIONAL_MGGA_SCAN_C},
            {"XC_MGGA_C_SCAN_RVV10", BRIAN_FUNCTIONAL_MGGA_SCAN_RVV10_C},
            {"XC_MGGA_C_SCAN_VV10", BRIAN_FUNCTIONAL_MGGA_SCAN_VV10_C},
            {"XC_MGGA_X_SCAN", BRIAN_FUNCTIONAL_MGGA_SCAN_X},
            {"XC_MGGA_X_TAU_HCTH", BRIAN_FUNCTIONAL_MGGA_TAU_HCTH_X},
            {"XC_MGGA_X_TM", BRIAN_FUNCTIONAL_MGGA_TM_X},
            {"XC_MGGA_C_TPSSLOC", BRIAN_FUNCTIONAL_MGGA_TPSSLOC_C},
            {"XC_MGGA_XC_TPSSLYP1W", BRIAN_FUNCTIONAL_MGGA_TPSSLYP1W_XC},
            {"XC_MGGA_C_TPSS", BRIAN_FUNCTIONAL_MGGA_TPSS_C},
            {"XC_MGGA_X_TPSS", BRIAN_FUNCTIONAL_MGGA_TPSS_X},
            {"XC_MGGA_C_VSXC", BRIAN_FUNCTIONAL_MGGA_VSXC_C},
            {"XC_MGGA_X_VT84", BRIAN_FUNCTIONAL_MGGA_VT84_X},
        };
        
        std::vector<brianInt> functionalIDs;
        std::vector<double> functionalWeights;
        for (std::shared_ptr<Functional> functionalComponent: functional_->x_functionals()) {
            if (functionalIDMap.count(functionalComponent->name()) == 0) {
                throw PSIEXCEPTION("This DFT functional cannot be handled by BrianQC");
            }
            functionalIDs.push_back(functionalIDMap.at(functionalComponent->name()));
            functionalWeights.push_back(functionalComponent->alpha());
        }
        for (std::shared_ptr<Functional> functionalComponent: functional_->c_functionals()) {
            if (functionalIDMap.count(functionalComponent->name()) == 0) {
                throw PSIEXCEPTION("This DFT functional cannot be handled by BrianQC");
            }
            functionalIDs.push_back(functionalIDMap.at(functionalComponent->name()));
            functionalWeights.push_back(functionalComponent->alpha());
        }
        
        static const std::map<std::string, brianInt> functionalParameterIDMap = {
            // TODO currently, Brian doesn't handle any functional parameters
        };
        
        std::map<brianInt, double> functionalParameterMap;
        for (std::shared_ptr<Functional> functionalComponent: functional_->x_functionals()) {
            for (const std::pair<std::string, double>& parameter: functionalComponent->parameters()) {
                if (functionalParameterIDMap.count(parameter.first) == 0) {
                    throw PSIEXCEPTION("This DFT functional parameter cannot be handled by BrianQC");
                }
                
                brianInt functionalParameterID = functionalParameterIDMap.at(parameter.first);
                
                if (functionalParameterMap.count(functionalParameterID)) {
                    if (functionalParameterMap.at(functionalParameterID) != parameter.second) {
                        throw PSIEXCEPTION("BrianQC cannot handle different values of the same parameter for different DFT functional components");
                    }
                }
                else {
                    functionalParameterMap.insert({functionalParameterID, parameter.second});
                }
            }
        }
        
        if (options_.exists("DFT_OMEGA") and options_.get_double("DFT_OMEGA") > 0) {
            functionalParameterMap.insert({BRIAN_FUNCTIONAL_PARAMETER_RANGE, options_.get_double("DFT_OMEGA")});
        }
        
        std::vector<brianInt> functionalParameterIDs;
        std::vector<double> functionalParameterValues;
        for (const std::pair<brianInt, double>& parameter: functionalParameterMap) {
            functionalParameterIDs.push_back(parameter.first);
            functionalParameterValues.push_back(parameter.second);
        }
        
        brianInt functionalCount = functionalIDs.size();
        brianInt functionalParameterCount = functionalParameterIDs.size();
        brianCOMSetDFTFunctional(&brianCookie,
            &functionalCount,
            functionalIDs.data(),
            functionalWeights.data(),
            &functionalParameterCount,
            functionalParameterIDs.data(),
            functionalParameterValues.data()
        );
        checkBrian();
        
        if (functional_->needs_vv10()) {
            // Psi4 would only generate the NLC grid when actually computing the NLC term
            // (and that code path is not even called when BrianQC is active),
            // but we need the NLC grid before initializing, so we replicate the grid building here
            {
                std::map<std::string, std::string> opt_map;
                opt_map["DFT_PRUNING_SCHEME"] = "FLAT";
                opt_map["DFT_GRID_NAME"] = options_.get_str("DFT_VV10_GRID_NAME");
                
                std::map<std::string, int> opt_int_map;
                opt_int_map["DFT_RADIAL_POINTS"] = options_.get_int("DFT_VV10_RADIAL_POINTS");
                opt_int_map["DFT_SPHERICAL_POINTS"] = options_.get_int("DFT_VV10_SPHERICAL_POINTS");
                
                brianBuildingNLCGrid = true;
                DFTGrid nlgrid = DFTGrid(primary_->molecule(), primary_, opt_int_map, opt_map, options_);
                brianBuildingNLCGrid = false;
            }
            
            std::vector<brianInt> NLCParameterIDs;
            std::vector<double> NLCParameterValues;
            if (options_.exists("DFT_VV10_B") and options_.get_double("DFT_VV10_B") > 0) {
                NLCParameterIDs.push_back(BRIAN_NLC_PARAMETER_VV_B);
                NLCParameterValues.push_back(options_.get_double("DFT_VV10_B"));
            }
            if (options_.exists("DFT_VV10_C") and options_.get_double("DFT_VV10_C") > 0) {
                NLCParameterIDs.push_back(BRIAN_NLC_PARAMETER_VV_C);
                NLCParameterValues.push_back(options_.get_double("DFT_VV10_C"));
            }
            
            if (not NLCParameterIDs.empty()) {
                brianInt NLCID = BRIAN_NLC_VV10;
                double NLCWeight = 1.0;
                brianInt NLCParameterCount = NLCParameterIDs.size();
                brianCOMSetNLC(&brianCookie, &NLCID, &NLCWeight, &NLCParameterCount, NLCParameterIDs.data(), NLCParameterValues.data());
            }
        }
        
        // BrianQC's DFT takes the required precision into account
        double SCFConvergenceThreshold = std::min(options_.get_double("E_CONVERGENCE"), options_.get_double("D_CONVERGENCE"));
        brianSCFSetThresholds(&brianCookie, &SCFConvergenceThreshold);
        
        brianCOMInitDFT(&brianCookie);
        checkBrian();
    }
#endif
}
SharedMatrix VBase::compute_gradient() { throw PSIEXCEPTION("VBase: gradient not implemented for this V instance."); }
SharedMatrix VBase::compute_hessian() { throw PSIEXCEPTION("VBase: hessian not implemented for this V instance."); }
void VBase::compute_V(std::vector<SharedMatrix> ret) {
    throw PSIEXCEPTION("VBase: deriv not implemented for this V instance.");
}
void VBase::compute_Vx(std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    throw PSIEXCEPTION("VBase: deriv not implemented for this Vx instance.");
}
std::vector<SharedMatrix> VBase::compute_fock_derivatives() {
    throw PSIEXCEPTION("VBase: compute_fock_derivatives not implemented for this Vx instance.");
}
void VBase::set_grac_shift(double grac_shift) {
    // Well this is a flaw in my plan
    if (!grac_initialized_) {
        double grac_alpha = options_.get_double("DFT_GRAC_ALPHA");
        double grac_beta = options_.get_double("DFT_GRAC_BETA");
        auto grac_x_func = std::make_shared<LibXCFunctional>(options_.get_str("DFT_GRAC_X_FUNC"), functional_->is_unpolarized());
        auto grac_c_func = std::make_shared<LibXCFunctional>(options_.get_str("DFT_GRAC_C_FUNC"), functional_->is_unpolarized());

        // Special case for LRC, needs to be this way due to defaults.
        if (functional_->is_x_lrc()) {
            double lr_exch = functional_->x_alpha() + functional_->x_beta();
            grac_x_func->set_alpha(1.0 - lr_exch);
        } else {
            grac_x_func->set_alpha(1.0 - functional_->x_alpha());
        }

        functional_->set_lock(false);
        functional_->set_grac_alpha(grac_alpha);
        functional_->set_grac_beta(grac_beta);
        functional_->set_grac_x_functional(grac_x_func);
        functional_->set_grac_c_functional(grac_c_func);
        functional_->allocate();
        functional_->set_lock(true);
        for (size_t i = 0; i < num_threads_; i++) {
            functional_workers_[i]->set_lock(false);
            functional_workers_[i]->set_grac_alpha(grac_alpha);
            functional_workers_[i]->set_grac_beta(grac_beta);
            functional_workers_[i]->set_grac_x_functional(grac_x_func->build_worker());
            functional_workers_[i]->set_grac_c_functional(grac_c_func->build_worker());
            functional_workers_[i]->allocate();
            functional_workers_[i]->set_lock(true);
        }
        grac_initialized_ = true;
    }

    functional_->set_lock(false);
    functional_->set_grac_shift(grac_shift);
    functional_->set_lock(true);
    for (size_t i = 0; i < num_threads_; i++) {
        functional_workers_[i]->set_lock(false);
        functional_workers_[i]->set_grac_shift(grac_shift);
        functional_workers_[i]->set_lock(true);
    }
}
void VBase::print_header() const {
    outfile->Printf("  ==> DFT Potential <==\n\n");
    functional_->print("outfile", print_);
    grid_->print("outfile", print_);
    if (print_ > 2) grid_->print_details("outfile", print_);
}
std::shared_ptr<BlockOPoints> VBase::get_block(int block) { return grid_->blocks()[block]; }
size_t VBase::nblocks() { return grid_->blocks().size(); }
void VBase::finalize() { grid_.reset(); }
void VBase::build_collocation_cache(size_t memory) {
    // Figure out many blocks to skip

    size_t collocation_size = grid_->collocation_size();
    if (functional_->ansatz() == 1) {
        collocation_size *= 4;  // For gradients
    }
    if (functional_->ansatz() == 2) {
        collocation_size *= 10;  // For gradients and Hessians
    }

    // Figure out stride as closest whole number to amount we need
    size_t stride = (size_t)(std::ceil(collocation_size / (double)memory));

    // More memory than needed
    if (stride == 0) {
        stride = 1;
    }
    cache_map_.clear();

    // Effectively zero blocks saved.
    if (stride > grid_->blocks().size()) {
        return;
    }

    cache_map_deriv_ = point_workers_[0]->deriv();
    auto saved_size_rank = std::vector<size_t>(num_threads_, 0);
    auto ncomputed_rank = std::vector<size_t>(num_threads_, 0);

// Loop over the blocks
#pragma omp parallel for schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q += stride) {
        // Get thread info
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Compute a collocation block
        std::shared_ptr<BlockOPoints> block = grid_->blocks()[Q];
        std::shared_ptr<PointFunctions> pworker = point_workers_[rank];
        pworker->compute_functions(block);

        // Build temps
        size_t nrows = block->npoints();
        size_t ncols = block->local_nbf();
        std::map<std::string, SharedMatrix> collocation_map;

        // Loop over components PHI, PHI_X, PHI_Y, ...
        for (auto& kv : pworker->basis_values()) {
            auto coll = std::make_shared<Matrix>(kv.second->name(), nrows, ncols);

            double** sourcep = kv.second->pointer();
            double** collp = coll->pointer();

            // Matrices are packed in a upper left rectangle, cannot use pure DCOPY
            for (size_t i = 0; i < nrows; i++) {
                C_DCOPY(ncols, sourcep[i], 1, collp[i], 1);
            }
            collocation_map[kv.first] = coll;

            saved_size_rank[rank] += nrows * ncols;
        }
        ncomputed_rank[rank]++;
#pragma omp critical
        cache_map_[block->index()] = collocation_map;
    }

    size_t saved_size = std::accumulate(saved_size_rank.begin(), saved_size_rank.end(), 0.0);
    size_t ncomputed = std::accumulate(ncomputed_rank.begin(), ncomputed_rank.end(), 0.0);

    double gib_saved = 8.0 * (double)saved_size / 1024.0 / 1024.0 / 1024.0;
    double fraction = (double)ncomputed / grid_->blocks().size() * 100;
    if (print_) {
        outfile->Printf("  Cached %.1lf%% of DFT collocation blocks in %.3lf [GiB].\n\n", fraction, gib_saved);
    }
}
void VBase::prepare_vv10_cache(DFTGrid& nlgrid, SharedMatrix D,
                               std::vector<std::map<std::string, SharedVector>>& vv10_cache,
                               std::vector<std::shared_ptr<PointFunctions>>& nl_point_workers, int ansatz) {
    // Densities should be set by the calling functional
    int rank = 0;

    // Build local points workers as they max_points/max_funcs may differ
    const int max_points = nlgrid.max_points();
    const int max_functions = nlgrid.max_functions();

    for (size_t i = 0; i < num_threads_; i++) {
        // Need a points worker per thread, only need RKS-like terms
        auto point_tmp = std::make_shared<RKSFunctions>(primary_, max_points, max_functions);
        point_tmp->set_ansatz(ansatz);
        point_tmp->set_pointers(D);
        nl_point_workers.push_back(point_tmp);
    }

    // => Make the return and "interior" cache <=
    std::vector<std::map<std::string, SharedVector>> vv10_tmp_cache;
    vv10_tmp_cache.resize(nlgrid.blocks().size());

#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < nlgrid.blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Get workers and compute data
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = nl_point_workers[rank];
        std::shared_ptr<BlockOPoints> block = nlgrid.blocks()[Q];
        // printf("Block %zu\n", Q);

        pworker->compute_points(block);
        vv10_tmp_cache[Q] =
            fworker->compute_vv10_cache(pworker->point_values(), block, vv10_rho_cutoff_, block->npoints(), false);
    }

    // Stitch the cache together to make a single contiguous cache
    size_t total_size = 0;
    for (auto cache : vv10_tmp_cache) {
        total_size += cache["W"]->dimpi()[0];
    }

    // printf("VV10 NL Total size %zu\n", total_size);

    // Leave this as a vector of maps in case we ever revisit the on-the fly manipulation
    vv10_cache.resize(1);
    vv10_cache[0]["W"] = std::make_shared<Vector>("W Grid points", total_size);
    vv10_cache[0]["X"] = std::make_shared<Vector>("X Grid points", total_size);
    vv10_cache[0]["Y"] = std::make_shared<Vector>("Y Grid points", total_size);
    vv10_cache[0]["Z"] = std::make_shared<Vector>("Z Grid points", total_size);
    vv10_cache[0]["RHO"] = std::make_shared<Vector>("RHO Grid points", total_size);
    vv10_cache[0]["W0"] = std::make_shared<Vector>("W0 Grid points", total_size);
    vv10_cache[0]["KAPPA"] = std::make_shared<Vector>("KAPPA Grid points", total_size);

    double* w_vecp = vv10_cache[0]["W"]->pointer();
    double* x_vecp = vv10_cache[0]["X"]->pointer();
    double* y_vecp = vv10_cache[0]["Y"]->pointer();
    double* z_vecp = vv10_cache[0]["Z"]->pointer();
    double* rho_vecp = vv10_cache[0]["RHO"]->pointer();
    double* w0_vecp = vv10_cache[0]["W0"]->pointer();
    double* kappa_vecp = vv10_cache[0]["KAPPA"]->pointer();

    size_t offset = 0;
    for (auto cache : vv10_tmp_cache) {
        size_t csize = cache["W"]->dimpi()[0];
        C_DCOPY(csize, cache["W"]->pointer(), 1, (w_vecp + offset), 1);
        C_DCOPY(csize, cache["X"]->pointer(), 1, (x_vecp + offset), 1);
        C_DCOPY(csize, cache["Y"]->pointer(), 1, (y_vecp + offset), 1);
        C_DCOPY(csize, cache["Z"]->pointer(), 1, (z_vecp + offset), 1);
        C_DCOPY(csize, cache["RHO"]->pointer(), 1, (rho_vecp + offset), 1);
        C_DCOPY(csize, cache["W0"]->pointer(), 1, (w0_vecp + offset), 1);
        C_DCOPY(csize, cache["KAPPA"]->pointer(), 1, (kappa_vecp + offset), 1);

        offset += csize;
    }
}
double VBase::vv10_nlc(SharedMatrix D, SharedMatrix ret) {
    timer_on("V: VV10");
    timer_on("Setup");

    // => VV10 Grid and Cache <=
    std::map<std::string, std::string> opt_map;
    opt_map["DFT_PRUNING_SCHEME"] = "FLAT";
    opt_map["DFT_GRID_NAME"] = options_.get_str("DFT_VV10_GRID_NAME");

    std::map<std::string, int> opt_int_map;
    opt_int_map["DFT_RADIAL_POINTS"] = options_.get_int("DFT_VV10_RADIAL_POINTS");
    opt_int_map["DFT_SPHERICAL_POINTS"] = options_.get_int("DFT_VV10_SPHERICAL_POINTS");

    DFTGrid nlgrid = DFTGrid(primary_->molecule(), primary_, opt_int_map, opt_map, options_);
    std::vector<std::map<std::string, SharedVector>> vv10_cache;
    std::vector<std::shared_ptr<PointFunctions>> nl_point_workers;
    prepare_vv10_cache(nlgrid, D, vv10_cache, nl_point_workers);

    timer_off("Setup");

    // => Setup info <=
    int rank = 0;
    const int max_functions = nlgrid.max_functions();
    double** Vp = ret->pointer();

    // VV10 temps
    std::vector<double> vv10_exc(num_threads_);

    // Build local points workers as they max_points/max_funcs may differ
    std::vector<SharedMatrix> V_local;
    for (size_t i = 0; i < num_threads_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
    }

// => Compute the kernel <=
// -11.948063
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < nlgrid.blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Get per rank-workers
        std::shared_ptr<BlockOPoints> block = nlgrid.blocks()[Q];
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = nl_point_workers[rank];

        // Compute Rho, Phi, etc
        pworker->compute_points(block);

        // Updates the vals map and returns the energy
        std::map<std::string, SharedVector> vals = fworker->values();

        parallel_timer_on("Kernel", rank);
        vv10_exc[rank] += fworker->compute_vv10_kernel(pworker->point_values(), vv10_cache, block);
        parallel_timer_off("Kernel", rank);

        parallel_timer_on("VV10 Fock", rank);

        // => LSDA and GGA contribution (symmetrized) <= //
        dft_integrators::rks_integrator(block, fworker, pworker, V_local[rank], 1);

        // => Unpacking <= //
        const std::vector<int>& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();
        double** V2p = V_local[rank]->pointer();

        for (int ml = 0; ml < nlocal; ml++) {
            int mg = function_map[ml];
            for (int nl = 0; nl < ml; nl++) {
                int ng = function_map[nl];
#pragma omp atomic update
                Vp[mg][ng] += V2p[ml][nl];
#pragma omp atomic update
                Vp[ng][mg] += V2p[ml][nl];
            }
#pragma omp atomic update
            Vp[mg][mg] += V2p[ml][ml];
        }
        parallel_timer_off("VV10 Fock", rank);
    }

    double vv10_e = std::accumulate(vv10_exc.begin(), vv10_exc.end(), 0.0);
    timer_off("V: VV10");
    return vv10_e;
}
SharedMatrix VBase::vv10_nlc_gradient(SharedMatrix D) {
    /* Not yet finished, missing several components*/
    throw PSIEXCEPTION("V: Cannot compute VV10 gradient contribution.");

    timer_on("V: VV10");
    timer_on("Setup");

    // => VV10 Grid and Cache <=
    std::map<std::string, std::string> opt_map;
    opt_map["DFT_PRUNING_SCHEME"] = "FLAT";
    opt_map["DFT_GRID_NAME"] = options_.get_str("DFT_VV10_GRID_NAME");
    // opt_map["DFT_NUCLEAR_SCHEME"] = "BECKE";

    std::map<std::string, int> opt_int_map;
    opt_int_map["DFT_RADIAL_POINTS"] = options_.get_int("DFT_VV10_RADIAL_POINTS");
    opt_int_map["DFT_SPHERICAL_POINTS"] = options_.get_int("DFT_VV10_SPHERICAL_POINTS");

    DFTGrid nlgrid = DFTGrid(primary_->molecule(), primary_, opt_int_map, opt_map, options_);
    std::vector<std::map<std::string, SharedVector>> vv10_cache;
    std::vector<std::shared_ptr<PointFunctions>> nl_point_workers;
    prepare_vv10_cache(nlgrid, D, vv10_cache, nl_point_workers, 2);

    timer_off("Setup");

    // => Setup info <=
    int rank = 0;
    const int max_functions = nlgrid.max_functions();
    const int max_points = nlgrid.max_points();
    const int natom = primary_->molecule()->natom();

    // VV10 temps
    std::vector<double> vv10_exc(num_threads_);

    // Per thread temporaries
    std::vector<SharedMatrix> G_local, U_local;
    for (size_t i = 0; i < num_threads_; i++) {
        G_local.push_back(std::make_shared<Matrix>("G Temp", natom, 3));
        U_local.push_back(std::make_shared<Matrix>("U Temp", max_points, max_functions));
    }

// => Compute the kernel <=
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < nlgrid.blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Get per rank-workers
        std::shared_ptr<BlockOPoints> block = nlgrid.blocks()[Q];
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = nl_point_workers[rank];
        const std::vector<int>& function_map = block->functions_local_to_global();
        const int nlocal = function_map.size();
        const int npoints = block->npoints();
        double** Tp = pworker->scratch()[0]->pointer();

        // Compute Rho, Phi, etc
        pworker->compute_points(block);

        // Updates the vals map and returns the energy
        std::map<std::string, SharedVector> vals = fworker->values();

        parallel_timer_on("Kernel", rank);
        vv10_exc[rank] += fworker->compute_vv10_kernel(pworker->point_values(), vv10_cache, block, npoints, true);
        parallel_timer_off("Kernel", rank);

        parallel_timer_on("V_xc gradient", rank);

        // => LSDA and GGA gradient contributions <= //
        dft_integrators::rks_gradient_integrator(primary_, block, fworker, pworker, G_local[rank], U_local[rank]);

        // => Grid gradient contributions <= //
        double** Gp = G_local[rank]->pointer();
        const double* x_grid = fworker->vv_value("GRID_WX")->pointer();
        const double* y_grid = fworker->vv_value("GRID_WY")->pointer();
        const double* z_grid = fworker->vv_value("GRID_WZ")->pointer();
        double** phi = pworker->basis_value("PHI")->pointer();
        double** phi_x = pworker->basis_value("PHI_X")->pointer();
        double** phi_y = pworker->basis_value("PHI_Y")->pointer();
        double** phi_z = pworker->basis_value("PHI_Z")->pointer();

        // These terms are incorrect until they are able to isolate blocks on a single atom due to
        // the requirement of the sum to not include blocks on the same atom
        for (int P = 0; P < npoints; P++) {
            std::fill(Tp[P], Tp[P] + nlocal, 0.0);
            C_DAXPY(nlocal, z_grid[P], phi[P], 1, Tp[P], 1);
        }
        for (int ml = 0; ml < nlocal; ml++) {
            int A = primary_->function_to_center(function_map[ml]);
            // Gp[A][0] += C_DDOT(npoints, &Tp[0][ml], max_functions, &phi_x[0][ml], max_functions);
            // Gp[A][1] += C_DDOT(npoints, &Tp[0][ml], max_functions, &phi_y[0][ml], max_functions);
            Gp[A][2] += C_DDOT(npoints, &Tp[0][ml], max_functions, &phi_z[0][ml], max_functions);
            // printf("Value %d %16.15lf\n", A, C_DDOT(npoints, &Tp[0][ml], max_functions, &phi_z[0][ml],
            // max_functions));
        }

        // printf("--\n");

        parallel_timer_off("V_xc gradient", rank);
    }

    // Sum up the matrix
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    for (auto const& val : G_local) {
        G->add(val);
    }
    G->print();
    G->zero();

    double vv10_e = std::accumulate(vv10_exc.begin(), vv10_exc.end(), 0.0);
    timer_off("V: VV10");
    return G;
}

SAP::SAP(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options)
    : VBase(functional, primary, options) {}
SAP::~SAP() {}
void SAP::initialize() {
    VBase::initialize();
    int max_points = grid_->max_points();
    int max_functions = grid_->max_functions();
    for (size_t i = 0; i < num_threads_; i++) {
        // Need a points worker per thread
        auto point_tmp = std::make_shared<SAPFunctions>(primary_, max_points, max_functions);
        // This is like LDA
        point_tmp->set_ansatz(0);
        point_tmp->set_cache_map(&cache_map_);
        point_workers_.push_back(point_tmp);
    }

    // Initialize symmetry
    auto integral = std::make_shared<IntegralFactory>(primary_);
    PetiteList pet(primary_, integral);
    AO2USO_ = SharedMatrix(pet.aotoso());
    USO2AO_ = AO2USO_->transpose();
    nbf_ = AO2USO_->rowspi()[0];
}
void SAP::finalize() { VBase::finalize(); }
void SAP::print_header() const {
    outfile->Printf("  ==> SAP guess <==\n\n");
    grid_->print("outfile", print_);
    if (print_ > 2) grid_->print_details("outfile", print_);
}
void SAP::compute_V(std::vector<SharedMatrix> ret) {
    timer_on("SAP: Form V");

    if (ret.size() != 1) {
        throw PSIEXCEPTION("SAP outputs only one V Matrix");
    }

    // Thread info
    int rank = 0;

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Per thread temporaries
    std::vector<SharedMatrix> V_local;
    for (size_t i = 0; i < num_threads_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
    }

    auto V_AO = std::make_shared<Matrix>("V AO Temp", nbf_, nbf_);
    double** Vp = V_AO->pointer();

    // Nuclear coordinates
    std::vector<double> nucx, nucy, nucz, nucZ;
    nucx.resize(primary_->molecule()->natom());
    nucy.resize(primary_->molecule()->natom());
    nucz.resize(primary_->molecule()->natom());
    nucZ.resize(primary_->molecule()->natom());
    for (size_t iatom = 0; iatom < nucx.size(); iatom++) {
        nucx[iatom] = primary_->molecule()->x(iatom);
        nucy[iatom] = primary_->molecule()->y(iatom);
        nucz[iatom] = primary_->molecule()->z(iatom);
        nucZ[iatom] = primary_->molecule()->Z(iatom);
    }

// Traverse the blocks of points
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Get per-rank workers
        std::shared_ptr<BlockOPoints> block = grid_->blocks()[Q];
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = point_workers_[rank];

        // Compute Rho, Phi, etc
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block, false);
        parallel_timer_off("Properties", rank);

        // Compute the SAP potential
        parallel_timer_on("Functional", rank);
        SharedVector sap_potential = std::make_shared<Vector>("sappot", block->npoints());
        for (int ip = 0; ip < block->npoints(); ip++) {
            // Coordinates of the point
            double xi = block->x()[ip];
            double yi = block->y()[ip];
            double zi = block->z()[ip];
            // and its potential
            double V = 0.0;

            // Loop over nuclei
            for (size_t iatom = 0; iatom < nucx.size(); iatom++) {
                // Distance to nucleus is
                double dx = xi - nucx[iatom];
                double dy = yi - nucy[iatom];
                double dz = zi - nucz[iatom];
                double r = sqrt(dx * dx + dy * dy + dz * dz);
                // and the SAP potential at this point is
                V -= ::sap_effective_charge(nucZ[iatom], r) / r;
            }

            // Store
            (*sap_potential)[ip] = V;
        }

        parallel_timer_off("Functional", rank);

        if (debug_ > 4) {
            block->print("outfile", debug_);
            pworker->print("outfile", debug_);
        }

        parallel_timer_on("V_xc", rank);

        // => LSDA contribution (symmetrized) <= //
        dft_integrators::sap_integrator(block, sap_potential, pworker, V_local[rank]);

        // => Unpacking <= //
        double** V2p = V_local[rank]->pointer();
        const std::vector<int>& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        for (int ml = 0; ml < nlocal; ml++) {
            int mg = function_map[ml];
            for (int nl = 0; nl < ml; nl++) {
                int ng = function_map[nl];
#pragma omp atomic update
                Vp[mg][ng] += V2p[ml][nl];
#pragma omp atomic update
                Vp[ng][mg] += V2p[ml][nl];
            }
#pragma omp atomic update
            Vp[mg][mg] += V2p[ml][ml];
        }
        parallel_timer_off("V_xc", rank);
    }

    // Set the result
    if (AO2USO_) {
        ret[0]->apply_symmetry(V_AO, AO2USO_);
    } else {
        ret[0]->copy(V_AO);
    }
    timer_off("SAP: Form V");
}

RV::RV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options)
    : VBase(functional, primary, options) {}
RV::~RV() {}
void RV::initialize() {
    VBase::initialize();
    int max_points = grid_->max_points();
    int max_functions = grid_->max_functions();
    for (size_t i = 0; i < num_threads_; i++) {
        // Need a points worker per thread
        auto point_tmp = std::make_shared<RKSFunctions>(primary_, max_points, max_functions);
        point_tmp->set_ansatz(functional_->ansatz());
        point_tmp->set_cache_map(&cache_map_);
        point_workers_.push_back(point_tmp);
    }
}
void RV::finalize() { VBase::finalize(); }
void RV::print_header() const { VBase::print_header(); }
void RV::compute_V(std::vector<SharedMatrix> ret) {
    // => Validate object <=
    timer_on("RV: Form V");
    
    if ((D_AO_.size() != 1) || (ret.size() != 1)) {
        throw PSIEXCEPTION("V: RKS should have only one D/V Matrix");
    }
    
    // => Special BrianQC Logic <=
#ifdef USING_BrianQC
    if (brianEnable and brianEnableDFT) {
        double DFTEnergy;
        
        brianSCFBuildFockDFT(&brianCookie,
            D_AO_[0]->get_pointer(0),
            nullptr,
            ret[0]->get_pointer(0),
            nullptr,
            &DFTEnergy
        );
        checkBrian();
        
        quad_values_["VV10"] = 0.0; // NOTE: BrianQC doesn't compute the VV10 term separately, it just includes it in the DFT energy term
        quad_values_["FUNCTIONAL"] = DFTEnergy;
        quad_values_["RHO_A"] = 0.0;
        quad_values_["RHO_AX"] = 0.0;
        quad_values_["RHO_AY"] = 0.0;
        quad_values_["RHO_AZ"] = 0.0;
        quad_values_["RHO_B"] = 0.0;
        quad_values_["RHO_BX"] = 0.0;
        quad_values_["RHO_BY"] = 0.0;
        quad_values_["RHO_BZ"] = 0.0;
        
        return;
    }
#endif

    // => Initialize variables, esp. pointers and matrices <=
    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Setup the pointers
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0]);
    }

    // Per thread temporaries
    std::vector<SharedMatrix> V_local;
    for (size_t i = 0; i < num_threads_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
    }

    auto V_AO = std::make_shared<Matrix>("V AO Temp", nbf_, nbf_);
    auto Vp = V_AO->pointer();

    std::vector<double> functionalq(num_threads_);
    std::vector<double> rhoaq(num_threads_);
    std::vector<double> rhoaxq(num_threads_);
    std::vector<double> rhoayq(num_threads_);
    std::vector<double> rhoazq(num_threads_);

// VV10 kernel data if requested

    // => Compute V <=
// Traverse the blocks of points
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Define block/thread-specific variables <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // Get per-rank workers
        auto block = grid_->blocks()[Q];
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];

        // ==> Compute rho, gamma, etc. for block <==
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block, false);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <==
        parallel_timer_on("Functional", rank);
        fworker->compute_functional(pworker->point_values());
        parallel_timer_off("Functional", rank);

        if (debug_ > 4) {
            block->print("outfile", debug_);
            pworker->print("outfile", debug_);
        }

        parallel_timer_on("V_xc", rank);

        // ==> Compute quadrature values <== //
        auto qvals = dft_integrators::rks_quadrature_integrate(block, fworker, pworker);
        functionalq[rank] += qvals[0];
        rhoaq[rank] += qvals[1];
        rhoaxq[rank] += qvals[2];
        rhoayq[rank] += qvals[3];
        rhoazq[rank] += qvals[4];

        // ==> LSDA, GGA, and meta contribution (symmetrized) <== //
        dft_integrators::rks_integrator(block, fworker, pworker, V_local[rank]);

        // ==> Unpacking <== //
        auto V2p = V_local[rank]->pointer();
        const auto& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        for (int ml = 0; ml < nlocal; ml++) {
            int mg = function_map[ml];
            for (int nl = 0; nl < ml; nl++) {
                int ng = function_map[nl];
#pragma omp atomic update
                Vp[mg][ng] += V2p[ml][nl];
#pragma omp atomic update
                Vp[ng][mg] += V2p[ml][nl];
            }
#pragma omp atomic update
            Vp[mg][mg] += V2p[ml][ml];
        }
        parallel_timer_off("V_xc", rank);
    }

    // Do we need VV10?
    double vv10_e = 0.0;
    if (functional_->needs_vv10()) {
        vv10_e = vv10_nlc(D_AO_[0], V_AO);
    }

    // Set the result
    if (AO2USO_) {
        ret[0]->apply_symmetry(V_AO, AO2USO_);
    } else {
        ret[0]->copy(V_AO);
    }

    quad_values_["VV10"] = vv10_e;
    quad_values_["FUNCTIONAL"] = std::accumulate(functionalq.begin(), functionalq.end(), 0.0);
    quad_values_["RHO_A"] = std::accumulate(rhoaq.begin(), rhoaq.end(), 0.0);
    quad_values_["RHO_AX"] = std::accumulate(rhoaxq.begin(), rhoaxq.end(), 0.0);
    quad_values_["RHO_AY"] = std::accumulate(rhoayq.begin(), rhoayq.end(), 0.0);
    quad_values_["RHO_AZ"] = std::accumulate(rhoazq.begin(), rhoazq.end(), 0.0);
    quad_values_["RHO_B"] = quad_values_["RHO_A"];
    quad_values_["RHO_BX"] = quad_values_["RHO_AX"];
    quad_values_["RHO_BY"] = quad_values_["RHO_AY"];
    quad_values_["RHO_BZ"] = quad_values_["RHO_AZ"];

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => Numerical Integrals <=\n\n");
        outfile->Printf("    VV10 Value:         %24.16E\n", quad_values_["VV10"]);
        outfile->Printf("    Functional Value:   %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a> : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b> : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }
    timer_off("RV: Form V");
}

std::vector<SharedMatrix> RV::compute_fock_derivatives() {
    timer_on("RV: Form Fx");

    int natoms = primary_->molecule()->natom();
    std::vector<SharedMatrix> Vx(3*natoms);
    for(int n = 0; n < 3*natoms; ++n)
        Vx[n] = std::make_shared<Matrix>("Vx for Perturbation " + std::to_string(n), nbf_, nbf_);
    if (D_AO_.size() != 1) {
        throw PSIEXCEPTION("DFT Hessian: RKS should have only one D Matrix");
    }

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("DFT Hessian: RKS cannot compute VV10 Fx contribution.");
    }

    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    int old_func_deriv = functional_->deriv();
    int old_point_deriv = point_workers_[0]->deriv();

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Set pointers to SCF density. The basis-derivative terms need one more
    // collocation derivative than the potential itself: second derivatives
    // for the GGA gradient and meta kinetic fields and seeds.
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0]);
        point_workers_[i]->set_deriv(ansatz >= 1 ? 2 : 1);
    }

    // Per [R]ank quantities: the left-factor accumulator T0 (contracted
    // against phi) and, for GGA/meta, T1-T3 (contracted against grad phi),
    // plus the density-contracted collocations U0 = phi D, Ui = dphi_i D.
    std::vector<SharedMatrix> R_Vx_local;
    std::vector<std::vector<SharedMatrix>> R_T_local(num_threads_), R_U_local(num_threads_);
    for (size_t i = 0; i < num_threads_; i++) {
        R_Vx_local.push_back(std::make_shared<Matrix>("Vx Temp", max_functions, max_functions));
        int nmat = (ansatz >= 1 ? 4 : 1);
        for (int j = 0; j < nmat; j++) {
            R_T_local[i].push_back(std::make_shared<Matrix>("T Temp", max_points, max_functions));
            R_U_local[i].push_back(std::make_shared<Matrix>("U Temp", max_points, max_functions));
        }
        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

// Traverse the blocks of points
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // => Setup <= //
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = point_workers_[rank];
        double **Vx_localp = R_Vx_local[rank]->pointer();

        std::shared_ptr<BlockOPoints> block = grid_->blocks()[Q];
        int npoints = block->npoints();
        double* w = block->w();
        const std::vector<int>& function_map = block->functions_local_to_global();
        double** Dp = pworker->D_scratch()[0]->pointer();
        int nlocal = function_map.size();

        // Compute Rho, Phi, etc
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // Compute functional values

        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);
        parallel_timer_off("Functional", rank);

        // => Grab quantities <= //
        // LDA
        auto phi = pworker->basis_value("PHI")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_aa = vals["V_RHO_A_RHO_A"]->pointer();
        size_t coll_funcs = pworker->basis_value("PHI")->ncol();

        // First basis derivatives, always needed for the density derivative
        double** phi_i[3];
        phi_i[0] = pworker->basis_value("PHI_X")->pointer();
        phi_i[1] = pworker->basis_value("PHI_Y")->pointer();
        phi_i[2] = pworker->basis_value("PHI_Z")->pointer();

        // GGA
        double* rho_g[3];
        double* v_gamma = nullptr;
        double* v2_rho_gamma = nullptr;
        double* v2_gamma_gamma = nullptr;
        // second basis derivatives, packed (xx, xy, xz, yy, yz, zz);
        // phi_ij[x][i] = d/dx d/di phi
        double** phi_hess[6];
        int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
        if (ansatz >= 1) {
            rho_g[0] = pworker->point_value("RHO_AX")->pointer();
            rho_g[1] = pworker->point_value("RHO_AY")->pointer();
            rho_g[2] = pworker->point_value("RHO_AZ")->pointer();
            v_gamma = vals["V_GAMMA_AA"]->pointer();
            v2_rho_gamma = vals["V_RHO_A_GAMMA_AA"]->pointer();
            v2_gamma_gamma = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
            phi_hess[0] = pworker->basis_value("PHI_XX")->pointer();
            phi_hess[1] = pworker->basis_value("PHI_XY")->pointer();
            phi_hess[2] = pworker->basis_value("PHI_XZ")->pointer();
            phi_hess[3] = pworker->basis_value("PHI_YY")->pointer();
            phi_hess[4] = pworker->basis_value("PHI_YZ")->pointer();
            phi_hess[5] = pworker->basis_value("PHI_ZZ")->pointer();
        }

        // Meta
        double* v_tau = nullptr;
        double* v2_rho_tau = nullptr;
        double* v2_gamma_tau = nullptr;
        double* v2_tau_tau = nullptr;
        if (ansatz >= 2) {
            v_tau = vals["V_TAU_A"]->pointer();
            v2_rho_tau = vals["V_RHO_A_TAU_A"]->pointer();
            v2_gamma_tau = vals["V_GAMMA_AA_TAU_A"]->pointer();
            v2_tau_tau = vals["V_TAU_A_TAU_A"]->pointer();
        }

        // Zero out the functional derivatives where the density is small
        for (int P = 0; P < npoints; P++) {
            if (std::fabs(rho_a[P]) < v2_rho_cutoff_) {
                v_rho_a[P] = 0.0;
                v_rho_aa[P] = 0.0;
                if (ansatz >= 1) {
                    v_gamma[P] = 0.0;
                    v2_rho_gamma[P] = 0.0;
                    v2_gamma_gamma[P] = 0.0;
                }
                if (ansatz >= 2) {
                    v_tau[P] = 0.0;
                    v2_rho_tau[P] = 0.0;
                    v2_gamma_tau[P] = 0.0;
                    v2_tau_tau[P] = 0.0;
                }
            }
        }

        // => Density-contracted collocations, shared by all atoms <= //
        // U0 = phi D; Ui = dphi_i D  (D is the alpha density)
        double** U0p = R_U_local[rank][0]->pointer();
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dp[0], max_functions, 0.0, U0p[0],
                max_functions);
        double** Uip[3] = {nullptr, nullptr, nullptr};
        if (ansatz >= 1) {
            for (int i = 0; i < 3; i++) {
                Uip[i] = R_U_local[rank][i + 1]->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dp[0], max_functions, 0.0,
                        Uip[i][0], max_functions);
            }
        }

        double** T0p = R_T_local[rank][0]->pointer();
        double** Tip[3] = {nullptr, nullptr, nullptr};
        if (ansatz >= 1) {
            for (int i = 0; i < 3; i++) Tip[i] = R_T_local[rank][i + 1]->pointer();
        }

        for(int atom = 0; atom < primary_->molecule()->natom(); ++atom){
            // Find first and last basis functions on this atom, from the subset of bfs being handled by this block of points
            auto first_func_iter = std::find_if(function_map.begin(), function_map.end(), [&](int i) {return primary_->function_to_center(i) == atom;});
            if(first_func_iter == function_map.end()) continue;
            auto last_func_riter = std::find_if(function_map.rbegin(), function_map.rend(), [&](int i) {return primary_->function_to_center(i) == atom;});
            if(last_func_riter == function_map.rend()) continue;
            auto last_func_iter = last_func_riter.base(); // convert to forward iterator

            int first_func_addr = std::distance(function_map.begin(), first_func_iter);
            int nfuncs = std::distance(first_func_iter, last_func_iter);
            int off = first_func_addr;

            for (int x = 0; x < 3; x++) {
                // This routine returns the FULL derivative of the alpha Fock
                // matrix with respect to the perturbation, at fixed density
                // and fixed grid. The accumulation below visits every (m, n)
                // pair from both sides, doubling the (T + T^t) assembly.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0p[P], T0p[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        for (int i = 0; i < 3; i++) std::fill(Tip[i][P], Tip[i][P] + nlocal, 0.0);
                    }

                    // plumbing: the atom-restricted fixed-grid perturbed fields
                    double rho_k = -4.0 * C_DDOT(nfuncs, &U0p[P][off], 1, &phi_i[x][P][off], 1);
                    double grad_k[3] = {0.0, 0.0, 0.0};
                    double tau_k = 0.0;
                    if (ansatz >= 1) {
                        for (int i = 0; i < 3; i++) {
                            grad_k[i] = -4.0 * (C_DDOT(nfuncs, &U0p[P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1)
                                                + C_DDOT(nfuncs, &Uip[i][P][off], 1, &phi_i[x][P][off], 1));
                            if (ansatz >= 2)
                                tau_k += C_DDOT(nfuncs, &Uip[i][P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1);
                        }
                        tau_k *= -2.0;
                    }

                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_fock(mgga_tau), restricted] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    // Reproduce with: python -m xckernel.psi4backend --fx
                    // Physics source: the geometric derivative of the
                    // symbolic tower (basis class, fixed grid); the
                    // intermediates are IR compaction output.
                    double dot_grad_rho_grad_rho_p1 = 0.0;
                    if (ansatz >= 1) dot_grad_rho_grad_rho_p1 = rho_g[0][P] * grad_k[0] + rho_g[1][P] * grad_k[1] + rho_g[2][P] * grad_k[2];
                    double hsum_grad_rho_0 = 0.0;
                    if (ansatz >= 1) {
                        hsum_grad_rho_0 += 4 * dot_grad_rho_grad_rho_p1 * v2_gamma_gamma[P] * w[P];
                        hsum_grad_rho_0 += 2 * rho_k * v2_rho_gamma[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        hsum_grad_rho_0 += 4 * tau_k * v2_gamma_tau[P] * w[P];
                    }
                    double c;
                    // field (phi, phi) pattern at quarter weight
                    c = 0.0;
                    c += 0.25 * rho_k * v_rho_aa[P] * w[P];
                    if (ansatz >= 1) {
                        c += 0.5 * dot_grad_rho_grad_rho_p1 * v2_rho_gamma[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += 0.5 * tau_k * v2_rho_tau[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0p[P], 1);
                    // field (dphi_x, phi) + transpose at half weight
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += grad_k[0] * v_gamma[P] * w[P];
                        c += 0.5 * hsum_grad_rho_0 * rho_g[0][P];
                    }
                    C_DAXPY(nlocal, c, phi_i[0][P], 1, T0p[P], 1);
                    // field (dphi_y, phi) + transpose at half weight
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += grad_k[1] * v_gamma[P] * w[P];
                        c += 0.5 * hsum_grad_rho_0 * rho_g[1][P];
                    }
                    C_DAXPY(nlocal, c, phi_i[1][P], 1, T0p[P], 1);
                    // field (dphi_z, phi) + transpose at half weight
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += grad_k[2] * v_gamma[P] * w[P];
                        c += 0.5 * hsum_grad_rho_0 * rho_g[2][P];
                    }
                    C_DAXPY(nlocal, c, phi_i[2][P], 1, T0p[P], 1);
                    // field (dphi_x, dphi_x) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_k * v2_rho_tau[P] * w[P];
                            c += 0.5 * tau_k * v2_tau_tau[P] * w[P];
                            c += 0.5 * dot_grad_rho_grad_rho_p1 * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, Tip[0][P], 1);
                    }
                    // field (dphi_y, dphi_y) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_k * v2_rho_tau[P] * w[P];
                            c += 0.5 * tau_k * v2_tau_tau[P] * w[P];
                            c += 0.5 * dot_grad_rho_grad_rho_p1 * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, Tip[1][P], 1);
                    }
                    // field (dphi_z, dphi_z) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_k * v2_rho_tau[P] * w[P];
                            c += 0.5 * tau_k * v2_tau_tau[P] * w[P];
                            c += 0.5 * dot_grad_rho_grad_rho_p1 * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, Tip[2][P], 1);
                    }
                    // atom-restricted seed patterns at half weight;
                    // each masked factor carries the -d/dr sign
                    // seed (dchi_gA, chi)
                    c = 0.0;
                    c += -0.5 * v_rho_a[P] * w[P];
                    C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &T0p[P][off], 1);
                    // seed (dchi_gA, dchi[0])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[0][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tip[0][P][off], 1);
                    }
                    // seed (dchi_gA, dchi[1])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[1][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tip[1][P][off], 1);
                    }
                    // seed (dchi_gA, dchi[2])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[2][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tip[2][P][off], 1);
                    }
                    // seed (ddchi_gA[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[0][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &T0p[P][off], 1);
                    }
                    // seed (ddchi_gA[0], dchi[0])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &Tip[0][P][off], 1);
                    }
                    // seed (ddchi_gA[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[1][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &T0p[P][off], 1);
                    }
                    // seed (ddchi_gA[1], dchi[1])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &Tip[1][P][off], 1);
                    }
                    // seed (ddchi_gA[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -1 * rho_g[2][P] * v_gamma[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &T0p[P][off], 1);
                    }
                    // seed (ddchi_gA[2], dchi[2])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &Tip[2][P][off], 1);
                    }
                    // ==> END GENERATED CODE <==
                }

                // => Contract the left factors against their right-side collocations <= //
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0p[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tip[i][0], max_functions, phi_i[i][0],
                                coll_funcs, 1.0, Vx_localp[0], max_functions);
                    }
                }

                // => Accumulate the result, completing each pattern with its adjoint <= //
                double **Vxp = Vx[3*atom + x]->pointer();
                for (int ml = 0; ml < nlocal; ml++) {
                    int mg = function_map[ml];
                    for (int nl = 0; nl < nlocal; nl++) {
                        int ng = function_map[nl];
                        double result = Vx_localp[ml][nl] + Vx_localp[nl][ml];
#pragma omp atomic update
                         Vxp[mg][ng] += result;
#pragma omp atomic update
                         Vxp[ng][mg] += result;
                    }
                }
            }
        }

        // => Quadrature response of the Fock derivative (DFT_GRID_RESPONSE):
        //    the weight class dw_X f_mn and the grid-motion class
        //    w d_d f_mn, making this routine the TOTAL dV/dX at fixed
        //    density. f_mn is the potential integrand
        //    v_rho phi phi + 2 v_gamma sum_i d_i rho (dphi_i phi + phi dphi_i)
        //    + v_tau sum_i dphi_i dphi_i. <= //
        if (grid_response_) {
            int Ag = block->parent_atom();  // throws for non-atomic blocking
            int natom3 = 3 * primary_->molecule()->natom();
            auto dw_mat = std::make_shared<Matrix>("dw", natom3, max_points);
            grid_->compute_weight_gradient(block, dw_mat);
            auto dwp = dw_mat->pointer();

            // plumbing: per-point spatial field derivatives (TRUE total
            // d rho / dd rho / d tau; the generated regions fold the
            // Psi4 conventions)
            std::vector<double> drho(3 * npoints), dtau(3 * npoints, 0.0), ddrho6(6 * npoints, 0.0);
            static const int kx6[6] = {0, 0, 0, 1, 1, 2};
            static const int ky6[6] = {0, 1, 2, 1, 2, 2};
            for (int P = 0; P < npoints; P++) {
                if (ansatz >= 1) {
                    for (int k = 0; k < 6; k++)
                        ddrho6[6 * P + k] = 4.0 * (C_DDOT(nlocal, Uip[kx6[k]][P], 1, phi_i[ky6[k]][P], 1)
                                                   + C_DDOT(nlocal, U0p[P], 1, phi_hess[k][P], 1));
                    for (int d = 0; d < 3; d++) {
                        drho[3 * P + d] = rho_g[d][P];
                        if (ansatz >= 2)
                            for (int i = 0; i < 3; i++)
                                dtau[3 * P + d] +=
                                    2.0 * C_DDOT(nlocal, Uip[i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                    }
                } else {
                    for (int d = 0; d < 3; d++) drho[3 * P + d] = 4.0 * C_DDOT(nlocal, U0p[P], 1, phi_i[d][P], 1);
                }
            }

            auto scatter = [&](int X) {
                double** Vxp = Vx[X]->pointer();
                for (int ml = 0; ml < nlocal; ml++) {
                    int mg = function_map[ml];
                    for (int nl = 0; nl < nlocal; nl++) {
                        int ng = function_map[nl];
                        double result = Vx_localp[ml][nl] + Vx_localp[nl][ml];
#pragma omp atomic update
                        Vxp[mg][ng] += result;
                    }
                }
            };

            // ==> weight class <== //
            for (int X = 0; X < natom3; X++) {
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: fock(mgga_tau) weight class, restricted] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0p[P], T0p[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tip[0][P], Tip[0][P] + nlocal, 0.0);
                        std::fill(Tip[1][P], Tip[1][P] + nlocal, 0.0);
                        std::fill(Tip[2][P], Tip[2][P] + nlocal, 0.0);
                    }
                    if (std::fabs(rho_a[P]) <= v2_rho_cutoff_) continue;
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * dwp[X][P] * v_rho_a[P];
                    C_DAXPY(nlocal, c, phi[P], 1, T0p[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * dwp[X][P] * rho_g[0][P] * v_gamma[P];
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0p[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * dwp[X][P] * rho_g[1][P] * v_gamma[P];
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0p[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * dwp[X][P] * rho_g[2][P] * v_gamma[P];
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0p[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tip[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tip[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tip[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0p[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tip[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(X);
            }

            // ==> grid-motion class (parent atom only) <== //
            for (int d = 0; d < 3; d++) {
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_gradient(fock(mgga_tau)), restricted] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0p[P], T0p[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tip[0][P], Tip[0][P] + nlocal, 0.0);
                        std::fill(Tip[1][P], Tip[1][P] + nlocal, 0.0);
                        std::fill(Tip[2][P], Tip[2][P] + nlocal, 0.0);
                    }
                    if (std::fabs(rho_a[P]) <= v2_rho_cutoff_) continue;
                    double dot_dgrad_rho_g_grad_rho = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_g_grad_rho = ddrho6[6 * P + hess_addr[d][0]] * rho_g[0][P] + ddrho6[6 * P + hess_addr[d][1]] * rho_g[1][P] + ddrho6[6 * P + hess_addr[d][2]] * rho_g[2][P];
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * drho[3 * P + d] * v_rho_aa[P] * w[P];
                    if (ansatz >= 1) {
                        c += dot_dgrad_rho_g_grad_rho * v2_rho_gamma[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += dtau[3 * P + d] * v2_rho_tau[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0p[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * ddrho6[6 * P + hess_addr[d][0]] * v_gamma[P] * w[P];
                        c += 2 * drho[3 * P + d] * rho_g[0][P] * v2_rho_gamma[P] * w[P];
                        c += 4 * dot_dgrad_rho_g_grad_rho * rho_g[0][P] * v2_gamma_gamma[P] * w[P];
                        if (ansatz >= 2) {
                            c += 4 * dtau[3 * P + d] * rho_g[0][P] * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0p[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * ddrho6[6 * P + hess_addr[d][1]] * v_gamma[P] * w[P];
                        c += 2 * drho[3 * P + d] * rho_g[1][P] * v2_rho_gamma[P] * w[P];
                        c += 4 * dot_dgrad_rho_g_grad_rho * rho_g[1][P] * v2_gamma_gamma[P] * w[P];
                        if (ansatz >= 2) {
                            c += 4 * dtau[3 * P + d] * rho_g[1][P] * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0p[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * ddrho6[6 * P + hess_addr[d][2]] * v_gamma[P] * w[P];
                        c += 2 * drho[3 * P + d] * rho_g[2][P] * v2_rho_gamma[P] * w[P];
                        c += 4 * dot_dgrad_rho_g_grad_rho * rho_g[2][P] * v2_gamma_gamma[P] * w[P];
                        if (ansatz >= 2) {
                            c += 4 * dtau[3 * P + d] * rho_g[2][P] * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0p[P], 1);
                    }
                    // (dchi_g, chi)
                    c = 0.0;
                    c += v_rho_a[P] * w[P];
                    C_DAXPY(nlocal, c, phi_i[d][P], 1, T0p[P], 1);
                    // (ddchi_g[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * rho_g[0][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr[d][0]][P], 1, T0p[P], 1);
                    }
                    // (ddchi_g[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * rho_g[1][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr[d][1]][P], 1, T0p[P], 1);
                    }
                    // (ddchi_g[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += 2 * rho_g[2][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr[d][2]][P], 1, T0p[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[3 * P + d] * v2_rho_tau[P] * w[P];
                            c += dtau[3 * P + d] * v2_tau_tau[P] * w[P];
                            c += dot_dgrad_rho_g_grad_rho * v2_gamma_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tip[0][P], 1);
                        }
                        // (dchi_g, dchi[0])
                        c = 0.0;
                        c += 2 * rho_g[0][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tip[0][P], 1);
                        // (ddchi_g[0], dchi[0])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr[d][0]][P], 1, Tip[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[3 * P + d] * v2_rho_tau[P] * w[P];
                            c += dtau[3 * P + d] * v2_tau_tau[P] * w[P];
                            c += dot_dgrad_rho_g_grad_rho * v2_gamma_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tip[1][P], 1);
                        }
                        // (dchi_g, dchi[1])
                        c = 0.0;
                        c += 2 * rho_g[1][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tip[1][P], 1);
                        // (ddchi_g[1], dchi[1])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr[d][1]][P], 1, Tip[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[3 * P + d] * v2_rho_tau[P] * w[P];
                            c += dtau[3 * P + d] * v2_tau_tau[P] * w[P];
                            c += dot_dgrad_rho_g_grad_rho * v2_gamma_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tip[2][P], 1);
                        }
                        // (dchi_g, dchi[2])
                        c = 0.0;
                        c += 2 * rho_g[2][P] * v_gamma[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tip[2][P], 1);
                        // (ddchi_g[2], dchi[2])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr[d][2]][P], 1, Tip[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0p[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tip[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(3 * Ag + d);
            }
        }
    }

    // Reset the workers
    for (size_t i = 0; i < num_threads_; i++) {
        functional_workers_[i]->set_deriv(old_func_deriv);
        functional_workers_[i]->allocate();
        point_workers_[i]->set_deriv(old_point_deriv);
    }
    timer_off("RV: Form Fx");
    return Vx;
}

void RV::compute_Vx_full(std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret, bool singlet) {
    timer_on("RV: Form Vx");

    // => Validate object / inputs <=
    if (D_AO_.size() != 1) {
        throw PSIEXCEPTION("Vx: RKS should have only one D Matrix");
    }
    if ((Dx.size() != ret.size()) || (Dx.size() == 0)) {
        throw PSIEXCEPTION("Vx: RKS input and output sizes should be the same.");
    }

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("Vx: RKS cannot compute VV10 Vx contribution.");
    }

    // => Initialize variables, esp. pointers and matrices <=
    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    auto old_point_deriv = point_workers_[0]->deriv();
    auto old_func_deriv = functional_->deriv();

    // How many functions are there (for lda in Vtemp, T)
    auto max_functions = grid_->max_functions();
    auto max_points = grid_->max_points();

    // Set pointers to SCF density
    for (const auto& worker: point_workers_) {
        worker->set_pointers(D_AO_[0]);
    }

    // Create vector of AO-basis densities
    std::vector<SharedMatrix> Dx_vec;
    for (const auto& D: Dx) {
        if (D->nirrep() != 1) {
            auto Dx_mat = std::make_shared<Matrix>("D AO temp", nbf_, nbf_);
            Dx_mat->remove_symmetry(D, USO2AO_);
            Dx_vec.push_back(Dx_mat);
        } else {
            Dx_vec.push_back(D);
        }
    }

    // Per [R]ank quantities
    std::vector<SharedMatrix> R_Vx_local, R_Dx_local, R_Dsum_local;
    std::vector<std::shared_ptr<Vector>> R_rho_k, R_rho_k_x, R_rho_k_y, R_rho_k_z, R_gamma_k, R_tau_k;
    for (size_t i = 0; i < num_threads_; i++) {
        R_Vx_local.push_back(std::make_shared<Matrix>("Vx Temp", max_functions, max_functions));
        R_Dx_local.push_back(std::make_shared<Matrix>("Dk Temp", max_functions, max_functions));

        R_rho_k.push_back(std::make_shared<Vector>("Rho K Temp", max_points));

        if (ansatz >= 1) {
            R_rho_k_x.push_back(std::make_shared<Vector>("RHO K X Temp", max_points));
            R_rho_k_y.push_back(std::make_shared<Vector>("RHO K Y Temp", max_points));
            R_rho_k_z.push_back(std::make_shared<Vector>("Rho K Z Temp", max_points));
            R_gamma_k.push_back(std::make_shared<Vector>("Gamma K Temp", max_points));
        }

        if (ansatz >= 2) {
            R_Dsum_local.push_back(std::make_shared<Matrix>("Dk Sym Temp", max_functions, max_functions));
            R_tau_k.push_back(std::make_shared<Vector>("Tau K Temp", max_points));
        }

        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

    // Output quantities
    std::vector<SharedMatrix> Vx_AO;
    for (size_t i = 0; i < Dx.size(); i++) {
        Vx_AO.push_back(std::make_shared<Matrix>("Vx AO Temp", nbf_, nbf_));
    }

    // => Compute Vx <=
    // Remember that this function computes the α block of the output, divided by 2.
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Define block/thread-specific variables <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // => Setup <= //
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto Vx_localp = R_Vx_local[rank]->pointer();
        auto Dx_localp = R_Dx_local[rank]->pointer();

        // => Compute blocks <= //
        auto Tp = pworker->scratch()[0]->pointer();

        auto block = grid_->blocks()[Q];
        auto npoints = block->npoints();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        auto nlocal = function_map.size();

        // ==> Compute rho, gamma, etc. for block <==
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <==
        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints, singlet);
        parallel_timer_off("Functional", rank);

        // ==> Define pointers to intermediates <==
        // LSDA
        auto phi = pworker->basis_value("PHI")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto v2_rho2 = vals["V_RHO_A_RHO_A"]->pointer();
        auto rho_k = R_rho_k[rank]->pointer();
        auto coll_funcs = pworker->basis_value("PHI")->ncol();

        // GGA
        double* rho_k_x;
        double* rho_k_y;
        double* rho_k_z;
        double* gamma_k;
        double** phi_x;
        double** phi_y;
        double** phi_z;
        double* rho_x;
        double* rho_y;
        double* rho_z;
        if (ansatz >= 1) {
            rho_k_x = R_rho_k_x[rank]->pointer();
            rho_k_y = R_rho_k_y[rank]->pointer();
            rho_k_z = R_rho_k_z[rank]->pointer();
            gamma_k = R_gamma_k[rank]->pointer();
            phi_x = pworker->basis_value("PHI_X")->pointer();
            phi_y = pworker->basis_value("PHI_Y")->pointer();
            phi_z = pworker->basis_value("PHI_Z")->pointer();
            rho_x = pworker->point_value("RHO_AX")->pointer();
            rho_y = pworker->point_value("RHO_AY")->pointer();
            rho_z = pworker->point_value("RHO_AZ")->pointer();
        }

        // GGA functional-derivative arrays (consumed by the generated
        // contraction region below)
        double* v_gamma = nullptr;
        double* v2_rho_gamma = nullptr;
        double* v2_gamma_gamma = nullptr;
        if (ansatz >= 1) {
            v_gamma = vals["V_GAMMA_AA"]->pointer();
            v2_rho_gamma = vals["V_RHO_A_GAMMA_AA"]->pointer();
            v2_gamma_gamma = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
        }

        // Meta
        double** Dsum_localp = nullptr;
        double* tau_k = nullptr;
        double* v2_rho_tau = nullptr;
        double* v2_gamma_tau = nullptr;
        double* v2_tau_tau = nullptr;
        if (ansatz >= 2) {
            Dsum_localp = R_Dsum_local[rank]->pointer();
            tau_k = R_tau_k[rank]->pointer();
            v2_rho_tau = vals["V_RHO_A_TAU_A"]->pointer();
            v2_gamma_tau = vals["V_GAMMA_AA_TAU_A"]->pointer();
            v2_tau_tau = vals["V_TAU_A_TAU_A"]->pointer();
        }

        // ==> Compute Vx contribution for each x <==
        for (size_t dindex = 0; dindex < Dx_vec.size(); dindex++) {
            auto Dxp = Dx_vec[dindex]->pointer();

            // ===> Build Rotated Densities <=== //
            for (int ml = 0; ml < nlocal; ml++) {
                int mg = function_map[ml];
                for (int nl = 0; nl < nlocal; nl++) {
                    int ng = function_map[nl];
                    Dx_localp[ml][nl] = Dxp[mg][ng];
                }
            }

            // ===> Compute quantities using effective densities <===
            // N.B. We spin-sum over true density spin-indices, never effective density spin-indices. 
            // T := einsum("pm, mn -> pn", φ, add_trans(Dk, (1, 0, 2)))
            parallel_timer_on("Derivative Properties", rank);
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dx_localp[0], max_functions, 0.0, Tp[0],
                    max_functions);
            C_DGEMM('N', 'T', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dx_localp[0], max_functions, 1.0, Tp[0],
                    max_functions);

            // ρk = einsum("mn, pm, pn -> pσ", Dk, φ, φ)
            // ρk = 1/2 * add_trans(ρκ, (1, 0, 2))
            for (int P = 0; P < npoints; P++) {
                rho_k[P] = 0.5 * C_DDOT(nlocal, phi[P], 1, Tp[P], 1);
            }

            // ∇ρk = einsum("mn, pm, pn -> p", add_trans(Dk, (1, 0, 2)), ∇φ, φ)
            //  Γk = add_trans(einsum("xp, xp -> p", ∇ρk, ∇ρ), (0, 2, 1))
            //      ...2x the size of UKS alpha-spin counterpart thanks to spin-summing of ∇ρ
            if (ansatz >= 1) {
                for (int P = 0; P < npoints; P++) {
                    rho_k_x[P] = C_DDOT(nlocal, phi_x[P], 1, Tp[P], 1);
                    rho_k_y[P] = C_DDOT(nlocal, phi_y[P], 1, Tp[P], 1);
                    rho_k_z[P] = C_DDOT(nlocal, phi_z[P], 1, Tp[P], 1);
                    gamma_k[P] = rho_k_x[P] * rho_x[P];
                    gamma_k[P] += rho_k_y[P] * rho_y[P];
                    gamma_k[P] += rho_k_z[P] * rho_z[P];
                    gamma_k[P] *= 2;
                }
            }

            // τk = 1/4 einsum("mn, xpm, xpn -> p", add_trans(Dk, (1, 0, 2)), ∇φ, ∇φ)
            if (ansatz >= 2) {
                for (int ml = 0; ml < nlocal; ml++) {
                    for (int nl = 0; nl < nlocal; nl++) {
                        Dsum_localp[ml][nl] = Dx_localp[ml][nl] + Dx_localp[nl][ml];
                    }
                }
                std::fill(tau_k, tau_k + npoints, 0.0);
                double** phi_i[3] = {phi_x, phi_y, phi_z};
                for (int i = 0; i < 3; i++) {
                    // Tp is free again: the rho_k/gamma_k extraction above is complete.
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dsum_localp[0],
                            max_functions, 0.0, Tp[0], max_functions);
                    for (int P = 0; P < npoints; P++) {
                        tau_k[P] += 0.25 * C_DDOT(nlocal, phi_i[i][P], 1, Tp[P], 1);
                    }
                }
            }
            parallel_timer_off("Derivative Properties", rank);

            parallel_timer_on("V_XCd", rank);
            // ==> BEGIN GENERATED CODE [xckernel psi4backend: response_fock(mgga_tau, order=2), restricted] <==
            // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
            // Reproduce with: python -m xckernel.psi4backend
            // Physics source: the symbolic derivative tower; the
            // intermediates below are IR compaction output (dot
            // contraction + common-factor hoisting), not hand-derived.
            for (int P = 0; P < npoints; P++) {
                std::fill(Tp[P], Tp[P] + nlocal, 0.0);
                // Do a simple screen: ignore contributions where rho is too small.
                if (rho_a[P] < v2_rho_cutoff_) continue;
                double dot_grad_rho_grad_rho_p1 = 0.0;
                if (ansatz >= 1) dot_grad_rho_grad_rho_p1 = rho_x[P] * rho_k_x[P] + rho_y[P] * rho_k_y[P] + rho_z[P] * rho_k_z[P];
                double hsum_grad_rho_0 = 0.0;
                if (ansatz >= 1) {
                    hsum_grad_rho_0 += 4 * dot_grad_rho_grad_rho_p1 * v2_gamma_gamma[P] * w[P];
                    hsum_grad_rho_0 += 2 * rho_k[P] * v2_rho_gamma[P] * w[P];
                }
                if (ansatz >= 2) {
                    hsum_grad_rho_0 += 4 * tau_k[P] * v2_gamma_tau[P] * w[P];
                }
                double c;
                // (phi, phi) pattern at half weight (adjoint completion doubles)
                c = 0.0;
                c += 0.5 * rho_k[P] * v2_rho2[P] * w[P];
                if (ansatz >= 1) {
                    c += dot_grad_rho_grad_rho_p1 * v2_rho_gamma[P] * w[P];
                }
                if (ansatz >= 2) {
                    c += tau_k[P] * v2_rho_tau[P] * w[P];
                }
                C_DAXPY(nlocal, c, phi[P], 1, Tp[P], 1);
                // (phi, dphi_x) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += 2 * rho_k_x[P] * v_gamma[P] * w[P];
                        c += hsum_grad_rho_0 * rho_x[P];
                    }
                    C_DAXPY(nlocal, c, phi_x[P], 1, Tp[P], 1);
                }
                // (phi, dphi_y) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += 2 * rho_k_y[P] * v_gamma[P] * w[P];
                        c += hsum_grad_rho_0 * rho_y[P];
                    }
                    C_DAXPY(nlocal, c, phi_y[P], 1, Tp[P], 1);
                }
                // (phi, dphi_z) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += 2 * rho_k_z[P] * v_gamma[P] * w[P];
                        c += hsum_grad_rho_0 * rho_z[P];
                    }
                    C_DAXPY(nlocal, c, phi_z[P], 1, Tp[P], 1);
                }
            }

            // ===> Contract T against phi, and complete with the adjoint <===
            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi[0], coll_funcs, Tp[0], max_functions, 0.0,
                    Vx_localp[0], max_functions);
            for (int m = 0; m < nlocal; m++) {
                for (int n = 0; n <= m; n++) {
                    Vx_localp[m][n] = Vx_localp[n][m] = Vx_localp[m][n] + Vx_localp[n][m];
                }
            }

            // (dphi_i, dphi_i) diagonal patterns: symmetric on their own,
            // contracted after the adjoint completion at full weight
            if (ansatz >= 2) {
                double** phi_i[3] = {phi_x, phi_y, phi_z};
                for (int i = 0; i < 3; i++) {
                    for (int P = 0; P < npoints; P++) {
                        std::fill(Tp[P], Tp[P] + nlocal, 0.0);
                        if (rho_a[P] < v2_rho_cutoff_) continue;
                        double dot_grad_rho_grad_rho_p1 = 0.0;
                        if (ansatz >= 1) dot_grad_rho_grad_rho_p1 = rho_x[P] * rho_k_x[P] + rho_y[P] * rho_k_y[P] + rho_z[P] * rho_k_z[P];
                        double c;
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += rho_k[P] * v2_rho_tau[P] * w[P];
                            c += 2 * tau_k[P] * v2_tau_tau[P] * w[P];
                            c += 2 * dot_grad_rho_grad_rho_p1 * v2_gamma_tau[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[i][P], 1, Tp[P], 1);
                    }
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_i[i][0], coll_funcs, Tp[0],
                            max_functions, 1.0, Vx_localp[0], max_functions);
                }
            }
            // ==> END GENERATED CODE <==


            // => Unpacking <= //
            auto Vxp = Vx_AO[dindex]->pointer();
            for (int ml = 0; ml < nlocal; ml++) {
                int mg = function_map[ml];
                for (int nl = 0; nl < ml; nl++) {
                    int ng = function_map[nl];
#pragma omp atomic update
                    Vxp[mg][ng] += Vx_localp[ml][nl];
#pragma omp atomic update
                    Vxp[ng][mg] += Vx_localp[ml][nl];
                }
#pragma omp atomic update
                Vxp[mg][mg] += Vx_localp[ml][ml];
            }
            parallel_timer_off("V_XCd", rank);
        }
    }

    // Set the result
    for (size_t i = 0; i < Dx.size(); i++) {
        if (Dx[i]->nirrep() != 1) {
            ret[i]->apply_symmetry(Vx_AO[i], AO2USO_);
        } else {
            ret[i]->copy(Vx_AO[i]);
        }
    }

    // Reset the workers
    for (size_t i = 0; i < num_threads_; i++) {
        functional_workers_[i]->set_deriv(old_func_deriv);
        functional_workers_[i]->allocate();
    }
    timer_off("RV: Form Vx");
}
SharedMatrix RV::compute_gradient() {
    // => Validation <= //
    if ((D_AO_.size() != 1)) throw PSIEXCEPTION("V: RKS should have only one D Matrix");

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("V: RKS cannot compute VV10 gradient contribution.");
    }

    // => Setup <= //
    int natom = primary_->molecule()->natom();

    // Set Hessian derivative level in properties
    int old_deriv = point_workers_[0]->deriv();

    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Setup the pointers
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0]);
        point_workers_[i]->set_deriv((functional_->is_gga() || functional_->is_meta() ? 2 : 1));
    }

    // Per thread temporaries
    std::vector<SharedMatrix> G_local, U_local;
    std::vector<SharedMatrix> R_dw, R_U0, R_U1, R_U2, R_U3;
    for (size_t i = 0; i < num_threads_; i++) {
        G_local.push_back(std::make_shared<Matrix>("G Temp", natom, 3));
        U_local.push_back(std::make_shared<Matrix>("U Temp", max_points, max_functions));
        if (grid_response_) {
            R_dw.push_back(std::make_shared<Matrix>("dw Temp", 3 * natom, max_points));
            if (ansatz >= 1) {
                R_U0.push_back(std::make_shared<Matrix>("U0 Temp", max_points, max_functions));
                R_U1.push_back(std::make_shared<Matrix>("U1 Temp", max_points, max_functions));
                R_U2.push_back(std::make_shared<Matrix>("U2 Temp", max_points, max_functions));
                R_U3.push_back(std::make_shared<Matrix>("U3 Temp", max_points, max_functions));
            }
        }
    }

    std::vector<double> functionalq(num_threads_);
    std::vector<double> rhoaq(num_threads_);
    std::vector<double> rhoaxq(num_threads_);
    std::vector<double> rhoayq(num_threads_);
    std::vector<double> rhoazq(num_threads_);

    // => Master gradient loop <= //
#pragma omp parallel for private(rank) schedule(dynamic) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Per-thread setup <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];

        // ==> Per-block setup <==
        auto block = grid_->blocks()[Q];

        // ==> Compute rho, gamma, etc. for block <== //
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <== //
        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values());
        parallel_timer_off("Functional", rank);

        parallel_timer_on("V_xc gradient", rank);

        // => Compute quadrature <= //
        auto qvals = dft_integrators::rks_quadrature_integrate(block, fworker, pworker);
        functionalq[rank] += qvals[0];
        rhoaq[rank] += qvals[1];
        rhoaxq[rank] += qvals[2];
        rhoayq[rank] += qvals[3];
        rhoazq[rank] += qvals[4];

        // => Integrate all contributions into G <= //
        dft_integrators::rks_gradient_integrator(primary_, block, fworker, pworker, G_local[rank], U_local[rank]);

        // => Quadrature grid response: weight derivatives and grid-point
        //    motion (the points ride their parent atom). Assembled at half
        //    weight for the trailing RKS scale(2). <= //
        if (grid_response_) {
            int npoints = block->npoints();
            auto w = block->w();
            const auto& function_map = block->functions_local_to_global();
            int nlocal = function_map.size();
            auto Gp = G_local[rank]->pointer();
            auto e = vals["V"]->pointer();

            // weight class: dE += sum_g dw_g/dR e_g, all atoms
            grid_->compute_weight_gradient(block, R_dw[rank]);
            auto dwp = R_dw[rank]->pointer();
            for (int C = 0; C < natom; C++) {
                for (int d = 0; d < 3; d++) {
                    Gp[C][d] += 0.5 * C_DDOT(npoints, dwp[3 * C + d], 1, e, 1);
                }
            }

            // grid-motion class: dE += sum_{g in A} w_g d_d e(r_g)
            int A = block->parent_atom();
            auto v_rho = vals["V_RHO_A"]->pointer();
            auto phi = pworker->basis_value("PHI")->pointer();
            size_t coll_funcs = pworker->basis_value("PHI")->ncol();
            double** phi_i[3];
            phi_i[0] = pworker->basis_value("PHI_X")->pointer();
            phi_i[1] = pworker->basis_value("PHI_Y")->pointer();
            phi_i[2] = pworker->basis_value("PHI_Z")->pointer();
            auto Dp = pworker->D_scratch()[0]->pointer();
            double* rho_g[3] = {nullptr, nullptr, nullptr};
            double** phi_hess[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            double* v_gamma = nullptr;
            double* v_tau = nullptr;
            double** U0 = (ansatz >= 1) ? R_U0[rank]->pointer() : U_local[rank]->pointer();
            double** Ui[3] = {nullptr, nullptr, nullptr};
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dp[0], max_functions, 0.0,
                    U0[0], max_functions);
            if (ansatz >= 1) {
                rho_g[0] = pworker->point_value("RHO_AX")->pointer();
                rho_g[1] = pworker->point_value("RHO_AY")->pointer();
                rho_g[2] = pworker->point_value("RHO_AZ")->pointer();
                phi_hess[0] = pworker->basis_value("PHI_XX")->pointer();
                phi_hess[1] = pworker->basis_value("PHI_XY")->pointer();
                phi_hess[2] = pworker->basis_value("PHI_XZ")->pointer();
                phi_hess[3] = pworker->basis_value("PHI_YY")->pointer();
                phi_hess[4] = pworker->basis_value("PHI_YZ")->pointer();
                phi_hess[5] = pworker->basis_value("PHI_ZZ")->pointer();
                v_gamma = vals["V_GAMMA_AA"]->pointer();
                if (ansatz >= 2) v_tau = vals["V_TAU_A"]->pointer();
                Ui[0] = R_U1[rank]->pointer();
                Ui[1] = R_U2[rank]->pointer();
                Ui[2] = R_U3[rank]->pointer();
                for (int i = 0; i < 3; i++) {
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dp[0], max_functions,
                            0.0, Ui[i][0], max_functions);
                }
            }
            for (int P = 0; P < npoints; P++) {
                for (int d = 0; d < 3; d++) {
                    // plumbing: the spatial field gradients at this point
                    double drho_g;
                    double dgrad_g[3] = {0.0, 0.0, 0.0};
                    double dtau_g = 0.0;
                    if (ansatz >= 1) {
                        drho_g = rho_g[d][P];
                        for (int i = 0; i < 3; i++) {
                            dgrad_g[i] = 4.0 * (C_DDOT(nlocal, U0[P], 1, phi_hess[hess_addr[d][i]][P], 1)
                                                + C_DDOT(nlocal, Ui[d][P], 1, phi_i[i][P], 1));
                            if (ansatz >= 2)
                                dtau_g += C_DDOT(nlocal, Ui[i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                        }
                        dtau_g *= 2.0;
                    } else {
                        drho_g = 4.0 * C_DDOT(nlocal, U0[P], 1, phi_i[d][P], 1);
                    }
                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_gradient(mgga_tau)] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    // Reproduce with: python -m xckernel.psi4backend --gridmotion
                    double dot_dgrad_rho_g_grad_rho = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_g_grad_rho = dgrad_g[0] * rho_g[0][P] + dgrad_g[1] * rho_g[1][P] + dgrad_g[2] * rho_g[2][P];
                    double de = 0.0;
                    de += drho_g * v_rho[P];
                    if (ansatz >= 1) {
                        de += 2 * dot_dgrad_rho_g_grad_rho * v_gamma[P];
                    }
                    if (ansatz >= 2) {
                        de += 2 * dtau_g * v_tau[P];
                    }
                    // ==> END GENERATED CODE <==
                    Gp[A][d] += 0.5 * w[P] * de;
                }
            }
        }

        parallel_timer_off("V_xc gradient", rank);
    }

    // Sum up the matrix
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    for (auto const& val : G_local) {
        G->add(val);
    }

    quad_values_["FUNCTIONAL"] = std::accumulate(functionalq.begin(), functionalq.end(), 0.0);
    quad_values_["RHO_A"] = std::accumulate(rhoaq.begin(), rhoaq.end(), 0.0);
    quad_values_["RHO_AX"] = std::accumulate(rhoaxq.begin(), rhoaxq.end(), 0.0);
    quad_values_["RHO_AY"] = std::accumulate(rhoayq.begin(), rhoayq.end(), 0.0);
    quad_values_["RHO_AZ"] = std::accumulate(rhoazq.begin(), rhoazq.end(), 0.0);
    quad_values_["RHO_B"] = quad_values_["RHO_A"];
    quad_values_["RHO_BX"] = quad_values_["RHO_AX"];
    quad_values_["RHO_BY"] = quad_values_["RHO_AY"];
    quad_values_["RHO_BZ"] = quad_values_["RHO_AZ"];

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => XC Gradient: Numerical Integrals <=\n\n");
        outfile->Printf("    Functional Value:  %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a>  : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b>  : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }

    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_deriv(old_deriv);
    }
    if (functional_->needs_vv10()) {
        G->add(vv10_nlc_gradient(D_AO_[0]));
    }

    // RKS
    G->scale(2.0);

    return G;
}

SharedMatrix RV::compute_hessian() {
    // => Validation <=
    if ((D_AO_.size() != 1)) throw PSIEXCEPTION("V: RKS should have only one D Matrix");

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("V: RKS cannot compute VV10 Hessian contribution.");
    }

    // => Setup <=
    // ==> Build the target Hessian Matrix <==
    int natom = primary_->molecule()->natom();
    auto H = std::make_shared<Matrix>("XC Hessian", 3 * natom, 3 * natom);

    // ==> Thread info <==
    int rank = 0;

    // ==> Set Hessian derivative level in properties <==
    int old_deriv = point_workers_[0]->deriv();
    int old_func_deriv = functional_->deriv();

    // ==> How many functions are there (for lda in Vtemp, T) <==
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // The same-atom seed terms need one more collocation derivative than the
    // potential: third derivatives for GGA/meta. The functional itself is
    // only needed through second derivatives.
    int ansatz = functional_->ansatz();
    int derivlev = (ansatz >= 1) ? 3 : 2;
    functional_->set_deriv(2);

    // ==> Setup the pointers <==
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0]);
        point_workers_[i]->set_deriv(derivlev);
        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

    // ==> Per thread temporaries <==
    std::vector<SharedMatrix> V_local;
    std::vector<std::shared_ptr<Vector>> Q_temp;
    for (size_t i = 0; i < num_threads_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
        Q_temp.push_back(std::make_shared<Vector>("Quadrature Tempt", max_points));
    }

    // ==> Per-thread Hessian accumulators (reduced after the block loop) <==
    // Each thread writes into its own 3N x 3N Hessian to avoid a data race on
    // the shared target; the block loop scatters to global atom indices, so
    // each local copy spans the whole molecule.
    std::vector<SharedMatrix> H_local;
    for (size_t i = 0; i < num_threads_; i++) {
        H_local.push_back(std::make_shared<Matrix>("XC Hessian Temp", 3 * natom, 3 * natom));
    }

    auto QT = std::make_shared<Vector>("Quadrature Temp", max_points);
    const auto& blocks = grid_->blocks();

    // => Master Loop <=
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < blocks.size(); Q++) {
        // ==> Get thread info <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // ==> Setup workers and scratch
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto V2p = V_local[rank]->pointer();
        auto Hp = H_local[rank]->pointer();
        auto Dp = pworker->D_scratch()[0]->pointer();
        auto tmpHXX = pworker->D_scratch()[0]->clone();
        auto tmpHXY = pworker->D_scratch()[0]->clone();
        auto tmpHXZ = pworker->D_scratch()[0]->clone();
        auto tmpHYX = pworker->D_scratch()[0]->clone();
        auto tmpHYY = pworker->D_scratch()[0]->clone();
        auto tmpHYZ = pworker->D_scratch()[0]->clone();
        auto tmpHZX = pworker->D_scratch()[0]->clone();
        auto tmpHZY = pworker->D_scratch()[0]->clone();
        auto tmpHZZ = pworker->D_scratch()[0]->clone();
        auto pHXX = tmpHXX->pointer();
        auto pHXY = tmpHXY->pointer();
        auto pHXZ = tmpHXZ->pointer();
        auto pHYX = tmpHYX->pointer();
        auto pHYY = tmpHYY->pointer();
        auto pHYZ = tmpHYZ->pointer();
        auto pHZX = tmpHZX->pointer();
        auto pHZY = tmpHZY->pointer();
        auto pHZZ = tmpHZZ->pointer();

        // Scratch
        auto Tp = pworker->scratch()[0]->pointer();
        auto U_local(pworker->scratch()[0]->clone());
        auto Up = U_local->pointer();

        // TODO: these need to be threaded eventually, to fit in with the new infrastructure
        // Directional Temps
        auto Tx(U_local->clone());
        auto Ty(U_local->clone());
        auto Tz(U_local->clone());
        auto pTx2 = Tx->pointer();
        auto pTy2 = Ty->pointer();
        auto pTz2 = Tz->pointer();

        auto block = blocks[Q];
        int npoints = block->npoints();
        auto x = block->x();
        auto y = block->y();
        auto z = block->z();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        // ==> Compute values at points <==
        pworker->compute_points(block);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);

        auto phi = pworker->basis_value("PHI")->pointer();
        auto phi_x = pworker->basis_value("PHI_X")->pointer();
        auto phi_y = pworker->basis_value("PHI_Y")->pointer();
        auto phi_z = pworker->basis_value("PHI_Z")->pointer();
        auto phi_xx = pworker->basis_value("PHI_XX")->pointer();
        auto phi_xy = pworker->basis_value("PHI_XY")->pointer();
        auto phi_xz = pworker->basis_value("PHI_XZ")->pointer();
        auto phi_yy = pworker->basis_value("PHI_YY")->pointer();
        auto phi_yz = pworker->basis_value("PHI_YZ")->pointer();
        auto phi_zz = pworker->basis_value("PHI_ZZ")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_aa = vals["V_RHO_A_RHO_A"]->pointer();
        size_t coll_funcs = pworker->basis_value("PHI")->ncol();

        // ==> LSDA Contribution <== //

        for (int ml = 0; ml < nlocal; ml++) {
            std::fill(pHXX[ml], pHXX[ml] + nlocal, 0);
            std::fill(pHXY[ml], pHXY[ml] + nlocal, 0);
            std::fill(pHXZ[ml], pHXZ[ml] + nlocal, 0);
            std::fill(pHYX[ml], pHYX[ml] + nlocal, 0);
            std::fill(pHYY[ml], pHYY[ml] + nlocal, 0);
            std::fill(pHYZ[ml], pHYZ[ml] + nlocal, 0);
            std::fill(pHZX[ml], pHZX[ml] + nlocal, 0);
            std::fill(pHZY[ml], pHZY[ml] + nlocal, 0);
            std::fill(pHZZ[ml], pHZZ[ml] + nlocal, 0);
        }

        /*
         *                        mn  ∂ F
         *  H_mn <- 2 D_ab ɸ_a ɸ_b    ---
         *                            ∂ ρ
         */
        // T = ɸ D
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dp[0], max_functions, 0.0, Tp[0],
                max_functions);
        for (int P = 0; P < npoints; P++) {
            std::fill(Up[P], Up[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], Tp[P], 1, Up[P], 1);
            }
        }
        for (int ml = 0; ml < nlocal; ml++) {
            int A = primary_->function_to_center(function_map[ml]);
            double Txx = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_xx[0][ml], coll_funcs);
            double Txy = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
            double Txz = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
            double Tyy = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_yy[0][ml], coll_funcs);
            double Tyz = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
            double Tzz = C_DDOT(npoints, &Up[0][ml], max_functions, &phi_zz[0][ml], coll_funcs);
            Hp[3 * A + 0][3 * A + 0] += Txx;
            Hp[3 * A + 0][3 * A + 1] += Txy;
            Hp[3 * A + 0][3 * A + 2] += Txz;
            Hp[3 * A + 1][3 * A + 0] += Txy;
            Hp[3 * A + 1][3 * A + 1] += Tyy;
            Hp[3 * A + 1][3 * A + 2] += Tyz;
            Hp[3 * A + 2][3 * A + 0] += Txz;
            Hp[3 * A + 2][3 * A + 1] += Tyz;
            Hp[3 * A + 2][3 * A + 2] += Tzz;
        }

        /*
         *                        m             n  ∂^2 F
         *  H_mn <- 4 D_ab ɸ_a ɸ_b  D_cd ɸ_c ɸ_d   ------
         *                                         ∂ ρ^2
         *  RHF prefactor gets multiplied by 4 to account for occupancy in both densities.
         *  A factor of two is applied at the end, so just double this contribution.
         */

        for (int P = 0; P < npoints; P++) {
            std::fill(Up[P], Up[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 8.0 * w[P] * v_rho_aa[P], Tp[P], 1, Up[P], 1);
            }
        }
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                pTx2[P][ml] = Tp[P][ml] * phi_x[P][ml];
                pTy2[P][ml] = Tp[P][ml] * phi_y[P][ml];
                pTz2[P][ml] = Tp[P][ml] * phi_z[P][ml];
            }
        }

        // x derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tp[P][ml] = Up[P][ml] * phi_x[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTx2[0], max_functions, 1.0, pHXX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTy2[0], max_functions, 1.0, pHXY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTz2[0], max_functions, 1.0, pHXZ[0], max_functions);

        // y derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tp[P][ml] = Up[P][ml] * phi_y[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTx2[0], max_functions, 1.0, pHYX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTy2[0], max_functions, 1.0, pHYY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTz2[0], max_functions, 1.0, pHYZ[0], max_functions);

        // z derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tp[P][ml] = Up[P][ml] * phi_z[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTx2[0], max_functions, 1.0, pHZX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTy2[0], max_functions, 1.0, pHZY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], coll_funcs, pTz2[0], max_functions, 1.0, pHZZ[0], max_functions);

        /*
         *                    m    n  ∂ F
         *  H_mn <- 2 D_ab ɸ_a  ɸ_b   ---
         *                            ∂ ρ
         */
        // x derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Up[P], Up[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_x[P], 1, Up[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Up[0], max_functions, 0.0, pTx2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Up[0], max_functions, 0.0, pTy2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Up[0], max_functions, 0.0, pTz2[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double D = Dp[ml][nl];
                pHXX[ml][nl] += pTx2[ml][nl] * D;
                pHYX[ml][nl] += pTy2[ml][nl] * D;
                pHZX[ml][nl] += pTz2[ml][nl] * D;
            }
        }

        // y derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Up[P], Up[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_y[P], 1, Up[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Up[0], max_functions, 0.0, pTx2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Up[0], max_functions, 0.0, pTy2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Up[0], max_functions, 0.0, pTz2[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double D = Dp[ml][nl];
                pHXY[ml][nl] += pTx2[ml][nl] * D;
                pHYY[ml][nl] += pTy2[ml][nl] * D;
                pHZY[ml][nl] += pTz2[ml][nl] * D;
            }
        }

        // z derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Up[P], Up[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_z[P], 1, Up[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Up[0], max_functions, 0.0, pTx2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Up[0], max_functions, 0.0, pTy2[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Up[0], max_functions, 0.0, pTz2[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double D = Dp[ml][nl];
                pHXZ[ml][nl] += pTx2[ml][nl] * D;
                pHYZ[ml][nl] += pTy2[ml][nl] * D;
                pHZZ[ml][nl] += pTz2[ml][nl] * D;
            }
        }

        // ==> GGA and meta-GGA contributions <== //
        //
        // Everything below is assembled so that ACC + ACC^T equals the true
        // second derivative (the final scale(2)/hermitivitize pair applies
        // H <- H + H^T): terms symmetric under (A,x,m) <-> (B,y,n) enter at
        // half weight, transpose pairs enter once.
        //
        // Per-function field-derivative rows (TOTAL-density convention,
        // fixed grid):  field^{Ax} = sum_{u in A} F_field^x(P, u) with
        //   F_rho^x = -4 (phi D) o dphi_x
        //   G_i^x   = -4 [(phi D) o d2phi_xi + (dphi_i D) o dphi_x]
        //   F_sig^x = 2 sum_i grad_rho_i G_i^x
        //   F_tau^x = -2 sum_i (dphi_i D) o d2phi_xi
        if (ansatz >= 1) {
            bool is_meta = (ansatz >= 2);
            double** phi_i[3] = {phi_x, phi_y, phi_z};
            double** phi_hess[6] = {phi_xx, phi_xy, phi_xz, phi_yy, phi_yz, phi_zz};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            // packed third derivatives (xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz)
            static const char* keys3[10] = {"PHI_XXX", "PHI_XXY", "PHI_XXZ", "PHI_XYY", "PHI_XYZ",
                                            "PHI_XZZ", "PHI_YYY", "PHI_YYZ", "PHI_YZZ", "PHI_ZZZ"};
            double** phi_3[10];
            for (int k = 0; k < 10; k++) phi_3[k] = pworker->basis_value(keys3[k])->pointer();
            // sorted-triple lookup into the packed third derivatives
            static const int t3_addr[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}},
                                                 {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}},
                                                 {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};

            double* rho_g[3];
            rho_g[0] = pworker->point_value("RHO_AX")->pointer();
            rho_g[1] = pworker->point_value("RHO_AY")->pointer();
            rho_g[2] = pworker->point_value("RHO_AZ")->pointer();
            auto v_gamma = vals["V_GAMMA_AA"]->pointer();
            auto v2_rho_gamma = vals["V_RHO_A_GAMMA_AA"]->pointer();
            auto v2_gamma_gamma = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
            double* v_tau = nullptr;
            double* v2_rho_tau = nullptr;
            double* v2_gamma_tau = nullptr;
            double* v2_tau_tau = nullptr;
            if (is_meta) {
                v_tau = vals["V_TAU_A"]->pointer();
                v2_rho_tau = vals["V_RHO_A_TAU_A"]->pointer();
                v2_gamma_tau = vals["V_GAMMA_AA_TAU_A"]->pointer();
                v2_tau_tau = vals["V_TAU_A_TAU_A"]->pointer();
            }

            // density-contracted collocations
            auto U0_mat(U_local->clone());
            auto U0 = U0_mat->pointer();
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dp[0], max_functions, 0.0, U0[0],
                    max_functions);
            std::vector<SharedMatrix> Ui_mat;
            double** Uip[3];
            for (int i = 0; i < 3; i++) {
                Ui_mat.push_back(U_local->clone());
                Uip[i] = Ui_mat[i]->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dp[0], max_functions, 0.0,
                        Uip[i][0], max_functions);
            }

            // per-function field-derivative rows and work arrays
            std::vector<SharedMatrix> F_mat;
            double **F_rho[3], **F_sig[3], **F_tau[3], **Gp[9];
            for (int xd = 0; xd < 3; xd++) {
                for (int j = 0; j < 3; j++) F_mat.push_back(U_local->clone());
                F_rho[xd] = F_mat[3 * xd + 0]->pointer();
                F_sig[xd] = F_mat[3 * xd + 1]->pointer();
                F_tau[xd] = F_mat[3 * xd + 2]->pointer();
            }
            std::vector<SharedMatrix> G_mat;
            for (int k = 0; k < 9; k++) {
                G_mat.push_back(U_local->clone());
                Gp[k] = G_mat[k]->pointer();
            }
            auto WL_mat(U_local->clone());
            auto WL = WL_mat->pointer();
            auto WR_mat(U_local->clone());
            auto WR = WR_mat->pointer();

            for (int xd = 0; xd < 3; xd++) {
                for (int P = 0; P < npoints; P++) {
                    bool live = std::fabs(rho_a[P]) > v2_rho_cutoff_;
                    for (int ml = 0; ml < nlocal; ml++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian(mgga_tau) rows, restricted] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double frho = -4.0 * U0[P][ml] * phi_i[xd][P][ml];
                        double fsig = 0.0, ftau = 0.0;
                        for (int i = 0; i < 3; i++) {
                            double g = -4.0 * U0[P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -4.0 * Uip[i][P][ml] * phi_i[xd][P][ml];
                            Gp[3 * xd + i][P][ml] = live ? g : 0.0;
                            fsig += 2.0 * g * rho_g[i][P];
                            if (is_meta) ftau += -2.0 * Uip[i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                        }
                        F_rho[xd][P][ml] = live ? frho : 0.0;
                        F_sig[xd][P][ml] = live ? fsig : 0.0;
                        F_tau[xd][P][ml] = live ? ftau : 0.0;
                        // ==> END GENERATED CODE <==
                    }
                }
            }

            double** pH[3][3] = {{pHXX, pHXY, pHXZ}, {pHYX, pHYY, pHYZ}, {pHZX, pHZY, pHZZ}};

            for (int xd = 0; xd < 3; xd++) {
                // ==> Class I: field x field through the second functional
                //     derivatives (all pairs except rho-rho, which the LSDA
                //     block already covers), at half weight <== //
                for (int P = 0; P < npoints; P++) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian(mgga_tau) class I, restricted] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double wP = 0.5 * w[P];
                        double lr = v2_rho_gamma[P] * F_sig[xd][P][ml];
                        if (is_meta) lr += 2.0 * v2_rho_tau[P] * F_tau[xd][P][ml];
                        double ls = v2_rho_gamma[P] * F_rho[xd][P][ml] + v2_gamma_gamma[P] * F_sig[xd][P][ml];
                        if (is_meta) ls += 2.0 * v2_gamma_tau[P] * F_tau[xd][P][ml];
                        double lt = is_meta ? 2.0 * v2_rho_tau[P] * F_rho[xd][P][ml] + 2.0 * v2_gamma_tau[P] * F_sig[xd][P][ml] + 4.0 * v2_tau_tau[P] * F_tau[xd][P][ml] : 0.0;
                        WL[P][ml] = wP * lr;
                        WR[P][ml] = wP * ls;
                        Tp[P][ml] = wP * lt;
                        // ==> END GENERATED CODE <==
                    }
                }
                for (int yd = 0; yd < 3; yd++) {
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_rho[yd][0], max_functions,
                            1.0, pH[xd][yd][0], max_functions);
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WR[0], max_functions, F_sig[yd][0], max_functions,
                            1.0, pH[xd][yd][0], max_functions);
                    if (is_meta) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tp[0], max_functions, F_tau[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }

                // ==> Class I': vgamma gradient cross,
                //     2 w vgamma sum_i G_i^x G_i^y, at half weight <== //
                for (int i = 0; i < 3; i++) {
                    for (int P = 0; P < npoints; P++) {
                        double c = w[P] * v_gamma[P];
                        for (int ml = 0; ml < nlocal; ml++) WL[P][ml] = c * Gp[3 * xd + i][P][ml];
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, Gp[3 * yd + i][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }

                // ==> Class II: potential times the two-center part of the
                //     seed second derivative <== //
                // sigma (transpose pair, entered once):
                //   sum_i (2 w vgamma grad_rho_i) 4 D_mn d2phi_xi(m) dphi_y(n)
                for (int P = 0; P < npoints; P++) {
                    bool live = std::fabs(rho_a[P]) > v2_rho_cutoff_;
                    for (int ml = 0; ml < nlocal; ml++) {
                        double acc = 0.0;
                        if (live) {
                            for (int i = 0; i < 3; i++) {
                                // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian(mgga_tau) class II sigma, restricted] <==
                                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                                acc += 8.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * rho_g[i][P] * v_gamma[P];
                                // ==> END GENERATED CODE <==
                            }
                        }
                        WL[P][ml] = acc;
                    }
                }
                for (int yd = 0; yd < 3; yd++) {
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, phi_i[yd][0], coll_funcs,
                            0.0, WR[0], max_functions);
                    for (int ml = 0; ml < nlocal; ml++) {
                        for (int nl = 0; nl < nlocal; nl++) {
                            pH[xd][yd][ml][nl] += WR[ml][nl] * Dp[ml][nl];
                        }
                    }
                }
                // tau (symmetric, at half weight):
                //   2 w vtau D_mn sum_i d2phi_xi(m) d2phi_yi(n)
                if (is_meta) {
                    for (int i = 0; i < 3; i++) {
                        for (int P = 0; P < npoints; P++) {
                            bool live = std::fabs(rho_a[P]) > v2_rho_cutoff_;
                            for (int ml = 0; ml < nlocal; ml++) {
                                // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian(mgga_tau) class II tau, restricted] <==
                                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                                WL[P][ml] = live ? 2.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * v_tau[P] : 0.0;
                                // ==> END GENERATED CODE <==
                            }
                        }
                        for (int yd = 0; yd < 3; yd++) {
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions,
                                    phi_hess[hess_addr[yd][i]][0], coll_funcs, 0.0, WR[0], max_functions);
                            for (int ml = 0; ml < nlocal; ml++) {
                                for (int nl = 0; nl < nlocal; nl++) {
                                    pH[xd][yd][ml][nl] += WR[ml][nl] * Dp[ml][nl];
                                }
                            }
                        }
                    }
                }
            }

            // ==> Class III: potential times the one-center part of the seed
            //     second derivative (both displacements on the same function;
            //     third-derivative collocation), at half weight, scattered to
            //     the (A, A) diagonal blocks <== //
            for (int xd = 0; xd < 3; xd++) {
                for (int yd = xd; yd < 3; yd++) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        double t = 0.0;
                        for (int P = 0; P < npoints; P++) {
                            if (std::fabs(rho_a[P]) <= v2_rho_cutoff_) continue;
                            // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian(mgga_tau) class III, restricted] <==
                            // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                            for (int i = 0; i < 3; i++) {
                                t += 4.0 * w[P] * U0[P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * rho_g[i][P] * v_gamma[P] +4.0 * w[P] * Uip[i][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_g[i][P] * v_gamma[P];
                                if (is_meta) t += 2.0 * w[P] * Uip[i][P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * v_tau[P];
                            }
                            // ==> END GENERATED CODE <==
                        }
                        int A = primary_->function_to_center(function_map[ml]);
                        Hp[3 * A + xd][3 * A + yd] += t;
                        if (yd != xd) Hp[3 * A + yd][3 * A + xd] += t;
                    }
                }
            }
        }

        // ==> Quadrature response classes (DFT_GRID_RESPONSE) <== //
        //
        // d2(w e)/dX dY = d2w e + dw de + de dw + w d2e, with total point
        // derivatives (the points ride their parent atom). The fixed-grid
        // basis x basis part of w d2e is the explicit term above; here:
        //   W2: d2w e (symmetric, half weight for the trailing scale(2))
        //   WG: dw (x) de_tot, one transpose member at full weight
        //   MB: w d_y(de_X^basis), one transpose member at full weight
        //   MM: w d_x d_y e on the parent diagonal block (half weight)
        if (grid_response_) {
            int Ag = block->parent_atom();  // throws for non-atomic blocking
            auto e_den = vals["V"]->pointer();
            auto v_rho = vals["V_RHO_A"]->pointer();
            auto v2_rho2 = vals["V_RHO_A_RHO_A"]->pointer();
            bool is_meta = (ansatz >= 2);
            double** phi_i[3] = {phi_x, phi_y, phi_z};
            double** phi_hess[6] = {phi_xx, phi_xy, phi_xz, phi_yy, phi_yz, phi_zz};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            static const char* keys3r[10] = {"PHI_XXX", "PHI_XXY", "PHI_XXZ", "PHI_XYY", "PHI_XYZ",
                                             "PHI_XZZ", "PHI_YYY", "PHI_YYZ", "PHI_YZZ", "PHI_ZZZ"};
            static const int t3_addr[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}},
                                                 {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}},
                                                 {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};
            double** phi_3[10] = {nullptr, nullptr, nullptr, nullptr, nullptr,
                                  nullptr, nullptr, nullptr, nullptr, nullptr};
            double* rho_g[3] = {nullptr, nullptr, nullptr};
            double* v_gamma = nullptr;
            double* v2_rho_gamma = nullptr;
            double* v2_gamma_gamma = nullptr;
            double* v_tau = nullptr;
            double* v2_rho_tau = nullptr;
            double* v2_gamma_tau = nullptr;
            double* v2_tau_tau = nullptr;
            if (ansatz >= 1) {
                for (int k = 0; k < 10; k++) phi_3[k] = pworker->basis_value(keys3r[k])->pointer();
                rho_g[0] = pworker->point_value("RHO_AX")->pointer();
                rho_g[1] = pworker->point_value("RHO_AY")->pointer();
                rho_g[2] = pworker->point_value("RHO_AZ")->pointer();
                v_gamma = vals["V_GAMMA_AA"]->pointer();
                v2_rho_gamma = vals["V_RHO_A_GAMMA_AA"]->pointer();
                v2_gamma_gamma = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
                if (is_meta) {
                    v_tau = vals["V_TAU_A"]->pointer();
                    v2_rho_tau = vals["V_RHO_A_TAU_A"]->pointer();
                    v2_gamma_tau = vals["V_GAMMA_AA_TAU_A"]->pointer();
                    v2_tau_tau = vals["V_TAU_A_TAU_A"]->pointer();
                }
            }

            // density-contracted collocations, through second derivatives
            auto U0_mat(U_local->clone());
            auto U0 = U0_mat->pointer();
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dp[0], max_functions, 0.0, U0[0],
                    max_functions);
            std::vector<SharedMatrix> Ux_mat;
            double** Uip[3];
            double** Uhess[6];
            for (int i = 0; i < 3; i++) {
                Ux_mat.push_back(U_local->clone());
                Uip[i] = Ux_mat.back()->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dp[0], max_functions, 0.0,
                        Uip[i][0], max_functions);
            }
            for (int k = 0; k < 6; k++) {
                Ux_mat.push_back(U_local->clone());
                Uhess[k] = Ux_mat.back()->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_hess[k][0], coll_funcs, Dp[0], max_functions, 0.0,
                        Uhess[k][0], max_functions);
            }

            // W2: sum_g d2w e at half weight (contract before closure)
            auto escal = std::make_shared<Vector>("escal", npoints);
            for (int P = 0; P < npoints; P++) escal->set(P, 0.5 * e_den[P]);
            auto Hw2 = std::make_shared<Matrix>("d2w e", 3 * natom, 3 * natom);
            grid_->compute_weight_hessian(block, escal, Hw2);
            auto Hw2p = Hw2->pointer();
            for (int k = 0; k < 3 * natom; k++) {
                for (int l = 0; l < 3 * natom; l++) Hp[k][l] += Hw2p[k][l];
            }

            // dw for the WG class
            auto dw_mat = std::make_shared<Matrix>("dw", 3 * natom, max_points);
            grid_->compute_weight_gradient(block, dw_mat);
            auto dwp = dw_mat->pointer();
            auto DeT_mat = std::make_shared<Matrix>("de tot", 3 * natom, max_points);
            auto DeT = DeT_mat->pointer();
            DeT_mat->zero();

            for (int P = 0; P < npoints; P++) {
                bool live = std::fabs(rho_a[P]) > v2_rho_cutoff_;

                // plumbing: raw spatial collocation dots (TRUE d rho and
                // dd rho; dtau and ddtau are HALF the field derivatives,
                // the tau-index convention the generated regions fold)
                double drho[3], dtau[3] = {0.0, 0.0, 0.0};
                double ddrho[6];
                static const int kx6[6] = {0, 0, 0, 1, 1, 2};
                static const int ky6[6] = {0, 1, 2, 1, 2, 2};
                for (int k2 = 0; k2 < 6; k2++) {
                    ddrho[k2] = 4.0 * (C_DDOT(nlocal, Uip[kx6[k2]][P], 1, phi_i[ky6[k2]][P], 1)
                                       + C_DDOT(nlocal, U0[P], 1, phi_hess[k2][P], 1));
                }
                if (ansatz >= 1) {
                    for (int d = 0; d < 3; d++) {
                        drho[d] = rho_g[d][P];
                        if (ansatz >= 2)
                            for (int i = 0; i < 3; i++)
                                dtau[d] += C_DDOT(nlocal, Uip[i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                    }
                } else {
                    for (int d = 0; d < 3; d++) drho[d] = 4.0 * C_DDOT(nlocal, U0[P], 1, phi_i[d][P], 1);
                }

                // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_gradient(mgga_tau), restricted] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                double es[3];
                for (int d = 0; d < 3; d++) {
                    double de = 0.0;
                    de += drho[d] * v_rho[P];
                    if (ansatz >= 1) {
                        de += 2 * ddrho[hess_addr[d][0]] * rho_g[0][P] * v_gamma[P];
                        de += 2 * ddrho[hess_addr[d][1]] * rho_g[1][P] * v_gamma[P];
                        de += 2 * ddrho[hess_addr[d][2]] * rho_g[2][P] * v_gamma[P];
                    }
                    if (ansatz >= 2) {
                        de += 4 * dtau[d] * v_tau[P];
                    }
                    es[d] = de;
                }
                // ==> END GENERATED CODE <==

                // basis derivative of e, scattered by center; de_tot column
                for (int k2 = 0; k2 < 3 * natom; k2++) DeT[k2][P] = 0.0;
                if (live) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        int C = primary_->function_to_center(function_map[ml]);
                        for (int xd = 0; xd < 3; xd++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: basis rows of de: sum_k v_k F_k(mgga_tau), restricted] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double val = 0.0;
                        val += -4 * U0[P][ml] * phi_i[xd][P][ml] * v_rho[P];
                        if (ansatz >= 1) {
                            double fsig = 0.0, ftau = 0.0;
                            for (int i = 0; i < 3; i++) {
                                double g = -4.0 * U0[P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -4.0 * Uip[i][P][ml] * phi_i[xd][P][ml];
                                fsig += 2.0 * g * rho_g[i][P];
                                if (ansatz >= 2) ftau += -2.0 * Uip[i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                            }
                            val += v_gamma[P] * fsig;
                            if (ansatz >= 2) val += 2.0 * v_tau[P] * ftau;
                        }
                        // ==> END GENERATED CODE <==
                            DeT[3 * C + xd][P] += val;
                        }
                    }
                }
                for (int d = 0; d < 3; d++) DeT[3 * Ag + d][P] += es[d];

                if (!live) continue;

                // MM: second spatial derivative of e on the parent diagonal
                for (int xd = 0; xd < 3; xd++) {
                    for (int yd = xd; yd < 3; yd++) {
                        double d3r[3] = {0.0, 0.0, 0.0};
                        double ddtau = 0.0;
                        if (ansatz >= 1) {
                            for (int i = 0; i < 3; i++) {
                                d3r[i] = 4.0 * (C_DDOT(nlocal, Uhess[hess_addr[xd][yd]][P], 1, phi_i[i][P], 1)
                                                + C_DDOT(nlocal, Uip[yd][P], 1, phi_hess[hess_addr[xd][i]][P], 1)
                                                + C_DDOT(nlocal, Uip[xd][P], 1, phi_hess[hess_addr[yd][i]][P], 1)
                                                + C_DDOT(nlocal, U0[P], 1, phi_3[t3_addr[xd][yd][i]][P], 1));
                                if (ansatz >= 2)
                                    ddtau += C_DDOT(nlocal, Uhess[hess_addr[xd][i]][P], 1,
                                                    phi_hess[hess_addr[yd][i]][P], 1)
                                             + C_DDOT(nlocal, Uip[i][P], 1, phi_3[t3_addr[xd][yd][i]][P], 1);
                            }
                        }
                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_hessian(mgga_tau), restricted] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    double dot_d2grad_rho_gh_grad_rho = 0.0;
                    if (ansatz >= 1) dot_d2grad_rho_gh_grad_rho = d3r[0] * rho_g[0][P] + d3r[1] * rho_g[1][P] + d3r[2] * rho_g[2][P];
                    const double dot_dgrad_rho_g_dgrad_rho_h = ddrho[hess_addr[xd][0]] * ddrho[hess_addr[yd][0]] + ddrho[hess_addr[xd][1]] * ddrho[hess_addr[yd][1]] + ddrho[hess_addr[xd][2]] * ddrho[hess_addr[yd][2]];
                    double dot_dgrad_rho_g_grad_rho = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_g_grad_rho = ddrho[hess_addr[xd][0]] * rho_g[0][P] + ddrho[hess_addr[xd][1]] * rho_g[1][P] + ddrho[hess_addr[xd][2]] * rho_g[2][P];
                    double dot_dgrad_rho_h_grad_rho = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_h_grad_rho = ddrho[hess_addr[yd][0]] * rho_g[0][P] + ddrho[hess_addr[yd][1]] * rho_g[1][P] + ddrho[hess_addr[yd][2]] * rho_g[2][P];
                    double d2e = 0.0;
                    d2e += ddrho[hess_addr[xd][yd]] * v_rho[P];
                    d2e += drho[xd] * drho[yd] * v2_rho2[P];
                    if (ansatz >= 1) {
                        d2e += 2 * dot_d2grad_rho_gh_grad_rho * v_gamma[P];
                        d2e += 2 * dot_dgrad_rho_g_dgrad_rho_h * v_gamma[P];
                        d2e += 2 * dot_dgrad_rho_g_grad_rho * drho[yd] * v2_rho_gamma[P];
                        d2e += 2 * dot_dgrad_rho_h_grad_rho * drho[xd] * v2_rho_gamma[P];
                        d2e += 4 * dot_dgrad_rho_g_grad_rho * dot_dgrad_rho_h_grad_rho * v2_gamma_gamma[P];
                    }
                    if (ansatz >= 2) {
                        d2e += 4 * ddtau * v_tau[P];
                        d2e += 4 * drho[xd] * dtau[yd] * v2_rho_tau[P];
                        d2e += 4 * drho[yd] * dtau[xd] * v2_rho_tau[P];
                        d2e += 16 * dtau[xd] * dtau[yd] * v2_tau_tau[P];
                        d2e += 8 * dot_dgrad_rho_g_grad_rho * dtau[yd] * v2_gamma_tau[P];
                        d2e += 8 * dot_dgrad_rho_h_grad_rho * dtau[xd] * v2_gamma_tau[P];
                    }
                    // ==> END GENERATED CODE <==
                        double t = 0.5 * w[P] * d2e;
                        Hp[3 * Ag + xd][3 * Ag + yd] += t;
                        if (yd != xd) Hp[3 * Ag + yd][3 * Ag + xd] += t;
                    }
                }

                // MB: w d_y(de_X^basis), one transpose member at full weight
                for (int ml = 0; ml < nlocal; ml++) {
                    int C = primary_->function_to_center(function_map[ml]);
                    for (int xd = 0; xd < 3; xd++) {
                        for (int yd = 0; yd < 3; yd++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_row_gradient(mgga_tau), restricted] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double dot_dgrad_rho_h_grad_rho = 0.0;
                        if (ansatz >= 1) dot_dgrad_rho_h_grad_rho = ddrho[hess_addr[yd][0]] * rho_g[0][P] + ddrho[hess_addr[yd][1]] * rho_g[1][P] + ddrho[hess_addr[yd][2]] * rho_g[2][P];
                        double mb = 0.0;
                        mb += -4 * U0[P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * v_rho[P];
                        mb += -4 * Uip[yd][P][ml] * phi_i[xd][P][ml] * v_rho[P];
                        mb += -4 * U0[P][ml] * drho[yd] * phi_i[xd][P][ml] * v2_rho2[P];
                        if (ansatz >= 1) {
                            mb += -8 * U0[P][ml] * ddrho[hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * v_gamma[P];
                            mb += -8 * U0[P][ml] * ddrho[hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * v_gamma[P];
                            mb += -8 * U0[P][ml] * ddrho[hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * v_gamma[P];
                            mb += -8 * U0[P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * rho_g[0][P] * v_gamma[P];
                            mb += -8 * U0[P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * rho_g[1][P] * v_gamma[P];
                            mb += -8 * U0[P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * rho_g[2][P] * v_gamma[P];
                            mb += -8 * Uip[0][P][ml] * ddrho[hess_addr[yd][0]] * phi_i[xd][P][ml] * v_gamma[P];
                            mb += -8 * Uip[0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_g[0][P] * v_gamma[P];
                            mb += -8 * Uip[1][P][ml] * ddrho[hess_addr[yd][1]] * phi_i[xd][P][ml] * v_gamma[P];
                            mb += -8 * Uip[1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_g[1][P] * v_gamma[P];
                            mb += -8 * Uip[2][P][ml] * ddrho[hess_addr[yd][2]] * phi_i[xd][P][ml] * v_gamma[P];
                            mb += -8 * Uip[2][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_g[2][P] * v_gamma[P];
                            mb += -8 * Uip[yd][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * rho_g[0][P] * v_gamma[P];
                            mb += -8 * Uip[yd][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * rho_g[1][P] * v_gamma[P];
                            mb += -8 * Uip[yd][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * rho_g[2][P] * v_gamma[P];
                            mb += -8 * Uhess[hess_addr[yd][0]][P][ml] * phi_i[xd][P][ml] * rho_g[0][P] * v_gamma[P];
                            mb += -8 * Uhess[hess_addr[yd][1]][P][ml] * phi_i[xd][P][ml] * rho_g[1][P] * v_gamma[P];
                            mb += -8 * Uhess[hess_addr[yd][2]][P][ml] * phi_i[xd][P][ml] * rho_g[2][P] * v_gamma[P];
                            mb += -8 * U0[P][ml] * drho[yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_g[0][P] * v2_rho_gamma[P];
                            mb += -8 * U0[P][ml] * drho[yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_g[1][P] * v2_rho_gamma[P];
                            mb += -8 * U0[P][ml] * drho[yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_g[2][P] * v2_rho_gamma[P];
                            mb += -8 * Uip[0][P][ml] * drho[yd] * phi_i[xd][P][ml] * rho_g[0][P] * v2_rho_gamma[P];
                            mb += -8 * Uip[1][P][ml] * drho[yd] * phi_i[xd][P][ml] * rho_g[1][P] * v2_rho_gamma[P];
                            mb += -8 * Uip[2][P][ml] * drho[yd] * phi_i[xd][P][ml] * rho_g[2][P] * v2_rho_gamma[P];
                            mb += -8 * U0[P][ml] * dot_dgrad_rho_h_grad_rho * phi_i[xd][P][ml] * v2_rho_gamma[P];
                            mb += -16 * U0[P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][0]][P][ml] * rho_g[0][P] * v2_gamma_gamma[P];
                            mb += -16 * U0[P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][1]][P][ml] * rho_g[1][P] * v2_gamma_gamma[P];
                            mb += -16 * U0[P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][2]][P][ml] * rho_g[2][P] * v2_gamma_gamma[P];
                            mb += -16 * Uip[0][P][ml] * dot_dgrad_rho_h_grad_rho * phi_i[xd][P][ml] * rho_g[0][P] * v2_gamma_gamma[P];
                            mb += -16 * Uip[1][P][ml] * dot_dgrad_rho_h_grad_rho * phi_i[xd][P][ml] * rho_g[1][P] * v2_gamma_gamma[P];
                            mb += -16 * Uip[2][P][ml] * dot_dgrad_rho_h_grad_rho * phi_i[xd][P][ml] * rho_g[2][P] * v2_gamma_gamma[P];
                        }
                        if (ansatz >= 2) {
                            mb += -4 * Uip[0][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * v_tau[P];
                            mb += -4 * Uip[1][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * v_tau[P];
                            mb += -4 * Uip[2][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * v_tau[P];
                            mb += -4 * Uhess[hess_addr[yd][0]][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * v_tau[P];
                            mb += -4 * Uhess[hess_addr[yd][1]][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * v_tau[P];
                            mb += -4 * Uhess[hess_addr[yd][2]][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * v_tau[P];
                            mb += -4 * Uip[0][P][ml] * drho[yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_rho_tau[P];
                            mb += -16 * Uip[0][P][ml] * dtau[yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_tau_tau[P];
                            mb += -4 * Uip[1][P][ml] * drho[yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_rho_tau[P];
                            mb += -16 * Uip[1][P][ml] * dtau[yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_tau_tau[P];
                            mb += -4 * Uip[2][P][ml] * drho[yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_rho_tau[P];
                            mb += -16 * Uip[2][P][ml] * dtau[yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_tau_tau[P];
                            mb += -16 * U0[P][ml] * dtau[yd] * phi_i[xd][P][ml] * v2_rho_tau[P];
                            mb += -32 * U0[P][ml] * dtau[yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_g[0][P] * v2_gamma_tau[P];
                            mb += -32 * U0[P][ml] * dtau[yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_g[1][P] * v2_gamma_tau[P];
                            mb += -32 * U0[P][ml] * dtau[yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_g[2][P] * v2_gamma_tau[P];
                            mb += -32 * Uip[0][P][ml] * dtau[yd] * phi_i[xd][P][ml] * rho_g[0][P] * v2_gamma_tau[P];
                            mb += -32 * Uip[1][P][ml] * dtau[yd] * phi_i[xd][P][ml] * rho_g[1][P] * v2_gamma_tau[P];
                            mb += -32 * Uip[2][P][ml] * dtau[yd] * phi_i[xd][P][ml] * rho_g[2][P] * v2_gamma_tau[P];
                            mb += -8 * Uip[0][P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][0]][P][ml] * v2_gamma_tau[P];
                            mb += -8 * Uip[1][P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][1]][P][ml] * v2_gamma_tau[P];
                            mb += -8 * Uip[2][P][ml] * dot_dgrad_rho_h_grad_rho * phi_hess[hess_addr[xd][2]][P][ml] * v2_gamma_tau[P];
                        }
                        // ==> END GENERATED CODE <==
                            Hp[3 * C + xd][3 * Ag + yd] += w[P] * mb;
                        }
                    }
                }
            }

            // WG: one transpose member at full weight
            C_DGEMM('N', 'T', 3 * natom, 3 * natom, npoints, 1.0, dwp[0], max_points, DeT[0], max_points, 1.0,
                    Hp[0], 3 * natom);
        }

        // Accumulate contributions to the full Hessian: N.B. these terms are not symmetric!
        for (int ml = 0; ml < nlocal; ml++) {
            int A = primary_->function_to_center(function_map[ml]);
            for (int nl = 0; nl < nlocal; nl++) {
                int B = primary_->function_to_center(function_map[nl]);
                Hp[3 * A + 0][3 * B + 0] += pHXX[ml][nl];
                Hp[3 * A + 1][3 * B + 0] += pHYX[ml][nl];
                Hp[3 * A + 2][3 * B + 0] += pHZX[ml][nl];
                Hp[3 * A + 0][3 * B + 1] += pHXY[ml][nl];
                Hp[3 * A + 1][3 * B + 1] += pHYY[ml][nl];
                Hp[3 * A + 2][3 * B + 1] += pHZY[ml][nl];
                Hp[3 * A + 0][3 * B + 2] += pHXZ[ml][nl];
                Hp[3 * A + 1][3 * B + 2] += pHYZ[ml][nl];
                Hp[3 * A + 2][3 * B + 2] += pHZZ[ml][nl];
            }
        }
    }

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => XC Hessian: Numerical Integrals <=\n\n");
        outfile->Printf("    Functional Value:  %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a>  : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b>  : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }

    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_deriv(old_deriv);
    }
    functional_->set_deriv(old_func_deriv);

    // Reduce the per-thread Hessian contributions into the target Hessian.
    for (const auto& hl : H_local) H->add(hl);

    // RKS
    H->scale(2.0);
    H->hermitivitize();
//    H->print_out();

    return H;
}

//    Define add_trans : x, y -> x + x.transpose(y)
//    ρ = einsum("pm, pn, mnσ -> pσ", φ, φ, D)
//   ∇ρ = einsum("pmx, pn, mnσ -> pxσ", ∇φ, φ, D) + einsum("pm, pnx, mnσ -> pxσ", φ, ∇φ, D)
//      = einsum("pmx, pn, mnσ -> pxσ", ∇φ, φ, add_trans(D, (1, 0, 2)))
//    γ = einsum("pxσ, pxτ -> pστ", ∇ρ, ∇ρ)
//      WARNING! γ has two spin-indices and is symmetric between them. Functionals "break"
//      this symmetry by taking γ_αβ as an argument but not the (identical) γ_βα. So that
//      we can still have two spin-indices, treat ∂/∂γ_βα f = 0 when interpreting our equations.
//      We will use Γ to denote the sum of the γ quantity and its spin-adjoint. Γk and ∂Γ will
//      prove especially useful.
//   We follow these variable names with k to denote that the first instance of D is replaced
//      by an arbitrary matrix named Dk. This is needed for compute_Vx. The matrix Dk is not
//      a density, but in the context of TDDFT, it is a candidate for the excitation and
//      de-excitation components of the transition density.

// E_XC = einsum("p, p", w, f)
// Operator ∂/∂D is needed in compute_V. You can assume the density is hermitian.
// Operator ∂^2/∂D^2 is needed in compute_Vx and then multiplied by a qrτ pseudo-density.
//    Never assume the pseudo-density is hermitian.
// Operator ∂/∂(x,i) is needed in compute_gradient. You can assume the density is hermitian.
// The equations we present are not spin-adapted.
// For singlet spin-adaptation (which is normally what you want), just replace all spin indices
//    with alpha. The spin-free intermediates are defined so this is the same thing as summing
//    over all spin cases for internal indices and choosing alpha for external indices.
// The triplet spin-adaptation of ∂^2/∂D^2 is needed when describing spin-symmetry breaking
//    phenomena, e.g., excitation to a triplet or symmetry-breaking orbital rotations.
//    This is derived by taking ∂^2/∂D^2[same-spin] - ∂^2/∂D^2[opposite-spin].
//    Incidentally, the + combination provides the singlet spin-adaptation without redefining intermediates.
// Geometric derivative equations neglect the implicit ∂D/∂x terms. These are accounted for separately.
//    For the first derivative, D is assumed to satisfy the SCF equations. ∂E/∂D = 0 means ∂E/∂D ∂D/∂x is
//    rigorously zero. Furthermore, densities are assumed hermitian.
// Geometric derivative equations use a compound index (i, x) to refer to displacing atom i in the x
//    direction. Accordingly, we define δ_μi = 1 if μ centered on atom i, else 0. In particular,
//    d/d(x,i) φ_μ,p = - (d/dx φ_μ,p) * δ_μi, where the minus sign is needed because moving
//    the φ center in the + direction is equivalent to evaluating φ in the - direction.
//

// LSDA
//
// f explicitly depends on ρ
//
// ∂                                           ∂
// -- E_XC = einsum("p, pσ, pm, pn -> mnσ", w, -- f, φ, φ )
// ∂D                                          ∂ρ
//
// ∂^2                                                       ∂^2
// ---- E_XC = einsum("p, pστ, pm, pn, pq, pr -> mnσqrτ", w, ---- f, φ, φ, φ, φ )
// ∂D^2                                                      ∂ρ^2
//
// ∂^2                                                     ∂^2
// ---- E_XC @ Dk = einsum("p, pστ, pm, pn, pτ -> mnσ", w, ---- f, φ, φ, ρk )
// ∂D^2                                                    ∂ρ^2
//
// ∂                                                         ∂     ∂
// ------ E_XC = -einsum("p, pσ, pmx, pn, mnσ, mi -> ix", w, -- f, -- φ, φ, D, δ)
// ∂(x,i)                                                    ∂ρ    ∂x
//                                                           ∂        ∂
//               -einsum("p, pσ, pm, pnx, mnσ, ni -> ix", w, -- f, φ, -- φ, D, δ)
//                                                           ∂ρ       ∂x
//                                                               ∂        ∂
//             = -2 * einsum("p, pσ, pm, pnx, mnσ, ni -> ix", w, -- f, φ, -- φ, D, δ)
//                                                               ∂ρ       ∂x
//             [for D hermitian... if D ISN'T hermitian, just replace D with the hermitivitzed version]
// ∂                                                                        ∂         ∂^2
// ----------- E_XC = 2 * einsum("p, pσ, pm, pnxy, mnσ, ni, nj -> ixjy", w, -- f, φ, ---- φ, D, δ, δ)
// ∂(x,i)(y,j)                                                              ∂ρ        ∂x∂y
//                                                                          ∂     ∂     ∂
//                  + 2 * einsum("p, pσ, pmx, pny, mnσ, mi, nj -> ixjy", w, -- f, -- φ, -- φ, D, δ, δ)
//                                                                          ∂ρ    ∂x    ∂y
//                                                                                        ∂        ∂
//                  + 4 * einsum("p, pστ, pm, pnx, mnσ, pr, psy, rsτ, mi, sj -> ixjy", w, -- f, φ, -- φ, D, δ, δ)
//                                                                                        ∂ρ       ∂x
// ∂                      [for D hermitian; if not hermitian, hermitivize]
// --------                                                            ∂        ∂
// ∂(x,i)∂D            = -2 * einsum("p, pσ, pm, pnx, ni -> ixmnσ", w, -- f, φ, -- φ, δ)
//                                                                     ∂ρ       ∂x
//                                                                                   ∂^2        ∂
//                       -2 * einsum("p, pτσ, pr, psx, rsσ, ni, pm, pn -> ixmnσ", w, ---- f, φ, -- φ, D, δ, φ, φ)
//                                                                                   ∂ρ^2       ∂x
//             [for D hermitian... if D ISN'T hermitian, just replace D with the hermitivitzed version]

// GGA
//
// f explicitly depends on ρ and γ.
// All terms below are added to the LSDA terms.
//
// ∂                                                  ∂
// -- E_XC = einsum("p, pστ, pxσ, pmx, pn -> mnτ", w, -- f, ∇ρ, ∇φ, φ )
// ∂D                                                 ∂γ
//                                                    ∂
//          +einsum("p, pστ, pxσ, pm, pnx -> mnτ", w, -- f, ∇ρ, φ, ∇φ )
//                                                    ∂γ
//                                                    ∂
//          +einsum("p, pστ, pmx, pn, pxτ -> mnσ", w, -- f, ∇φ, φ, ∇ρ )
//                                                    ∂γ
//                                                    ∂
//          +einsum("p, pστ, pm, pnx, pxτ -> mnσ", w, -- f, φ, ∇φ, ∇ρ )
//                                                    ∂γ
//          The effect of (2) is to adjoint over AO indices from (1).
//          The effect of (4) is to adjoint over AO indices from (3).
//          The effect of (3) is to swap whether the density contracts with the left or right γ spin index.
//          Define 
//          ∂                ∂
//          -- f = add_trans(-- f, (0, 2, 1))
//          ∂Γ               ∂γ
//          ...which is absolutely abuse of notation, but look at how pretty this re-formulation is:
//                                                             ∂
//        = add_trans(einsum("p, pστ, xpm, pn, xpτ -> mnσ", w, -- f, ∇φ, φ, ∇ρ ), (1, 0, 2))
//                                                             ∂Γ
//
// ∂^2
// ---- E_XC
// ∂D^2
//
// Term 1
//  Define temp = add_trans(einsum("xpr, ps -> xprs", ∇φ, φ), (0, 1, 3, 2))
//                                                           ∂
//  = add_trans(einsum("p, pστ, xpm, pn, xprs -> mnσrsτ", w, -- f, ∇φ, φ, temp ), (1, 0, 2, 3, 4, 5))
//                                                           ∂Γ
//
// Term 2
//                                                                        ∂^2
//  temp = einsum("p, pτσυ, xpm, pn, xpυ, pr, ps -> mnσrsτ", w, add_trans(---- f, (0, 1, 3, 2)), ∇φ, φ, ∇ρ, φ, φ )
//                                                                        ∂ρ∂Γ
//  = add_trans(temp, (3, 4, 5, 0, 1, 2))
//
// Term 3
//                                                                     ∂^2
//  temp = einsum("p, pσυτχ, xpm, pn, xpυ, pry, ps, pyχ -> mnσrsτ", w, ---- f, ∇φ, φ, ∇ρ, ∇φ, φ, ∇ρ ))
//                                                                     ∂Γ^2
//  = add_trans(add_trans(temp, (1, 0, 2, 3, 4, 5)), (0, 1, 2, 4, 3, 5))
//
// ∂^2
// ---- E_XC @ Dk
// ∂D^2
//
// Term 1
//                                                       ∂
//  = add_trans(einsum("p, pστ, xpm, pn, xpτ -> mnσ", w, -- f, ∇φ, φ, ∇ρk ), (1, 0, 2))
//                                                       ∂Γ
//
// Term 2a
//                                                            ∂^2
//  = add_trans(einsum("p, pτσυ, xpm, pn, xpυ, pτ -> mnσ", w, ---- f, ∇φ, φ, ∇ρ, ρk ), (1, 0, 2))
//                                                            ∂ρ∂Γ
// Term 2b
//                                             ∂^2
//  = einsum("p, pτσυ, pσυ, pr, ps -> rsτ", w, ---- f, Γk, φ, φ )
//                                             ∂ρ∂γ
//
// Term 3
//                                                              ∂^2
//  = add_trans(einsum("p, pσυτχ, xpm, pn, xpυ, pτχ -> mnσ", w, ---- f, ∇φ, φ, ∇ρ, Γk ), (1, 0, 2))
//                                                              ∂Γ∂γ

UV::UV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options)
    : VBase(functional, primary, options) {}
UV::~UV() {}
void UV::initialize() {
    VBase::initialize();
    int max_points = grid_->max_points();
    int max_functions = grid_->max_functions();
    for (size_t i = 0; i < num_threads_; i++) {
        // Need a points worker per thread
        std::shared_ptr<PointFunctions> point_tmp = std::make_shared<UKSFunctions>(primary_, max_points, max_functions);
        point_tmp->set_ansatz(functional_->ansatz());
        point_tmp->set_cache_map(&cache_map_);
        point_workers_.push_back(point_tmp);
    }
}
void UV::finalize() { VBase::finalize(); }
void UV::print_header() const { VBase::print_header(); }
void UV::compute_V(std::vector<SharedMatrix> ret) {
    // => Validate object <=
    timer_on("UV: Form V");
    if ((D_AO_.size() != 2) || (ret.size() != 2)) {
        throw PSIEXCEPTION("V: UKS should have two D/V Matrices");
    }

    if (functional_->needs_grac()) {
        throw PSIEXCEPTION("V: UKS cannot compute GRAC corrections.");
    }

    // => Special BrianQC Logic <=
#ifdef USING_BrianQC
    if (brianEnable and brianEnableDFT) {
        double DFTEnergy;
        brianSCFBuildFockDFT(&brianCookie,
            D_AO_[0]->get_pointer(0),
            D_AO_[1]->get_pointer(0),
            ret[0]->get_pointer(0),
            ret[1]->get_pointer(0),
            &DFTEnergy
        );
        checkBrian();
        
        quad_values_["VV10"] = 0.0; // NOTE: BrianQC doesn't compute the VV10 term separately, it just includes it in the DFT energy term
        quad_values_["FUNCTIONAL"] = DFTEnergy;
        quad_values_["RHO_A"] = 0.0;
        quad_values_["RHO_AX"] = 0.0;
        quad_values_["RHO_AY"] = 0.0;
        quad_values_["RHO_AZ"] = 0.0;
        quad_values_["RHO_B"] = 0.0;
        quad_values_["RHO_BX"] = 0.0;
        quad_values_["RHO_BY"] = 0.0;
        quad_values_["RHO_BZ"] = 0.0;
        
        return;
    }
#endif

    // => Initialize variables, esp. pointers and matrices <=
    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Setup the pointers
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0], D_AO_[1]);
    }

    // Per thread temporaries
    std::vector<SharedMatrix> Va_local, Vb_local;
    std::vector<std::shared_ptr<Vector>> Qa_temp, Qb_temp;
    for (size_t i = 0; i < num_threads_; i++) {
        Va_local.push_back(std::make_shared<Matrix>("Va Temp", max_functions, max_functions));
        Vb_local.push_back(std::make_shared<Matrix>("Vb Temp", max_functions, max_functions));
        Qa_temp.push_back(std::make_shared<Vector>("Quadrature A Temp", max_points));
        Qb_temp.push_back(std::make_shared<Vector>("Quadrature B Temp", max_points));
    }

    auto Va_AO = std::make_shared<Matrix>("Va Temp", nbf_, nbf_);
    auto Vb_AO = std::make_shared<Matrix>("Vb Temp", nbf_, nbf_);
    auto Vap = Va_AO->pointer();
    auto Vbp = Vb_AO->pointer();

    std::vector<double> functionalq(num_threads_);
    std::vector<double> rhoaq(num_threads_);
    std::vector<double> rhoaxq(num_threads_);
    std::vector<double> rhoayq(num_threads_);
    std::vector<double> rhoazq(num_threads_);
    std::vector<double> rhobq(num_threads_);
    std::vector<double> rhobxq(num_threads_);
    std::vector<double> rhobyq(num_threads_);
    std::vector<double> rhobzq(num_threads_);

    // => Compute V <=
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Define block/thread-specific variables <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto Va2p = Va_local[rank]->pointer();
        auto Vb2p = Vb_local[rank]->pointer();
        auto QTap = Qa_temp[rank]->pointer();
        auto QTbp = Qb_temp[rank]->pointer();

        // Scratch
        auto Tap = pworker->scratch()[0]->pointer();
        auto Tbp = pworker->scratch()[1]->pointer();

        auto block = grid_->blocks()[Q];
        auto npoints = block->npoints();
        auto x = block->x();
        auto y = block->y();
        auto z = block->z();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        auto nlocal = function_map.size();

        // ==> Compute rho, gamma, etc. for block <==
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block, false);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <==
        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);
        parallel_timer_off("Functional", rank);

        if (debug_ > 3) {
            block->print("outfile", debug_);
            pworker->print("outfile", debug_);
        }

        // ==> Define pointers to intermediates <==
        parallel_timer_on("V_xc", rank);
        auto phi = pworker->basis_value("PHI")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto rho_b = pworker->point_value("RHO_B")->pointer();
        auto zk = vals["V"]->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_b = vals["V_RHO_B"]->pointer();
        auto coll_funcs = pworker->basis_value("PHI")->ncol();

        // ==> Compute quadrature values <== //
        functionalq[rank] += C_DDOT(npoints, w, 1, zk, 1);
        for (int P = 0; P < npoints; P++) {
            QTap[P] = w[P] * rho_a[P];
            QTbp[P] = w[P] * rho_b[P];
        }
        rhoaq[rank] += C_DDOT(npoints, w, 1, rho_a, 1);
        rhoaxq[rank] += C_DDOT(npoints, QTap, 1, x, 1);
        rhoayq[rank] += C_DDOT(npoints, QTap, 1, y, 1);
        rhoazq[rank] += C_DDOT(npoints, QTap, 1, z, 1);
        rhobq[rank] += C_DDOT(npoints, w, 1, rho_b, 1);
        rhobxq[rank] += C_DDOT(npoints, QTbp, 1, x, 1);
        rhobyq[rank] += C_DDOT(npoints, QTbp, 1, y, 1);
        rhobzq[rank] += C_DDOT(npoints, QTbp, 1, z, 1);

        // ==> LSDA contribution <== //
        //                                               ∂
        // Ta, Tb := 1/2 einsum("p, p, pn -> pnσ", w, φ, -- f)[σ = α, β]
        //                                               ∂ρ
        // timer_on("V: LSDA");
        for (int P = 0; P < npoints; P++) {
            std::fill(Tap[P], Tap[P] + nlocal, 0.0);
            std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
            C_DAXPY(nlocal, 0.5 * v_rho_a[P] * w[P], phi[P], 1, Tap[P], 1);
            C_DAXPY(nlocal, 0.5 * v_rho_b[P] * w[P], phi[P], 1, Tbp[P], 1);
        }
        // timer_off("V: LSDA");

        // ==> GGA contribution <== //
        if (ansatz >= 1) {
            //                                                                      ∂
            // Ta, Tb += einsum("p, στ, pστ, xpτ, xpn -> pnσ", w, (σ == τ) ? 2 : 1, -- f, ∇ρ, ∇φ)[σ = α, β]
            //                                                                      ∂γ
            // timer_on("V: GGA");
            auto phix = pworker->basis_value("PHI_X")->pointer();
            auto phiy = pworker->basis_value("PHI_Y")->pointer();
            auto phiz = pworker->basis_value("PHI_Z")->pointer();
            auto rho_ax = pworker->point_value("RHO_AX")->pointer();
            auto rho_ay = pworker->point_value("RHO_AY")->pointer();
            auto rho_az = pworker->point_value("RHO_AZ")->pointer();
            auto rho_bx = pworker->point_value("RHO_BX")->pointer();
            auto rho_by = pworker->point_value("RHO_BY")->pointer();
            auto rho_bz = pworker->point_value("RHO_BZ")->pointer();
            auto v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            auto v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            auto v_gamma_bb = vals["V_GAMMA_BB"]->pointer();

            for (int P = 0; P < npoints; P++) {
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_aa[P] * rho_ax[P] + v_gamma_ab[P] * rho_bx[P]), phix[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_aa[P] * rho_ay[P] + v_gamma_ab[P] * rho_by[P]), phiy[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_aa[P] * rho_az[P] + v_gamma_ab[P] * rho_bz[P]), phiz[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_bb[P] * rho_bx[P] + v_gamma_ab[P] * rho_ax[P]), phix[P], 1,
                        Tbp[P], 1);
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_bb[P] * rho_by[P] + v_gamma_ab[P] * rho_ay[P]), phiy[P], 1,
                        Tbp[P], 1);
                C_DAXPY(nlocal, w[P] * (2.0 * v_gamma_bb[P] * rho_bz[P] + v_gamma_ab[P] * rho_az[P]), phiz[P], 1,
                        Tbp[P], 1);
            }
            // timer_off("V: GGA");
        }

        // timer_on("V: LSDA");
        // ==> Contract Ta and Tba aginst φ, replacing a point index with  an AO index <==
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi[0], coll_funcs, Tap[0], max_functions, 0.0, Va2p[0],
                max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi[0], coll_funcs, Tbp[0], max_functions, 0.0, Vb2p[0],
                max_functions);

        // ==> Add the adjoint to complete the LDA and GGA contributions  <==
        for (int m = 0; m < nlocal; m++) {
            for (int n = 0; n <= m; n++) {
                Va2p[m][n] = Va2p[n][m] = Va2p[m][n] + Va2p[n][m];
                Vb2p[m][n] = Vb2p[n][m] = Vb2p[m][n] + Vb2p[n][m];
            }
        }
        // timer_off("V: LSDA");

        // ==> Meta contribution <== //
        if (ansatz >= 2) {
            // timer_on("V: Meta");
            auto phix = pworker->basis_value("PHI_X")->pointer();
            auto phiy = pworker->basis_value("PHI_Y")->pointer();
            auto phiz = pworker->basis_value("PHI_Z")->pointer();
            auto v_tau_a = vals["V_TAU_A"]->pointer();
            auto v_tau_b = vals["V_TAU_B"]->pointer();

            double** phi[3];
            phi[0] = phix;
            phi[1] = phiy;
            phi[2] = phiz;

            double* v_tau[2];
            v_tau[0] = v_tau_a;
            v_tau[1] = v_tau_b;

            double** V_val[2];
            V_val[0] = Va2p;
            V_val[1] = Vb2p;

            for (int s = 0; s < 2; s++) {
                double** V2p = V_val[s];
                double* v_taup = v_tau[s];
                for (int i = 0; i < 3; i++) {
                    double** phiw = phi[i];
                    for (int P = 0; P < npoints; P++) {
                        std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                        C_DAXPY(nlocal, v_taup[P] * w[P], phiw[P], 1, Tap[P], 1);
                    }
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phiw[0], coll_funcs, Tap[0], max_functions, 1.0,
                            V2p[0], max_functions);
                }
            }

            // timer_off("V: Meta");
        }

        // ==> Unpacking <== //
        for (int ml = 0; ml < nlocal; ml++) {
            int mg = function_map[ml];
            for (int nl = 0; nl < ml; nl++) {
                int ng = function_map[nl];
#pragma omp atomic update
                Vap[mg][ng] += Va2p[ml][nl];
#pragma omp atomic update
                Vap[ng][mg] += Va2p[ml][nl];
#pragma omp atomic update
                Vbp[mg][ng] += Vb2p[ml][nl];
#pragma omp atomic update
                Vbp[ng][mg] += Vb2p[ml][nl];
            }
#pragma omp atomic update
            Vap[mg][mg] += Va2p[ml][ml];
#pragma omp atomic update
            Vbp[mg][mg] += Vb2p[ml][ml];
        }
        parallel_timer_off("V_xc", rank);
    }

    // Do we need VV10?
    double vv10_e = 0.0;
    if (functional_->needs_vv10()) {
        SharedMatrix Ds = D_AO_[0]->clone();
        Ds->axpy(1.0, D_AO_[1]);
        Ds->scale(0.5);  // Will be scaled by a factor of 2 in vv10_nlc

        SharedMatrix V_vv10 = Ds->clone();
        V_vv10->zero();

        vv10_e = vv10_nlc(Ds, V_vv10);

        Va_AO->add(V_vv10);
        Vb_AO->add(V_vv10);
    }

    // Set the result
    if (AO2USO_) {
        ret[0]->apply_symmetry(Va_AO, AO2USO_);
        ret[1]->apply_symmetry(Vb_AO, AO2USO_);
    } else {
        ret[0]->copy(Va_AO);
        ret[1]->copy(Vb_AO);
    }

    quad_values_["VV10"] = vv10_e;
    quad_values_["FUNCTIONAL"] = std::accumulate(functionalq.begin(), functionalq.end(), 0.0);
    quad_values_["RHO_A"] = std::accumulate(rhoaq.begin(), rhoaq.end(), 0.0);
    quad_values_["RHO_AX"] = std::accumulate(rhoaxq.begin(), rhoaxq.end(), 0.0);
    quad_values_["RHO_AY"] = std::accumulate(rhoayq.begin(), rhoayq.end(), 0.0);
    quad_values_["RHO_AZ"] = std::accumulate(rhoazq.begin(), rhoazq.end(), 0.0);
    quad_values_["RHO_B"] = std::accumulate(rhobq.begin(), rhobq.end(), 0.0);
    quad_values_["RHO_BX"] = std::accumulate(rhobxq.begin(), rhobxq.end(), 0.0);
    quad_values_["RHO_BY"] = std::accumulate(rhobyq.begin(), rhobyq.end(), 0.0);
    quad_values_["RHO_BZ"] = std::accumulate(rhobzq.begin(), rhobzq.end(), 0.0);

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => Numerical Integrals <=\n\n");
        outfile->Printf("    Functional Value:  %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a>  : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b>  : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }
    timer_off("UV: Form V");
}
std::vector<SharedMatrix> UV::compute_fock_derivatives() {
    timer_on("UV: Form Fx");

    int natoms = primary_->molecule()->natom();
    std::vector<SharedMatrix> Vx(6*natoms);
    for(int n = 0; n < Vx.size(); ++n) {
        std::string spin = (n % 2) ? "beta" : "alpha";
        Vx[n] = std::make_shared<Matrix>("Vx for Perturbation " + std::to_string(n / 2) + ", " + spin, nbf_, nbf_);
    }
    if (D_AO_.size() != 2) {
        throw PSIEXCEPTION("DFT Hessian: UKS should have two D Matrices");
    }

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("DFT Hessian: UKS cannot compute VV10 Fx contribution.");
    }

    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    int ansatz = functional_->ansatz();

    int old_func_deriv = functional_->deriv();
    int old_point_deriv = point_workers_[0]->deriv();

    // How many functions are there (for lda in Vtemp, T)
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // Set pointers to SCF density. The basis-derivative terms need one more
    // collocation derivative than the potential itself: second derivatives
    // for the GGA gradient and meta kinetic fields and seeds.
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0], D_AO_[1]);
        point_workers_[i]->set_deriv(ansatz >= 1 ? 2 : 1);
    }

    // Per [R]ank quantities: per spin, the left-factor accumulators T0
    // (contracted against phi) and T1-T3 (contracted against grad phi), plus
    // the density-contracted collocations U0 = phi D, Ui = dphi_i D.
    std::vector<SharedMatrix> R_Vx_local;
    std::vector<std::vector<SharedMatrix>> R_Ta_local(num_threads_), R_Ua_local(num_threads_);
    std::vector<std::vector<SharedMatrix>> R_Tb_local(num_threads_), R_Ub_local(num_threads_);
    for (size_t i = 0; i < num_threads_; i++) {
        R_Vx_local.push_back(std::make_shared<Matrix>("Vx Temp", max_functions, max_functions));
        int nmat = (ansatz >= 1 ? 4 : 1);
        for (int j = 0; j < nmat; j++) {
            R_Ta_local[i].push_back(std::make_shared<Matrix>("Ta Temp", max_points, max_functions));
            R_Ua_local[i].push_back(std::make_shared<Matrix>("Ua Temp", max_points, max_functions));
            R_Tb_local[i].push_back(std::make_shared<Matrix>("Tb Temp", max_points, max_functions));
            R_Ub_local[i].push_back(std::make_shared<Matrix>("Ub Temp", max_points, max_functions));
        }
        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

// Traverse the blocks of points
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
// Get thread info
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // => Setup <= //
        std::shared_ptr<SuperFunctional> fworker = functional_workers_[rank];
        std::shared_ptr<PointFunctions> pworker = point_workers_[rank];
        double **Vx_localp = R_Vx_local[rank]->pointer();

        std::shared_ptr<BlockOPoints> block = grid_->blocks()[Q];
        int npoints = block->npoints();
        double* w = block->w();
        const std::vector<int>& function_map = block->functions_local_to_global();
        double** Dap = pworker->D_scratch()[0]->pointer();
        double** Dbp = pworker->D_scratch()[1]->pointer();
        int nlocal = function_map.size();

        // Compute Rho, Phi, etc
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // Compute functional values
        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);
        parallel_timer_off("Functional", rank);

        // => Grab quantities <= //
        // LSDA
        auto phi = pworker->basis_value("PHI")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto rho_b = pworker->point_value("RHO_B")->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_b = vals["V_RHO_B"]->pointer();
        auto v2_rho2_aa = vals["V_RHO_A_RHO_A"]->pointer();
        auto v2_rho2_ab = vals["V_RHO_A_RHO_B"]->pointer();
        auto v2_rho2_bb = vals["V_RHO_B_RHO_B"]->pointer();
        size_t coll_funcs = pworker->basis_value("PHI")->ncol();

        // First basis derivatives, always needed for the density derivative
        double** phi_i[3];
        phi_i[0] = pworker->basis_value("PHI_X")->pointer();
        phi_i[1] = pworker->basis_value("PHI_Y")->pointer();
        phi_i[2] = pworker->basis_value("PHI_Z")->pointer();

        // GGA
        double* rho_ag[3];
        double* rho_bg[3];
        double* v_gamma_aa = nullptr;
        double* v_gamma_ab = nullptr;
        double* v_gamma_bb = nullptr;
        double* v2_rho_a_gamma_aa = nullptr;
        double* v2_rho_a_gamma_ab = nullptr;
        double* v2_rho_a_gamma_bb = nullptr;
        double* v2_rho_b_gamma_aa = nullptr;
        double* v2_rho_b_gamma_ab = nullptr;
        double* v2_rho_b_gamma_bb = nullptr;
        double* v2_gamma_aa_gamma_aa = nullptr;
        double* v2_gamma_aa_gamma_ab = nullptr;
        double* v2_gamma_aa_gamma_bb = nullptr;
        double* v2_gamma_ab_gamma_ab = nullptr;
        double* v2_gamma_ab_gamma_bb = nullptr;
        double* v2_gamma_bb_gamma_bb = nullptr;
        double** phi_hess[6];
        int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
        if (ansatz >= 1) {
            rho_ag[0] = pworker->point_value("RHO_AX")->pointer();
            rho_ag[1] = pworker->point_value("RHO_AY")->pointer();
            rho_ag[2] = pworker->point_value("RHO_AZ")->pointer();
            rho_bg[0] = pworker->point_value("RHO_BX")->pointer();
            rho_bg[1] = pworker->point_value("RHO_BY")->pointer();
            rho_bg[2] = pworker->point_value("RHO_BZ")->pointer();
            v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            v_gamma_bb = vals["V_GAMMA_BB"]->pointer();
            v2_rho_a_gamma_aa = vals["V_RHO_A_GAMMA_AA"]->pointer();
            v2_rho_a_gamma_ab = vals["V_RHO_A_GAMMA_AB"]->pointer();
            v2_rho_a_gamma_bb = vals["V_RHO_A_GAMMA_BB"]->pointer();
            v2_rho_b_gamma_aa = vals["V_RHO_B_GAMMA_AA"]->pointer();
            v2_rho_b_gamma_ab = vals["V_RHO_B_GAMMA_AB"]->pointer();
            v2_rho_b_gamma_bb = vals["V_RHO_B_GAMMA_BB"]->pointer();
            v2_gamma_aa_gamma_aa = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
            v2_gamma_aa_gamma_ab = vals["V_GAMMA_AA_GAMMA_AB"]->pointer();
            v2_gamma_aa_gamma_bb = vals["V_GAMMA_AA_GAMMA_BB"]->pointer();
            v2_gamma_ab_gamma_ab = vals["V_GAMMA_AB_GAMMA_AB"]->pointer();
            v2_gamma_ab_gamma_bb = vals["V_GAMMA_AB_GAMMA_BB"]->pointer();
            v2_gamma_bb_gamma_bb = vals["V_GAMMA_BB_GAMMA_BB"]->pointer();
            phi_hess[0] = pworker->basis_value("PHI_XX")->pointer();
            phi_hess[1] = pworker->basis_value("PHI_XY")->pointer();
            phi_hess[2] = pworker->basis_value("PHI_XZ")->pointer();
            phi_hess[3] = pworker->basis_value("PHI_YY")->pointer();
            phi_hess[4] = pworker->basis_value("PHI_YZ")->pointer();
            phi_hess[5] = pworker->basis_value("PHI_ZZ")->pointer();
        }

        // Meta
        double* v_tau_a = nullptr;
        double* v_tau_b = nullptr;
        double* v2_rho_a_tau_a = nullptr;
        double* v2_rho_a_tau_b = nullptr;
        double* v2_rho_b_tau_a = nullptr;
        double* v2_rho_b_tau_b = nullptr;
        double* v2_gamma_aa_tau_a = nullptr;
        double* v2_gamma_aa_tau_b = nullptr;
        double* v2_gamma_ab_tau_a = nullptr;
        double* v2_gamma_ab_tau_b = nullptr;
        double* v2_gamma_bb_tau_a = nullptr;
        double* v2_gamma_bb_tau_b = nullptr;
        double* v2_tau_a_tau_a = nullptr;
        double* v2_tau_a_tau_b = nullptr;
        double* v2_tau_b_tau_b = nullptr;
        if (ansatz >= 2) {
            v_tau_a = vals["V_TAU_A"]->pointer();
            v_tau_b = vals["V_TAU_B"]->pointer();
            v2_rho_a_tau_a = vals["V_RHO_A_TAU_A"]->pointer();
            v2_rho_a_tau_b = vals["V_RHO_A_TAU_B"]->pointer();
            v2_rho_b_tau_a = vals["V_RHO_B_TAU_A"]->pointer();
            v2_rho_b_tau_b = vals["V_RHO_B_TAU_B"]->pointer();
            v2_gamma_aa_tau_a = vals["V_GAMMA_AA_TAU_A"]->pointer();
            v2_gamma_aa_tau_b = vals["V_GAMMA_AA_TAU_B"]->pointer();
            v2_gamma_ab_tau_a = vals["V_GAMMA_AB_TAU_A"]->pointer();
            v2_gamma_ab_tau_b = vals["V_GAMMA_AB_TAU_B"]->pointer();
            v2_gamma_bb_tau_a = vals["V_GAMMA_BB_TAU_A"]->pointer();
            v2_gamma_bb_tau_b = vals["V_GAMMA_BB_TAU_B"]->pointer();
            v2_tau_a_tau_a = vals["V_TAU_A_TAU_A"]->pointer();
            v2_tau_a_tau_b = vals["V_TAU_A_TAU_B"]->pointer();
            v2_tau_b_tau_b = vals["V_TAU_B_TAU_B"]->pointer();
        }

        // Zero out the functional derivatives where the density is small
        for (int P = 0; P < npoints; P++) {
            if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) {
                v_rho_a[P] = 0.0;
                v_rho_b[P] = 0.0;
                v2_rho2_aa[P] = 0.0;
                v2_rho2_ab[P] = 0.0;
                v2_rho2_bb[P] = 0.0;
                if (ansatz >= 1) {
                    v_gamma_aa[P] = 0.0;
                    v_gamma_ab[P] = 0.0;
                    v_gamma_bb[P] = 0.0;
                    v2_rho_a_gamma_aa[P] = 0.0;
                    v2_rho_a_gamma_ab[P] = 0.0;
                    v2_rho_a_gamma_bb[P] = 0.0;
                    v2_rho_b_gamma_aa[P] = 0.0;
                    v2_rho_b_gamma_ab[P] = 0.0;
                    v2_rho_b_gamma_bb[P] = 0.0;
                    v2_gamma_aa_gamma_aa[P] = 0.0;
                    v2_gamma_aa_gamma_ab[P] = 0.0;
                    v2_gamma_aa_gamma_bb[P] = 0.0;
                    v2_gamma_ab_gamma_ab[P] = 0.0;
                    v2_gamma_ab_gamma_bb[P] = 0.0;
                    v2_gamma_bb_gamma_bb[P] = 0.0;
                }
                if (ansatz >= 2) {
                    v_tau_a[P] = 0.0;
                    v_tau_b[P] = 0.0;
                    v2_rho_a_tau_a[P] = 0.0;
                    v2_rho_a_tau_b[P] = 0.0;
                    v2_rho_b_tau_a[P] = 0.0;
                    v2_rho_b_tau_b[P] = 0.0;
                    v2_gamma_aa_tau_a[P] = 0.0;
                    v2_gamma_aa_tau_b[P] = 0.0;
                    v2_gamma_ab_tau_a[P] = 0.0;
                    v2_gamma_ab_tau_b[P] = 0.0;
                    v2_gamma_bb_tau_a[P] = 0.0;
                    v2_gamma_bb_tau_b[P] = 0.0;
                    v2_tau_a_tau_a[P] = 0.0;
                    v2_tau_a_tau_b[P] = 0.0;
                    v2_tau_b_tau_b[P] = 0.0;
                }
            }
        }

        // => Density-contracted collocations, shared by all atoms <= //
        double** U0ap = R_Ua_local[rank][0]->pointer();
        double** U0bp = R_Ub_local[rank][0]->pointer();
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dap[0], max_functions, 0.0, U0ap[0],
                max_functions);
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbp[0], max_functions, 0.0, U0bp[0],
                max_functions);
        double** Uiap[3] = {nullptr, nullptr, nullptr};
        double** Uibp[3] = {nullptr, nullptr, nullptr};
        if (ansatz >= 1) {
            for (int i = 0; i < 3; i++) {
                Uiap[i] = R_Ua_local[rank][i + 1]->pointer();
                Uibp[i] = R_Ub_local[rank][i + 1]->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dap[0], max_functions, 0.0,
                        Uiap[i][0], max_functions);
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dbp[0], max_functions, 0.0,
                        Uibp[i][0], max_functions);
            }
        }

        double** T0ap = R_Ta_local[rank][0]->pointer();
        double** T0bp = R_Tb_local[rank][0]->pointer();
        double** Tiap[3] = {nullptr, nullptr, nullptr};
        double** Tibp[3] = {nullptr, nullptr, nullptr};
        if (ansatz >= 1) {
            for (int i = 0; i < 3; i++) {
                Tiap[i] = R_Ta_local[rank][i + 1]->pointer();
                Tibp[i] = R_Tb_local[rank][i + 1]->pointer();
            }
        }

        for(int atom = 0; atom < primary_->molecule()->natom(); ++atom){
            // Find first and last basis functions on this atom, from the subset of bfs being handled by this block of points
            auto first_func_iter = std::find_if(function_map.begin(), function_map.end(), [&](int i) {return primary_->function_to_center(i) == atom;});
            if(first_func_iter == function_map.end()) continue;
            auto last_func_riter = std::find_if(function_map.rbegin(), function_map.rend(), [&](int i) {return primary_->function_to_center(i) == atom;});
            if(last_func_riter == function_map.rend()) continue;
            auto last_func_iter = last_func_riter.base(); // convert to forward iterator

            int first_func_addr = std::distance(function_map.begin(), first_func_iter);
            int nfuncs = std::distance(first_func_iter, last_func_iter);
            int off = first_func_addr;

            for (int x = 0; x < 3; x++) {
                // This routine returns the FULL derivative of the spin Fock
                // matrices with respect to the perturbation, at fixed density
                // and fixed grid. The accumulation below visits every (m, n)
                // pair from both sides, doubling the (T + T^t) assembly, so
                // each pattern is assembled here at a QUARTER of its full
                // weight (symmetric patterns) or half (adjoint pairs).
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0ap[P], T0ap[P] + nlocal, 0.0);
                    std::fill(T0bp[P], T0bp[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        for (int i = 0; i < 3; i++) {
                            std::fill(Tiap[i][P], Tiap[i][P] + nlocal, 0.0);
                            std::fill(Tibp[i][P], Tibp[i][P] + nlocal, 0.0);
                        }
                    }

                    // plumbing: the atom-restricted fixed-grid perturbed spin fields
                    double rho_ak = -2.0 * C_DDOT(nfuncs, &U0ap[P][off], 1, &phi_i[x][P][off], 1);
                    double rho_bk = -2.0 * C_DDOT(nfuncs, &U0bp[P][off], 1, &phi_i[x][P][off], 1);
                    double grad_ak[3] = {0.0, 0.0, 0.0};
                    double grad_bk[3] = {0.0, 0.0, 0.0};
                    double tau_ak = 0.0, tau_bk = 0.0;
                    if (ansatz >= 1) {
                        for (int i = 0; i < 3; i++) {
                            grad_ak[i] = -2.0 * (C_DDOT(nfuncs, &U0ap[P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1)
                                                 + C_DDOT(nfuncs, &Uiap[i][P][off], 1, &phi_i[x][P][off], 1));
                            grad_bk[i] = -2.0 * (C_DDOT(nfuncs, &U0bp[P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1)
                                                 + C_DDOT(nfuncs, &Uibp[i][P][off], 1, &phi_i[x][P][off], 1));
                            if (ansatz >= 2) {
                                tau_ak += C_DDOT(nfuncs, &Uiap[i][P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1);
                                tau_bk += C_DDOT(nfuncs, &Uibp[i][P][off], 1, &phi_hess[hess_addr[x][i]][P][off], 1);
                            }
                        }
                        tau_ak *= -1.0;
                        tau_bk *= -1.0;
                    }

                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_fock_spin(mgga_tau)] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    // Reproduce with: python -m xckernel.psi4backend --uvfx
                    // Physics source: the spin geometric derivative of the
                    // symbolic tower (basis class, fixed grid); the
                    // intermediates are IR compaction output.
                    double dot_grad_rho_a_grad_rho_a_p1 = 0.0;
                    if (ansatz >= 1) dot_grad_rho_a_grad_rho_a_p1 = rho_ag[0][P] * grad_ak[0] + rho_ag[1][P] * grad_ak[1] + rho_ag[2][P] * grad_ak[2];
                    double dot_grad_rho_a_grad_rho_b_p1 = 0.0;
                    if (ansatz >= 1) dot_grad_rho_a_grad_rho_b_p1 = rho_ag[0][P] * grad_bk[0] + rho_ag[1][P] * grad_bk[1] + rho_ag[2][P] * grad_bk[2];
                    double dot_grad_rho_a_p1_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_grad_rho_a_p1_grad_rho_b = grad_ak[0] * rho_bg[0][P] + grad_ak[1] * rho_bg[1][P] + grad_ak[2] * rho_bg[2][P];
                    double dot_grad_rho_b_grad_rho_b_p1 = 0.0;
                    if (ansatz >= 1) dot_grad_rho_b_grad_rho_b_p1 = rho_bg[0][P] * grad_bk[0] + rho_bg[1][P] * grad_bk[1] + rho_bg[2][P] * grad_bk[2];
                    double hsum_grad_rho_a_0_a = 0.0;
                    if (ansatz >= 1) {
                        hsum_grad_rho_a_0_a += 4 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_aa[P] * w[P];
                        hsum_grad_rho_a_0_a += 2 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_aa_gamma_ab[P] * w[P];
                        hsum_grad_rho_a_0_a += 4 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_aa_gamma_bb[P] * w[P];
                        hsum_grad_rho_a_0_a += 2 * rho_ak * v2_rho_a_gamma_aa[P] * w[P];
                        hsum_grad_rho_a_0_a += 2 * rho_bk * v2_rho_b_gamma_aa[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        hsum_grad_rho_a_0_a += 4 * tau_ak * v2_gamma_aa_tau_a[P] * w[P];
                        hsum_grad_rho_a_0_a += 4 * tau_bk * v2_gamma_aa_tau_b[P] * w[P];
                    }
                    double hsum_grad_rho_a_0_b = 0.0;
                    if (ansatz >= 1) {
                        hsum_grad_rho_a_0_b += 2 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_ab[P] * w[P];
                        hsum_grad_rho_a_0_b += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_gamma_ab[P] * w[P];
                        hsum_grad_rho_a_0_b += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_ab[P] * w[P];
                        hsum_grad_rho_a_0_b += rho_ak * v2_rho_a_gamma_ab[P] * w[P];
                        hsum_grad_rho_a_0_b += rho_bk * v2_rho_b_gamma_ab[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        hsum_grad_rho_a_0_b += 2 * tau_ak * v2_gamma_ab_tau_a[P] * w[P];
                        hsum_grad_rho_a_0_b += 2 * tau_bk * v2_gamma_ab_tau_b[P] * w[P];
                    }
                    double hsum_grad_rho_b_1_a = 0.0;
                    if (ansatz >= 1) {
                        hsum_grad_rho_b_1_a += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_gamma_ab[P] * w[P];
                        hsum_grad_rho_b_1_a += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_ab[P] * w[P];
                        hsum_grad_rho_b_1_a += 2 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_ab_gamma_bb[P] * w[P];
                        hsum_grad_rho_b_1_a += rho_ak * v2_rho_a_gamma_ab[P] * w[P];
                        hsum_grad_rho_b_1_a += rho_bk * v2_rho_b_gamma_ab[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        hsum_grad_rho_b_1_a += 2 * tau_ak * v2_gamma_ab_tau_a[P] * w[P];
                        hsum_grad_rho_b_1_a += 2 * tau_bk * v2_gamma_ab_tau_b[P] * w[P];
                    }
                    double hsum_grad_rho_b_1_b = 0.0;
                    if (ansatz >= 1) {
                        hsum_grad_rho_b_1_b += 4 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_bb[P] * w[P];
                        hsum_grad_rho_b_1_b += 2 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_bb[P] * w[P];
                        hsum_grad_rho_b_1_b += 4 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_gamma_bb[P] * w[P];
                        hsum_grad_rho_b_1_b += 2 * rho_ak * v2_rho_a_gamma_bb[P] * w[P];
                        hsum_grad_rho_b_1_b += 2 * rho_bk * v2_rho_b_gamma_bb[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        hsum_grad_rho_b_1_b += 4 * tau_ak * v2_gamma_bb_tau_a[P] * w[P];
                        hsum_grad_rho_b_1_b += 4 * tau_bk * v2_gamma_bb_tau_b[P] * w[P];
                    }
                    double c;
                    // spin a: field (phi, phi) pattern at quarter weight
                    c = 0.0;
                    c += 0.25 * rho_ak * v2_rho2_aa[P] * w[P];
                    c += 0.25 * rho_bk * v2_rho2_ab[P] * w[P];
                    if (ansatz >= 1) {
                        c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_rho_a_gamma_aa[P] * w[P];
                        c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_rho_a_gamma_ab[P] * w[P];
                        c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_rho_a_gamma_ab[P] * w[P];
                        c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_rho_a_gamma_bb[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += 0.5 * tau_ak * v2_rho_a_tau_a[P] * w[P];
                        c += 0.5 * tau_bk * v2_rho_a_tau_b[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0ap[P], 1);
                    // spin a: field (dphi_x, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_bk[0] * v_gamma_ab[P] * w[P];
                            c += grad_ak[0] * v_gamma_aa[P] * w[P];
                            c += grad_ak[1] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[1] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[2] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[2] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 2 * grad_ak[0] * rho_ag[0][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_a * rho_ag[0][P];
                            c += 0.5 * hsum_grad_rho_b_1_a * rho_bg[0][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0ap[P], 1);
                    }
                    // spin a: field (dphi_y, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_bk[1] * v_gamma_ab[P] * w[P];
                            c += grad_ak[1] * v_gamma_aa[P] * w[P];
                            c += grad_ak[0] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[0] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[2] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[2] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 2 * grad_ak[1] * rho_ag[1][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_a * rho_ag[1][P];
                            c += 0.5 * hsum_grad_rho_b_1_a * rho_bg[1][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0ap[P], 1);
                    }
                    // spin a: field (dphi_z, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_bk[2] * v_gamma_ab[P] * w[P];
                            c += grad_ak[2] * v_gamma_aa[P] * w[P];
                            c += grad_ak[0] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[0] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[1] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += grad_ak[1] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 2 * grad_ak[2] * rho_ag[2][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_a * rho_ag[2][P];
                            c += 0.5 * hsum_grad_rho_b_1_a * rho_bg[2][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0ap[P], 1);
                    }
                    // spin a: field (dphi_x, dphi_x) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_a[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_a[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_a[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_a[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, Tiap[0][P], 1);
                    }
                    // spin a: field (dphi_y, dphi_y) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_a[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_a[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_a[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_a[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, Tiap[1][P], 1);
                    }
                    // spin a: field (dphi_z, dphi_z) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_a[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_a[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_a[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_a[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, Tiap[2][P], 1);
                    }
                    // spin a: atom-restricted seed patterns at half weight;
                    // each masked factor carries the -d/dr sign
                    // spin a: seed (dchi_gA, chi)
                    c = 0.0;
                    c += -0.5 * v_rho_a[P] * w[P];
                    C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &T0ap[P][off], 1);
                    // spin a: seed (dchi_gA, dchi[0])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[0][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[0][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tiap[0][P][off], 1);
                    }
                    // spin a: seed (dchi_gA, dchi[1])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[1][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[1][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tiap[1][P][off], 1);
                    }
                    // spin a: seed (dchi_gA, dchi[2])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[2][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[2][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tiap[2][P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[0][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[0][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &T0ap[P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[0], dchi[0])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_a[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &Tiap[0][P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[1][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[1][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &T0ap[P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[1], dchi[1])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_a[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &Tiap[1][P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_bg[2][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_ag[2][P] * v_gamma_aa[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &T0ap[P][off], 1);
                    }
                    // spin a: seed (ddchi_gA[2], dchi[2])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_a[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &Tiap[2][P][off], 1);
                    }
                    // spin b: field (phi, phi) pattern at quarter weight
                    c = 0.0;
                    c += 0.25 * rho_ak * v2_rho2_ab[P] * w[P];
                    c += 0.25 * rho_bk * v2_rho2_bb[P] * w[P];
                    if (ansatz >= 1) {
                        c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_rho_b_gamma_aa[P] * w[P];
                        c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_rho_b_gamma_ab[P] * w[P];
                        c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_rho_b_gamma_ab[P] * w[P];
                        c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_rho_b_gamma_bb[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += 0.5 * tau_ak * v2_rho_b_tau_a[P] * w[P];
                        c += 0.5 * tau_bk * v2_rho_b_tau_b[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0bp[P], 1);
                    // spin b: field (dphi_x, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_ak[0] * v_gamma_ab[P] * w[P];
                            c += grad_bk[0] * v_gamma_bb[P] * w[P];
                            c += grad_bk[1] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[2] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[1] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[2] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 2 * grad_bk[0] * rho_ag[0][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_b * rho_ag[0][P];
                            c += 0.5 * hsum_grad_rho_b_1_b * rho_bg[0][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0bp[P], 1);
                    }
                    // spin b: field (dphi_y, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_ak[1] * v_gamma_ab[P] * w[P];
                            c += grad_bk[1] * v_gamma_bb[P] * w[P];
                            c += grad_bk[0] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[0] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[2] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[2] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 2 * grad_bk[1] * rho_ag[1][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_b * rho_ag[1][P];
                            c += 0.5 * hsum_grad_rho_b_1_b * rho_bg[1][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0bp[P], 1);
                    }
                    // spin b: field (dphi_z, phi) + transpose at half weight
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += 0.5 * grad_ak[2] * v_gamma_ab[P] * w[P];
                            c += grad_bk[2] * v_gamma_bb[P] * w[P];
                            c += grad_bk[0] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[1] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[0] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += grad_bk[1] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 2 * grad_bk[2] * rho_ag[2][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                            c += 0.5 * hsum_grad_rho_a_0_b * rho_ag[2][P];
                            c += 0.5 * hsum_grad_rho_b_1_b * rho_bg[2][P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0bp[P], 1);
                    }
                    // spin b: field (dphi_x, dphi_x) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_b[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_b[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_b_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, Tibp[0][P], 1);
                    }
                    // spin b: field (dphi_y, dphi_y) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_b[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_b[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_b_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, Tibp[1][P], 1);
                    }
                    // spin b: field (dphi_z, dphi_z) at quarter weight
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += 0.25 * rho_ak * v2_rho_a_tau_b[P] * w[P];
                            c += 0.25 * rho_bk * v2_rho_b_tau_b[P] * w[P];
                            c += 0.5 * tau_ak * v2_tau_a_tau_b[P] * w[P];
                            c += 0.5 * tau_bk * v2_tau_b_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.25 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, Tibp[2][P], 1);
                    }
                    // spin b: atom-restricted seed patterns at half weight;
                    // each masked factor carries the -d/dr sign
                    // spin b: seed (dchi_gA, chi)
                    c = 0.0;
                    c += -0.5 * v_rho_b[P] * w[P];
                    C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &T0bp[P][off], 1);
                    // spin b: seed (dchi_gA, dchi[0])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[0][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[0][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tibp[0][P][off], 1);
                    }
                    // spin b: seed (dchi_gA, dchi[1])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[1][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[1][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tibp[1][P][off], 1);
                    }
                    // spin b: seed (dchi_gA, dchi[2])
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[2][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[2][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_i[x][P][off], 1, &Tibp[2][P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[0][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[0][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &T0bp[P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[0], dchi[0])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_b[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][0]][P][off], 1, &Tibp[0][P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[1][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[1][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &T0bp[P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[1], dchi[1])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_b[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][1]][P][off], 1, &Tibp[1][P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        if (ansatz >= 1) {
                            c += -0.5 * rho_ag[2][P] * v_gamma_ab[P] * w[P];
                            c += -1 * rho_bg[2][P] * v_gamma_bb[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &T0bp[P][off], 1);
                    }
                    // spin b: seed (ddchi_gA[2], dchi[2])
                    if (ansatz >= 2) {
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += -0.5 * v_tau_b[P] * w[P];
                        }
                        C_DAXPY(nfuncs, c, &phi_hess[hess_addr[x][2]][P][off], 1, &Tibp[2][P][off], 1);
                    }
                    // ==> END GENERATED CODE <==
                }

                // => Contract the left factors against their right-side collocations,
                //    then accumulate, completing each pattern with its adjoint <= //
                for (int s = 0; s < 2; s++) {
                    double** T0p = (s == 0 ? T0ap : T0bp);
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0p[0], max_functions, phi[0], coll_funcs, 0.0,
                            Vx_localp[0], max_functions);
                    if (ansatz >= 1) {
                        for (int i = 0; i < 3; i++) {
                            double** Ts = (s == 0 ? Tiap[i] : Tibp[i]);
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Ts[0], max_functions, phi_i[i][0],
                                    coll_funcs, 1.0, Vx_localp[0], max_functions);
                        }
                    }

                    double **Vxp = Vx[6*atom + 2*x + s]->pointer();
                    for (int ml = 0; ml < nlocal; ml++) {
                        int mg = function_map[ml];
                        for (int nl = 0; nl < nlocal; nl++) {
                            int ng = function_map[nl];
                            double result = Vx_localp[ml][nl] + Vx_localp[nl][ml];
#pragma omp atomic update
                             Vxp[mg][ng] += result;
#pragma omp atomic update
                             Vxp[ng][mg] += result;
                        }
                    }
                }
            }
        }

        // => Quadrature response of the spin Fock derivatives
        //    (DFT_GRID_RESPONSE): the weight class dw_X f^s_mn and the
        //    grid-motion class w d_d f^s_mn, per channel; makes this
        //    routine the TOTAL dV^s/dX at fixed density. <= //
        if (grid_response_) {
            int Ag = block->parent_atom();  // throws for non-atomic blocking
            int natom3 = 3 * primary_->molecule()->natom();
            auto dw_mat = std::make_shared<Matrix>("dw", natom3, max_points);
            grid_->compute_weight_gradient(block, dw_mat);
            auto dwp = dw_mat->pointer();

            // plumbing: per-point per-channel spatial field derivatives
            // (TRUE d rho / dd rho / d tau per channel; the generated
            // regions fold the Psi4 conventions)
            std::vector<double> drho(6 * npoints), dtau(6 * npoints, 0.0), ddrho(12 * npoints, 0.0);
            static const int kx6[6] = {0, 0, 0, 1, 1, 2};
            static const int ky6[6] = {0, 1, 2, 1, 2, 2};
            int hess_addr_r[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            double** U0s[2] = {U0ap, U0bp};
            double*** Uis[2] = {Uiap, Uibp};
            double** rho_sg[2] = {rho_ag, rho_bg};
            for (int P = 0; P < npoints; P++) {
                if (ansatz >= 1) {
                    for (int sp = 0; sp < 2; sp++) {
                        for (int k = 0; k < 6; k++)
                            ddrho[12 * P + 6 * sp + k] =
                                2.0 * (C_DDOT(nlocal, Uis[sp][kx6[k]][P], 1, phi_i[ky6[k]][P], 1)
                                       + C_DDOT(nlocal, U0s[sp][P], 1, phi_hess[k][P], 1));
                        for (int d = 0; d < 3; d++) {
                            drho[6 * P + 3 * sp + d] = rho_sg[sp][d][P];
                            if (ansatz >= 2) {
                                double t = 0.0;
                                for (int i = 0; i < 3; i++)
                                    t += C_DDOT(nlocal, Uis[sp][i][P], 1, phi_hess[hess_addr_r[d][i]][P], 1);
                                dtau[6 * P + 3 * sp + d] = t;
                            }
                        }
                    }
                } else {
                    for (int sp = 0; sp < 2; sp++)
                        for (int d = 0; d < 3; d++)
                            drho[6 * P + 3 * sp + d] = 2.0 * C_DDOT(nlocal, U0s[sp][P], 1, phi_i[d][P], 1);
                }
            }

            auto scatter = [&](int X) {
                double** Vxp = Vx[X]->pointer();
                for (int ml = 0; ml < nlocal; ml++) {
                    int mg = function_map[ml];
                    for (int nl = 0; nl < nlocal; nl++) {
                        int ng = function_map[nl];
                        double result = Vx_localp[ml][nl] + Vx_localp[nl][ml];
#pragma omp atomic update
                        Vxp[mg][ng] += result;
                    }
                }
            };

            // ==> weight class <== //
            for (int X = 0; X < natom3; X++) {
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: fock_spin(mgga_tau, a) weight class] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0ap[P], T0ap[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tiap[0][P], Tiap[0][P] + nlocal, 0.0);
                        std::fill(Tiap[1][P], Tiap[1][P] + nlocal, 0.0);
                        std::fill(Tiap[2][P], Tiap[2][P] + nlocal, 0.0);
                    }
                    if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * dwp[X][P] * v_rho_a[P];
                    C_DAXPY(nlocal, c, phi[P], 1, T0ap[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_bg[0][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_ag[0][P] * v_gamma_aa[P];
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0ap[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_bg[1][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_ag[1][P] * v_gamma_aa[P];
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0ap[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_bg[2][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_ag[2][P] * v_gamma_aa[P];
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0ap[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_a[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tiap[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_a[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tiap[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_a[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tiap[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0ap[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tiap[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(6 * (X / 3) + 2 * (X % 3) + 0);
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: fock_spin(mgga_tau, b) weight class] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0bp[P], T0bp[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tibp[0][P], Tibp[0][P] + nlocal, 0.0);
                        std::fill(Tibp[1][P], Tibp[1][P] + nlocal, 0.0);
                        std::fill(Tibp[2][P], Tibp[2][P] + nlocal, 0.0);
                    }
                    if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * dwp[X][P] * v_rho_b[P];
                    C_DAXPY(nlocal, c, phi[P], 1, T0bp[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_ag[0][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_bg[0][P] * v_gamma_bb[P];
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0bp[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_ag[1][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_bg[1][P] * v_gamma_bb[P];
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0bp[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += dwp[X][P] * rho_ag[2][P] * v_gamma_ab[P];
                        c += 2 * dwp[X][P] * rho_bg[2][P] * v_gamma_bb[P];
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0bp[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_b[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tibp[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_b[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tibp[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * dwp[X][P] * v_tau_b[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tibp[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0bp[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tibp[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(6 * (X / 3) + 2 * (X % 3) + 1);
            }

            // ==> grid-motion class (parent atom only) <== //
            for (int d = 0; d < 3; d++) {
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_gradient_spin(mgga_tau, a)] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0ap[P], T0ap[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tiap[0][P], Tiap[0][P] + nlocal, 0.0);
                        std::fill(Tiap[1][P], Tiap[1][P] + nlocal, 0.0);
                        std::fill(Tiap[2][P], Tiap[2][P] + nlocal, 0.0);
                    }
                    if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                    double dot_dgrad_rho_a_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_a = ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[0][P] + ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[1][P] + ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[2][P];
                    double dot_dgrad_rho_a_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_b = ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_bg[0][P] + ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_bg[1][P] + ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_bg[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_a = ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[0][P] + ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[1][P] + ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_b = ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_bg[0][P] + ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_bg[1][P] + ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_bg[2][P];
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * drho[6 * P + 0 + d] * v2_rho2_aa[P] * w[P];
                    c += 0.5 * drho[6 * P + 3 + d] * v2_rho2_ab[P] * w[P];
                    if (ansatz >= 1) {
                        c += dot_dgrad_rho_a_g_grad_rho_a * v2_rho_a_gamma_aa[P] * w[P];
                        c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_rho_a_gamma_ab[P] * w[P];
                        c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_rho_a_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_b * v2_rho_a_gamma_bb[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += dtau[6 * P + 0 + d] * v2_rho_a_tau_a[P] * w[P];
                        c += dtau[6 * P + 3 + d] * v2_rho_a_tau_b[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0ap[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 6 + hess_addr_r[d][0]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * v_gamma_aa[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_bg[0][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_bg[0][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_ag[0][P] * v2_rho_a_gamma_aa[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_ag[0][P] * v2_rho_b_gamma_aa[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[0][P] * v2_gamma_aa_gamma_aa[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_bg[0][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_a * rho_ag[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_bg[0][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_ag[0][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_bg[0][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_bg[0][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_ag[0][P] * v2_gamma_aa_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_ag[0][P] * v2_gamma_aa_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0ap[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 6 + hess_addr_r[d][1]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * v_gamma_aa[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_bg[1][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_bg[1][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_ag[1][P] * v2_rho_a_gamma_aa[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_ag[1][P] * v2_rho_b_gamma_aa[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[1][P] * v2_gamma_aa_gamma_aa[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_bg[1][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_a * rho_ag[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_bg[1][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_ag[1][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_bg[1][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_bg[1][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_ag[1][P] * v2_gamma_aa_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_ag[1][P] * v2_gamma_aa_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0ap[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 6 + hess_addr_r[d][2]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * v_gamma_aa[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_bg[2][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_bg[2][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_ag[2][P] * v2_rho_a_gamma_aa[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_ag[2][P] * v2_rho_b_gamma_aa[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[2][P] * v2_gamma_aa_gamma_aa[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_bg[2][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_a * rho_ag[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_bg[2][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 2 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_ag[2][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_bg[2][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_bg[2][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_ag[2][P] * v2_gamma_aa_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_ag[2][P] * v2_gamma_aa_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0ap[P], 1);
                    }
                    // (dchi_g, chi)
                    c = 0.0;
                    c += v_rho_a[P] * w[P];
                    C_DAXPY(nlocal, c, phi_i[d][P], 1, T0ap[P], 1);
                    // (ddchi_g[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_bg[0][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[0][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][0]][P], 1, T0ap[P], 1);
                    }
                    // (ddchi_g[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_bg[1][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[1][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][1]][P], 1, T0ap[P], 1);
                    }
                    // (ddchi_g[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_bg[2][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[2][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][2]][P], 1, T0ap[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_a[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_a[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_a[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_a[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tiap[0][P], 1);
                        }
                        // (dchi_g, dchi[0])
                        c = 0.0;
                        c += rho_bg[0][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[0][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tiap[0][P], 1);
                        // (ddchi_g[0], dchi[0])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][0]][P], 1, Tiap[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_a[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_a[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_a[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_a[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tiap[1][P], 1);
                        }
                        // (dchi_g, dchi[1])
                        c = 0.0;
                        c += rho_bg[1][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[1][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tiap[1][P], 1);
                        // (ddchi_g[1], dchi[1])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][1]][P], 1, Tiap[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_a[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_a[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_a[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_a[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tiap[2][P], 1);
                        }
                        // (dchi_g, dchi[2])
                        c = 0.0;
                        c += rho_bg[2][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ag[2][P] * v_gamma_aa[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tiap[2][P], 1);
                        // (ddchi_g[2], dchi[2])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_a[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][2]][P], 1, Tiap[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0ap[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tiap[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(6 * Ag + 2 * d + 0);
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_gradient_spin(mgga_tau, b)] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                for (int P = 0; P < npoints; P++) {
                    std::fill(T0bp[P], T0bp[P] + nlocal, 0.0);
                    if (ansatz >= 1) {
                        std::fill(Tibp[0][P], Tibp[0][P] + nlocal, 0.0);
                        std::fill(Tibp[1][P], Tibp[1][P] + nlocal, 0.0);
                        std::fill(Tibp[2][P], Tibp[2][P] + nlocal, 0.0);
                    }
                    if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                    double dot_dgrad_rho_a_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_a = ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_ag[0][P] + ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_ag[1][P] + ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_ag[2][P];
                    double dot_dgrad_rho_a_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_b = ddrho[12 * P + 0 + hess_addr_r[d][0]] * rho_bg[0][P] + ddrho[12 * P + 0 + hess_addr_r[d][1]] * rho_bg[1][P] + ddrho[12 * P + 0 + hess_addr_r[d][2]] * rho_bg[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_a = ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[0][P] + ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[1][P] + ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_b = ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_bg[0][P] + ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_bg[1][P] + ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_bg[2][P];
                    double c;
                    // (chi, chi) at half weight
                    c = 0.0;
                    c += 0.5 * drho[6 * P + 0 + d] * v2_rho2_ab[P] * w[P];
                    c += 0.5 * drho[6 * P + 3 + d] * v2_rho2_bb[P] * w[P];
                    if (ansatz >= 1) {
                        c += dot_dgrad_rho_a_g_grad_rho_a * v2_rho_b_gamma_aa[P] * w[P];
                        c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_rho_b_gamma_ab[P] * w[P];
                        c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_rho_b_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_b * v2_rho_b_gamma_bb[P] * w[P];
                    }
                    if (ansatz >= 2) {
                        c += dtau[6 * P + 0 + d] * v2_rho_b_tau_a[P] * w[P];
                        c += dtau[6 * P + 3 + d] * v2_rho_b_tau_b[P] * w[P];
                    }
                    C_DAXPY(nlocal, c, phi[P], 1, T0bp[P], 1);
                    // (dchi[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 0 + hess_addr_r[d][0]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * v_gamma_bb[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_ag[0][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_ag[0][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_bg[0][P] * v2_rho_a_gamma_bb[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_bg[0][P] * v2_rho_b_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[0][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_bg[0][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_b * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_ag[0][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_ag[0][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[0][P] * v2_gamma_bb_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_ag[0][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_ag[0][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_bg[0][P] * v2_gamma_bb_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_bg[0][P] * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[0][P], 1, T0bp[P], 1);
                    }
                    // (dchi[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 0 + hess_addr_r[d][1]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * v_gamma_bb[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_ag[1][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_ag[1][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_bg[1][P] * v2_rho_a_gamma_bb[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_bg[1][P] * v2_rho_b_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[1][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[1][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_bg[1][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_b * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_ag[1][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_ag[1][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[1][P] * v2_gamma_bb_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_ag[1][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_ag[1][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_bg[1][P] * v2_gamma_bb_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_bg[1][P] * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[1][P], 1, T0bp[P], 1);
                    }
                    // (dchi[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += ddrho[12 * P + 0 + hess_addr_r[d][2]] * v_gamma_ab[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * v_gamma_bb[P] * w[P];
                        c += drho[6 * P + 0 + d] * rho_ag[2][P] * v2_rho_a_gamma_ab[P] * w[P];
                        c += drho[6 * P + 3 + d] * rho_ag[2][P] * v2_rho_b_gamma_ab[P] * w[P];
                        c += 2 * drho[6 * P + 0 + d] * rho_bg[2][P] * v2_rho_a_gamma_bb[P] * w[P];
                        c += 2 * drho[6 * P + 3 + d] * rho_bg[2][P] * v2_rho_b_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[0][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][0]] * rho_ag[2][P] * rho_bg[0][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[1][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * ddrho[12 * P + 6 + hess_addr_r[d][1]] * rho_ag[2][P] * rho_bg[1][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * ddrho[12 * P + 6 + hess_addr_r[d][2]] * rho_ag[2][P] * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_a * rho_ag[2][P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_a_g_grad_rho_a * rho_bg[2][P] * v2_gamma_aa_gamma_bb[P] * w[P];
                        c += 2 * dot_dgrad_rho_a_g_grad_rho_b * rho_bg[2][P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += dot_dgrad_rho_a_g_grad_rho_b * rho_ag[2][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += dot_dgrad_rho_b_g_grad_rho_a * rho_ag[2][P] * v2_gamma_ab_gamma_ab[P] * w[P];
                        c += 4 * dot_dgrad_rho_b_g_grad_rho_b * rho_bg[2][P] * v2_gamma_bb_gamma_bb[P] * w[P];
                        if (ansatz >= 2) {
                            c += 2 * dtau[6 * P + 0 + d] * rho_ag[2][P] * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dtau[6 * P + 3 + d] * rho_ag[2][P] * v2_gamma_ab_tau_b[P] * w[P];
                            c += 4 * dtau[6 * P + 0 + d] * rho_bg[2][P] * v2_gamma_bb_tau_a[P] * w[P];
                            c += 4 * dtau[6 * P + 3 + d] * rho_bg[2][P] * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[2][P], 1, T0bp[P], 1);
                    }
                    // (dchi_g, chi)
                    c = 0.0;
                    c += v_rho_b[P] * w[P];
                    C_DAXPY(nlocal, c, phi_i[d][P], 1, T0bp[P], 1);
                    // (ddchi_g[0], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_ag[0][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[0][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][0]][P], 1, T0bp[P], 1);
                    }
                    // (ddchi_g[1], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_ag[1][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[1][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][1]][P], 1, T0bp[P], 1);
                    }
                    // (ddchi_g[2], chi)
                    if (ansatz >= 1) {
                        c = 0.0;
                        c += rho_ag[2][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[2][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][2]][P], 1, T0bp[P], 1);
                    }
                    if (ansatz >= 1) {
                        // (dchi[0], dchi[0]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_b[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_b[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_b_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_b[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[0][P], 1, Tibp[0][P], 1);
                        }
                        // (dchi_g, dchi[0])
                        c = 0.0;
                        c += rho_ag[0][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[0][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tibp[0][P], 1);
                        // (ddchi_g[0], dchi[0])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][0]][P], 1, Tibp[0][P], 1);
                        }
                        // (dchi[1], dchi[1]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_b[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_b[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_b_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_b[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[1][P], 1, Tibp[1][P], 1);
                        }
                        // (dchi_g, dchi[1])
                        c = 0.0;
                        c += rho_ag[1][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[1][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tibp[1][P], 1);
                        // (ddchi_g[1], dchi[1])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][1]][P], 1, Tibp[1][P], 1);
                        }
                        // (dchi[2], dchi[2]) at half weight
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += 0.5 * drho[6 * P + 0 + d] * v2_rho_a_tau_b[P] * w[P];
                            c += 0.5 * drho[6 * P + 3 + d] * v2_rho_b_tau_b[P] * w[P];
                            c += dtau[6 * P + 0 + d] * v2_tau_a_tau_b[P] * w[P];
                            c += dtau[6 * P + 3 + d] * v2_tau_b_tau_b[P] * w[P];
                            c += dot_dgrad_rho_a_g_grad_rho_a * v2_gamma_aa_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_a_g_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 0.5 * dot_dgrad_rho_b_g_grad_rho_a * v2_gamma_ab_tau_b[P] * w[P];
                            c += dot_dgrad_rho_b_g_grad_rho_b * v2_gamma_bb_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_i[2][P], 1, Tibp[2][P], 1);
                        }
                        // (dchi_g, dchi[2])
                        c = 0.0;
                        c += rho_ag[2][P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_bg[2][P] * v_gamma_bb[P] * w[P];
                        C_DAXPY(nlocal, c, phi_i[d][P], 1, Tibp[2][P], 1);
                        // (ddchi_g[2], dchi[2])
                        if (ansatz >= 2) {
                            c = 0.0;
                            c += v_tau_b[P] * w[P];
                            C_DAXPY(nlocal, c, phi_hess[hess_addr_r[d][2]][P], 1, Tibp[2][P], 1);
                        }
                    }
                }
                C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, T0bp[0], max_functions, phi[0], coll_funcs, 0.0,
                        Vx_localp[0], max_functions);
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tibp[i][0], max_functions, phi_i[i][0], coll_funcs, 1.0,
                                Vx_localp[0], max_functions);
                    }
                }
                // ==> END GENERATED CODE <==
                scatter(6 * Ag + 2 * d + 1);
            }
        }
    }

    // Reset the workers
    for (size_t i = 0; i < num_threads_; i++) {
        functional_workers_[i]->set_deriv(old_func_deriv);
        functional_workers_[i]->allocate();
        point_workers_[i]->set_deriv(old_point_deriv);
    }
    timer_off("UV: Form Fx");
    return Vx;
}

void UV::compute_Vx(std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) {
    timer_on("UV: Form Vx");

    // => Validate object / inputs <=
    if (D_AO_.size() != 2) {
        throw PSIEXCEPTION("Vx: UKS should have two D matrices.");
    }
    if ((Dx.size() != ret.size()) || (Dx.size() == 0)) {
        throw PSIEXCEPTION("Vx: UKS input and output sizes should be the same.");
    }
    if ((Dx.size() % 2) != 0) {
        throw PSIEXCEPTION("Vx: UKS input should occur in alpha and beta pairs.");
    }

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("V: UKS cannot compute VV10 Vx contribution.");
    }

    // => Initialize variables, esp. pointers and matrices <=
    // Thread info
    int rank = 0;

    // What local XC ansatz are we in?
    auto ansatz = functional_->ansatz();

    auto old_point_deriv = point_workers_[0]->deriv();
    auto old_func_deriv = functional_->deriv();

    // How many functions are there (for lda in Vtemp, T)
    auto max_functions = grid_->max_functions();
    auto max_points = grid_->max_points();

    // Set pointers to SCF density
    for (const auto& worker: point_workers_) {
        worker->set_pointers(D_AO_[0], D_AO_[1]);
    }

    // Create vector of AO-basis densities
    std::vector<SharedMatrix> Dx_vec;
    for (const auto& D: Dx) {
        if (D->nirrep() != 1) {
            auto Dx_mat = std::make_shared<Matrix>("D AO temp", nbf_, nbf_);
            Dx_mat->remove_symmetry(D, USO2AO_);
            Dx_vec.push_back(Dx_mat);
        } else {
            Dx_vec.push_back(D);
        }
    }

    // Per [R]ank quantities
    std::vector<SharedMatrix> R_Vax_local, R_Dax_local;
    std::vector<SharedMatrix> R_Vbx_local, R_Dbx_local;
    std::vector<SharedMatrix> R_Dsum_a_local, R_Dsum_b_local;
    std::vector<std::shared_ptr<Vector>> R_rho_ak, R_rho_ak_x, R_rho_ak_y, R_rho_ak_z, R_gamma_ak;
    std::vector<std::shared_ptr<Vector>> R_rho_bk, R_rho_bk_x, R_rho_bk_y, R_rho_bk_z, R_gamma_bk;
    std::vector<std::shared_ptr<Vector>> R_gamma_abk;
    std::vector<std::shared_ptr<Vector>> R_tau_ak, R_tau_bk;
    for (size_t i = 0; i < num_threads_; i++) {
        R_Vax_local.push_back(std::make_shared<Matrix>("Vax Temp", max_functions, max_functions));
        R_Vbx_local.push_back(std::make_shared<Matrix>("Vbx Temp", max_functions, max_functions));
        R_Dax_local.push_back(std::make_shared<Matrix>("Dak Temp", max_functions, max_functions));
        R_Dbx_local.push_back(std::make_shared<Matrix>("Dbk Temp", max_functions, max_functions));

        R_rho_ak.push_back(std::make_shared<Vector>("Rho aK Temp", max_points));
        R_rho_bk.push_back(std::make_shared<Vector>("Rho bK Temp", max_points));

        if (ansatz >= 1) {
            R_rho_ak_x.push_back(std::make_shared<Vector>("RHO K X Temp", max_points));
            R_rho_ak_y.push_back(std::make_shared<Vector>("RHO K Y Temp", max_points));
            R_rho_ak_z.push_back(std::make_shared<Vector>("Rho K Z Temp", max_points));
            R_gamma_ak.push_back(std::make_shared<Vector>("Gamma K Temp", max_points));

            R_rho_bk_x.push_back(std::make_shared<Vector>("RHO K X Temp", max_points));
            R_rho_bk_y.push_back(std::make_shared<Vector>("RHO K Y Temp", max_points));
            R_rho_bk_z.push_back(std::make_shared<Vector>("Rho K Z Temp", max_points));
            R_gamma_bk.push_back(std::make_shared<Vector>("Gamma K Temp", max_points));

            R_gamma_abk.push_back(std::make_shared<Vector>("Gamma K Temp", max_points));
        }

        if (ansatz >= 2) {
            R_Dsum_a_local.push_back(std::make_shared<Matrix>("Dak Sym Temp", max_functions, max_functions));
            R_Dsum_b_local.push_back(std::make_shared<Matrix>("Dbk Sym Temp", max_functions, max_functions));
            R_tau_ak.push_back(std::make_shared<Vector>("Tau aK Temp", max_points));
            R_tau_bk.push_back(std::make_shared<Vector>("Tau bK Temp", max_points));
        }

        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

    // Output quantities
    std::vector<SharedMatrix> Vax_AO;
    std::vector<SharedMatrix> Vbx_AO;
    for (size_t i = 0; i < Dx.size(); i++) {
        Vbx_AO.push_back(std::make_shared<Matrix>("Vax AO Temp", nbf_, nbf_));
        Vax_AO.push_back(std::make_shared<Matrix>("Vbx AO Temp", nbf_, nbf_));
    }

    // => Compute Vx <=
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Define block/thread-specific variables <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // => Setup <= //
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto Vax_localp = R_Vax_local[rank]->pointer();
        auto Vbx_localp = R_Vbx_local[rank]->pointer();
        auto Dax_localp = R_Dax_local[rank]->pointer();
        auto Dbx_localp = R_Dbx_local[rank]->pointer();

        // => Compute blocks <= //
        auto Tap = pworker->scratch()[0]->pointer();
        auto Tbp = pworker->scratch()[1]->pointer();

        auto block = grid_->blocks()[Q];
        auto npoints = block->npoints();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        auto nlocal = function_map.size();

        // ==> Compute rho, gamma, etc. for block <==
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <==
        parallel_timer_on("Functional", rank);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);
        parallel_timer_off("Functional", rank);

        // ==> Define pointers to intermediates <==
        // LSDA
        auto phi = pworker->basis_value("PHI")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto rho_b = pworker->point_value("RHO_B")->pointer();
        auto v2_rho2_aa = vals["V_RHO_A_RHO_A"]->pointer();
        auto v2_rho2_ab = vals["V_RHO_A_RHO_B"]->pointer();
        auto v2_rho2_bb = vals["V_RHO_B_RHO_B"]->pointer();
        auto coll_funcs = pworker->basis_value("PHI")->ncol();

        auto rho_ak = R_rho_ak[rank]->pointer();
        auto rho_bk = R_rho_bk[rank]->pointer();

        // GGA
        double** phi_x;
        double** phi_y;
        double** phi_z;

        double *rho_ak_x, *rho_bk_x;
        double *rho_ak_y, *rho_bk_y;
        double *rho_ak_z, *rho_bk_z;
        double *gamma_aak, *gamma_bbk;
        double *rho_ax, *rho_bx;
        double *rho_ay, *rho_by;
        double *rho_az, *rho_bz;
        double* gamma_abk;
        if (ansatz >= 1) {
            // Phi
            phi_x = pworker->basis_value("PHI_X")->pointer();
            phi_y = pworker->basis_value("PHI_Y")->pointer();
            phi_z = pworker->basis_value("PHI_Z")->pointer();

            // Alpha
            rho_ak_x = R_rho_ak_x[rank]->pointer();
            rho_ak_y = R_rho_ak_y[rank]->pointer();
            rho_ak_z = R_rho_ak_z[rank]->pointer();
            gamma_aak = R_gamma_ak[rank]->pointer();
            rho_ax = pworker->point_value("RHO_AX")->pointer();
            rho_ay = pworker->point_value("RHO_AY")->pointer();
            rho_az = pworker->point_value("RHO_AZ")->pointer();

            // Beta
            rho_bk_x = R_rho_bk_x[rank]->pointer();
            rho_bk_y = R_rho_bk_y[rank]->pointer();
            rho_bk_z = R_rho_bk_z[rank]->pointer();
            gamma_bbk = R_gamma_bk[rank]->pointer();
            rho_bx = pworker->point_value("RHO_BX")->pointer();
            rho_by = pworker->point_value("RHO_BY")->pointer();
            rho_bz = pworker->point_value("RHO_BZ")->pointer();

            gamma_abk = R_gamma_abk[rank]->pointer();
        }

        // GGA functional-derivative arrays (consumed by the generated
        // contraction region below)
        double* v_gamma_aa = nullptr;
        double* v_gamma_ab = nullptr;
        double* v_gamma_bb = nullptr;
        double* v2_rho_a_gamma_aa = nullptr;
        double* v2_rho_a_gamma_ab = nullptr;
        double* v2_rho_a_gamma_bb = nullptr;
        double* v2_rho_b_gamma_aa = nullptr;
        double* v2_rho_b_gamma_ab = nullptr;
        double* v2_rho_b_gamma_bb = nullptr;
        double* v2_gamma_aa_gamma_aa = nullptr;
        double* v2_gamma_aa_gamma_ab = nullptr;
        double* v2_gamma_aa_gamma_bb = nullptr;
        double* v2_gamma_ab_gamma_ab = nullptr;
        double* v2_gamma_ab_gamma_bb = nullptr;
        double* v2_gamma_bb_gamma_bb = nullptr;
        if (ansatz >= 1) {
            v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            v_gamma_bb = vals["V_GAMMA_BB"]->pointer();
            v2_rho_a_gamma_aa = vals["V_RHO_A_GAMMA_AA"]->pointer();
            v2_rho_a_gamma_ab = vals["V_RHO_A_GAMMA_AB"]->pointer();
            v2_rho_a_gamma_bb = vals["V_RHO_A_GAMMA_BB"]->pointer();
            v2_rho_b_gamma_aa = vals["V_RHO_B_GAMMA_AA"]->pointer();
            v2_rho_b_gamma_ab = vals["V_RHO_B_GAMMA_AB"]->pointer();
            v2_rho_b_gamma_bb = vals["V_RHO_B_GAMMA_BB"]->pointer();
            v2_gamma_aa_gamma_aa = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
            v2_gamma_aa_gamma_ab = vals["V_GAMMA_AA_GAMMA_AB"]->pointer();
            v2_gamma_aa_gamma_bb = vals["V_GAMMA_AA_GAMMA_BB"]->pointer();
            v2_gamma_ab_gamma_ab = vals["V_GAMMA_AB_GAMMA_AB"]->pointer();
            v2_gamma_ab_gamma_bb = vals["V_GAMMA_AB_GAMMA_BB"]->pointer();
            v2_gamma_bb_gamma_bb = vals["V_GAMMA_BB_GAMMA_BB"]->pointer();
        }

        // Meta
        double** Dsum_a_localp = nullptr;
        double** Dsum_b_localp = nullptr;
        double* tau_ak = nullptr;
        double* tau_bk = nullptr;
        double* v2_rho_a_tau_a = nullptr;
        double* v2_rho_a_tau_b = nullptr;
        double* v2_rho_b_tau_a = nullptr;
        double* v2_rho_b_tau_b = nullptr;
        double* v2_gamma_aa_tau_a = nullptr;
        double* v2_gamma_aa_tau_b = nullptr;
        double* v2_gamma_ab_tau_a = nullptr;
        double* v2_gamma_ab_tau_b = nullptr;
        double* v2_gamma_bb_tau_a = nullptr;
        double* v2_gamma_bb_tau_b = nullptr;
        double* v2_tau_a_tau_a = nullptr;
        double* v2_tau_a_tau_b = nullptr;
        double* v2_tau_b_tau_b = nullptr;
        if (ansatz >= 2) {
            Dsum_a_localp = R_Dsum_a_local[rank]->pointer();
            Dsum_b_localp = R_Dsum_b_local[rank]->pointer();
            tau_ak = R_tau_ak[rank]->pointer();
            tau_bk = R_tau_bk[rank]->pointer();
            v2_rho_a_tau_a = vals["V_RHO_A_TAU_A"]->pointer();
            v2_rho_a_tau_b = vals["V_RHO_A_TAU_B"]->pointer();
            v2_rho_b_tau_a = vals["V_RHO_B_TAU_A"]->pointer();
            v2_rho_b_tau_b = vals["V_RHO_B_TAU_B"]->pointer();
            v2_gamma_aa_tau_a = vals["V_GAMMA_AA_TAU_A"]->pointer();
            v2_gamma_aa_tau_b = vals["V_GAMMA_AA_TAU_B"]->pointer();
            v2_gamma_ab_tau_a = vals["V_GAMMA_AB_TAU_A"]->pointer();
            v2_gamma_ab_tau_b = vals["V_GAMMA_AB_TAU_B"]->pointer();
            v2_gamma_bb_tau_a = vals["V_GAMMA_BB_TAU_A"]->pointer();
            v2_gamma_bb_tau_b = vals["V_GAMMA_BB_TAU_B"]->pointer();
            v2_tau_a_tau_a = vals["V_TAU_A_TAU_A"]->pointer();
            v2_tau_a_tau_b = vals["V_TAU_A_TAU_B"]->pointer();
            v2_tau_b_tau_b = vals["V_TAU_B_TAU_B"]->pointer();
        }

        // ==> Compute Vx contribution for each x <==
        for (size_t dindex = 0; dindex < (Dx_vec.size() / 2); dindex++) {
            auto Daxp = Dx_vec[2 * dindex]->pointer();
            auto Dbxp = Dx_vec[2 * dindex + 1]->pointer();

            // ===> Build Rotated Densities <=== //
            for (int ml = 0; ml < nlocal; ml++) {
                int mg = function_map[ml];
                for (int nl = 0; nl < nlocal; nl++) {
                    int ng = function_map[nl];
                    Dax_localp[ml][nl] = Daxp[mg][ng];
                    Dbx_localp[ml][nl] = Dbxp[mg][ng];
                }
            }

            // ===> Compute quantities using effective densities <===
            // Ta, Tb := einsum("pm, mnσ -> pnσ", φ, add_trans(Dk, (1, 0, 2)))[σ = α, β]
            // Alpha
            parallel_timer_on("Derivative Properties", rank);
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dax_localp[0], max_functions, 0.0,
                    Tap[0], max_functions);
            C_DGEMM('N', 'T', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dax_localp[0], max_functions, 1.0,
                    Tap[0], max_functions);

            // Beta
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbx_localp[0], max_functions, 0.0,
                    Tbp[0], max_functions);
            C_DGEMM('N', 'T', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbx_localp[0], max_functions, 1.0,
                    Tbp[0], max_functions);

            // ρk = einsum("mnσ, pm, pn -> pσ", Dk, φ, φ)
            // ρk = 1/2 * add_trans(ρκ, (1, 0, 2))
            for (int P = 0; P < npoints; P++) {
                rho_ak[P] = 0.5 * C_DDOT(nlocal, phi[P], 1, Tap[P], 1);
                rho_bk[P] = 0.5 * C_DDOT(nlocal, phi[P], 1, Tbp[P], 1);
            }

            // ∇ρk = einsum("mnσ, pm, pn -> pσ", add_trans(Dk, (1, 0, 2)), ∇φ, φ)
            //  Γk = add_trans(einsum("xpσ, xpτ -> pστ", ∇ρk, ∇ρ), (0, 2, 1))
            if (ansatz >= 1) {
                for (int P = 0; P < npoints; P++) {
                    // Alpha
                    rho_ak_x[P] = C_DDOT(nlocal, phi_x[P], 1, Tap[P], 1);
                    rho_ak_y[P] = C_DDOT(nlocal, phi_y[P], 1, Tap[P], 1);
                    rho_ak_z[P] = C_DDOT(nlocal, phi_z[P], 1, Tap[P], 1);
                    gamma_aak[P] = rho_ak_x[P] * rho_ax[P];
                    gamma_aak[P] += rho_ak_y[P] * rho_ay[P];
                    gamma_aak[P] += rho_ak_z[P] * rho_az[P];
                    gamma_aak[P] *= 2.0;

                    // Beta
                    rho_bk_x[P] = C_DDOT(nlocal, phi_x[P], 1, Tbp[P], 1);
                    rho_bk_y[P] = C_DDOT(nlocal, phi_y[P], 1, Tbp[P], 1);
                    rho_bk_z[P] = C_DDOT(nlocal, phi_z[P], 1, Tbp[P], 1);
                    gamma_bbk[P] = rho_bk_x[P] * rho_bx[P];
                    gamma_bbk[P] += rho_bk_y[P] * rho_by[P];
                    gamma_bbk[P] += rho_bk_z[P] * rho_bz[P];
                    gamma_bbk[P] *= 2.0;

                    // Alpha-Beta
                    gamma_abk[P] = rho_ak_x[P] * rho_bx[P] + rho_bk_x[P] * rho_ax[P];
                    gamma_abk[P] += rho_ak_y[P] * rho_by[P] + rho_bk_y[P] * rho_ay[P];
                    gamma_abk[P] += rho_ak_z[P] * rho_bz[P] + rho_bk_z[P] * rho_az[P];
                }
            }

            // τk = 1/4 einsum("mnσ, xpm, xpn -> pσ", add_trans(Dk, (1, 0, 2)), ∇φ, ∇φ)
            if (ansatz >= 2) {
                for (int ml = 0; ml < nlocal; ml++) {
                    for (int nl = 0; nl < nlocal; nl++) {
                        Dsum_a_localp[ml][nl] = Dax_localp[ml][nl] + Dax_localp[nl][ml];
                        Dsum_b_localp[ml][nl] = Dbx_localp[ml][nl] + Dbx_localp[nl][ml];
                    }
                }
                std::fill(tau_ak, tau_ak + npoints, 0.0);
                std::fill(tau_bk, tau_bk + npoints, 0.0);
                double** phi_i[3] = {phi_x, phi_y, phi_z};
                for (int i = 0; i < 3; i++) {
                    // Ta/Tb are free again: the rho_k/gamma_k extraction above is complete.
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dsum_a_localp[0],
                            max_functions, 0.0, Tap[0], max_functions);
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dsum_b_localp[0],
                            max_functions, 0.0, Tbp[0], max_functions);
                    for (int P = 0; P < npoints; P++) {
                        tau_ak[P] += 0.25 * C_DDOT(nlocal, phi_i[i][P], 1, Tap[P], 1);
                        tau_bk[P] += 0.25 * C_DDOT(nlocal, phi_i[i][P], 1, Tbp[P], 1);
                    }
                }
            }
            parallel_timer_off("Derivative Properties", rank);

            parallel_timer_on("V_XCd", rank);
            // ==> BEGIN GENERATED CODE [xckernel psi4backend: response_fock_spin(mgga_tau, order=2)] <==
            // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
            // Reproduce with: python -m xckernel.psi4backend --uv
            // Physics source: the symbolic derivative tower; the
            // intermediates below are IR compaction output (dot
            // contraction + common-factor hoisting), not hand-derived.
            for (int P = 0; P < npoints; P++) {
                std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
                if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                double dot_grad_rho_a_grad_rho_a_p1 = 0.0;
                if (ansatz >= 1) dot_grad_rho_a_grad_rho_a_p1 = rho_ax[P] * rho_ak_x[P] + rho_ay[P] * rho_ak_y[P] + rho_az[P] * rho_ak_z[P];
                double dot_grad_rho_a_grad_rho_b_p1 = 0.0;
                if (ansatz >= 1) dot_grad_rho_a_grad_rho_b_p1 = rho_ax[P] * rho_bk_x[P] + rho_ay[P] * rho_bk_y[P] + rho_az[P] * rho_bk_z[P];
                double dot_grad_rho_a_p1_grad_rho_b = 0.0;
                if (ansatz >= 1) dot_grad_rho_a_p1_grad_rho_b = rho_ak_x[P] * rho_bx[P] + rho_ak_y[P] * rho_by[P] + rho_ak_z[P] * rho_bz[P];
                double dot_grad_rho_b_grad_rho_b_p1 = 0.0;
                if (ansatz >= 1) dot_grad_rho_b_grad_rho_b_p1 = rho_bx[P] * rho_bk_x[P] + rho_by[P] * rho_bk_y[P] + rho_bz[P] * rho_bk_z[P];
                double hsum_grad_rho_a_0_a = 0.0;
                if (ansatz >= 1) {
                    hsum_grad_rho_a_0_a += 4 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_aa[P] * w[P];
                    hsum_grad_rho_a_0_a += 2 * dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_aa_gamma_ab[P] * w[P];
                    hsum_grad_rho_a_0_a += 4 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_aa_gamma_bb[P] * w[P];
                    hsum_grad_rho_a_0_a += 2 * rho_ak[P] * v2_rho_a_gamma_aa[P] * w[P];
                    hsum_grad_rho_a_0_a += 2 * rho_bk[P] * v2_rho_b_gamma_aa[P] * w[P];
                }
                if (ansatz >= 2) {
                    hsum_grad_rho_a_0_a += 4 * tau_ak[P] * v2_gamma_aa_tau_a[P] * w[P];
                    hsum_grad_rho_a_0_a += 4 * tau_bk[P] * v2_gamma_aa_tau_b[P] * w[P];
                }
                double hsum_grad_rho_a_0_b = 0.0;
                if (ansatz >= 1) {
                    hsum_grad_rho_a_0_b += 2 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_ab[P] * w[P];
                    hsum_grad_rho_a_0_b += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_gamma_ab[P] * w[P];
                    hsum_grad_rho_a_0_b += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_ab[P] * w[P];
                    hsum_grad_rho_a_0_b += rho_ak[P] * v2_rho_a_gamma_ab[P] * w[P];
                    hsum_grad_rho_a_0_b += rho_bk[P] * v2_rho_b_gamma_ab[P] * w[P];
                }
                if (ansatz >= 2) {
                    hsum_grad_rho_a_0_b += 2 * tau_ak[P] * v2_gamma_ab_tau_a[P] * w[P];
                    hsum_grad_rho_a_0_b += 2 * tau_bk[P] * v2_gamma_ab_tau_b[P] * w[P];
                }
                double hsum_grad_rho_b_1_a = 0.0;
                if (ansatz >= 1) {
                    hsum_grad_rho_b_1_a += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_gamma_ab[P] * w[P];
                    hsum_grad_rho_b_1_a += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_ab[P] * w[P];
                    hsum_grad_rho_b_1_a += 2 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_ab_gamma_bb[P] * w[P];
                    hsum_grad_rho_b_1_a += rho_ak[P] * v2_rho_a_gamma_ab[P] * w[P];
                    hsum_grad_rho_b_1_a += rho_bk[P] * v2_rho_b_gamma_ab[P] * w[P];
                }
                if (ansatz >= 2) {
                    hsum_grad_rho_b_1_a += 2 * tau_ak[P] * v2_gamma_ab_tau_a[P] * w[P];
                    hsum_grad_rho_b_1_a += 2 * tau_bk[P] * v2_gamma_ab_tau_b[P] * w[P];
                }
                double hsum_grad_rho_b_1_b = 0.0;
                if (ansatz >= 1) {
                    hsum_grad_rho_b_1_b += 4 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_gamma_bb[P] * w[P];
                    hsum_grad_rho_b_1_b += 2 * dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_gamma_bb[P] * w[P];
                    hsum_grad_rho_b_1_b += 4 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_gamma_bb[P] * w[P];
                    hsum_grad_rho_b_1_b += 2 * rho_ak[P] * v2_rho_a_gamma_bb[P] * w[P];
                    hsum_grad_rho_b_1_b += 2 * rho_bk[P] * v2_rho_b_gamma_bb[P] * w[P];
                }
                if (ansatz >= 2) {
                    hsum_grad_rho_b_1_b += 4 * tau_ak[P] * v2_gamma_bb_tau_a[P] * w[P];
                    hsum_grad_rho_b_1_b += 4 * tau_bk[P] * v2_gamma_bb_tau_b[P] * w[P];
                }
                double c;
                // spin a: (phi, phi) pattern at half weight
                c = 0.0;
                c += 0.5 * rho_ak[P] * v2_rho2_aa[P] * w[P];
                c += 0.5 * rho_bk[P] * v2_rho2_ab[P] * w[P];
                if (ansatz >= 1) {
                    c += dot_grad_rho_a_grad_rho_a_p1 * v2_rho_a_gamma_aa[P] * w[P];
                    c += 0.5 * dot_grad_rho_a_grad_rho_b_p1 * v2_rho_a_gamma_ab[P] * w[P];
                    c += 0.5 * dot_grad_rho_a_p1_grad_rho_b * v2_rho_a_gamma_ab[P] * w[P];
                    c += dot_grad_rho_b_grad_rho_b_p1 * v2_rho_a_gamma_bb[P] * w[P];
                }
                if (ansatz >= 2) {
                    c += tau_ak[P] * v2_rho_a_tau_a[P] * w[P];
                    c += tau_bk[P] * v2_rho_a_tau_b[P] * w[P];
                }
                C_DAXPY(nlocal, c, phi[P], 1, Tap[P], 1);
                // spin a: (phi, dphi_x) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_bk_x[P] * v_gamma_ab[P] * w[P];
                        c += 4 * rho_ak_x[P] * rho_ax[P] * rho_bx[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_y[P] * rho_ay[P] * rho_bx[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_z[P] * rho_az[P] * rho_bx[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_x[P] * v_gamma_aa[P] * w[P];
                        c += 2 * rho_ak_y[P] * rho_ax[P] * rho_by[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_z[P] * rho_ax[P] * rho_bz[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += hsum_grad_rho_a_0_a * rho_ax[P];
                        c += hsum_grad_rho_b_1_a * rho_bx[P];
                    }
                    C_DAXPY(nlocal, c, phi_x[P], 1, Tap[P], 1);
                }
                // spin a: (phi, dphi_y) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_bk_y[P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_x[P] * rho_ax[P] * rho_by[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * rho_ak_y[P] * rho_ay[P] * rho_by[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_z[P] * rho_az[P] * rho_by[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_y[P] * v_gamma_aa[P] * w[P];
                        c += 2 * rho_ak_x[P] * rho_ay[P] * rho_bx[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_z[P] * rho_ay[P] * rho_bz[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += hsum_grad_rho_a_0_a * rho_ay[P];
                        c += hsum_grad_rho_b_1_a * rho_by[P];
                    }
                    C_DAXPY(nlocal, c, phi_y[P], 1, Tap[P], 1);
                }
                // spin a: (phi, dphi_z) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_bk_z[P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_x[P] * rho_ax[P] * rho_bz[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_y[P] * rho_ay[P] * rho_bz[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 4 * rho_ak_z[P] * rho_az[P] * rho_bz[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_z[P] * v_gamma_aa[P] * w[P];
                        c += 2 * rho_ak_x[P] * rho_az[P] * rho_bx[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += 2 * rho_ak_y[P] * rho_az[P] * rho_by[P] * v2_gamma_aa_gamma_ab[P] * w[P];
                        c += hsum_grad_rho_a_0_a * rho_az[P];
                        c += hsum_grad_rho_b_1_a * rho_bz[P];
                    }
                    C_DAXPY(nlocal, c, phi_z[P], 1, Tap[P], 1);
                }
                // spin b: (phi, phi) pattern at half weight
                c = 0.0;
                c += 0.5 * rho_ak[P] * v2_rho2_ab[P] * w[P];
                c += 0.5 * rho_bk[P] * v2_rho2_bb[P] * w[P];
                if (ansatz >= 1) {
                    c += dot_grad_rho_a_grad_rho_a_p1 * v2_rho_b_gamma_aa[P] * w[P];
                    c += 0.5 * dot_grad_rho_a_grad_rho_b_p1 * v2_rho_b_gamma_ab[P] * w[P];
                    c += 0.5 * dot_grad_rho_a_p1_grad_rho_b * v2_rho_b_gamma_ab[P] * w[P];
                    c += dot_grad_rho_b_grad_rho_b_p1 * v2_rho_b_gamma_bb[P] * w[P];
                }
                if (ansatz >= 2) {
                    c += tau_ak[P] * v2_rho_b_tau_a[P] * w[P];
                    c += tau_bk[P] * v2_rho_b_tau_b[P] * w[P];
                }
                C_DAXPY(nlocal, c, phi[P], 1, Tbp[P], 1);
                // spin b: (phi, dphi_x) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_ak_x[P] * v_gamma_ab[P] * w[P];
                        c += 4 * rho_ax[P] * rho_bk_x[P] * rho_bx[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_ax[P] * rho_bk_y[P] * rho_by[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_ax[P] * rho_bk_z[P] * rho_bz[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_bk_x[P] * v_gamma_bb[P] * w[P];
                        c += 2 * rho_ay[P] * rho_bk_y[P] * rho_bx[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_az[P] * rho_bk_z[P] * rho_bx[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += hsum_grad_rho_a_0_b * rho_ax[P];
                        c += hsum_grad_rho_b_1_b * rho_bx[P];
                    }
                    C_DAXPY(nlocal, c, phi_x[P], 1, Tbp[P], 1);
                }
                // spin b: (phi, dphi_y) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_ak_y[P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_ay[P] * rho_bk_x[P] * rho_bx[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * rho_ay[P] * rho_bk_y[P] * rho_by[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_ay[P] * rho_bk_z[P] * rho_bz[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_bk_y[P] * v_gamma_bb[P] * w[P];
                        c += 2 * rho_ax[P] * rho_bk_x[P] * rho_by[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_az[P] * rho_bk_z[P] * rho_by[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += hsum_grad_rho_a_0_b * rho_ay[P];
                        c += hsum_grad_rho_b_1_b * rho_by[P];
                    }
                    C_DAXPY(nlocal, c, phi_y[P], 1, Tbp[P], 1);
                }
                // spin b: (phi, dphi_z) + transpose at full weight
                if (ansatz >= 1) {
                    c = 0.0;
                    if (ansatz >= 1) {
                        c += rho_ak_z[P] * v_gamma_ab[P] * w[P];
                        c += 2 * rho_az[P] * rho_bk_x[P] * rho_bx[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_az[P] * rho_bk_y[P] * rho_by[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 4 * rho_az[P] * rho_bk_z[P] * rho_bz[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_bk_z[P] * v_gamma_bb[P] * w[P];
                        c += 2 * rho_ax[P] * rho_bk_x[P] * rho_bz[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += 2 * rho_ay[P] * rho_bk_y[P] * rho_bz[P] * v2_gamma_ab_gamma_bb[P] * w[P];
                        c += hsum_grad_rho_a_0_b * rho_az[P];
                        c += hsum_grad_rho_b_1_b * rho_bz[P];
                    }
                    C_DAXPY(nlocal, c, phi_z[P], 1, Tbp[P], 1);
                }
            }

            // ===> Contract Ta and Tb against phi, and complete with the adjoint <===
            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi[0], coll_funcs, Tap[0], max_functions, 0.0,
                    Vax_localp[0], max_functions);
            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi[0], coll_funcs, Tbp[0], max_functions, 0.0,
                    Vbx_localp[0], max_functions);
            for (int m = 0; m < nlocal; m++) {
                for (int n = 0; n <= m; n++) {
                    Vax_localp[m][n] = Vax_localp[n][m] = Vax_localp[m][n] + Vax_localp[n][m];
                    Vbx_localp[m][n] = Vbx_localp[n][m] = Vbx_localp[m][n] + Vbx_localp[n][m];
                }
            }

            // (dphi_i, dphi_i) diagonal patterns: symmetric on their own,
            // contracted after the adjoint completion at full weight
            if (ansatz >= 2) {
                double** phi_i[3] = {phi_x, phi_y, phi_z};
                for (int i = 0; i < 3; i++) {
                    for (int P = 0; P < npoints; P++) {
                        std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                        std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
                        if (rho_a[P] + rho_b[P] < v2_rho_cutoff_) continue;
                        double dot_grad_rho_a_grad_rho_a_p1 = 0.0;
                        if (ansatz >= 1) dot_grad_rho_a_grad_rho_a_p1 = rho_ax[P] * rho_ak_x[P] + rho_ay[P] * rho_ak_y[P] + rho_az[P] * rho_ak_z[P];
                        double dot_grad_rho_a_grad_rho_b_p1 = 0.0;
                        if (ansatz >= 1) dot_grad_rho_a_grad_rho_b_p1 = rho_ax[P] * rho_bk_x[P] + rho_ay[P] * rho_bk_y[P] + rho_az[P] * rho_bk_z[P];
                        double dot_grad_rho_a_p1_grad_rho_b = 0.0;
                        if (ansatz >= 1) dot_grad_rho_a_p1_grad_rho_b = rho_ak_x[P] * rho_bx[P] + rho_ak_y[P] * rho_by[P] + rho_ak_z[P] * rho_bz[P];
                        double dot_grad_rho_b_grad_rho_b_p1 = 0.0;
                        if (ansatz >= 1) dot_grad_rho_b_grad_rho_b_p1 = rho_bx[P] * rho_bk_x[P] + rho_by[P] * rho_bk_y[P] + rho_bz[P] * rho_bk_z[P];
                        double c;
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += rho_ak[P] * v2_rho_a_tau_a[P] * w[P];
                            c += rho_bk[P] * v2_rho_b_tau_a[P] * w[P];
                            c += 2 * tau_ak[P] * v2_tau_a_tau_a[P] * w[P];
                            c += 2 * tau_bk[P] * v2_tau_a_tau_b[P] * w[P];
                            c += 2 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_a[P] * w[P];
                            c += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_a[P] * w[P];
                            c += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_a[P] * w[P];
                            c += 2 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_a[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[i][P], 1, Tap[P], 1);
                        c = 0.0;
                        if (ansatz >= 2) {
                            c += rho_ak[P] * v2_rho_a_tau_b[P] * w[P];
                            c += rho_bk[P] * v2_rho_b_tau_b[P] * w[P];
                            c += 2 * tau_ak[P] * v2_tau_a_tau_b[P] * w[P];
                            c += 2 * tau_bk[P] * v2_tau_b_tau_b[P] * w[P];
                            c += 2 * dot_grad_rho_a_grad_rho_a_p1 * v2_gamma_aa_tau_b[P] * w[P];
                            c += dot_grad_rho_a_grad_rho_b_p1 * v2_gamma_ab_tau_b[P] * w[P];
                            c += dot_grad_rho_a_p1_grad_rho_b * v2_gamma_ab_tau_b[P] * w[P];
                            c += 2 * dot_grad_rho_b_grad_rho_b_p1 * v2_gamma_bb_tau_b[P] * w[P];
                        }
                        C_DAXPY(nlocal, c, phi_i[i][P], 1, Tbp[P], 1);
                    }
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_i[i][0], coll_funcs, Tap[0],
                            max_functions, 1.0, Vax_localp[0], max_functions);
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_i[i][0], coll_funcs, Tbp[0],
                            max_functions, 1.0, Vbx_localp[0], max_functions);
                }
            }
            // ==> END GENERATED CODE <==


            // => Unpacking <= //
            auto Vaxp = Vax_AO[dindex]->pointer();
            auto Vbxp = Vbx_AO[dindex]->pointer();
            for (int ml = 0; ml < nlocal; ml++) {
                int mg = function_map[ml];
                for (int nl = 0; nl < ml; nl++) {
                    int ng = function_map[nl];

#pragma omp atomic update
                    Vaxp[mg][ng] += Vax_localp[ml][nl];
#pragma omp atomic update
                    Vaxp[ng][mg] += Vax_localp[ml][nl];

#pragma omp atomic update
                    Vbxp[mg][ng] += Vbx_localp[ml][nl];
#pragma omp atomic update
                    Vbxp[ng][mg] += Vbx_localp[ml][nl];
                }
#pragma omp atomic update
                Vaxp[mg][mg] += Vax_localp[ml][ml];
#pragma omp atomic update
                Vbxp[mg][mg] += Vbx_localp[ml][ml];
            }
            parallel_timer_off("V_XCd", rank);
        }
    }

    // Set the result
    for (size_t i = 0; i < (Dx.size() / 2); i++) {
        if (Dx[i]->nirrep() != 1) {
            ret[2 * i]->apply_symmetry(Vax_AO[i], AO2USO_);
            ret[2 * i + 1]->apply_symmetry(Vbx_AO[i], AO2USO_);
        } else {
            ret[2 * i]->copy(Vax_AO[i]);
            ret[2 * i + 1]->copy(Vbx_AO[i]);
        }
    }

    // Reset the workers
    for (size_t i = 0; i < num_threads_; i++) {
        functional_workers_[i]->set_deriv(old_func_deriv);
        functional_workers_[i]->allocate();
    }

    timer_off("UV: Form Vx");
}
SharedMatrix UV::compute_gradient() {
    // => Validation <= //
    if ((D_AO_.size() != 2)) throw PSIEXCEPTION("V: UKS should have two D Matrices");

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("V: UKS cannot compute VV10 gradient contribution.");
    }

    // => Setup <= //

    // Build the target gradient Matrix
    auto natom = primary_->molecule()->natom();

    int rank = 0;
    // What local XC ansatz are we in?
    auto ansatz = functional_->ansatz();

    // How many functions are there (for lda in Vtemp, T)
    auto max_functions = grid_->max_functions();
    auto max_points = grid_->max_points();

    // Set Hessian derivative level in properties
    auto old_deriv = point_workers_[0]->deriv();

    // Setup the pointers
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0], D_AO_[1]);
        point_workers_[i]->set_deriv((functional_->is_gga() || functional_->is_meta() ? 2 : 1));
    }

    // Thread scratch
    std::vector<std::shared_ptr<Vector>> Q_temp;
    std::vector<SharedMatrix> G_local;
    std::vector<SharedMatrix> R_dw, R_U0a, R_U1a, R_U2a, R_U3a, R_U0b, R_U1b, R_U2b, R_U3b;
    for (size_t i = 0; i < num_threads_; i++) {
        Q_temp.push_back(std::make_shared<Vector>("Quadrature Temp", max_points));
        G_local.push_back(std::make_shared<Matrix>("G Temp", natom, 3));
        if (grid_response_) {
            R_dw.push_back(std::make_shared<Matrix>("dw Temp", 3 * natom, max_points));
            R_U0a.push_back(std::make_shared<Matrix>("U0a Temp", max_points, max_functions));
            R_U0b.push_back(std::make_shared<Matrix>("U0b Temp", max_points, max_functions));
            if (ansatz >= 1) {
                R_U1a.push_back(std::make_shared<Matrix>("U1a Temp", max_points, max_functions));
                R_U2a.push_back(std::make_shared<Matrix>("U2a Temp", max_points, max_functions));
                R_U3a.push_back(std::make_shared<Matrix>("U3a Temp", max_points, max_functions));
                R_U1b.push_back(std::make_shared<Matrix>("U1b Temp", max_points, max_functions));
                R_U2b.push_back(std::make_shared<Matrix>("U2b Temp", max_points, max_functions));
                R_U3b.push_back(std::make_shared<Matrix>("U3b Temp", max_points, max_functions));
            }
        }
    }

    std::vector<double> functionalq(num_threads_);
    std::vector<double> rhoaq(num_threads_);
    std::vector<double> rhoaxq(num_threads_);
    std::vector<double> rhoayq(num_threads_);
    std::vector<double> rhoazq(num_threads_);
    std::vector<double> rhobq(num_threads_);
    std::vector<double> rhobxq(num_threads_);
    std::vector<double> rhobyq(num_threads_);
    std::vector<double> rhobzq(num_threads_);

    // timer_off("V: V_XC");
    // => Master gradient loop <= //
#pragma omp parallel for private(rank) schedule(dynamic) num_threads(num_threads_)
    for (size_t Q = 0; Q < grid_->blocks().size(); Q++) {
        // ==> Per-thread setup <== //
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto QTp = Q_temp[rank]->pointer();

        auto Tap = pworker->scratch()[0]->pointer();
        auto Tbp = pworker->scratch()[1]->pointer();
        auto Dap = pworker->D_scratch()[0]->pointer();
        auto Dbp = pworker->D_scratch()[1]->pointer();

        auto Ua_local = pworker->scratch()[0]->clone();
        auto Uap = Ua_local->pointer();
        auto Ub_local = pworker->scratch()[1]->clone();
        auto Ubp = Ub_local->pointer();
        auto Gp = G_local[rank]->pointer();

        // ==> Per-block setup <== //
        auto block = grid_->blocks()[Q];
        auto npoints = block->npoints();
        auto x = block->x();
        auto y = block->y();
        auto z = block->z();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        auto nlocal = function_map.size();

        // ==> Compute rho, gamma, etc. for block <== //
        parallel_timer_on("Properties", rank);
        pworker->compute_points(block);
        parallel_timer_off("Properties", rank);

        // ==> Compute functional values for block <== //
        parallel_timer_on("Functional", rank);
        std::map<std::string, SharedVector>& vals = fworker->compute_functional(pworker->point_values(), npoints);
        parallel_timer_off("Functional", rank);

        // ==> Setup accessors to computed values, and associated variables <== //
        parallel_timer_on("V_xc gradient", rank);
        auto phi = pworker->basis_value("PHI")->pointer();
        auto phi_x = pworker->basis_value("PHI_X")->pointer();
        auto phi_y = pworker->basis_value("PHI_Y")->pointer();
        auto phi_z = pworker->basis_value("PHI_Z")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto rho_b = pworker->point_value("RHO_B")->pointer();
        auto zk = vals["V"]->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_b = vals["V_RHO_B"]->pointer();
        size_t coll_funcs = pworker->basis_value("PHI")->ncol();

        // ==> Compute quadrature values <== //
        functionalq[rank] += C_DDOT(npoints, w, 1, zk, 1);
        for (int P = 0; P < npoints; P++) {
            QTp[P] = w[P] * rho_a[P];
        }
        rhoaq[rank] += C_DDOT(npoints, w, 1, rho_a, 1);
        rhoaxq[rank] += C_DDOT(npoints, QTp, 1, x, 1);
        rhoayq[rank] += C_DDOT(npoints, QTp, 1, y, 1);
        rhoazq[rank] += C_DDOT(npoints, QTp, 1, z, 1);
        for (int P = 0; P < npoints; P++) {
            QTp[P] = w[P] * rho_b[P];
        }
        rhobq[rank] += C_DDOT(npoints, w, 1, rho_b, 1);
        rhobxq[rank] += C_DDOT(npoints, QTp, 1, x, 1);
        rhobyq[rank] += C_DDOT(npoints, QTp, 1, y, 1);
        rhobzq[rank] += C_DDOT(npoints, QTp, 1, z, 1);

        // ==> phi_x type contributions <== //
        // ===> LSDA Contribution <=== //
        //                                              ∂        ∂
        // Ta, Tb := -2 * einsum("p, pσ, pm -> pmσ", w, -- f, φ, -- φ, φ, D, δ)[σ = α, β]
        //                                              ∂ρ       ∂x
        for (int P = 0; P < npoints; P++) {
            std::fill(Tap[P], Tap[P] + nlocal, 0.0);
            std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
            C_DAXPY(nlocal, -2.0 * w[P] * v_rho_a[P], phi[P], 1, Tap[P], 1);
            C_DAXPY(nlocal, -2.0 * w[P] * v_rho_b[P], phi[P], 1, Tbp[P], 1);
        }

        // ===> GGA Contribution (Term 1) <=== //
        if (fworker->is_gga()) {
            auto rho_ax = pworker->point_value("RHO_AX")->pointer();
            auto rho_ay = pworker->point_value("RHO_AY")->pointer();
            auto rho_az = pworker->point_value("RHO_AZ")->pointer();
            auto rho_bx = pworker->point_value("RHO_BX")->pointer();
            auto rho_by = pworker->point_value("RHO_BY")->pointer();
            auto rho_bz = pworker->point_value("RHO_BZ")->pointer();
            auto v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            auto v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            auto v_gamma_bb = vals["V_GAMMA_BB"]->pointer();

            for (int P = 0; P < npoints; P++) {
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_ax[P] + v_gamma_ab[P] * rho_bx[P]), phi_x[P],
                        1, Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_ay[P] + v_gamma_ab[P] * rho_by[P]), phi_y[P],
                        1, Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_az[P] + v_gamma_ab[P] * rho_bz[P]), phi_z[P],
                        1, Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_bx[P] + v_gamma_ab[P] * rho_ax[P]), phi_x[P],
                        1, Tbp[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_by[P] + v_gamma_ab[P] * rho_ay[P]), phi_y[P],
                        1, Tbp[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_bz[P] + v_gamma_ab[P] * rho_az[P]), phi_z[P],
                        1, Tbp[P], 1);
            }
        }

        // ===> Complete Terms <=== //
        // Ua, Ub := einsum("pmσ, mnσ -> pnσ")[σ = α, β]
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, Tap[0], max_functions, Dap[0], max_functions, 0.0, Uap[0],
                max_functions);
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, Tbp[0], max_functions, Dbp[0], max_functions, 0.0, Ubp[0],
                max_functions);

        //                                       ∂
        // dE += einsum("pnσ, pnx, ni -> ix", U, -- φ, δ)
        //                                       ∂x
        for (int ml = 0; ml < nlocal; ml++) {
            auto A = primary_->function_to_center(function_map[ml]);
            Gp[A][0] += C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_x[0][ml], coll_funcs);
            Gp[A][1] += C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_y[0][ml], coll_funcs);
            Gp[A][2] += C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_z[0][ml], coll_funcs);
            Gp[A][0] += C_DDOT(npoints, &Ubp[0][ml], max_functions, &phi_x[0][ml], coll_funcs);
            Gp[A][1] += C_DDOT(npoints, &Ubp[0][ml], max_functions, &phi_y[0][ml], coll_funcs);
            Gp[A][2] += C_DDOT(npoints, &Ubp[0][ml], max_functions, &phi_z[0][ml], coll_funcs);
        }

        // => GGA Contribution (Term 2) <= //
        if (fworker->is_gga()) {
            double** phi_xx = pworker->basis_value("PHI_XX")->pointer();
            double** phi_xy = pworker->basis_value("PHI_XY")->pointer();
            double** phi_xz = pworker->basis_value("PHI_XZ")->pointer();
            double** phi_yy = pworker->basis_value("PHI_YY")->pointer();
            double** phi_yz = pworker->basis_value("PHI_YZ")->pointer();
            double** phi_zz = pworker->basis_value("PHI_ZZ")->pointer();
            double* rho_ax = pworker->point_value("RHO_AX")->pointer();
            double* rho_ay = pworker->point_value("RHO_AY")->pointer();
            double* rho_az = pworker->point_value("RHO_AZ")->pointer();
            double* rho_bx = pworker->point_value("RHO_BX")->pointer();
            double* rho_by = pworker->point_value("RHO_BY")->pointer();
            double* rho_bz = pworker->point_value("RHO_BZ")->pointer();
            double* v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            double* v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            double* v_gamma_bb = vals["V_GAMMA_BB"]->pointer();

            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dap[0], max_functions, 0.0, Uap[0],
                    max_functions);
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbp[0], max_functions, 0.0, Ubp[0],
                    max_functions);

            // x
            for (int P = 0; P < npoints; P++) {
                std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_ax[P] + v_gamma_ab[P] * rho_bx[P]), Uap[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_bx[P] + v_gamma_ab[P] * rho_ax[P]), Ubp[P], 1,
                        Tbp[P], 1);
            }
            for (int ml = 0; ml < nlocal; ml++) {
                int A = primary_->function_to_center(function_map[ml]);
                Gp[A][0] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_xx[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
                Gp[A][0] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_xx[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
            }

            // y
            for (int P = 0; P < npoints; P++) {
                std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_ay[P] + v_gamma_ab[P] * rho_by[P]), Uap[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_by[P] + v_gamma_ab[P] * rho_ay[P]), Ubp[P], 1,
                        Tbp[P], 1);
            }
            for (int ml = 0; ml < nlocal; ml++) {
                int A = primary_->function_to_center(function_map[ml]);
                Gp[A][0] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_yy[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
                Gp[A][0] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_yy[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
            }

            // z
            for (int P = 0; P < npoints; P++) {
                std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                std::fill(Tbp[P], Tbp[P] + nlocal, 0.0);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_aa[P] * rho_az[P] + v_gamma_ab[P] * rho_bz[P]), Uap[P], 1,
                        Tap[P], 1);
                C_DAXPY(nlocal, -2.0 * w[P] * (2.0 * v_gamma_bb[P] * rho_bz[P] + v_gamma_ab[P] * rho_az[P]), Ubp[P], 1,
                        Tbp[P], 1);
            }
            for (int ml = 0; ml < nlocal; ml++) {
                int A = primary_->function_to_center(function_map[ml]);
                Gp[A][0] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_zz[0][ml], coll_funcs);
                Gp[A][0] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
                Gp[A][1] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
                Gp[A][2] += C_DDOT(npoints, &Tbp[0][ml], max_functions, &phi_zz[0][ml], coll_funcs);
            }
        }

        // => Meta Contribution <= //
        if (fworker->is_meta()) {
            double** phi_xx = pworker->basis_value("PHI_XX")->pointer();
            double** phi_xy = pworker->basis_value("PHI_XY")->pointer();
            double** phi_xz = pworker->basis_value("PHI_XZ")->pointer();
            double** phi_yy = pworker->basis_value("PHI_YY")->pointer();
            double** phi_yz = pworker->basis_value("PHI_YZ")->pointer();
            double** phi_zz = pworker->basis_value("PHI_ZZ")->pointer();
            double* v_tau_a = vals["V_TAU_A"]->pointer();
            double* v_tau_b = vals["V_TAU_B"]->pointer();

            double** phi_i[3];
            phi_i[0] = phi_x;
            phi_i[1] = phi_y;
            phi_i[2] = phi_z;

            double** phi_ij[3][3];
            phi_ij[0][0] = phi_xx;
            phi_ij[0][1] = phi_xy;
            phi_ij[0][2] = phi_xz;
            phi_ij[1][0] = phi_xy;
            phi_ij[1][1] = phi_yy;
            phi_ij[1][2] = phi_yz;
            phi_ij[2][0] = phi_xz;
            phi_ij[2][1] = phi_yz;
            phi_ij[2][2] = phi_zz;

            double** Ds[2];
            Ds[0] = Dap;
            Ds[1] = Dbp;

            double* v_tau_s[2];
            v_tau_s[0] = v_tau_a;
            v_tau_s[1] = v_tau_b;

            for (int s = 0; s < 2; s++) {
                double* v_tau = v_tau_s[s];
                for (int i = 0; i < 3; i++) {
                    double*** phi_j = phi_ij[i];
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Ds[s][0], max_functions,
                            0.0, Uap[0], max_functions);
                    for (int P = 0; P < npoints; P++) {
                        std::fill(Tap[P], Tap[P] + nlocal, 0.0);
                        C_DAXPY(nlocal, -2.0 * w[P] * (v_tau[P]), Uap[P], 1, Tap[P], 1);
                    }
                    for (int ml = 0; ml < nlocal; ml++) {
                        int A = primary_->function_to_center(function_map[ml]);
                        Gp[A][0] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_j[0][0][ml], coll_funcs);
                        Gp[A][1] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_j[1][0][ml], coll_funcs);
                        Gp[A][2] += C_DDOT(npoints, &Tap[0][ml], max_functions, &phi_j[2][0][ml], coll_funcs);
                    }
                }
            }
        }
        // => Quadrature response: the grid derivative classes. The Becke
        //    weights depend on the nuclear positions, and the points ride
        //    their parent atom. Assembled at FULL weight (UKS gradient has
        //    no trailing scale). <= //
        if (grid_response_) {
            // weight class: dE += sum_g dw_g/dR e_g, all atoms
            grid_->compute_weight_gradient(block, R_dw[rank]);
            auto dwp = R_dw[rank]->pointer();
            for (int C = 0; C < natom; C++) {
                for (int d = 0; d < 3; d++) {
                    Gp[C][d] += C_DDOT(npoints, dwp[3 * C + d], 1, zk, 1);
                }
            }

            // grid-motion class: dE += sum_{g in A} w_g d_d e(r_g)
            int A = block->parent_atom();
            double** phi_i[3] = {phi_x, phi_y, phi_z};
            double* rho_ag[3] = {nullptr, nullptr, nullptr};
            double* rho_bg[3] = {nullptr, nullptr, nullptr};
            double** phi_hess[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            double* v_gamma_aa = nullptr;
            double* v_gamma_ab = nullptr;
            double* v_gamma_bb = nullptr;
            double* v_tau_a = nullptr;
            double* v_tau_b = nullptr;
            double** U0s[2] = {R_U0a[rank]->pointer(), R_U0b[rank]->pointer()};
            double** Uis[2][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
            double** Ds[2] = {Dap, Dbp};
            for (int sp = 0; sp < 2; sp++) {
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Ds[sp][0], max_functions, 0.0,
                        U0s[sp][0], max_functions);
            }
            if (ansatz >= 1) {
                rho_ag[0] = pworker->point_value("RHO_AX")->pointer();
                rho_ag[1] = pworker->point_value("RHO_AY")->pointer();
                rho_ag[2] = pworker->point_value("RHO_AZ")->pointer();
                rho_bg[0] = pworker->point_value("RHO_BX")->pointer();
                rho_bg[1] = pworker->point_value("RHO_BY")->pointer();
                rho_bg[2] = pworker->point_value("RHO_BZ")->pointer();
                phi_hess[0] = pworker->basis_value("PHI_XX")->pointer();
                phi_hess[1] = pworker->basis_value("PHI_XY")->pointer();
                phi_hess[2] = pworker->basis_value("PHI_XZ")->pointer();
                phi_hess[3] = pworker->basis_value("PHI_YY")->pointer();
                phi_hess[4] = pworker->basis_value("PHI_YZ")->pointer();
                phi_hess[5] = pworker->basis_value("PHI_ZZ")->pointer();
                v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
                v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
                v_gamma_bb = vals["V_GAMMA_BB"]->pointer();
                if (ansatz >= 2) {
                    v_tau_a = vals["V_TAU_A"]->pointer();
                    v_tau_b = vals["V_TAU_B"]->pointer();
                }
                Uis[0][0] = R_U1a[rank]->pointer();
                Uis[0][1] = R_U2a[rank]->pointer();
                Uis[0][2] = R_U3a[rank]->pointer();
                Uis[1][0] = R_U1b[rank]->pointer();
                Uis[1][1] = R_U2b[rank]->pointer();
                Uis[1][2] = R_U3b[rank]->pointer();
                for (int sp = 0; sp < 2; sp++) {
                    for (int i = 0; i < 3; i++) {
                        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Ds[sp][0],
                                max_functions, 0.0, Uis[sp][i][0], max_functions);
                    }
                }
            }
            for (int P = 0; P < npoints; P++) {
                for (int d = 0; d < 3; d++) {
                    // plumbing: the per-channel spatial field gradients
                    double drho_a_g, drho_b_g;
                    double dgrad_a[3] = {0.0, 0.0, 0.0};
                    double dgrad_b[3] = {0.0, 0.0, 0.0};
                    double dtau_a_g = 0.0, dtau_b_g = 0.0;
                    if (ansatz >= 1) {
                        drho_a_g = rho_ag[d][P];
                        drho_b_g = rho_bg[d][P];
                        for (int i = 0; i < 3; i++) {
                            dgrad_a[i] = 2.0 * (C_DDOT(nlocal, U0s[0][P], 1, phi_hess[hess_addr[d][i]][P], 1)
                                                + C_DDOT(nlocal, Uis[0][d][P], 1, phi_i[i][P], 1));
                            dgrad_b[i] = 2.0 * (C_DDOT(nlocal, U0s[1][P], 1, phi_hess[hess_addr[d][i]][P], 1)
                                                + C_DDOT(nlocal, Uis[1][d][P], 1, phi_i[i][P], 1));
                            if (ansatz >= 2) {
                                dtau_a_g += C_DDOT(nlocal, Uis[0][i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                                dtau_b_g += C_DDOT(nlocal, Uis[1][i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                            }
                        }
                    } else {
                        drho_a_g = 2.0 * C_DDOT(nlocal, U0s[0][P], 1, phi_i[d][P], 1);
                        drho_b_g = 2.0 * C_DDOT(nlocal, U0s[1][P], 1, phi_i[d][P], 1);
                    }
                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_gradient_spin(mgga_tau)] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    // Reproduce with: python -m xckernel.psi4backend --uvgridmotion
                    double dot_dgrad_rho_a_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_a = dgrad_a[0] * rho_ag[0][P] + dgrad_a[1] * rho_ag[1][P] + dgrad_a[2] * rho_ag[2][P];
                    double dot_dgrad_rho_a_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_b = dgrad_a[0] * rho_bg[0][P] + dgrad_a[1] * rho_bg[1][P] + dgrad_a[2] * rho_bg[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_a = dgrad_b[0] * rho_ag[0][P] + dgrad_b[1] * rho_ag[1][P] + dgrad_b[2] * rho_ag[2][P];
                    double dot_dgrad_rho_b_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_b = dgrad_b[0] * rho_bg[0][P] + dgrad_b[1] * rho_bg[1][P] + dgrad_b[2] * rho_bg[2][P];
                    double de = 0.0;
                    de += drho_a_g * v_rho_a[P];
                    de += drho_b_g * v_rho_b[P];
                    if (ansatz >= 1) {
                        de += 2 * dot_dgrad_rho_a_g_grad_rho_a * v_gamma_aa[P];
                        de += dot_dgrad_rho_a_g_grad_rho_b * v_gamma_ab[P];
                        de += dot_dgrad_rho_b_g_grad_rho_a * v_gamma_ab[P];
                        de += 2 * dot_dgrad_rho_b_g_grad_rho_b * v_gamma_bb[P];
                    }
                    if (ansatz >= 2) {
                        de += 2 * dtau_a_g * v_tau_a[P];
                        de += 2 * dtau_b_g * v_tau_b[P];
                    }
                    // ==> END GENERATED CODE <==
                    Gp[A][d] += w[P] * de;
                }
            }
        }

        Ua_local.reset();
        Ub_local.reset();
        parallel_timer_off("V_xc gradient", rank);
    }
    // timer_off("V: V_XC");

    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    for (auto const& val : G_local) {
        G->add(val);
    }

    quad_values_["FUNCTIONAL"] = std::accumulate(functionalq.begin(), functionalq.end(), 0.0);
    quad_values_["RHO_A"] = std::accumulate(rhoaq.begin(), rhoaq.end(), 0.0);
    quad_values_["RHO_AX"] = std::accumulate(rhoaxq.begin(), rhoaxq.end(), 0.0);
    quad_values_["RHO_AY"] = std::accumulate(rhoayq.begin(), rhoayq.end(), 0.0);
    quad_values_["RHO_AZ"] = std::accumulate(rhoazq.begin(), rhoazq.end(), 0.0);
    quad_values_["RHO_B"] = std::accumulate(rhobq.begin(), rhobq.end(), 0.0);
    quad_values_["RHO_BX"] = std::accumulate(rhobxq.begin(), rhobxq.end(), 0.0);
    quad_values_["RHO_BY"] = std::accumulate(rhobyq.begin(), rhobyq.end(), 0.0);
    quad_values_["RHO_BZ"] = std::accumulate(rhobzq.begin(), rhobzq.end(), 0.0);

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => XC Gradient: Numerical Integrals <=\n\n");
        outfile->Printf("    Functional Value:  %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a>  : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b>  : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }

    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_deriv(old_deriv);
    }

    return G;
}
SharedMatrix UV::compute_hessian() {
    // => Validation <=
    if ((D_AO_.size() != 2)) throw PSIEXCEPTION("V: UKS should have two D Matrices");

    if (functional_->needs_vv10()) {
        throw PSIEXCEPTION("V: RKS cannot compute VV10 Hessian contribution.");
    }

    // => Setup <=
    // ==> Build the target Hessian Matrix <==
    int natom = primary_->molecule()->natom();
    auto H = std::make_shared<Matrix>("XC Hessian", 3 * natom, 3 * natom);

    // ==> Thread info <==
    int rank = 0;

    // ==> Set Hessian derivative level in properties <==
    int old_deriv = point_workers_[0]->deriv();
    int old_func_deriv = functional_->deriv();

    // ==> How many functions are there (for lda in Vtemp, T) <==
    int max_functions = grid_->max_functions();
    int max_points = grid_->max_points();

    // The same-atom seed terms need one more collocation derivative than
    // the potential: third derivatives for GGA/meta. The functional itself
    // is only needed through second derivatives.
    int ansatz = functional_->ansatz();
    int derivlev = (ansatz >= 1) ? 3 : 2;
    functional_->set_deriv(2);

    // ==> Setup the pointers <==
    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_pointers(D_AO_[0], D_AO_[1]);
        point_workers_[i]->set_deriv(derivlev);
        functional_workers_[i]->set_deriv(2);
        functional_workers_[i]->allocate();
    }

    // ==> Per thread temporaries <==
    std::vector<SharedMatrix> V_local;
    std::vector<std::shared_ptr<Vector>> Q_temp;
    for (size_t i = 0; i < num_threads_; i++) {
        V_local.push_back(std::make_shared<Matrix>("V Temp", max_functions, max_functions));
        Q_temp.push_back(std::make_shared<Vector>("Quadrature Tempt", max_points));
    }

    // ==> Per-thread Hessian accumulators (reduced after the block loop) <==
    // Each thread writes into its own 3N x 3N Hessian to avoid a data race on
    // the shared target; the block loop scatters to global atom indices, so
    // each local copy spans the whole molecule.
    std::vector<SharedMatrix> H_local;
    for (size_t i = 0; i < num_threads_; i++) {
        H_local.push_back(std::make_shared<Matrix>("XC Hessian Temp", 3 * natom, 3 * natom));
    }

    auto QT = std::make_shared<Vector>("Quadrature Temp", max_points);
    const auto& blocks = grid_->blocks();

    // => Master Loop <=
#pragma omp parallel for private(rank) schedule(guided) num_threads(num_threads_)
    for (size_t Q = 0; Q < blocks.size(); Q++) {
        // ==> Get thread info <==
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif

        // ==> Setup workers and scratch
        auto fworker = functional_workers_[rank];
        auto pworker = point_workers_[rank];
        auto V2p = V_local[rank]->pointer();
        auto Hp = H_local[rank]->pointer();
        auto Dap = pworker->D_scratch()[0]->pointer();
        auto Dbp = pworker->D_scratch()[1]->pointer();
        auto tmpHXX = pworker->D_scratch()[0]->clone();
        auto tmpHXY = pworker->D_scratch()[0]->clone();
        auto tmpHXZ = pworker->D_scratch()[0]->clone();
        auto tmpHYX = pworker->D_scratch()[0]->clone();
        auto tmpHYY = pworker->D_scratch()[0]->clone();
        auto tmpHYZ = pworker->D_scratch()[0]->clone();
        auto tmpHZX = pworker->D_scratch()[0]->clone();
        auto tmpHZY = pworker->D_scratch()[0]->clone();
        auto tmpHZZ = pworker->D_scratch()[0]->clone();
        auto pHXX = tmpHXX->pointer();
        auto pHXY = tmpHXY->pointer();
        auto pHXZ = tmpHXZ->pointer();
        auto pHYX = tmpHYX->pointer();
        auto pHYY = tmpHYY->pointer();
        auto pHYZ = tmpHYZ->pointer();
        auto pHZX = tmpHZX->pointer();
        auto pHZY = tmpHZY->pointer();
        auto pHZZ = tmpHZZ->pointer();

        // Scratch
        auto Tap = pworker->scratch()[0]->pointer();
        auto Tbp = pworker->scratch()[1]->pointer();
        // This seems dangerous. Is making U spin-free a good idea?
        auto Ua_local(pworker->scratch()[0]->clone());
        auto Uap = Ua_local->pointer();
        auto Ub_local(pworker->scratch()[1]->clone());
        auto Ubp = Ub_local->pointer();

        // TODO: these need to be threaded eventually, to fit in with the new infrastructure
        // Directional Temps
        auto Txa(Ua_local->clone());
        auto Tya(Ua_local->clone());
        auto Tza(Ua_local->clone());
        auto Txb(Ub_local->clone());
        auto Tyb(Ub_local->clone());
        auto Tzb(Ub_local->clone());
        auto pTx2a = Txa->pointer();
        auto pTy2a = Tya->pointer();
        auto pTz2a = Tza->pointer();
        auto pTx2b = Txb->pointer();
        auto pTy2b = Tyb->pointer();
        auto pTz2b = Tzb->pointer();

        auto block = blocks[Q];
        int npoints = block->npoints();
        auto x = block->x();
        auto y = block->y();
        auto z = block->z();
        auto w = block->w();
        const auto& function_map = block->functions_local_to_global();
        int nlocal = function_map.size();

        // ==> Compute values at points <==
        pworker->compute_points(block);
        auto& vals = fworker->compute_functional(pworker->point_values(), npoints);

        auto phi = pworker->basis_value("PHI")->pointer();
        auto phi_x = pworker->basis_value("PHI_X")->pointer();
        auto phi_y = pworker->basis_value("PHI_Y")->pointer();
        auto phi_z = pworker->basis_value("PHI_Z")->pointer();
        auto phi_xx = pworker->basis_value("PHI_XX")->pointer();
        auto phi_xy = pworker->basis_value("PHI_XY")->pointer();
        auto phi_xz = pworker->basis_value("PHI_XZ")->pointer();
        auto phi_yy = pworker->basis_value("PHI_YY")->pointer();
        auto phi_yz = pworker->basis_value("PHI_YZ")->pointer();
        auto phi_zz = pworker->basis_value("PHI_ZZ")->pointer();
        auto rho_a = pworker->point_value("RHO_A")->pointer();
        auto rho_b = pworker->point_value("RHO_B")->pointer();
        auto v_rho_a = vals["V_RHO_A"]->pointer();
        auto v_rho_b = vals["V_RHO_B"]->pointer();
        auto v_rho_aa = vals["V_RHO_A_RHO_A"]->pointer();
        auto v_rho_ab = vals["V_RHO_A_RHO_B"]->pointer();
        auto v_rho_bb = vals["V_RHO_B_RHO_B"]->pointer();
        size_t coll_funcs = pworker->basis_value("PHI")->ncol();

        // ==> LSDA Contribution <== //

        for (int ml = 0; ml < nlocal; ml++) {
            std::fill(pHXX[ml], pHXX[ml] + nlocal, 0);
            std::fill(pHXY[ml], pHXY[ml] + nlocal, 0);
            std::fill(pHXZ[ml], pHXZ[ml] + nlocal, 0);
            std::fill(pHYX[ml], pHYX[ml] + nlocal, 0);
            std::fill(pHYY[ml], pHYY[ml] + nlocal, 0);
            std::fill(pHYZ[ml], pHYZ[ml] + nlocal, 0);
            std::fill(pHZX[ml], pHZX[ml] + nlocal, 0);
            std::fill(pHZY[ml], pHZY[ml] + nlocal, 0);
            std::fill(pHZZ[ml], pHZZ[ml] + nlocal, 0);
        }

        /*
         *                        mn  ∂ F
         *  H_mn <- 2 D_ab ɸ_a ɸ_b    ---
         *                            ∂ ρ
         */
        // T = ɸ D
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dap[0], max_functions, 0.0, Tap[0],
                max_functions);
        C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbp[0], max_functions, 0.0, Tbp[0],
                max_functions);
        for (int P = 0; P < npoints; P++) {
            std::fill(Uap[P], Uap[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], Tap[P], 1, Uap[P], 1);
                // Uap is not a typo: this intermediate is spin-summed.
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_b[P], Tbp[P], 1, Uap[P], 1);
            }
        }
        for (int ml = 0; ml < nlocal; ml++) {
            int A = primary_->function_to_center(function_map[ml]);
            double Txx = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_xx[0][ml], coll_funcs);
            double Txy = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_xy[0][ml], coll_funcs);
            double Txz = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_xz[0][ml], coll_funcs);
            double Tyy = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_yy[0][ml], coll_funcs);
            double Tyz = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_yz[0][ml], coll_funcs);
            double Tzz = C_DDOT(npoints, &Uap[0][ml], max_functions, &phi_zz[0][ml], coll_funcs);
            Hp[3 * A + 0][3 * A + 0] += Txx;
            Hp[3 * A + 0][3 * A + 1] += Txy;
            Hp[3 * A + 0][3 * A + 2] += Txz;
            Hp[3 * A + 1][3 * A + 0] += Txy;
            Hp[3 * A + 1][3 * A + 1] += Tyy;
            Hp[3 * A + 1][3 * A + 2] += Tyz;
            Hp[3 * A + 2][3 * A + 0] += Txz;
            Hp[3 * A + 2][3 * A + 1] += Tyz;
            Hp[3 * A + 2][3 * A + 2] += Tzz;
        }

        /*
         *                        m             n  ∂^2 F
         *  H_mn <- 4 D_ab ɸ_a ɸ_b  D_cd ɸ_c ɸ_d   ------
         *                                         ∂ ρ^2
         */

        for (int P = 0; P < npoints; P++) {
            std::fill(Uap[P], Uap[P] + nlocal, 0.0);
            std::fill(Ubp[P], Ubp[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 4.0 * w[P] * v_rho_aa[P], Tap[P], 1, Uap[P], 1);
                C_DAXPY(nlocal, 4.0 * w[P] * v_rho_ab[P], Tbp[P], 1, Uap[P], 1);
                C_DAXPY(nlocal, 4.0 * w[P] * v_rho_ab[P], Tap[P], 1, Ubp[P], 1);
                C_DAXPY(nlocal, 4.0 * w[P] * v_rho_bb[P], Tbp[P], 1, Ubp[P], 1);
            }
        }
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                pTx2a[P][ml] = Tap[P][ml] * phi_x[P][ml];
                pTy2a[P][ml] = Tap[P][ml] * phi_y[P][ml];
                pTz2a[P][ml] = Tap[P][ml] * phi_z[P][ml];
                pTx2b[P][ml] = Tbp[P][ml] * phi_x[P][ml];
                pTy2b[P][ml] = Tbp[P][ml] * phi_y[P][ml];
                pTz2b[P][ml] = Tbp[P][ml] * phi_z[P][ml];
            }
        }

        // x derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tap[P][ml] = Uap[P][ml] * phi_x[P][ml];
                Tbp[P][ml] = Ubp[P][ml] * phi_x[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTx2a[0], max_functions, 1.0, pHXX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTy2a[0], max_functions, 1.0, pHXY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTz2a[0], max_functions, 1.0, pHXZ[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTx2b[0], max_functions, 1.0, pHXX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTy2b[0], max_functions, 1.0, pHXY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTz2b[0], max_functions, 1.0, pHXZ[0], max_functions);

        // y derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tap[P][ml] = Uap[P][ml] * phi_y[P][ml];
                Tbp[P][ml] = Ubp[P][ml] * phi_y[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTx2a[0], max_functions, 1.0, pHYX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTy2a[0], max_functions, 1.0, pHYY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTz2a[0], max_functions, 1.0, pHYZ[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTx2b[0], max_functions, 1.0, pHYX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTy2b[0], max_functions, 1.0, pHYY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTz2b[0], max_functions, 1.0, pHYZ[0], max_functions);

        // z derivatives
        for (int P = 0; P < npoints; P++) {
            for (int ml = 0; ml < nlocal; ml++) {
                Tap[P][ml] = Uap[P][ml] * phi_z[P][ml];
                Tbp[P][ml] = Ubp[P][ml] * phi_z[P][ml];
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTx2a[0], max_functions, 1.0, pHZX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTy2a[0], max_functions, 1.0, pHZY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tap[0], coll_funcs, pTz2a[0], max_functions, 1.0, pHZZ[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTx2b[0], max_functions, 1.0, pHZX[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTy2b[0], max_functions, 1.0, pHZY[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, Tbp[0], coll_funcs, pTz2b[0], max_functions, 1.0, pHZZ[0], max_functions);

        /*
         *                    m    n  ∂ F
         *  H_mn <- 2 D_ab ɸ_a  ɸ_b   ---
         *                            ∂ ρ
         */
        // x derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Uap[P], Uap[P] + nlocal, 0.0);
            std::fill(Ubp[P], Ubp[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_x[P], 1, Uap[P], 1);
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_b[P], phi_x[P], 1, Ubp[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Uap[0], max_functions, 0.0, pTx2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Uap[0], max_functions, 0.0, pTy2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Uap[0], max_functions, 0.0, pTz2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Ubp[0], max_functions, 0.0, pTx2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Ubp[0], max_functions, 0.0, pTy2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Ubp[0], max_functions, 0.0, pTz2b[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double Da = Dap[ml][nl];
                double Db = Dbp[ml][nl];
                pHXX[ml][nl] += pTx2a[ml][nl] * Da + pTx2b[ml][nl] * Db;
                pHYX[ml][nl] += pTy2a[ml][nl] * Da + pTy2b[ml][nl] * Db;
                pHZX[ml][nl] += pTz2a[ml][nl] * Da + pTz2b[ml][nl] * Db;
            }
        }

        // y derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Uap[P], Uap[P] + nlocal, 0.0);
            std::fill(Ubp[P], Ubp[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_y[P], 1, Uap[P], 1);
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_b[P], phi_y[P], 1, Ubp[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Uap[0], max_functions, 0.0, pTx2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Uap[0], max_functions, 0.0, pTy2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Uap[0], max_functions, 0.0, pTz2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Ubp[0], max_functions, 0.0, pTx2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Ubp[0], max_functions, 0.0, pTy2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Ubp[0], max_functions, 0.0, pTz2b[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double Da = Dap[ml][nl];
                double Db = Dbp[ml][nl];
                pHXY[ml][nl] += pTx2a[ml][nl] * Da + pTx2b[ml][nl] * Db;
                pHYY[ml][nl] += pTy2a[ml][nl] * Da + pTy2b[ml][nl] * Db;
                pHZY[ml][nl] += pTz2a[ml][nl] * Da + pTz2b[ml][nl] * Db;
            }
        }

        // z derivatives
        for (int P = 0; P < npoints; P++) {
            std::fill(Uap[P], Uap[P] + nlocal, 0.0);
            std::fill(Ubp[P], Ubp[P] + nlocal, 0.0);
            if (std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_) {
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_a[P], phi_z[P], 1, Uap[P], 1);
                C_DAXPY(nlocal, 2.0 * w[P] * v_rho_b[P], phi_z[P], 1, Ubp[P], 1);
            }
        }
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Uap[0], max_functions, 0.0, pTx2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Uap[0], max_functions, 0.0, pTy2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Uap[0], max_functions, 0.0, pTz2a[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_x[0], coll_funcs, Ubp[0], max_functions, 0.0, pTx2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_y[0], coll_funcs, Ubp[0], max_functions, 0.0, pTy2b[0], max_functions);
        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, phi_z[0], coll_funcs, Ubp[0], max_functions, 0.0, pTz2b[0], max_functions);
        for (int ml = 0; ml < nlocal; ml++) {
            for (int nl = 0; nl < nlocal; nl++) {
                double Da = Dap[ml][nl];
                double Db = Dbp[ml][nl];
                pHXZ[ml][nl] += pTx2a[ml][nl] * Da + pTx2b[ml][nl] * Db;
                pHYZ[ml][nl] += pTy2a[ml][nl] * Da + pTy2b[ml][nl] * Db;
                pHZZ[ml][nl] += pTz2a[ml][nl] * Da + pTz2b[ml][nl] * Db;
            }
        }

        // ==> GGA and meta-GGA contributions <== //
        //
        // Everything below enters at FULL weight: the final
        // hermitivitize() averages H and H^T, so symmetric terms appear
        // identically on both sides and each transpose-pair member is
        // assembled twice.
        //
        // Conventions are pure math per spin channel (Dap/Dbp are the
        // actual spin density matrices); the generated regions come from
        // the libxckernel spin geometric operator.
        if (ansatz >= 1) {
            bool is_meta = (ansatz >= 2);
            double** phi_i[3] = {phi_x, phi_y, phi_z};
            double** phi_hess[6] = {phi_xx, phi_xy, phi_xz, phi_yy, phi_yz, phi_zz};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            // packed third derivatives (xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz)
            static const char* keys3[10] = {"PHI_XXX", "PHI_XXY", "PHI_XXZ", "PHI_XYY", "PHI_XYZ",
                                            "PHI_XZZ", "PHI_YYY", "PHI_YYZ", "PHI_YZZ", "PHI_ZZZ"};
            double** phi_3[10];
            for (int k = 0; k < 10; k++) phi_3[k] = pworker->basis_value(keys3[k])->pointer();
            static const int t3_addr[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}},
                                                 {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}},
                                                 {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};

            double* rho_ag[3];
            double* rho_bg[3];
            rho_ag[0] = pworker->point_value("RHO_AX")->pointer();
            rho_ag[1] = pworker->point_value("RHO_AY")->pointer();
            rho_ag[2] = pworker->point_value("RHO_AZ")->pointer();
            rho_bg[0] = pworker->point_value("RHO_BX")->pointer();
            rho_bg[1] = pworker->point_value("RHO_BY")->pointer();
            rho_bg[2] = pworker->point_value("RHO_BZ")->pointer();
            auto v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
            auto v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
            auto v_gamma_bb = vals["V_GAMMA_BB"]->pointer();
            auto v2_rho_a_gamma_aa = vals["V_RHO_A_GAMMA_AA"]->pointer();
            auto v2_rho_a_gamma_ab = vals["V_RHO_A_GAMMA_AB"]->pointer();
            auto v2_rho_a_gamma_bb = vals["V_RHO_A_GAMMA_BB"]->pointer();
            auto v2_rho_b_gamma_aa = vals["V_RHO_B_GAMMA_AA"]->pointer();
            auto v2_rho_b_gamma_ab = vals["V_RHO_B_GAMMA_AB"]->pointer();
            auto v2_rho_b_gamma_bb = vals["V_RHO_B_GAMMA_BB"]->pointer();
            auto v2_gamma_aa_gamma_aa = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
            auto v2_gamma_aa_gamma_ab = vals["V_GAMMA_AA_GAMMA_AB"]->pointer();
            auto v2_gamma_aa_gamma_bb = vals["V_GAMMA_AA_GAMMA_BB"]->pointer();
            auto v2_gamma_ab_gamma_ab = vals["V_GAMMA_AB_GAMMA_AB"]->pointer();
            auto v2_gamma_ab_gamma_bb = vals["V_GAMMA_AB_GAMMA_BB"]->pointer();
            auto v2_gamma_bb_gamma_bb = vals["V_GAMMA_BB_GAMMA_BB"]->pointer();
            double* v_tau_a = nullptr;
            double* v_tau_b = nullptr;
            double* v2_rho_a_tau_a = nullptr;
            double* v2_rho_a_tau_b = nullptr;
            double* v2_rho_b_tau_a = nullptr;
            double* v2_rho_b_tau_b = nullptr;
            double* v2_gamma_aa_tau_a = nullptr;
            double* v2_gamma_aa_tau_b = nullptr;
            double* v2_gamma_ab_tau_a = nullptr;
            double* v2_gamma_ab_tau_b = nullptr;
            double* v2_gamma_bb_tau_a = nullptr;
            double* v2_gamma_bb_tau_b = nullptr;
            double* v2_tau_a_tau_a = nullptr;
            double* v2_tau_a_tau_b = nullptr;
            double* v2_tau_b_tau_b = nullptr;
            if (is_meta) {
                v_tau_a = vals["V_TAU_A"]->pointer();
                v_tau_b = vals["V_TAU_B"]->pointer();
                v2_rho_a_tau_a = vals["V_RHO_A_TAU_A"]->pointer();
                v2_rho_a_tau_b = vals["V_RHO_A_TAU_B"]->pointer();
                v2_rho_b_tau_a = vals["V_RHO_B_TAU_A"]->pointer();
                v2_rho_b_tau_b = vals["V_RHO_B_TAU_B"]->pointer();
                v2_gamma_aa_tau_a = vals["V_GAMMA_AA_TAU_A"]->pointer();
                v2_gamma_aa_tau_b = vals["V_GAMMA_AA_TAU_B"]->pointer();
                v2_gamma_ab_tau_a = vals["V_GAMMA_AB_TAU_A"]->pointer();
                v2_gamma_ab_tau_b = vals["V_GAMMA_AB_TAU_B"]->pointer();
                v2_gamma_bb_tau_a = vals["V_GAMMA_BB_TAU_A"]->pointer();
                v2_gamma_bb_tau_b = vals["V_GAMMA_BB_TAU_B"]->pointer();
                v2_tau_a_tau_a = vals["V_TAU_A_TAU_A"]->pointer();
                v2_tau_a_tau_b = vals["V_TAU_A_TAU_B"]->pointer();
                v2_tau_b_tau_b = vals["V_TAU_B_TAU_B"]->pointer();
            }

            // density-contracted collocations per spin
            auto U0a_mat(Ua_local->clone());
            auto U0b_mat(Ua_local->clone());
            auto U0a = U0a_mat->pointer();
            auto U0b = U0b_mat->pointer();
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dap[0], max_functions, 0.0, U0a[0],
                    max_functions);
            C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Dbp[0], max_functions, 0.0, U0b[0],
                    max_functions);
            std::vector<SharedMatrix> Ui_mat;
            double** Uia[3];
            double** Uib[3];
            for (int i = 0; i < 3; i++) {
                Ui_mat.push_back(Ua_local->clone());
                Uia[i] = Ui_mat[2 * i]->pointer();
                Ui_mat.push_back(Ua_local->clone());
                Uib[i] = Ui_mat[2 * i + 1]->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dap[0], max_functions, 0.0,
                        Uia[i][0], max_functions);
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Dbp[0], max_functions, 0.0,
                        Uib[i][0], max_functions);
            }

            // per-function field-derivative rows and work arrays
            std::vector<SharedMatrix> F_mat;
            double **F_ra[3], **F_rb[3], **F_saa[3], **F_sab[3], **F_sbb[3], **F_ta[3], **F_tb[3];
            for (int xd = 0; xd < 3; xd++) {
                for (int j = 0; j < 7; j++) F_mat.push_back(Ua_local->clone());
                F_ra[xd] = F_mat[7 * xd + 0]->pointer();
                F_rb[xd] = F_mat[7 * xd + 1]->pointer();
                F_saa[xd] = F_mat[7 * xd + 2]->pointer();
                F_sab[xd] = F_mat[7 * xd + 3]->pointer();
                F_sbb[xd] = F_mat[7 * xd + 4]->pointer();
                F_ta[xd] = F_mat[7 * xd + 5]->pointer();
                F_tb[xd] = F_mat[7 * xd + 6]->pointer();
            }
            std::vector<SharedMatrix> G_mat;
            double **Ga[9], **Gb[9];
            for (int k = 0; k < 9; k++) {
                G_mat.push_back(Ua_local->clone());
                Ga[k] = G_mat[k]->pointer();
            }
            for (int k = 0; k < 9; k++) {
                G_mat.push_back(Ua_local->clone());
                Gb[k] = G_mat[9 + k]->pointer();
            }
            auto WL_mat(Ua_local->clone());
            auto WL = WL_mat->pointer();
            auto WR_mat(Ua_local->clone());
            auto WR = WR_mat->pointer();
            auto WT_mat(pworker->D_scratch()[0]->clone());
            auto WT = WT_mat->pointer();

            for (int xd = 0; xd < 3; xd++) {
                for (int P = 0; P < npoints; P++) {
                    bool live = std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_;
                    for (int ml = 0; ml < nlocal; ml++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian_spin(mgga_tau) rows] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double f_ra = -2.0 * U0a[P][ml] * phi_i[xd][P][ml];
                        double f_rb = -2.0 * U0b[P][ml] * phi_i[xd][P][ml];
                        double f_saa = 0.0, f_sab = 0.0, f_sbb = 0.0;
                        double f_ta = 0.0, f_tb = 0.0;
                        for (int i = 0; i < 3; i++) {
                            double g_a = -2.0 * U0a[P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -2.0 * Uia[i][P][ml] * phi_i[xd][P][ml];
                            double g_b = -2.0 * U0b[P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -2.0 * Uib[i][P][ml] * phi_i[xd][P][ml];
                            Ga[3 * xd + i][P][ml] = live ? g_a : 0.0;
                            Gb[3 * xd + i][P][ml] = live ? g_b : 0.0;
                            f_saa += 2.0 * g_a * rho_ag[i][P];
                            f_sab += 1.0 * g_a * rho_bg[i][P] +1.0 * g_b * rho_ag[i][P];
                            f_sbb += 2.0 * g_b * rho_bg[i][P];
                            if (is_meta) f_ta += -1.0 * Uia[i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                            if (is_meta) f_tb += -1.0 * Uib[i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                        }
                        F_ra[xd][P][ml] = live ? f_ra : 0.0;
                        F_rb[xd][P][ml] = live ? f_rb : 0.0;
                        F_saa[xd][P][ml] = live ? f_saa : 0.0;
                        F_sab[xd][P][ml] = live ? f_sab : 0.0;
                        F_sbb[xd][P][ml] = live ? f_sbb : 0.0;
                        F_ta[xd][P][ml] = live ? f_ta : 0.0;
                        F_tb[xd][P][ml] = live ? f_tb : 0.0;
                    }
                }
            }

            double** pH[3][3] = {{pHXX, pHXY, pHXZ}, {pHYX, pHYY, pHYZ}, {pHZX, pHZY, pHZZ}};

            for (int xd = 0; xd < 3; xd++) {
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian_spin(mgga_tau) class I] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                // class I, right row F_ra
                for (int P = 0; P < npoints; P++) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        double l = 0.0;
                        if (ansatz >= 1) l += v2_rho_a_gamma_aa[P] * F_saa[xd][P][ml] + v2_rho_a_gamma_ab[P] * F_sab[xd][P][ml] + v2_rho_a_gamma_bb[P] * F_sbb[xd][P][ml];
                        if (ansatz >= 2) l += 2.0 * v2_rho_a_tau_a[P] * F_ta[xd][P][ml] + 2.0 * v2_rho_a_tau_b[P] * F_tb[xd][P][ml];
                        WL[P][ml] = w[P] * l;
                    }
                }
                for (int yd = 0; yd < 3; yd++) {
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_ra[yd][0],
                            max_functions, 1.0, pH[xd][yd][0], max_functions);
                }
                // class I, right row F_rb
                for (int P = 0; P < npoints; P++) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        double l = 0.0;
                        if (ansatz >= 1) l += v2_rho_b_gamma_aa[P] * F_saa[xd][P][ml] + v2_rho_b_gamma_ab[P] * F_sab[xd][P][ml] + v2_rho_b_gamma_bb[P] * F_sbb[xd][P][ml];
                        if (ansatz >= 2) l += 2.0 * v2_rho_b_tau_a[P] * F_ta[xd][P][ml] + 2.0 * v2_rho_b_tau_b[P] * F_tb[xd][P][ml];
                        WL[P][ml] = w[P] * l;
                    }
                }
                for (int yd = 0; yd < 3; yd++) {
                    C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_rb[yd][0],
                            max_functions, 1.0, pH[xd][yd][0], max_functions);
                }
                // class I, right row F_saa
                if (ansatz >= 1) {
                    for (int P = 0; P < npoints; P++) {
                        for (int ml = 0; ml < nlocal; ml++) {
                            double l = v2_rho_a_gamma_aa[P] * F_ra[xd][P][ml] + v2_rho_b_gamma_aa[P] * F_rb[xd][P][ml] + v2_gamma_aa_gamma_aa[P] * F_saa[xd][P][ml] + v2_gamma_aa_gamma_ab[P] * F_sab[xd][P][ml] + v2_gamma_aa_gamma_bb[P] * F_sbb[xd][P][ml];
                            if (ansatz >= 2) l += 2.0 * v2_gamma_aa_tau_a[P] * F_ta[xd][P][ml] + 2.0 * v2_gamma_aa_tau_b[P] * F_tb[xd][P][ml];
                            WL[P][ml] = w[P] * l;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_saa[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }
                // class I, right row F_sab
                if (ansatz >= 1) {
                    for (int P = 0; P < npoints; P++) {
                        for (int ml = 0; ml < nlocal; ml++) {
                            double l = v2_rho_a_gamma_ab[P] * F_ra[xd][P][ml] + v2_rho_b_gamma_ab[P] * F_rb[xd][P][ml] + v2_gamma_aa_gamma_ab[P] * F_saa[xd][P][ml] + v2_gamma_ab_gamma_ab[P] * F_sab[xd][P][ml] + v2_gamma_ab_gamma_bb[P] * F_sbb[xd][P][ml];
                            if (ansatz >= 2) l += 2.0 * v2_gamma_ab_tau_a[P] * F_ta[xd][P][ml] + 2.0 * v2_gamma_ab_tau_b[P] * F_tb[xd][P][ml];
                            WL[P][ml] = w[P] * l;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_sab[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }
                // class I, right row F_sbb
                if (ansatz >= 1) {
                    for (int P = 0; P < npoints; P++) {
                        for (int ml = 0; ml < nlocal; ml++) {
                            double l = v2_rho_a_gamma_bb[P] * F_ra[xd][P][ml] + v2_rho_b_gamma_bb[P] * F_rb[xd][P][ml] + v2_gamma_aa_gamma_bb[P] * F_saa[xd][P][ml] + v2_gamma_ab_gamma_bb[P] * F_sab[xd][P][ml] + v2_gamma_bb_gamma_bb[P] * F_sbb[xd][P][ml];
                            if (ansatz >= 2) l += 2.0 * v2_gamma_bb_tau_a[P] * F_ta[xd][P][ml] + 2.0 * v2_gamma_bb_tau_b[P] * F_tb[xd][P][ml];
                            WL[P][ml] = w[P] * l;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_sbb[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }
                // class I, right row F_ta
                if (ansatz >= 2) {
                    for (int P = 0; P < npoints; P++) {
                        for (int ml = 0; ml < nlocal; ml++) {
                            double l = 2.0 * v2_rho_a_tau_a[P] * F_ra[xd][P][ml] + 2.0 * v2_rho_b_tau_a[P] * F_rb[xd][P][ml] + 2.0 * v2_gamma_aa_tau_a[P] * F_saa[xd][P][ml] + 2.0 * v2_gamma_ab_tau_a[P] * F_sab[xd][P][ml] + 2.0 * v2_gamma_bb_tau_a[P] * F_sbb[xd][P][ml] + 4.0 * v2_tau_a_tau_a[P] * F_ta[xd][P][ml] + 4.0 * v2_tau_a_tau_b[P] * F_tb[xd][P][ml];
                            WL[P][ml] = w[P] * l;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_ta[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }
                // class I, right row F_tb
                if (ansatz >= 2) {
                    for (int P = 0; P < npoints; P++) {
                        for (int ml = 0; ml < nlocal; ml++) {
                            double l = 2.0 * v2_rho_a_tau_b[P] * F_ra[xd][P][ml] + 2.0 * v2_rho_b_tau_b[P] * F_rb[xd][P][ml] + 2.0 * v2_gamma_aa_tau_b[P] * F_saa[xd][P][ml] + 2.0 * v2_gamma_ab_tau_b[P] * F_sab[xd][P][ml] + 2.0 * v2_gamma_bb_tau_b[P] * F_sbb[xd][P][ml] + 4.0 * v2_tau_a_tau_b[P] * F_ta[xd][P][ml] + 4.0 * v2_tau_b_tau_b[P] * F_tb[xd][P][ml];
                            WL[P][ml] = w[P] * l;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, F_tb[yd][0],
                                max_functions, 1.0, pH[xd][yd][0], max_functions);
                    }
                }
                // vsigma gradient cross, per right G channel
                if (ansatz >= 1) {
                    for (int i = 0; i < 3; i++) {
                        for (int P = 0; P < npoints; P++) {
                            for (int ml = 0; ml < nlocal; ml++) {
                                WL[P][ml] = 2.0 * w[P] * Ga[3 * xd + i][P][ml] * v_gamma_aa[P] +1.0 * w[P] * Gb[3 * xd + i][P][ml] * v_gamma_ab[P];
                                WR[P][ml] = 1.0 * w[P] * Ga[3 * xd + i][P][ml] * v_gamma_ab[P] +2.0 * w[P] * Gb[3 * xd + i][P][ml] * v_gamma_bb[P];
                            }
                        }
                        for (int yd = 0; yd < 3; yd++) {
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, Ga[3 * yd + i][0],
                                    max_functions, 1.0, pH[xd][yd][0], max_functions);
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WR[0], max_functions, Gb[3 * yd + i][0],
                                    max_functions, 1.0, pH[xd][yd][0], max_functions);
                        }
                    }
                }
                // ==> END GENERATED CODE <==
                // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian_spin(mgga_tau) class II] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                if (ansatz >= 1) {
                    for (int P = 0; P < npoints; P++) {
                        bool live = std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_;
                        for (int ml = 0; ml < nlocal; ml++) {
                            double acc_a = 0.0, acc_b = 0.0;
                            if (live) {
                                for (int i = 0; i < 3; i++) {
                                    acc_a += 8.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * rho_ag[i][P] * v_gamma_aa[P] +4.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * rho_bg[i][P] * v_gamma_ab[P];
                                    acc_b += 4.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * rho_ag[i][P] * v_gamma_ab[P] +8.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * rho_bg[i][P] * v_gamma_bb[P];
                                }
                            }
                            WL[P][ml] = acc_a;
                            WR[P][ml] = acc_b;
                        }
                    }
                    for (int yd = 0; yd < 3; yd++) {
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions, phi_i[yd][0], coll_funcs,
                                0.0, WT[0], max_functions);
                        for (int ml = 0; ml < nlocal; ml++)
                            for (int nl = 0; nl < nlocal; nl++) pH[xd][yd][ml][nl] += WT[ml][nl] * Dap[ml][nl];
                        C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WR[0], max_functions, phi_i[yd][0], coll_funcs,
                                0.0, WT[0], max_functions);
                        for (int ml = 0; ml < nlocal; ml++)
                            for (int nl = 0; nl < nlocal; nl++) pH[xd][yd][ml][nl] += WT[ml][nl] * Dbp[ml][nl];
                    }
                }
                // tau two-center seed (symmetric, full weight)
                if (is_meta) {
                    for (int i = 0; i < 3; i++) {
                        for (int P = 0; P < npoints; P++) {
                            bool live = std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_;
                            for (int ml = 0; ml < nlocal; ml++) {
                                WL[P][ml] = live ? 2.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * v_tau_a[P] : 0.0;
                                WR[P][ml] = live ? 2.0 * w[P] * phi_hess[hess_addr[xd][i]][P][ml] * v_tau_b[P] : 0.0;
                            }
                        }
                        for (int yd = 0; yd < 3; yd++) {
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WL[0], max_functions,
                                    phi_hess[hess_addr[yd][i]][0], coll_funcs, 0.0, WT[0], max_functions);
                            for (int ml = 0; ml < nlocal; ml++)
                                for (int nl = 0; nl < nlocal; nl++) pH[xd][yd][ml][nl] += WT[ml][nl] * Dap[ml][nl];
                            C_DGEMM('T', 'N', nlocal, nlocal, npoints, 1.0, WR[0], max_functions,
                                    phi_hess[hess_addr[yd][i]][0], coll_funcs, 0.0, WT[0], max_functions);
                            for (int ml = 0; ml < nlocal; ml++)
                                for (int nl = 0; nl < nlocal; nl++) pH[xd][yd][ml][nl] += WT[ml][nl] * Dbp[ml][nl];
                        }
                    }
                }
                // ==> END GENERATED CODE <==
            }

            // one-center seeds (both displacements on the same function),
            // scattered to the (A, A) diagonal blocks
            for (int xd = 0; xd < 3; xd++) {
                for (int yd = xd; yd < 3; yd++) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        double t = 0.0;
                        for (int P = 0; P < npoints; P++) {
                            if (std::fabs(rho_a[P]) + std::fabs(rho_b[P]) <= v2_rho_cutoff_) continue;
                            // ==> BEGIN GENERATED CODE [xckernel psi4backend: geometric_hessian_spin(mgga_tau) class III] <==
                            // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                            for (int i = 0; i < 3; i++) {
                                t += 4.0 * w[P] * U0a[P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * rho_ag[i][P] * v_gamma_aa[P] +2.0 * w[P] * U0a[P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * rho_bg[i][P] * v_gamma_ab[P] +4.0 * w[P] * Uia[i][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_ag[i][P] * v_gamma_aa[P] +2.0 * w[P] * Uia[i][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_bg[i][P] * v_gamma_ab[P];
                                t += 2.0 * w[P] * U0b[P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * rho_ag[i][P] * v_gamma_ab[P] +4.0 * w[P] * U0b[P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * rho_bg[i][P] * v_gamma_bb[P] +2.0 * w[P] * Uib[i][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_ag[i][P] * v_gamma_ab[P] +4.0 * w[P] * Uib[i][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_bg[i][P] * v_gamma_bb[P];
                                if (is_meta) t += 2.0 * w[P] * Uia[i][P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * v_tau_a[P] + 2.0 * w[P] * Uib[i][P][ml] * phi_3[t3_addr[xd][yd][i]][P][ml] * v_tau_b[P];
                            }
                            // ==> END GENERATED CODE <==
                        }
                        int A = primary_->function_to_center(function_map[ml]);
                        Hp[3 * A + xd][3 * A + yd] += t;
                        if (yd != xd) Hp[3 * A + yd][3 * A + xd] += t;
                    }
                }
            }
        }

        // ==> Quadrature response classes (DFT_GRID_RESPONSE) <== //
        //
        // Same decomposition as the RKS block, per spin channel, at the UV
        // weights (hermitivitize-only host: symmetric classes at FULL
        // weight, transpose-pair members TWICE).
        if (grid_response_) {
            int Ag = block->parent_atom();  // throws for non-atomic blocking
            auto e_den = vals["V"]->pointer();
            bool is_meta = (ansatz >= 2);
            double** phi_i[3] = {phi_x, phi_y, phi_z};
            double** phi_hess[6] = {phi_xx, phi_xy, phi_xz, phi_yy, phi_yz, phi_zz};
            int hess_addr[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
            static const char* keys3r[10] = {"PHI_XXX", "PHI_XXY", "PHI_XXZ", "PHI_XYY", "PHI_XYZ",
                                             "PHI_XZZ", "PHI_YYY", "PHI_YYZ", "PHI_YZZ", "PHI_ZZZ"};
            static const int t3_addr[3][3][3] = {{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}},
                                                 {{1, 3, 4}, {3, 6, 7}, {4, 7, 8}},
                                                 {{2, 4, 5}, {4, 7, 8}, {5, 8, 9}}};
            double** phi_3[10] = {nullptr, nullptr, nullptr, nullptr, nullptr,
                                  nullptr, nullptr, nullptr, nullptr, nullptr};
            double* rho_sg[2][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
            double* v_gamma_aa = nullptr;
            double* v_gamma_ab = nullptr;
            double* v_gamma_bb = nullptr;
            double* v2_rag[3] = {nullptr, nullptr, nullptr};   // v2_rho_a_gamma_{aa,ab,bb}
            double* v2_rbg[3] = {nullptr, nullptr, nullptr};
            double* v2_gg[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};  // upper triangle
            double* v_tau_sp[2] = {nullptr, nullptr};
            double* v2_rt[2][2] = {{nullptr, nullptr}, {nullptr, nullptr}};   // [rho spin][tau spin]
            double* v2_gt[3][2] = {{nullptr, nullptr}, {nullptr, nullptr}, {nullptr, nullptr}};
            double* v2_tt[3] = {nullptr, nullptr, nullptr};
            if (ansatz >= 1) {
                for (int k = 0; k < 10; k++) phi_3[k] = pworker->basis_value(keys3r[k])->pointer();
                rho_sg[0][0] = pworker->point_value("RHO_AX")->pointer();
                rho_sg[0][1] = pworker->point_value("RHO_AY")->pointer();
                rho_sg[0][2] = pworker->point_value("RHO_AZ")->pointer();
                rho_sg[1][0] = pworker->point_value("RHO_BX")->pointer();
                rho_sg[1][1] = pworker->point_value("RHO_BY")->pointer();
                rho_sg[1][2] = pworker->point_value("RHO_BZ")->pointer();
                v_gamma_aa = vals["V_GAMMA_AA"]->pointer();
                v_gamma_ab = vals["V_GAMMA_AB"]->pointer();
                v_gamma_bb = vals["V_GAMMA_BB"]->pointer();
                v2_rag[0] = vals["V_RHO_A_GAMMA_AA"]->pointer();
                v2_rag[1] = vals["V_RHO_A_GAMMA_AB"]->pointer();
                v2_rag[2] = vals["V_RHO_A_GAMMA_BB"]->pointer();
                v2_rbg[0] = vals["V_RHO_B_GAMMA_AA"]->pointer();
                v2_rbg[1] = vals["V_RHO_B_GAMMA_AB"]->pointer();
                v2_rbg[2] = vals["V_RHO_B_GAMMA_BB"]->pointer();
                v2_gg[0] = vals["V_GAMMA_AA_GAMMA_AA"]->pointer();
                v2_gg[1] = vals["V_GAMMA_AA_GAMMA_AB"]->pointer();
                v2_gg[2] = vals["V_GAMMA_AA_GAMMA_BB"]->pointer();
                v2_gg[3] = vals["V_GAMMA_AB_GAMMA_AB"]->pointer();
                v2_gg[4] = vals["V_GAMMA_AB_GAMMA_BB"]->pointer();
                v2_gg[5] = vals["V_GAMMA_BB_GAMMA_BB"]->pointer();
                if (is_meta) {
                    v_tau_sp[0] = vals["V_TAU_A"]->pointer();
                    v_tau_sp[1] = vals["V_TAU_B"]->pointer();
                    v2_rt[0][0] = vals["V_RHO_A_TAU_A"]->pointer();
                    v2_rt[0][1] = vals["V_RHO_A_TAU_B"]->pointer();
                    v2_rt[1][0] = vals["V_RHO_B_TAU_A"]->pointer();
                    v2_rt[1][1] = vals["V_RHO_B_TAU_B"]->pointer();
                    v2_gt[0][0] = vals["V_GAMMA_AA_TAU_A"]->pointer();
                    v2_gt[0][1] = vals["V_GAMMA_AA_TAU_B"]->pointer();
                    v2_gt[1][0] = vals["V_GAMMA_AB_TAU_A"]->pointer();
                    v2_gt[1][1] = vals["V_GAMMA_AB_TAU_B"]->pointer();
                    v2_gt[2][0] = vals["V_GAMMA_BB_TAU_A"]->pointer();
                    v2_gt[2][1] = vals["V_GAMMA_BB_TAU_B"]->pointer();
                    v2_tt[0] = vals["V_TAU_A_TAU_A"]->pointer();
                    v2_tt[1] = vals["V_TAU_A_TAU_B"]->pointer();
                    v2_tt[2] = vals["V_TAU_B_TAU_B"]->pointer();
                }
            }

            // density-contracted collocations, through second derivatives
            double** Ds[2] = {Dap, Dbp};
            std::vector<SharedMatrix> Umat;
            double** U0s[2];
            double** Uis[2][3];
            double** Uhs[2][6];
            for (int sp = 0; sp < 2; sp++) {
                Umat.push_back(Ua_local->clone());
                U0s[sp] = Umat.back()->pointer();
                C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi[0], coll_funcs, Ds[sp][0], max_functions, 0.0,
                        U0s[sp][0], max_functions);
                for (int i = 0; i < 3; i++) {
                    Umat.push_back(Ua_local->clone());
                    Uis[sp][i] = Umat.back()->pointer();
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_i[i][0], coll_funcs, Ds[sp][0],
                            max_functions, 0.0, Uis[sp][i][0], max_functions);
                }
                for (int k = 0; k < 6; k++) {
                    Umat.push_back(Ua_local->clone());
                    Uhs[sp][k] = Umat.back()->pointer();
                    C_DGEMM('N', 'N', npoints, nlocal, nlocal, 1.0, phi_hess[k][0], coll_funcs, Ds[sp][0],
                            max_functions, 0.0, Uhs[sp][k][0], max_functions);
                }
            }

            // W2: sum_g d2w e at full weight
            auto escal = std::make_shared<Vector>("escal", npoints);
            for (int P = 0; P < npoints; P++) escal->set(P, e_den[P]);
            auto Hw2 = std::make_shared<Matrix>("d2w e", 3 * natom, 3 * natom);
            grid_->compute_weight_hessian(block, escal, Hw2);
            auto Hw2p = Hw2->pointer();
            for (int k = 0; k < 3 * natom; k++) {
                for (int l = 0; l < 3 * natom; l++) Hp[k][l] += Hw2p[k][l];
            }

            auto dw_mat = std::make_shared<Matrix>("dw", 3 * natom, max_points);
            grid_->compute_weight_gradient(block, dw_mat);
            auto dwp = dw_mat->pointer();
            auto DeT_mat = std::make_shared<Matrix>("de tot", 3 * natom, max_points);
            auto DeT = DeT_mat->pointer();
            DeT_mat->zero();

            for (int P = 0; P < npoints; P++) {
                bool live = std::fabs(rho_a[P]) + std::fabs(rho_b[P]) > v2_rho_cutoff_;

                // plumbing: raw per-channel spatial collocation dots (TRUE
                // d rho and dd rho; dtau and ddtau are the plain per-channel
                // dots, with the tau-index Libxc halving folded into the
                // generated regions)
                double drho[2][3], ddrho[2][6], dtau[2][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
                static const int kx6[6] = {0, 0, 0, 1, 1, 2};
                static const int ky6[6] = {0, 1, 2, 1, 2, 2};
                for (int sp = 0; sp < 2; sp++) {
                    for (int k = 0; k < 6; k++)
                        ddrho[sp][k] = 2.0 * (C_DDOT(nlocal, Uis[sp][kx6[k]][P], 1, phi_i[ky6[k]][P], 1)
                                              + C_DDOT(nlocal, U0s[sp][P], 1, phi_hess[k][P], 1));
                    for (int d = 0; d < 3; d++) {
                        if (ansatz >= 1) {
                            drho[sp][d] = rho_sg[sp][d][P];
                            if (is_meta) {
                                double t = 0.0;
                                for (int i = 0; i < 3; i++)
                                    t += C_DDOT(nlocal, Uis[sp][i][P], 1, phi_hess[hess_addr[d][i]][P], 1);
                                dtau[sp][d] = t;
                            }
                        } else {
                            drho[sp][d] = 2.0 * C_DDOT(nlocal, U0s[sp][P], 1, phi_i[d][P], 1);
                        }
                    }
                }

                // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_gradient_spin(mgga_tau)] <==
                // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                double es[3];
                for (int d = 0; d < 3; d++) {
                    double de = 0.0;
                    de += drho[0][d] * v_rho_a[P];
                    de += drho[1][d] * v_rho_b[P];
                    if (ansatz >= 1) {
                        de += ddrho[0][hess_addr[d][0]] * rho_sg[1][0][P] * v_gamma_ab[P];
                        de += ddrho[0][hess_addr[d][1]] * rho_sg[1][1][P] * v_gamma_ab[P];
                        de += ddrho[0][hess_addr[d][2]] * rho_sg[1][2][P] * v_gamma_ab[P];
                        de += ddrho[1][hess_addr[d][0]] * rho_sg[0][0][P] * v_gamma_ab[P];
                        de += ddrho[1][hess_addr[d][1]] * rho_sg[0][1][P] * v_gamma_ab[P];
                        de += ddrho[1][hess_addr[d][2]] * rho_sg[0][2][P] * v_gamma_ab[P];
                        de += 2 * ddrho[0][hess_addr[d][0]] * rho_sg[0][0][P] * v_gamma_aa[P];
                        de += 2 * ddrho[0][hess_addr[d][1]] * rho_sg[0][1][P] * v_gamma_aa[P];
                        de += 2 * ddrho[0][hess_addr[d][2]] * rho_sg[0][2][P] * v_gamma_aa[P];
                        de += 2 * ddrho[1][hess_addr[d][0]] * rho_sg[1][0][P] * v_gamma_bb[P];
                        de += 2 * ddrho[1][hess_addr[d][1]] * rho_sg[1][1][P] * v_gamma_bb[P];
                        de += 2 * ddrho[1][hess_addr[d][2]] * rho_sg[1][2][P] * v_gamma_bb[P];
                    }
                    if (ansatz >= 2) {
                        de += 2 * dtau[0][d] * v_tau_sp[0][P];
                        de += 2 * dtau[1][d] * v_tau_sp[1][P];
                    }
                    es[d] = de;
                }
                // ==> END GENERATED CODE <==

                // basis derivative of e, scattered by center; de_tot column
                for (int k = 0; k < 3 * natom; k++) DeT[k][P] = 0.0;
                if (live) {
                    for (int ml = 0; ml < nlocal; ml++) {
                        int C = primary_->function_to_center(function_map[ml]);
                        for (int xd = 0; xd < 3; xd++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: basis rows of de: sum_K v_K F_K, spin(mgga_tau)] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double val = 0.0;
                        val += -2 * U0s[0][P][ml] * phi_i[xd][P][ml] * v_rho_a[P];
                        val += -2 * U0s[1][P][ml] * phi_i[xd][P][ml] * v_rho_b[P];
                        if (ansatz >= 1) {
                            double f_saa = 0.0, f_sab = 0.0, f_sbb = 0.0;
                            double f_ta = 0.0, f_tb = 0.0;
                            for (int i = 0; i < 3; i++) {
                                double g_a = -2.0 * U0s[0][P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -2.0 * Uis[0][i][P][ml] * phi_i[xd][P][ml];
                                double g_b = -2.0 * U0s[1][P][ml] * phi_hess[hess_addr[xd][i]][P][ml] -2.0 * Uis[1][i][P][ml] * phi_i[xd][P][ml];
                                f_saa += 2.0 * g_a * rho_sg[0][i][P];
                                f_sab += 1.0 * g_a * rho_sg[1][i][P] +1.0 * g_b * rho_sg[0][i][P];
                                f_sbb += 2.0 * g_b * rho_sg[1][i][P];
                                if (ansatz >= 2) f_ta += -1.0 * Uis[0][i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                                if (ansatz >= 2) f_tb += -1.0 * Uis[1][i][P][ml] * phi_hess[hess_addr[xd][i]][P][ml];
                            }
                            val += v_gamma_aa[P] * f_saa + v_gamma_ab[P] * f_sab + v_gamma_bb[P] * f_sbb;
                            if (ansatz >= 2) val += 2.0 * v_tau_sp[0][P] * f_ta + 2.0 * v_tau_sp[1][P] * f_tb;
                        }
                        // ==> END GENERATED CODE <==
                            DeT[3 * C + xd][P] += val;
                        }
                    }
                }
                for (int d = 0; d < 3; d++) DeT[3 * Ag + d][P] += es[d];

                if (!live) continue;

                // MM: second spatial derivative on the parent diagonal (full,
                // explicit mirror)
                for (int xd = 0; xd < 3; xd++) {
                    for (int yd = xd; yd < 3; yd++) {
                        double d3[2][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
                        double ddtau[2] = {0.0, 0.0};
                        if (ansatz >= 1) {
                            for (int sp = 0; sp < 2; sp++) {
                                for (int i = 0; i < 3; i++) {
                                    d3[sp][i] = 2.0 * (C_DDOT(nlocal, Uhs[sp][hess_addr[xd][yd]][P], 1, phi_i[i][P], 1)
                                                       + C_DDOT(nlocal, Uis[sp][yd][P], 1,
                                                                phi_hess[hess_addr[xd][i]][P], 1)
                                                       + C_DDOT(nlocal, Uis[sp][xd][P], 1,
                                                                phi_hess[hess_addr[yd][i]][P], 1)
                                                       + C_DDOT(nlocal, U0s[sp][P], 1,
                                                                phi_3[t3_addr[xd][yd][i]][P], 1));
                                    if (is_meta)
                                        ddtau[sp] += C_DDOT(nlocal, Uhs[sp][hess_addr[xd][i]][P], 1,
                                                            phi_hess[hess_addr[yd][i]][P], 1)
                                                     + C_DDOT(nlocal, Uis[sp][i][P], 1,
                                                              phi_3[t3_addr[xd][yd][i]][P], 1);
                                }
                            }
                        }
                    // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_energy_hessian_spin(mgga_tau)] <==
                    // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                    double dot_d2grad_rho_a_gh_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_d2grad_rho_a_gh_grad_rho_a = d3[0][0] * rho_sg[0][0][P] + d3[0][1] * rho_sg[0][1][P] + d3[0][2] * rho_sg[0][2][P];
                    double dot_d2grad_rho_a_gh_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_d2grad_rho_a_gh_grad_rho_b = d3[0][0] * rho_sg[1][0][P] + d3[0][1] * rho_sg[1][1][P] + d3[0][2] * rho_sg[1][2][P];
                    double dot_d2grad_rho_b_gh_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_d2grad_rho_b_gh_grad_rho_a = d3[1][0] * rho_sg[0][0][P] + d3[1][1] * rho_sg[0][1][P] + d3[1][2] * rho_sg[0][2][P];
                    double dot_d2grad_rho_b_gh_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_d2grad_rho_b_gh_grad_rho_b = d3[1][0] * rho_sg[1][0][P] + d3[1][1] * rho_sg[1][1][P] + d3[1][2] * rho_sg[1][2][P];
                    const double dot_dgrad_rho_a_g_dgrad_rho_a_h = ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][0]] + ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][1]] + ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][2]];
                    const double dot_dgrad_rho_a_g_dgrad_rho_b_h = ddrho[0][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][0]] + ddrho[0][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][1]] + ddrho[0][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][2]];
                    double dot_dgrad_rho_a_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_a = ddrho[0][hess_addr[xd][0]] * rho_sg[0][0][P] + ddrho[0][hess_addr[xd][1]] * rho_sg[0][1][P] + ddrho[0][hess_addr[xd][2]] * rho_sg[0][2][P];
                    double dot_dgrad_rho_a_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_g_grad_rho_b = ddrho[0][hess_addr[xd][0]] * rho_sg[1][0][P] + ddrho[0][hess_addr[xd][1]] * rho_sg[1][1][P] + ddrho[0][hess_addr[xd][2]] * rho_sg[1][2][P];
                    const double dot_dgrad_rho_a_h_dgrad_rho_b_g = ddrho[0][hess_addr[yd][0]] * ddrho[1][hess_addr[xd][0]] + ddrho[0][hess_addr[yd][1]] * ddrho[1][hess_addr[xd][1]] + ddrho[0][hess_addr[yd][2]] * ddrho[1][hess_addr[xd][2]];
                    double dot_dgrad_rho_a_h_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_h_grad_rho_a = ddrho[0][hess_addr[yd][0]] * rho_sg[0][0][P] + ddrho[0][hess_addr[yd][1]] * rho_sg[0][1][P] + ddrho[0][hess_addr[yd][2]] * rho_sg[0][2][P];
                    double dot_dgrad_rho_a_h_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_a_h_grad_rho_b = ddrho[0][hess_addr[yd][0]] * rho_sg[1][0][P] + ddrho[0][hess_addr[yd][1]] * rho_sg[1][1][P] + ddrho[0][hess_addr[yd][2]] * rho_sg[1][2][P];
                    const double dot_dgrad_rho_b_g_dgrad_rho_b_h = ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][0]] + ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][1]] + ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][2]];
                    double dot_dgrad_rho_b_g_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_a = ddrho[1][hess_addr[xd][0]] * rho_sg[0][0][P] + ddrho[1][hess_addr[xd][1]] * rho_sg[0][1][P] + ddrho[1][hess_addr[xd][2]] * rho_sg[0][2][P];
                    double dot_dgrad_rho_b_g_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_g_grad_rho_b = ddrho[1][hess_addr[xd][0]] * rho_sg[1][0][P] + ddrho[1][hess_addr[xd][1]] * rho_sg[1][1][P] + ddrho[1][hess_addr[xd][2]] * rho_sg[1][2][P];
                    double dot_dgrad_rho_b_h_grad_rho_a = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_h_grad_rho_a = ddrho[1][hess_addr[yd][0]] * rho_sg[0][0][P] + ddrho[1][hess_addr[yd][1]] * rho_sg[0][1][P] + ddrho[1][hess_addr[yd][2]] * rho_sg[0][2][P];
                    double dot_dgrad_rho_b_h_grad_rho_b = 0.0;
                    if (ansatz >= 1) dot_dgrad_rho_b_h_grad_rho_b = ddrho[1][hess_addr[yd][0]] * rho_sg[1][0][P] + ddrho[1][hess_addr[yd][1]] * rho_sg[1][1][P] + ddrho[1][hess_addr[yd][2]] * rho_sg[1][2][P];
                    double d2e = 0.0;
                    d2e += ddrho[0][hess_addr[xd][yd]] * v_rho_a[P];
                    d2e += ddrho[1][hess_addr[xd][yd]] * v_rho_b[P];
                    d2e += drho[0][xd] * drho[0][yd] * v_rho_aa[P];
                    d2e += drho[0][xd] * drho[1][yd] * v_rho_ab[P];
                    d2e += drho[0][yd] * drho[1][xd] * v_rho_ab[P];
                    d2e += drho[1][xd] * drho[1][yd] * v_rho_bb[P];
                    if (ansatz >= 1) {
                        d2e += 2 * ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][1]] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][2]] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][0]] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][2]] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][0]] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][1]] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][1]] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][2]] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][0]] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][2]] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][0]] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                        d2e += 2 * ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][1]] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                        d2e += 4 * ddrho[0][hess_addr[xd][0]] * ddrho[0][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[1][P];
                        d2e += 4 * ddrho[0][hess_addr[xd][1]] * ddrho[0][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[1][P];
                        d2e += 4 * ddrho[0][hess_addr[xd][2]] * ddrho[0][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[1][P];
                        d2e += 4 * ddrho[1][hess_addr[xd][0]] * ddrho[1][hess_addr[yd][0]] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[4][P];
                        d2e += 4 * ddrho[1][hess_addr[xd][1]] * ddrho[1][hess_addr[yd][1]] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[4][P];
                        d2e += 4 * ddrho[1][hess_addr[xd][2]] * ddrho[1][hess_addr[yd][2]] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[4][P];
                        d2e += 2 * dot_d2grad_rho_a_gh_grad_rho_a * v_gamma_aa[P];
                        d2e += dot_d2grad_rho_a_gh_grad_rho_b * v_gamma_ab[P];
                        d2e += dot_d2grad_rho_b_gh_grad_rho_a * v_gamma_ab[P];
                        d2e += 2 * dot_d2grad_rho_b_gh_grad_rho_b * v_gamma_bb[P];
                        d2e += 2 * dot_dgrad_rho_a_g_dgrad_rho_a_h * v_gamma_aa[P];
                        d2e += dot_dgrad_rho_a_g_dgrad_rho_b_h * v_gamma_ab[P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_a * drho[0][yd] * v2_rag[0][P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_a * drho[1][yd] * v2_rbg[0][P];
                        d2e += dot_dgrad_rho_a_g_grad_rho_b * drho[0][yd] * v2_rag[1][P];
                        d2e += dot_dgrad_rho_a_g_grad_rho_b * drho[1][yd] * v2_rbg[1][P];
                        d2e += dot_dgrad_rho_a_h_dgrad_rho_b_g * v_gamma_ab[P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_a * drho[0][xd] * v2_rag[0][P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_a * drho[1][xd] * v2_rbg[0][P];
                        d2e += 4 * dot_dgrad_rho_a_g_grad_rho_a * dot_dgrad_rho_a_h_grad_rho_a * v2_gg[0][P];
                        d2e += dot_dgrad_rho_a_h_grad_rho_b * drho[0][xd] * v2_rag[1][P];
                        d2e += dot_dgrad_rho_a_h_grad_rho_b * drho[1][xd] * v2_rbg[1][P];
                        d2e += dot_dgrad_rho_a_g_grad_rho_b * dot_dgrad_rho_a_h_grad_rho_b * v2_gg[3][P];
                        d2e += 2 * dot_dgrad_rho_b_g_dgrad_rho_b_h * v_gamma_bb[P];
                        d2e += dot_dgrad_rho_b_g_grad_rho_a * drho[0][yd] * v2_rag[1][P];
                        d2e += dot_dgrad_rho_b_g_grad_rho_a * drho[1][yd] * v2_rbg[1][P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_a * dot_dgrad_rho_b_g_grad_rho_a * v2_gg[1][P];
                        d2e += dot_dgrad_rho_a_h_grad_rho_b * dot_dgrad_rho_b_g_grad_rho_a * v2_gg[3][P];
                        d2e += 2 * dot_dgrad_rho_b_g_grad_rho_b * drho[0][yd] * v2_rag[2][P];
                        d2e += 2 * dot_dgrad_rho_b_g_grad_rho_b * drho[1][yd] * v2_rbg[2][P];
                        d2e += 4 * dot_dgrad_rho_a_h_grad_rho_a * dot_dgrad_rho_b_g_grad_rho_b * v2_gg[2][P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_b * dot_dgrad_rho_b_g_grad_rho_b * v2_gg[4][P];
                        d2e += dot_dgrad_rho_b_h_grad_rho_a * drho[0][xd] * v2_rag[1][P];
                        d2e += dot_dgrad_rho_b_h_grad_rho_a * drho[1][xd] * v2_rbg[1][P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_a * dot_dgrad_rho_b_h_grad_rho_a * v2_gg[1][P];
                        d2e += dot_dgrad_rho_a_g_grad_rho_b * dot_dgrad_rho_b_h_grad_rho_a * v2_gg[3][P];
                        d2e += dot_dgrad_rho_b_g_grad_rho_a * dot_dgrad_rho_b_h_grad_rho_a * v2_gg[3][P];
                        d2e += 2 * dot_dgrad_rho_b_h_grad_rho_b * drho[0][xd] * v2_rag[2][P];
                        d2e += 2 * dot_dgrad_rho_b_h_grad_rho_b * drho[1][xd] * v2_rbg[2][P];
                        d2e += 4 * dot_dgrad_rho_a_g_grad_rho_a * dot_dgrad_rho_b_h_grad_rho_b * v2_gg[2][P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_b * dot_dgrad_rho_b_h_grad_rho_b * v2_gg[4][P];
                        d2e += 4 * dot_dgrad_rho_b_g_grad_rho_b * dot_dgrad_rho_b_h_grad_rho_b * v2_gg[5][P];
                    }
                    if (ansatz >= 2) {
                        d2e += 2 * ddtau[0] * v_tau_sp[0][P];
                        d2e += 2 * ddtau[1] * v_tau_sp[1][P];
                        d2e += 2 * drho[0][xd] * dtau[0][yd] * v2_rt[0][0][P];
                        d2e += 2 * drho[0][xd] * dtau[1][yd] * v2_rt[0][1][P];
                        d2e += 2 * drho[0][yd] * dtau[0][xd] * v2_rt[0][0][P];
                        d2e += 2 * drho[0][yd] * dtau[1][xd] * v2_rt[0][1][P];
                        d2e += 2 * drho[1][xd] * dtau[0][yd] * v2_rt[1][0][P];
                        d2e += 2 * drho[1][xd] * dtau[1][yd] * v2_rt[1][1][P];
                        d2e += 2 * drho[1][yd] * dtau[0][xd] * v2_rt[1][0][P];
                        d2e += 2 * drho[1][yd] * dtau[1][xd] * v2_rt[1][1][P];
                        d2e += 4 * dtau[0][xd] * dtau[0][yd] * v2_tt[0][P];
                        d2e += 4 * dtau[0][xd] * dtau[1][yd] * v2_tt[1][P];
                        d2e += 4 * dtau[0][yd] * dtau[1][xd] * v2_tt[1][P];
                        d2e += 4 * dtau[1][xd] * dtau[1][yd] * v2_tt[2][P];
                        d2e += 4 * dot_dgrad_rho_a_g_grad_rho_a * dtau[0][yd] * v2_gt[0][0][P];
                        d2e += 4 * dot_dgrad_rho_a_g_grad_rho_a * dtau[1][yd] * v2_gt[0][1][P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_b * dtau[0][yd] * v2_gt[1][0][P];
                        d2e += 2 * dot_dgrad_rho_a_g_grad_rho_b * dtau[1][yd] * v2_gt[1][1][P];
                        d2e += 4 * dot_dgrad_rho_a_h_grad_rho_a * dtau[0][xd] * v2_gt[0][0][P];
                        d2e += 4 * dot_dgrad_rho_a_h_grad_rho_a * dtau[1][xd] * v2_gt[0][1][P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_b * dtau[0][xd] * v2_gt[1][0][P];
                        d2e += 2 * dot_dgrad_rho_a_h_grad_rho_b * dtau[1][xd] * v2_gt[1][1][P];
                        d2e += 2 * dot_dgrad_rho_b_g_grad_rho_a * dtau[0][yd] * v2_gt[1][0][P];
                        d2e += 2 * dot_dgrad_rho_b_g_grad_rho_a * dtau[1][yd] * v2_gt[1][1][P];
                        d2e += 4 * dot_dgrad_rho_b_g_grad_rho_b * dtau[0][yd] * v2_gt[2][0][P];
                        d2e += 4 * dot_dgrad_rho_b_g_grad_rho_b * dtau[1][yd] * v2_gt[2][1][P];
                        d2e += 2 * dot_dgrad_rho_b_h_grad_rho_a * dtau[0][xd] * v2_gt[1][0][P];
                        d2e += 2 * dot_dgrad_rho_b_h_grad_rho_a * dtau[1][xd] * v2_gt[1][1][P];
                        d2e += 4 * dot_dgrad_rho_b_h_grad_rho_b * dtau[0][xd] * v2_gt[2][0][P];
                        d2e += 4 * dot_dgrad_rho_b_h_grad_rho_b * dtau[1][xd] * v2_gt[2][1][P];
                    }
                    // ==> END GENERATED CODE <==
                        double t = w[P] * d2e;
                        Hp[3 * Ag + xd][3 * Ag + yd] += t;
                        if (yd != xd) Hp[3 * Ag + yd][3 * Ag + xd] += t;
                    }
                }

                // MB: w d_y(de_X^basis), one transpose member entered twice
                for (int ml = 0; ml < nlocal; ml++) {
                    int C = primary_->function_to_center(function_map[ml]);
                    for (int xd = 0; xd < 3; xd++) {
                        for (int yd = 0; yd < 3; yd++) {
                        // ==> BEGIN GENERATED CODE [xckernel psi4backend: spatial_row_gradient_spin(mgga_tau)] <==
                        // machine-generated by xckernel; do not edit between the markers. Copyright (c) 2026 Susi Lehtola.
                        double dot_dgrad_rho_a_h_grad_rho_a = 0.0;
                        if (ansatz >= 1) dot_dgrad_rho_a_h_grad_rho_a = ddrho[0][hess_addr[yd][0]] * rho_sg[0][0][P] + ddrho[0][hess_addr[yd][1]] * rho_sg[0][1][P] + ddrho[0][hess_addr[yd][2]] * rho_sg[0][2][P];
                        double dot_dgrad_rho_a_h_grad_rho_b = 0.0;
                        if (ansatz >= 1) dot_dgrad_rho_a_h_grad_rho_b = ddrho[0][hess_addr[yd][0]] * rho_sg[1][0][P] + ddrho[0][hess_addr[yd][1]] * rho_sg[1][1][P] + ddrho[0][hess_addr[yd][2]] * rho_sg[1][2][P];
                        double dot_dgrad_rho_b_h_grad_rho_a = 0.0;
                        if (ansatz >= 1) dot_dgrad_rho_b_h_grad_rho_a = ddrho[1][hess_addr[yd][0]] * rho_sg[0][0][P] + ddrho[1][hess_addr[yd][1]] * rho_sg[0][1][P] + ddrho[1][hess_addr[yd][2]] * rho_sg[0][2][P];
                        double dot_dgrad_rho_b_h_grad_rho_b = 0.0;
                        if (ansatz >= 1) dot_dgrad_rho_b_h_grad_rho_b = ddrho[1][hess_addr[yd][0]] * rho_sg[1][0][P] + ddrho[1][hess_addr[yd][1]] * rho_sg[1][1][P] + ddrho[1][hess_addr[yd][2]] * rho_sg[1][2][P];
                        double mb = 0.0;
                        mb += -2 * U0s[0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * v_rho_a[P];
                        mb += -2 * U0s[1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * v_rho_b[P];
                        mb += -2 * Uis[0][yd][P][ml] * phi_i[xd][P][ml] * v_rho_a[P];
                        mb += -2 * Uis[1][yd][P][ml] * phi_i[xd][P][ml] * v_rho_b[P];
                        mb += -2 * U0s[0][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * v_rho_aa[P];
                        mb += -2 * U0s[0][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * v_rho_ab[P];
                        mb += -2 * U0s[1][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * v_rho_ab[P];
                        mb += -2 * U0s[1][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * v_rho_bb[P];
                        if (ansatz >= 1) {
                            mb += -2 * U0s[0][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[0][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[0][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * rho_sg[1][0][P] * v_gamma_ab[P];
                            mb += -2 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * rho_sg[1][1][P] * v_gamma_ab[P];
                            mb += -2 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * rho_sg[1][2][P] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * rho_sg[0][0][P] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * rho_sg[0][1][P] * v_gamma_ab[P];
                            mb += -2 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * rho_sg[0][2][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][0][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[0][0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][0][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[1][0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][0][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[0][1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][1][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][1][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[1][1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][1][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][2][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[0][2][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][2][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][2][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * v_gamma_ab[P];
                            mb += -2 * Uis[1][2][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][2][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v_gamma_ab[P];
                            mb += -2 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v_gamma_ab[P];
                            mb += -2 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[0][hess_addr[yd][0]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[0][hess_addr[yd][1]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[0][hess_addr[yd][2]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[1][hess_addr[yd][0]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[1][hess_addr[yd][1]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v_gamma_ab[P];
                            mb += -2 * Uhs[1][hess_addr[yd][2]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v_gamma_ab[P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * v_gamma_aa[P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * v_gamma_aa[P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * v_gamma_aa[P];
                            mb += -4 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * rho_sg[0][0][P] * v_gamma_aa[P];
                            mb += -4 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * rho_sg[0][1][P] * v_gamma_aa[P];
                            mb += -4 * U0s[0][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * rho_sg[0][2][P] * v_gamma_aa[P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * v_gamma_bb[P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * v_gamma_bb[P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * v_gamma_bb[P];
                            mb += -4 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * rho_sg[1][0][P] * v_gamma_bb[P];
                            mb += -4 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * rho_sg[1][1][P] * v_gamma_bb[P];
                            mb += -4 * U0s[1][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * rho_sg[1][2][P] * v_gamma_bb[P];
                            mb += -4 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * v_gamma_aa[P];
                            mb += -4 * Uis[0][0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][0][P] * v_gamma_aa[P];
                            mb += -4 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * v_gamma_bb[P];
                            mb += -4 * Uis[1][0][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][0][P] * v_gamma_bb[P];
                            mb += -4 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * v_gamma_aa[P];
                            mb += -4 * Uis[0][1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][1][P] * v_gamma_aa[P];
                            mb += -4 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * v_gamma_bb[P];
                            mb += -4 * Uis[1][1][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][1][P] * v_gamma_bb[P];
                            mb += -4 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * v_gamma_aa[P];
                            mb += -4 * Uis[0][2][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[0][2][P] * v_gamma_aa[P];
                            mb += -4 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * v_gamma_bb[P];
                            mb += -4 * Uis[1][2][P][ml] * phi_hess[hess_addr[xd][yd]][P][ml] * rho_sg[1][2][P] * v_gamma_bb[P];
                            mb += -4 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v_gamma_aa[P];
                            mb += -4 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v_gamma_aa[P];
                            mb += -4 * Uis[0][yd][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v_gamma_aa[P];
                            mb += -4 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v_gamma_bb[P];
                            mb += -4 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v_gamma_bb[P];
                            mb += -4 * Uis[1][yd][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v_gamma_bb[P];
                            mb += -4 * Uhs[0][hess_addr[yd][0]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v_gamma_aa[P];
                            mb += -4 * Uhs[0][hess_addr[yd][1]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v_gamma_aa[P];
                            mb += -4 * Uhs[0][hess_addr[yd][2]][P][ml] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v_gamma_aa[P];
                            mb += -4 * Uhs[1][hess_addr[yd][0]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v_gamma_bb[P];
                            mb += -4 * Uhs[1][hess_addr[yd][1]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v_gamma_bb[P];
                            mb += -4 * Uhs[1][hess_addr[yd][2]][P][ml] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v_gamma_bb[P];
                            mb += -2 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_rag[1][P];
                            mb += -2 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_rbg[1][P];
                            mb += -2 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_rag[1][P];
                            mb += -2 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_rbg[1][P];
                            mb += -2 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_rag[1][P];
                            mb += -2 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_rbg[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_rag[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_rbg[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_rag[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_rbg[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_rag[1][P];
                            mb += -2 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_rbg[1][P];
                            mb += -2 * Uis[0][0][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_rag[1][P];
                            mb += -2 * Uis[0][0][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_rbg[1][P];
                            mb += -2 * Uis[1][0][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_rag[1][P];
                            mb += -2 * Uis[1][0][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_rbg[1][P];
                            mb += -2 * Uis[0][1][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_rag[1][P];
                            mb += -2 * Uis[0][1][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_rbg[1][P];
                            mb += -2 * Uis[1][1][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_rag[1][P];
                            mb += -2 * Uis[1][1][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_rbg[1][P];
                            mb += -2 * Uis[0][2][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_rag[1][P];
                            mb += -2 * Uis[0][2][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_rbg[1][P];
                            mb += -2 * Uis[1][2][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_rag[1][P];
                            mb += -2 * Uis[1][2][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_rbg[1][P];
                            mb += -4 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_rag[0][P];
                            mb += -4 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_rbg[0][P];
                            mb += -4 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_rag[0][P];
                            mb += -4 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_rbg[0][P];
                            mb += -4 * U0s[0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_rag[0][P];
                            mb += -4 * U0s[0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_rbg[0][P];
                            mb += -4 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_rag[2][P];
                            mb += -4 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_rbg[2][P];
                            mb += -4 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_rag[2][P];
                            mb += -4 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_rbg[2][P];
                            mb += -4 * U0s[1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_rag[2][P];
                            mb += -4 * U0s[1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_rbg[2][P];
                            mb += -4 * Uis[0][0][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_rag[0][P];
                            mb += -4 * Uis[0][0][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_rbg[0][P];
                            mb += -4 * Uis[1][0][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_rag[2][P];
                            mb += -4 * Uis[1][0][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_rbg[2][P];
                            mb += -4 * Uis[0][1][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_rag[0][P];
                            mb += -4 * Uis[0][1][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_rbg[0][P];
                            mb += -4 * Uis[1][1][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_rag[2][P];
                            mb += -4 * Uis[1][1][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_rbg[2][P];
                            mb += -4 * Uis[0][2][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_rag[0][P];
                            mb += -4 * Uis[0][2][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_rbg[0][P];
                            mb += -4 * Uis[1][2][P][ml] * drho[0][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_rag[2][P];
                            mb += -4 * Uis[1][2][P][ml] * drho[1][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_rbg[2][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -8 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -8 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -8 * U0s[0][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -8 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -8 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -8 * U0s[1][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -8 * Uis[0][0][P][ml] * ddrho[0][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[1][P];
                            mb += -8 * Uis[1][0][P][ml] * ddrho[1][hess_addr[yd][0]] * phi_i[xd][P][ml] * rho_sg[0][0][P] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -8 * Uis[0][1][P][ml] * ddrho[0][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[1][P];
                            mb += -8 * Uis[1][1][P][ml] * ddrho[1][hess_addr[yd][1]] * phi_i[xd][P][ml] * rho_sg[0][1][P] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -8 * Uis[0][2][P][ml] * ddrho[0][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[1][P];
                            mb += -8 * Uis[1][2][P][ml] * ddrho[1][hess_addr[yd][2]] * phi_i[xd][P][ml] * rho_sg[0][2][P] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * v2_rag[0][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * v2_rbg[0][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[1][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[0][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[0][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[0][P];
                            mb += -8 * Uis[0][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[0][P];
                            mb += -8 * Uis[0][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[0][P];
                            mb += -8 * Uis[0][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[0][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[2][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[2][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[2][P];
                            mb += -8 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[2][P];
                            mb += -8 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[2][P];
                            mb += -8 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[2][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * v2_rag[1][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[3][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[3][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[3][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * v2_rbg[1][P];
                            mb += -2 * Uis[0][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[3][P];
                            mb += -2 * Uis[0][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[3][P];
                            mb += -2 * Uis[0][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[3][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[3][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[3][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[3][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * v2_rag[1][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * v2_rbg[1][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[3][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[3][P];
                            mb += -2 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[3][P];
                            mb += -2 * Uis[1][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[3][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[1][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[1][P];
                            mb += -4 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[1][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[3][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[3][P];
                            mb += -2 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[3][P];
                            mb += -2 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[3][P];
                            mb += -2 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[3][P];
                            mb += -2 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[3][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * v2_rag[2][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -4 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * v2_rbg[2][P];
                            mb += -4 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[4][P];
                            mb += -4 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[4][P];
                            mb += -4 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[4][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gg[5][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gg[5][P];
                            mb += -8 * U0s[1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gg[5][P];
                            mb += -8 * Uis[1][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gg[5][P];
                            mb += -8 * Uis[1][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gg[5][P];
                            mb += -8 * Uis[1][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gg[5][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gg[2][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gg[2][P];
                            mb += -8 * U0s[0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gg[2][P];
                            mb += -8 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gg[2][P];
                            mb += -8 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gg[2][P];
                            mb += -8 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gg[2][P];
                        }
                        if (ansatz >= 2) {
                            mb += -2 * Uis[0][0][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uis[1][0][P][ml] * phi_3[t3_addr[xd][yd][0]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uis[0][1][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uis[1][1][P][ml] * phi_3[t3_addr[xd][yd][1]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uis[0][2][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uis[1][2][P][ml] * phi_3[t3_addr[xd][yd][2]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uhs[0][hess_addr[yd][0]][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uhs[0][hess_addr[yd][1]][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uhs[0][hess_addr[yd][2]][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * v_tau_sp[0][P];
                            mb += -2 * Uhs[1][hess_addr[yd][0]][P][ml] * phi_hess[hess_addr[xd][0]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uhs[1][hess_addr[yd][1]][P][ml] * phi_hess[hess_addr[xd][1]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uhs[1][hess_addr[yd][2]][P][ml] * phi_hess[hess_addr[xd][2]][P][ml] * v_tau_sp[1][P];
                            mb += -2 * Uis[0][0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_rt[0][0][P];
                            mb += -2 * Uis[0][0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_rt[1][0][P];
                            mb += -4 * Uis[0][0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_tt[0][P];
                            mb += -4 * Uis[0][0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_tt[1][P];
                            mb += -2 * Uis[1][0][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_rt[0][1][P];
                            mb += -2 * Uis[1][0][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_rt[1][1][P];
                            mb += -4 * Uis[1][0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_tt[1][P];
                            mb += -4 * Uis[1][0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * v2_tt[2][P];
                            mb += -2 * Uis[0][1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_rt[0][0][P];
                            mb += -2 * Uis[0][1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_rt[1][0][P];
                            mb += -4 * Uis[0][1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_tt[0][P];
                            mb += -4 * Uis[0][1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_tt[1][P];
                            mb += -2 * Uis[1][1][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_rt[0][1][P];
                            mb += -2 * Uis[1][1][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_rt[1][1][P];
                            mb += -4 * Uis[1][1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_tt[1][P];
                            mb += -4 * Uis[1][1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * v2_tt[2][P];
                            mb += -2 * Uis[0][2][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_rt[0][0][P];
                            mb += -2 * Uis[0][2][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_rt[1][0][P];
                            mb += -4 * Uis[0][2][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_tt[0][P];
                            mb += -4 * Uis[0][2][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_tt[1][P];
                            mb += -2 * Uis[1][2][P][ml] * drho[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_rt[0][1][P];
                            mb += -2 * Uis[1][2][P][ml] * drho[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_rt[1][1][P];
                            mb += -4 * Uis[1][2][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_tt[1][P];
                            mb += -4 * Uis[1][2][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * v2_tt[2][P];
                            mb += -4 * U0s[0][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * v2_rt[0][0][P];
                            mb += -4 * U0s[0][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * v2_rt[0][1][P];
                            mb += -4 * U0s[1][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * v2_rt[1][0][P];
                            mb += -4 * U0s[1][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * v2_rt[1][1][P];
                            mb += -4 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gt[1][1][P];
                            mb += -4 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gt[1][1][P];
                            mb += -4 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gt[1][1][P];
                            mb += -4 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gt[1][1][P];
                            mb += -4 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gt[1][1][P];
                            mb += -4 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gt[1][0][P];
                            mb += -4 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[0][0][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[0][0][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[1][0][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[1][0][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[0][1][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[0][1][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[1][1][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[1][1][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[0][2][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[0][2][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gt[1][1][P];
                            mb += -4 * Uis[1][2][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gt[1][0][P];
                            mb += -4 * Uis[1][2][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gt[1][1][P];
                            mb += -8 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gt[0][0][P];
                            mb += -8 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[0][0][P] * v2_gt[0][1][P];
                            mb += -8 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gt[0][0][P];
                            mb += -8 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[0][1][P] * v2_gt[0][1][P];
                            mb += -8 * U0s[0][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gt[0][0][P];
                            mb += -8 * U0s[0][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[0][2][P] * v2_gt[0][1][P];
                            mb += -8 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gt[2][0][P];
                            mb += -8 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][0]][P][ml] * rho_sg[1][0][P] * v2_gt[2][1][P];
                            mb += -8 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gt[2][0][P];
                            mb += -8 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][1]][P][ml] * rho_sg[1][1][P] * v2_gt[2][1][P];
                            mb += -8 * U0s[1][P][ml] * dtau[0][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gt[2][0][P];
                            mb += -8 * U0s[1][P][ml] * dtau[1][yd] * phi_hess[hess_addr[xd][2]][P][ml] * rho_sg[1][2][P] * v2_gt[2][1][P];
                            mb += -8 * Uis[0][0][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gt[0][0][P];
                            mb += -8 * Uis[0][0][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][0][P] * v2_gt[0][1][P];
                            mb += -8 * Uis[1][0][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gt[2][0][P];
                            mb += -8 * Uis[1][0][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][0][P] * v2_gt[2][1][P];
                            mb += -8 * Uis[0][1][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gt[0][0][P];
                            mb += -8 * Uis[0][1][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][1][P] * v2_gt[0][1][P];
                            mb += -8 * Uis[1][1][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gt[2][0][P];
                            mb += -8 * Uis[1][1][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][1][P] * v2_gt[2][1][P];
                            mb += -8 * Uis[0][2][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gt[0][0][P];
                            mb += -8 * Uis[0][2][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[0][2][P] * v2_gt[0][1][P];
                            mb += -8 * Uis[1][2][P][ml] * dtau[0][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gt[2][0][P];
                            mb += -8 * Uis[1][2][P][ml] * dtau[1][yd] * phi_i[xd][P][ml] * rho_sg[1][2][P] * v2_gt[2][1][P];
                            mb += -4 * Uis[0][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[0][0][P];
                            mb += -4 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[0][1][P];
                            mb += -4 * Uis[0][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[0][0][P];
                            mb += -4 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[0][1][P];
                            mb += -4 * Uis[0][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[0][0][P];
                            mb += -4 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[0][1][P];
                            mb += -2 * Uis[0][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][0][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[1][1][P];
                            mb += -2 * Uis[0][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][1][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[1][1][P];
                            mb += -2 * Uis[0][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][2][P][ml] * dot_dgrad_rho_a_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[1][1][P];
                            mb += -2 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[1][1][P];
                            mb += -2 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[1][1][P];
                            mb += -2 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[1][0][P];
                            mb += -2 * Uis[1][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_a * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[1][1][P];
                            mb += -4 * Uis[0][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[2][0][P];
                            mb += -4 * Uis[1][0][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][0]][P][ml] * v2_gt[2][1][P];
                            mb += -4 * Uis[0][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[2][0][P];
                            mb += -4 * Uis[1][1][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][1]][P][ml] * v2_gt[2][1][P];
                            mb += -4 * Uis[0][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[2][0][P];
                            mb += -4 * Uis[1][2][P][ml] * dot_dgrad_rho_b_h_grad_rho_b * phi_hess[hess_addr[xd][2]][P][ml] * v2_gt[2][1][P];
                        }
                        // ==> END GENERATED CODE <==
                            Hp[3 * C + xd][3 * Ag + yd] += 2.0 * w[P] * mb;
                        }
                    }
                }
            }

            // WG: one transpose member entered twice
            C_DGEMM('N', 'T', 3 * natom, 3 * natom, npoints, 2.0, dwp[0], max_points, DeT[0], max_points, 1.0,
                    Hp[0], 3 * natom);
        }

        // Accumulate contributions to the full Hessian: N.B. these terms are not symmetric!
        for (int ml = 0; ml < nlocal; ml++) {
            int A = primary_->function_to_center(function_map[ml]);
            for (int nl = 0; nl < nlocal; nl++) {
                int B = primary_->function_to_center(function_map[nl]);
                Hp[3 * A + 0][3 * B + 0] += pHXX[ml][nl];
                Hp[3 * A + 1][3 * B + 0] += pHYX[ml][nl];
                Hp[3 * A + 2][3 * B + 0] += pHZX[ml][nl];
                Hp[3 * A + 0][3 * B + 1] += pHXY[ml][nl];
                Hp[3 * A + 1][3 * B + 1] += pHYY[ml][nl];
                Hp[3 * A + 2][3 * B + 1] += pHZY[ml][nl];
                Hp[3 * A + 0][3 * B + 2] += pHXZ[ml][nl];
                Hp[3 * A + 1][3 * B + 2] += pHYZ[ml][nl];
                Hp[3 * A + 2][3 * B + 2] += pHZZ[ml][nl];
            }
        }
    }

    if (std::isnan(quad_values_["FUNCTIONAL"])) {
        throw PSIEXCEPTION("V: Integrated DFT functional to get NaN. The functional is not numerically stable. Pick a different one.");
    }

    if (debug_) {
        outfile->Printf("   => XC Hessian: Numerical Integrals <=\n\n");
        outfile->Printf("    Functional Value:  %24.16E\n", quad_values_["FUNCTIONAL"]);
        outfile->Printf("    <\\rho_a>        :  %24.16E\n", quad_values_["RHO_A"]);
        outfile->Printf("    <\\rho_b>        :  %24.16E\n", quad_values_["RHO_B"]);
        outfile->Printf("    <\\vec r\\rho_a>  : <%24.16E,%24.16E,%24.16E>\n", quad_values_["RHO_AX"],
                        quad_values_["RHO_AY"], quad_values_["RHO_AZ"]);
        outfile->Printf("    <\\vec r\\rho_b>  : <%24.16E,%24.16E,%24.16E>\n\n", quad_values_["RHO_BX"],
                        quad_values_["RHO_BY"], quad_values_["RHO_BZ"]);
    }

    for (size_t i = 0; i < num_threads_; i++) {
        point_workers_[i]->set_deriv(old_deriv);
    }
    functional_->set_deriv(old_func_deriv);

    // Reduce the per-thread Hessian contributions into the target Hessian.
    for (const auto& hl : H_local) H->add(hl);

    H->hermitivitize();
//    H->print_out();

    return H;
}
}  // namespace psi
