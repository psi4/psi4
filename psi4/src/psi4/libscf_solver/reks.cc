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

/**
 * @file reks.cc
 * @brief Implementation of Restricted Ensemble Kohn-Sham (REKS) method.
 *
 * Level 3: SCF Engine using pluggable REKSActiveSpace.
 *
 * Architecture:
 * - Level 1: reks_math.h - pure math functions (f_interp, GVBPair, Microstate)
 * - Level 2: reks_active_space.h/cc - abstract interface + REKS22Space, REKS44Space
 * - Level 3: reks.h/cc - SCF engine (this file)
 *
 * Current Implementation: REKS(2,2) via REKS22Space
 * Future: REKS(4,4) via REKS44Space
 *
 * Reference: Filatov, M. "Note on SA-REKS, SSR, CP-REKS implementation" (2024)
 */

#include "reks.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libpsio/psio.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/factory.h"  // For MatrixFactory (Vb_ allocation)
#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"  // For VBase (XC potential)
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libqt/qt.h"  // For C_DGEMM, C_DGER (BLAS)
#include "psi4/libmints/local.h"  // For Boys localization
#include "psi4/libmints/mintshelper.h"  // For dipole integrals

#include <cmath>
#include <algorithm>
#include <array>
#include <numeric>  // for std::iota

namespace psi {
namespace scf {

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func)
    : RHF(ref_wfn, func) {
    reks_common_init();
}

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func,
           Options& options, std::shared_ptr<PSIO> psio)
    : RHF(ref_wfn, func, options, psio) {
    reks_common_init();
}

REKS::~REKS() {
    // Clean up UV potential if initialized
    if (uv_potential_) {
        uv_potential_->finalize();
    }
}

// ---------------------------------------------------------------------------
// XC Potential Setup - Spin-Polarized UV Instead of RKS RV
// ---------------------------------------------------------------------------

void REKS::setup_potential() {
    // REKS uses UV (UKS) potential for spin-polarized XC computation.
    // This properly handles open-shell microstates where D_alpha != D_beta.
    // For closed-shell cases (D_alpha = D_beta), UV gives V_alpha = V_beta.
    //
    // We do NOT call RHF::setup_potential() since we don't need RV.
    // The inherited potential_ remains nullptr.

    if (functional_->needs_xc()) {
        // Create polarized version of functional for spin-polarized computation
        polarized_functional_ = functional_->build_polarized();

        // Create UV potential (UKS-style, handles both spins)
        uv_potential_ = std::make_shared<psi::UV>(polarized_functional_, basisset_, options_);
        uv_potential_->initialize();

        // Debug: always print to verify UV potential creation
        outfile->Printf("\n  REKS: Initialized UV potential for spin-polarized XC\n");
        outfile->Printf("        Functional: %s -> %s (polarized)\n",
                       functional_->name().c_str(), polarized_functional_->name().c_str());
    } else {
        outfile->Printf("\n  REKS: WARNING - functional does not need XC, uv_potential_ not created!\n");
    }
}

void REKS::form_V() {
    // Form XC potential for SAD guess and RHF-compatible operations.
    // Uses UV with D_alpha = D_beta (closed-shell) -> V_alpha = V_beta.
    //
    // This is called by RHF::form_G() during SAD guess phase.
    // For actual REKS microstates, XC is computed in build_microstate_focks().

    if (!uv_potential_) return;

    // Closed-shell computation: alpha = beta
    uv_potential_->set_D({Da_, Da_});
    uv_potential_->compute_V({Va_, Vb_});
    // Result: Va_ == Vb_ for closed-shell, which is correct for RHF compatibility
}

void REKS::finalize() {
    // Compute SI-only microstates BEFORE cleaning up UV potential.
    // ensure_si_microstates() needs uv_potential_ for XC computation.
    ensure_si_microstates();

    // Print SI energies after all microstates are available
    print_SI_energies();

    // Clean up UV potential
    if (uv_potential_) {
        uv_potential_->finalize();
    }
    // Call parent finalize
    RHF::finalize();
}


SharedMatrix REKS::build_generalized_fock() const {
    // Build ASYMMETRIC generalized Fock matrix for orbital gradient
    //
    // For MCSCF/REKS, the generalized Fock matrix is defined as:
    //   F_gen[p][q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p][q] + n_beta_L[p] * Fb_L[p][q])
    //
    // where n_alpha_L[p] and n_beta_L[p] are the INTEGER occupations (0 or 1)
    // of orbital p in microstate L.
    //
    // This is DIFFERENT from F_reks_ which uses complex weights like
    // 0.5 * Cl * n_alpha / f_eff for building the coupling Fock for diagonalization.
    //
    // The asymmetry comes from different occupation patterns in each row:
    // - Core orbital i: always doubly occupied -> n_alpha = n_beta = 1
    // - Active orbital a: depends on microstate L
    // - Virtual orbital v: always empty -> n_alpha = n_beta = 0
    //
    // Example asymmetry for core-active block:
    //   F_gen[i][a] = sum_L C_L * (1*Fa_L[i][a] + 1*Fb_L[i][a])        // core row: weights (1,1)
    //   F_gen[a][i] = sum_L C_L * (n_a_L*Fa_L[a][i] + n_b_L*Fb_L[a][i]) // active row: weights vary
    //
    // The orbital gradient is then: G[i][a] = 2 * (F_gen[i][a] - F_gen[a][i])
    //
    // Reference: Q-Chem manual Sec. 7.9.5, Helgaker et al. "Molecular Electronic-Structure Theory"

    timer_on("REKS: build_generalized_fock");

    int nmo = nsopi_[0];
    int n_active = active_space_->n_orbitals();
    int n_sa_micro = n_sa_microstates();

    auto F_gen = std::make_shared<Matrix>("Generalized Fock", nmo, nmo);
    F_gen->zero();
    double** Fgp = F_gen->pointer(0);

    // Loop over SA microstates only (SI microstates have C_L=0, no contribution)
    for (int L = 0; L < n_sa_micro; ++L) {
        // Get weight including symmetry factor for degenerate microstates
        double fact = active_space_->get_symmetry_factor(L);
        double C_L = fact * C_L_[L];

        if (std::abs(C_L) < 1e-14) continue;

        // Get MO-basis Fock matrices for this microstate (already computed in form_F)
        double** Fa = F_alpha_MO_[L]->pointer(0);
        double** Fb = F_beta_MO_[L]->pointer(0);

        // ====================================
        // Core rows (i = 0 to Ncore-1)
        // n_alpha = n_beta = 1 for all L
        // ====================================
        for (int i = 0; i < Ncore_; ++i) {
            for (int q = 0; q < nmo; ++q) {
                // weight: (1 * Fa + 1 * Fb)
                Fgp[i][q] += C_L * (Fa[i][q] + Fb[i][q]);
            }
        }

        // ====================================
        // Active rows (a = Ncore to Ncore + n_active - 1)
        // Occupations depend on microstate L
        // ====================================
        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];  // MO index of active orbital
            int n_alpha = active_space_->alpha_occ(L, a_idx);  // 0 or 1
            int n_beta = active_space_->beta_occ(L, a_idx);    // 0 or 1

            for (int q = 0; q < nmo; ++q) {
                // weight: (n_alpha * Fa + n_beta * Fb)
                Fgp[a][q] += C_L * (n_alpha * Fa[a][q] + n_beta * Fb[a][q]);
            }
        }

        // ====================================
        // Virtual rows (v > last active orbital)
        // n_alpha = n_beta = 0 for all L, so NO contribution
        // ====================================
        // (nothing to add - virtual row contributions are zero)
    }

    if (reks_debug_ >= 2) {
        // Print asymmetry check
        outfile->Printf("\n  === Generalized Fock Matrix Asymmetry ===\n");

        // Check core-active asymmetry
        double max_asym_ca = 0.0;
        for (int i = 0; i < Ncore_; ++i) {
            for (int a_idx = 0; a_idx < n_active; ++a_idx) {
                int a = active_mo_indices_[a_idx];
                double asym = std::abs(Fgp[i][a] - Fgp[a][i]);
                if (asym > max_asym_ca) max_asym_ca = asym;
            }
        }
        outfile->Printf("  Max core-active asymmetry: %.6e\n", max_asym_ca);

        // Check active-active asymmetry
        double max_asym_aa = 0.0;
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double asym = std::abs(Fgp[ai][aj] - Fgp[aj][ai]);
                if (asym > max_asym_aa) max_asym_aa = asym;
            }
        }
        outfile->Printf("  Max active-active asymmetry: %.6e\n", max_asym_aa);

        // Check active-virtual asymmetry
        int last_active = active_mo_indices_.back();
        double max_asym_av = 0.0;
        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];
            for (int v = last_active + 1; v < nmo; ++v) {
                double asym = std::abs(Fgp[a][v] - Fgp[v][a]);
                if (asym > max_asym_av) max_asym_av = asym;
            }
        }
        outfile->Printf("  Max active-virtual asymmetry: %.6e\n", max_asym_av);
    }

    timer_off("REKS: build_generalized_fock");
    return F_gen;
}

void REKS::reks_common_init() {
    // Update wavefunction name to REKS
    name_ = "REKS";

    // Use existing DEBUG option for REKS debug output
    reks_debug_ = options_.get_int("DEBUG");

    // Get localization type for active space orbitals
    localization_type_ = options_.get_str("REKS_LOCALIZATION");
    localization_done_ = false;
    localization_freeze_iter_ = options_.get_int("REKS_LOCALIZATION_FREEZE");

    // Reset orbital continuity tracking for new calculation
    Ca_prev_active_.reset();

    // Reset post-SCF flags for new SCF run (e.g., geometry optimization)
    si_microstates_ready_ = false;
    inter_pair_fons_optimized_ = false;

    // Get FON optimizer options
    reks_line_search_ = options_.get_bool("REKS_LINE_SEARCH");
    reks_shake_threshold_ = options_.get_double("REKS_SHAKE_THRESHOLD");
    reks_coupling_threshold_ = options_.get_double("REKS_COUPLING_THRESHOLD");
    fon_max_delta_ = options_.get_double("REKS_FON_MAX_DELTA");
    reks_initial_na_ = options_.get_double("REKS_INITIAL_NA");
    reks_initial_nb_ = options_.get_double("REKS_INITIAL_NB");
    use_trust_region_44_ = options_.get_bool("REKS_USE_TRUST_REGION");

    // Multi-Start FON Optimization options
    reks_multi_start_ = options_.get_bool("REKS_MULTI_START");
    reks_branch_criterion_ = options_.get_str("REKS_BRANCH_CRITERION");
    reks_energy_tolerance_ = options_.get_double("REKS_ENERGY_TOLERANCE");
    reks_report_all_solutions_ = options_.get_bool("REKS_REPORT_ALL_SOLUTIONS");

    // FON Solver Level (simplified interface)
    fon_solver_level_ = options_.get_int("FON_SOLVER");
    if (fon_solver_level_ < 0) fon_solver_level_ = 0;
    if (fon_solver_level_ > 4) fon_solver_level_ = 4;

    // Adaptive solver options
    reks_enforce_symmetry_ = options_.get_bool("REKS_ENFORCE_SYMMETRY");

    // Set trust region and multi-start flags based on FON_SOLVER level
    // Level 1: NR only  -> no trust region, no multi-start
    // Level 2: TR only  -> trust region, no multi-start, localization_freeze=10
    // Level 3: TR + MS  -> trust region + multi-start, localization_freeze=10
    // Level 4: Adaptive -> trust region + continuation, no multi-start (uses probing)
    if (fon_solver_level_ >= 2) {
        use_trust_region_44_ = true;
        // Auto-enable localization freeze for FON_SOLVER>=2 if not explicitly set
        // This prevents SCF oscillations from repeated localization
        if (localization_freeze_iter_ == 0) {
            localization_freeze_iter_ = 10;
        }
    }
    if (fon_solver_level_ >= 3) {
        reks_multi_start_ = true;
    }
    if (fon_solver_level_ >= 4) {
        // Adaptive solver: uses multi-start + coupling-based direction
        // Each point finds the global minimum independently
        reks_multi_start_ = true;
    }

    // Get REKS active space type from options (default: 2,2)
    // REKS_PAIRS = 1 -> REKS(2,2), REKS_PAIRS = 2 -> REKS(4,4)
    int n_pairs = options_.get_int("REKS_PAIRS");
    if (n_pairs < 1) n_pairs = 1;  // Default to REKS(2,2)

    // Compute number of core (doubly occupied) orbitals
    // For REKS(N,M): Ncore = nalpha - n_pairs
    Ncore_ = nalpha_ - n_pairs;

    // Create active space based on number of pairs
    double w_PPS = 0.5;  // Default SA weight for PPS
    double w_OSS = 0.5;  // Default SA weight for OSS

    if (n_pairs == 1) {
        // REKS(2,2): 2 electrons in 2 orbitals
        active_space_ = reks::REKSActiveSpace::create_2_2(w_PPS, w_OSS);
    } else if (n_pairs == 2) {
        // REKS(4,4): 4 electrons in 4 orbitals
        // For REKS(4,4) with 3-state averaging: w_PPS = 1/3
        w_PPS = 1.0 / 3.0;
        active_space_ = reks::REKSActiveSpace::create_4_4(w_PPS);
    } else {
        throw PSIEXCEPTION("REKS: Unsupported REKS_PAIRS value: " + std::to_string(n_pairs)
                          + ". Supported values: 1 (REKS(2,2)), 2 (REKS(4,4))");
    }

    // Get active orbital MO indices from active_space_ (generalized)
    active_mo_indices_ = active_space_->get_active_mo_indices(Ncore_);

    // Initialize vectors for microstate energies and weights
    int n_micro = n_microstates();
    E_micro_.assign(n_micro, 0.0);
    prev_E_micro_.assign(n_micro, 0.0);  // For flip diagnostics
    C_L_.assign(n_micro, 0.0);

    // Allocate REKS-specific matrices
    allocate_reks_matrices();

    // IMPORTANT: RHF makes Vb_ = Va_ (pointer copy), but UV requires separate matrices.
    // We need to allocate Vb_ separately for spin-polarized XC computation.
    if (functional_->needs_xc()) {
        Vb_ = SharedMatrix(factory_->create_matrix("V beta"));
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ============================================================\n");
        outfile->Printf("                REKS(%d,%d) Initialization\n",
                        active_space_->n_electrons(), active_space_->n_orbitals());
        outfile->Printf("  ------------------------------------------------------------\n");
        outfile->Printf("  Active space: %d electrons in %d orbitals\n",
                        active_space_->n_electrons(), active_space_->n_orbitals());
        outfile->Printf("  Number of GVB pairs:   %d\n", active_space_->n_pairs());
        outfile->Printf("  Number of microstates: %d\n", n_micro);
        outfile->Printf("  Number of base densities: %d\n", active_space_->n_base_densities());
        outfile->Printf("  Core orbitals (Ncore): %3d\n", Ncore_);
        outfile->Printf("  Active MO indices:     ");
        for (int idx : active_mo_indices_) {
            outfile->Printf("%d ", idx);
        }
        outfile->Printf("\n");
        outfile->Printf("  ------------------------------------------------------------\n");
        if (n_pairs == 1) {
            outfile->Printf("  Initial FON: n_r = %.6f, n_s = %.6f\n", get_n_r(), get_n_s());
        } else {
            outfile->Printf("  Initial FONs: n_a=%.4f, n_d=%.4f, n_b=%.4f, n_c=%.4f\n",
                            active_space_->pair(0).fon_p, active_space_->pair(0).fon_q,
                            active_space_->pair(1).fon_p, active_space_->pair(1).fon_q);
        }
        outfile->Printf("  SA weight w_PPS = %.4f\n", active_space_->w_PPS());
        outfile->Printf("  Filatov delta parameter: %.4f\n", reks::DELTA);
        outfile->Printf("  ------------------------------------------------------------\n");
        outfile->Printf("  f(0.5) = %.8f  (should be 1.0)\n", reks::f_interp(0.5));
        outfile->Printf("  f(0.25) = %.8f\n", reks::f_interp(0.25));
        outfile->Printf("  f(0.0) = %.8f  (should be 0.0)\n", reks::f_interp(0.0));
        outfile->Printf("  ============================================================\n\n");
    }

    // NOTE: Ca_ is allocated here but EMPTY (zeros).
    // Actual orbitals come from guess() in compute_energy().
    // Debug output for densities will appear in SCF iterations.

    // IMPORTANT: RHF constructor calls setup_potential() which creates RV (closed-shell potential).
    // Since virtual calls from base constructors resolve to base class, we need to explicitly
    // call REKS::setup_potential() here to create UV (open-shell) potential for spin-polarized XC.
    //
    // We keep the RV potential (potential_) created by RHF - it's needed for SOSCF.
    // SOSCF calls twoel_Hx_full() -> potential_->compute_Vx_full() for XC response.
    // REKS creates UV (uv_potential_) for spin-polarized microstate XC in setup_potential().
    setup_potential();
}

void REKS::allocate_reks_matrices() {
    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_micro = n_microstates();
    int n_base = active_space_->n_base_densities();
    int n_active = active_space_->n_orbitals();

    // Allocate base density matrices (generalized for REKS(N,M))
    // For REKS(2,2): 4 densities (patterns 0-3)
    // For REKS(4,4): 16 densities (patterns 0-15)
    base_densities_.resize(n_base);
    for (int p = 0; p < n_base; ++p) {
        std::string name = "D_base_" + std::to_string(p);
        base_densities_[p] = std::make_shared<Matrix>(name, nsopi_, nsopi_);
    }

    // Allocate microstate density and Fock matrices (dynamically sized)
    D_alpha_micro_.resize(n_micro);
    D_beta_micro_.resize(n_micro);
    F_alpha_micro_.resize(n_micro);
    F_beta_micro_.resize(n_micro);

    for (int L = 0; L < n_micro; ++L) {
        std::string suffix = " L=" + std::to_string(L);
        D_alpha_micro_[L] = std::make_shared<Matrix>("D_alpha" + suffix, nsopi_, nsopi_);
        D_beta_micro_[L] = std::make_shared<Matrix>("D_beta" + suffix, nsopi_, nsopi_);
        F_alpha_micro_[L] = std::make_shared<Matrix>("F_alpha" + suffix, nsopi_, nsopi_);
        F_beta_micro_[L] = std::make_shared<Matrix>("F_beta" + suffix, nsopi_, nsopi_);
    }

    // Allocate coupling Fock matrix
    F_reks_ = std::make_shared<Matrix>("F_REKS (coupling)", nsopi_, nsopi_);

    // Pre-allocate work matrices for JK computation (HPC optimization)
    // These are reused every SCF iteration instead of being reallocated
    C_base_.resize(n_base);
    for (int p = 0; p < n_base; ++p) {
        // Number of occupied orbitals for pattern p = Ncore + popcount(p)
        int n_occ = Ncore_ + __builtin_popcount(p);
        n_occ = std::max(1, n_occ);  // At least 1 column to avoid empty matrix
        std::string name = "C_base_" + std::to_string(p);
        C_base_[p] = std::make_shared<Matrix>(name, nso, n_occ);
    }
    J_work_ = std::make_shared<Matrix>("J_work", nsopi_, nsopi_);

    // Pre-allocate work matrices for AO-to-MO transforms in form_F()
    Temp_work_ = std::make_shared<Matrix>("Temp_work", nso, nso);
    F_alpha_MO_.resize(n_micro);
    F_beta_MO_.resize(n_micro);

    for (int L = 0; L < n_micro; ++L) {
        std::string suffix = " L=" + std::to_string(L);
        F_alpha_MO_[L] = std::make_shared<Matrix>("F_alpha_MO" + suffix, nso, nso);
        F_beta_MO_[L] = std::make_shared<Matrix>("F_beta_MO" + suffix, nso, nso);
    }

    // Allocate XC work matrices (for DFT support)
    // Using spin-polarized XC via UV potential: separate V_xc for alpha and beta
    D_total_micro_.resize(n_micro);
    V_xc_alpha_micro_.resize(n_micro);
    V_xc_beta_micro_.resize(n_micro);
    E_xc_micro_.assign(n_micro, 0.0);

    for (int L = 0; L < n_micro; ++L) {
        std::string suffix = " L=" + std::to_string(L);
        D_total_micro_[L] = std::make_shared<Matrix>("D_total" + suffix, nsopi_, nsopi_);
        V_xc_alpha_micro_[L] = std::make_shared<Matrix>("V_xc_alpha" + suffix, nsopi_, nsopi_);
        V_xc_beta_micro_[L] = std::make_shared<Matrix>("V_xc_beta" + suffix, nsopi_, nsopi_);
    }
}

// ---------------------------------------------------------------------------
// Density Matrix Construction (Filatov 2024, Section 2)
// ---------------------------------------------------------------------------

void REKS::build_base_densities() {
    // Builds base density matrices for all occupation patterns from current orbitals Ca_
    // For REKS(2,2): patterns 0-3 (D00, D01, D10, D11)
    // For REKS(4,4): patterns 0-15
    //
    // Pattern bitmask: bit i set = active orbital i occupied

    // Debug: Print C matrix after GUESS (iteration 1 only)
    if (iteration_ == 1 && reks_debug_ >= 2) {
        outfile->Printf("\n  === GUESS C Matrix (Psi4) ===\n");
        outfile->Printf("  First 5 orbitals, first 5 basis functions:\n");
        double** Cp = Ca_->pointer(0);
        int nprint = std::min(5, nsopi_[0]);
        int nmo_print = std::min(5, nsopi_[0]);
        for (int mu = 0; mu < nprint; ++mu) {
            outfile->Printf("  mu=%d:", mu);
            for (int i = 0; i < nmo_print; ++i) {
                outfile->Printf(" %12.8f", Cp[mu][i]);
            }
            outfile->Printf("\n");
        }
        outfile->Printf("  ======================================\n");
    }

    int nso = nsopi_[0];  // Assuming C1 symmetry
    int nmo = Ca_->colspi()[0];
    double** Cp = Ca_->pointer(0);
    int n_active = active_space_->n_orbitals();
    int n_base = active_space_->n_base_densities();

    // Build base density for pattern 0 (core only, no active orbitals occupied)
    base_densities_[0]->zero();
    if (Ncore_ > 0) {
        double** Dp = base_densities_[0]->pointer(0);
        C_DGEMM('N', 'T', nso, nso, Ncore_, 1.0, Cp[0], nmo, Cp[0], nmo, 0.0, Dp[0], nso);
    }

    // Build remaining base densities by adding active orbitals based on pattern bits
    for (int p = 1; p < n_base; ++p) {
        // Start with core density
        base_densities_[p]->copy(base_densities_[0]);
        double** Dp = base_densities_[p]->pointer(0);

        // Add each active orbital that is occupied in pattern p
        for (int i = 0; i < n_active; ++i) {
            if (p & (1 << i)) {
                int mo_idx = active_mo_indices_[i];
                C_DGER(nso, nso, 1.0, &Cp[0][mo_idx], nmo, &Cp[0][mo_idx], nmo, Dp[0], nso);
            }
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Base Densities (Generalized) ===\n");
        for (int p = 0; p < n_base; ++p) {
            int n_occ = Ncore_ + __builtin_popcount(p);
            outfile->Printf("  Pattern %d (n_occ=%d): tr(D*S) = %8.4f\n",
                           p, n_occ, base_densities_[p]->vector_dot(S_));
        }
    }
}

void REKS::build_microstate_densities() {
    // Map base densities to microstate alpha/beta densities using active_space_ interface
    // Only SA microstates during SCF; SI microstates built by ensure_si_microstates()

    int n_micro = n_sa_microstates();
    for (int L = 0; L < n_micro; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);

        D_alpha_micro_[L]->copy(base_densities_[alpha_idx]);
        D_beta_micro_[L]->copy(base_densities_[beta_idx]);
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Microstate Densities (SA only) ===\n");
        int n_active = active_space_->n_orbitals();
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf("  L=%d: base_idx(alpha=%d, beta=%d), tr(D^alpha)=%10.6f, tr(D^beta)=%10.6f\n",
                L, active_space_->get_alpha_base_idx(L), active_space_->get_beta_base_idx(L),
                D_alpha_micro_[L]->trace(), D_beta_micro_[L]->trace());

            // Print active orbital occupations
            outfile->Printf("        occupations: ");
            for (int i = 0; i < n_active; ++i) {
                outfile->Printf("orb%d(a=%d,b=%d) ", i,
                    active_space_->alpha_occ(L, i), active_space_->beta_occ(L, i));
            }
            outfile->Printf("\n");
        }
    }
}

void REKS::compute_weighting_factors() {
    // Compute microstate weights from active space
    active_space_->compute_weights(C_L_);

    if (reks_debug_ >= 2) {
        double n_r = get_n_r();
        double n_s = get_n_s();
        double f = reks::f_interp(n_r * n_s);

        outfile->Printf("\n  === REKS Weighting Factors C_L ===\n");
        outfile->Printf("  n_r = %.6f, n_s = %.6f, f(n_r*n_s) = %.6f\n", n_r, n_s, f);
        outfile->Printf("  w_PPS = %.4f, w_OSS = %.4f\n",
                        active_space_->w_PPS(), active_space_->w_OSS());

        int n_micro = n_microstates();
        double sum = 0.0;
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf("  C_L[%d] = %12.8f\n", L, C_L_[L]);
            sum += C_L_[L];
        }
        outfile->Printf("  Sum C_L = %12.8f (should be ~1.0)\n", sum);
    }
}

// ---------------------------------------------------------------------------
// Build Microstate Fock Matrices (Filatov 2024, Section 2)
// ---------------------------------------------------------------------------

void REKS::build_microstate_focks() {
    // Build UHF-like Fock matrices for SA microstates only (L=0..n_sa-1).
    // SI-only microstates (L=n_sa..n_total-1) have C_L=0 during SCF and are
    // computed post-SCF by ensure_si_microstates().
    //
    // JK batch includes ALL base density patterns (not just SA) because
    // the SI Hamiltonian's Delta integrals mix F_MO from both SA and SI
    // microstates, requiring consistent JK results. JK results are saved
    // for reuse by ensure_si_microstates().
    //
    // Savings come from downstream processing (XC, Fock assembly, DGEMM,
    // fock_micro_to_macro): ~50% for REKS(4,4).
    //
    // For REKS(2,2): all 4 microstates are SA (no savings).
    // For REKS(4,4): 10 SA microstates processed, 16 base patterns in JK.

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  build_microstate_focks: starting...\n");
    }

    int nso = nsopi_[0];
    int nmo = Ca_->colspi()[0];
    int n_base = active_space_->n_base_densities();
    int n_active = active_space_->n_orbitals();
    int n_sa_micro = n_sa_microstates();

    if (reks_debug_ >= 1) {
        outfile->Printf("  SA microstates: %d of %d, base patterns: %d\n",
                        n_sa_micro, n_microstates(), n_base);
    }

    // Use pre-allocated work matrices (allocated once in allocate_reks_matrices)
    auto C_occ = Ca_subset("SO", "OCC");  // RHF occupied orbitals for G_

    double** Cp = Ca_->pointer(0);

    // Populate C_base_ matrices for ALL base density patterns
    for (int p = 0; p < n_base; ++p) {
        double** Cbp = C_base_[p]->pointer(0);
        int n_occ_in_pattern = __builtin_popcount(p);
        int col = 0;

        // Copy core orbitals first
        for (int mu = 0; mu < nso; ++mu) {
            for (int k = 0; k < Ncore_; ++k) {
                Cbp[mu][col + k] = Cp[mu][k];
            }
        }
        col = Ncore_;

        // Add active orbitals based on pattern bits
        for (int j = 0; j < n_active; ++j) {
            if (p & (1 << j)) {
                int mo_idx = active_mo_indices_[j];
                for (int mu = 0; mu < nso; ++mu) {
                    Cbp[mu][col] = Cp[mu][mo_idx];
                }
                col++;
            }
        }

        // Zero remaining columns if any
        int expected_cols = Ncore_ + n_occ_in_pattern;
        expected_cols = std::max(1, expected_cols);
        for (int mu = 0; mu < nso; ++mu) {
            for (int k = col; k < expected_cols; ++k) {
                Cbp[mu][k] = 0.0;
            }
        }
    }

    // Handle special case: Ncore=0 with pattern 0 (empty density)
    if (Ncore_ == 0) {
        C_base_[0]->zero();
    }

    // Batch JK computation: n_base + 1 densities in one call
    // [0..n_base-1]: ALL base densities
    // [n_base]: RHF occupied for G_

    std::vector<SharedMatrix>& C_left = jk_->C_left();
    std::vector<SharedMatrix>& C_right = jk_->C_right();
    C_left.clear();
    C_right.clear();

    for (int p = 0; p < n_base; ++p) {
        C_left.push_back(C_base_[p]);
    }
    C_left.push_back(C_occ);  // Last one for RHF G_

    jk_->compute();

    // Copy references to results
    const std::vector<SharedMatrix>& J_ref = jk_->J();
    std::vector<SharedMatrix> J_vec(J_ref.begin(), J_ref.end());

    // K matrices only computed for hybrid functionals (HF exchange)
    // For pure DFT (e.g., PBE), K is not computed and K_ref is empty
    bool needs_K = functional_->is_x_hybrid() || functional_->is_x_lrc();
    std::vector<SharedMatrix> K_vec;
    if (needs_K) {
        const std::vector<SharedMatrix>& K_ref = jk_->K();
        K_vec.assign(K_ref.begin(), K_ref.end());
    }

    // Get wK for LRC (long-range corrected) functionals
    std::vector<SharedMatrix> wK_vec;
    if (functional_->is_x_lrc()) {
        const std::vector<SharedMatrix>& wK_ref = jk_->wK();
        wK_vec.assign(wK_ref.begin(), wK_ref.end());
    }

    // Handle special case: pattern 0 with Ncore=0 may have garbage
    if (Ncore_ == 0) {
        J_vec[0]->zero();
        if (needs_K && !K_vec.empty()) K_vec[0]->zero();
        if (!wK_vec.empty()) wK_vec[0]->zero();
    }

    // Save JK results for base density patterns [0..n_base-1].
    // ensure_si_microstates() reuses these so SA and SI Fock matrices come
    // from the same JK computation (required for Delta integral consistency).
    J_saved_.resize(n_base);
    K_saved_.clear();
    wK_saved_.clear();
    for (int p = 0; p < n_base; ++p) {
        J_saved_[p] = J_vec[p]->clone();
    }
    if (needs_K) {
        K_saved_.resize(n_base);
        for (int p = 0; p < n_base; ++p) {
            K_saved_[p] = K_vec[p]->clone();
        }
    }
    if (functional_->is_x_lrc()) {
        wK_saved_.resize(n_base);
        for (int p = 0; p < n_base; ++p) {
            wK_saved_[p] = wK_vec[p]->clone();
        }
    }

    // HF exchange fraction: 0.0 for pure DFT, 0.5 for BHHLYP, 1.0 for HF
    double alpha = functional_->x_alpha();

    // Build RHF J_, K_, G_ for DIIS and compute_E() compatibility
    // RHF convention: G_ = 2*J - alpha*K + V_xc (if DFT)
    J_ = J_vec[n_base];
    if (needs_K && !K_vec.empty()) {
        K_ = K_vec[n_base];
    }

    // Initialize G_ for DIIS: G_ = 2*J - alpha*K + V_xc (for RHF-like compatibility)
    // XC contribution is added later after uv_potential_ computes V_xc for average density
    G_->zero();
    G_->axpy(2.0, J_);

    // Exchange contribution - match RHF logic exactly (rhf.cc:243-257)
    // When LRC + wcombine, JK combines alpha*K + beta*wK into wK, don't add K separately
    if (functional_->is_x_hybrid() && !(functional_->is_x_lrc() && jk_->get_wcombine())) {
        G_->axpy(-alpha, K_);
    }

    // Long-range exchange contribution for range-separated functionals
    if (functional_->is_x_lrc() && !wK_vec.empty()) {
        double beta = functional_->x_beta();
        if (jk_->get_wcombine()) {
            // wK contains combined alpha*K + beta*wK
            G_->axpy(-1.0, wK_vec[n_base]);
        } else {
            // Add LR exchange separately
            G_->axpy(-beta, wK_vec[n_base]);
        }
    }

    // Build Fock matrices for SA microstates only
    // F^sigma_L = H + J_total_L - alpha*K^sigma_L + V_xc_L
    // where J_total = J^alpha + J^beta, K^sigma uses the sigma density

    // XC support: compute spin-polarized V_xc for each SA microstate via UV potential.
    // This properly handles open-shell microstates where D_alpha != D_beta.
    bool needs_xc = functional_->needs_xc();

    if (needs_xc && uv_potential_) {
        if (reks_debug_ >= 2) {
            outfile->Printf("  Computing spin-polarized XC for %d SA microstates (UV)...\n", n_sa_micro);
        }

        // First, compute V_xc for the REKS average density Da_ (for G_ and finalize compatibility)
        // This ensures RHO_A etc are populated for finalize_energy()
        // UV with D_alpha = D_beta gives V_alpha = V_beta (closed-shell case)
        uv_potential_->set_D({Da_, Da_});
        uv_potential_->compute_V({Va_, Vb_});

        // Add XC contribution to G_ for DIIS compatibility
        // G_ = 2*J - alpha*K + V_xc (RHF-like form for DIIS)
        // Va_ = Vb_ here since we passed identical alpha/beta densities
        G_->add(Va_);

        // Compute spin-polarized XC for SA microstates only
        for (int L = 0; L < n_sa_micro; ++L) {
            // Build total density for debug output
            D_total_micro_[L]->copy(D_alpha_micro_[L]);
            D_total_micro_[L]->add(D_beta_micro_[L]);

            // Zero V_xc matrices before computing
            V_xc_alpha_micro_[L]->zero();
            V_xc_beta_micro_[L]->zero();

            // Spin-polarized XC: pass separate alpha and beta densities
            // UV handles the spin-polarized functional correctly
            uv_potential_->set_D({D_alpha_micro_[L], D_beta_micro_[L]});
            uv_potential_->compute_V({V_xc_alpha_micro_[L], V_xc_beta_micro_[L]});

            // Get XC energy from quadrature
            E_xc_micro_[L] = uv_potential_->quadrature_values()["FUNCTIONAL"];

            if (reks_debug_ >= 2) {
                outfile->Printf("    L=%d: tr(D_alpha)=%.6f, tr(D_beta)=%.6f, E_xc=%.10f\n",
                               L, D_alpha_micro_[L]->trace(), D_beta_micro_[L]->trace(), E_xc_micro_[L]);
            }
        }
    }

    for (int L = 0; L < n_sa_micro; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);

        // JK batch index = pattern index (identity mapping — all n_base patterns in batch)
        // J_total = J_alpha + J_beta
        J_work_->copy(J_vec[alpha_idx]);
        J_work_->add(J_vec[beta_idx]);

        // F^sigma = H + J_total
        F_alpha_micro_[L]->copy(H_);
        F_alpha_micro_[L]->add(J_work_);
        F_beta_micro_[L]->copy(H_);
        F_beta_micro_[L]->add(J_work_);

        // Exchange contribution - must match RHF logic (rhf.cc:243-257)
        // When LRC + wcombine, K is already combined into wK, don't add K separately
        // For pure DFT (no HF exchange), K_vec is empty - skip this block
        if (functional_->is_x_hybrid() && !K_vec.empty()) {
            if (!(functional_->is_x_lrc() && jk_->get_wcombine())) {
                F_alpha_micro_[L]->axpy(-alpha, K_vec[alpha_idx]);
                F_beta_micro_[L]->axpy(-alpha, K_vec[beta_idx]);
            }
        }

        // Long-range exchange contribution for range-separated functionals
        if (functional_->is_x_lrc() && !wK_vec.empty()) {
            double beta = functional_->x_beta();
            if (jk_->get_wcombine()) {
                // wK contains combined alpha*K + beta*wK
                F_alpha_micro_[L]->axpy(-1.0, wK_vec[alpha_idx]);
                F_beta_micro_[L]->axpy(-1.0, wK_vec[beta_idx]);
            } else {
                // Add LR exchange separately
                F_alpha_micro_[L]->axpy(-beta, wK_vec[alpha_idx]);
                F_beta_micro_[L]->axpy(-beta, wK_vec[beta_idx]);
            }
        }

        // Add spin-polarized XC potentials to Fock matrices
        if (needs_xc && uv_potential_) {
            F_alpha_micro_[L]->add(V_xc_alpha_micro_[L]);
            F_beta_micro_[L]->add(V_xc_beta_micro_[L]);
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Microstate Fock Matrices (SA only) ===\n");
        outfile->Printf("  Exchange scaling alpha = %.4f\n", alpha);
        outfile->Printf("  Number of base densities in JK batch: %d\n", n_base);

        // Compare with RHF Fock for validation
        Fa_->copy(H_);
        Fa_->add(G_);
        double tr_rhf = Fa_->trace();
        outfile->Printf("  RHF Fock: tr(Fa_RHF) = %15.10f\n", tr_rhf);

        for (int L = 0; L < n_sa_micro; ++L) {
            double tr_alpha = F_alpha_micro_[L]->trace();
            double tr_beta = F_beta_micro_[L]->trace();

            int alpha_idx = active_space_->get_alpha_base_idx(L);
            int beta_idx = active_space_->get_beta_base_idx(L);

            outfile->Printf("  L=%d: base_idx(alpha=%d, beta=%d), tr(F^alpha)=%15.10f, tr(F^beta)=%15.10f\n",
                           L, alpha_idx, beta_idx, tr_alpha, tr_beta);
        }
    }
}

// ---------------------------------------------------------------------------
// Post-SCF: Compute SI-only microstates (L=n_sa..n_total-1)
// ---------------------------------------------------------------------------

void REKS::ensure_si_microstates() const {
    // Lazy computation: only runs once per SCF
    if (si_microstates_ready_) return;

    int n_sa = active_space_->n_sa_microstates();
    int n_total = active_space_->n_microstates();

    // If all microstates are SA (e.g., REKS(2,2)), nothing to do
    if (n_sa >= n_total) {
        si_microstates_ready_ = true;
        return;
    }

    // Cast away const for post-SCF computation (same pattern as optimize_inter_pair_fons)
    auto* self = const_cast<REKS*>(this);

    outfile->Printf("\n  Computing SI-only microstates (L=%d-%d) post-SCF...\n", n_sa, n_total - 1);

    int nso = nsopi_[0];
    int nmo = Ca_->colspi()[0];

    int n_base = active_space_->n_base_densities();

    // Verify saved JK results exist from build_microstate_focks()
    if ((int)J_saved_.size() < n_base) {
        throw PSIEXCEPTION("ensure_si_microstates: J_saved_ not populated. "
                           "build_microstate_focks() must run before this.");
    }

    bool needs_K = functional_->is_x_hybrid() || functional_->is_x_lrc();
    bool needs_xc = functional_->needs_xc();
    double alpha_hfx = functional_->x_alpha();

    // Step 1: Build microstate densities for SI microstates
    // (base densities are already current from the last SCF iteration)
    for (int L = n_sa; L < n_total; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);
        self->D_alpha_micro_[L]->copy(self->base_densities_[alpha_idx]);
        self->D_beta_micro_[L]->copy(self->base_densities_[beta_idx]);
    }

    // Step 2: XC for SI microstates only (SA microstate XC is from SCF)
    if (needs_xc && uv_potential_) {
        for (int L = n_sa; L < n_total; ++L) {
            self->D_total_micro_[L]->copy(self->D_alpha_micro_[L]);
            self->D_total_micro_[L]->add(self->D_beta_micro_[L]);

            self->V_xc_alpha_micro_[L]->zero();
            self->V_xc_beta_micro_[L]->zero();

            self->uv_potential_->set_D({self->D_alpha_micro_[L], self->D_beta_micro_[L]});
            self->uv_potential_->compute_V({self->V_xc_alpha_micro_[L], self->V_xc_beta_micro_[L]});
            self->E_xc_micro_[L] = self->uv_potential_->quadrature_values()["FUNCTIONAL"];

            if (reks_debug_ >= 2) {
                outfile->Printf("    SI L=%d: tr(D_alpha)=%.6f, tr(D_beta)=%.6f, E_xc=%.10f\n",
                               L, self->D_alpha_micro_[L]->trace(),
                               self->D_beta_micro_[L]->trace(), self->E_xc_micro_[L]);
            }
        }
    }

    // Step 3: Build Fock matrices for SI microstates using SAVED JK results.
    // Using the same J/K as build_microstate_focks() guarantees numerical
    // consistency between SA and SI Fock matrices. This is critical because
    // compute_delta_integrals_3() mixes F_MO from both SA and SI microstates.
    for (int L = n_sa; L < n_total; ++L) {
        int alpha_idx = active_space_->get_alpha_base_idx(L);
        int beta_idx = active_space_->get_beta_base_idx(L);

        self->J_work_->copy(J_saved_[alpha_idx]);
        self->J_work_->add(J_saved_[beta_idx]);

        self->F_alpha_micro_[L]->copy(H_);
        self->F_alpha_micro_[L]->add(self->J_work_);
        self->F_beta_micro_[L]->copy(H_);
        self->F_beta_micro_[L]->add(self->J_work_);

        if (needs_K && !K_saved_.empty()) {
            if (!(functional_->is_x_lrc() && self->jk_->get_wcombine())) {
                self->F_alpha_micro_[L]->axpy(-alpha_hfx, K_saved_[alpha_idx]);
                self->F_beta_micro_[L]->axpy(-alpha_hfx, K_saved_[beta_idx]);
            }
        }

        if (functional_->is_x_lrc() && !wK_saved_.empty()) {
            double beta_lrc = functional_->x_beta();
            if (self->jk_->get_wcombine()) {
                self->F_alpha_micro_[L]->axpy(-1.0, wK_saved_[alpha_idx]);
                self->F_beta_micro_[L]->axpy(-1.0, wK_saved_[beta_idx]);
            } else {
                self->F_alpha_micro_[L]->axpy(-beta_lrc, wK_saved_[alpha_idx]);
                self->F_beta_micro_[L]->axpy(-beta_lrc, wK_saved_[beta_idx]);
            }
        }

        if (needs_xc && uv_potential_) {
            self->F_alpha_micro_[L]->add(self->V_xc_alpha_micro_[L]);
            self->F_beta_micro_[L]->add(self->V_xc_beta_micro_[L]);
        }
    }

    // Step 4: Compute E_micro for SI microstates only.
    // SA microstate energies (E_micro_[0..n_sa-1]) are kept from the SCF.
    double E_nuc = nuclearrep_;
    for (int L = n_sa; L < n_total; ++L) {
        SharedMatrix Da = self->D_alpha_micro_[L];
        SharedMatrix Db = self->D_beta_micro_[L];
        SharedMatrix Fa = self->F_alpha_micro_[L];
        SharedMatrix Fb = self->F_beta_micro_[L];

        double E_1e = Da->vector_dot(H_) + Db->vector_dot(H_);
        double E_Fa = Da->vector_dot(Fa);
        double E_Fb = Db->vector_dot(Fb);
        double E_2e = 0.5 * (E_Fa + E_Fb - E_1e);
        self->E_micro_[L] = E_1e + E_2e + E_nuc;

        if (needs_xc && uv_potential_) {
            double tr_D_Vxc = Da->vector_dot(self->V_xc_alpha_micro_[L])
                            + Db->vector_dot(self->V_xc_beta_micro_[L]);
            double xc_correction = self->E_xc_micro_[L] - 0.5 * tr_D_Vxc;
            self->E_micro_[L] += xc_correction;
        }

        if (reks_debug_ >= 1) {
            outfile->Printf("    SI E_micro[%d] = %20.12f\n", L, self->E_micro_[L]);
        }
    }

    // Step 5: AO->MO transforms for SI microstates.
    // CRITICAL: Use Ca_fock_transform_ (saved in form_F()) instead of Ca_.
    // After form_F(), the SCF loop calls form_C() (diagonalization + phase-fixing)
    // and form_D() (localization), which modify Ca_. The SA microstate F_MO were
    // computed with the pre-form_C Ca_, so SI F_MO must use the same Ca_ for
    // consistency in compute_delta_integrals_3() which mixes SA and SI F_MO.
    if (!Ca_fock_transform_) {
        throw PSIEXCEPTION("ensure_si_microstates: Ca_fock_transform_ not set. "
                           "form_F() must run before this.");
    }
    double** Cp_mo = Ca_fock_transform_->pointer(0);
    double** Tp = self->Temp_work_->pointer(0);
    int N = nso;

    for (int L = n_sa; L < n_total; ++L) {
        double** Fa_AO = self->F_alpha_micro_[L]->pointer(0);
        double** Fa_MO = self->F_alpha_MO_[L]->pointer(0);
        C_DGEMM('N', 'N', N, N, N, 1.0, Fa_AO[0], N, Cp_mo[0], nmo, 0.0, Tp[0], N);
        C_DGEMM('T', 'N', N, N, N, 1.0, Cp_mo[0], nmo, Tp[0], N, 0.0, Fa_MO[0], N);

        double** Fb_AO = self->F_beta_micro_[L]->pointer(0);
        double** Fb_MO = self->F_beta_MO_[L]->pointer(0);
        C_DGEMM('N', 'N', N, N, N, 1.0, Fb_AO[0], N, Cp_mo[0], nmo, 0.0, Tp[0], N);
        C_DGEMM('T', 'N', N, N, N, 1.0, Cp_mo[0], nmo, Tp[0], N, 0.0, Fb_MO[0], N);
    }

    si_microstates_ready_ = true;
    outfile->Printf("  SI microstates computed: %d microstates, using saved JK\n",
                    n_total - n_sa);
}

// ---------------------------------------------------------------------------
// Compute Microstate Energies (Filatov 2024, Eq. 5)
// ---------------------------------------------------------------------------

void REKS::compute_microstate_energies() {
    // E_L = tr(D^alpha_L * H) + tr(D^beta_L * H)
    //     + 0.5 * [tr(D^alpha_L * G^alpha_L) + tr(D^beta_L * G^beta_L)]
    //     + E_nuc + E_xc_correction
    // where G^sigma = F^sigma - H = J - alpha*K^sigma + V_xc
    //
    // XC correction: The Fock matrix energy includes 0.5*tr(D*V_xc), but
    // the actual XC energy is E_xc from quadrature. So we need to correct:
    // E_xc_correction = E_xc - 0.5*tr(D_total*V_xc)

    // Use nuclearrep_ directly - energies_["Nuclear"] is not set in REKS
    // (unlike RHF::compute_E() which sets it)
    double E_nuc = nuclearrep_;
    bool needs_xc = functional_->needs_xc();
    double alpha = functional_->x_alpha();

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  Microstate energy computation:\n");
        outfile->Printf("  E_nuc = %.10f, needs_xc = %d, alpha = %.4f\n", E_nuc, needs_xc, alpha);
    }

    // Only compute energies for SA microstates during SCF.
    // SI microstate energies are computed post-SCF by ensure_si_microstates().
    int n_micro = n_sa_microstates();
    for (int L = 0; L < n_micro; ++L) {
        SharedMatrix Da = D_alpha_micro_[L];
        SharedMatrix Db = D_beta_micro_[L];
        SharedMatrix Fa = F_alpha_micro_[L];
        SharedMatrix Fb = F_beta_micro_[L];

        // One-electron energy: tr(D^alpha * H) + tr(D^beta * H)
        double E_1e = Da->vector_dot(H_) + Db->vector_dot(H_);

        // Two-electron energy from Fock matrices:
        // E_2e = 0.5 * [tr(D^alpha * (F^alpha - H)) + tr(D^beta * (F^beta - H))]
        //      = 0.5 * [tr(D^alpha * F^alpha) + tr(D^beta * F^beta) - E_1e]
        double E_Fa = Da->vector_dot(Fa);
        double E_Fb = Db->vector_dot(Fb);
        double E_2e = 0.5 * (E_Fa + E_Fb - E_1e);

        E_micro_[L] = E_1e + E_2e + E_nuc;

        // XC energy correction for DFT (spin-polarized)
        // The Fock matrix trick gives: 0.5*tr(D*V_xc) instead of E_xc
        // For spin-polarized: tr(D*V_xc) = tr(D_alpha*V_alpha) + tr(D_beta*V_beta)
        // Correction = E_xc - 0.5*tr(D*V_xc)
        if (needs_xc && uv_potential_) {
            double tr_D_Vxc = D_alpha_micro_[L]->vector_dot(V_xc_alpha_micro_[L])
                            + D_beta_micro_[L]->vector_dot(V_xc_beta_micro_[L]);
            double xc_correction = E_xc_micro_[L] - 0.5 * tr_D_Vxc;

            if (reks_debug_ >= 2) {
                outfile->Printf("  L=%d: E_1e=%.10f, E_2e=%.10f, E_nuc=%.10f\n", L, E_1e, E_2e, E_nuc);
                outfile->Printf("        E_micro(before XC)=%.10f\n", E_micro_[L]);
                outfile->Printf("        E_xc=%.10f, tr(D*Vxc)=%.10f, 0.5*tr=%.10f\n",
                               E_xc_micro_[L], tr_D_Vxc, 0.5*tr_D_Vxc);
                outfile->Printf("        xc_correction=%.10f\n", xc_correction);
            }

            E_micro_[L] += xc_correction;

            if (reks_debug_ >= 2) {
                outfile->Printf("        E_micro(after XC)=%.10f\n", E_micro_[L]);
            }
        }
    }

    if (reks_debug_ >= 2) {
        outfile->Printf("  Microstate energies: E[0]=%.10f E[1]=%.10f E[2]=%.10f E[3]=%.10f\n",
                        E_micro_[0], E_micro_[1], E_micro_[2], E_micro_[3]);
    }

    if (reks_debug_ >= 1) {
        print_microstate_energies();
    }
}

// ---------------------------------------------------------------------------
// RexSolver - Newton-Raphson FON Optimization
// ---------------------------------------------------------------------------

void REKS::rex_solver() {
    // Optimize FON variables to minimize E_SA = sum_L FACT_L * C_L(FON) * E_L
    //
    // For REKS(2,2): 1 variable (n_r), constraint n_s = 2 - n_r
    // For REKS(4,4): 2 variables (n_a, n_b), constraints n_d = 2 - n_a, n_c = 2 - n_b
    //
    // Uses Newton-Raphson optimization with gradient and Hessian from active_space_.

    // Skip if E_micro_ not yet computed (first SCF iteration with SAD guess)
    if (std::abs(E_micro_[0]) < reks::constants::ENERGY_THRESHOLD &&
        std::abs(E_micro_[1]) < reks::constants::ENERGY_THRESHOLD) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  RexSolver: skipping (E_micro not yet computed)\n");
        }
        return;
    }

    int n_pairs = active_space_->n_pairs();

    if (n_pairs == 1) {
        // REKS(2,2): single FON variable
        rex_solver_22();
    } else if (n_pairs == 2) {
        // REKS(4,4): two FON variables
        // FON_SOLVER levels: 1=Fast(NR), 2=Balanced(TR), 3=Robust(TR+MS)
        if (reks_debug_ >= 1 && iteration_ == 1) {
            outfile->Printf("\n  ================================================================================\n");
            outfile->Printf("  REKS(4,4) FON Solver Configuration\n");
            outfile->Printf("  ================================================================================\n");
            outfile->Printf("  FON_SOLVER level: %d", fon_solver_level_);
            if (fon_solver_level_ == 0) outfile->Printf(" (Original: HAM-DIAG + NR)\n");
            else if (fon_solver_level_ == 1) outfile->Printf(" (Legacy: Newton-Raphson)\n");
            else if (fon_solver_level_ == 2) outfile->Printf(" (Balanced: Trust-Region)\n");
            else if (fon_solver_level_ == 3) outfile->Printf(" (Robust: Trust-Region + Multi-Start)\n");
            else outfile->Printf(" (Adaptive: Continuation + Early-Transition)\n");
            if (reks_enforce_symmetry_) {
                outfile->Printf("  Symmetry enforcement: ENABLED (n_a = n_b)\n");
            }
            outfile->Printf("  ================================================================================\n");
        }

        if (fon_solver_level_ == 0) {
            // FON_SOLVER=0: Original algorithm (HAM-DIAG + NR every iteration)
            rex_solver_44_original();
        } else if (fon_solver_level_ >= 4) {
            // FON_SOLVER=4: Adaptive solver
            adaptive_fon_solver_44();
        } else if (fon_solver_level_ >= 3 && reks_multi_start_) {
            // FON_SOLVER=3: Adaptive Multi-Start
            trust_region_fon_optimizer_44_adaptive();
        } else if (use_trust_region_44_) {
            // FON_SOLVER=2: Trust-Region Augmented Hessian method
            trust_region_fon_optimizer_44();
        } else {
            // FON_SOLVER=1: Legacy Newton-Raphson with heuristics
            rex_solver_44();
        }
    } else {
        throw PSIEXCEPTION("RexSolver: unsupported number of GVB pairs: " + std::to_string(n_pairs));
    }
}

// =============================================================================
// FON Solver Helper Functions
// =============================================================================

double REKS::compute_newton_step_1d(double grad, double hess, double max_step) {
    // Compute 1D Newton step: delta = -grad / hess
    // with handling of singular/indefinite Hessian

    const double hess_threshold = 1.0e-10;
    double delta;

    if (std::abs(hess) < hess_threshold) {
        // Singular Hessian: use gradient descent with max step
        delta = -std::copysign(max_step, grad);
    } else if (hess < 0) {
        // Negative curvature (saddle point): escape along gradient
        delta = -std::copysign(max_step, grad);
    } else {
        // Normal Newton step
        delta = -grad / hess;
        // Clamp to max step
        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }
    }

    return delta;
}

void REKS::apply_fon_limiting(std::vector<double>& fon,
                              const std::vector<double>& prev_fon,
                              double max_delta) {
    // Limit FON change from previous SCF iteration to ensure smooth convergence
    // This prevents oscillations when FON optimizer suggests large jumps

    if (prev_fon.empty() || fon.size() != prev_fon.size()) {
        return;  // No previous values to compare against
    }

    for (size_t i = 0; i < fon.size(); ++i) {
        double delta = fon[i] - prev_fon[i];
        if (std::abs(delta) > max_delta) {
            fon[i] = prev_fon[i] + std::copysign(max_delta, delta);
        }
    }
}

void REKS::clamp_fon_boundaries(std::vector<double>& fon) {
    // Clamp FON values to physical range [0, 2]
    // Each GVB pair has constraint n_p + n_q = 2, so individual n in [0, 2]

    for (double& n : fon) {
        n = std::clamp(n, 0.0, 2.0);
    }
}

bool REKS::check_fon_convergence(const std::vector<double>& fon,
                                  const std::vector<double>& grad,
                                  double tol) {
    // Check convergence with boundary awareness
    // At boundaries (n=0 or n=2), gradient may be non-zero but pointing
    // out of the feasible region - this is still a valid minimum

    const double boundary_eps = 1.0e-8;

    for (size_t i = 0; i < fon.size(); ++i) {
        double n = fon[i];
        double g = grad[i];

        // Interior point: gradient must be small
        if (n > boundary_eps && n < 2.0 - boundary_eps) {
            if (std::abs(g) > tol) {
                return false;  // Not converged
            }
        }
        // At lower boundary (n ~ 0): gradient should be >= 0 (pushing up)
        else if (n <= boundary_eps) {
            if (g < -tol) {
                return false;  // Gradient pushing into infeasible region
            }
        }
        // At upper boundary (n ~ 2): gradient should be <= 0 (pushing down)
        else if (n >= 2.0 - boundary_eps) {
            if (g > tol) {
                return false;  // Gradient pushing into infeasible region
            }
        }
    }

    return true;  // Converged
}

// =============================================================================

void REKS::rex_solver_22() {
    // REKS(2,2) FON optimization: single variable n_r
    //
    // TWO-PHASE SCF FOR STABLE CONVERGENCE:
    //
    // Phase 1 (iter < fon_freeze_iters_):
    //   - Freeze FON at initial value (e.g., n_r = 1.0)
    //   - Let orbitals converge to this fixed electronic state
    //   - DIIS works correctly with consistent C_L weights
    //
    // Phase 2 (iter >= fon_freeze_iters_):
    //   - Enable FON optimization
    //   - Limit FON change per SCF iteration (fon_max_delta_)
    //   - Ensures Fock matrix continuity for DIIS
    //
    // This approach is used in CASSCF and other multi-configurational methods.

    double n_r_current = get_n_r();

    // =========================================================================
    // Phase 1: Freeze FON for initial iterations
    // =========================================================================
    if (iteration_ < fon_freeze_iters_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(2,2): Phase 1 (FON frozen) ===\n");
            outfile->Printf("  Iteration %d < %d: keeping n_r = %.6f (frozen)\n",
                           iteration_, fon_freeze_iters_, n_r_current);
        }
        // Update previous FON for Phase 2 tracking
        prev_n_r_ = n_r_current;
        compute_weighting_factors();
        return;
    }

    // Mark phase transition (for potential DIIS reset)
    if (iteration_ == fon_freeze_iters_) {
        fon_phase_transition_ = true;
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === Phase transition: enabling FON optimization ===\n");
        }
    }

    // =========================================================================
    // Phase 2: Optimize FON with step limiting
    // =========================================================================

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double w_PPS = active_space_->w_PPS();
    double w_OSS = active_space_->w_OSS();

    // =========================================================================
    // Symmetry Detection: For symmetric molecules (E[0] ≈ E[1]), n_r=1 is correct
    // =========================================================================
    // When E[0] = E[1], the E_SA energy is flat with respect to n_r, making
    // gradient and Hessian both ~0. Newton-Raphson fails in this case.
    // The physically correct solution for symmetric biradical is n_r = 1.0.
    //
    // Threshold: |E[0] - E[1]| < 1e-3 Ha indicates symmetric situation
    // Use 1 mHa threshold to account for numerical noise from BOYS localization
    const double symmetry_threshold = 1.0e-3;
    double E_asymmetry = std::abs(E_micro_[0] - E_micro_[1]);

    if (E_asymmetry < symmetry_threshold) {
        // Symmetric case: E[0] ≈ E[1], set n_r = 1.0 directly
        double n_r_symmetric = 1.0;

        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(2,2): Symmetry Detected ===\n");
            outfile->Printf("  |E[0] - E[1]| = %.2e < %.2e (threshold)\n",
                           E_asymmetry, symmetry_threshold);
            outfile->Printf("  Setting n_r = 1.0 (symmetric biradical solution)\n");
        }

        // Apply FON change limiting even for symmetric solution
        double delta_from_prev = n_r_symmetric - prev_n_r_;
        if (std::abs(delta_from_prev) > fon_max_delta_) {
            n_r_symmetric = prev_n_r_ + std::copysign(fon_max_delta_, delta_from_prev);
            n_r_symmetric = std::clamp(n_r_symmetric, 0.0, 2.0);
            if (reks_debug_ >= 1) {
                outfile->Printf("  FON change limited: 1.0 -> %.6f\n", n_r_symmetric);
            }
        }

        active_space_->set_pair_fon(0, n_r_symmetric);
        compute_weighting_factors();
        prev_n_r_ = n_r_symmetric;

        if (reks_debug_ >= 1) {
            double E_SA = E_micro_[0] * w_PPS * n_r_symmetric / 2.0
                        + E_micro_[1] * w_PPS * (2.0 - n_r_symmetric) / 2.0
                        + 2.0 * E_micro_[2] * (w_OSS - 0.5 * w_PPS)
                        + 2.0 * E_micro_[3] * (0.5 * w_PPS - 0.5 * w_OSS);
            outfile->Printf("  Final: n_r = %12.8f, n_s = %12.8f, E_SA = %20.12f\n",
                           n_r_symmetric, 2.0 - n_r_symmetric, E_SA);
        }
        return;
    }

    // Lambda to compute E_SA at given n_r
    auto compute_E_SA = [&](double nr) -> double {
        double ns = 2.0 - nr;
        double x = nr * ns;
        double f = reks::f_interp(x);
        double C0 = w_PPS * nr / 2.0;
        double C1 = w_PPS * ns / 2.0;
        double C2 = w_OSS - 0.5 * w_PPS * f;
        double C3 = 0.5 * w_PPS * f - 0.5 * w_OSS;
        return C0 * E_micro_[0] + C1 * E_micro_[1]
             + 2.0 * C2 * E_micro_[2] + 2.0 * C3 * E_micro_[3];
    };

    // Multi-start optimization to find the global minimum
    // Try multiple starting points to avoid getting stuck in local minima.
    // This is essential for finding correct multi-configurational solutions.
    std::vector<double> start_points = {n_r_current, 0.5, 1.0, 1.5};

    double best_n_r = n_r_current;
    double best_E_SA = compute_E_SA(n_r_current);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === RexSolver(2,2): Phase 2 (FON optimization) ===\n");
        outfile->Printf("  E_micro: [0]=%.8f, [1]=%.8f, [2]=%.8f, [3]=%.8f\n",
                       E_micro_[0], E_micro_[1], E_micro_[2], E_micro_[3]);
        outfile->Printf("  prev_n_r = %.6f, fon_max_delta = %.4f\n",
                       prev_n_r_, fon_max_delta_);
    }

    for (double n_r_start : start_points) {
        double n_r = n_r_start;
        double n_s = 2.0 - n_r;

        if (reks_debug_ >= 1) {
            outfile->Printf("  Starting from: n_r=%10.6f, n_s=%10.6f\n", n_r, n_s);
        }

        for (int iter = 0; iter < max_iter; ++iter) {
            n_s = 2.0 - n_r;

            // Interpolating function and derivatives at x = n_r*n_s
            double x = n_r * n_s;
            double f = reks::f_interp(x);
            double df_dx = reks::df_interp(x);
            double d2f_dx2 = reks::d2f_interp(x);

            // Chain rule: df/dn_r = (df/dx) * (dx/dn_r) = (df/dx) * (n_s - n_r)
            double dx_dnr = n_s - n_r;
            double df_dnr = df_dx * dx_dnr;
            double d2f_dnr2 = d2f_dx2 * dx_dnr * dx_dnr - 2.0 * df_dx;

            // Compute C_L at current n_r
            double C0 = w_PPS * n_r / 2.0;
            double C1 = w_PPS * n_s / 2.0;
            double C2 = w_OSS - 0.5 * w_PPS * f;
            double C3 = 0.5 * w_PPS * f - 0.5 * w_OSS;

            double E_SA_current = C0 * E_micro_[0] + C1 * E_micro_[1]
                                + 2.0 * C2 * E_micro_[2] + 2.0 * C3 * E_micro_[3];

            // Energy gradient and Hessian
            double dE_dnr = (w_PPS / 2.0) * (E_micro_[0] - E_micro_[1])
                          + w_PPS * df_dnr * (E_micro_[3] - E_micro_[2]);
            double d2E_dnr2 = w_PPS * d2f_dnr2 * (E_micro_[3] - E_micro_[2]);

            // Newton-Raphson step using helper
            double delta = compute_newton_step_1d(dE_dnr, d2E_dnr2, max_step);

            // Update n_r with bounds [0.0, 2.0]
            double n_r_new = std::clamp(n_r + delta, 0.0, 2.0);
            delta = n_r_new - n_r;
            n_r = n_r_new;

            if (reks_debug_ >= 2) {
                outfile->Printf("    iter %2d: n_r=%.6f E=%.10f dE=%.2e d2E=%.2e delta=%.6f\n",
                               iter, n_r, E_SA_current, dE_dnr, d2E_dnr2, delta);
            }

            // Convergence check
            if (std::abs(delta) < tol) {
                break;
            }
        }

        // Check if this starting point gave better result
        double E_SA_final = compute_E_SA(n_r);
        if (E_SA_final < best_E_SA) {
            best_E_SA = E_SA_final;
            best_n_r = n_r;
        }

        if (reks_debug_ >= 1) {
            outfile->Printf("  Result: n_r=%.8f, E_SA=%.10f\n", n_r, E_SA_final);
        }
    }

    // =========================================================================
    // Apply FON change limiting for DIIS stability
    // =========================================================================
    // Limit the change from previous SCF iteration to fon_max_delta_
    // This ensures Fock matrices remain similar between DIIS iterations

    double delta_from_prev = best_n_r - prev_n_r_;

    if (std::abs(delta_from_prev) > fon_max_delta_) {
        double limited_n_r = prev_n_r_ + std::copysign(fon_max_delta_, delta_from_prev);
        limited_n_r = std::clamp(limited_n_r, 0.0, 2.0);

        if (reks_debug_ >= 1) {
            outfile->Printf("  FON change limited: %.6f -> %.6f (delta %.4f -> %.4f)\n",
                           best_n_r, limited_n_r, delta_from_prev, limited_n_r - prev_n_r_);
        }

        best_n_r = limited_n_r;
        best_E_SA = compute_E_SA(best_n_r);
    }

    // Update FON and weights
    active_space_->set_pair_fon(0, best_n_r);
    compute_weighting_factors();

    // Store current n_r for next iteration's delta limiting
    prev_n_r_ = best_n_r;

    if (reks_debug_ >= 1) {
        outfile->Printf("  Final: n_r = %12.8f, n_s = %12.8f, E_SA = %20.12f\n",
                        get_n_r(), get_n_s(), best_E_SA);
    }
}

std::pair<double, double> REKS::fon_hamiltonian_diag_44() {
    // =========================================================================
    // 4x4 CI Hamiltonian Diagonalization -> FON estimate
    // =========================================================================
    //
    // Pure function: returns (n_a, n_b) with no side effects on member state.
    // Based on GAMESS C-code rexslv4x4() lines 340-361 (Filatov's implementation).
    //
    // Diagonalizes the 4x4 CI Hamiltonian built from closed-shell microstate
    // energies and singlet-triplet coupling elements, then extracts FONs
    // from the ground state eigenvector.
    //
    // Used by FON_SOLVER=0 (every iteration) and FON_SOLVER=1 (initialization).

    if (E_micro_.size() < 8) {
        outfile->Printf("  [HAM-DIAG] Not enough microstates (need 8), returning n_a=n_b=1.0\n");
        return {1.0, 1.0};
    }

    // Diagonal elements: closed-shell microstate energies
    double eab = E_micro_[0];  // |a a' b b'|
    double eac = E_micro_[1];  // |a a' c c'|
    double ebd = E_micro_[2];  // |b b' d d'|
    double ecd = E_micro_[3];  // |c c' d d'|

    // Coupling elements from singlet-triplet splitting
    double dad = E_micro_[4] - E_micro_[5];  // (a,d) pair
    double dbc = E_micro_[6] - E_micro_[7];  // (b,c) pair

    // Coupling threshold check (from c-code lines 365-366)
    const double coupling_threshold = 1.0e-8;
    bool fix_na = (std::fabs(dad) <= coupling_threshold);
    bool fix_nb = (std::fabs(dbc) <= coupling_threshold);

    if (fix_na && fix_nb) {
        // Both couplings negligible -> closed-shell solution
        if (reks_debug_ >= 1) {
            outfile->Printf("  [HAM-DIAG] Weak coupling (dad=%.2e, dbc=%.2e): n_a=n_b=2.0\n", dad, dbc);
        }
        return {2.0, 2.0};
    }

    // Build 4x4 Hamiltonian (column-major for LAPACK)
    //  | eab | dbc | dad |  0  |
    //  | dbc | eac |  0  | dad |
    //  | dad |  0  | ebd | dbc |
    //  |  0  | dad | dbc | ecd |
    std::vector<double> H(16, 0.0);
    H[0]  = eab;   H[5]  = eac;   H[10] = ebd;   H[15] = ecd;
    H[1]  = dbc;   H[4]  = dbc;   // H[1,0] = H[0,1]
    H[2]  = dad;   H[8]  = dad;   // H[2,0] = H[0,2]
    H[7]  = dad;   H[13] = dad;   // H[3,1] = H[1,3]
    H[11] = dbc;   H[14] = dbc;   // H[3,2] = H[2,3]

    // Eigenvalue decomposition using LAPACK dsyev
    int n = 4;
    std::vector<double> w(4);
    std::vector<double> work(16);
    int lwork = 16;
    int info;
    info = C_DSYEV('V', 'L', n, H.data(), n, w.data(), work.data(), lwork);

    if (info != 0) {
        outfile->Printf("  [HAM-DIAG] dsyev failed, info=%d, returning n_a=n_b=1.0\n", info);
        return {1.0, 1.0};
    }

    // Extract FONs from ground state eigenvector (column 0)
    double v0 = H[0], v1 = H[1], v2 = H[2], v3 = H[3];
    double x1 = v0*v0 + v1*v1;  // FON for pair (a,d) in [0,1]
    double x2 = v0*v0 + v2*v2;  // FON for pair (b,c) in [0,1]
    double n_a = 2.0 * x1;
    double n_b = 2.0 * x2;

    // Apply coupling threshold fixes
    if (fix_na) n_a = 2.0;
    if (fix_nb) n_b = 2.0;

    // Boundary protection
    const double boundary_eps = 1.0e-9;
    n_a = std::clamp(n_a, boundary_eps, 2.0 - boundary_eps);
    n_b = std::clamp(n_b, boundary_eps, 2.0 - boundary_eps);

    if (reks_debug_ >= 1) {
        outfile->Printf("  [HAM-DIAG] E_micro[0-3]: %.6f %.6f %.6f %.6f\n",
                       eab, eac, ebd, ecd);
        outfile->Printf("  [HAM-DIAG] dad=%.6f dbc=%.6f -> n_a=%.6f n_b=%.6f\n",
                       dad, dbc, n_a, n_b);
    }

    return {n_a, n_b};
}

void REKS::initialize_fon_from_hamiltonian_44() {
    // Wrapper: calls fon_hamiltonian_diag_44() and applies side effects.
    // Used by FON_SOLVER=1 for one-time initialization at iteration 2.

    auto [n_a, n_b] = fon_hamiltonian_diag_44();

    // Apply side effects: set FON, update weights, update history
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    outfile->Printf("\n  [HAM-DIAG init] n_a=%.6f n_b=%.6f\n", n_a, n_b);
}

std::tuple<double, double, double> REKS::optimize_fon_44_newton(double start_na, double start_nb) {
    // =========================================================================
    // Simple 2D Newton-Raphson optimization from a single starting point
    // =========================================================================
    //
    // Used by multi-start FON solver for REKS(4,4).
    // Stateless: no oscillation detection, no complex line search.
    // Each call is independent - finds local minimum from the given start point.
    //
    // Returns: (optimized_na, optimized_nb, E_PPS)

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double n_a = start_na;
    double n_b = start_nb;

    for (int iter = 0; iter < max_iter; ++iter) {
        // Set current FON for energy/gradient computation
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);

        // Gradient [dE_PPS/dn_a, dE_PPS/dn_b]
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware gradient (at boundary, zero outward components)
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        // Convergence check
        double eff_grad_norm = std::sqrt(eff_grad_na * eff_grad_na + eff_grad_nb * eff_grad_nb);
        if (eff_grad_norm < tol * 10.0) break;

        // Hessian 2x2
        std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);
        double H_aa = hess[0], H_ab = hess[1], H_bb = hess[3];
        double det = H_aa * H_bb - H_ab * H_ab;

        double delta_na, delta_nb;

        if (std::abs(det) > 1e-10 && det > 0) {
            // Regular 2D Newton step: delta = -H^{-1} * grad
            delta_na = -(H_bb * grad[0] - H_ab * grad[1]) / det;
            delta_nb = -(H_aa * grad[1] - H_ab * grad[0]) / det;
        } else {
            // Singular/indefinite Hessian: gradient descent fallback
            double grad_norm = std::sqrt(grad[0] * grad[0] + grad[1] * grad[1]);
            if (grad_norm > 1e-10) {
                delta_na = -grad[0] / grad_norm * max_step;
                delta_nb = -grad[1] / grad_norm * max_step;
            } else {
                break;  // Zero gradient, done
            }
        }

        // Step limiting
        double step_norm = std::sqrt(delta_na * delta_na + delta_nb * delta_nb);
        if (step_norm > max_step) {
            delta_na *= max_step / step_norm;
            delta_nb *= max_step / step_norm;
        }

        // Update with bounds [0, 2]
        n_a = std::clamp(n_a + delta_na, 0.0, 2.0);
        n_b = std::clamp(n_b + delta_nb, 0.0, 2.0);
    }

    // Compute final energy
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    double E_PPS = active_space_->compute_energy_PPS(E_micro_);

    return {n_a, n_b, E_PPS};
}

void REKS::rex_solver_44() {
    // REKS(4,4) FON optimization: two variables (n_a, n_b)
    //
    // Uses 4x4 CI Hamiltonian diagonalization for initial guess (every call)
    // followed by Newton-Raphson refinement (like c-code rexslv4x4).
    //
    // Uses 2D Newton-Raphson with gradient [dE/dn_a, dE/dn_b]
    // and 2x2 Hessian [d2E/dn_a^2, d2E/dn_a dn_b; d2E/dn_b dn_a, d2E/dn_b^2]
    //
    // Constraints: n_d = 2 - n_a, n_c = 2 - n_b

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // DEBUG: Always print entry info for FON_SOLVER=1
    outfile->Printf("\n  [rex_solver_44] iter=%d n_a=%.4f n_b=%.4f prev_na=%.4f prev_nb=%.4f fon_max_delta=%.3f\n",
                   iteration_, n_a, n_b, prev_n_a_, prev_n_b_, fon_max_delta_);

    // =========================================================================
    // Hamiltonian Diagonalization for Initial FON Guess (ONCE after localization)
    // =========================================================================
    // HAM-DIAG provides physically motivated initial guess from 4x4 CI Hamiltonian.
    // Done ONCE after orbital localization (iteration >= 2).
    //
    // NOTE: C-code does HAM-DIAG every call, but in PSI4 this destabilizes SCF
    // because orbitals change significantly between iterations for problematic
    // geometries. So we do HAM-DIAG once, then use previous FON as starting point.

    if (!fon_initialized_44_) {
        // Before localization (iteration_ < 2): keep FONs frozen at n=1.0
        if (iteration_ < 2) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [HAM-DIAG] Waiting for localization (iteration %d < 2), keeping n_a=n_b=1.0\n", iteration_);
            }
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // After localization (iteration_ >= 2): initialize FON
        // Check if user provided initial FON values (for geometry scan continuation)
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            // User-provided initial FON values for smooth PES scans
            active_space_->set_pair_fon(0, reks_initial_na_);
            active_space_->set_pair_fon(1, reks_initial_nb_);
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [FON-INIT] Using user-provided initial FON: n_a=%.6f, n_b=%.6f\n",
                               reks_initial_na_, reks_initial_nb_);
            }
        } else {
            // Default: HAM-DIAG initialization
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;
        }
        fon_initialized_44_ = true;
    }

    // NOTE: "Shake-it-up" hack removed - multi-start covers the (0.5, 0.5) starting point

    // =========================================================================
    // Coupling check (optional) - Fix FON if coupling is negligible
    // =========================================================================
    // If coupling element Delta_ad or Delta_bc is close to zero, fix corresponding FON.
    // This is from Filatov's original code: if(fabs(dad)<=1.e-8) *x1 = one;
    if (reks_coupling_threshold_ > 0.0 && static_cast<int>(E_micro_.size()) >= 8) {
        // Approximate coupling from microstate energies:
        //   L=4,5: (a,d) pair (singlet, triplet)
        //   L=6,7: (b,c) pair (singlet, triplet)
        double E_closed = (E_micro_[0] + E_micro_[1] + E_micro_[2] + E_micro_[3]) / 4.0;
        double E_coup_ad = (E_micro_[4] + E_micro_[5]) / 2.0;
        double E_coup_bc = (E_micro_[6] + E_micro_[7]) / 2.0;

        double dad = std::abs(E_coup_ad - E_closed);
        double dbc = std::abs(E_coup_bc - E_closed);

        if (dad < reks_coupling_threshold_) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Coupling dad=%.2e < threshold: fixing n_a=2.0\n", dad);
            }
            n_a = 2.0;
            active_space_->set_pair_fon(0, n_a);
            compute_weighting_factors();
        }
        if (dbc < reks_coupling_threshold_) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Coupling dbc=%.2e < threshold: fixing n_b=2.0\n", dbc);
            }
            n_b = 2.0;
            active_space_->set_pair_fon(1, n_b);
            compute_weighting_factors();
        }
    }

    // =========================================================================
    // FON Optimization (Newton-Raphson)
    // =========================================================================
    //
    // Uses Newton-Raphson for 2D optimization of (n_a, n_b) with:
    // - Step size limiting (max_step = 0.2)
    // - Boundary handling (0 <= n <= 2)
    // - Oscillation detection for gradient descent fallback

    // Skip optimization if FONs are frozen due to oscillation detection
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(4,4): FON frozen (oscillation), skipping optimization ===\n");
            outfile->Printf("  Frozen FONs: n_a=%.6f, n_b=%.6f\n", n_a, n_b);
        }
        compute_weighting_factors();
        return;
    }

    // =========================================================================
    // Symmetry Detection: For symmetric molecules, set FON = 1.0 directly
    // =========================================================================
    // When E_PPS is flat w.r.t. FON, gradient and Hessian are ~0.
    // Newton-Raphson fails. Detect symmetry and set correct solution.
    //
    // Gradient at symmetric point (n_a = n_b = 1.0):
    //   dE_PPS/dn_a = (1/4)*((E[0] + E[1]) - (E[2] + E[3]))
    //   dE_PPS/dn_b = (1/4)*((E[0] + E[2]) - (E[1] + E[3]))
    //
    // Symmetry conditions (gradient = 0):
    //   Pair (a,d): (E[0] + E[1]) ≈ (E[2] + E[3])
    //   Pair (b,c): (E[0] + E[2]) ≈ (E[1] + E[3])

    const double symmetry_threshold = 1.0e-3;  // 1 mHa, same as REKS(2,2)

    double E_ad_asymmetry = std::abs((E_micro_[0] + E_micro_[1]) - (E_micro_[2] + E_micro_[3]));
    double E_bc_asymmetry = std::abs((E_micro_[0] + E_micro_[2]) - (E_micro_[1] + E_micro_[3]));

    bool symmetric_ad = (E_ad_asymmetry < symmetry_threshold);
    bool symmetric_bc = (E_bc_asymmetry < symmetry_threshold);

    if (symmetric_ad || symmetric_bc) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === RexSolver(4,4): Symmetry Detected ===\n");
            outfile->Printf("  E_ad_asymmetry = %.2e (threshold %.2e) -> %s\n",
                           E_ad_asymmetry, symmetry_threshold,
                           symmetric_ad ? "SYMMETRIC" : "asymmetric");
            outfile->Printf("  E_bc_asymmetry = %.2e (threshold %.2e) -> %s\n",
                           E_bc_asymmetry, symmetry_threshold,
                           symmetric_bc ? "SYMMETRIC" : "asymmetric");
        }

        double n_a_target = symmetric_ad ? 1.0 : n_a;
        double n_b_target = symmetric_bc ? 1.0 : n_b;

        // Apply FON change limiting (same as REKS(2,2))
        if (symmetric_ad) {
            double delta = n_a_target - prev_n_a_;
            if (std::abs(delta) > fon_max_delta_) {
                n_a_target = prev_n_a_ + std::copysign(fon_max_delta_, delta);
                n_a_target = std::clamp(n_a_target, 0.0, 2.0);
            }
            active_space_->set_pair_fon(0, n_a_target);
            prev_n_a_ = n_a_target;
            n_a = n_a_target;
        }

        if (symmetric_bc) {
            double delta = n_b_target - prev_n_b_;
            if (std::abs(delta) > fon_max_delta_) {
                n_b_target = prev_n_b_ + std::copysign(fon_max_delta_, delta);
                n_b_target = std::clamp(n_b_target, 0.0, 2.0);
            }
            active_space_->set_pair_fon(1, n_b_target);
            prev_n_b_ = n_b_target;
            n_b = n_b_target;
        }

        compute_weighting_factors();

        if (reks_debug_ >= 1) {
            double E_PPS = active_space_->compute_energy_PPS(E_micro_);
            outfile->Printf("  Final: n_a=%.6f n_b=%.6f E_PPS=%.10f\n",
                           active_space_->pair(0).fon_p,
                           active_space_->pair(1).fon_p, E_PPS);
        }

        // If BOTH pairs are symmetric, skip multi-start entirely
        if (symmetric_ad && symmetric_bc) {
            return;
        }
        // Otherwise continue with multi-start optimization for the asymmetric pair(s)
    }

    // =========================================================================
    // FON Optimization Strategy (like FON_SOLVER=3)
    // =========================================================================
    // When orbitals are unstable (large FON changes):
    //   - Single Trust-Region from current FON (avoid multi-start pitfalls)
    //   - Multi-start finds boundaries when orbitals are bad
    //
    // When orbitals are stable (small FON changes):
    //   - Multi-start to ensure global minimum is found

    // Save starting FON values to compute change after optimization
    double n_a_start = n_a;
    double n_b_start = n_b;

    // Dynamic stability check based on FON change from PREVIOUS iteration
    // prev_fon_change_ tells us how much FON changed last time
    const double fon_stable_threshold = 0.2;  // FON change < 0.2 means stable
    const int min_iterations_for_multistart = 5;  // Minimum iterations before multi-start

    bool orbitals_unstable = (iteration_ < min_iterations_for_multistart) ||
                             (prev_fon_change_ > fon_stable_threshold);

    if (orbitals_unstable) {
        reks::FONStartPoint start(n_a, n_b, "CURRENT");
        reks::FONSolution sol = optimize_from_start_44(start, 0);

        if (sol.converged) {
            // Check for boundary solution
            bool at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);

            if (at_boundary) {
                // Force towards diradical when orbitals are unstable
                outfile->Printf("  [unstable] Boundary (%.4f,%.4f), prev_change=%.3f, forcing diradical\n",
                               sol.n_a, sol.n_b, prev_fon_change_);
                // Interpolate towards (1.0, 1.0)
                double alpha = 0.5;  // Damping factor
                n_a = n_a + alpha * (1.0 - n_a);
                n_b = n_b + alpha * (1.0 - n_b);
            } else {
                n_a = sol.n_a;
                n_b = sol.n_b;
            }

            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            compute_weighting_factors();

            // Compute FON change for this iteration (for next iteration's decision)
            double fon_change = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);

            outfile->Printf("  [single-TR] iter %d, prev_change=%.3f, this_change=%.3f: (%.4f, %.4f) E_PPS=%.10f%s\n",
                           iteration_, prev_fon_change_, fon_change, n_a, n_b,
                           active_space_->compute_energy_PPS(E_micro_),
                           at_boundary ? " [BOUNDARY]" : "");

            // Update for next iteration
            prev_n_a_ = n_a;
            prev_n_b_ = n_b;
            // If boundary force was applied, signal instability for next iteration
            // This prevents premature switch to multi-start
            prev_fon_change_ = at_boundary ? 1.0 : fon_change;

            // Update pre-swap history (single-TR doesn't do swaps, so pre-swap = final)
            prev_prev_pre_swap_n_a_ = prev_pre_swap_n_a_;
            prev_prev_pre_swap_n_b_ = prev_pre_swap_n_b_;
            prev_pre_swap_n_a_ = n_a;
            prev_pre_swap_n_b_ = n_b;
            return;
        }
    }

    // =========================================================================
    // Multi-Start FON Optimization (when orbitals are stable)
    // =========================================================================
    // Fixed grid of starting points covering FON space [0,2]x[0,2]
    // Used when FON change < 0.2 and iteration >= 5 (orbitals stabilized)

    // Use Trust-Region optimization from multiple starting points
    std::vector<reks::FONStartPoint> start_points = {
        reks::FONStartPoint(n_a, n_b, "CURRENT"),
        reks::FONStartPoint(1.0, 1.0, "DIRADICAL"),
        reks::FONStartPoint(0.5, 0.5, "STRONG_OS"),
        reks::FONStartPoint(1.5, 1.5, "MILD_OS"),
        reks::FONStartPoint(0.5, 1.5, "MIXED_1"),
        reks::FONStartPoint(1.5, 0.5, "MIXED_2"),
    };

    double best_na = n_a;
    double best_nb = n_b;
    double best_E_PPS = active_space_->compute_energy_PPS(E_micro_);
    bool boundary_fallback_triggered = false;  // Track if all solutions hit boundary

    // DEBUG: Always print multi-start info
    outfile->Printf("  [multi-start-TR] %zu points, init E_PPS=%.10f\n", start_points.size(), best_E_PPS);

    // Track all converged solutions
    std::vector<reks::FONSolution> solutions;

    for (size_t i = 0; i < start_points.size(); ++i) {
        // Use Trust-Region optimizer (same as FON_SOLVER=3)
        reks::FONSolution sol = optimize_from_start_44(start_points[i], static_cast<int>(i));

        if (!sol.converged) continue;

        double dist = std::sqrt(std::pow(sol.n_a - prev_n_a_, 2) + std::pow(sol.n_b - prev_n_b_, 2));

        // Check if solution is at boundary (closed-shell artifact)
        bool at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);

        solutions.push_back(sol);

        // DEBUG: Always print each result
        outfile->Printf("    [%zu] %s (%.2f,%.2f) -> (%.4f,%.4f) E=%.10f dist=%.3f%s%s\n",
                       i, start_points[i].name.c_str(), start_points[i].n_a, start_points[i].n_b,
                       sol.n_a, sol.n_b, sol.E_PPS, dist,
                       (sol.E_PPS < best_E_PPS - 1e-12) ? " *BEST*" : "",
                       at_boundary ? " [BOUNDARY]" : "");

        // Skip boundary solutions - track if we found any interior solution
        if (!at_boundary && sol.E_PPS < best_E_PPS - 1e-12) {
            best_E_PPS = sol.E_PPS;
            best_na = sol.n_a;
            best_nb = sol.n_b;
        }
    }

    // Check if ANY interior solution was found in the entire set
    bool found_any_interior = false;
    for (const auto& sol : solutions) {
        bool sol_at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);
        if (!sol_at_boundary) {
            found_any_interior = true;
            break;
        }
    }

    // CRITICAL FIX: If ALL solutions are at boundary, fallback to diradical (1.0, 1.0)
    // This prevents getting stuck at wrong FON when orbitals are bad
    if (!found_any_interior) {
        // Check if prev_n is also at boundary or far from diradical
        bool prev_at_boundary = (prev_n_a_ < 0.1 || prev_n_a_ > 1.9 ||
                                 prev_n_b_ < 0.1 || prev_n_b_ > 1.9);
        double prev_dist_from_diradical = std::sqrt(std::pow(prev_n_a_ - 1.0, 2) +
                                                     std::pow(prev_n_b_ - 1.0, 2));

        if (prev_at_boundary || prev_dist_from_diradical > 0.8) {
            // Don't trust prev_n - fallback to diradical
            outfile->Printf("  [boundary-fallback] ALL solutions at boundary, prev_n=(%.4f,%.4f) unreliable\n",
                           prev_n_a_, prev_n_b_);
            outfile->Printf("  [boundary-fallback] Using diradical fallback: (1.0, 1.0)\n");
            best_na = 1.0;
            best_nb = 1.0;
            best_E_PPS = active_space_->compute_energy_PPS(E_micro_);  // Will be recalculated
            boundary_fallback_triggered = true;  // Signal instability
        } else {
            // prev_n is reasonable - use it with damping towards diradical
            double damp_factor = 0.3;  // Slowly pull towards diradical
            best_na = prev_n_a_ + damp_factor * (1.0 - prev_n_a_);
            best_nb = prev_n_b_ + damp_factor * (1.0 - prev_n_b_);
            outfile->Printf("  [boundary-fallback] All boundary, damping prev (%.4f,%.4f) -> (%.4f,%.4f)\n",
                           prev_n_a_, prev_n_b_, best_na, best_nb);
            boundary_fallback_triggered = true;  // Signal instability
        }
    }

    // Continuity check: if best solution is far from prev, look for closer alternative
    // This prevents oscillations when orbitals are not yet converged
    // NOTE: Only consider interior solutions for continuity (not boundary)
    double best_dist = std::sqrt(std::pow(best_na - prev_n_a_, 2) + std::pow(best_nb - prev_n_b_, 2));
    const double continuity_threshold = 1.0;  // Max FON jump before considering continuity
    const double energy_tolerance = 0.01;     // 10 mHa tolerance for continuity preference

    if (best_dist > continuity_threshold && iteration_ < 15) {
        // Look for solution closer to prev with similar energy (interior only)
        for (const auto& sol : solutions) {
            bool sol_at_boundary = (sol.n_a < 0.05 || sol.n_a > 1.95 || sol.n_b < 0.05 || sol.n_b > 1.95);
            double sol_dist = std::sqrt(std::pow(sol.n_a - prev_n_a_, 2) + std::pow(sol.n_b - prev_n_b_, 2));
            if (!sol_at_boundary &&
                sol_dist < continuity_threshold &&
                sol.E_PPS < best_E_PPS + energy_tolerance) {
                outfile->Printf("  [continuity] Preferring closer interior solution: (%.4f,%.4f) E=%.10f dist=%.3f\n",
                               sol.n_a, sol.n_b, sol.E_PPS, sol_dist);
                best_na = sol.n_a;
                best_nb = sol.n_b;
                best_E_PPS = sol.E_PPS;
                break;
            }
        }
    }

    // Apply best solution
    n_a = best_na;
    n_b = best_nb;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    // DEBUG: Always print selected solution
    double this_fon_change = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);
    outfile->Printf("  [multi-start] iter %d, prev_change=%.3f, this_change=%.3f: (%.4f, %.4f) E_PPS=%.10f\n",
                   iteration_, prev_fon_change_, this_fon_change, n_a, n_b, best_E_PPS);

    // Save previous values for later use
    double saved_prev_n_a = prev_n_a_;
    double saved_prev_n_b = prev_n_b_;

    // Save PRE-SWAP values for oscillation detection (swap-invariant)
    // These will be compared to detect oscillations regardless of swap state
    double pre_swap_n_a = n_a;
    double pre_swap_n_b = n_b;

    // =========================================================================
    // Apply FON change limiting for DIIS stability
    // =========================================================================
    // Limit the change from previous SCF iteration to fon_max_delta_
    // This ensures Fock matrices remain similar between DIIS iterations

    double delta_a_from_prev = n_a - saved_prev_n_a;
    double delta_b_from_prev = n_b - saved_prev_n_b;

    bool limited = false;
    if (!fon_oscillation_frozen_) {  // Don't limit if frozen
        if (std::abs(delta_a_from_prev) > fon_max_delta_) {
            n_a = saved_prev_n_a + std::copysign(fon_max_delta_, delta_a_from_prev);
            n_a = std::clamp(n_a, 0.0, 2.0);
            limited = true;
        }
        if (std::abs(delta_b_from_prev) > fon_max_delta_) {
            n_b = saved_prev_n_b + std::copysign(fon_max_delta_, delta_b_from_prev);
            n_b = std::clamp(n_b, 0.0, 2.0);
            limited = true;
        }
    }

    if (limited) {
        // Update active space with limited FONs
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);
        compute_weighting_factors();

        // DEBUG: Always print FON limiting
        outfile->Printf("  [FON-LIMIT] delta_a=%.4f delta_b=%.4f -> limited to n_a=%.4f n_b=%.4f\n",
                       delta_a_from_prev, delta_b_from_prev, n_a, n_b);
    }

    // =========================================================================
    // Orbital Swap for Convergence (from Filatov's original GAMESS code)
    // =========================================================================
    // "Flipped occupations (a stronger occupied orb is above) are bad for convergence!"
    // When x < 0.5 (n < 1.0), the virtual orbital is more occupied than the occupied one.
    // Swap them to put the more occupied orbital in the "occupied" position.
    const double swap_tol = 1.0 - 1e-4;  // n < 1.0 means swap needed

    if (n_a < swap_tol) {
        // Swap orbitals a and d
        // Active orbital indices: a=0, b=1, c=2, d=3 (relative to Ncore_ start)
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;

        // Swap columns in Ca_
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }

        // Transform FON: n_a -> 2 - n_a
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);

        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_a < 1.0, swapped orbitals %d<->%d, n_a -> %.6f\n",
                           a_idx + 1, d_idx + 1, n_a);
        }
    }

    if (n_b < swap_tol) {
        // Swap orbitals b and c
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;

        // Swap columns in Ca_
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }

        // Transform FON: n_b -> 2 - n_b
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);

        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_b < 1.0, swapped orbitals %d<->%d, n_b -> %.6f\n",
                           b_idx + 1, c_idx + 1, n_b);
        }
    }

    // Recompute weights after potential swap
    compute_weighting_factors();

    // =========================================================================
    // FON Oscillation Detection and Handling (using PRE-SWAP values)
    // =========================================================================
    // Detect 2-cycle oscillations: FON alternates between two states.
    // Use PRE-SWAP values to be invariant to orbital swap (n -> 2-n).
    // When detected, freeze at the lower-energy state.

    // Use larger threshold to catch real oscillations (observed amplitude 0.1-0.5)
    const double oscillation_threshold = 0.15;

    if (iteration_ >= 5 && !fon_oscillation_frozen_) {  // Start detection after warmup
        // Use PRE-SWAP values for comparison - these are swap-invariant
        // pre_swap_n_a/b are the values BEFORE orbital swap this iteration
        double diff_a_2ago = std::abs(pre_swap_n_a - prev_prev_pre_swap_n_a_);
        double diff_b_2ago = std::abs(pre_swap_n_b - prev_prev_pre_swap_n_b_);
        double diff_a_1ago = std::abs(pre_swap_n_a - prev_pre_swap_n_a_);
        double diff_b_1ago = std::abs(pre_swap_n_b - prev_pre_swap_n_b_);

        bool oscillation_detected = false;
        // True 2-cycle oscillation:
        // - current ~ 2-ago (diff_2ago small)
        // - current != 1-ago (diff_1ago large)
        // - diff_2ago << diff_1ago (clearly alternating, not just noisy)
        if (diff_a_2ago < oscillation_threshold && diff_a_1ago > oscillation_threshold * 0.5 &&
            diff_a_2ago < diff_a_1ago * 0.4) {
            oscillation_detected = true;
        }
        if (diff_b_2ago < oscillation_threshold && diff_b_1ago > oscillation_threshold * 0.5 &&
            diff_b_2ago < diff_b_1ago * 0.4) {
            oscillation_detected = true;
        }

        if (oscillation_detected) {
            fon_oscillation_count_++;
            outfile->Printf("  [oscillation] count=%d pre_swap: n_a 2-ago=%.4f 1-ago=%.4f now=%.4f\n",
                           fon_oscillation_count_, prev_prev_pre_swap_n_a_, prev_pre_swap_n_a_, pre_swap_n_a);
            outfile->Printf("                        n_b 2-ago=%.4f 1-ago=%.4f now=%.4f\n",
                           prev_prev_pre_swap_n_b_, prev_pre_swap_n_b_, pre_swap_n_b);

            // If oscillation persists for 3 consecutive iterations, freeze at average
            if (fon_oscillation_count_ >= 3) {
                // Average the pre-swap values (swap-invariant)
                double avg_pre_swap_a = (pre_swap_n_a + prev_pre_swap_n_a_ + prev_prev_pre_swap_n_a_) / 3.0;
                double avg_pre_swap_b = (pre_swap_n_b + prev_pre_swap_n_b_ + prev_prev_pre_swap_n_b_) / 3.0;

                // Apply same swap logic as normal: if avg < 1, swap to 2-avg
                if (avg_pre_swap_a < 1.0 - 1e-4) {
                    avg_pre_swap_a = 2.0 - avg_pre_swap_a;
                }
                if (avg_pre_swap_b < 1.0 - 1e-4) {
                    avg_pre_swap_b = 2.0 - avg_pre_swap_b;
                }

                n_a = avg_pre_swap_a;
                n_b = avg_pre_swap_b;
                fon_oscillation_frozen_ = true;
                // Update active space with frozen FONs
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                compute_weighting_factors();
                outfile->Printf("  [FON FROZEN] at average: n_a=%.6f n_b=%.6f (from pre_swap avg %.4f, %.4f)\n",
                               n_a, n_b, avg_pre_swap_a, avg_pre_swap_b);
            }
        } else {
            fon_oscillation_count_ = 0;  // Reset counter if no oscillation
        }
    }

    // Update history for next iteration (both post-swap and pre-swap)
    prev_prev_n_a_ = saved_prev_n_a;
    prev_prev_n_b_ = saved_prev_n_b;
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Update pre-swap history
    prev_prev_pre_swap_n_a_ = prev_pre_swap_n_a_;
    prev_prev_pre_swap_n_b_ = prev_pre_swap_n_b_;
    prev_pre_swap_n_a_ = pre_swap_n_a;
    prev_pre_swap_n_b_ = pre_swap_n_b;

    // Compute and save FON change for next iteration's stability decision
    // Use saved_prev (before limiting/swap) to measure actual optimization change
    prev_fon_change_ = std::abs(n_a - n_a_start) + std::abs(n_b - n_b_start);

    // Override if all solutions hit boundary - signal instability for next iteration
    // This forces next iteration to use single-TR with boundary force
    if (boundary_fallback_triggered) {
        prev_fon_change_ = 1.0;
        outfile->Printf("  [boundary-fallback] Setting prev_fon_change=1.0 to force single-TR next iter\n");
    }

    // =========================================================================
    // OSS1 FON Optimization: Optimize n'_a (oss1_fon_a_) for OSS1 configuration
    // =========================================================================
    // OSS1 and OSS2 use separate FON optimization loops (n'_a and n'_b)

    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = active_space_->get_oss1_fon_a();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS1(E_micro_);
        double hess = active_space_->compute_hessian_OSS1(E_micro_);

        // Boundary-aware convergence check
        double eff_grad = grad;
        if (oss1_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss1_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (reks_debug_ >= 2) {
                outfile->Printf("    OSS1 iter %2d: n'_a=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss1_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            // Near-singular or positive (wrong curvature) Hessian: use gradient descent
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            // Newton-Raphson: delta = -grad/hess
            delta = -grad / hess;
        }

        // Damping
        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss1_fon_new = std::clamp(oss1_fon + delta, 0.0, 2.0);
        delta = oss1_fon_new - oss1_fon;
        oss1_fon = oss1_fon_new;

        active_space_->set_oss1_fon_a(oss1_fon);

        if (reks_debug_ >= 2) {
            double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
            outfile->Printf("    OSS1 iter %2d: n'_a=%.6f E_OSS1=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss1_fon, E_OSS1, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // OSS2 FON Optimization: Optimize n'_b (oss2_fon_b_) for OSS2 configuration
    // =========================================================================
    double oss2_fon = active_space_->get_oss2_fon_b();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === RexSolver(4,4): OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS2(E_micro_);
        double hess = active_space_->compute_hessian_OSS2(E_micro_);

        // Boundary-aware convergence check
        double eff_grad = grad;
        if (oss2_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss2_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) {
            if (reks_debug_ >= 2) {
                outfile->Printf("    OSS2 iter %2d: n'_b=%.6f |eff_grad|=%.2e CONVERGED\n",
                               iter, oss2_fon, std::abs(eff_grad));
            }
            break;
        }

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            // Near-singular or positive (wrong curvature) Hessian: use gradient descent
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            // Newton-Raphson: delta = -grad/hess
            delta = -grad / hess;
        }

        // Damping
        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss2_fon_new = std::clamp(oss2_fon + delta, 0.0, 2.0);
        delta = oss2_fon_new - oss2_fon;
        oss2_fon = oss2_fon_new;

        active_space_->set_oss2_fon_b(oss2_fon);

        if (reks_debug_ >= 2) {
            double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
            outfile->Printf("    OSS2 iter %2d: n'_b=%.6f E_OSS2=%.10f |grad|=%.2e hess=%.2e\n",
                           iter, oss2_fon, E_OSS2, std::abs(grad), hess);
        }

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // Recompute combined SA weights after all FON optimizations
    // =========================================================================
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
        double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
        double w_pps = active_space_->w_PPS();
        double w_oss = active_space_->w_OSS();
        double E_SA = w_pps * E_PPS + w_oss * E_OSS1 + w_oss * E_OSS2;

        double n_d = active_space_->pair(0).fon_q;
        double n_c = active_space_->pair(1).fon_q;
        outfile->Printf("\n  === 3SA-REKS(4,4) Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        n_a, n_d, n_b, n_c);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps, w_oss);
    }
}

// ===========================================================================
// FON_SOLVER=0: HAM-DIAG + NR at Every SCF Iteration
// ===========================================================================
// NR: Published in all 4 Filatov papers (2016-2024)
// HAM-DIAG: Unpublished GAMESS implementation detail (rexslv4x4)
//
// At each SCF iteration:
//   1. HAM-DIAG: 4x4 CI diag -> physics-based FON estimate
//   2. NR: Refine to E_PPS minimum (all 20 microstates, f_interp)
//   3. Delta limiting: cap FON change for DIIS stability
//   4. Orbital swap: ensure n >= 1.0 convention
//   5. OSS1/OSS2: optimize n'_a, n'_b independently
// ===========================================================================

void REKS::rex_solver_44_original() {
    int n_pairs = active_space_->n_pairs();
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // Phase 1: Wait for orbital localization (iter < 2)
    // Orbitals are not yet localized, so E_micro are meaningless.
    // Keep FON at 1.0 (symmetric point, all weights non-negative).
    if (iteration_ < 2) {
        active_space_->set_pair_fon(0, 1.0);
        active_space_->set_pair_fon(1, 1.0);
        compute_weighting_factors();
        return;
    }

    // Phase 2a: HAM-DIAG -- get FON from 4x4 CI Hamiltonian
    auto [ham_na, ham_nb] = fon_hamiltonian_diag_44();

    // EMA damping to prevent FON oscillation at dissociation.
    // At stretched geometries, HAM-DIAG oscillates between n and 2-n due to
    // orbital-FON coupling. EMA smoothing: nr = alpha*ham + (1-alpha)*prev.
    // With alpha=0.5, oscillating values (e.g., 0.6 and 1.4) converge to 1.0.
    // NR refinement is SKIPPED: it minimizes E_PPS (minimum at n=2.0),
    // undoing the open-shell character that SA orbitals provide.
    const double fon_alpha = 0.5;
    double nr_na = fon_alpha * ham_na + (1.0 - fon_alpha) * prev_n_a_;
    double nr_nb = fon_alpha * ham_nb + (1.0 - fon_alpha) * prev_n_b_;

    if (reks_debug_ >= 1) {
        outfile->Printf("  [FON_SOLVER=0] iter=%d HAM-DIAG: (%.6f, %.6f) damped: (%.6f, %.6f)\n",
                       iteration_, ham_na, ham_nb, nr_na, nr_nb);
    }

    // Phase 2c: FON change limiting (DIIS stability)
    double delta_a = nr_na - prev_n_a_;
    double delta_b = nr_nb - prev_n_b_;
    bool limited = false;

    if (std::abs(delta_a) > fon_max_delta_) {
        nr_na = prev_n_a_ + std::copysign(fon_max_delta_, delta_a);
        limited = true;
    }
    if (std::abs(delta_b) > fon_max_delta_) {
        nr_nb = prev_n_b_ + std::copysign(fon_max_delta_, delta_b);
        limited = true;
    }
    nr_na = std::clamp(nr_na, 0.0, 2.0);
    nr_nb = std::clamp(nr_nb, 0.0, 2.0);

    if (limited && reks_debug_ >= 1) {
        outfile->Printf("  [FON-LIMIT] delta=(%.4f, %.4f) -> limited to (%.4f, %.4f)\n",
                       delta_a, delta_b, nr_na, nr_nb);
    }

    // Apply FON
    n_a = nr_na;
    n_b = nr_nb;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);
    compute_weighting_factors();

    // Phase 2d: Orbital swap (from Filatov's GAMESS code)
    // When n < 1.0: virtual is more occupied than occupied -> swap them
    const double swap_tol = 1.0 - 1e-4;

    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_a < 1.0, swapped %d<->%d, n_a -> %.6f\n",
                           a_idx + 1, d_idx + 1, n_a);
        }
    }

    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Orbital swap] n_b < 1.0, swapped %d<->%d, n_b -> %.6f\n",
                           b_idx + 1, c_idx + 1, n_b);
        }
    }

    compute_weighting_factors();

    // Update history for next iteration's delta limiting
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // =========================================================================
    // OSS1 FON Optimization: Optimize n'_a for OSS1 configuration
    // =========================================================================
    const int max_iter = reks::constants::FON_MAX_ITER;
    const double tol = reks::constants::FON_TOL;
    const double max_step = reks::constants::FON_MAX_STEP;

    double oss1_fon = active_space_->get_oss1_fon_a();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS1 FON Optimization ===\n");
        outfile->Printf("  Initial n'_a=%.6f\n", oss1_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS1(E_micro_);
        double hess = active_space_->compute_hessian_OSS1(E_micro_);

        double eff_grad = grad;
        if (oss1_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss1_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) break;

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss1_fon_new = std::clamp(oss1_fon + delta, 0.0, 2.0);
        oss1_fon = oss1_fon_new;
        active_space_->set_oss1_fon_a(oss1_fon);

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // OSS2 FON Optimization: Optimize n'_b for OSS2 configuration
    // =========================================================================
    double oss2_fon = active_space_->get_oss2_fon_b();

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === FON_SOLVER=0: OSS2 FON Optimization ===\n");
        outfile->Printf("  Initial n'_b=%.6f\n", oss2_fon);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        double grad = active_space_->compute_gradient_OSS2(E_micro_);
        double hess = active_space_->compute_hessian_OSS2(E_micro_);

        double eff_grad = grad;
        if (oss2_fon >= 2.0 - 1e-10 && grad < 0.0) eff_grad = 0.0;
        if (oss2_fon <= 1e-10 && grad > 0.0) eff_grad = 0.0;

        if (std::abs(eff_grad) < tol * 10.0) break;

        double delta;
        if (std::abs(hess) < reks::constants::HESSIAN_THRESHOLD || hess > 0.0) {
            delta = -std::copysign(max_step * 0.5, eff_grad);
            if (std::abs(eff_grad) < 1e-10) delta = 0.0;
        } else {
            delta = -grad / hess;
        }

        if (std::abs(delta) > max_step) {
            delta = std::copysign(max_step, delta);
        }

        double oss2_fon_new = std::clamp(oss2_fon + delta, 0.0, 2.0);
        oss2_fon = oss2_fon_new;
        active_space_->set_oss2_fon_b(oss2_fon);

        if (std::abs(delta) < tol) break;
    }

    // =========================================================================
    // Recompute combined SA weights after all FON optimizations
    // =========================================================================
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS_final = active_space_->compute_energy_PPS(E_micro_);
        double E_OSS1 = active_space_->compute_energy_OSS1(E_micro_);
        double E_OSS2 = active_space_->compute_energy_OSS2(E_micro_);
        double w_pps = active_space_->w_PPS();
        double w_oss = active_space_->w_OSS();
        double E_SA = w_pps * E_PPS_final + w_oss * E_OSS1 + w_oss * E_OSS2;

        double n_d = active_space_->pair(0).fon_q;
        double n_c = active_space_->pair(1).fon_q;
        outfile->Printf("\n  === FON_SOLVER=0 Final Results ===\n");
        outfile->Printf("  PPS FONs:  n_a=%12.8f, n_d=%12.8f, n_b=%12.8f, n_c=%12.8f\n",
                        n_a, n_d, n_b, n_c);
        outfile->Printf("  OSS1 FON:  n'_a=%12.8f (n'_d=%12.8f)\n",
                        oss1_fon, 2.0 - oss1_fon);
        outfile->Printf("  OSS2 FON:  n'_b=%12.8f (n'_c=%12.8f)\n",
                        oss2_fon, 2.0 - oss2_fon);
        outfile->Printf("  E_PPS  = %20.12f\n", E_PPS_final);
        outfile->Printf("  E_OSS1 = %20.12f\n", E_OSS1);
        outfile->Printf("  E_OSS2 = %20.12f\n", E_OSS2);
        outfile->Printf("  E_SA   = %20.12f  (w_PPS=%.4f, w_OSS=%.4f)\n", E_SA, w_pps, w_oss);
    }
}

// ===========================================================================
// Trust-Region FON Optimization Methods
// ===========================================================================
// Trust-Region Augmented Hessian (TRAH) method for robust FON optimization.
// Handles indefinite Hessian at saddle points via secular equation.
//
// Reference: J. Chem. Phys. 156, 204104 (2022)
// ===========================================================================

std::vector<double> REKS::solve_boundary_constrained_2d(
    double g1, double g2, double lam1, double lam2,
    const std::vector<double>& v1, const std::vector<double>& v2, double Delta)
{
    // Solve secular equation for boundary-constrained step:
    //   ||p(mu)||^2 = Delta^2  where p_i(mu) = -g_i / (lam_i + mu)
    //
    // The secular equation is: phi(mu) = Sum g_i^2/(lam_i+mu)^2 - Delta^2 = 0
    //
    // Newton iteration on phi(mu):
    //   phi'(mu) = -2 Sum g_i^2/(lam_i+mu)^3
    //   mu_new = mu - phi(mu)/phi'(mu)

    using namespace reks::constants;

    // Regularization: if both gradients are tiny, return zero step
    const double g_norm_sq = g1*g1 + g2*g2;
    if (g_norm_sq < 1e-20) {
        return {0.0, 0.0};
    }

    // Find lower bound for mu: must satisfy lam_i + mu > 0 for all i
    // For indefinite Hessian, at least one lam < 0, so mu_lower > -min(lam)
    double lam_min = std::min(lam1, lam2);
    double mu_lower = std::max(0.0, -lam_min) + 1e-10;

    // Initial guess for mu
    double mu = mu_lower + 0.1;

    // Newton iteration to solve secular equation
    for (int iter = 0; iter < TR_MAX_SECULAR_ITER; ++iter) {
        double d1 = lam1 + mu;
        double d2 = lam2 + mu;

        // Safety: avoid division by very small numbers
        if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
        if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

        // phi(mu) = g1^2/d1^2 + g2^2/d2^2 - Delta^2
        double phi = (g1*g1)/(d1*d1) + (g2*g2)/(d2*d2) - Delta*Delta;

        // Check convergence
        if (std::abs(phi) < TR_SECULAR_TOL) {
            break;
        }

        // phi'(mu) = -2*(g1^2/d1^3 + g2^2/d2^3)
        double dphi = -2.0 * ((g1*g1)/(d1*d1*d1) + (g2*g2)/(d2*d2*d2));

        // Avoid division by zero in Newton step
        if (std::abs(dphi) < 1e-20) {
            break;
        }

        // Newton step
        double dmu = -phi / dphi;
        mu += dmu;

        // Keep mu above the pole
        if (mu < mu_lower) {
            mu = mu_lower;
        }
    }

    // Compute step in eigenspace
    double d1 = lam1 + mu;
    double d2 = lam2 + mu;
    if (std::abs(d1) < 1e-15) d1 = std::copysign(1e-15, d1);
    if (std::abs(d2) < 1e-15) d2 = std::copysign(1e-15, d2);

    double p_eigen1 = -g1 / d1;
    double p_eigen2 = -g2 / d2;

    // Transform back to original space: p = V * p_eigen
    // where V = [v1, v2] (columns are eigenvectors)
    double delta_na = v1[0] * p_eigen1 + v2[0] * p_eigen2;
    double delta_nb = v1[1] * p_eigen1 + v2[1] * p_eigen2;

    return {delta_na, delta_nb};
}

std::vector<double> REKS::solve_trust_region_subproblem_2d(
    const std::vector<double>& g, const std::vector<std::vector<double>>& H, double Delta)
{
    // Solve Trust-Region subproblem for 2D case:
    //   minimize m(p) = g.p + 0.5 p.H.p
    //   subject to ||p|| <= Delta
    //
    // Cases:
    // 1. H positive definite & Newton step inside trust region -> use Newton
    // 2. H positive definite & Newton step outside -> scale to boundary
    // 3. H indefinite (det < 0) -> solve on boundary via secular equation
    // 4. H singular -> gradient descent direction

    using namespace reks::constants;

    // Extract Hessian elements
    double H11 = H[0][0], H12 = H[0][1], H22 = H[1][1];
    double g1 = g[0], g2 = g[1];

    // Compute eigendecomposition of 2x2 symmetric Hessian
    // H = V * Lam * V^T where Lam = diag(lam1, lam2)
    double trace = H11 + H22;
    double det = H11 * H22 - H12 * H12;

    // Eigenvalues: lam = (trace +/- sqrt(trace^2 - 4*det)) / 2
    double discriminant = trace * trace - 4.0 * det;
    if (discriminant < 0.0) discriminant = 0.0;  // Numerical safeguard
    double sqrt_disc = std::sqrt(discriminant);

    double lam1 = 0.5 * (trace - sqrt_disc);  // Smaller eigenvalue
    double lam2 = 0.5 * (trace + sqrt_disc);  // Larger eigenvalue

    // Eigenvectors for 2x2 symmetric matrix
    std::vector<double> v1(2), v2(2);
    if (std::abs(H12) > 1e-14) {
        // Off-diagonal is nonzero: standard eigenvector formula
        v1[0] = lam1 - H22;
        v1[1] = H12;
        double norm1 = std::sqrt(v1[0]*v1[0] + v1[1]*v1[1]);
        if (norm1 > NORM_THRESHOLD) {
            v1[0] /= norm1;
            v1[1] /= norm1;
        } else {
            v1[0] = 1.0; v1[1] = 0.0;
        }

        v2[0] = lam2 - H22;
        v2[1] = H12;
        double norm2 = std::sqrt(v2[0]*v2[0] + v2[1]*v2[1]);
        if (norm2 > NORM_THRESHOLD) {
            v2[0] /= norm2;
            v2[1] /= norm2;
        } else {
            v2[0] = 0.0; v2[1] = 1.0;
        }
    } else {
        // Diagonal matrix: eigenvectors are coordinate axes
        if (H11 <= H22) {
            v1[0] = 1.0; v1[1] = 0.0;
            v2[0] = 0.0; v2[1] = 1.0;
        } else {
            v1[0] = 0.0; v1[1] = 1.0;
            v2[0] = 1.0; v2[1] = 0.0;
            std::swap(lam1, lam2);
        }
    }

    // Transform gradient to eigenspace: g_eigen = V^T * g
    double g_eigen1 = v1[0]*g1 + v1[1]*g2;
    double g_eigen2 = v2[0]*g1 + v2[1]*g2;

    // Case 3: Indefinite Hessian (det < 0, meaning lam1 < 0 < lam2)
    if (det < -HESSIAN_THRESHOLD) {
        // Must solve on the boundary using secular equation
        return solve_boundary_constrained_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
    }

    // Case 4: Singular or near-singular Hessian
    if (std::abs(det) < HESSIAN_THRESHOLD || lam1 < HESSIAN_THRESHOLD) {
        // Use gradient descent direction, scaled to trust radius
        double g_norm = std::sqrt(g1*g1 + g2*g2);
        if (g_norm < 1e-14) {
            return {0.0, 0.0};
        }
        return {-Delta * g1 / g_norm, -Delta * g2 / g_norm};
    }

    // Cases 1 & 2: H is positive definite
    // Compute Newton step: p_N = -H^{-1} * g
    double inv_det = 1.0 / det;
    double p_newton_a = -inv_det * (H22 * g1 - H12 * g2);
    double p_newton_b = -inv_det * (-H12 * g1 + H11 * g2);

    double newton_norm = std::sqrt(p_newton_a*p_newton_a + p_newton_b*p_newton_b);

    // Case 1: Newton step is inside trust region
    if (newton_norm <= Delta) {
        return {p_newton_a, p_newton_b};
    }

    // Case 2: Newton step is outside trust region
    // Scale to the boundary: p = (Delta/||p_N||) * p_N
    // Note: For strictly convex case, this is not optimal (should use secular equation)
    // but it's a reasonable approximation that avoids the complexity
    return solve_boundary_constrained_2d(g_eigen1, g_eigen2, lam1, lam2, v1, v2, Delta);
}

void REKS::trust_region_fon_optimizer_44() {
    // Trust-Region FON optimization for REKS(4,4)
    //
    // This method replaces the Newton-Raphson optimizer with a Trust-Region
    // approach that handles indefinite Hessians robustly via the secular equation.
    //
    // Algorithm:
    // 1. Compute gradient and Hessian of E_PPS w.r.t. (n_a, n_b)
    // 2. Solve Trust-Region subproblem: min m(p) = g.p + 0.5*p.H.p  s.t. ||p|| <= Delta
    // 3. Evaluate actual vs predicted reduction
    // 4. Accept/reject step and update trust radius
    //
    // Reference: Trust-Region Augmented Hessian (TRAH)

    using namespace reks::constants;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === Trust-Region REKS(4,4): FON frozen, skipping ===\n");
        }
        compute_weighting_factors();
        return;
    }

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // =========================================================================
    // FON Initialization (same logic as rex_solver_44)
    // =========================================================================
    if (!fon_initialized_44_) {
        // Before localization (iteration_ < 2): keep FONs frozen at n=1.0
        if (iteration_ < 2) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TR] Waiting for localization (iteration %d < 2), keeping n_a=n_b=1.0\n", iteration_);
            }
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // After localization: initialize FON
        // Priority: (1) User-provided, (2) FON history prediction, (3) HAM-DIAG
        bool initialized = false;

        // (1) User-provided initial FON values
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            active_space_->set_pair_fon(0, reks_initial_na_);
            active_space_->set_pair_fon(1, reks_initial_nb_);
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            initialized = true;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [TR] Using user-provided initial FON: n_a=%.6f, n_b=%.6f\n",
                               reks_initial_na_, reks_initial_nb_);
            }
        }

        // (2) Default: HAM-DIAG initialization
        if (!initialized) {
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;
        }
        fon_initialized_44_ = true;
    }

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // Trust-Region parameters (persistent radius from member variable)
    double Delta = trust_radius_44_;

    // Store initial FON values for summary
    double n_a_initial = n_a;
    double n_b_initial = n_b;
    int fon_iters_used = 0;
    bool hessian_was_indefinite = false;

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Trust-Region) - SCF Iteration %d\n", iteration_);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f (n_d = %.6f, n_c = %.6f)\n",
                       n_a, n_b, 2.0 - n_a, 2.0 - n_b);
        outfile->Printf("  Trust radius: Delta = %.4f\n", Delta);
    }

    double E_old = compute_E_PPS_at(n_a, n_b);

    if (reks_debug_ >= 1) {
        outfile->Printf("  Initial E_PPS = %.10f Ha\n\n", E_old);
    }

    for (int iter = 0; iter < FON_MAX_ITER; ++iter) {
        // 1. Compute gradient [dE/dn_a, dE/dn_b]
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware effective gradient
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];

        // At upper bound (n~2) with negative gradient: constrained
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        // At lower bound (n~0) with positive gradient: constrained
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        double eff_grad_norm = std::sqrt(eff_grad_na*eff_grad_na + eff_grad_nb*eff_grad_nb);

        // 2. Check convergence
        if (eff_grad_norm < FON_TOL * 10.0) {
            fon_iters_used = iter;
            if (reks_debug_ >= 1) {
                outfile->Printf("  --- FON iter %2d: CONVERGED ---\n", iter);
                outfile->Printf("    n = (%.6f, %.6f), |eff_grad| = %.2e < %.2e\n",
                               n_a, n_b, eff_grad_norm, FON_TOL * 10.0);
            }
            break;
        }

        // 3. Compute Hessian [H_aa, H_ab; H_ab, H_bb]
        std::vector<double> hess_flat = active_space_->compute_hessian_PPS(E_micro_);
        std::vector<std::vector<double>> H = {
            {hess_flat[0], hess_flat[1]},
            {hess_flat[2], hess_flat[3]}
        };

        // Compute Hessian determinant and eigenvalues for diagnostics
        double det_H = H[0][0] * H[1][1] - H[0][1] * H[1][0];
        double trace_H = H[0][0] + H[1][1];
        // Eigenvalues: lam = (trace +/- sqrt(trace^2 - 4*det)) / 2
        double discriminant = trace_H * trace_H - 4.0 * det_H;
        double lambda1 = 0.0, lambda2 = 0.0;
        if (discriminant >= 0.0) {
            lambda1 = 0.5 * (trace_H - std::sqrt(discriminant));
            lambda2 = 0.5 * (trace_H + std::sqrt(discriminant));
        }
        bool is_positive_definite = (lambda1 > 0.0 && lambda2 > 0.0);
        if (!is_positive_definite) hessian_was_indefinite = true;

        if (reks_debug_ >= 1) {
            outfile->Printf("  --- FON iter %2d ---\n", iter);
            outfile->Printf("    n = (%.6f, %.6f), E_PPS = %.10f\n", n_a, n_b, E_old);
            outfile->Printf("    grad = [%+.6e, %+.6e], |g| = %.2e\n", grad[0], grad[1],
                           std::sqrt(grad[0]*grad[0] + grad[1]*grad[1]));
            outfile->Printf("    Hess = [[%+.6f, %+.6f], [%+.6f, %+.6f]]\n",
                           H[0][0], H[0][1], H[1][0], H[1][1]);
            outfile->Printf("    det(H) = %+.6e, eigenvalues = (%.4f, %.4f) %s\n",
                           det_H, lambda1, lambda2,
                           is_positive_definite ? "[positive definite]" : "[INDEFINITE]");
        }

        // 4. Solve Trust-Region subproblem
        std::vector<double> p = solve_trust_region_subproblem_2d({eff_grad_na, eff_grad_nb}, H, Delta);

        // 5. Trial point with boundary clamping
        double n_a_trial = std::clamp(n_a + p[0], 0.0, 2.0);
        double n_b_trial = std::clamp(n_b + p[1], 0.0, 2.0);

        // Actual step (may be smaller due to clamping)
        double actual_p0 = n_a_trial - n_a;
        double actual_p1 = n_b_trial - n_b;
        double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);

        // 6. Compute actual vs predicted reduction
        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual_reduction = E_old - E_new;

        // Predicted reduction from quadratic model: -g.p - 0.5*p.H.p
        double predicted_reduction = -(eff_grad_na * actual_p0 + eff_grad_nb * actual_p1)
                                    - 0.5 * (H[0][0]*actual_p0*actual_p0 + 2*H[0][1]*actual_p0*actual_p1 + H[1][1]*actual_p1*actual_p1);

        // Ratio rho = actual / predicted
        double rho = (std::abs(predicted_reduction) > 1e-15) ? actual_reduction / predicted_reduction : 0.0;

        if (reks_debug_ >= 1) {
            outfile->Printf("    step p = (%+.6f, %+.6f), |p| = %.4f, Delta = %.4f\n",
                           actual_p0, actual_p1, step_norm, Delta);
            outfile->Printf("    trial n = (%.6f, %.6f), E_trial = %.10f\n", n_a_trial, n_b_trial, E_new);
            outfile->Printf("    actual_red = %+.6e, pred_red = %+.6e, rho = %.4f\n",
                           actual_reduction, predicted_reduction, rho);
        }

        // 7. Accept/reject step and update trust radius
        const char* step_status = "";
        if (rho > TR_ETA_VERY_GOOD) {
            // Very good step: accept and increase trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
            step_status = "VERY_GOOD: accepted, Delta increased";
        } else if (rho > TR_ETA_GOOD) {
            // Good step: accept, keep trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            step_status = "GOOD: accepted";
        } else if (rho > TR_ETA_ACCEPT) {
            // Acceptable step: accept but reduce trust radius
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
            step_status = "ACCEPTABLE: accepted, Delta reduced";
        } else {
            // Bad step: reject and shrink trust radius
            Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
            step_status = "REJECTED: Delta shrunk";
        }

        fon_iters_used = iter + 1;

        if (reks_debug_ >= 1) {
            outfile->Printf("    --> %s, new Delta = %.4f\n\n", step_status, Delta);
        }

        // Check for tiny trust radius (algorithm stalled)
        if (Delta < TR_DELTA_MIN * 10.0 && step_norm < FON_TOL) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  Trust radius too small, stopping\n");
            }
            break;
        }
    }

    // Save trust radius for next SCF iteration
    trust_radius_44_ = Delta;

    // Update active space FONs
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // Orbital swap if needed (same logic as rex_solver_44)
    const double swap_tol = 1.0 - 1e-4;
    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [TR] Orbital swap a<->d, n_a -> %.6f\n", n_a);
        }
    }
    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
        if (reks_debug_ >= 1) {
            outfile->Printf("  [TR] Orbital swap b<->c, n_b -> %.6f\n", n_b);
        }
    }

    // Update prev FON history
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Recompute weights
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  FON Optimization Summary:\n");
        outfile->Printf("    FON iterations:    %d\n", fon_iters_used);
        outfile->Printf("    Hessian status:    %s\n",
                       hessian_was_indefinite ? "INDEFINITE (at some iteration)" : "positive definite");
        outfile->Printf("    Initial n:         (%.6f, %.6f)\n", n_a_initial, n_b_initial);
        outfile->Printf("    Final n:           (%.6f, %.6f)\n", n_a, n_b);
        outfile->Printf("    Change dn:         (%+.6f, %+.6f)\n", n_a - n_a_initial, n_b - n_b_initial);
        outfile->Printf("    Final E_PPS:       %.10f Ha\n", E_PPS);
        outfile->Printf("    Trust radius:      %.4f\n", trust_radius_44_);
        outfile->Printf("  ================================================================================\n\n");
    }
}

// ---------------------------------------------------------------------------
// Adaptive Trust-Region + Multi-Start (FON_SOLVER=3)
// ---------------------------------------------------------------------------

void REKS::trust_region_fon_optimizer_44_adaptive() {
    // FON_SOLVER=3: Adaptive Multi-Start
    //
    // Strategy:
    // 1. Always use Trust-Region as the primary optimizer
    // 2. Check Hessian after TR optimization
    // 3. Trigger Multi-Start ONLY when needed:
    //    - Hessian is indefinite (det < 0) -> multiple minima possible
    //    - First SCF iteration -> no prior state to trust
    //    - Large FON change (|dn| > 0.5) -> possible state switching
    //
    // This gives robustness without unnecessary computational cost.

    using namespace reks::constants;

    // Step 1: Run Trust-Region optimization (same as FON_SOLVER=2)
    trust_region_fon_optimizer_44();

    // Step 2: Check if multi-start is needed
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;
    double E_current = active_space_->compute_energy_PPS(E_micro_);

    // Compute Hessian to check for multiple minima
    std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);
    double det = hess[0] * hess[3] - hess[1] * hess[2];
    double trace = hess[0] + hess[3];
    double discriminant = trace * trace - 4.0 * det;
    double lambda1 = (trace + std::sqrt(std::max(0.0, discriminant))) / 2.0;
    double lambda2 = (trace - std::sqrt(std::max(0.0, discriminant))) / 2.0;

    // Check if multi-start needed
    bool indefinite_hessian = (det < -1e-6);  // Negative determinant = saddle point
    bool first_iteration = (iteration_ <= 2 && !fon_initialized_44_);
    bool large_fon_change = false;
    if (prev_n_a_ >= 0.0) {
        double delta_na = std::abs(n_a - prev_n_a_);
        double delta_nb = std::abs(n_b - prev_n_b_);
        large_fon_change = (delta_na > 0.5 || delta_nb > 0.5);
    }

    bool need_multi_start = indefinite_hessian || first_iteration || large_fon_change;

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Adaptive Multi-Start Check (FON_SOLVER=3) ===\n");
        outfile->Printf("    Hessian: det=%.6f, lam1=%.4f, lam2=%.4f\n", det, lambda1, lambda2);
        outfile->Printf("    Indefinite Hessian: %s\n", indefinite_hessian ? "YES" : "NO");
        outfile->Printf("    First iteration:    %s\n", first_iteration ? "YES" : "NO");
        outfile->Printf("    Large FON change:   %s\n", large_fon_change ? "YES" : "NO");
        outfile->Printf("    Multi-Start trigger: %s\n", need_multi_start ? "TRIGGERED" : "SKIPPED");
    }

    if (!need_multi_start) {
        // Trust-Region solution is good enough
        prev_n_a_ = n_a;
        prev_n_b_ = n_b;
        return;
    }

    // Step 3: Try alternative starting points
    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Multi-Start Alternative Solutions ===\n");
    }

    // Current solution (from Trust-Region)
    reks::FONSolution current;
    current.n_a = n_a;
    current.n_b = n_b;
    current.E_PPS = E_current;
    current.converged = true;
    current.classify();

    std::vector<reks::FONSolution> solutions;
    solutions.push_back(current);

    // Try diradical starting point (n=1.0, 1.0)
    if (n_a > 1.2 || n_b > 1.2) {  // Only if current is not already diradical
        reks::FONStartPoint birad_start(1.0, 1.0, "DIRADICAL");
        reks::FONSolution birad = optimize_from_start_44(birad_start, 1);
        if (birad.converged) {
            birad.classify();
            solutions.push_back(birad);
        }
    }

    // Try closed-shell starting point (n=2.0, 2.0)
    if (n_a < 1.8 || n_b < 1.8) {  // Only if current is not already closed-shell
        reks::FONStartPoint closed_start(2.0, 2.0, "CLOSED_SHELL");
        reks::FONSolution closed = optimize_from_start_44(closed_start, 2);
        if (closed.converged) {
            closed.classify();
            solutions.push_back(closed);
        }
    }

    // Remove duplicates
    std::vector<reks::FONSolution> unique;
    for (const auto& sol : solutions) {
        bool is_dup = false;
        for (const auto& u : unique) {
            if (sol.is_duplicate_of(u)) {
                is_dup = true;
                break;
            }
        }
        if (!is_dup) {
            unique.push_back(sol);
        }
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("    Solutions found: %zu unique\n", unique.size());
        for (size_t i = 0; i < unique.size(); ++i) {
            const char* char_str = unique[i].character == reks::FONCharacter::DIRADICAL ? "DIRADICAL" :
                                   unique[i].character == reks::FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                                   "MIXED";
            outfile->Printf("      [%zu] E=%.10f, n=(%.4f, %.4f), %s\n",
                           i, unique[i].E_PPS, unique[i].n_a, unique[i].n_b, char_str);
        }
    }

    // Select best solution (use criterion from options)
    reks::FONSolution selected = select_solution(unique, prev_n_a_, prev_n_b_,
                                                  reks_branch_criterion_, reks_energy_tolerance_);

    // Check if a better solution was found
    if (selected.E_PPS < E_current - 1e-8) {
        if (reks_debug_ >= 1) {
            outfile->Printf("    Multi-Start found LOWER energy solution!\n");
            outfile->Printf("      Previous: E=%.10f, n=(%.4f, %.4f)\n", E_current, n_a, n_b);
            outfile->Printf("      New:      E=%.10f, n=(%.4f, %.4f)\n",
                           selected.E_PPS, selected.n_a, selected.n_b);
        }

        // Apply better solution
        active_space_->set_pair_fon(0, selected.n_a);
        active_space_->set_pair_fon(1, selected.n_b);
        compute_weighting_factors();
    }

    // Update previous FON for next geometry
    prev_n_a_ = selected.n_a;
    prev_n_b_ = selected.n_b;
}

// ---------------------------------------------------------------------------
// Adaptive FON Solver for REKS(4,4) (FON_SOLVER=4)
// ---------------------------------------------------------------------------
// This solver uses continuation-first approach with early transition detection.
// Key features:
// - Uses FON history prediction when available (smooth PES)
// - Probes for diradical solutions when Hessian indicates transition
// - Enforces symmetry (n_a = n_b) for symmetric molecules
// - No multi-start: probing preserves continuity better

FONPhase REKS::detect_fon_phase(const std::vector<double>& grad, const std::vector<double>& hess) {
    // Detect current FON optimization phase based on Hessian analysis
    //
    // Phase detection logic:
    // - STABLE: det(H) > 0, lam_min > threshold -> well away from transition
    // - PRE_TRANSITION: det(H) > 0 but decreasing OR lam_min < threshold -> approaching transition
    // - TRANSITION: det(H) <= 0 -> at or past saddle point
    //
    // Returns phase enum for adaptive strategy selection.

    const double LAMBDA_MIN_THRESHOLD = 0.1;  // Ha^-1

    // Compute Hessian eigenvalues
    double det_H = hess[0] * hess[3] - hess[1] * hess[2];
    double trace_H = hess[0] + hess[3];
    double discriminant = trace_H * trace_H - 4.0 * det_H;

    double lambda_min = 0.0;
    if (discriminant >= 0.0) {
        lambda_min = 0.5 * (trace_H - std::sqrt(discriminant));
    }

    // Check if det(H) is decreasing (approaching transition)
    bool det_decreasing = (det_H > 0.0 && det_H < det_H_prev_ * 0.9);

    // Update previous determinant for next call
    det_H_prev_ = det_H;

    if (det_H <= 0.0) {
        return FONPhase::TRANSITION;
    } else if (lambda_min < LAMBDA_MIN_THRESHOLD || det_decreasing) {
        return FONPhase::PRE_TRANSITION;
    } else {
        return FONPhase::STABLE;
    }
}

void REKS::adaptive_fon_solver_44() {
    // Adaptive FON Solver for REKS(4,4) (FON_SOLVER=4)
    //
    // Key algorithm:
    // 1. Check FON history for prediction (continuation-first)
    // 2. Detect phase: STABLE, PRE_TRANSITION, or TRANSITION
    // 3. For PRE_TRANSITION: probe diradical solution to catch early transition
    // 4. Use Trust-Region for optimization
    // 5. Enforce symmetry if enabled (n_a = n_b for symmetric molecules)
    // 6. Quality control: reject large jumps, prefer history prediction
    //
    // Goal: Smooth E(R) and FON(R) curves for PES scans

    using namespace reks::constants;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        compute_weighting_factors();
        return;
    }

    // Constants for adaptive solver
    const double STEP_PROBE = 0.1;      // Probing step towards diradical
    const double JUMP_ALERT = 0.3;      // Warn if FON changes this much from prediction
    const double JUMP_CRITICAL = 0.5;   // Reject changes larger than this

    // Get current FONs
    double n_a = active_space_->pair(0).fon_p;
    double n_b = active_space_->pair(1).fon_p;

    // =========================================================================
    // FON Initialization
    // =========================================================================
    if (!fon_initialized_44_) {
        // Before localization: keep FONs frozen
        if (iteration_ < 2) {
            active_space_->set_pair_fon(0, 1.0);
            active_space_->set_pair_fon(1, 1.0);
            compute_weighting_factors();
            return;
        }

        // Initialize FON
        bool initialized = false;

        // (1) User-provided initial values
        if (reks_initial_na_ >= 0.0 && reks_initial_nb_ >= 0.0) {
            n_a = reks_initial_na_;
            n_b = reks_initial_nb_;
            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            initialized = true;
            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Using user-provided FON: n_a=%.6f, n_b=%.6f\n", n_a, n_b);
            }
        }

        // (2) Multi-start search: ALWAYS try multiple starting points
        // Each calculation finds the global minimum independently
        if (!initialized) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Running multi-start search\n");
            }

            // Start with HAM-DIAG initialization
            initialize_fon_from_hamiltonian_44();
            n_a = active_space_->pair(0).fon_p;
            n_b = active_space_->pair(1).fon_p;

            // Optimize from HAM-DIAG starting point (using Trust-Region)
            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            reks::FONStartPoint ham_start(n_a, n_b, "HAM_DIAG");
            reks::FONSolution ham_sol = optimize_from_start_44(ham_start, 0);

            // Also try DIRADICAL starting point (n=1.0, 1.0)
            reks::FONStartPoint birad_start(1.0, 1.0, "DIRADICAL");
            reks::FONSolution birad_sol = optimize_from_start_44(birad_start, 1);

            // Also try CLOSED_SHELL starting point (n=2.0, 2.0)
            reks::FONStartPoint closed_start(2.0, 2.0, "CLOSED_SHELL");
            reks::FONSolution closed_sol = optimize_from_start_44(closed_start, 2);

            // Collect converged solutions
            std::vector<reks::FONSolution> solutions;
            if (ham_sol.converged) solutions.push_back(ham_sol);
            if (birad_sol.converged) solutions.push_back(birad_sol);
            if (closed_sol.converged) solutions.push_back(closed_sol);

            // Helper to get name from start_id
            auto get_name = [](int start_id) -> const char* {
                switch(start_id) {
                    case 0: return "HAM_DIAG";
                    case 1: return "DIRADICAL";
                    case 2: return "CLOSED_SHELL";
                    default: return "UNKNOWN";
                }
            };

            if (reks_debug_ >= 1) {
                outfile->Printf("  [Adaptive] Multi-start results:\n");
                for (const auto& sol : solutions) {
                    outfile->Printf("    %s: E=%.8f, n_a=%.4f, n_b=%.4f\n",
                                   get_name(sol.start_id), sol.E_PPS, sol.n_a, sol.n_b);
                }
            }

            // Select the lowest energy solution
            if (!solutions.empty()) {
                auto best = std::min_element(solutions.begin(), solutions.end(),
                                            [](const reks::FONSolution& a, const reks::FONSolution& b) {
                                                return a.E_PPS < b.E_PPS;
                                            });
                n_a = best->n_a;
                n_b = best->n_b;
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] Selected %s: E=%.8f, n_a=%.4f, n_b=%.4f\n",
                                   get_name(best->start_id), best->E_PPS, n_a, n_b);
                }
            } else {
                // Fallback to HAM-DIAG if nothing converged
                initialize_fon_from_hamiltonian_44();
                n_a = active_space_->pair(0).fon_p;
                n_b = active_space_->pair(1).fon_p;
            }

            active_space_->set_pair_fon(0, n_a);
            active_space_->set_pair_fon(1, n_b);
            initialized = true;
        }
        fon_initialized_44_ = true;
    }

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // =========================================================================
    // Trust-Region Optimization with Coupling-Based Direction
    // =========================================================================
    double Delta = trust_radius_44_;
    double E_old = compute_E_PPS_at(n_a, n_b);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  ================================================================================\n");
        outfile->Printf("  REKS(4,4) FON Optimizer (Adaptive) - SCF Iteration %d\n", iteration_);
        outfile->Printf("  ================================================================================\n");
        outfile->Printf("  Initial: n_a = %.6f, n_b = %.6f, E_PPS = %.10f\n", n_a, n_b, E_old);
    }

    // =========================================================================
    // Compute coupling elements for diradical detection
    // =========================================================================
    // Coupling from singlet-triplet splitting:
    //   dad = E[4] - E[5] for (a,d) pair
    //   dbc = E[6] - E[7] for (b,c) pair
    double coupling_dad = E_micro_[4] - E_micro_[5];
    double coupling_dbc = E_micro_[6] - E_micro_[7];

    const double COUPLING_THRESHOLD = 1e-3;  // Ha - threshold for "strong" coupling
    bool prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
    bool prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);

    if (reks_debug_ >= 1) {
        outfile->Printf("  Coupling: dad=%.6f (|>%.1e? %s), dbc=%.6f (|>%.1e? %s)\n",
                       coupling_dad, COUPLING_THRESHOLD, prefer_diradical_a ? "YES" : "no",
                       coupling_dbc, COUPLING_THRESHOLD, prefer_diradical_b ? "YES" : "no");
    }

    for (int iter = 0; iter < FON_MAX_ITER; ++iter) {
        // 1. Compute gradient and Hessian
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);
        std::vector<double> hess = active_space_->compute_hessian_PPS(E_micro_);

        // Boundary-aware effective gradient
        // KEY FIX: At upper bound (n~2), allow gradient if coupling prefers diradical
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];

        // At lower bound (n~0): zero out if gradient pushes further down
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        // At upper bound (n~2): only constrain if coupling is weak (closed-shell is OK)
        // If coupling is strong, we WANT to move towards diradical
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0 && !prefer_diradical_a) {
            eff_grad_na = 0.0;
        }
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0 && !prefer_diradical_b) {
            eff_grad_nb = 0.0;
        }

        double eff_grad_norm = std::sqrt(eff_grad_na*eff_grad_na + eff_grad_nb*eff_grad_nb);

        // 2. Check convergence
        if (eff_grad_norm < FON_TOL * 10.0) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  --- FON iter %2d: CONVERGED |g|=%.2e ---\n", iter, eff_grad_norm);
            }
            break;
        }

        // 3. Detect phase and adapt strategy
        FONPhase phase = detect_fon_phase(grad, hess);

        if (reks_debug_ >= 2) {
            const char* phase_str = (phase == FONPhase::STABLE) ? "STABLE" :
                                   (phase == FONPhase::PRE_TRANSITION) ? "PRE_TRANSITION" : "TRANSITION";
            outfile->Printf("  --- FON iter %2d: phase=%s, |g|=%.2e ---\n", iter, phase_str, eff_grad_norm);
        }

        // 4. COUPLING-BASED DIRADICAL PROBING
        // If at closed-shell (n~2) but coupling is strong, probe diradical direction
        if ((n_a > 1.9 && prefer_diradical_a) || (n_b > 1.9 && prefer_diradical_b)) {
            // Probe if diradical direction lowers energy
            double n_a_probe = prefer_diradical_a && n_a > 1.9 ? std::max(n_a - STEP_PROBE, 1.0) : n_a;
            double n_b_probe = prefer_diradical_b && n_b > 1.9 ? std::max(n_b - STEP_PROBE, 1.0) : n_b;
            double E_probe = compute_E_PPS_at(n_a_probe, n_b_probe);

            if (E_probe < E_old) {
                // Diradical direction is favorable - take the step
                n_a = n_a_probe;
                n_b = n_b_probe;
                E_old = E_probe;
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] Coupling-probe accepted: n_a=%.4f, n_b=%.4f, dE=%.6f\n",
                                   n_a, n_b, E_probe - E_old);
                }
                // Update coupling after step (16-microstate scheme)
                coupling_dad = E_micro_[4] - E_micro_[5];
                coupling_dbc = E_micro_[6] - E_micro_[7];
                prefer_diradical_a = (std::abs(coupling_dad) > COUPLING_THRESHOLD);
                prefer_diradical_b = (std::abs(coupling_dbc) > COUPLING_THRESHOLD);
                continue;  // Skip trust-region step, already took a step
            }
        }

        // 5. PRE_TRANSITION: Additional probe even without strong coupling
        if (phase == FONPhase::PRE_TRANSITION && n_a > 1.9 && n_b > 1.9) {
            // We're in closed-shell but approaching transition
            // Probe if diradical direction lowers energy
            double n_probe = std::max(n_a - STEP_PROBE, 1.0);
            double E_probe = compute_E_PPS_at(n_probe, n_probe);

            if (E_probe < E_old) {
                // Diradical direction is favorable - take the step
                n_a = n_probe;
                n_b = n_probe;
                E_old = E_probe;
                active_space_->set_pair_fon(0, n_a);
                active_space_->set_pair_fon(1, n_b);
                if (reks_debug_ >= 1) {
                    outfile->Printf("  [Adaptive] PRE_TRANSITION: probe accepted, n -> %.4f\n", n_a);
                }
                continue;  // Skip trust-region step, already took a step
            }
        }

        // 5. Compute step: Trust-Region OR Coupling-Based Direction
        double n_a_trial, n_b_trial;
        double det = hess[0] * hess[3] - hess[1] * hess[2];

        // Use coupling-based direction when:
        // 1. Hessian is indefinite (det < 0), OR
        // 2. Coupling is strong AND we're far from diradical optimum
        //    This prevents Trust-Region from converging to wrong minimum
        //
        // Note: threshold 1.28 is chosen so that coupling-based direction continues
        // to push towards diradical until we're close to the correct solution (~1.26)
        bool use_coupling_direction = (det < -1e-8);
        if (!use_coupling_direction) {
            // Check if coupling is strong and we're not yet at diradical
            const double BIRAD_THRESHOLD = 1.28;  // Close to typical diradical FON
            if ((prefer_diradical_a && n_a > BIRAD_THRESHOLD) ||
                (prefer_diradical_b && n_b > BIRAD_THRESHOLD)) {
                use_coupling_direction = true;
            }
        }

        if (use_coupling_direction) {
            // =====================================================================
            // Coupling-Based Direction
            // =====================================================================
            // KEY INSIGHT (from FON_SOLVER=1): When Hessian is indefinite OR coupling
            // is strong, use physics (coupling) to guide direction:
            // - Strong coupling -> force towards n=1.0 (diradical)
            // - Weak coupling -> follow gradient (may go to closed-shell)
            const double grad_step = 0.05;

            double delta_na = 0.0, delta_nb = 0.0;

            if (prefer_diradical_a) {
                // Strong coupling: force towards n_a = 1.0
                delta_na = (n_a > 1.0) ? -grad_step : (n_a < 1.0 ? grad_step : 0.0);
            } else {
                // Weak coupling: follow gradient
                delta_na = (grad[0] > 0.0) ? -grad_step : (grad[0] < 0.0 ? grad_step : 0.0);
            }

            if (prefer_diradical_b) {
                delta_nb = (n_b > 1.0) ? -grad_step : (n_b < 1.0 ? grad_step : 0.0);
            } else {
                delta_nb = (grad[1] > 0.0) ? -grad_step : (grad[1] < 0.0 ? grad_step : 0.0);
            }

            n_a_trial = std::clamp(n_a + delta_na, 0.0, 2.0);
            n_b_trial = std::clamp(n_b + delta_nb, 0.0, 2.0);

            if (reks_debug_ >= 2) {
                outfile->Printf("  --- Coupling-based direction: det=%.2e, prefer_birad=(%d,%d), delta=(%.3f,%.3f)\n",
                               det, prefer_diradical_a, prefer_diradical_b, delta_na, delta_nb);
            }
        } else {
            // Standard Trust-Region step
            std::vector<std::vector<double>> H = {
                {hess[0], hess[1]},
                {hess[2], hess[3]}
            };
            std::vector<double> p = solve_trust_region_subproblem_2d({eff_grad_na, eff_grad_nb}, H, Delta);

            n_a_trial = std::clamp(n_a + p[0], 0.0, 2.0);
            n_b_trial = std::clamp(n_b + p[1], 0.0, 2.0);
        }

        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual_reduction = E_old - E_new;

        double actual_p0 = n_a_trial - n_a;
        double actual_p1 = n_b_trial - n_b;

        // Accept/reject logic
        if (use_coupling_direction) {
            // Coupling-based direction: always accept if energy doesn't increase
            // (no predicted_reduction calculation needed - we trust coupling)
            if (actual_reduction > -1e-12) {  // Accept if not increasing energy
                n_a = n_a_trial;
                n_b = n_b_trial;
                E_old = E_new;
            }
            // Don't adjust trust radius for coupling-based steps
        } else {
            // Standard Trust-Region with ratio test
            double predicted_reduction = -(eff_grad_na * actual_p0 + eff_grad_nb * actual_p1)
                                        - 0.5 * (hess[0]*actual_p0*actual_p0 + 2*hess[1]*actual_p0*actual_p1 + hess[3]*actual_p1*actual_p1);

            double rho = (std::abs(predicted_reduction) > 1e-15) ? actual_reduction / predicted_reduction : 0.0;

            if (rho > TR_ETA_ACCEPT) {
                n_a = n_a_trial;
                n_b = n_b_trial;
                E_old = E_new;
                if (rho > TR_ETA_VERY_GOOD) {
                    Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
                } else if (rho < TR_ETA_GOOD) {
                    double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);
                    Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
                }
            } else {
                double step_norm = std::sqrt(actual_p0*actual_p0 + actual_p1*actual_p1);
                Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
            }
        }

        if (Delta < TR_DELTA_MIN * 10.0) break;
    }

    // No post-optimization correction - coupling-based direction is handled within TR loop

    // Update FON values
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // =========================================================================
    // Symmetry Enforcement
    // =========================================================================
    if (reks_enforce_symmetry_) {
        double n_avg = (n_a + n_b) / 2.0;
        n_a = n_avg;
        n_b = n_avg;
        if (reks_debug_ >= 1) {
            outfile->Printf("  [Adaptive] Symmetry enforced: n_a = n_b = %.6f\n", n_avg);
        }
    }

    // =========================================================================
    // Finalize
    // =========================================================================
    trust_radius_44_ = Delta;
    active_space_->set_pair_fon(0, n_a);
    active_space_->set_pair_fon(1, n_b);

    // Orbital swap if needed (keep n in [1, 2] range)
    const double swap_tol = 1.0 - 1e-4;
    if (n_a < swap_tol) {
        int a_idx = Ncore_;
        int d_idx = Ncore_ + 3;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, a_idx);
            Ca_->set(i, a_idx, Ca_->get(i, d_idx));
            Ca_->set(i, d_idx, tmp);
        }
        n_a = 2.0 - n_a;
        active_space_->set_pair_fon(0, n_a);
    }
    if (n_b < swap_tol) {
        int b_idx = Ncore_ + 1;
        int c_idx = Ncore_ + 2;
        for (int i = 0; i < nso_; ++i) {
            double tmp = Ca_->get(i, b_idx);
            Ca_->set(i, b_idx, Ca_->get(i, c_idx));
            Ca_->set(i, c_idx, tmp);
        }
        n_b = 2.0 - n_b;
        active_space_->set_pair_fon(1, n_b);
    }

    // Update history
    prev_n_a_ = n_a;
    prev_n_b_ = n_b;

    // Recompute weights
    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);
        outfile->Printf("  --------------------------------------------------------------------------------\n");
        outfile->Printf("  Adaptive FON Summary: n_a = %.6f, n_b = %.6f, E_PPS = %.10f\n", n_a, n_b, E_PPS);
        outfile->Printf("  ================================================================================\n");
    }
}

// ---------------------------------------------------------------------------
// FockMicro2Macro - Coupling Operator Assembly (Filatov 2024, Eq.11-15)
// ---------------------------------------------------------------------------

void REKS::fock_micro_to_macro(int L, double Cl, double** Fa, double** Fb) {
    // Add contribution from microstate L to coupling Fock matrix F_reks_
    // Different orbital blocks have different effective Fock operators.
    //
    // Block structure:
    //   - Core-core, virtual-virtual, core-virtual: F_c = 0.5*C_L*(F_alpha + F_beta)
    //   - Active diagonal: weighted by n^sigma_i / f_i
    //   - Core-active coupling: weighted by (1-n^sigma_i) / (1-f_i)
    //   - Active-active coupling (i,j): sign(f_i - f_j) weighted
    //
    // Generalized for REKS(N,M) with N/2 active orbitals.

    int n_active = active_space_->n_orbitals();

    if (n_active == 2) {
        fock_micro_to_macro_22(L, Cl, Fa, Fb);
    } else if (n_active == 4) {
        fock_micro_to_macro_44(L, Cl, Fa, Fb);
    } else {
        throw PSIEXCEPTION("fock_micro_to_macro: unsupported number of active orbitals: "
                          + std::to_string(n_active));
    }
}

void REKS::fock_micro_to_macro_22(int L, double Cl, double** Fa, double** Fb) {
    // REKS(2,2) version: 2 active orbitals (r, s)
    //
    // Original specialized implementation for maximum efficiency.

    double** Freks = F_reks_->pointer(0);

    int active_r = active_mo_indices_[0];
    int active_s = active_mo_indices_[1];

    // Get microstate occupations
    int nra = active_space_->alpha_occ(L, 0);
    int nrb = active_space_->beta_occ(L, 0);
    int nsa = active_space_->alpha_occ(L, 1);
    int nsb = active_space_->beta_occ(L, 1);

    // Effective FONs
    double fr = active_space_->get_effective_fon(0);
    double fs = active_space_->get_effective_fon(1);

    double Wc = 0.5 * Cl;

    // Core-core block
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = i; j < Ncore_; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Virtual-virtual block
    for (int i = active_s + 1; i < nsopi_[0]; ++i) {
        for (int j = i; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Core-virtual block
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = active_s + 1; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Active diagonal
    double Wr_a = (fr > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * nra / fr : 0.0;
    double Wr_b = (fr > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * nrb / fr : 0.0;
    Freks[active_r][active_r] += Wr_a * Fa[active_r][active_r] + Wr_b * Fb[active_r][active_r];

    double Ws_a = (fs > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * nsa / fs : 0.0;
    double Ws_b = (fs > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * nsb / fs : 0.0;
    Freks[active_s][active_s] += Ws_a * Fa[active_s][active_s] + Ws_b * Fb[active_s][active_s];

    // Core-active coupling
    double omfr = 1.0 - fr;
    double Wcr_a = (omfr > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * (1 - nra) / omfr : 0.0;
    double Wcr_b = (omfr > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * (1 - nrb) / omfr : 0.0;

    double omfs = 1.0 - fs;
    double Wcs_a = (omfs > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * (1 - nsa) / omfs : 0.0;
    double Wcs_b = (omfs > reks::constants::FON_THRESHOLD) ? 0.5 * Cl * (1 - nsb) / omfs : 0.0;

    for (int c = 0; c < Ncore_; ++c) {
        Freks[c][active_r] += Wcr_a * Fa[c][active_r] + Wcr_b * Fb[c][active_r];
        Freks[c][active_s] += Wcs_a * Fa[c][active_s] + Wcs_b * Fb[c][active_s];
    }

    // Active-virtual coupling
    for (int v = active_s + 1; v < nsopi_[0]; ++v) {
        Freks[active_r][v] += Wr_a * Fa[active_r][v] + Wr_b * Fb[active_r][v];
        Freks[active_s][v] += Ws_a * Fa[active_s][v] + Ws_b * Fb[active_s][v];
    }

    // Active-active coupling (r,s)
    int signrs = (fr > fs) ? 1 : ((fr < fs) ? -1 : 0);
    double Wrs_a = Cl * (nra - nsa) * signrs;
    double Wrs_b = Cl * (nrb - nsb) * signrs;
    Freks[active_r][active_s] += Wrs_a * Fa[active_r][active_s] + Wrs_b * Fb[active_r][active_s];

    // Accumulate Lagrange multiplier for SI
    Wrs_lagr_ += Cl * (nra * Fa[active_r][active_s] + nrb * Fb[active_r][active_s]);
}

void REKS::fock_micro_to_macro_44(int L, double Cl, double** Fa, double** Fb) {
    // REKS(4,4) version: 4 active orbitals (a, b, c, d)
    //
    // Generalized from REKS(2,2) to handle 4 active orbitals.
    // Active orbital indices: a=0, b=1, c=2, d=3

    double** Freks = F_reks_->pointer(0);
    int n_active = 4;

    // Get MO indices for all active orbitals
    std::vector<int> act(n_active);
    std::vector<int> n_alpha(n_active), n_beta(n_active);
    std::vector<double> f_eff(n_active), W_diag_a(n_active), W_diag_b(n_active);

    int last_active = 0;
    int total_alpha = 0, total_beta = 0;  // Track spin polarization
    for (int i = 0; i < n_active; ++i) {
        act[i] = active_mo_indices_[i];
        n_alpha[i] = active_space_->alpha_occ(L, i);
        n_beta[i] = active_space_->beta_occ(L, i);
        total_alpha += n_alpha[i];
        total_beta += n_beta[i];
        f_eff[i] = active_space_->get_effective_fon(i);

        // Diagonal weight: 0.5 * C_L * n^sigma / f
        W_diag_a[i] = (f_eff[i] > reks::constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
        W_diag_b[i] = (f_eff[i] > reks::constants::FON_THRESHOLD) ?
                      0.5 * Cl * n_beta[i] / f_eff[i] : 0.0;

        if (act[i] > last_active) last_active = act[i];
    }

    double Wc = 0.5 * Cl;  // Core block weight

    // Core-core block (i,j < Ncore)
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = i; j < Ncore_; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Virtual-virtual block (i,j > last_active)
    for (int i = last_active + 1; i < nsopi_[0]; ++i) {
        for (int j = i; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Core-virtual block
    for (int i = 0; i < Ncore_; ++i) {
        for (int j = last_active + 1; j < nsopi_[0]; ++j) {
            Freks[i][j] += Wc * (Fa[i][j] + Fb[i][j]);
        }
    }

    // Active diagonal blocks
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        Freks[ai][ai] += W_diag_a[i] * Fa[ai][ai] + W_diag_b[i] * Fb[ai][ai];
    }

    // Core-active coupling for each active orbital
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        double omf = 1.0 - f_eff[i];
        double Wca_a = (omf > reks::constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
        double Wca_b = (omf > reks::constants::FON_THRESHOLD) ?
                       0.5 * Cl * (1 - n_beta[i]) / omf : 0.0;

        for (int c = 0; c < Ncore_; ++c) {
            Freks[c][ai] += Wca_a * Fa[c][ai] + Wca_b * Fb[c][ai];
        }
    }

    // Active-virtual coupling for each active orbital
    for (int i = 0; i < n_active; ++i) {
        int ai = act[i];
        for (int v = last_active + 1; v < nsopi_[0]; ++v) {
            Freks[ai][v] += W_diag_a[i] * Fa[ai][v] + W_diag_b[i] * Fb[ai][v];
        }
    }

    // Active-active coupling for all pairs (i,j) with i < j
    for (int i = 0; i < n_active; ++i) {
        for (int j = i + 1; j < n_active; ++j) {
            int ai = act[i];
            int aj = act[j];
            int sign_ij = (f_eff[i] > f_eff[j]) ? 1 : ((f_eff[i] < f_eff[j]) ? -1 : 0);
            double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
            double Wij_b = Cl * (n_beta[i] - n_beta[j]) * sign_ij;
            Freks[ai][aj] += Wij_a * Fa[ai][aj] + Wij_b * Fb[ai][aj];
        }
    }

    // Accumulate Lagrange multipliers for SI (REKS(4,4) has two coupling pairs)
    //
    // For REKS(4,4), there are two primary coupling pairs:
    // - W_ad (stored in Wrs_lagr_): Lagrangian for (a,d) pair
    // - W_bc (stored in Wbc_lagr_): Lagrangian for (b,c) pair
    //
    // The Lagrange multiplier is:
    //   W_pq = sum_L C_L * (n_alpha_p * F_alpha[p][q] + n_beta_p * F_beta[p][q])
    //
    // where p,q are the active orbitals in the coupling pair.

    // (a,d) pair: orbitals 0 and 3
    int a_idx = act[0];  // orbital a
    int d_idx = act[3];  // orbital d
    Wrs_lagr_ += Cl * (n_alpha[0] * Fa[a_idx][d_idx] + n_beta[0] * Fb[a_idx][d_idx]);

    // (b,c) pair: orbitals 1 and 2
    int b_idx = act[1];  // orbital b
    int c_idx = act[2];  // orbital c
    Wbc_lagr_ += Cl * (n_alpha[1] * Fa[b_idx][c_idx] + n_beta[1] * Fb[b_idx][c_idx]);

    // Inter-pair couplings for 9SI:
    // (a,c) pair: orbitals 0 and 2
    Wac_lagr_ += Cl * (n_alpha[0] * Fa[a_idx][c_idx] + n_beta[0] * Fb[a_idx][c_idx]);

    // (b,d) pair: orbitals 1 and 3
    Wbd_lagr_ += Cl * (n_alpha[1] * Fa[b_idx][d_idx] + n_beta[1] * Fb[b_idx][d_idx]);

    if (reks_debug_ >= 3) {
        outfile->Printf("  fock_micro_to_macro_44: L=%d Cl=%.6f\n", L, Cl);
        for (int i = 0; i < n_active; ++i) {
            outfile->Printf("    orb %d: act=%d n_a=%d n_b=%d f=%.6f\n",
                           i, act[i], n_alpha[i], n_beta[i], f_eff[i]);
        }
        outfile->Printf("    W_ad contribution: %.10f\n",
                       Cl * (n_alpha[0] * Fa[a_idx][d_idx] + n_beta[0] * Fb[a_idx][d_idx]));
        outfile->Printf("    W_bc contribution: %.10f\n",
                       Cl * (n_alpha[1] * Fa[b_idx][c_idx] + n_beta[1] * Fb[b_idx][c_idx]));
    }
}

void REKS::compute_inter_pair_lagrangians() const {
    // Compute inter-pair Lagrangians W_ac and W_bd for 9SI-REKS(4,4)
    //
    // The 3SA-REKS(4,4) SCF uses only microstates L=0-19 with standard
    // (a,d)/(b,c) pairing. The inter-pair Lagrangians W_ac and W_bd
    // require contributions from OSS3/OSS4 configurations which use
    // microstates L=20-27 with (a,c)/(b,d) pairing.
    //
    // For 9SI coupling matrix, we compute:
    //   W_ac = sum_L C_L^{OSS3} * FACT_L * (n^alpha_a * F^alpha_L[a,c] + n^beta_a * F^beta_L[a,c])
    //   W_bd = sum_L C_L^{OSS4} * FACT_L * (n^alpha_b * F^alpha_L[b,d] + n^beta_b * F^beta_L[b,d])
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Appendix B

    // Only for REKS(4,4)
    if (active_space_->n_pairs() < 2) {
        return;
    }

    int n_micro = n_microstates();
    if (n_micro < 28) {
        return;  // Need all 28 microstates for 9SI
    }

    // Get active orbital indices
    int a_idx = active_mo_indices_[0];
    int b_idx = active_mo_indices_[1];
    int c_idx = active_mo_indices_[2];
    int d_idx = active_mo_indices_[3];

    // Get OSS3 weights for W_ac computation
    std::vector<double> C_OSS3;
    auto* reks44 = dynamic_cast<reks::REKS44Space*>(active_space_.get());
    if (!reks44) {
        return;
    }
    reks44->get_weights_OSS3(C_OSS3);

    // Compute W_ac using OSS3 weights
    // W_ac = sum_L C_L^{OSS3} * FACT_L * (n^alpha_a * F^alpha_L[a,c] + n^beta_a * F^beta_L[a,c])
    Wac_lagr_ = 0.0;
    for (int L = 0; L < n_micro; ++L) {
        if (std::abs(C_OSS3[L]) < 1e-14) continue;

        double** Fa = F_alpha_MO_[L]->pointer(0);
        double** Fb = F_beta_MO_[L]->pointer(0);

        int na = active_space_->alpha_occ(L, 0);  // alpha occupation of orbital a
        int nb_occ = active_space_->beta_occ(L, 0);   // beta occupation of orbital a

        double fact = active_space_->get_symmetry_factor(L);
        Wac_lagr_ += fact * C_OSS3[L] * (na * Fa[a_idx][c_idx] + nb_occ * Fb[a_idx][c_idx]);
    }

    // Get OSS4 weights for W_bd computation
    std::vector<double> C_OSS4;
    reks44->get_weights_OSS4(C_OSS4);

    // Compute W_bd using OSS4 weights (same structure as W_ac)
    Wbd_lagr_ = 0.0;
    for (int L = 0; L < n_micro; ++L) {
        if (std::abs(C_OSS4[L]) < 1e-14) continue;

        double** Fa = F_alpha_MO_[L]->pointer(0);
        double** Fb = F_beta_MO_[L]->pointer(0);

        int na = active_space_->alpha_occ(L, 1);  // alpha occupation of orbital b
        int nb_occ = active_space_->beta_occ(L, 1);   // beta occupation of orbital b

        double fact = active_space_->get_symmetry_factor(L);
        Wbd_lagr_ += fact * C_OSS4[L] * (na * Fa[b_idx][d_idx] + nb_occ * Fb[b_idx][d_idx]);
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  Inter-pair Lagrangians (9SI-REKS(4,4)):\n");
        outfile->Printf("    W_ac = %15.10f\n", Wac_lagr_);
        outfile->Printf("    W_bd = %15.10f\n", Wbd_lagr_);
    }
}

void REKS::optimize_inter_pair_fons() const {
    // Optimize OSS3/OSS4 FONs and recompute W_ac/W_bd for 9SI-REKS(4,4)
    //
    // This method performs POST-SCF optimization of the inter-pair FONs:
    //   - OSS3: (a,c) is OSS pair (fixed at n_a=n_c=1), (b,d) is GVB pair
    //           Optimize m_b to minimize E_OSS3, with m_d = 2 - m_b
    //   - OSS4: (b,d) is OSS pair (fixed at n_b=n_d=1), (a,c) is GVB pair
    //           Optimize m_a to minimize E_OSS4, with m_c = 2 - m_a
    //
    // After optimization, W_ac and W_bd are recomputed with the optimized FONs.
    //
    // Reference: Filatov et al. J. Chem. Phys. 147, 064104 (2017), Sec. II.A
    //            "When building the SI secular matrix H, the FONs m'_a, m'_c
    //             and m'_b, m'_d of the OSS3 and OSS4 configurations are
    //             optimized using the 3SA-REKS(4,4) orbitals."

    // Skip if already optimized
    if (inter_pair_fons_optimized_) {
        return;
    }

    // Only for REKS(4,4)
    if (active_space_->n_pairs() < 2) {
        return;
    }

    // Ensure SI microstates are computed (needed for E_micro_[10-19])
    ensure_si_microstates();

    auto* reks44 = dynamic_cast<reks::REKS44Space*>(active_space_.get());
    if (!reks44) {
        return;
    }

    // Save initial FONs for reporting
    double mb_init = reks44->get_oss3_fon_b();
    double ma_init = reks44->get_oss4_fon_a();

    // Optimize OSS3 FON (m_b)
    double mb_opt = reks44->optimize_oss3_fon(E_micro_);

    // Optimize OSS4 FON (m_a)
    double ma_opt = reks44->optimize_oss4_fon(E_micro_);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  OSS3/OSS4 FON Optimization (POST-SCF):\n");
        outfile->Printf("    OSS3: m_b = %.6f -> %.6f (m_d = %.6f)\n",
                        mb_init, mb_opt, 2.0 - mb_opt);
        outfile->Printf("    OSS4: m_a = %.6f -> %.6f (m_c = %.6f)\n",
                        ma_init, ma_opt, 2.0 - ma_opt);

        // Report energies with optimized FONs
        double E_OSS3 = reks44->compute_energy_OSS3(E_micro_);
        double E_OSS4 = reks44->compute_energy_OSS4(E_micro_);
        outfile->Printf("    E_OSS3 = %.10f Ha\n", E_OSS3);
        outfile->Printf("    E_OSS4 = %.10f Ha\n", E_OSS4);
    }

    // Recompute W_ac and W_bd with optimized FONs
    compute_inter_pair_lagrangians();

    // Mark as optimized
    inter_pair_fons_optimized_ = true;

    if (reks_debug_ >= 1) {
        outfile->Printf("    W_ac (optimized) = %.10f\n", Wac_lagr_);
        outfile->Printf("    W_bd (optimized) = %.10f\n", Wbd_lagr_);
    }
}

// ---------------------------------------------------------------------------
// SCF Method Overrides
// ---------------------------------------------------------------------------

void REKS::form_D() {
    // 1. Build standard RHF density Da_ (needed for DIIS, convergence checks)
    RHF::form_D();

    // 1.5. Apply orbital localization
    //      Re-localization "anchors" orbitals to physical bonds.
    //      However, for tight geometries (e.g., compressed square H4), repeated
    //      localization can cause SCF oscillations. Use REKS_LOCALIZATION_FREEZE
    //      to stop re-localizing after a certain iteration.
    if (localization_type_ != "NONE") {
        bool should_localize = true;
        if (localization_freeze_iter_ > 0 && iteration_ > localization_freeze_iter_) {
            should_localize = false;
            if (reks_debug_ >= 2 && iteration_ == localization_freeze_iter_ + 1) {
                outfile->Printf("  [REKS] Localization frozen after iteration %d\n",
                               localization_freeze_iter_);
            }
        }
        if (should_localize) {
            // Save orbitals for MOM-style continuity tracking (only after first localization)
            if (localization_done_) {
                save_active_orbitals_for_tracking();
            }
            localize_active_space();
        }
    }

    // 2. Build REKS-specific base densities from current Ca_
    build_base_densities();

    // 3. Map to microstate densities
    build_microstate_densities();

    // 4. Compute weighting factors (depend on current FON)
    compute_weighting_factors();

    // 5. Monitor active orbitals
    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === Active Orbitals (after form_D) ===\n");

        // Get active MO indices
        int active_r = active_mo_indices_[0];
        int active_s = active_mo_indices_[1];

        // Overlap <r|s> = C_r^T * S * C_s
        int nso = nsopi_[0];
        double** Cp = Ca_->pointer(0);
        double** Sp = S_->pointer(0);
        double overlap_rs = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                overlap_rs += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|s> = %12.8f (should be ~0)\n", overlap_rs);

        // Norms <r|r>, <s|s>
        double norm_r = 0.0, norm_s = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                norm_r += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_r];
                norm_s += Cp[mu][active_s] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|r> = %12.8f, <s|s> = %12.8f (should be 1.0)\n", norm_r, norm_s);
    }
}

void REKS::form_G() {
    // For SAD guess iteration (iteration_ <= 0): delegate to RHF::form_G()
    // This ensures proper XC initialization (form_V() gets called)
    // Note: sad_ remains true after SAD completes, so we check iteration_ too
    if (sad_ && iteration_ <= 0) {
        RHF::form_G();
        return;
    }

    // REKS completely overrides form_G() - builds microstate Focks + RHF G_ in one JK batch.

    // 1. Build microstate Fock matrices (single JK batch for D00, D10, D01, D11, Da_)
    build_microstate_focks();

    // 2. Sync RV potential density for SOSCF (if DFT and SOSCF might be used)
    //    SOSCF calls twoel_Hx_full() -> potential_->compute_Vx_full() which needs
    //    the current density to compute XC response. This is a cheap operation -
    //    just stores a reference to the density matrix.
    if (potential_) {
        potential_->set_D({Da_});
    }

    // 3. Compute microstate energies E_L
    compute_microstate_energies();

    // 3.5 Print microstate flip diagnostics (debug level >= 1)
    if (reks_debug_ >= 1) {
        print_microstate_diagnostics();
    }

    // 4. Optimize FON using Newton-Raphson (RexSolver)
    rex_solver();

    // G_ is set inside build_microstate_focks() from Da_ JK results
}

void REKS::form_F() {
    // For SAD guess iteration: use standard RHF Fock matrix
    if (sad_ && iteration_ <= 0) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  form_F: SAD iteration, delegating to RHF\n");
        }
        RHF::form_F();
        return;
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  form_F: REKS iteration %d\n", iteration_);
    }

    // Build REKS coupling Fock matrix F_reks_ from microstate Fock matrices.
    // Procedure:
    //   1. Build F^sigma_L in AO basis
    //   2. Transform to MO: F^sigma_L_MO = C^T * F^sigma_L_AO * C
    //   3. Apply fock_micro_to_macro in MO basis
    //   4. Transform F_reks back to AO for DIIS

    // Zero F_reks_ and Lagrange multipliers
    F_reks_->zero();
    Wrs_lagr_ = 0.0;  // W_ad for REKS(4,4), Wrs for REKS(2,2)
    Wbc_lagr_ = 0.0;  // W_bc for REKS(4,4) only
    Wac_lagr_ = 0.0;  // W_ac for REKS(4,4) 9SI only
    Wbd_lagr_ = 0.0;  // W_bd for REKS(4,4) 9SI only

    int N = nsopi_[0];
    int nmo = Ca_->colspi()[0];
    double** Cp = Ca_->pointer(0);
    double** Tp = Temp_work_->pointer(0);

    // Save the MO coefficients used for this AO->MO transform.
    // After form_F(), the Python SCF loop calls form_C() (which modifies Ca_
    // via diagonalization + phase-fixing) and form_D() (which calls
    // localize_active_space()). ensure_si_microstates() runs in finalize()
    // AFTER these modifications, so it must use the same Ca_ that was used here.
    Ca_fock_transform_ = Ca_->clone();

    // Step 1: Transform SA microstate Fock matrices from AO to MO basis
    // F_MO = C^T * F_AO * C  (using BLAS DGEMM, reusing pre-allocated matrices)
    // Two-step: Temp = F_AO * C, then F_MO = C^T * Temp
    // Only SA microstates needed during SCF; SI microstates computed post-SCF.
    int n_sa_micro = n_sa_microstates();
    for (int L = 0; L < n_sa_micro; ++L) {
        // Alpha: F_alpha_MO_[L] = C^T * F_alpha_micro_[L] * C
        double** Fa_AO = F_alpha_micro_[L]->pointer(0);
        double** Fa_MO = F_alpha_MO_[L]->pointer(0);
        C_DGEMM('N', 'N', N, N, N, 1.0, Fa_AO[0], N, Cp[0], nmo, 0.0, Tp[0], N);
        C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], nmo, Tp[0], N, 0.0, Fa_MO[0], N);

        // Beta: F_beta_MO_[L] = C^T * F_beta_micro_[L] * C
        double** Fb_AO = F_beta_micro_[L]->pointer(0);
        double** Fb_MO = F_beta_MO_[L]->pointer(0);
        C_DGEMM('N', 'N', N, N, N, 1.0, Fb_AO[0], N, Cp[0], nmo, 0.0, Tp[0], N);
        C_DGEMM('T', 'N', N, N, N, 1.0, Cp[0], nmo, Tp[0], N, 0.0, Fb_MO[0], N);
    }

    // Step 2: Assemble F_reks_ in MO basis from SA microstates only.
    // SI microstates have C_L=0 during SCF so they contribute nothing.
    for (int L = 0; L < n_sa_micro; ++L) {
        double** Fa_MO = F_alpha_MO_[L]->pointer(0);
        double** Fb_MO = F_beta_MO_[L]->pointer(0);

        // Scale C_L by symmetry factor for degenerate microstates
        double fact = active_space_->get_symmetry_factor(L);
        double Cl_scaled = fact * C_L_[L];

        fock_micro_to_macro(L, Cl_scaled, Fa_MO, Fb_MO);
    }

    // Step 3: Symmetrize F_reks_ in MO basis (copy upper triangle to lower triangle)
    double** Freks = F_reks_->pointer(0);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            Freks[j][i] = Freks[i][j];
        }
    }

    // =========================================================================
    // GGA Fix: Use RHF-like Fock for virtual-virtual block
    // =========================================================================
    // For pure GGA (no HF exchange), the weighted sum of spin-polarized microstate
    // Fock matrices can give pathological virtual orbital energies when some
    // microstate weights are negative (e.g., triplet at closed-shell).
    //
    // The virtual-virtual block of F_reks_ doesn't affect the REKS energy
    // (only orbital ordering for SCF). Using the RHF Fock (H + G_) for this
    // block gives stable, well-defined virtual orbital energies.
    //
    // G_ = 2*J + V_xc(average density) for pure GGA (see build_microstate_focks).
    // =========================================================================
    if (functional_ && functional_->needs_xc() &&
        functional_->is_gga() && functional_->x_alpha() < 0.01) {

        // Compute RHF Fock in MO basis: F_rhf_MO = C^T * (H + G) * C
        auto F_rhf_AO = std::make_shared<Matrix>("F_rhf_AO", nsopi_, nsopi_);
        F_rhf_AO->copy(H_);
        F_rhf_AO->add(G_);
        auto F_rhf_MO = linalg::triplet(Ca_, F_rhf_AO, Ca_, true, false, false);
        double** Frhf_MO = F_rhf_MO->pointer(0);

        // Overwrite virtual-virtual block with RHF Fock
        int first_virt = active_mo_indices_.back() + 1;
        for (int v1 = first_virt; v1 < N; ++v1) {
            for (int v2 = first_virt; v2 < N; ++v2) {
                Freks[v1][v2] = Frhf_MO[v1][v2];
            }
        }

        if (reks_debug_ >= 1) {
            outfile->Printf("  GGA fix: Using RHF Fock for virtual-virtual block (orbitals %d-%d)\n",
                           first_virt, N-1);
        }
    }

    // At this point F_reks_ is in MO basis - save for debug output
    auto F_reks_MO = F_reks_->clone();

    // Store F_reks_MO for MO-basis orbital update in form_C()
    F_reks_MO_ = F_reks_->clone();
    F_reks_MO_->set_name("F_REKS_MO");

    // Step 4: Transform F_reks from MO back to AO basis for DIIS
    // F_AO = S * C * F_MO * C^T * S
    // This ensures [F,P] = F*D*S - S*D*F -> 0 at convergence
    auto SC = linalg::doublet(S_, Ca_, false, false);  // S * C
    auto F_reks_AO = linalg::triplet(SC, F_reks_, SC, false, false, true);  // SC * F_MO * SC^T

    F_reks_->copy(F_reks_AO);

    // Set Fa_ = F_reks_ (now in AO basis)
    Fa_->copy(F_reks_);

    // For RHF: Fb_ = Fa_
    Fb_->copy(Fa_);

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS Coupling Fock Matrix ===\n");
        outfile->Printf("  tr(F_reks_AO) = %15.10f\n", F_reks_->trace());
        outfile->Printf("  tr(F_reks_MO) = %15.10f\n", F_reks_MO->trace());
        outfile->Printf("  Wrs_lagr      = %15.10f\n", Wrs_lagr_);

        // Get active MO indices for debug output
        int active_r = active_mo_indices_[0];
        int active_s = active_mo_indices_[1];

        // Print MO-basis F_reks diagonal
        double** Fmo = F_reks_MO->pointer(0);
        outfile->Printf("  REKS Fock diagonal: ");
        for (int i = 0; i < std::min(8, N); ++i) {
            outfile->Printf("F(%d)=%10.6f ", i, Fmo[i][i]);
        }
        outfile->Printf("\n");
        outfile->Printf("  REKS Fock active: F(r,r)=%10.6f F(s,s)=%10.6f F(r,s)=%10.6f\n",
                       Fmo[active_r][active_r], Fmo[active_s][active_s], Fmo[active_r][active_s]);

        // Check symmetry of MO-basis F_reks
        double max_asym = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i+1; j < N; ++j) {
                double asym = std::abs(Fmo[i][j] - Fmo[j][i]);
                if (asym > max_asym) max_asym = asym;
            }
        }
        outfile->Printf("  Max MO asymmetry: %.3e\n", max_asym);
    }

    // Note: W_ac and W_bd are accumulated in fock_micro_to_macro_44() with 3SA weights.
    // The proper 9SI Lagrangians require POST-SCF optimization of OSS3/OSS4 FONs,
    // which is done by calling optimize_inter_pair_fons() after SCF convergence.
}

void REKS::form_C(double shift) {
    // For initial guess (iteration_ <= 0): use standard RHF diagonalization
    // This handles both SAD (iteration_ = -1) and HUCKEL/CORE/GWH (iteration_ = 0) guesses
    // where Ca_ is either not yet set or needs to be built from Fa_ via AO-basis diagonalization
    if (iteration_ <= 0) {
        RHF::form_C(shift);
        return;
    }

    // MO-basis orbital update with DIIS support:
    // Convert DIIS-extrapolated Fa_ back to MO basis: F_MO = C^T * Fa_ * C
    // C is S-orthonormal (C^T*S*C = I), so this correctly recovers F_MO

    int N = nsopi_[0];

    // Convert Fa_ (possibly DIIS-extrapolated) back to MO basis: F_MO = C^T * Fa_ * C
    auto F_MO_diis = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);

    // Diagonalize F_MO: F_MO * U = U * eps
    auto U = std::make_shared<Matrix>("Eigenvectors", N, N);
    auto eps = std::make_shared<Vector>("Eigenvalues", N);

    F_MO_diis->diagonalize(U, eps);

    // Fix orbital phase: ensure diagonal elements of U are positive
    double** Up = U->pointer(0);
    for (int j = 0; j < N; ++j) {
        if (Up[j][j] < 0.0) {
            // Flip sign of this column
            for (int i = 0; i < N; ++i) {
                Up[i][j] = -Up[i][j];
            }
        }
    }

    // Update orbitals: C_new = C_old * U
    auto C_old = Ca_->clone();
    auto C_new = linalg::doublet(C_old, U, false, false);
    Ca_->copy(C_new);
    Cb_->copy(Ca_);  // RHF: Cb = Ca

    // Store orbital energies (eigenvalues of F_MO)
    double* eps_p = eps->pointer();
    double* eps_a = epsilon_a_->pointer(0);
    for (int i = 0; i < N; ++i) {
        eps_a[i] = eps_p[i];
    }
    epsilon_b_->copy(*epsilon_a_);

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === MO-basis Orbital Update ===\n");
        // Get active MO indices for debug output
        int active_r = active_mo_indices_[0];
        int active_s = active_mo_indices_[1];
        outfile->Printf("  Eigenvalues: ");
        for (int i = std::max(0, active_r - 2); i < std::min(N, active_s + 3); ++i) {
            outfile->Printf("eps(%d)=%10.6f ", i, eps_p[i]);
        }
        outfile->Printf("\n");
    }
}

double REKS::compute_E() {
    // For SAD guess iteration: compute energy without RHF::compute_E()
    // because we don't have RHF's RV potential_ (we use UV instead)
    if (sad_ && iteration_ <= 0) {
        // One-electron energy (closed-shell: 2*tr(D*H))
        double one_electron_E = 2.0 * Da_->vector_dot(H_);

        // Kinetic energy: 2*tr(D*T) (for virial ratio diagnostics)
        double kinetic_E = 2.0 * Da_->vector_dot(T_);

        // Coulomb energy: 2*tr(D*J)
        double coulomb_E = 2.0 * Da_->vector_dot(J_);

        // XC energy from UV potential
        double XC_E = 0.0;
        double VV10_E = 0.0;
        if (functional_->needs_xc() && uv_potential_) {
            XC_E = uv_potential_->quadrature_values()["FUNCTIONAL"];
        }
        if (functional_->needs_vv10() && uv_potential_) {
            VV10_E = uv_potential_->quadrature_values()["VV10"];
        }

        // Exchange energy
        double exchange_E = 0.0;
        double alpha = functional_->x_alpha();
        double beta_lrc = functional_->x_beta();

        if (functional_->is_x_hybrid() && K_) {
            exchange_E -= alpha * Da_->vector_dot(K_);
        }
        if (functional_->is_x_lrc()) {
            if (jk_->get_do_wK() && jk_->get_wcombine()) {
                exchange_E -= Da_->vector_dot(wK_);
            } else {
                exchange_E -= beta_lrc * Da_->vector_dot(wK_);
            }
        }

        // Dispersion correction
        double dashD_E = scalar_variable("-D Energy");

        // Store energy components
        energies_["Nuclear"] = nuclearrep_;
        energies_["Kinetic"] = kinetic_E;
        energies_["One-Electron"] = one_electron_E;
        energies_["Two-Electron"] = coulomb_E + exchange_E;
        energies_["XC"] = XC_E;
        energies_["VV10"] = VV10_E;
        energies_["-D"] = dashD_E;

        return nuclearrep_ + one_electron_E + coulomb_E + exchange_E + XC_E + VV10_E + dashD_E;
    }

    // For regular REKS iterations, compute kinetic energy from state-averaged density
    double kinetic_E = 2.0 * Da_->vector_dot(T_);
    energies_["Kinetic"] = kinetic_E;

    // Compute state-averaged REKS energy: E_SA = sum_L FACT * C_L * E_L
    // Only SA microstates contribute (C_L=0 for SI-only microstates).
    double E_SA = 0.0;
    int n_sa_micro = n_sa_microstates();
    for (int L = 0; L < n_sa_micro; ++L) {
        double fact = active_space_->get_symmetry_factor(L);
        E_SA += fact * C_L_[L] * E_micro_[L];
    }

    energies_["Total Energy"] = E_SA;

    if (reks_debug_ >= 2) {
        outfile->Printf("\n  === REKS State-Averaged Energy ===\n");
        outfile->Printf("  E_SA = %20.12f\n", E_SA);
    }

    return E_SA;
}

// ---------------------------------------------------------------------------
// Debug Output Functions
// ---------------------------------------------------------------------------

void REKS::print_microstate_energies() const {
    outfile->Printf("\n  === REKS Microstate Energies ===\n");
    outfile->Printf("  E_1 (L=0, r-up r-down)      = %20.12f\n", E_micro_[0]);
    outfile->Printf("  E_2 (L=1, s-up s-down)      = %20.12f\n", E_micro_[1]);
    outfile->Printf("  E_3 (L=2, r-up s-down)      = %20.12f\n", E_micro_[2]);
    outfile->Printf("  E_5 (L=3, r-up s-up/r-dn s-dn)= %20.12f\n", E_micro_[3]);
}

void REKS::print_microstate_diagnostics() {
    // Print comprehensive diagnostics for debugging convergence issues
    // near avoided crossings where microstate ordering can flip.
    //
    // This helps identify "root flipping" - a known MCSCF convergence problem.

    if (E_micro_.size() < 2) return;

    double E_gap = E_micro_[0] - E_micro_[1];
    double abs_gap = std::abs(E_gap);

    // Detect flip: sign of gap changed from previous iteration
    bool flip_detected = false;
    if (iteration_ > 1 && prev_E_micro_.size() >= 2) {
        double prev_gap = prev_E_micro_[0] - prev_E_micro_[1];
        if (prev_gap * E_gap < 0 && std::abs(prev_gap) > 1e-10 && abs_gap > 1e-10) {
            flip_detected = true;
            microstate_flip_count_++;
        }
    }

    // Print diagnostics
    outfile->Printf("\n  === Microstate Flip Diagnostics (iter %d) ===\n", iteration_);
    outfile->Printf("  E_1 (rr) = %16.10f Ha\n", E_micro_[0]);
    outfile->Printf("  E_2 (ss) = %16.10f Ha\n", E_micro_[1]);
    outfile->Printf("  Gap (E_1 - E_2) = %+16.10f Ha = %+10.4f eV\n",
                    E_gap, E_gap * 27.2114);

    if (E_gap > 0) {
        outfile->Printf("  Ordering: E_1 > E_2 (ss lower)\n");
    } else {
        outfile->Printf("  Ordering: E_1 < E_2 (rr lower)\n");
    }

    if (flip_detected) {
        outfile->Printf("  *** FLIP DETECTED! *** Microstate ordering changed!\n");
        outfile->Printf("  Total flips so far: %d\n", microstate_flip_count_);
    }

    // Near-degeneracy warning
    if (abs_gap < 0.1) {  // < 2.7 eV
        outfile->Printf("  WARNING: Near-degeneracy detected (gap < 0.1 Ha)\n");
    }
    if (abs_gap < 0.01) {  // < 0.27 eV
        outfile->Printf("  CRITICAL: Very close to crossing (gap < 0.01 Ha)\n");
    }

    // Previous iteration comparison
    if (iteration_ > 1 && prev_E_micro_.size() >= 2) {
        double dE1 = E_micro_[0] - prev_E_micro_[0];
        double dE2 = E_micro_[1] - prev_E_micro_[1];
        outfile->Printf("  Change from prev: dE_1 = %+12.6f, dE_2 = %+12.6f Ha\n", dE1, dE2);
    }

    // Fock matrix diagonal (orbital energies) for active orbitals
    if (F_reks_MO_ && F_reks_MO_->nirrep() > 0) {
        outfile->Printf("  Active orbital energies (F_reks diagonal):\n");
        double** F = F_reks_MO_->pointer(0);
        for (size_t i = 0; i < active_mo_indices_.size() && i < 4; ++i) {
            int mo = active_mo_indices_[i];
            if (mo < F_reks_MO_->rowspi(0)) {
                outfile->Printf("    F[%d][%d] = %12.6f Ha\n", mo, mo, F[mo][mo]);
            }
        }
    }

    // === Level Shift Diagnostics ===
    // Key gaps for Level Shift method (Molpro SHIFTC/SHIFTO):
    // - Closed-Active gap: determines mixing of closed with active
    // - Active-Virtual gap: determines mixing of active with virtual
    // Small gaps -> strong mixing -> potential instability
    if (epsilon_a_ && !active_mo_indices_.empty()) {
        double* eps = epsilon_a_->pointer(0);
        int nmo = epsilon_a_->dim(0);
        int first_active = active_mo_indices_.front();
        int last_active = active_mo_indices_.back();
        int first_virtual = last_active + 1;
        int last_closed = first_active - 1;  // -1 if no closed

        outfile->Printf("  --- Level Shift Diagnostics ---\n");

        // Closed-Active gap (for SHIFTC)
        if (last_closed >= 0 && first_active < nmo) {
            double closed_active_gap = eps[first_active] - eps[last_closed];
            outfile->Printf("  Closed-Active gap: eps[%d]-eps[%d] = %+.4f Ha = %+.2f eV\n",
                            first_active, last_closed, closed_active_gap, closed_active_gap * 27.2114);
            if (std::abs(closed_active_gap) < 0.1) {
                outfile->Printf("    WARNING: Small gap -> strong closed-active mixing\n");
            }
        }

        // Active-Virtual gap (for SHIFTO)
        if (first_virtual < nmo) {
            double active_virtual_gap = eps[first_virtual] - eps[last_active];
            outfile->Printf("  Active-Virtual gap: eps[%d]-eps[%d] = %+.4f Ha = %+.2f eV\n",
                            first_virtual, last_active, active_virtual_gap, active_virtual_gap * 27.2114);
            if (std::abs(active_virtual_gap) < 0.1) {
                outfile->Printf("    WARNING: Small gap -> strong active-virtual mixing\n");
            }
        }

        // Print orbital energies around active space (context)
        outfile->Printf("  Orbital energies around active space:\n");
        int start = std::max(0, first_active - 2);
        int end = std::min(nmo - 1, first_virtual + 1);
        for (int i = start; i <= end; ++i) {
            const char* label = "";
            if (i < first_active) label = "(closed)";
            else if (i <= last_active) label = "(ACTIVE)";
            else label = "(virtual)";
            outfile->Printf("    eps[%2d] = %+10.4f Ha  %s\n", i, eps[i], label);
        }
    }

    // === Adaptive Damping Diagnostics ===
    // Track energy oscillations to help decide if damping should be increased.
    // ORCA uses adaptive damping when oscillations detected (DampFac -> 0.95)
    if (active_space_ && E_micro_.size() >= 2) {
        double E_PPS = active_space_->compute_energy_PPS(E_micro_);

        outfile->Printf("  --- Adaptive Damping Diagnostics ---\n");
        outfile->Printf("  Current E_PPS = %.10f Ha\n", E_PPS);

        if (iteration_ > 1 && std::abs(prev_E_total_) > 1e-10) {
            double dE = E_PPS - prev_E_total_;
            outfile->Printf("  Energy change dE = %+.6f Ha = %+.4f eV\n", dE, dE * 27.2114);

            // Detect oscillation: energy changed direction
            bool oscillation = false;
            if (iteration_ > 2 && std::abs(prev_dE_) > 1e-10) {
                if (dE * prev_dE_ < 0) {  // Sign changed
                    oscillation = true;
                    energy_oscillation_count_++;
                }
            }

            if (oscillation) {
                outfile->Printf("  *** OSCILLATION DETECTED! *** Energy direction changed\n");
                outfile->Printf("  Total oscillations: %d\n", energy_oscillation_count_);
            }

            // Large energy change warning
            if (std::abs(dE) > 0.1) {
                outfile->Printf("  WARNING: Large energy change (|dE| > 0.1 Ha)\n");
            }
            if (dE > 0 && iteration_ > 5) {
                outfile->Printf("  WARNING: Energy INCREASED at late iteration!\n");
            }

            prev_dE_ = dE;
        }

        prev_E_total_ = E_PPS;
    }

    // === TRAH Auto-Trigger Diagnostics ===
    // Track convergence rate via microstate energy changes.
    // ORCA activates TRAH when log-slope of gradient is too shallow.
    if (active_space_ && iteration_ > 1 && prev_E_micro_.size() >= 2) {
        // Use sum of |dE_micro| as proxy for "gradient" (how much things changed)
        double dE_sum = 0.0;
        for (size_t i = 0; i < std::min(E_micro_.size(), prev_E_micro_.size()); ++i) {
            dE_sum += std::abs(E_micro_[i] - prev_E_micro_[i]);
        }

        outfile->Printf("  --- TRAH Diagnostics ---\n");
        outfile->Printf("  Microstate change: sum|dE_micro| = %.6f Ha\n", dE_sum);

        // Track history for log-slope
        dD_history_.push_back(dE_sum);
        if (dD_history_.size() > 5) {
            dD_history_.erase(dD_history_.begin());
        }

        // Compute log-slope if we have enough history
        if (dD_history_.size() >= 3) {
            // Simple slope: (log(last) - log(first)) / n_points
            double log_first = std::log10(std::max(dD_history_.front(), 1e-12));
            double log_last = std::log10(std::max(dD_history_.back(), 1e-12));
            double log_slope = (log_last - log_first) / (dD_history_.size() - 1);
            outfile->Printf("  Log-slope of convergence: %.3f (over %zu iters)\n",
                            log_slope, dD_history_.size());

            // ORCA typically triggers TRAH if slope > -0.3 (too shallow)
            if (log_slope > -0.3 && iteration_ > 5) {
                outfile->Printf("  WARNING: Slow convergence (log-slope > -0.3)\n");
                outfile->Printf("    -> TRAH-style optimization might help\n");
            }
        }
    }

    outfile->Printf("  ============================================\n");

    // Save current E_micro_ for next iteration comparison
    prev_E_micro_ = E_micro_;
    prev_E_gap_sign_ = E_gap;
}

void REKS::print_fon_info() const {
    double n_r = get_n_r();
    double n_s = get_n_s();
    double f = reks::f_interp(n_r * n_s);
    outfile->Printf("\n  === FON Analysis ===\n");
    outfile->Printf("  n_r = %12.8f, n_s = %12.8f\n", n_r, n_s);
    outfile->Printf("  n_r + n_s = %12.8f (should be 2.0)\n", n_r + n_s);
    outfile->Printf("  f(n_r*n_s) = %12.8f\n", f);
}

void REKS::print_SI_energies() const {
    // Compute SI-SA state energies after SCF convergence
    //
    // REKS(2,2):
    // - 2SI-2SA: Ground state (S0) and first excited singlet (S1) energies
    // - 3SI-2SA: Also includes doubly excited state (S2)
    //
    // REKS(4,4):
    // - 3SI-3SA: S0, S1 (from OSS1), S2 (from OSS2) energies

    // Skip if energies are not computed yet
    if (E_micro_.empty() || std::abs(E_micro_[0]) < reks::constants::ENERGY_THRESHOLD) {
        return;
    }

    // Ensure SI-only microstates are computed (needed for REKS(4,4) 9SI Hamiltonian)
    ensure_si_microstates();

    // Detect REKS(4,4) by checking number of pairs (>= 2 means REKS(4,4) or higher)
    bool is_reks44 = (active_space_->n_pairs() >= 2);

    outfile->Printf("\n  ============================================================\n");
    if (is_reks44) {
        outfile->Printf("                 9SI-3SA-REKS(4,4) State Energies\n");
    } else {
        outfile->Printf("                    SI-SA-REKS State Energies\n");
    }
    outfile->Printf("  ------------------------------------------------------------\n");

    if (is_reks44) {
        // ================================================================
        // REKS(4,4): Full 9x9 SI with Delta integrals (Filatov 2017)
        // ================================================================
        optimize_inter_pair_fons();
        auto si9 = active_space_->compute_SI_energies_44(
            E_micro_, F_alpha_MO_, F_beta_MO_,
            Wrs_lagr_, Wbc_lagr_, Wac_lagr_, Wbd_lagr_,
            active_mo_indices_, 9);

        // Print diagonal elements
        outfile->Printf("\n  Diagonal Configuration Energies:\n");
        outfile->Printf("    E_PPS  (Perfectly Paired Singlet) = %20.12f Ha\n", si9.E_PPS);
        outfile->Printf("    E_OSS1 (Open-Shell Singlet 1)     = %20.12f Ha\n", si9.E_OSS);
        outfile->Printf("    E_OSS2 (Open-Shell Singlet 2)     = %20.12f Ha\n", si9.E_DES);

        // Print Lagrangian couplings
        outfile->Printf("\n  Response Lagrangians:\n");
        outfile->Printf("    W_ad (a,d pair)                   = %20.12f Ha\n", Wrs_lagr_);
        outfile->Printf("    W_bc (b,c pair)                   = %20.12f Ha\n", Wbc_lagr_);
        outfile->Printf("    W_ac (a,c inter-pair)             = %20.12f Ha\n", Wac_lagr_);
        outfile->Printf("    W_bd (b,d inter-pair)             = %20.12f Ha\n", Wbd_lagr_);

        // Print 9SI eigenvalues
        int n_print = std::min(9, static_cast<int>(si9.energies.size()));
        outfile->Printf("\n  9SI-3SA-REKS(4,4) Adiabatic State Energies:\n");
        for (int i = 0; i < n_print; ++i) {
            outfile->Printf("    SSR State S%d  %22.12f Ha\n", i, si9.energies[i]);
        }

        // Print excitation energies
        if (si9.energies.size() >= 3) {
            outfile->Printf("\n  Excitation Energies:\n");
            for (int i = 1; i < n_print && i < 4; ++i) {
                double exc_eV = (si9.energies[i] - si9.energies[0]) * 27.211386;
                outfile->Printf("    S0 -> S%d: Delta E = %12.6f Ha = %12.6f eV\n",
                                i, si9.energies[i] - si9.energies[0], exc_eV);
            }
        }
    } else {
        // ================================================================
        // REKS(2,2): Use original compute_SI_energies with single Wrs
        // ================================================================
        // Compute 2SI-2SA energies
        auto si2 = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, 2);

        // Print diagonal elements of SI Hamiltonian
        outfile->Printf("\n  Diagonal State Energies:\n");
        outfile->Printf("    E_PPS (Perfectly Paired Singlet)  = %20.12f Ha\n", si2.E_PPS);
        outfile->Printf("    E_OSS (Open-Shell Singlet)        = %20.12f Ha\n", si2.E_OSS);
        outfile->Printf("    Triplet                           = %20.12f Ha\n", E_micro_[3]);

        // Print off-diagonal coupling
        outfile->Printf("\n  Off-diagonal Coupling:\n");
        outfile->Printf("    Wrs (Lagrange multiplier)         = %20.12f Ha\n", Wrs_lagr_);
        outfile->Printf("    H_12 = Wrs*(sqrt(n_r)-sqrt(n_s))*sqrt(2) = %20.12f Ha\n", si2.H_12);

        // Print 2SI-2SA eigenvalues
        outfile->Printf("\n  2SI-2SA-REKS State Energies:\n");
        outfile->Printf("    %-20s %22s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS");
        outfile->Printf("    %s\n", std::string(70, '-').c_str());
        for (int i = 0; i < 2; ++i) {
            outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f\n",
                            i, si2.energies[i],
                            si2.coeffs[i * 2 + 0], si2.coeffs[i * 2 + 1]);
        }

        // Print excitation energy
        if (si2.energies.size() >= 2) {
            double excitation_eV = (si2.energies[1] - si2.energies[0]) * 27.211386;  // Ha to eV
            outfile->Printf("\n  S0 -> S1 Excitation Energy:\n");
            outfile->Printf("    Delta E = %20.12f Ha = %12.6f eV\n",
                            si2.energies[1] - si2.energies[0], excitation_eV);
        }

        // Compute 3SI-2SA energies
        auto si3 = active_space_->compute_SI_energies(E_micro_, Wrs_lagr_, 3);

        outfile->Printf("\n  3SI-2SA-REKS State Energies:\n");
        outfile->Printf("    E_DES (Doubly Excited Singlet)    = %20.12f Ha\n", si3.E_DES);
        outfile->Printf("    H_23 = Wrs*(sqrt(n_r)+sqrt(n_s))*sqrt(2) = %20.12f Ha\n", si3.H_23);
        outfile->Printf("\n    %-20s %22s %14s %14s %14s\n", "", "E (Ha)", "C_PPS", "C_OSS", "C_DES");
        outfile->Printf("    %s\n", std::string(84, '-').c_str());
        for (int i = 0; i < 3; ++i) {
            outfile->Printf("    SSR State S%d         %22.12f %14.8f %14.8f %14.8f\n",
                            i, si3.energies[i],
                            si3.coeffs[i * 3 + 0], si3.coeffs[i * 3 + 1], si3.coeffs[i * 3 + 2]);
        }
    }

    outfile->Printf("  ============================================================\n\n");
}

// ============================================================================
// Utility Methods
// ============================================================================

std::shared_ptr<REKS> REKS::c1_deep_copy(std::shared_ptr<BasisSet> basis) {
    // Create base wavefunction copy
    auto wfn = Wavefunction::c1_deep_copy(basis);

    // Create REKS wavefunction from the copy
    auto reks_wfn = std::make_shared<REKS>(wfn, functional_, wfn->options(), wfn->psio());

    // Copy matrices that REKS/RHF initializes
    // Include only persistent matrices (some are deleted in finalize())
    if (Ca_) {
        reks_wfn->Ca_ = Ca_subset("AO", "ALL");
        reks_wfn->Cb_ = reks_wfn->Ca_;
    }
    if (Da_) {
        reks_wfn->Da_ = Da_subset("AO");
        reks_wfn->Db_ = reks_wfn->Da_;
    }
    if (Fa_) {
        reks_wfn->Fa_ = Fa_subset("AO");
        reks_wfn->Fb_ = reks_wfn->Fa_;
    }
    if (epsilon_a_) {
        reks_wfn->epsilon_a_ = epsilon_subset_helper(epsilon_a_, nalphapi_, "AO", "ALL");
        reks_wfn->epsilon_b_ = reks_wfn->epsilon_a_;
    }

    // H_ and X_ are reset in HF constructor, copy them over
    auto SO2AO = aotoso()->transpose();
    if (H_) reks_wfn->H_->remove_symmetry(H_, SO2AO);
    if (X_) reks_wfn->X_->remove_symmetry(X_, SO2AO);

    return reks_wfn;
}

// ============================================================================
// Orbital Localization for Active Space
// ============================================================================

void REKS::localize_active_space() {
    if (localization_type_ == "NONE") return;
    // Note: We re-localize every iteration to maintain locality after SCF rotations

    int n_active = active_space_->n_orbitals();
    int nso = Ca_->rowspi()[0];

    // Only print header on first call
    static bool first_call = true;
    if (first_call) {
        outfile->Printf("\n  === REKS Active Space Localization ===\n");
        outfile->Printf("  Method: %s\n", localization_type_.c_str());
        outfile->Printf("  Active orbitals: %d (indices:", n_active);
        for (int i = 0; i < n_active; i++) {
            outfile->Printf(" %d", active_mo_indices_[i]);
        }
        outfile->Printf(")\n");
        first_call = false;
    }

    // Extract active orbitals into separate matrix
    auto C_active = std::make_shared<Matrix>("C_active", nso, n_active);
    double** Cp = Ca_->pointer();
    double** Cap = C_active->pointer();
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        for (int mu = 0; mu < nso; mu++) {
            Cap[mu][i] = Cp[mu][mo_idx];
        }
    }

    // Build localizer (suppress output)
    auto localizer = Localizer::build(localization_type_, basisset_, C_active);
    localizer->set_convergence(1e-8);
    localizer->set_maxiter(50);
    localizer->set_print(0);  // Suppress Boys localizer output

    // Localize
    localizer->localize();

    auto L_active = localizer->L();
    double** Lp = L_active->pointer();

    // For REKS(4,4): Localize occupied (first 2) and virtual (last 2) SEPARATELY
    // Then pair by spatial overlap to get bond orbitals
    if (n_active == 4) {
        // Compute dipole integrals
        auto mints = std::make_shared<MintsHelper>(basisset_);
        std::vector<SharedMatrix> dipole = mints->ao_dipole();
        SharedMatrix dipole_z = dipole[2];  // Z-component

        // Separate localization for occupied and virtual
        // Extract first 2 columns (occupied) and last 2 (virtual)
        auto C_occ = std::make_shared<Matrix>("C_occ", nso, 2);
        auto C_vir = std::make_shared<Matrix>("C_vir", nso, 2);
        double** Cocc = C_occ->pointer();
        double** Cvir = C_vir->pointer();
        double** Ctmp = C_active->pointer();

        for (int mu = 0; mu < nso; mu++) {
            Cocc[mu][0] = Ctmp[mu][0];
            Cocc[mu][1] = Ctmp[mu][1];
            Cvir[mu][0] = Ctmp[mu][2];
            Cvir[mu][1] = Ctmp[mu][3];
        }

        // Localize occupied using user-specified method
        auto loc_occ = Localizer::build(localization_type_, basisset_, C_occ);
        loc_occ->set_convergence(1e-8);
        loc_occ->set_maxiter(50);
        loc_occ->set_print(0);
        loc_occ->localize();
        auto L_occ = loc_occ->L();
        double** Locc = L_occ->pointer();

        // Localize virtual using user-specified method
        auto loc_vir = Localizer::build(localization_type_, basisset_, C_vir);
        loc_vir->set_convergence(1e-8);
        loc_vir->set_maxiter(50);
        loc_vir->set_print(0);
        loc_vir->localize();
        auto L_vir = loc_vir->L();
        double** Lvir = L_vir->pointer();

        // Compute 3D centroids for each localized orbital (x, y, z)
        // This enables proper localization for 2D geometries (square, rhombus)
        SharedMatrix dipole_x = dipole[0];
        SharedMatrix dipole_y = dipole[1];

        std::vector<std::array<double, 3>> occ_cents_3d(2), vir_cents_3d(2);
        for (int i = 0; i < 2; i++) {
            double x_occ = 0.0, y_occ = 0.0, z_occ = 0.0;
            double x_vir = 0.0, y_vir = 0.0, z_vir = 0.0;
            for (int mu = 0; mu < nso; mu++) {
                for (int nu = 0; nu < nso; nu++) {
                    double dx = dipole_x->get(mu, nu);
                    double dy = dipole_y->get(mu, nu);
                    double dz = dipole_z->get(mu, nu);
                    x_occ += Locc[mu][i] * dx * Locc[nu][i];
                    y_occ += Locc[mu][i] * dy * Locc[nu][i];
                    z_occ += Locc[mu][i] * dz * Locc[nu][i];
                    x_vir += Lvir[mu][i] * dx * Lvir[nu][i];
                    y_vir += Lvir[mu][i] * dy * Lvir[nu][i];
                    z_vir += Lvir[mu][i] * dz * Lvir[nu][i];
                }
            }
            occ_cents_3d[i] = {x_occ, y_occ, z_occ};
            vir_cents_3d[i] = {x_vir, y_vir, z_vir};
        }

        // Sort localized orbitals by position to ensure deterministic ordering
        // Use principal axis: find axis with largest spread
        double spread_x = std::abs(occ_cents_3d[0][0] - occ_cents_3d[1][0])
                        + std::abs(vir_cents_3d[0][0] - vir_cents_3d[1][0]);
        double spread_y = std::abs(occ_cents_3d[0][1] - occ_cents_3d[1][1])
                        + std::abs(vir_cents_3d[0][1] - vir_cents_3d[1][1]);
        double spread_z = std::abs(occ_cents_3d[0][2] - occ_cents_3d[1][2])
                        + std::abs(vir_cents_3d[0][2] - vir_cents_3d[1][2]);

        int sort_axis = 0;  // Default: x-axis
        if (spread_y > spread_x && spread_y > spread_z) sort_axis = 1;
        if (spread_z > spread_x && spread_z > spread_y) sort_axis = 2;

        // Sort occupied orbitals: ensure occ[0] has smaller coordinate on sort_axis
        if (occ_cents_3d[0][sort_axis] > occ_cents_3d[1][sort_axis]) {
            // Swap columns in L_occ
            for (int mu = 0; mu < nso; mu++) {
                std::swap(Locc[mu][0], Locc[mu][1]);
            }
            std::swap(occ_cents_3d[0], occ_cents_3d[1]);
        }

        // Sort virtual orbitals: ensure vir[0] has smaller coordinate on sort_axis
        if (vir_cents_3d[0][sort_axis] > vir_cents_3d[1][sort_axis]) {
            // Swap columns in L_vir
            for (int mu = 0; mu < nso; mu++) {
                std::swap(Lvir[mu][0], Lvir[mu][1]);
            }
            std::swap(vir_cents_3d[0], vir_cents_3d[1]);
        }

        if (reks_debug_ >= 2) {
            outfile->Printf("  REKS(4,4) 3D localization centroids:\n");
            outfile->Printf("    Occ 0: (%.4f, %.4f, %.4f)\n",
                            occ_cents_3d[0][0], occ_cents_3d[0][1], occ_cents_3d[0][2]);
            outfile->Printf("    Occ 1: (%.4f, %.4f, %.4f)\n",
                            occ_cents_3d[1][0], occ_cents_3d[1][1], occ_cents_3d[1][2]);
            outfile->Printf("    Vir 0: (%.4f, %.4f, %.4f)\n",
                            vir_cents_3d[0][0], vir_cents_3d[0][1], vir_cents_3d[0][2]);
            outfile->Printf("    Vir 1: (%.4f, %.4f, %.4f)\n",
                            vir_cents_3d[1][0], vir_cents_3d[1][1], vir_cents_3d[1][2]);
        }

        // Match bonding and antibonding orbitals by 3D proximity
        // For each occupied orbital, find the closest virtual orbital
        // Distance: d = sqrt((x1-x2)^2 + (y1-y2)^2 + (z1-z2)^2)
        double dist_00 = 0.0, dist_01 = 0.0, dist_10 = 0.0, dist_11 = 0.0;
        for (int k = 0; k < 3; k++) {
            dist_00 += std::pow(occ_cents_3d[0][k] - vir_cents_3d[0][k], 2);
            dist_01 += std::pow(occ_cents_3d[0][k] - vir_cents_3d[1][k], 2);
            dist_10 += std::pow(occ_cents_3d[1][k] - vir_cents_3d[0][k], 2);
            dist_11 += std::pow(occ_cents_3d[1][k] - vir_cents_3d[1][k], 2);
        }
        dist_00 = std::sqrt(dist_00);
        dist_01 = std::sqrt(dist_01);
        dist_10 = std::sqrt(dist_10);
        dist_11 = std::sqrt(dist_11);

        if (reks_debug_ >= 2) {
            outfile->Printf("  Distance matrix (occ->vir):\n");
            outfile->Printf("    occ0->vir0: %.4f, occ0->vir1: %.4f\n", dist_00, dist_01);
            outfile->Printf("    occ1->vir0: %.4f, occ1->vir1: %.4f\n", dist_10, dist_11);
        }

        // Optimal pairing: minimize sum of distances
        // Option A: (occ0,vir0) + (occ1,vir1) -> total = dist_00 + dist_11
        // Option B: (occ0,vir1) + (occ1,vir0) -> total = dist_01 + dist_10
        int occ_a, occ_b, vir_c, vir_d;
        if (dist_00 + dist_11 <= dist_01 + dist_10) {
            // Option A: occ0 pairs with vir0, occ1 pairs with vir1
            occ_a = 0; vir_d = 0;  // Pair 0: (a,d)
            occ_b = 1; vir_c = 1;  // Pair 1: (b,c)
            if (reks_debug_ >= 2) {
                outfile->Printf("  Pairing: (occ0,vir0)+(occ1,vir1), total dist=%.4f\n", dist_00 + dist_11);
            }
        } else {
            // Option B: occ0 pairs with vir1, occ1 pairs with vir0
            occ_a = 0; vir_d = 1;  // Pair 0: (a,d)
            occ_b = 1; vir_c = 0;  // Pair 1: (b,c)
            if (reks_debug_ >= 2) {
                outfile->Printf("  Pairing: (occ0,vir1)+(occ1,vir0), total dist=%.4f\n", dist_01 + dist_10);
            }
        }

        // Insert into Ca_
        // REKS(4,4) ordering: a, b, c, d at positions 0, 1, 2, 3
        // GVB pair 0: (a, d) - bonding and antibonding
        // GVB pair 1: (b, c) - bonding and antibonding
        int mo_a = active_mo_indices_[0];
        int mo_b = active_mo_indices_[1];
        int mo_c = active_mo_indices_[2];
        int mo_d = active_mo_indices_[3];

        for (int mu = 0; mu < nso; mu++) {
            Cp[mu][mo_a] = Locc[mu][occ_a];  // a = bonding orbital 0
            Cp[mu][mo_b] = Locc[mu][occ_b];  // b = bonding orbital 1
            Cp[mu][mo_c] = Lvir[mu][vir_c];  // c = antibonding for b
            Cp[mu][mo_d] = Lvir[mu][vir_d];  // d = antibonding for a
        }
    } else {
        // For REKS(2,2) or other: just insert directly
        for (int i = 0; i < n_active; i++) {
            int mo_idx = active_mo_indices_[i];
            for (int mu = 0; mu < nso; mu++) {
                Cp[mu][mo_idx] = Lp[mu][i];
            }
        }
    }

    // Apply MOM-style orbital continuity tracking to prevent orbital reordering
    // between SCF iterations, which can cause FON solver instability
    // NOTE: Only phase fixing is enabled; orbital reordering is disabled because
    // it caused SCF oscillations when combined with FON swap
    apply_orbital_continuity();

    localization_done_ = true;
}

void REKS::reorder_active_orbitals_for_gvb_pairs() {
    // Compute orbital centroids using ALL THREE dipole components (x, y, z)
    // This enables proper localization for 2D geometries (square, rhombus)
    // where z-centroid alone cannot distinguish orbitals

    auto mints = std::make_shared<MintsHelper>(basisset_);
    std::vector<SharedMatrix> dipole = mints->ao_dipole();
    SharedMatrix dipole_x = dipole[0];  // X-component
    SharedMatrix dipole_y = dipole[1];  // Y-component
    SharedMatrix dipole_z = dipole[2];  // Z-component

    int n_active = 4;
    int nso = Ca_->rowspi()[0];
    double** Cp = Ca_->pointer();

    // Compute 3D centroid (x, y, z) for each active orbital
    std::vector<std::array<double, 3>> centroids_3d(n_active);
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        double x_cent = 0.0, y_cent = 0.0, z_cent = 0.0;
        for (int mu = 0; mu < nso; mu++) {
            for (int nu = 0; nu < nso; nu++) {
                double c_mu = Cp[mu][mo_idx];
                double c_nu = Cp[nu][mo_idx];
                x_cent += c_mu * dipole_x->get(mu, nu) * c_nu;
                y_cent += c_mu * dipole_y->get(mu, nu) * c_nu;
                z_cent += c_mu * dipole_z->get(mu, nu) * c_nu;
            }
        }
        centroids_3d[i] = {x_cent, y_cent, z_cent};
        // Always print centroid info for debugging 3D localization
        outfile->Printf("  Orbital %d (MO %d): centroid = (%.4f, %.4f, %.4f)\n",
                        i, mo_idx, x_cent, y_cent, z_cent);
    }

    // Compute distance matrix between all orbital pairs
    std::vector<std::vector<double>> dist(n_active, std::vector<double>(n_active, 0.0));
    for (int i = 0; i < n_active; i++) {
        for (int j = i + 1; j < n_active; j++) {
            double dx = centroids_3d[j][0] - centroids_3d[i][0];
            double dy = centroids_3d[j][1] - centroids_3d[i][1];
            double dz = centroids_3d[j][2] - centroids_3d[i][2];
            dist[i][j] = dist[j][i] = std::sqrt(dx*dx + dy*dy + dz*dz);
        }
    }

    if (reks_debug_ >= 1) {
        outfile->Printf("  Distance matrix:\n");
        for (int i = 0; i < n_active; i++) {
            outfile->Printf("    ");
            for (int j = 0; j < n_active; j++) {
                outfile->Printf("%.3f ", dist[i][j]);
            }
            outfile->Printf("\n");
        }
    }

    // Find GVB pairs based on spatial proximity
    // Strategy: find optimal pairing that minimizes total intra-pair distance
    // For 4 orbitals, there are only 3 possible pairings:
    //   Option A: {0,1} + {2,3}
    //   Option B: {0,2} + {1,3}
    //   Option C: {0,3} + {1,2}
    // Choose the one with minimum sum of intra-pair distances

    // Define all possible pairings
    int pairings[3][4] = {
        {0, 1, 2, 3},  // Option A: (0,1) and (2,3)
        {0, 2, 1, 3},  // Option B: (0,2) and (1,3)
        {0, 3, 1, 2}   // Option C: (0,3) and (1,2)
    };

    double min_total_dist = 1e10;
    int best_pairing = 0;
    for (int p = 0; p < 3; p++) {
        double total = dist[pairings[p][0]][pairings[p][1]] +
                       dist[pairings[p][2]][pairings[p][3]];
        if (total < min_total_dist) {
            min_total_dist = total;
            best_pairing = p;
        }
    }

    int pair1_i = pairings[best_pairing][0];
    int pair1_j = pairings[best_pairing][1];
    int pair2_i = pairings[best_pairing][2];
    int pair2_j = pairings[best_pairing][3];

    // Always print pairing info
    outfile->Printf("  Optimal pairing (total dist=%.4f):\n", min_total_dist);
    outfile->Printf("    GVB pair 0 (a,d): orbitals %d and %d (dist=%.4f)\n",
                    pair1_i, pair1_j, dist[pair1_i][pair1_j]);
    outfile->Printf("    GVB pair 1 (b,c): orbitals %d and %d (dist=%.4f)\n",
                    pair2_i, pair2_j, dist[pair2_i][pair2_j]);

    // REKS(4,4) orbital ordering: a, b, c, d in positions 0, 1, 2, 3
    // GVB pair 0: (a, d) - positions 0 and 3
    // GVB pair 1: (b, c) - positions 1 and 2
    //
    // Assign:
    // a = pair1_i (position 0)
    // d = pair1_j (position 3, pairs with a)
    // b = pair2_i (position 1)
    // c = pair2_j (position 2, pairs with b)

    std::vector<int> new_order = {
        pair1_i,  // a
        pair2_i,  // b
        pair2_j,  // c
        pair1_j   // d
    };

    if (reks_debug_ >= 1) {
        outfile->Printf("  Reordering: old -> new mapping:\n");
        for (int i = 0; i < n_active; i++) {
            int orb = new_order[i];
            outfile->Printf("    position %d: orbital %d (centroid = %.4f, %.4f, %.4f)\n",
                            i, orb, centroids_3d[orb][0], centroids_3d[orb][1], centroids_3d[orb][2]);
        }
    }

    // Check if reordering is needed
    bool needs_reorder = false;
    for (int i = 0; i < n_active; i++) {
        if (new_order[i] != i) {
            needs_reorder = true;
            break;
        }
    }

    if (!needs_reorder) {
        outfile->Printf("  Orbitals already in correct order.\n");
        return;
    }

    // Create temporary storage for columns
    std::vector<std::vector<double>> temp_cols(n_active, std::vector<double>(nso));
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[new_order[i]];
        for (int mu = 0; mu < nso; mu++) {
            temp_cols[i][mu] = Cp[mu][mo_idx];
        }
    }

    // Write back in new order
    for (int i = 0; i < n_active; i++) {
        int mo_idx = active_mo_indices_[i];
        for (int mu = 0; mu < nso; mu++) {
            Cp[mu][mo_idx] = temp_cols[i][mu];
        }
    }

    outfile->Printf("  Orbitals reordered for GVB pairs: (a,d)=(0,3), (b,c)=(1,2)\n");
}

// ---------------------------------------------------------------------------
// Orbital Continuity Tracking (MOM-style)
// ---------------------------------------------------------------------------

void REKS::save_active_orbitals_for_tracking() {
    if (!orbital_continuity_tracking_) return;

    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_active = active_space_->n_orbitals();

    if (!Ca_prev_active_) {
        Ca_prev_active_ = std::make_shared<Matrix>("Ca_prev_active", nso, n_active);
    }

    // Copy current active orbitals
    double** Cp = Ca_->pointer();
    double** Cprev = Ca_prev_active_->pointer();
    for (int i = 0; i < n_active; ++i) {
        int mo_idx = active_mo_indices_[i];
        for (int mu = 0; mu < nso; ++mu) {
            Cprev[mu][i] = Cp[mu][mo_idx];
        }
    }
}

std::vector<int> REKS::find_best_orbital_matching(
    const std::vector<std::vector<double>>& overlap, int n) {

    // overlap[j][i] = <old[j] | new[i]>
    // perm[j] = i means: position j should get new orbital i (because old[j] ~ new[i])
    //
    // For REKS(2,2): n=2, orbitals r,s in pair (r,s)
    // For REKS(4,4): n=4, orbitals a,b,c,d in pairs (a,d), (b,c)
    //
    // IMPORTANT: Must preserve GVB pair structure!
    // Allowed transformations:
    //   - Swap within pair: (a<->d), (b<->c), (r<->s)
    //   - Swap entire pairs: pair0<->pair1 for REKS(4,4)
    //   - Phase flips (handled separately)

    std::vector<int> best_perm(n);
    std::iota(best_perm.begin(), best_perm.end(), 0);

    double best_score = 0.0;
    for (int j = 0; j < n; ++j) {
        best_score += std::abs(overlap[j][j]);
    }

    if (n == 2) {
        // REKS(2,2): only 2 valid permutations
        // [0,1] (identity) or [1,0] (swap r<->s)
        std::vector<std::vector<int>> perms = {{0, 1}, {1, 0}};
        for (const auto& perm : perms) {
            double score = std::abs(overlap[0][perm[0]]) + std::abs(overlap[1][perm[1]]);
            if (score > best_score) {
                best_score = score;
                best_perm = perm;
            }
        }
    } else if (n == 4) {
        // REKS(4,4): GVB pairs are (0,3)=(a,d) and (1,2)=(b,c)
        // Valid permutations that preserve pair structure:
        //   - swap within pair 0: a<->d -> positions 0<->3
        //   - swap within pair 1: b<->c -> positions 1<->2
        //   - swap pairs: (a,d)<->(b,c) -> positions (0,3)<->(1,2)
        // Total: 2 x 2 x 2 = 8 valid permutations
        //
        // perm[j] = i means "position j gets orbital from new position i"
        // For pair preservation:
        //   - Positions {0,3} (pair 0) must map to {0,3} or {1,2}
        //   - Positions {1,2} (pair 1) must map to {1,2} or {0,3}

        std::vector<std::vector<int>> perms = {
            {0, 1, 2, 3},  // identity
            {3, 1, 2, 0},  // swap within pair 0: pos 0<->3
            {0, 2, 1, 3},  // swap within pair 1: pos 1<->2
            {3, 2, 1, 0},  // swap within both pairs
            {1, 0, 3, 2},  // swap pairs: (0,3)<->(1,2)
            {2, 0, 3, 1},  // swap pairs + swap within new pair 0
            {1, 3, 0, 2},  // swap pairs + swap within new pair 1
            {2, 3, 0, 1},  // swap pairs + swap within both
        };

        for (const auto& perm : perms) {
            // score = sum_j |<old[j] | new[perm[j]]>|
            double score = 0.0;
            for (int j = 0; j < n; ++j) {
                score += std::abs(overlap[j][perm[j]]);
            }
            if (score > best_score) {
                best_score = score;
                best_perm = perm;
            }
        }
    }

    return best_perm;
}

bool REKS::reorder_active_orbitals_by_continuity(const std::vector<int>& perm) {
    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_active = active_space_->n_orbitals();

    // Create temporary copy of orbitals
    auto Ca_temp = Ca_->clone();
    double** Cp = Ca_->pointer();
    double** Ctemp = Ca_temp->pointer();

    // Apply orbital permutation: position j gets orbital from position perm[j]
    for (int j = 0; j < n_active; ++j) {
        int mo_from = active_mo_indices_[perm[j]];
        int mo_to = active_mo_indices_[j];
        for (int mu = 0; mu < nso; ++mu) {
            Cp[mu][mo_to] = Ctemp[mu][mo_from];
        }
    }

    // CRITICAL: If pairs were swapped, also swap FON values!
    // For REKS(4,4): detect if pair0<->pair1 swap occurred
    // GVB pair 0 = positions {0,3}, pair 1 = positions {1,2}
    // Pair swap: position 0 gets orbital from position 1 or 2
    //            AND position 3 gets orbital from position 1 or 2
    bool pairs_swapped = false;

    if (n_active == 4) {
        bool pos0_from_pair1 = (perm[0] == 1 || perm[0] == 2);
        bool pos3_from_pair1 = (perm[3] == 1 || perm[3] == 2);
        pairs_swapped = pos0_from_pair1 && pos3_from_pair1;

        if (pairs_swapped) {
            // Swap FON: n_a <-> n_b
            double n_a = active_space_->pair(0).fon_p;
            double n_b = active_space_->pair(1).fon_p;
            active_space_->set_pair_fon(0, n_b);
            active_space_->set_pair_fon(1, n_a);

            if (reks_debug_ >= 1) {
                outfile->Printf("  Orbital continuity: pairs swapped, FON updated: "
                                "n_a=%.4f->%.4f, n_b=%.4f->%.4f\n", n_a, n_b, n_b, n_a);
            }
        }
    }

    return pairs_swapped;
}

bool REKS::apply_orbital_continuity() {
    if (!orbital_continuity_tracking_ || !Ca_prev_active_) return false;

    int nso = nsopi_[0];  // Assuming C1 symmetry
    int n_active = active_space_->n_orbitals();

    // Compute overlap matrix: overlap[old_idx][new_idx] = <Ca_prev[old] | S | Ca_new[new]>
    // CRITICAL: Index order matters for correct permutation application!
    // - overlap[j][i] represents how much old orbital j overlaps with new orbital i
    // - perm[j] = i means: old orbital j best matches new orbital i
    // - Therefore: position j should receive new orbital perm[j]
    auto SCa = linalg::doublet(S_, Ca_, false, false);  // S * Ca

    std::vector<std::vector<double>> overlap(n_active, std::vector<double>(n_active));
    double** Cprev = Ca_prev_active_->pointer();
    double** SCap = SCa->pointer();

    // overlap[j][i] = <old[j] | new[i]> where j=old index, i=new index
    for (int j = 0; j < n_active; ++j) {  // j = old orbital index
        for (int i = 0; i < n_active; ++i) {  // i = new orbital index
            int mo_i = active_mo_indices_[i];
            double ov = 0.0;
            for (int mu = 0; mu < nso; ++mu) {
                ov += Cprev[mu][j] * SCap[mu][mo_i];
            }
            overlap[j][i] = ov;
        }
    }

    // Find best permutation: perm[j] = new index that best matches old index j
    std::vector<int> perm = find_best_orbital_matching(overlap, n_active);

    // Check if permutation differs from identity
    bool need_reorder = false;
    for (int j = 0; j < n_active; ++j) {
        if (perm[j] != j) {
            need_reorder = true;
            break;
        }
    }

    bool pairs_swapped = false;

    // NOTE: Orbital reordering is DISABLED because it causes SCF oscillations.
    // The FON swap that accompanies orbital reordering creates a feedback loop
    // where each iteration undoes the previous iteration's optimization work.
    // Phase fixing alone (below) is sufficient for FON solver stability.
    //
    // Original code (disabled):
    // if (need_reorder) {
    //     pairs_swapped = reorder_active_orbitals_by_continuity(perm);
    // }
    if (need_reorder && reks_debug_ >= 1) {
        outfile->Printf("  Orbital continuity: reordering detected but DISABLED\n");
        for (int j = 0; j < n_active; ++j) {
            outfile->Printf("    position %d would get new[%d], overlap=%.4f\n",
                            j, perm[j], overlap[j][perm[j]]);
        }
    }

    // Fix phases: after reordering, position j should have orbital similar to old[j]
    // Recompute SCa since Ca_ may have changed
    auto SCa_new = linalg::doublet(S_, Ca_, false, false);
    double** SCap_new = SCa_new->pointer();
    double** Cp = Ca_->pointer();

    for (int j = 0; j < n_active; ++j) {
        int mo_j = active_mo_indices_[j];
        // Compute overlap between old[j] and current orbital at position j
        double ov = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            ov += Cprev[mu][j] * SCap_new[mu][mo_j];
        }
        if (ov < 0.0) {
            // Flip phase
            for (int mu = 0; mu < nso; ++mu) {
                Cp[mu][mo_j] = -Cp[mu][mo_j];
            }
            if (reks_debug_ >= 1) {
                outfile->Printf("  Orbital continuity: flipped phase of orbital %d\n", j);
            }
        }
    }

    return pairs_swapped;
}

// ---------------------------------------------------------------------------
// Multi-Start FON Optimization for REKS(4,4)
// ---------------------------------------------------------------------------

void REKS::rex_solver_44_multi_start() {
    // Multi-start FON optimization:
    // 1. Generate starting points (diradical, closed-shell, continuation, HAM-DIAG)
    // 2. Optimize from each start using Trust-Region
    // 3. Select best solution based on criterion (ENERGY/DIABATIC/AUTO)

    using namespace reks;

    // Skip if FONs are frozen
    if (fon_oscillation_frozen_) {
        if (reks_debug_ >= 1) {
            outfile->Printf("\n  === Multi-Start REKS(4,4): FON frozen, skipping ===\n");
        }
        compute_weighting_factors();
        return;
    }

    // Wait for localization (same as trust_region_fon_optimizer_44)
    if (!fon_initialized_44_ && iteration_ < 2) {
        if (reks_debug_ >= 1) {
            outfile->Printf("  [MS] Waiting for localization (iteration %d < 2)\n", iteration_);
        }
        active_space_->set_pair_fon(0, 1.0);
        active_space_->set_pair_fon(1, 1.0);
        compute_weighting_factors();
        return;
    }

    // Get HAM-DIAG suggestion
    initialize_fon_from_hamiltonian_44();
    double ham_na = active_space_->pair(0).fon_p;
    double ham_nb = active_space_->pair(1).fon_p;

    // Generate starting points
    MultiStartGenerator generator;
    auto starts = generator.generate(prev_n_a_, prev_n_b_, ham_na, ham_nb);

    if (reks_debug_ >= 1) {
        outfile->Printf("\n  === Multi-Start REKS(4,4): FON Optimization ===\n");
        outfile->Printf("  Starting points: %zu\n", starts.size());
        for (size_t i = 0; i < starts.size(); ++i) {
            outfile->Printf("    [%zu] %s: (%.4f, %.4f)\n",
                           i, starts[i].name.c_str(), starts[i].n_a, starts[i].n_b);
        }
    }

    // Optimize from each starting point
    std::vector<FONSolution> solutions;
    for (size_t i = 0; i < starts.size(); ++i) {
        FONSolution sol = optimize_from_start_44(starts[i], static_cast<int>(i));
        if (sol.converged) {
            sol.classify();
            solutions.push_back(sol);
        }
    }

    if (solutions.empty()) {
        // No solutions converged - fall back to HAM-DIAG
        outfile->Printf("  [MS] Warning: No solutions converged, using HAM-DIAG\n");
        active_space_->set_pair_fon(0, ham_na);
        active_space_->set_pair_fon(1, ham_nb);
        compute_weighting_factors();
        fon_initialized_44_ = true;
        return;
    }

    // Remove duplicates
    std::vector<FONSolution> unique;
    for (const auto& sol : solutions) {
        bool is_dup = false;
        for (const auto& u : unique) {
            if (sol.is_duplicate_of(u)) {
                is_dup = true;
                break;
            }
        }
        if (!is_dup) {
            unique.push_back(sol);
        }
    }

    if (reks_debug_ >= 1 || reks_report_all_solutions_) {
        outfile->Printf("  Converged solutions: %zu total, %zu unique\n",
                       solutions.size(), unique.size());
        for (size_t i = 0; i < unique.size(); ++i) {
            const char* char_str = unique[i].character == FONCharacter::DIRADICAL ? "DIRADICAL" :
                                   unique[i].character == FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                                   "MIXED";
            outfile->Printf("    [%zu] E=%.10f, n=(%.4f, %.4f), %s\n",
                           i, unique[i].E_PPS, unique[i].n_a, unique[i].n_b, char_str);
        }
    }

    // Select best solution
    FONSolution selected = select_solution(unique, prev_n_a_, prev_n_b_,
                                           reks_branch_criterion_, reks_energy_tolerance_);

    // Apply selected solution
    active_space_->set_pair_fon(0, selected.n_a);
    active_space_->set_pair_fon(1, selected.n_b);
    fon_initialized_44_ = true;

    compute_weighting_factors();

    if (reks_debug_ >= 1) {
        const char* char_str = selected.character == FONCharacter::DIRADICAL ? "DIRADICAL" :
                               selected.character == FONCharacter::CLOSED_SHELL ? "CLOSED_SHELL" :
                               "MIXED";
        outfile->Printf("  Selected: E=%.10f, n=(%.4f, %.4f), %s [%s criterion]\n",
                       selected.E_PPS, selected.n_a, selected.n_b,
                       char_str, reks_branch_criterion_.c_str());
    }
}

reks::FONSolution REKS::optimize_from_start_44(const reks::FONStartPoint& start, int start_id) {
    // Optimize FON from a single starting point using Trust-Region
    // Returns converged FONSolution

    using namespace reks::constants;

    reks::FONSolution result;
    result.n_a = start.n_a;
    result.n_b = start.n_b;
    result.start_id = start_id;
    result.converged = false;

    // Set starting FON
    active_space_->set_pair_fon(0, start.n_a);
    active_space_->set_pair_fon(1, start.n_b);

    double n_a = start.n_a;
    double n_b = start.n_b;

    // Lambda to compute E_PPS at given FON values
    auto compute_E_PPS_at = [&](double na, double nb) -> double {
        double old_na = active_space_->pair(0).fon_p;
        double old_nb = active_space_->pair(1).fon_p;
        active_space_->set_pair_fon(0, na);
        active_space_->set_pair_fon(1, nb);
        double E = active_space_->compute_energy_PPS(E_micro_);
        active_space_->set_pair_fon(0, old_na);
        active_space_->set_pair_fon(1, old_nb);
        return E;
    };

    // Trust-Region optimization (simplified, fewer iterations)
    double Delta = TR_DELTA_INIT;
    double E_old = compute_E_PPS_at(n_a, n_b);

    for (int iter = 0; iter < 50; ++iter) {  // Reduced iterations for multi-start
        // Compute gradient
        active_space_->set_pair_fon(0, n_a);
        active_space_->set_pair_fon(1, n_b);
        std::vector<double> grad = active_space_->compute_gradient_PPS(E_micro_);

        // Boundary-aware effective gradient
        double eff_grad_na = grad[0];
        double eff_grad_nb = grad[1];
        if (n_a >= 2.0 - 1e-10 && grad[0] < 0.0) eff_grad_na = 0.0;
        if (n_b >= 2.0 - 1e-10 && grad[1] < 0.0) eff_grad_nb = 0.0;
        if (n_a <= 1e-10 && grad[0] > 0.0) eff_grad_na = 0.0;
        if (n_b <= 1e-10 && grad[1] > 0.0) eff_grad_nb = 0.0;

        double grad_norm = std::sqrt(eff_grad_na * eff_grad_na + eff_grad_nb * eff_grad_nb);

        // Check convergence
        if (grad_norm < FON_TOL) {
            result.n_a = n_a;
            result.n_b = n_b;
            result.E_PPS = compute_E_PPS_at(n_a, n_b);
            result.converged = true;
            break;
        }

        // Compute Hessian (flat -> 2x2)
        std::vector<double> hess_flat = active_space_->compute_hessian_PPS(E_micro_);
        std::vector<std::vector<double>> Hess = {
            {hess_flat[0], hess_flat[1]},
            {hess_flat[2], hess_flat[3]}
        };

        // Solve Trust-Region subproblem
        std::vector<double> eff_grad = {eff_grad_na, eff_grad_nb};
        std::vector<double> step = solve_trust_region_subproblem_2d(eff_grad, Hess, Delta);

        // Trial point with clamping
        double n_a_trial = std::max(0.0, std::min(2.0, n_a + step[0]));
        double n_b_trial = std::max(0.0, std::min(2.0, n_b + step[1]));

        // Compute actual vs predicted reduction
        double E_new = compute_E_PPS_at(n_a_trial, n_b_trial);
        double actual = E_old - E_new;
        double predicted = -(eff_grad_na * step[0] + eff_grad_nb * step[1]) -
                          0.5 * (step[0] * (Hess[0][0] * step[0] + Hess[0][1] * step[1]) +
                                 step[1] * (Hess[1][0] * step[0] + Hess[1][1] * step[1]));

        if (std::abs(predicted) < 1e-15) predicted = 1e-15;
        double rho = actual / predicted;

        // Accept/reject and update trust radius
        double step_norm = std::sqrt(step[0] * step[0] + step[1] * step[1]);

        if (rho > TR_ETA_VERY_GOOD) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::min(2.0 * Delta, TR_DELTA_MAX);
        } else if (rho > TR_ETA_GOOD) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
        } else if (rho > TR_ETA_ACCEPT) {
            n_a = n_a_trial;
            n_b = n_b_trial;
            E_old = E_new;
            Delta = std::max(0.5 * step_norm, TR_DELTA_MIN);
        } else {
            Delta = std::max(0.25 * step_norm, TR_DELTA_MIN);
        }

        // Check for trust radius collapse
        if (Delta < TR_DELTA_MIN * 10.0) {
            result.n_a = n_a;
            result.n_b = n_b;
            result.E_PPS = E_old;
            result.converged = true;
            break;
        }
    }

    // Final result
    if (!result.converged) {
        result.n_a = n_a;
        result.n_b = n_b;
        result.E_PPS = E_old;
        result.converged = true;  // Accept even if not fully converged
    }

    return result;
}

reks::FONSolution REKS::select_solution(
    const std::vector<reks::FONSolution>& solutions,
    double prev_na, double prev_nb,
    const std::string& criterion,
    double energy_tol)
{
    // Select best solution based on criterion

    if (solutions.empty()) {
        reks::FONSolution empty;
        return empty;
    }

    if (solutions.size() == 1) {
        return solutions[0];
    }

    // Find lowest energy solution
    const reks::FONSolution* lowest = &solutions[0];
    for (const auto& sol : solutions) {
        if (sol.E_PPS < lowest->E_PPS) {
            lowest = &sol;
        }
    }

    // Find diabatic solution (closest to previous)
    const reks::FONSolution* diabatic = &solutions[0];
    if (prev_na >= 0.0 && prev_nb >= 0.0) {
        double min_dist = solutions[0].diabatic_distance(prev_na, prev_nb);
        for (const auto& sol : solutions) {
            double dist = sol.diabatic_distance(prev_na, prev_nb);
            if (dist < min_dist) {
                min_dist = dist;
                diabatic = &sol;
            }
        }
    }

    // Selection based on criterion
    if (criterion == "ENERGY") {
        return *lowest;
    } else if (criterion == "DIABATIC") {
        return *diabatic;
    } else {  // AUTO
        // Use diabatic if within energy tolerance of lowest
        double gap = diabatic->E_PPS - lowest->E_PPS;
        if (gap <= energy_tol) {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTO] Diabatic within tolerance (gap=%.6f Ha <= %.6f Ha)\n",
                               gap, energy_tol);
            }
            return *diabatic;
        } else {
            if (reks_debug_ >= 1) {
                outfile->Printf("  [AUTO] Using lowest energy (gap=%.6f Ha > %.6f Ha)\n",
                               gap, energy_tol);
            }
            return *lowest;
        }
    }
}

}  // namespace scf
}  // namespace psi
