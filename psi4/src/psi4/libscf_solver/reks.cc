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



}  // namespace scf
}  // namespace psi
