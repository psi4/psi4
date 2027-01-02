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
// The interface to cuEST was contributed by NVIDIA under the following terms:
// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved.
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef HF_H
#define HF_H

#include <limits>
#include <utility>
#include <vector>
#include <functional>
#include "psi4/libmints/wavefunction.h"
#include "psi4/libmints/vector3.h"
#include "psi4/psi4-dec.h"

#include "psi4/pybind11.h"

#ifdef USING_OpenTrustRegion
namespace OTR {
    #include "opentrustregion.h"
}
#endif

namespace psi {
using PerturbedPotentialFunction = std::function<SharedMatrix(SharedMatrix)>;
using PerturbedPotentials = std::map<std::string, PerturbedPotentialFunction>;
class Vector;
class JK;
class PCM;
class SuperFunctional;
class VBase;
class BasisSet;
class DIISManager;
class PSIO;
namespace scf {

class HF : public Wavefunction {
   protected:
    /// The kinetic energy matrix
    SharedMatrix T_;
    /// The 1e potential energy matrix
    SharedMatrix V_;
    /// A temporary spot for the H matrix
    SharedMatrix Horig_;
    /// The DFT potential matrices (nice naming scheme)
    SharedMatrix Va_;
    SharedMatrix Vb_;
    /// The orthogonalization matrix (symmetric or canonical)
    SharedMatrix X_;
#ifdef USING_cuEST
    /// Device copy of X
    std::vector<double *> d_X_;
    /// Free d_X_. finalize() is not reached when the SCF throws, so ~HF() calls this too.
    void release_device_X();
#endif

    /// List of external potentials to add to Fock matrix and updated at every iteration
    /// e.g. PCM potential
    std::vector<SharedMatrix> external_potentials_;

    /// Map of external potentials/perturbations to add to the CPSCF two-electron contribution
    /// e.g. PCM or PE potential
    PerturbedPotentials external_cpscf_perturbations_;

    /// Old C Alpha matrix (if needed for MOM)
    SharedMatrix Ca_old_;
    /// Old C Beta matrix (if needed for MOM)
    SharedMatrix Cb_old_;

    /// User defined orbitals
    SharedMatrix guess_Ca_;
    SharedMatrix guess_Cb_;

    // Q: right now, thresholds are removed from Wfn since only appear once, py-side.
    //    should we instead store here the E & D to which SCF was converged?

    /// Table of energy components
    std::map<std::string, double> energies_;

    /// Basis list for SAD
    std::vector<std::shared_ptr<BasisSet>> sad_basissets_;
    std::vector<std::shared_ptr<BasisSet>> sad_fitting_basissets_;

    /// Current Iteration
    int iteration_;

    /// Did the SCF converge?
    bool converged_;

    /// Nuclear repulsion energy
    double nuclearrep_;

    /// DOCC vector from input (if found)
    bool input_docc_;

    /// SOCC vector from input (if found)
    bool input_socc_;

    /// Whether its broken symmetry solution or not
    bool broken_symmetry_;

    // Initial SAD doubly occupied may be more than ndocc
    Dimension original_nalphapi_;
    Dimension original_nbetapi_;
    int original_nalpha_;
    int original_nbeta_;
    // Reset occupations in SCF iteration?
    bool reset_occ_;
    // SAD guess, non-idempotent guess density?
    bool sad_;

    /// Mapping arrays
    int* so2symblk_;
    int* so2index_;

    /// SCF algorithm type
    std::string scf_type_;

    /// The value below which integrals are neglected
    double integral_threshold_;

    /// The soon to be ubiquitous JK object
    std::shared_ptr<JK> jk_;

    /// Are we to do MOM?
    bool MOM_enabled_;
    /// Are we to do excited-state MOM?
    bool MOM_excited_;
    /// MOM performed?
    bool MOM_performed_;

    /// Frac started? (Same thing as frac_performed_)
    bool frac_performed_;
    /// The orbitals _before_ scaling needed for Frac
    SharedMatrix unscaled_Ca_;
    SharedMatrix unscaled_Cb_;

    /// DIIS manager intiialized?
    bool initialized_diis_manager_;
    /// DIIS manager for all SCF wavefunctions
    py::object diis_manager_;

    /// When do we start collecting vectors for DIIS
    int diis_start_;
    /// Are we even using DIIS?
    int diis_enabled_;

    // parameters for hard-sphere potentials
    double radius_;     // radius of spherical potential
    double thickness_;  // thickness of spherical barrier
    int r_points_;      // number of radial integration points
    int theta_points_;  // number of colatitude integration points
    int phi_points_;    // number of azimuthal integration points

    /// DFT variables
    std::shared_ptr<SuperFunctional> functional_;

    // CPHF info
    int cphf_nfock_builds_;
    bool cphf_converged_;

    /// Edit matrices if we are doing canonical orthogonalization
    virtual void prepare_canonical_orthogonalization() { return; }

    /// Prints the orbital occupation
    void print_occupation();

    /// Common initializer
    void common_init();
    /// Part of the common initializer that runs after subclass specific tasks
    void subclass_init();
    /// Construct the DFT potential.
    virtual void setup_potential() { throw PSIEXCEPTION("setup_potential virtual"); };

    /// Maximum overlap method for prevention of oscillation/excited state SCF
    void MOM();
    /// Start the MOM algorithm (requires one iteration worth of setup)
    void MOM_start();
    /// Perform MOM operations for a single spincase
    void MOM_spincase(const Dimension& npi, Vector& orb_energies, Matrix& old_C, Matrix& new_C);

    /// Fractional occupation UHF/UKS
    void frac();

    /// The occupation the aufbau principle gives for the current orbital energies, as
    /// (alpha, beta) counts per irrep, without assigning it. Used by find_occupation() through next_occupation().
    std::pair<Dimension, Dimension> aufbau_occupation() const;

    /// Determine how many core and virtual orbitals to freeze
    void compute_fcpi();

    /// Prints the orbitals energies and symmetries (helper method)
    void print_orbital_pairs(const char* header, std::vector<std::pair<double, std::pair<std::string, int>>> orbs);

    /// Which set of iterations we're on in this computation, e.g., for stability
    /// analysis, where we want to retry SCF without going through all of the setup
    int attempt_number_;

    /// The number of electrons
    int nelectron_;

    /// The charge of the system
    int charge_;

    /// The multiplicity of the system (specified as 2 Ms + 1)
    int multiplicity_;

    /// SAD Guess and propagation
    virtual void compute_SAD_guess(bool natorb);
    /// Huckel guess
    virtual void compute_huckel_guess(bool updated_rule);
    /// Forms the SAPGAU guess
    virtual void compute_sapgau_guess();

    /** Transformation, diagonalization, and backtransform of Fock matrix */
    virtual void diagonalize_F(const SharedMatrix& F, SharedMatrix& C, std::shared_ptr<Vector>& eps);

    /** Form Fia (for DIIS) **/
    virtual SharedMatrix form_Fia(SharedMatrix Fso, SharedMatrix Cso, const Dimension& noccpi);

    /** Performs any operations required for a incoming guess **/
    virtual void format_guess();

   public:
    HF(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> funct, Options& options,
       std::shared_ptr<PSIO> psio);

    ~HF() override;

    /// Get and set current iteration
    int iteration() const { return iteration_; }
    void set_iteration(int iter) { iteration_ = iter; }

    /// Are we even using DIIS?
    bool diis_enabled() const { return bool(diis_enabled_); }
    void set_diis_enabled(bool tf) { diis_enabled_ = int(tf); }

    /// When do we start collecting vectors for DIIS
    int diis_start() const { return diis_start_; }
    void set_diis_start(int iter) { diis_start_ = iter; }

    /// Frac performed current iteration?
    bool frac_performed() const { return frac_performed_; }
    void set_frac_performed(bool tf) { frac_performed_ = tf; }

    /// Run the SCF through OpenOrbitalOptimizer. Returns whether it stopped at the
    /// second-order handoff point rather than finishing the SCF itself.
    virtual bool openorbital_scf() { throw PSIEXCEPTION("openorbital_scf is virtual; it has not been implemented for your class"); };

    /// SO-basis orbital columns (one block per irrep) as a single C1 AO-basis matrix,
    /// columns concatenated irrep by irrep and multiplied by scale. Used to hand
    /// OpenOrbitalOptimizer's trial orbitals to VBase::set_Cocc, which the cuEST XC
    /// path builds V from (it does not read the density given to set_D).
    SharedMatrix so_columns_to_ao(const SharedMatrix& Cso, double scale) const;

    /// What the last OpenOrbitalOptimizer iteration reached: the energy change it reported and
    /// the orbital gradient, scaled as the first-order loop measures it. Recorded as the
    /// convergence callback goes past, because a FAIL_ON_MAXITER throw leaves before the
    /// solver's orbitals are copied into Ca_ -- the wavefunction still holds the guess, so
    /// nothing downstream can measure what the run actually reached. NaN until one has run.
    double ooo_final_energy_delta() const { return ooo_final_energy_delta_; }
    double ooo_final_d_rms() const { return ooo_final_d_rms_; }
    double ooo_final_energy_delta_ = std::numeric_limits<double>::quiet_NaN();
    double ooo_final_d_rms_ = std::numeric_limits<double>::quiet_NaN();

    /// Runs the SCF using OpenTrustRegion to the energy and orbital-gradient thresholds given,
    /// which are the driver's E_/D_CONVERGENCE unless iterations() was handed others. Returns
    /// the solver's error code (0 on success) rather than throwing, so the driver can honour
    /// FAIL_ON_MAXITER.
    int opentrustregion_scf(double e_conv, double d_conv, bool restart = false);

    /// Total energy at each OpenTrustRegion macro-iteration, so the Python driver can
    /// report SCF ITERATIONS / SCF TOTAL ENERGIES the same way the internal solver does.
    const std::vector<double>& otr_iteration_energies() const { return otr_iteration_energies_; }
    std::vector<double> otr_iteration_energies_;

    /// Whether OpenTrustRegion stopped at its floating-point precision floor with *neither*
    /// half of this SCF's convergence test met. Not an error code: the solver reports success.
    /// Meeting one half and missing the other is ordinary at the floor and is reported in the
    /// output rather than flagged here, so this means the orbitals are genuinely unconverged.
    bool otr_stopped_short() const { return otr_stopped_short_; }
    bool otr_stopped_short_ = false;

    /// The orbital gradient and energy change OpenTrustRegion finished on, for sizing the
    /// first-order polish and for reporting what precision was actually reached.
    double otr_final_grad_rms() const { return otr_final_grad_rms_; }
    double otr_final_energy_delta() const { return otr_final_energy_delta_; }
    double otr_final_grad_rms_ = 0.0;
    double otr_final_energy_delta_ = 0.0;

    /// The message of a C++ exception a callback caught rather than let unwind through
    /// OpenTrustRegion's Fortran frames, for the driver to report. Empty if none was raised.
    const std::string& otr_callback_error() const { return otr_callback_error_; }
    std::string otr_callback_error_;

#ifdef USING_OpenTrustRegion
    /// OpenTrustRegion's iteration log in its own format, held back for printing.
    std::string otr_log_;
    /// The solver state, refreshed by OTR before each callback, so a macro iteration
    /// can report its microiteration count as internal SOSCF does. Null outside a solve.
    const OTR::solver_state_type* otr_state_ = nullptr;
    /// How many times OTR has called back with a new point this solve. Its own macro counter
    /// is only advanced after the callback returns, so this is what says which macro
    /// iteration the callback is reporting.
    int otr_macro_calls_ = 0;
    /// Whether this run is an occupation restart, whose first macro iteration is a J/K build
    /// no row has reported yet. On the first run that point is the handoff, already printed.
    bool otr_restart_ = false;
    /// The energy the previous run finished on. A restart has no earlier point of its own, so
    /// this is the baseline both its first row and the end-of-run energy test measure against.
    double otr_restart_prev_func_ = 0.0;

    void otr_record_iteration(OTR::c_real func);
    bool otr_converged() const;
    virtual OTR::c_int otr_update_orbs(const OTR::c_real* kappa, OTR::c_real* func, OTR::c_real* grad,
                                       OTR::c_real* h_diag, OTR::hess_x_fp* hess_x_fp) {
        throw PSIEXCEPTION("OpenTrustRegion interface has not been implemented for your class");
    };
    virtual OTR::c_int otr_hess_x(const OTR::c_real* x, OTR::c_real* out) {
        throw PSIEXCEPTION("OpenTrustRegion interface has not been implemented for your class");
    };
    virtual OTR::c_int otr_obj_func(const OTR::c_real* kappa, OTR::c_real* func) {
        throw PSIEXCEPTION("OpenTrustRegion interface has not been implemented for your class");
    };

    /// The number of non-redundant parameters
    virtual int otr_n_param()  {
        throw PSIEXCEPTION("OpenTrustRegion interface has not been implemented for your class");
    };
    int otr_n_param_ = 0;

    /// The orbital gradient at the current orbitals, measured as compute_orbital_gradient in
    /// the Python driver measures it for the first-order iterations, so that D_CONVERGENCE
    /// means the same thing for OpenTrustRegion. Its own parameter gradient is scaled differently.
    virtual double otr_orbital_gradient() {
        throw PSIEXCEPTION("OpenTrustRegion interface has not been implemented for your class");
    };

    /// Cached convergence quantities for OpenTrustRegion custom convergence checks. Initialized
    /// here because opentrustregion_scf reads otr_curr_func_ before any callback has set it.
    bool otr_has_prev_func_ = false;
    bool otr_has_curr_func_ = false;
    double otr_prev_func_ = 0.0;
    double otr_curr_func_ = 0.0;
    double otr_grad_rms_ = 0.0;
    double otr_e_conv_ = 0.0;
    double otr_d_conv_ = 0.0;
#endif

    /// Are we to do excited-state MOM?
    bool MOM_excited() const { return MOM_excited_; }
    void set_MOM_excited(bool tf) { MOM_excited_ = tf; }

    /// MOM performed?
    bool MOM_performed() const { return MOM_performed_; }
    void set_MOM_performed(bool tf) { MOM_performed_ = tf; }

    // Q: MOM_started_ was ditched b/c same info as MOM_performed_

    /// Which set of iterations we're on in this computation, e.g., for stability
    /// analysis, where we want to retry SCF without going through all of the setup
    int attempt_number() const { return attempt_number_; }
    void set_attempt_number(int an) { attempt_number_ = an; }

    /// Check the stability of the wavefunction, and correct (if requested)
    /// For UHF, this is defined Python-side. The other methods should be joining it.
    virtual bool stability_analysis();

    /** Computes the initial energy. */
    virtual double compute_initial_E() { return 0.0; }

    const std::string& scf_type() const { return scf_type_; }

    /// Check MO phases
    void check_phases();

    /// Prints the orbitals in arbitrary order (works with MOM)
    void print_orbitals();

    /// Prints some opening information
    void print_header();

    /** Compute/print spin contamination information (if unrestricted) **/
    void print_stability_analysis(std::vector<std::pair<double, int>>& vec) const;

    virtual void compute_spin_contamination();

    /// The DIIS object
    // std::shared_ptr<py::object> is probably saner, but that hits a compile error.
    // Quite probably https://github.com/pybind/pybind11/issues/787
    py::object& diis_manager() { return diis_manager_; }
    void set_diis_manager(py::object& manager) { diis_manager_ = manager; }
    bool initialized_diis_manager() const { return initialized_diis_manager_; }
    void set_initialized_diis_manager(bool tf) { initialized_diis_manager_ = tf; }

    /// The JK object (or null if it has been deleted)
    std::shared_ptr<JK> jk() const { return jk_; }

    /// Sets the internal JK object (expert)
    void set_jk(std::shared_ptr<JK> jk);

    /// The DFT Functional object (or null if it has been deleted)
    std::shared_ptr<SuperFunctional> functional() const { return functional_; }

    /// The DFT Potential object (or null if it has been deleted)
    /// This needs to be virtual so that subclasses can enforce their
    /// particular potential's derived class.
    virtual std::shared_ptr<VBase> V_potential() const = 0;

    /// Returns the occupation vectors
    std::shared_ptr<Vector> occupation_a() const;
    std::shared_ptr<Vector> occupation_b() const;

    /// Save the current density and energy.
    virtual void save_density_and_energy();

    /// Reset to the user-specified DOCC/SOCC if any, and zero's otherwise.
    /// Fractional occupation requires this.
    void reset_occupation();

    /// Compute energy for the iteration.
    virtual double compute_E();

    /** Applies second-order convergence acceleration */
    virtual int soscf_update(double soscf_conv, int soscf_min_iter, int soscf_max_iter, bool soscf_print);

    /// Figure out how to occupy the orbitals in the absence of DOCC and SOCC
    void find_occupation();

    /// What find_occupation() would leave the occupation as, without changing anything, for
    /// a caller that has to know whether it is about to move. MOM and a given DOCC/SOCC each
    /// keep the occupation already set, so only the aufbau branch can move it.
    std::pair<Dimension, Dimension> next_occupation() const;

    /** Performs DIIS extrapolation */
    virtual bool diis(double dnorm) { return false; }

    /** Compute the orbital gradient */
    virtual double compute_orbital_gradient(bool save_diis, int max_diis_vectors) { return 0.0; }

    /** Applies damping to the density update */
    virtual void damping_update(double);

    /// Clears memory and closes files (Should they be open) prior to correlated code execution
    /// Derived classes override it for additional operations and then call HF::finalize()
    virtual void finalize();

    /// Semicanonicalizes ROHF/CUHF orbitals, breaking the alpha-beta degeneracy
    /// On entrance, there's only one set of orbitals and orbital energies.  On
    /// exit, the alpha and beta Fock matrices correspond to those in the semicanonical
    /// basis, and there are distinct alpha and beta C and epsilons, also in the
    /// semicanonical basis.
    virtual void semicanonicalize();

    /// Renormalize orbitals to 1.0 before saving
    void frac_renormalize();
    void frac_helper();

    /// Formation of H is the same regardless of RHF, ROHF, UHF
    // Temporarily converting to virtual function for testing embedding
    // potentials.  TDC, 5/23/12.
    virtual void form_H();

    /// Do any needed integral JK setup
    virtual void initialize_gtfock_jk();

    /// Formation of S^+1/2 and S^-1/2 are the same
    void form_Shalf();

    /// Form the guess (guarantees C, D, and E)
    virtual void guess();

    /// Compute the MO coefficients (C_) using level shift, including update Aufbau occupation
    virtual void form_C(double shift = 0.0);
    /** Compute the MO coefficients (C_) using level shift, leaving the occupation alone.
        form_C is this followed by find_occupation. Generally, use form_C, but this can
        be useful when having already optimized against a particular occupation, one wants
        to diagonalize to update the orbitals without having the aufbau rule reassign underneath it. */
    virtual void diagonalize_orbitals(double shift = 0.0);
    /** Computes the initial MO coefficients (default is to call form_C) */
    virtual void form_initial_C() { form_C(); }

    /// Computes the density matrix (D_)
    virtual void form_D();

    /// Computes the density matrix (V_)
    virtual void form_V();

    /** Computes the Fock matrix */
    virtual void form_F();
    /** Computes the initial Fock matrix (default is to call form_F) */
    virtual void form_initial_F() { form_F(); }

    /** Forms the G matrix */
    virtual void form_G();

    /** Form X'(FDS - SDF)X (for DIIS) **/
    virtual SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso);

    /** Rotates orbitals inplace C' = C exp(U), U = antisymmetric matrix from x */
    void rotate_orbitals(SharedMatrix C, const SharedMatrix x);

    /// Hessian-vector computers and solvers
    virtual std::vector<SharedMatrix> onel_Hx(std::vector<SharedMatrix> x);
    virtual std::vector<SharedMatrix> twoel_Hx(std::vector<SharedMatrix> x, bool combine = true,
                                               std::string return_basis = "MO");
    virtual std::vector<SharedMatrix> cphf_Hx(std::vector<SharedMatrix> x);
    virtual std::vector<SharedMatrix> cphf_solve(std::vector<SharedMatrix> x_vec, double conv_tol = 1.e-4,
                                                 int max_iter = 10, int print_lvl = 1);

    // CPHF data
    bool cphf_converged() { return cphf_converged_; }
    int cphf_nfock_builds() { return cphf_nfock_builds_; }

    // Return the DFT potenitals
    SharedMatrix Va() { return Va_; }
    SharedMatrix Vb() { return Vb_; }

    // Set guess occupied orbitals, nalpha and nbeta will be taken from the number of passed in eigenvectors
    void guess_Ca(SharedMatrix Ca) { guess_Ca_ = Ca; }
    void guess_Cb(SharedMatrix Cb) { guess_Cb_ = Cb; }

    // Expert option to reset the occuption or not at iteration zero
    bool reset_occ() const { return reset_occ_; }
    void set_reset_occ(bool reset) { reset_occ_ = reset; }
    // Expert option to toggle non-idempotent density matrix or not at iteration zero
    bool sad() const { return sad_; }
    void set_sad(bool sad) { sad_ = sad; }

    // SAD information
    void set_sad_basissets(std::vector<std::shared_ptr<BasisSet>> basis_vec) { sad_basissets_ = basis_vec; }
    void set_sad_fitting_basissets(std::vector<std::shared_ptr<BasisSet>> basis_vec) {
        sad_fitting_basissets_ = basis_vec;
    }

    // Energies data
    void set_energies(std::string key, double value) { energies_[key] = value; }
    double get_energies(std::string key) { return energies_[key]; }

    // External potentials
    void clear_external_potentials() { external_potentials_.clear(); }
    void push_back_external_potential(const SharedMatrix& Vext) { external_potentials_.push_back(Vext); }
    void set_external_cpscf_perturbation(const std::string name, PerturbedPotentialFunction fun) {
        external_cpscf_perturbations_[name] = fun;
    }
    void clear_external_cpscf_perturbations() { external_cpscf_perturbations_.clear(); }
    void compute_fvpi();
};

#ifdef USING_OpenTrustRegion
extern "C" OTR::obj_func_fn otr_obj_func_wrapper;
extern "C" OTR::hess_x_fn otr_hess_x_wrapper;
extern "C" OTR::update_orbs_fn otr_update_orbs_wrapper;
extern "C" OTR::conv_check_fn otr_conv_check_wrapper;
#endif

}  // namespace scf
}  // namespace psi

#endif
