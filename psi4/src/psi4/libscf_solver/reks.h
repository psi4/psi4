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

#ifndef REKS_H
#define REKS_H

#include "hf.h"
#include "psi4/libreks/reks_si_types.h"
#include "psi4/libreks/reks_arch.h"
#include "psi4/libreks/reks_cassette.h"
#include "psi4/libreks/reks_reel.h"
#include "psi4/libreks/reks_convergence.h"
#include "psi4/libfock/v.h"
#include <vector>
#include <memory>
#include <utility>
#include <array>
#include <string>

namespace psi {
namespace reks {
class FonStep;
class GvbDiisDriver;
class TrahDriver;
namespace report {
struct ReportFrame;
}
namespace xc {
class MicrostateXC;
}
}
namespace scf {


/// @class REKS
/// @brief Restricted Ensemble-referenced Kohn-Sham (REKS) SCF engine.
///
/// SCF over the Catalog/Cassette/Reel active space; the SCF flow is
/// the same across all REKS(N,M) variants.
class REKS : public HF {
   protected:
    SharedMatrix G_;
    SharedMatrix J_;
    SharedMatrix K_;
    SharedMatrix wK_;

    /// Offset-ABI view of the loaded catalog blob (base pointer + header).
    reks::studio::Catalog catalog_{};

    /// Mutable runtime state owned by REKS for the Catalog path (FONs,
    /// per-microstate Focks/energies, lagrangians, base densities, ...).
    /// Sized from catalog_ + nsopi_/nso_.
    reks::studio::Reel reel_;

    /// SA cassette: the SCF ensemble pool (union over the run's declared sectors)
    /// plus the sector-less extra determinants at the tail; sole dispatcher over
    /// the global-L space, with per-sector config sublists for FON attribution.
    reks::studio::Cassette sa_cassette_;

    /// SI cassettes: one per user SI_REKS_CONFIGS entry, in order.
    std::vector<reks::studio::Cassette> si_cassettes_;

    /// Built once at init from the SA cassette and si_cassettes_ (see CallSheet).
    reks::studio::CallSheet call_sheet_;

    /// Joint-optimizer FON block table: one entry per (run sector s, generation gen)
    /// with gen in [0, sa_cassette_.n_generations()). The offset field is unset here
    /// (0); each optimizer pass lays out offsets after the orbital-rotation block.
    /// Rebuilt once per init from the SA cassette.
    std::vector<reks::studio::FonBlock> fon_blocks_;

    /// Blob sector -> run sector ordinal, -1 when a blob sector is not part of this
    /// run. Built once at init.
    std::vector<int> blob_to_run_sector_;

    /// Run sector ordinal s -> blob sector index (the inverse of blob_to_run_sector_
    /// over declared sectors). Size = number of declared run sectors.
    std::vector<int> run_to_blob_;

    /// Build fon_blocks_ from the SA cassette and (re)size persistent per-block
    /// optimizer state (AHC FON smoothing) seeded per (s, gen). Idempotent.
    void build_fon_blocks();

    /// Run sector ordinal owning global config index K (via the catalog's blob
    /// sector decode and blob_to_run_sector_). -1 if K is outside the run's sectors.
    [[nodiscard]] int run_sector_of_config(int K) const {
        const int b = catalog_.sector_of_config(K);
        return (b >= 0 && b < static_cast<int>(blob_to_run_sector_.size()))
            ? blob_to_run_sector_[b] : -1;
    }

    /// Catalog view bound to run sector s's blob manifold: sector-local config
    /// indices and names resolve within that sector's block, and n_generations()
    /// reflects it. Cheap value copy (the blob buffers are shared by pointer).
    [[nodiscard]] reks::studio::Catalog catalog_sector_view(int s) const {
        return catalog_.bound_to(run_to_blob_[s]);
    }

    /// Assemble the symmetrized F_REKS_MO = sum_L C_L-weighted microstate Focks
    /// into reel_.F_reks_MO (symmetric).
    void assemble_F_reks_MO();

    /// assemble_F_reks_MO(), then the pure-GGA virt-virt block of F_reks_MO from H + G.
    void assemble_F_reks();

    /// Build the core density into reel_.D_core and the one-electron trace of
    /// every SA-referenced occupation pattern into reel_.base_density_e1.
    void build_base_densities();

    /// Da_ = reel_.D_core + sum_{i in [Ncore_, nalphapi_[0])} c_i c_i^T, the
    /// aufbau-proxy closed-shell density over the occupied columns of Ca_.
    /// Requires reel_.D_core current for the same Ca_.
    void form_Da_from_core();

    /// Build the SA per-L Focks (AO + MO) for the SA cassette's active microstate set.
    /// SI-only L's outside that set are left unfilled until post-SCF.
    void build_sa_focks();

    /// Alpha/beta base-density bitmask for microstate L: sum_i occ[i] << i over
    /// the active orbitals, read from sa_cassette_.microstate(L).
    [[nodiscard]] int base_idx(int L, bool alpha) const;

    int Ncore_ = -1;                       ///< Number of core (doubly occupied) orbitals
    std::vector<int> active_mo_indices_;

    bool si_computed_ = false;

    std::vector<reks::SIResult> si_results_;

    /// Primary (first) cassette result; empty while compute_si() has not run.
    [[nodiscard]] const reks::SIResult& primary_si_result() const;

    /// (ij|kl) tiles over the canonical union of the SI coupling pairs and the
    /// full off-diagonal active pair set. Rebuilt on every compute_si() run.
    reks::ActiveEriTiles active_eri_pool_;

    /// Persistent workspace for build_generalized_fock(). Aliased to its return
    /// value. Callers must not hold the SharedMatrix across another call.
    mutable SharedMatrix F_gen_workspace_;

    /// Per-iter Ca_subset("SO","OCC") cache, valid within one SCF iter (Ca_ does
    /// not change between fill and use).
    SharedMatrix C_occ_cache_;

    /// Stepped state of the last form_C step (Ca, eps, FONs).
    SharedMatrix stage_Ca_;
    SharedVector stage_eps_;
    std::vector<reks::studio::FONSnapshot> stage_fons_;
    /// True between a form_C step and the head of the next form_G.
    bool staged_ = false;

    /// Spin-polarized XC for microstates whose D_alpha may differ from D_beta.
    std::unique_ptr<reks::xc::MicrostateXC> ms_xc_;

    /// RKS XC for the closed-shell SCF density Da_ (Db_ aliases Da_).
    std::shared_ptr<psi::RV> rv_potential_;

    /// Per-generation FON lower bound, indexed by generation (0=n, 1=m, 2=u, ...).
    /// reks_fon_lower_[g] >= 0 pins active generation-g geminal FONs to
    /// [reks_fon_lower_[g], 2]; < 0 disables. Set from REKS_<G>_FON options,
    /// each defaulting to -1.
    std::array<double, reks::studio::kMaxGen> reks_fon_lower_{};

    /// E_SA / FON trace behind the reports(4) iteration diagnostics.
    reks::ConvergenceTrace trace_;

    /// Adaptive level-shift + MOM-style reorder applied around the F_MO diagonalization.
    reks::OrbitalGuard orbital_guard_;

    /// TRAH combined solver (joint orbital+FON) toggle.
    bool use_trah_ = false;
    /// True only while GVB-DIIS has not activated; use_trah_ itself never resets after a
    /// TRAH warmup hands off.
    bool trah_live() const;
    /// Joint kappa+FON step driver with its cross-iteration state; present only when use_trah_.
    std::unique_ptr<reks::TrahDriver> trah_;

    double trah_gorb_norm_ = 0.0;              ///< ||g_orb||_F at the current Fock (TRAH convergence gate)

    /// Fixed base-sector ordinal of the SA cassette; the default sector for calls
    /// that take no explicit run-sector argument.
    int sa_sector() const { return sa_cassette_.sector(); }
    /// SA-context FON snapshot (reel_.fon_state[sa_sector()]).
    const reks::studio::FONSnapshot& sa_fons() const { return reel_.fon_state[sa_sector()]; }
    reks::studio::FONSnapshot&       sa_fons()       { return reel_.fon_state[sa_sector()]; }

    /// GVB-DIIS (Muller, R. P. et al. J. Chem. Phys. 1994, 100, 1226).
    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    bool use_plain_ = false;                   ///< No accelerator: plain F_reks diag + FON Newton
    /// GVB-DIIS driver with its cross-iteration state; present only when use_gvb_diis_.
    std::unique_ptr<reks::GvbDiisDriver> gvb_;
    SharedMatrix F_gen_;                       ///< Cached generalized Fock for reuse within the iter

    /// FON Newton relaxation with its seed state; relaxes the FON whenever TRAH does not.
    std::unique_ptr<reks::FonStep> fon_step_;

    /// Frobenius orbital gradient -> rms per matrix element (D_CONVERGENCE units).
    double gorb_rms(double gorb_fro) const { return gorb_fro / nmopi_[0]; }

    /// Per-run convergence quality: wfn variables + the [QUALITY] trace line.
    void report_convergence_quality();

    /// Orbital-gradient norm over all rotation pairs (aa, ca, cv, av). frozen flags aa pairs
    /// to exclude, over the i<j packing; empty measures every rotation.
    double compute_full_gradient_norm(SharedMatrix F_gen, const std::vector<char>& frozen) const;

    /// Determined (non-variational) rotations of the active space, flagged over the
    /// active-active i<j packing: 1 for a pair of orbitals carrying the same role in two
    /// different geminals, 0 otherwise. Length n_act*(n_act-1)/2, all zero when fewer than
    /// two geminals are open.
    std::vector<char> same_role_aa_frozen() const;

    /// AO Fock of the uniform active density: h + J[2 D_core + q sum_k D_k]
    /// - x_alpha K[D_core + (q/2) sum_k D_k], q = N_act/n_act. Invariant under every
    /// active-active rotation. Reuses the reel J/K cache; no JK build. Null when that cache
    /// is absent.
    SharedMatrix build_uniform_active_fock() const;

    /// Block-diagonal active-space rotation V taking the active orbitals to the eigenvectors
    /// of build_uniform_active_fock() inside each role block (role r = orbitals[r] of every
    /// geminal), ascending eigenvalue against ascending MO index, positive diagonal.
    /// Null when the reel J/K cache is absent or fewer than two geminals are open.
    /// eigs / offdiag_norm, when non-null, receive the role-block eigenvalues in role order
    /// and the Frobenius norm of the role blocks' off-diagonal part.
    SharedMatrix same_role_canonicalizer(std::vector<double>* eigs = nullptr,
                                         double* offdiag_norm = nullptr) const;

    /// Rotates the active orbitals of Ca_ by same_role_canonicalizer() and sets their eps to
    /// the Fock diagonal. No-op when that returns null.
    void canonicalize_same_role_frame();

    /// READ-guess FON channel bypassing the reks_common_init reset of reel_.fon_state
    /// to FON=1.0: one gen-0 (n) matrix per run sector s. Presence of any sector's
    /// gen-0 guess + guess_Ca_ marks the loaded basis as trusted (resets skipped).
    std::vector<SharedMatrix> guess_fon_;

    /// READ guesses for the higher FON generations (gen >= 1: m, u, ...), per run
    /// sector s: guess_fon_upper_[s][gen] holds that generation's saved FON, null
    /// when absent.
    std::vector<std::array<SharedMatrix, reks::studio::kMaxGen>> guess_fon_upper_;

    /// True when any run sector carries a gen-0 READ FON guess (trusted-basis sentinel).
    [[nodiscard]] bool has_read_fon_guess() const {
        for (const auto& m : guess_fon_) if (m) return true;
        return false;
    }
    /// Clear every sector's READ FON guess (boundary-trap escape).
    void clear_read_fon_guess() {
        for (auto& m : guess_fon_) m.reset();
    }

    /// Allocates SCF matrices with beta aliased to alpha (REKS is restricted);
    /// sets the report level from REKS_REPORT_LEVEL, then dispatches to subclass_init().
    void reks_common_init();

    /// iter<=0 form_C on a trusted READ guess: no-op on Ca_, copies F_MO diagonal
    /// into epsilon_a_.
    void form_C_read_guess_update();

    /// Copies the live Ca_, epsilon_a_ and reel_.fon_state into the stage buffers.
    void stage_in();
    /// Swaps live state and stage buffers in place and sets staged_.
    void stage_out();
    /// Orbital step of form_C for iteration > 0: ORB-DIIS rotation, or TRAH step and F_MO diag.
    void form_C_step(double shift);

    /// form_D, then the SA microstate Focks, C_L and E_L of the live state.
    void evaluate_frame();

    /// Validate reel_ array sizes against the catalog (base-density count,
    /// SA microstate count); throws on mismatch. Allocates nothing.
    void allocate_reks_matrices();

    /// Compute microstate energies E_L
    void compute_sa_energies();

    /// Compute the per-microstate weighting factors C_L.
    void compute_weighting_factors();

    /// Build each SI cassette's Hamiltonian from the converged SCF orbitals into
    /// si_results_. No-op if already run (si_computed_).
    void compute_si();

    void setup_potential() override;  ///< RV potential plus the microstate XC evaluator
    void save_density_and_energy() override;
    double compute_initial_E() override;
    /// REKS-specific guess: READ propagates full Ca (incl. active virtuals)
    /// without touching nalphapi_/nalpha_; all other types delegate to HF::guess().
    void guess() override;
    /// S>0: symmetric occupation proxy nalphapi_ = nbetapi_ = Ncore_ + n_active_orbitals()
    /// (Ms=0 densities are spin-symmetric); S=0 delegates to the HF aufbau.
    void find_occupation() override;
    /// Makes C a full S-orthonormal basis on irrep h: S-metric MGS over the loaded cols
    /// 0..n_loaded-1 (dropping linearly dependent ones, survivors compacted to the front
    /// in order), then seeds the remaining cols from X. Returns the surviving loaded count.
    static int complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                      int n_loaded, int h);
    void form_D() override;
    void form_G() override;
    void form_V() override;           ///< Closed-shell XC of Da_ through RV
    void form_F() override;
    void form_initial_F() override;  ///< SAD iteration: H + G of the SAD density; otherwise form_F()
    /// TRAH/GVB-DIIS: rms == ||g_orb||_F / nmo; on a GVB-DIIS landing at MAXITER, of the landed frame.
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Release the microstate XC scratch
    void print_orbitals() override;   ///< 3-section print: Core / Active (with FON) / Virtual

    /// Const snapshot of the SCF state for the libreks report/property functions.
    [[nodiscard]] reks::report::ReportFrame report_frame() const;

    /// (ij|kl) MO ERI tiles for the canonical pairs (k<=l) in rank1_pairs.
    /// Precondition: rank1_pairs canonical and strictly sorted.
    [[nodiscard]] reks::ActiveEriTiles compute_active_mo_eri(
        const std::vector<int>& active_mo_indices,
        const std::vector<std::pair<int,int>>& rank1_pairs);

    /// Asymmetric generalized Fock for orbital gradient G[i,a] = 2*(F_gen[i,a]-F_gen[a,i]):
    ///   F_gen[p,q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p,q] + n_beta_L[p] * Fb_L[p,q]).
    /// Asymmetric because row occupation weights differ across core/active/virt.
    SharedMatrix build_generalized_fock() const;

    /// Build reel_.F_acc_MO = transform of Sum_L C_L (Fa_AO_L + Fb_AO_L), the
    /// C_L-weighted accumulated MO Fock.
    void build_F_acc_MO();

   public:
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional);
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional,
         Options& options, std::shared_ptr<PSIO> psio);
    ~REKS() override;

    /// Create C1 symmetry deep copy
    std::shared_ptr<REKS> c1_deep_copy(std::shared_ptr<BasisSet> basis);

    std::shared_ptr<VBase> V_potential() const override { return rv_potential_; }

    /// Seed the generation-0 (n) active-space FON from a saved wavefunction
    /// (READ-guess path). Matrix must have sa_cassette_.geminals_active_gen(0).size()
    /// entries; values within 1e-8 of {0,2} are clamped inside to avoid boundary
    /// traps. When unset (e.g. RHF->REKS cross-read or pre-FON .npy), form_C iter=0
    /// diagonalizes without an active-active freeze.
    void guess_fon(SharedMatrix fon, int s = 0) {
        if (s >= static_cast<int>(guess_fon_.size())) guess_fon_.resize(s + 1);
        guess_fon_[s] = fon;
    }

    /// Seed a higher-generation (gen >= 1: m, u, ...) active FON of run sector s from
    /// a saved wavefunction. Size must equal sa_cassette_.geminals_active_gen(gen).size().
    void guess_fon_upper(int gen, SharedMatrix fon, int s = 0) {
        if (s >= static_cast<int>(guess_fon_upper_.size())) guess_fon_upper_.resize(s + 1);
        guess_fon_upper_[s][gen] = fon;
    }

    /// Total microstate count (Catalog basis).
    [[nodiscard]] int n_microstates() const {
        return sa_cassette_.n_catalog_microstates();
    }

    /// SA microstate count = cardinality of sa_cassette_'s F_MO build set.
    [[nodiscard]] int n_sa_microstates() const {
        return static_cast<int>(sa_cassette_.microstates().size());
    }

    [[nodiscard]] double get_microstate_energy(int L) const {
        return reel_.E_L[L];
    }

    /// Occupation label of microstate L, e.g. "|a,b,c,a_,b_,d_|" (active MOs a.., beta barred).
    [[nodiscard]] std::string get_microstate_label(int L) const;

    /// Get f_interp value for n-geminal g of run sector s.
    [[nodiscard]] double get_f_value(int g = 0, int s = 0) const;

    /// Get SI Hamiltonian matrix (pre-diagonalization)
    [[nodiscard]] SharedMatrix SI_hamiltonian() const;
    /// Get SI eigenvalues (adiabatic state energies)
    [[nodiscard]] SharedVector SI_energies() const;
    /// Get SI eigenvectors (rows = states)
    [[nodiscard]] SharedMatrix SI_coefficients() const;
    [[nodiscard]] SharedMatrix SI_overlap() const;

    /// Bonding-orbital FON of geminal g in generation gen (0=n, 1=m, 2=u, ...) of
    /// run sector s.
    [[nodiscard]] double get_fon_p(int g, int gen = 0, int s = 0) const {
        if (gen < 0 || gen >= reks::studio::kMaxGen) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        const auto& layer = reel_.fon_state[s].layers[gen];
        return (g >= 0 && g < static_cast<int>(layer.size())) ? layer[g].p : 0.0;
    }

    /// Antibonding-orbital FON of geminal g in generation gen (0=n, 1=m, 2=u, ...) of
    /// run sector s.
    [[nodiscard]] double get_fon_q(int g, int gen = 0, int s = 0) const {
        if (gen < 0 || gen >= reks::studio::kMaxGen) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        const auto& layer = reel_.fon_state[s].layers[gen];
        return (g >= 0 && g < static_cast<int>(layer.size())) ? layer[g].q : 0.0;
    }

    /// Per-spin MO occupations with sector 0's n-FON written onto its active n-geminal orbitals.
    [[nodiscard]] SharedVector occupation_a() const override;
    [[nodiscard]] SharedVector occupation_b() const override { return occupation_a(); }

    [[nodiscard]] double get_lagrangian(int idx) const {
        const auto& l = reel_.lagrangians;
        return (idx >= 0 && idx < static_cast<int>(l.size())) ? l[idx] : 0.0;
    }

    /// Configuration energy E_K = sum_L C_L(K, fons) * E_L[L], evaluated against run
    /// sector s's FON snapshot; C_L, config_microstate_writes and the microstate
    /// count are catalog-global.
    [[nodiscard]] double get_config_energy(int K, int s = 0) const {
        if (K < 0 || K >= sa_cassette_.n_configs()) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        std::vector<double> C_K(sa_cassette_.n_catalog_microstates(), 0.0);
        sa_cassette_.compute_C_L(K, reel_.fon_state[s], C_K);
        double E = 0.0;
        for (int L : sa_cassette_.config_microstate_writes(K))
            E += C_K[L] * reel_.E_L[L];
        return E;
    }

    /// Public per-sector FON vector accessors (active bonding p values of run sector s,
    /// generation gen). set mutates the live snapshot without re-running SCF.
    [[nodiscard]] std::vector<double> get_fon_vector(int s, int gen) const {
        return reks::studio::fon_vector(reel_, sa_cassette_, s, gen);
    }
    void put_fon_vector(int s, int gen, const std::vector<double>& fons) {
        reks::studio::set_fon_vector(reel_, sa_cassette_, s, gen, fons);
    }

    /// Total geminal slots in the catalog (generation-independent).
    [[nodiscard]] int n_pairs() const { return sa_cassette_.n_geminals(); }

    /// Scheme tag of geminal slot g (0 = SCF-optimized, >0 = post-SCF).
    [[nodiscard]] int get_n_scheme(int g) const {
        return (g >= 0 && g < sa_cassette_.n_geminals())
            ? sa_cassette_.geminal_templates()[g].scheme : -1;
    }

    /// Total configuration count (variant-global codegen constant).
    [[nodiscard]] int n_configs() const { return sa_cassette_.n_configs(); }

    /// Number of Lagrangian elements (variant-global).
    [[nodiscard]] int n_lagrangians() const {
        return sa_cassette_.n_lagrangian_pairs();
    }

    /// Dimension of the SI Hamiltonian (variant config count, HS excluded).
    [[nodiscard]] int n_si_states() const { return sa_cassette_.n_configs(); }

    /// Number of doubly-occupied core orbitals (MOs below the active space).
    [[nodiscard]] int get_Ncore() const { return Ncore_; }

    [[nodiscard]] int n_active_orbitals() const {
        return sa_cassette_.n_active_orbitals();
    }

    /// MO indices of active orbitals (length n_active_orbitals).
    [[nodiscard]] std::vector<int> get_active_mo_indices() const {
        return active_mo_indices_;
    }

    /// Active accelerators of this SCF iteration, in {"CFM-GVB-DIIS","ORB-GVB-DIIS","TRAH","PLAIN","kDIIS"};
    /// empty at iter<=0.
    [[nodiscard]] std::vector<std::string> iteration_labels() const override;

    /// True while the GVB-DIIS joint (dE, rms) gate still needs further consecutive iterations
    /// to reach REKS_GVB_GATE_STREAK, and on an iteration that executed a GVB-DIIS landing;
    /// false otherwise, and whenever the controller is inactive.
    [[nodiscard]] bool convergence_held() const override;

};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
