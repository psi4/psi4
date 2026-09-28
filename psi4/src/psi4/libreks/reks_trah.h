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

#ifndef REKS_TRAH_H
#define REKS_TRAH_H

/// @file reks_trah.h
/// @brief TRAH joint orbital+FON step driver and its cross-iteration state.

#include <array>
#include <vector>

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "reks_trah_solver.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"

namespace psi {
namespace reks {

class ActiveEriTiles;

/// Inputs of one TrahDriver::step call; the references are valid for that call only.
struct TrahStepContext {
    int iteration;
    const std::vector<int>& active;                          ///< active MO indices (absolute, 0-based)
    const studio::Cassette& sa_cassette;
    /// E_L, C_L, F_MO_arows_*_L read; fon_state and TRAH scratch written.
    studio::Reel& reel;
    const std::vector<studio::FonBlock>& fon_blocks;         ///< (s, gen) blocks with offset 0; laid out by the driver
    const std::array<double, studio::kMaxGen>& fon_lower;    ///< REKS_<G>_FON per generation, < 0 = unset
    SharedMatrix F_gen;                                      ///< generalized Fock at the current MOs
    /// Active-MO ERI tiles for the exact H_oo diagnostic; empty skips it.
    const ActiveEriTiles* hess_eri;
    double x_alpha;                                          ///< hybrid exact-exchange coefficient
    SharedMatrix Ca;                                         ///< MO coefficients, rotated in place
    SharedVector epsilon;                                    ///< orbital energies (intra-pair damping)
    bool read_guess;                                         ///< a READ FON guess is restored on entry
    bool has_guess_Ca;                                       ///< READ MO guess present (entry print)
    bool ctrl_active;                                        ///< GVB-DIIS controller active (entry print)
    int n_sa_microstates;                                    ///< entry print
    std::vector<char> aa_frozen;                             ///< determined aa rotations (i<j packing), dropped from the step
    bool clear_read_guess = false;                           ///< OUT: READ FON guess consumed by a boundary-trap escape
};

/// Joint kappa+FON trust-region Newton step on the combined gradient/Hessian:
/// AHC diagonal shift, BFGS H_oo, kDIIS at boundary stagnation, Aitken soft-mode
/// extrapolation, intra-pair damping and the READ boundary-trap escape.
class TrahDriver {
   public:
    /// Fresh trust-region state with the starting radius.
    void configure();

    /// Size the per-block AHC FON smoothing to fon_blocks (gen-0 blocks seed at 0.5).
    void resize_fon_blocks(const std::vector<studio::FonBlock>& fon_blocks);

    /// One step: rotates ctx.Ca in place and writes ctx.reel.fon_state.
    void step(TrahStepContext& ctx);

    /// kDIIS extrapolation engaged at the last step.
    bool kdiis_active() const { return kdiis_active_; }

   private:
    TRAHState state_;                          ///< Trust region persistent state

    /// AHC (Adaptive Hessian Correction): PI-controller from rho feedback adds
    /// a diagonal shift to H_oo and to each active generation's H_ff[gen]; one
    /// EMA fraction per block, kept separate because block scales differ by
    /// ~O(10) at boundary.
    double ahc_rho_smooth_ = 1.0;                 ///< EMA of step quality rho
    double ahc_pred_orb_frac_smooth_ = 0.5;       ///< EMA orbital fraction of pred dE
    /// EMA FON fraction of pred dE, per FON block (parallel to the fon_blocks). gen-0
    /// blocks seed at 0.5, higher generations at 0.0 (inactive until they carry
    /// prediction weight). Sized and seeded in resize_fon_blocks.
    std::vector<double> ahc_pred_fon_frac_smooth_;
    double ahc_integral_ = 0.0;                   ///< Accumulated I-term for AHC
    static constexpr double AHC_BETA_ = 0.3;      ///< EMA smoothing coefficient
    static constexpr double AHC_I_RATE_ = 0.15;   ///< I-term accumulation rate
    static constexpr double AHC_I_MAX_ = 20.0;    ///< I-term anti-windup cap

    double prev_gorb_at_boundary_ = -1.0;      ///< ||g_orb|| at previous boundary iter (-1 = not set)
    std::vector<double> prev_orb_step_;        ///< previous raw TRS orbital step (Aitken soft-mode extrapolation)

    /// READ guess with all FON pinned at boundary -> zero TRAH step (KKT-OK but
    /// wrong basin). On detection, CI-init restarts FON to escape the trap.
    bool read_boundary_trap_ = false;

    /// BFGS H_oo: rank-2 quasi-Newton update with Powell damping (PD-preserving),
    /// initialized from the diagonal H_oo.
    std::vector<double> bfgs_B_;           ///< H_oo Hessian approximation (n_rot*n_rot, row-major)
    std::vector<double> bfgs_prev_g_;      ///< Previous combined gradient (N)
    std::vector<double> bfgs_prev_step_;   ///< Previous applied step (N)
    bool bfgs_initialized_ = false;
    int bfgs_update_count_ = 0;            ///< Number of successful BFGS updates
    int consecutive_bad_rho_ = 0;          ///< Consecutive rho < 0 events (triggers BFGS reset at 2)

    /// kDIIS: orbital-gradient DIIS at boundary stagnation (FON locked, kappa
    /// converging slowly), SO/DIIS kappa-reset variant. Fischer, T. H.; Almlof, J.
    /// J. Phys. Chem. 1992, 96, 9768.
    std::vector<std::vector<double>> kdiis_g_history_;  ///< Ring buffer of orbital gradients (each n_rot)
    int kdiis_count_ = 0;              ///< Stored gradients in ring buffer (up to KDIIS_MAX_VEC)
    int kdiis_oldest_ = 0;             ///< Index of oldest entry in ring buffer
    bool kdiis_active_ = false;
    int kdiis_stag_count_ = 0;         ///< Consecutive boundary stagnation iterations
    int kdiis_energy_fail_ = 0;        ///< Consecutive energy increases while kDIIS active
    bool kdiis_used_prev_ = false;
    static constexpr int KDIIS_MAX_VEC = 6;    ///< Max gradient vectors in ring buffer
    static constexpr int KDIIS_MIN_VEC = 3;    ///< Min vectors before extrapolation
    static constexpr int KDIIS_TRIGGER = 3;    ///< Stagnation iterations before kDIIS activates
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_TRAH_H
