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

#ifndef REKS_ORBITAL_DIIS_H
#define REKS_ORBITAL_DIIS_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>

// Forward-declare LAPACK wrapper (defined in libqt/lapack_intfc.h, cannot include
// because it contains non-inline function definitions that cause ODR violations).
namespace psi {
int C_DGESV(int n, int nrhs, double* a, int lda, int* ipiv, double* b, int ldb);
}

namespace psi {
namespace reks {

/**
 * @class OrbitalDIISEngine
 * @brief Orbital-rotation DIIS for REKS SCF (Sano 1995 / Brorsen 2024).
 *
 * Extrapolates non-redundant skew-symmetric rotation generators kappa instead
 * of CFM-style F^g matrices. Eliminates virt-virt and core-core gauge noise
 * from DIIS error space; works regardless of guess proximity to the solution
 * (Sano 1995 headline: converges where CFM-DIIS cannot be applied at all).
 *
 * Conventions (matched to REKSGradientEngine and TRAH in this codebase):
 *   - C_new = C_old * exp(K), K antisym, K[i][j] = +kappa for i<j
 *   - g_pq  = -2 * (F_gen[p][q] - F_gen[q][p])           for p < q
 *   - H_diag_pq is the diagonal one-electron orbital Hessian element
 *     (same formulas as build_multishell_fock in reks_gvb_diis.h).
 *
 * Index layout of kappa vector (Plan §3.3, FROZEN):
 *   block 0: core-active        size Ncore * n_act
 *            idx = c*n_act + k                       c<Ncore, k<n_act
 *   block 1: core-virt          size Ncore * n_virt
 *            idx = off1 + c*n_virt + (v - first_virt)
 *   block 2: active-virt        size n_act * n_virt
 *            idx = off2 + k*n_virt + (v - first_virt)
 *   block 3: active-active      size n_act*(n_act-1)/2 (i<j only)
 *            idx = off3 + canonical_pair_index(i, j)
 *
 *   first_virt = active_mo_indices.back() + 1
 *
 * Newton step (Plan §3.4):
 *   A_pq   = F_gen[q][p] - F_gen[p][q]          // matches Muller's A
 *   B_pq   = -H_diag_pq/2 + gamma_pq            // active-active and core-active
 *   B_pq   = -H_diag_pq/2                       // core-virt and active-virt
 *   denom  = -max(|B_pq|, B_floor)
 *   e_pq   = A_pq / denom                       // Newton step in kappa
 */
class OrbitalDIISEngine {
   public:
    struct Config {
        int max_vectors = 10;             ///< Ring buffer capacity
        double e_max = 1e10;              ///< Skip DIIS if max|error| > e_max
        double B_floor = 0.1;             ///< Newton-step denominator floor
        double c_norm_sq_reject = 100.0;  ///< Hu-Yang 2010 rejection threshold
        double max_step_kappa = 0.5;      ///< Cap on |kappa^opt[i]| (Pade-4 expm safety)
        // Per-pair 2-level saturation. CFM-DIIS rotates each (p,q) pair via
        // Fock-diag of a 2-level subblock with diagonal F^D = (p,q)*level_shift
        // and off-diagonal F^g_off = (A/denom)*gap*level_shift. The eigenvector
        // angle is theta = 0.5*arctan(2*F^g_off/((q-p)*level_shift))
        //               = 0.5*arctan(2*A/denom)
        // (gap and level_shift cancel; matches Helgaker QC ch. 10 / Roothaan-Hall
        // 2-level rotation). For small raw steps theta ~ raw (Newton). For
        // large raw, theta saturates at +/- pi/4 (45 deg).
        //
        // Without this, ORBITAL DIIS uses bare A/denom which is unbounded
        // when H_diag is small (e.g. active-virt block at FON near boundary,
        // observed: kappa = 1.67 rad at iter 5 SAD c2h4_dimer Rx=1.40).
        // CFM is bounded implicitly by Fock-diag; ORBITAL must do it
        // analytically. This is NOT a heuristic -- it is the closed-form
        // 2-level eigenvector formula that CFM uses pair-by-pair.
        bool two_level_saturation = true;
    };

    OrbitalDIISEngine() = default;
    explicit OrbitalDIISEngine(Config cfg) : config_(cfg) {}

    // ====================================================================
    // Layout helpers (FROZEN -- store/apply MUST agree)
    // ====================================================================

    static int n_nonred(int Ncore, int n_act, int n_virt) {
        return Ncore * n_act + Ncore * n_virt + n_act * n_virt + n_act * (n_act - 1) / 2;
    }

    /// Block 0 offset = 0
    /// Block 1 offset = Ncore * n_act
    /// Block 2 offset = Ncore * n_act + Ncore * n_virt
    /// Block 3 offset = Ncore * n_act + Ncore * n_virt + n_act * n_virt
    static int offset_block(int b, int Ncore, int n_act, int n_virt) {
        int o0 = 0;
        int o1 = o0 + Ncore * n_act;
        int o2 = o1 + Ncore * n_virt;
        int o3 = o2 + n_act * n_virt;
        switch (b) {
            case 0: return o0;
            case 1: return o1;
            case 2: return o2;
            case 3: return o3;
            default: return -1;
        }
    }

    /// Build skew-symmetric K (nmo x nmo) from packed kappa vector.
    /// Inverse of the packing produced by compute_newton_rotation().
    static void unpack_kappa_to_K(const std::vector<double>& kappa,
                                  SharedMatrix K_out,
                                  const std::vector<int>& active_mo_indices,
                                  int Ncore, int nmo) {
        K_out->zero();
        double** K = K_out->pointer(0);
        const int n_act = static_cast<int>(active_mo_indices.size());
        const int first_virt = (n_act > 0) ? active_mo_indices.back() + 1 : Ncore;
        const int n_virt = nmo - first_virt;

        const int o0 = offset_block(0, Ncore, n_act, n_virt);
        const int o1 = offset_block(1, Ncore, n_act, n_virt);
        const int o2 = offset_block(2, Ncore, n_act, n_virt);
        const int o3 = offset_block(3, Ncore, n_act, n_virt);

        // block 0: core-active. Pair (c, ai) with c<ai by construction.
        for (int c = 0; c < Ncore; ++c) {
            for (int k = 0; k < n_act; ++k) {
                int ai = active_mo_indices[k];
                double v = kappa[o0 + c * n_act + k];
                K[c][ai] = +v;
                K[ai][c] = -v;
            }
        }

        // block 1: core-virt
        for (int c = 0; c < Ncore; ++c) {
            for (int v = first_virt; v < nmo; ++v) {
                double val = kappa[o1 + c * n_virt + (v - first_virt)];
                K[c][v] = +val;
                K[v][c] = -val;
            }
        }

        // block 2: active-virt
        for (int k = 0; k < n_act; ++k) {
            int ai = active_mo_indices[k];
            for (int v = first_virt; v < nmo; ++v) {
                double val = kappa[o2 + k * n_virt + (v - first_virt)];
                K[ai][v] = +val;
                K[v][ai] = -val;
            }
        }

        // block 3: active-active i<j pairs
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            int ai = active_mo_indices[i];
            for (int j = i + 1; j < n_act; ++j) {
                int aj = active_mo_indices[j];
                double val = kappa[o3 + idx];
                K[ai][aj] = +val;
                K[aj][ai] = -val;
                ++idx;
            }
        }
    }

    // ====================================================================
    // Newton-step error vector (per-iter)
    // ====================================================================

    /// Compute Newton-step rotation in kappa basis (size = n_nonred).
    /// Layout matches unpack_kappa_to_K().
    ///
    /// @param F_gen           Asymmetric generalized Fock (nmo x nmo, MO basis)
    /// @param F_MO_alpha_sa   Per-microstate alpha Fock in MO basis
    /// @param F_MO_beta_sa    Per-microstate beta Fock in MO basis
    /// @param C_micro         SA microstate weights
    /// @param studio/program  Catalog + active pool (microstate occupations)
    /// @param active_mo_indices  Active orbital MO indices
    /// @param Ncore           Number of core orbitals
    /// @param nmo             Total MO count
    /// @param gamma_aa        Two-electron Hessian correction, active-active pairs
    /// @param gamma_ca        Two-electron Hessian correction, core-active pairs
    /// @param debug_level     0=none, 1=block norms, 2=per-pair detail
    /// @param iteration       Iter number for tagging output
    std::vector<double> compute_newton_rotation(
        SharedMatrix F_gen,
        const std::vector<SharedMatrix>& F_MO_alpha_sa,
        const std::vector<SharedMatrix>& F_MO_beta_sa,
        const std::vector<double>& C_micro,
        const arch::StudioRef& studio,
        const arch::Cassette& program,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int debug_level = 0,
        int iteration = -1) const {

        const int n_act = static_cast<int>(active_mo_indices.size());
        const int first_virt = (n_act > 0) ? active_mo_indices.back() + 1 : Ncore;
        const int n_virt = nmo - first_virt;
        const int n_sa_micro = static_cast<int>(program.microstates_to_build_F_MO.size());

        const int n_total = n_nonred(Ncore, n_act, n_virt);
        std::vector<double> kappa(n_total, 0.0);

        double** Fgen = F_gen->pointer(0);

        const double B_floor = config_.B_floor;
        const bool sat = config_.two_level_saturation;
        auto step_value = [&](double A, double B_total) -> double {
            double denom = -std::max(std::abs(B_total), B_floor);
            double raw = A / denom;
            // 2-level eigenvector angle (CFM analog, see Config doc).
            //   small raw:    0.5*atan(2x) ~= x - 4x^3/3 + ...   (Newton recovers)
            //   large raw:    0.5*atan(2x) -> sign(x) * pi/4    (saturates)
            return sat ? 0.5 * std::atan(2.0 * raw) : raw;
        };

        // ---- Block 0: core-active ----
        // H_diag_ca = 2*sum_L C_L*[(1-na_L[k])*(Fa_L[c][c]-Fa_L[a][a])
        //                         +(1-nb_L[k])*(Fb_L[c][c]-Fb_L[a][a])]
        // B_1e = -H_diag/2; B_total = B_1e + gamma_ca
        const int o0 = offset_block(0, Ncore, n_act, n_virt);
        for (int c = 0; c < Ncore; ++c) {
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                double H_ca = 0.0;
                for (int L = 0; L < n_sa_micro; ++L) {
                    if (std::abs(C_micro[L]) < 1e-14) continue;
                    double** Fa = F_MO_alpha_sa[L]->pointer(0);
                    double** Fb = F_MO_beta_sa[L]->pointer(0);
                    int na_k = studio.data->microstates[L].alpha[k];
                    int nb_k = studio.data->microstates[L].beta[k];
                    double d_na = 1 - na_k;
                    double d_nb = 1 - nb_k;
                    double d_ea = Fa[c][c] - Fa[a][a];
                    double d_eb = Fb[c][c] - Fb[a][a];
                    H_ca += 2.0 * C_micro[L] * (d_na * d_ea + d_nb * d_eb);
                }
                double B_1e = -H_ca / 2.0;
                double gamma = (!gamma_ca.empty()) ? gamma_ca[c * n_act + k] : 0.0;
                double B_total = B_1e + gamma;
                double A = Fgen[a][c] - Fgen[c][a];
                kappa[o0 + c * n_act + k] = step_value(A, B_total);
            }
        }

        // ---- Blocks 1 and 2: core-virt and active-virt ----
        // H_diag_cv = 2*sum_L C_L*[(Fa_L[c][c]-Fa_L[v][v]) + (Fb_L[c][c]-Fb_L[v][v])]
        // H_diag_av = 2*sum_L C_L*[na_L[k]*(Fa_L[a][a]-Fa_L[v][v]) + nb_L[k]*...]
        const int o1 = offset_block(1, Ncore, n_act, n_virt);
        const int o2 = offset_block(2, Ncore, n_act, n_virt);

        std::vector<double> H_diag_cv(Ncore * n_virt, 0.0);
        std::vector<double> H_diag_av(n_act * n_virt, 0.0);

        for (int L = 0; L < n_sa_micro; ++L) {
            if (std::abs(C_micro[L]) < 1e-14) continue;
            double** Fa = F_MO_alpha_sa[L]->pointer(0);
            double** Fb = F_MO_beta_sa[L]->pointer(0);
            int idx_cv = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fa[c][c] - Fa[v][v];
                    double d_eb = Fb[c][c] - Fb[v][v];
                    H_diag_cv[idx_cv] += 2.0 * C_micro[L] * (d_ea + d_eb);
                    ++idx_cv;
                }
            }
            int idx_av = 0;
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                int na_k = studio.data->microstates[L].alpha[k];
                int nb_k = studio.data->microstates[L].beta[k];
                for (int v = first_virt; v < nmo; ++v) {
                    double d_ea = Fa[a][a] - Fa[v][v];
                    double d_eb = Fb[a][a] - Fb[v][v];
                    H_diag_av[idx_av] += 2.0 * C_micro[L] * (na_k * d_ea + nb_k * d_eb);
                    ++idx_av;
                }
            }
        }

        // Block 1: core-virt
        {
            int idx = 0;
            for (int c = 0; c < Ncore; ++c) {
                for (int v = first_virt; v < nmo; ++v) {
                    // F_gen[v][c] = 0 (virtual rows zero) -> A = -F_gen[c][v]
                    double A = -Fgen[c][v];
                    double B_1e = -H_diag_cv[idx] / 2.0;
                    kappa[o1 + idx] = step_value(A, B_1e);
                    ++idx;
                }
            }
        }

        // Block 2: active-virt
        {
            int idx = 0;
            for (int k = 0; k < n_act; ++k) {
                int a = active_mo_indices[k];
                for (int v = first_virt; v < nmo; ++v) {
                    double A = -Fgen[a][v];
                    double B_1e = -H_diag_av[idx] / 2.0;
                    kappa[o2 + idx] = step_value(A, B_1e);
                    ++idx;
                }
            }
        }

        // ---- Block 3: active-active i<j ----
        // H_diag_aa = 2*sum_L C_L*[(na_i-na_j)*(Fa[ai,ai]-Fa[aj,aj])
        //                         +(nb_i-nb_j)*(Fb[ai,ai]-Fb[aj,aj])]
        // B_1e = -H_diag/2; B_total = B_1e + gamma_aa[idx]
        const int o3 = offset_block(3, Ncore, n_act, n_virt);
        const int n_rot_aa = n_act * (n_act - 1) / 2;
        std::vector<double> H_diag_aa(n_rot_aa, 0.0);

        for (int L = 0; L < n_sa_micro; ++L) {
            if (std::abs(C_micro[L]) < 1e-14) continue;
            double** Fa = F_MO_alpha_sa[L]->pointer(0);
            double** Fb = F_MO_beta_sa[L]->pointer(0);
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];
                    int na_i = studio.data->microstates[L].alpha[i];
                    int nb_i = studio.data->microstates[L].beta[i];
                    int na_j = studio.data->microstates[L].alpha[j];
                    int nb_j = studio.data->microstates[L].beta[j];
                    double d_na = na_i - na_j;
                    double d_nb = nb_i - nb_j;
                    double d_ea = Fa[ai][ai] - Fa[aj][aj];
                    double d_eb = Fb[ai][ai] - Fb[aj][aj];
                    H_diag_aa[idx] += 2.0 * C_micro[L] * (d_na * d_ea + d_nb * d_eb);
                    ++idx;
                }
            }
        }

        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    int ai = active_mo_indices[i];
                    int aj = active_mo_indices[j];
                    double A = Fgen[aj][ai] - Fgen[ai][aj];
                    double B_1e = -H_diag_aa[idx] / 2.0;
                    double gamma = (!gamma_aa.empty() && idx < static_cast<int>(gamma_aa.size()))
                                       ? gamma_aa[idx] : 0.0;
                    double B_total = B_1e + gamma;
                    kappa[o3 + idx] = step_value(A, B_total);
                    ++idx;
                }
            }
        }

        if (debug_level >= 1) {
            auto block_norm = [&](int off, int len) {
                double s = 0.0;
                for (int i = 0; i < len; ++i) s += kappa[off + i] * kappa[off + i];
                return std::sqrt(s);
            };
            outfile->Printf(
                "  [ORB-DIIS] iter=%d kappa-newton block norms: ca=%.3e cv=%.3e av=%.3e aa=%.3e\n",
                iteration,
                block_norm(o0, Ncore * n_act),
                block_norm(o1, Ncore * n_virt),
                block_norm(o2, n_act * n_virt),
                block_norm(o3, n_rot_aa));
        }

        return kappa;
    }

    // ====================================================================
    // History storage and Pulay extrapolation
    // ====================================================================

    /// Store one (cumulative_kappa, error) pair. Updates last_max_error_.
    /// cumulative_kappa = total rotation accumulated since DIIS activation
    /// error            = per-iter Newton step at this iterate
    void store(const std::vector<double>& cum_kappa,
               const std::vector<double>& error) {
        last_max_error_ = 0.0;
        for (double e : error) {
            double ae = std::abs(e);
            if (ae > last_max_error_) last_max_error_ = ae;
        }

        Entry entry;
        entry.cum_kappa = cum_kappa;
        entry.error = error;
        entry.q = 0.0;

        if (static_cast<int>(history_.size()) < config_.max_vectors) {
            history_.push_back(std::move(entry));
        } else {
            // Overwrite entry with smallest |q| from previous solve
            int min_idx = 0;
            double min_q = std::abs(history_[0].q);
            for (int i = 1; i < static_cast<int>(history_.size()); ++i) {
                double qi = std::abs(history_[i].q);
                if (qi < min_q) {
                    min_q = qi;
                    min_idx = i;
                }
            }
            history_[min_idx] = std::move(entry);
        }
    }

    /// Pulay DIIS extrapolation -> kappa^opt.
    /// Returns empty vector on failure (singular B, |c|^2 > threshold,
    /// < 2 vectors, or |error| > e_max).
    std::vector<double> extrapolate() {
        const int n = static_cast<int>(history_.size());
        if (n < 2) return {};
        if (last_max_error_ > config_.e_max) return {};

        const int dim = n + 1;
        std::vector<double> B(dim * dim, 0.0);
        std::vector<double> rhs(dim, 0.0);
        std::vector<int> ipiv(dim);

        for (int i = 1; i <= n; ++i) {
            B[0 * dim + i] = -1.0;
            B[i * dim + 0] = -1.0;
        }
        rhs[0] = -1.0;

        const int err_size = static_cast<int>(history_[0].error.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                double dot = 0.0;
                for (int k = 0; k < err_size; ++k) {
                    dot += history_[i].error[k] * history_[j].error[k];
                }
                B[(i + 1) * dim + (j + 1)] = dot;
                B[(j + 1) * dim + (i + 1)] = dot;
            }
        }

        int info = C_DGESV(dim, 1, B.data(), dim, ipiv.data(), rhs.data(), dim);
        if (info != 0) return {};

        double c_norm_sq = 0.0;
        for (int i = 0; i < n; ++i) c_norm_sq += rhs[i + 1] * rhs[i + 1];
        last_c_norm_sq_ = c_norm_sq;
        if (c_norm_sq > config_.c_norm_sq_reject) return {};

        for (int i = 0; i < n; ++i) history_[i].q = rhs[i + 1];

        const int kappa_size = static_cast<int>(history_[0].cum_kappa.size());
        std::vector<double> kappa_opt(kappa_size, 0.0);
        for (int i = 0; i < n; ++i) {
            double c = rhs[i + 1];
            const auto& kk = history_[i].cum_kappa;
            for (int k = 0; k < kappa_size; ++k) kappa_opt[k] += c * kk[k];
        }
        return kappa_opt;
    }

    /// Apply step cap (Plan §8.3) to extrapolated kappa.
    /// Returns true if cap fired (vector was scaled down).
    bool apply_step_cap(std::vector<double>& kappa_opt) const {
        double max_abs = 0.0;
        for (double v : kappa_opt) max_abs = std::max(max_abs, std::abs(v));
        if (max_abs > config_.max_step_kappa) {
            double scale = config_.max_step_kappa / max_abs;
            for (double& v : kappa_opt) v *= scale;
            return true;
        }
        return false;
    }

    // ====================================================================
    // Apply: rotate Ca via Pade exp(-K) of cumulative kappa
    // ====================================================================

    /// Build Ca_new = Ca_ref * exp(K_cum) using Pade-4 with scaling/squaring.
    /// (TRAH uses the same primitive at reks.cc:2021.)
    SharedMatrix apply_rotation(SharedMatrix Ca_ref,
                                const std::vector<double>& kappa,
                                const std::vector<int>& active_mo_indices,
                                int Ncore, int nmo) const {
        auto K = std::make_shared<Matrix>("K_cum (orbital DIIS)", nmo, nmo);
        unpack_kappa_to_K(kappa, K, active_mo_indices, Ncore, nmo);
        // K -> exp(K) in place. K_out is the orthogonal rotation U.
        K->expm(4, true);
        auto Ca_new = linalg::doublet(Ca_ref, K, false, false);
        Ca_new->set_name("Ca (orbital DIIS)");
        return Ca_new;
    }

    // ====================================================================
    // Lifecycle / introspection
    // ====================================================================

    void reset() {
        history_.clear();
        last_max_error_ = 0.0;
        last_c_norm_sq_ = 0.0;
    }

    int count() const { return static_cast<int>(history_.size()); }
    double last_max_error() const { return last_max_error_; }
    double last_c_norm_sq() const { return last_c_norm_sq_; }
    const Config& config() const { return config_; }

    std::vector<double> last_coefficients() const {
        std::vector<double> q;
        q.reserve(history_.size());
        for (const auto& e : history_) q.push_back(e.q);
        return q;
    }

   private:
    struct Entry {
        std::vector<double> cum_kappa;
        std::vector<double> error;
        double q = 0.0;
    };

    Config config_;
    std::vector<Entry> history_;
    double last_max_error_ = 0.0;
    double last_c_norm_sq_ = 0.0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_ORBITAL_DIIS_H
