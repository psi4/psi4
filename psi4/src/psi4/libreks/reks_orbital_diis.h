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

#ifndef REKS_ORBITAL_DIIS_H
#define REKS_ORBITAL_DIIS_H

#include "reks_report_level.h"
#include "reks_cassette.h"
#include "reks_diis_config.h"
#include "reks_diis_core.h"
#include "reks_diis_step.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <vector>
#include <memory>
#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {

/// DIIS on kappa = [core-act c n_act + k | core-virt c n_virt + v' | act-virt k n_virt + v' | act-act i < j], C exp(K);
/// v' = v - first_virt; e_pq = (F_gen[q][p] - F_gen[p][q]) / -max(|-H_pq/2 + gamma_pq|, B_floor), gamma for aa, ca.
/// Ionova, I. V.; Carter, E. A. J. Chem. Phys. 1995, 102, 1251. Sethio, D. et al. J. Phys. Chem. A 2024, 128, 2472.
class OrbitalDIISEngine : public PayloadDiis<std::vector<double>> {
   public:
    OrbitalDIISEngine() : OrbitalDIISEngine(DiisConfig{}) {}
    explicit OrbitalDIISEngine(DiisConfig cfg) : PayloadDiis(cfg) {}

    static int n_nonred(int Ncore, int n_act, int n_virt) {
        return Ncore * n_act + Ncore * n_virt + n_act * n_virt + n_act * (n_act - 1) / 2;
    }

    /// Block order of the packed kappa vector.
    static constexpr Block kKappaBlocks[4] = {Block::CA, Block::CV, Block::AV, Block::AA};

    /// Start index of block b in the packed kappa vector.
    static int kappa_offset(Block b, const RotationSpace& rs) {
        switch (b) {
            case Block::CA: return 0;
            case Block::CV: return rs.Ncore * rs.n_act;
            case Block::AV: return rs.Ncore * (rs.n_act + rs.n_virt);
            default:        return rs.Ncore * (rs.n_act + rs.n_virt) + rs.n_act * rs.n_virt;
        }
    }

    /// Build rows [0, first_virt) of skew-symmetric K (first_virt x nmo) from packed kappa vector.
    /// Inverse of the packing produced by compute_newton_rotation().
    static void unpack_kappa_to_K(const std::vector<double>& kappa,
                                  SharedMatrix K_out,
                                  const RotationSpace& rs) {
        K_out->zero();
        double** K = K_out->pointer(0);
        for (Block b : kKappaBlocks) {
            const int o = kappa_offset(b, rs);
            rs.for_each(b, [&](int idx, int p, int q) { K[p][q] = kappa[o + idx]; });
        }
        mirror_upper_to_lower(K, rs.first_virt, -1.0);
    }

    /// Newton rotation e_pq in the kappa layout, H_diag from the per-L MO Fock diagonals and SA weights.
    std::vector<double> compute_newton_rotation(
        SharedMatrix F_gen,
        const std::vector<std::vector<double>>& F_MO_diag_a_L,
        const std::vector<std::vector<double>>& F_MO_diag_b_L,
        const std::vector<double>& C_L,
        const studio::Cassette& sa_cassette,
        const std::vector<int>& active_mo_indices,
        int Ncore, int nmo,
        const std::vector<double>& gamma_aa = {},
        const std::vector<double>& gamma_ca = {},
        int iteration = -1) const {

        const RotationSpace rs(active_mo_indices, Ncore, nmo);
        const int n_act = rs.n_act;
        const int n_virt = rs.n_virt;
        std::vector<double> kappa(n_nonred(Ncore, n_act, n_virt), 0.0);

        const RotationNewton newton(rs, F_gen->pointer(0), F_MO_diag_a_L, F_MO_diag_b_L, C_L, sa_cassette,
                                    gamma_aa, gamma_ca, config_);
        const bool sat = config_.two_level_saturation;
        const bool dbg = report::reports(5);

        if (dbg) {
            outfile->Printf("  [Kappa-DBG] iter=%d per-rotation Newton steps:\n", iteration);
            outfile->Printf("  %-4s %5s %5s  %12s  %12s  %12s  %12s  %12s  %12s  %s\n", "blk", "p",
                            "q", "A", "B_1e", "gamma", "B_total", "denom", "kappa", "sat?");
        }
        for (Block b : kKappaBlocks) {
            const int o = kappa_offset(b, rs);
            const char* blk = b == Block::CA ? "ca" : b == Block::CV ? "cv" : b == Block::AV ? "av" : "aa";
            rs.for_each(b, [&](int idx, int p, int q) {
                const RotationStep s = newton.step(b, idx, p, q);
                // x saturated as the 2-level angle 0.5 atan(2x) (= x - 4x^3/3 small, +-pi/4 large).
                const double kap = sat ? 0.5 * std::atan(2.0 * s.x) : s.x;
                kappa[o + idx] = kap;
                if (dbg) {
                    const double B_1e = -s.h / 2.0;
                    outfile->Printf("  %-4s %5d %5d  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %s\n",
                                    blk, p, q, s.A, B_1e, s.B - B_1e, s.B, s.denom, kap,
                                    (sat && std::abs(kap) < std::abs(s.x)) ? "YES" : "no");
                }
            });
        }

        if (report::reports(4)) {
            auto block_norm = [&](Block b, int len) {
                const int off = kappa_offset(b, rs);
                double s = 0.0;
                for (int i = 0; i < len; ++i) s += kappa[off + i] * kappa[off + i];
                return std::sqrt(s);
            };
            outfile->Printf(
                "  [ORB-DIIS] iter=%d kappa-newton block norms: ca=%.3e cv=%.3e av=%.3e aa=%.3e\n",
                iteration,
                block_norm(Block::CA, Ncore * n_act),
                block_norm(Block::CV, Ncore * n_virt),
                block_norm(Block::AV, n_act * n_virt),
                block_norm(Block::AA, n_act * (n_act - 1) / 2));
        }

        return kappa;
    }

    /// Payload: cum_kappa = total rotation from the frame anchor Ca_ref; error = Newton step at this iterate.
    /// kappa^opt = sum_i c_i cum_kappa_i (pruned slots c_i = 0); empty when the core does not extrapolate.
    std::vector<double> extrapolate() {
        return extrapolate_payload(
            [](const std::vector<std::vector<double>>& cum_kappa, const std::vector<double>& c) {
                const int kappa_size = static_cast<int>(cum_kappa[0].size());
                std::vector<double> kappa_opt(kappa_size, 0.0);
                for (size_t i = 0; i < c.size(); ++i) {
                    if (c[i] == 0.0) continue;
                    C_DAXPY(kappa_size, c[i], cum_kappa[i].data(), 1, kappa_opt.data(), 1);
                }
                return kappa_opt;
            });
    }

    /// Rescales kappa_opt uniformly to max_i |kappa_opt[i]| <= max_step_kappa; true if the
    /// cap fired.
    bool apply_step_cap(std::vector<double>& kappa_opt) const {
        if (kappa_opt.empty()) return false;
        // C_IDAMAX (psi4 wrapper) returns a 0-based index, unlike Fortran IDAMAX.
        const double max_abs = std::abs(kappa_opt[C_IDAMAX(kappa_opt.size(), kappa_opt.data(), 1)]);
        if (max_abs > config_.max_step_kappa) {
            C_DSCAL(kappa_opt.size(), config_.max_step_kappa / max_abs, kappa_opt.data(), 1);
            return true;
        }
        return false;
    }

    /// Ca_out = Ca_ref exp(K) (no alias), K = [[A, B], [-B^T, 0]] over O = [0, no): exactly
    /// exp(K) = I + U (exp(T) - I) U^T, T = U^T K U (Pade-4), U = [[I, 0], [0, Qb]], Qb = basis of range(B^T).
    void apply_rotation(const SharedMatrix& Ca_ref, const SharedMatrix& Ca_out,
                        const std::vector<double>& kappa,
                        const std::vector<int>& active_mo_indices,
                        int Ncore, int nmo) const {
        const RotationSpace rs(active_mo_indices, Ncore, nmo);
        const int no = rs.first_virt;
        const int nv = rs.n_virt;

        auto K = std::make_shared<Matrix>("K_cum (orbital DIIS)", no, nmo);
        unpack_kappa_to_K(kappa, K, rs);
        double** Kp = K->pointer(0);

        // Qb = basis of range(B^T), B = K[0:no, no:nmo], by pivoted QR (rank m at relative |R_kk| tolerance);
        // Q column-major nv x no.
        std::vector<double> Q(static_cast<size_t>(nv) * no);
        for (int o = 0; o < no; ++o)
            for (int v = 0; v < nv; ++v) Q[static_cast<size_t>(o) * nv + v] = Kp[o][no + v];

        int m = 0;
        if (nv > 0) {
            std::vector<int> jpvt(no, 0);
            std::vector<double> tau(std::min(nv, no));
            double wkopt = 0.0;
            C_DGEQP3(nv, no, Q.data(), nv, jpvt.data(), tau.data(), &wkopt, -1);
            int lwork = std::max(1, static_cast<int>(wkopt));
            std::vector<double> work(lwork);
            C_DGEQP3(nv, no, Q.data(), nv, jpvt.data(), tau.data(), work.data(), lwork);

            const int kmax = std::min(nv, no);
            const double r00 = (kmax > 0) ? std::abs(Q[0]) : 0.0;
            const double tol = std::max(1e-12, 1e-12 * r00 * std::sqrt(static_cast<double>(nv)));
            while (m < kmax && std::abs(Q[static_cast<size_t>(m) * nv + m]) > tol) ++m;

            if (m > 0) {
                C_DORGQR(nv, m, m, Q.data(), nv, tau.data(), &wkopt, -1);
                lwork = std::max(1, static_cast<int>(wkopt));
                work.resize(lwork);
                C_DORGQR(nv, m, m, Q.data(), nv, tau.data(), work.data(), lwork);
            }
        }

        const int r = no + m;

        // T = U^T K U = [[A, B Qb], [-(B Qb)^T, 0]], with U = [[I_no, 0], [0, Qb]].
        auto T = std::make_shared<Matrix>("T (invariant subspace)", r, r);
        double** Tp = T->pointer(0);
        T->zero();
        for (int i = 0; i < no; ++i)
            for (int j = 0; j < no; ++j) Tp[i][j] = Kp[i][j];
        if (m > 0) {
            C_DGEMM('N', 'T', no, m, nv, 1.0, &Kp[0][no], nmo, Q.data(), nv, 0.0, &Tp[0][no], r);
            for (int i = 0; i < no; ++i)
                for (int j = 0; j < m; ++j) Tp[no + j][i] = -Tp[i][no + j];
        }

        T->expm(4, true);
        for (int i = 0; i < r; ++i) Tp[i][i] -= 1.0;  // exp(T) - I

        // W = Ca_ref U = [Ca_O | Ca_V Qb]   (nso x r, ld r)
        const int nso = Ca_ref->rowspi()[0];
        double** Cr = Ca_ref->pointer(0);
        std::vector<double> W(static_cast<size_t>(nso) * r);
        for (int mu = 0; mu < nso; ++mu)
            for (int o = 0; o < no; ++o) W[(size_t)mu * r + o] = Cr[mu][o];
        if (m > 0)
            C_DGEMM('N', 'T', nso, m, nv, 1.0, &Cr[0][no], nmo, Q.data(), nv, 0.0,
                    W.data() + no, r);

        // M = (exp(T) - I) U^T   (r x nmo, ld nmo): the first no columns land on O, the rest
        // go back through Qb^T.
        std::vector<double> M(static_cast<size_t>(r) * nmo, 0.0);
        for (int i = 0; i < r; ++i)
            for (int o = 0; o < no; ++o) M[(size_t)i * nmo + o] = Tp[i][o];
        if (m > 0)
            C_DGEMM('N', 'N', r, nv, m, 1.0, &Tp[0][no], r, Q.data(), nv, 0.0,
                    M.data() + no, nmo);

        // Ca_out = Ca_ref + W M
        Ca_out->copy(Ca_ref);
        C_DGEMM('N', 'N', nso, nmo, r, 1.0, W.data(), r, M.data(), nmo, 1.0,
                Ca_out->pointer(0)[0], nmo);
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_ORBITAL_DIIS_H
