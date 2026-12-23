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

#ifndef REKS_GVB_DIIS_H
#define REKS_GVB_DIIS_H

#include "reks_report_level.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_diis_config.h"
#include "reks_diis_core.h"
#include "reks_diis_step.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <vector>
#include <memory>
#include <cmath>

namespace psi {
namespace reks {

/// GVB-DIIS on the multishell Fock F^g (core, each active orbital, virtual = shells).
/// Muller, R. P. et al. J. Chem. Phys. 1994, 100, 1226.
class GVBDIISEngine : public PayloadDiis<SharedMatrix> {
   public:
    GVBDIISEngine() : GVBDIISEngine(DiisConfig{}) {}
    explicit GVBDIISEngine(DiisConfig cfg) : PayloadDiis(cfg) {}

    /// MO F^g (Eq. 3.15b'): F^g[i][i] = i ls, F^g[i][j] = (F_gen[j][i] - F_gen[i][j]) / denom_ij (j - i) ls between
    /// shells, denom = -max(|-H_diag/2 + gamma|, B_floor) (gamma for aa, ca; empty = off).
    SharedMatrix build_multishell_fock(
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

        auto F_g = std::make_shared<Matrix>("F^g MO", nmo, nmo);
        double** Fg = F_g->pointer(0);
        double** Fgen = F_gen->pointer(0);

        const RotationSpace rs(active_mo_indices, Ncore, nmo);
        const int n_act = rs.n_act;
        const int first_virt = rs.first_virt;

        double ls = config_.level_shift;
        for (int i = 0; i < nmo; ++i) {
            Fg[i][i] = static_cast<double>(i) * ls;
        }

        const RotationNewton newton(rs, Fgen, F_MO_diag_a_L, F_MO_diag_b_L, C_L, sa_cassette, gamma_aa,
                                    gamma_ca, config_);
        // Fg[p][q] = Fg[q][p] = x_pq (q - p) ls.
        auto fill = [&](Block b, int idx, int p, int q) {
            const RotationStep s = newton.step(b, idx, p, q);
            Fg[p][q] = s.x * (static_cast<double>(q - p) * ls);
            Fg[q][p] = Fg[p][q];
            return s;
        };

        // Active-active off-diag (Eq. 3.15b').
        {
            if (report::reports(4)) {
                outfile->Printf("  [Fg-DBG] iter=%d active-active rotations:\n", iteration);
                outfile->Printf("  %4s %4s  %12s  %12s  %12s  %12s  %12s  %12s  %12s  %s\n",
                                "i", "j", "F_gen[j,i]", "F_gen[i,j]", "A_ij",
                                "B_1e", "gamma", "B_total", "denom", "clamped?");
            }
            rs.for_each(Block::AA, [&](int idx, int ai, int aj) {
                const RotationStep s = fill(Block::AA, idx, ai, aj);
                if (report::reports(4)) {
                    double gap = static_cast<double>(aj - ai) * ls;
                    double gamma = (!gamma_aa.empty() && idx < static_cast<int>(gamma_aa.size()))
                                       ? gamma_aa[idx] : 0.0;
                    outfile->Printf("  %4d %4d  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %12.6e  %s\n",
                                    ai, aj, Fgen[aj][ai], Fgen[ai][aj], s.A,
                                    -s.h / 2.0, gamma, s.B, s.denom, s.clamped ? "YES" : "no");
                    outfile->Printf("           gap=%.4f  Fg[%d,%d]=%.6e\n", gap, ai, aj, Fg[ai][aj]);
                }
            });
        }

        if (report::reports(5)) {
            outfile->Printf("  [Fg-DBG] iter=%d core-active rotations:\n", iteration);
        }
        // Core-active off-diag (Eq. 3.15b').
        rs.for_each(Block::CA, [&](int idx, int c, int a) {
            const RotationStep s = fill(Block::CA, idx, c, a);
            if (report::reports(5)) {
                double gamma = (!gamma_ca.empty()) ? gamma_ca[idx] : 0.0;
                outfile->Printf("    c=%d a=%d: A=%.6e B_1e=%.6e gamma=%.6e B=%.6e denom=%.6e Fg=%.6e %s\n",
                                c, a, s.A, -s.h / 2.0, gamma, s.B, s.denom, Fg[c][a], s.clamped ? "CLAMPED" : "");
            }
        });

        // Core-virtual off-diag (Eq. 3.15b').
        {
            if (report::reports(5)) {
                outfile->Printf("  [Fg-DBG] iter=%d core-virtual rotations:\n", iteration);
            }
            rs.for_each(Block::CV, [&](int idx, int c, int v) {
                const RotationStep s = fill(Block::CV, idx, c, v);
                if (report::reports(5)) {
                    outfile->Printf("    c=%d v=%d: A=%.6e B_1e=%.6e denom=%.6e Fg=%.6e %s\n",
                                    c, v, s.A, -s.h / 2.0, s.denom, Fg[c][v], s.clamped ? "CLAMPED" : "");
                }
            });
        }

        // Active-virtual off-diag (Eq. 3.15b').
        {
            if (report::reports(5)) {
                outfile->Printf("  [Fg-DBG] iter=%d active-virtual rotations:\n", iteration);
            }
            rs.for_each(Block::AV, [&](int idx, int a, int v) {
                const RotationStep s = fill(Block::AV, idx, a, v);
                if (report::reports(5)) {
                    outfile->Printf("    a=%d v=%d: A=%.6e B_1e=%.6e denom=%.6e Fg=%.6e %s\n",
                                    a, v, s.A, -s.h / 2.0, s.denom, Fg[a][v], s.clamped ? "CLAMPED" : "");
                }
            });
        }

        if (report::reports(4)) {
            outfile->Printf("  [Fg-DBG] iter=%d F_gen active block (asymmetric):\n", iteration);
            for (int i = 0; i < n_act; ++i) {
                int ai = active_mo_indices[i];
                outfile->Printf("    row %d:", ai);
                for (int j = 0; j < n_act; ++j) {
                    int aj = active_mo_indices[j];
                    outfile->Printf(" %12.6e", Fgen[ai][aj]);
                }
                outfile->Printf("\n");
            }

            outfile->Printf("  [Fg-DBG] iter=%d F^g active block (symmetric):\n", iteration);
            for (int i = 0; i < n_act; ++i) {
                int ai = active_mo_indices[i];
                outfile->Printf("    row %d:", ai);
                for (int j = 0; j < n_act; ++j) {
                    int aj = active_mo_indices[j];
                    outfile->Printf(" %12.6e", Fg[ai][aj]);
                }
                outfile->Printf("\n");
            }

            double fg_core_act = 0, fg_act_virt = 0, fg_core_virt = 0;
            for (int c = 0; c < Ncore; ++c)
                for (int k = 0; k < n_act; ++k) {
                    double v = Fg[c][active_mo_indices[k]];
                    fg_core_act += v * v;
                }
            for (int k = 0; k < n_act; ++k)
                for (int v = first_virt; v < nmo; ++v) {
                    double val = Fg[active_mo_indices[k]][v];
                    fg_act_virt += val * val;
                }
            for (int c = 0; c < Ncore; ++c)
                for (int v = first_virt; v < nmo; ++v) {
                    double val = Fg[c][v];
                    fg_core_virt += val * val;
                }
            outfile->Printf("  [Fg-DBG] iter=%d ||Fg|| by block: core-act=%.3e act-virt=%.3e core-virt=%.3e\n",
                            iteration, std::sqrt(fg_core_act), std::sqrt(fg_act_virt), std::sqrt(fg_core_virt));
        }

        return F_g;
    }

    /// Flatten STRICT upper triangle (i < j, NO diagonal) of symmetric matrix.
    static std::vector<double> flatten_upper_triangle(SharedMatrix M, int nmo) {
        int size = nmo * (nmo - 1) / 2;
        std::vector<double> v(size);
        double** Mp = M->pointer(0);
        int idx = 0;
        for (int i = 0; i < nmo; ++i) {
            for (int j = i + 1; j < nmo; ++j) {
                v[idx++] = Mp[i][j];
            }
        }
        return v;
    }

    /// F^opt = sum_i c_i F^g_AO_i (pruned slots c_i = 0); nullptr when the core does not extrapolate.
    SharedMatrix extrapolate() {
        return extrapolate_payload([](const std::vector<SharedMatrix>& F_AO, const std::vector<double>& c) {
            auto F_opt = std::make_shared<Matrix>("F^opt AO", F_AO[0]->rowspi(), F_AO[0]->colspi());
            for (size_t i = 0; i < c.size(); ++i)
                if (c[i] != 0.0) F_opt->axpy(c[i], F_AO[i]);
            return F_opt;
        });
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GVB_DIIS_H
