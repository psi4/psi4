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

#include "reks_objectives.h"

#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace psi {
namespace reks {

double n_geminal_target_energy(const arch::StudioRef& studio,
                               const arch::Cassette& program,
                               const arch::FONSnapshot& fons,
                               const std::vector<double>& E_micro,
                               std::vector<double>& C_K_buf,
                               std::vector<double>& C_L_buf) {
    const int n_micro = static_cast<int>(E_micro.size());
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(C_K_buf.size()) < n_micro) C_K_buf.resize(n_micro);
    C_L_buf.assign(n_micro, 0.0);
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_C_L(K, fons, C_K_buf);
        for (int L : studio.data->diag_deps[K].microstate_writes)
            C_L_buf[L] += w_K * C_K_buf[L];
    }
    double E = 0.0;
    for (int L : program.microstates_to_build_F_MO) E += C_L_buf[L] * E_micro[L];
    return E;
}

std::vector<double>
n_geminal_target_gradient(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          const arch::FONSnapshot& fons,
                          const std::vector<double>& E_micro) {
    return REKSGradientEngine::compute_n_fon_gradient(studio, program, fons, E_micro);
}

std::vector<double>
n_geminal_target_hessian(const arch::StudioRef& studio,
                         const arch::Cassette& program,
                         const arch::FONSnapshot& fons,
                         const std::vector<double>& E_micro) {
    return REKSGradientEngine::compute_n_fon_hessian(studio, program, fons, E_micro);
}

double m_geminal_target_energy(const arch::StudioRef& studio,
                               const arch::Cassette& program,
                               const arch::FONSnapshot& fons,
                               const std::vector<double>& E_micro,
                               std::vector<double>& C_K_buf) {
    const int n_micro = static_cast<int>(E_micro.size());
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(C_K_buf.size()) < n_micro) C_K_buf.resize(n_micro);
    double E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        if (w_K == 0.0) continue;
        studio.fns->compute_C_L(K, fons, C_K_buf);
        double E_K = 0.0;
        for (int L : studio.data->diag_deps[K].microstate_writes)
            E_K += C_K_buf[L] * E_micro[L];
        E += w_K * E_K;
    }
    return E;
}

void m_geminal_target_grad_hess(const arch::StudioRef& studio,
                                const arch::Cassette& program,
                                int g_abs,
                                const arch::FONSnapshot& fons,
                                const std::vector<double>& E_micro,
                                std::vector<double>& dC_K_buf,
                                std::vector<double>& d2C_K_buf,
                                double& dE_out, double& d2E_out) {
    const int n_micro = static_cast<int>(E_micro.size());
    const int n_K     = static_cast<int>(program.K_indices.size());

    if (static_cast<int>(dC_K_buf.size())  < n_micro) dC_K_buf.resize(n_micro);
    if (static_cast<int>(d2C_K_buf.size()) < n_micro) d2C_K_buf.resize(n_micro);
    double dE = 0.0, d2E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_m_weight_derivs(K, g_abs, fons, dC_K_buf, d2C_K_buf);
        for (int L : studio.data->diag_deps[K].microstate_writes) {
            dE  += w_K * dC_K_buf[L]  * E_micro[L];
            d2E += w_K * d2C_K_buf[L] * E_micro[L];
        }
    }
    dE_out  = dE;
    d2E_out = d2E;
}

FONObjective
build_n_geminal_objective(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          std::shared_ptr<arch::FONSnapshot> snap,
                          const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = static_cast<int>(program.n_geminals_active.size());

    // Scratch buffers shared across all callback invocations; energy/gradient/
    // hessian write into these, no per-call alloc. Wrapped in shared_ptr so the
    // three lambdas can copy-capture without losing the storage when this
    // builder returns.
    const int n_micro = studio.data->n_microstates;
    auto C_K_buf = std::make_shared<std::vector<double>>(n_micro);
    auto C_L_buf = std::make_shared<std::vector<double>>(n_micro);

    auto write = [snap, &program](const std::vector<double>& x) {
        const size_t N = program.n_geminals_active.size();
        for (size_t i = 0; i < N; ++i) {
            const int g = program.n_geminals_active[i];
            snap->n_fons[g] = { x[i], 2.0 - x[i] };
        }
    };

    obj.energy = [snap, &studio, &program, &E_micro, write, C_K_buf, C_L_buf]
                 (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_energy(studio, program, *snap, E_micro,
                                       *C_K_buf, *C_L_buf);
    };
    obj.gradient = [snap, &studio, &program, &E_micro, write]
                   (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_gradient(studio, program, *snap, E_micro);
    };
    obj.hessian = [snap, &studio, &program, &E_micro, write]
                  (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_hessian(studio, program, *snap, E_micro);
    };
    return obj;
}

FONObjective
build_m_geminal_objective(const arch::StudioRef& studio,
                          const arch::Cassette& program,
                          int g_abs,
                          std::shared_ptr<arch::FONSnapshot> snap,
                          const std::vector<double>& E_micro) {
    FONObjective obj;
    obj.ndim = 1;

    const int n_micro = studio.data->n_microstates;
    auto C_K_buf   = std::make_shared<std::vector<double>>(n_micro);
    auto dC_K_buf  = std::make_shared<std::vector<double>>(n_micro);
    auto d2C_K_buf = std::make_shared<std::vector<double>>(n_micro);

    auto write = [snap, g_abs](const std::vector<double>& x) {
        snap->m_fons[g_abs] = { x[0], 2.0 - x[0] };
    };

    obj.energy = [snap, &studio, &program, &E_micro, write, C_K_buf]
                 (const std::vector<double>& x) {
        write(x);
        return m_geminal_target_energy(studio, program, *snap, E_micro, *C_K_buf);
    };
    obj.gradient = [snap, &studio, &program, g_abs, &E_micro, write,
                    dC_K_buf, d2C_K_buf]
                   (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro,
                                   *dC_K_buf, *d2C_K_buf, dE, d2E);
        return std::vector<double>{ dE };
    };
    obj.hessian = [snap, &studio, &program, g_abs, &E_micro, write,
                   dC_K_buf, d2C_K_buf]
                  (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro,
                                   *dC_K_buf, *d2C_K_buf, dE, d2E);
        return std::vector<double>{ d2E };
    };
    return obj;
}

std::vector<double> fon_init_from_ci(const arch::StudioRef&     studio,
                                     const arch::Cassette&      program,
                                     const std::vector<double>& E_micro,
                                     int debug_level, int iteration) {
    // GVB-PP CI Hamiltonian: CS microstates on the diagonal, OS energy diffs as
    // off-diagonal couplings. FON is read from the ground-state eigenvector.
    // Units-free: every active n-geminal is a 2-electron, 2-orbital GVB pair
    // (no SOMO), so U = |n_geminals_active| FON degrees of freedom, N = 2^U
    // closed-shell configurations.
    const int U = static_cast<int>(program.n_geminals_active.size());
    const int M = studio.data->n_active_orbitals;

    if (U == 0) return std::vector<double>(0, 1.0);

    // POD-microstate helpers over active orbitals [0, M).
    auto occ = [&](int L, int o) {
        const auto& ms = studio.data->microstates[L];
        return static_cast<int>(ms.alpha[o]) + static_cast<int>(ms.beta[o]);
    };
    auto is_cs = [&](int L) {
        const auto& ms = studio.data->microstates[L];
        for (int i = 0; i < M; ++i)
            if (ms.alpha[i] != ms.beta[i]) return false;
        return true;
    };
    auto sz = [&](int L) {
        const auto& ms = studio.data->microstates[L];
        int na = 0, nb = 0;
        for (int i = 0; i < M; ++i) { na += ms.alpha[i]; nb += ms.beta[i]; }
        return 0.5 * (na - nb);
    };
    // Absolute orbital index j (0 or 1) of active n-geminal g (pool position).
    auto gem_orb = [&](int g, int j) {
        return studio.data->n_geminal_templates[program.n_geminals_active[g]].orbitals[j];
    };

    const int N = 1 << U;

    // GVB-CS microstates: each geminal has exactly one orbital doubly occupied.
    // cs_bits[i][g] = which orbital (0/1) of geminal g is doubly occupied in CS i.
    std::vector<int> cs_indices;
    std::vector<std::vector<int>> cs_bits;
    cs_indices.reserve(N);
    cs_bits.reserve(N);
    for (int L : program.microstates_to_build_F_MO) {
        bool gvb_cs = true;
        std::vector<int> bits(U);
        for (int g = 0; g < U; ++g) {
            int n_doubly = 0;
            bits[g] = 0;
            for (int j = 0; j < 2; ++j) {
                int o = gem_orb(g, j);
                if (occ(L, o) == 2) { bits[g] = j; n_doubly++; }
                else if (occ(L, o) != 0) { gvb_cs = false; break; }
            }
            if (!gvb_cs || n_doubly != 1) { gvb_cs = false; break; }
        }
        if (!gvb_cs) continue;
        cs_indices.push_back(L);
        cs_bits.push_back(std::move(bits));
    }

    if (static_cast<int>(cs_indices.size()) != N) {
        if (debug_level >= 1)
            outfile->Printf("  [CI-INIT] iter=%d Expected %d CS microstates (U=%d), found %zu; returning FON=1.0\n",
                            iteration, N, U, cs_indices.size());
        return std::vector<double>(U, 1.0);
    }

    // Per-pair coupling = E[Sz=0] - E[Sz=1] over OS microstates that single-occupy
    // orbitals (j1, j2) of geminal g while spectator geminals stay bonding
    // (orbital 0 doubly occupied).
    auto matches_coupling_pattern = [&](int L, int g, int j1, int j2) -> bool {
        const auto& ms = studio.data->microstates[L];
        int o_j1 = gem_orb(g, j1), o_j2 = gem_orb(g, j2);
        if (ms.alpha[o_j1] != 1) return false;
        if (ms.alpha[o_j2] + ms.beta[o_j2] != 1) return false;
        for (int m = 0; m < 2; ++m) {
            if (m == j1 || m == j2) continue;
            if (occ(L, gem_orb(g, m)) != 0) return false;
        }
        for (int g2 = 0; g2 < U; ++g2) {
            if (g2 == g) continue;
            if (occ(L, gem_orb(g2, 0)) != 2) return false;
            for (int m = 1; m < 2; ++m)
                if (occ(L, gem_orb(g2, m)) != 0) return false;
        }
        return true;
    };

    // coupling_mat[g][j1*2 + j2] symmetric, 2x2 per geminal.
    std::vector<std::vector<double>> coupling_mat(U);
    for (int g = 0; g < U; ++g) {
        coupling_mat[g].assign(2 * 2, 0.0);
        for (int j1 = 0; j1 < 2; ++j1) {
            for (int j2 = j1 + 1; j2 < 2; ++j2) {
                int Sz0_L = -1, Sz1_L = -1;
                for (int L : program.microstates_to_build_F_MO) {
                    if (is_cs(L)) continue;
                    if (!matches_coupling_pattern(L, g, j1, j2)) continue;
                    double s = sz(L);
                    if (std::fabs(s) < 0.01) Sz0_L = L;
                    if (std::fabs(s - 1.0) < 0.01) Sz1_L = L;
                }
                if (Sz0_L >= 0 && Sz1_L >= 0) {
                    double c = E_micro[Sz0_L] - E_micro[Sz1_L];
                    coupling_mat[g][j1 * 2 + j2] = c;
                    coupling_mat[g][j2 * 2 + j1] = c;
                } else if (debug_level >= 1) {
                    outfile->Printf("  [CI-INIT] iter=%d Missing coupling for geminal[%d] pair (%d,%d)\n",
                                    iteration, g, j1, j2);
                }
            }
        }
    }

    // Weak-coupling check: max coupling per geminal vs threshold.
    const double coupling_threshold = 1.0e-8;
    std::vector<bool> fix_unit(U, false);
    bool all_weak = true;
    for (int g = 0; g < U; ++g) {
        double max_coupling = 0.0;
        for (int j1 = 0; j1 < 2; ++j1)
            for (int j2 = j1 + 1; j2 < 2; ++j2)
                max_coupling = std::max(max_coupling, std::fabs(coupling_mat[g][j1 * 2 + j2]));
        fix_unit[g] = (max_coupling <= coupling_threshold);
        if (!fix_unit[g]) all_weak = false;
    }
    if (all_weak) {
        if (debug_level >= 1)
            outfile->Printf("  [CI-INIT] iter=%d All couplings below threshold; defaulting to FON=1.0 (diradical)\n",
                            iteration);
        return std::vector<double>(U, 1.0);
    }

    // N x N CI Hamiltonian (column-major). Off-diagonal coupling is set only when
    // two CS states differ in exactly one geminal.
    std::vector<double> H(N * N, 0.0);
    for (int i = 0; i < N; i++) {
        H[i + N * i] = E_micro[cs_indices[i]];
        for (int j = i + 1; j < N; j++) {
            int diff_unit = -1, n_diff = 0;
            for (int g = 0; g < U; g++) {
                if (cs_bits[i][g] != cs_bits[j][g]) { diff_unit = g; n_diff++; }
            }
            if (n_diff == 1) {
                double c = coupling_mat[diff_unit][cs_bits[i][diff_unit] * 2 + cs_bits[j][diff_unit]];
                H[j + N * i] = c;
                H[i + N * j] = c;
            }
        }
    }

    // Diagonalize.
    std::vector<double> w(N);
    int lwork = std::max(3 * N - 1, 1);
    std::vector<double> work(lwork);
    int info = C_DSYEV('V', 'L', N, H.data(), N, w.data(), work.data(), lwork);
    if (info != 0) {
        if (debug_level >= 1)
            outfile->Printf("  [CI-INIT] iter=%d dsyev failed (info=%d), returning FON=1.0\n", iteration, info);
        return std::vector<double>(U, 1.0);
    }

    // Per-geminal FON = 2 * sum_{i: cs_bits[i][g]==0} c_i^2 from the ground-state
    // eigenvector (column 0 of H after C_DSYEV).
    std::vector<double> fon(U, 0.0);
    for (int g = 0; g < U; g++) {
        double sum_sq = 0.0;
        for (int i = 0; i < N; i++)
            if (cs_bits[i][g] == 0) sum_sq += H[i] * H[i];
        fon[g] = 2.0 * sum_sq;
    }

    // Weak-coupling override + interior clamping.
    for (int g = 0; g < U; g++) {
        if (fix_unit[g]) fon[g] = 2.0 - constants::FON_BOUNDARY_EPS;
        fon[g] = std::clamp(fon[g], constants::FON_BOUNDARY_EPS,
                            2.0 - constants::FON_BOUNDARY_EPS);
    }

    if (debug_level >= 1) {
        outfile->Printf("  [CI-INIT] iter=%d result: FON =", iteration);
        for (int g = 0; g < U; g++) outfile->Printf(" %.10f", fon[g]);
        outfile->Printf("\n");
    }

    return fon;
}

}  // namespace reks
}  // namespace psi
