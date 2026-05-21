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

#include <cassert>
#include <cstddef>

namespace psi {
namespace reks {

double n_geminal_target_energy(const arch::StudioRef& studio,
                               const arch::Cassette& program,
                               const arch::FONSnapshot& fons,
                               const std::vector<double>& E_micro) {
    const int n_micro_full = studio.data->n_microstates;
    const int n_micro_use  = static_cast<int>(E_micro.size());
    const int n_K          = static_cast<int>(program.K_indices.size());

    std::vector<double> C_K(n_micro_full);
    std::vector<double> C_L(n_micro_use, 0.0);
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_C_L(K, fons, C_K);
        for (int L = 0; L < n_micro_use; ++L) C_L[L] += w_K * C_K[L];
    }
    double E = 0.0;
    for (int L = 0; L < n_micro_use; ++L) E += C_L[L] * E_micro[L];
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
                               const std::vector<double>& E_micro) {
    const int n_micro_full = studio.data->n_microstates;
    const int n_micro_use  = static_cast<int>(E_micro.size());
    const int n_K          = static_cast<int>(program.K_indices.size());

    std::vector<double> C_K(n_micro_full);
    double E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        if (w_K == 0.0) continue;
        studio.fns->compute_C_L(K, fons, C_K);
        double E_K = 0.0;
        for (int L = 0; L < n_micro_use; ++L) E_K += C_K[L] * E_micro[L];
        E += w_K * E_K;
    }
    return E;
}

void m_geminal_target_grad_hess(const arch::StudioRef& studio,
                                const arch::Cassette& program,
                                int g_abs,
                                const arch::FONSnapshot& fons,
                                const std::vector<double>& E_micro,
                                double& dE_out, double& d2E_out) {
    const int n_micro_full = studio.data->n_microstates;
    const int n_micro_use  = static_cast<int>(E_micro.size());
    const int n_K          = static_cast<int>(program.K_indices.size());

    std::vector<double> dC_K(n_micro_full), d2C_K(n_micro_full);
    double dE = 0.0, d2E = 0.0;
    for (int k = 0; k < n_K; ++k) {
        const int    K   = program.K_indices[k];
        const double w_K = program.K_weights[k];
        studio.fns->compute_m_weight_derivs(K, g_abs, fons, dC_K, d2C_K);
        for (int L = 0; L < n_micro_use; ++L) {
            dE  += w_K * dC_K[L]  * E_micro[L];
            d2E += w_K * d2C_K[L] * E_micro[L];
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

    auto write = [snap, &program](const std::vector<double>& x) {
        const size_t N = program.n_geminals_active.size();
        assert(x.size() == N);
        for (size_t i = 0; i < N; ++i) {
            const int g = program.n_geminals_active[i];
            snap->n_fons[g] = { x[i], 2.0 - x[i] };
        }
    };

    obj.energy = [snap, &studio, &program, &E_micro, write]
                 (const std::vector<double>& x) {
        write(x);
        return n_geminal_target_energy(studio, program, *snap, E_micro);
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

    auto write = [snap, g_abs](const std::vector<double>& x) {
        assert(x.size() == 1);
        snap->m_fons[g_abs] = { x[0], 2.0 - x[0] };
    };

    obj.energy = [snap, &studio, &program, &E_micro, write]
                 (const std::vector<double>& x) {
        write(x);
        return m_geminal_target_energy(studio, program, *snap, E_micro);
    };
    obj.gradient = [snap, &studio, &program, g_abs, &E_micro, write]
                   (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro, dE, d2E);
        return std::vector<double>{ dE };
    };
    obj.hessian = [snap, &studio, &program, g_abs, &E_micro, write]
                  (const std::vector<double>& x) {
        write(x);
        double dE = 0.0, d2E = 0.0;
        m_geminal_target_grad_hess(studio, program, g_abs, *snap, E_micro, dE, d2E);
        return std::vector<double>{ d2E };
    };
    return obj;
}

}  // namespace reks
}  // namespace psi
