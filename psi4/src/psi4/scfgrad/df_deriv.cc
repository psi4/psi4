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

#include "df_deriv.h"

#include "psi4/lib3index/dftensor.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/twobody.h"
#include "psi4/libqt/qt.h"

#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace scfgrad {

namespace {
int thread_id() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

/// Offset of the first function on each atom. Shells are grouped by atom in a BasisSet.
std::vector<int> center_offsets(const BasisSet& basis) {
    std::vector<int> start(basis.molecule()->natom() + 1, 0);
    for (int M = 0; M < basis.nshell(); ++M) start[basis.shell(M).ncenter() + 1] += basis.shell(M).nfunction();
    for (size_t A = 1; A < start.size(); ++A) start[A] += start[A - 1];
    return start;
}
}  // namespace

DFDerivBlocks::DFDerivBlocks(std::shared_ptr<BasisSet> primary, std::shared_ptr<BasisSet> auxiliary, double condition,
                             SharedMatrix Dt, std::vector<SharedMatrix> Cocc, bool do_K, bool do_fock, int nthread)
    : primary_(primary),
      auxiliary_(auxiliary),
      Dt_(Dt),
      C_(Cocc),
      do_K_(do_K),
      do_fock_(do_fock),
      nthread_(nthread),
      nso_(primary->nbf()),
      naux_(auxiliary->nbf()),
      so_start_(center_offsets(*primary)),
      aux_start_(center_offsets(*auxiliary)) {
    auto zero = BasisSet::zero_ao_basis_set();
    IntegralFactory Amn_factory(auxiliary_, zero, primary_, primary_);
    IntegralFactory AQ_factory(auxiliary_, zero, auxiliary_, zero);
    Amn_ints_.push_back(std::shared_ptr<TwoBodyAOInt>(Amn_factory.eri(1)));
    AQ_ints_.push_back(std::shared_ptr<TwoBodyAOInt>(AQ_factory.eri(1)));
    // With SCREENING NONE the list of shell pairs is not built by default
    if (!Amn_ints_[0]->sieve_initialized()) Amn_ints_[0]->initialize_sieve();
    for (int t = 1; t < nthread_; ++t) {
        Amn_ints_.push_back(std::shared_ptr<TwoBodyAOInt>(Amn_ints_[0]->clone()));
        AQ_ints_.push_back(std::shared_ptr<TwoBodyAOInt>(AQ_ints_[0]->clone()));
    }

    FittingMetric metric(auxiliary_, true);
    metric.form_fitting_metric();
    // Minv = X X^T is applied as two products and never formed: its elements grow as the inverse of the smallest
    // eigenvalue, and their rounding errors would be the main source of noise in the Hessian.
    X_ = metric.get_metric()->canonical_orthogonalization(condition);
    const int nk = X_->colspi()[0];

    const int maxP = auxiliary_->max_function_per_shell();
    for (int x = 0; x < 3; ++x) {
        dAmn_.push_back(std::make_shared<Matrix>("(A|m^x n)", maxP * nso_, nso_));
        dAQ_.push_back(std::make_shared<Matrix>("(A^x|Q)", maxP, naux_));
    }
    int maxocc = 0;
    for (const auto& C : C_) {
        const int nocc = C->colspi()[0];
        maxocc = std::max(maxocc, nocc);
        Bmi_.push_back(!do_fock_ ? nullptr : std::make_shared<Matrix>("B[m][Q,i]", nso_, naux_ * nocc));
        Bij_.push_back(do_K_ ? std::make_shared<Matrix>("B[Q][i,j]", naux_, nocc * nocc) : nullptr);
        dAmi_.emplace_back();
        dAij_.emplace_back();
        for (int x = 0; x < 3; ++x) {
            dAmi_.back().push_back(std::make_shared<Matrix>("(A|m^x i)", maxP * nso_, nocc));
            dAij_.back().push_back(do_K_ ? std::make_shared<Matrix>("(A|j^x i)", maxP, nocc * nocc) : nullptr);
        }
    }

    // c[A] = (A|mn) D[m][n], (A|mi) = (A|mn) C[n][i] ordered as [m][A,i], and (A|ij) = C[m][i] (A|mj)
    std::vector<double> c(naux_, 0.0);
    const auto& pairs = shell_pairs();
#pragma omp parallel num_threads(nthread_)
    {
        auto& ints = Amn_ints_[thread_id()];
        const size_t nso2 = nso_ * (size_t)nso_;
        std::vector<double> blocks(maxP * nso2), scratch(do_fock_ ? 0 : nso_ * (size_t)maxocc);
#pragma omp for schedule(dynamic)
        for (int P = 0; P < auxiliary_->nshell(); ++P) {
            const int nP = auxiliary_->shell(P).nfunction();
            const int oP = auxiliary_->shell(P).function_index();
            std::fill(blocks.begin(), blocks.end(), 0.0);
            for (const auto& [M, N] : pairs) {
                const int nM = primary_->shell(M).nfunction(), oM = primary_->shell(M).function_index();
                const int nN = primary_->shell(N).nfunction(), oN = primary_->shell(N).function_index();
                ints->compute_shell(P, 0, M, N);
                const double* buffer = ints->buffer();
                for (int p = 0; p < nP; ++p) {
                    double* Ap = &blocks[p * nso2];
                    for (int m = oM; m < oM + nM; ++m) {
                        for (int n = oN; n < oN + nN; ++n) {
                            Ap[m * (size_t)nso_ + n] = Ap[n * (size_t)nso_ + m] = *buffer++;
                        }
                    }
                }
            }
            for (int p = 0; p < nP; ++p) {
                double* Ap = &blocks[p * nso2];
                c[oP + p] = C_DDOT(nso2, Ap, 1, Dt_->pointer()[0], 1);
                for (size_t s = 0; s < C_.size(); ++s) {
                    const int nocc = C_[s]->colspi()[0];
                    if (!nocc) continue;
                    double* Cp = C_[s]->pointer()[0];
                    double* Ami = do_fock_ ? &Bmi_[s]->pointer()[0][(oP + p) * (size_t)nocc] : scratch.data();
                    const int stride = do_fock_ ? naux_ * nocc : nocc;
                    C_DGEMM('N', 'N', nso_, nocc, nso_, 1.0, Ap, nso_, Cp, nocc, 0.0, Ami, stride);
                    if (do_K_) {
                        C_DGEMM('T', 'N', nocc, nocc, nso_, 1.0, Cp, nocc, Ami, stride, 0.0, Bij_[s]->pointer()[oP + p],
                                nocc);
                    }
                }
            }
        }
    }

    // d[Q] = Minv[Q][A] c[A]
    d_.resize(naux_);
    std::vector<double> Xc(nk);
    C_DGEMV('T', naux_, nk, 1.0, X_->pointer()[0], nk, c.data(), 1, 0.0, Xc.data(), 1);
    C_DGEMV('N', naux_, nk, 1.0, X_->pointer()[0], nk, Xc.data(), 1, 0.0, d_.data(), 1);

    for (size_t s = 0; s < C_.size(); ++s) {
        const int nocc = C_[s]->colspi()[0];
        if (!nocc) continue;
        // B[Q][i,j] = Minv[Q][A] (A|ij)
        if (do_K_) {
            Bij_[s] = linalg::doublet(X_, Bij_[s], true, false);
            Bij_[s] = linalg::doublet(X_, Bij_[s]);
        }
        if (!do_fock_) continue;
        double** Bp = Bmi_[s]->pointer();
        // B[m][Q,i] = Minv[Q][A] (A|mi), in place
#pragma omp parallel num_threads(nthread_)
        {
            std::vector<double> XB(nk * (size_t)nocc);
#pragma omp for
            for (int m = 0; m < nso_; ++m) {
                C_DGEMM('T', 'N', nk, nocc, naux_, 1.0, X_->pointer()[0], nk, Bp[m], nocc, 0.0, XB.data(), nocc);
                C_DGEMM('N', 'N', naux_, nocc, nk, 1.0, X_->pointer()[0], nk, XB.data(), nocc, 0.0, Bp[m], nocc);
            }
        }
    }
}

const std::vector<std::pair<int, int>>& DFDerivBlocks::shell_pairs() const { return Amn_ints_[0]->shell_pairs(); }

size_t DFDerivBlocks::memory() const {
    const size_t maxP = auxiliary_->max_function_per_shell();
    size_t total = naux_ * (size_t)naux_ + 3 * maxP * (nso_ * (size_t)nso_ + naux_);
    for (const auto& C : C_) {
        const size_t nocc = C->colspi()[0];
        total += ((do_fock_ ? naux_ : 0) + 3 * maxP) * nso_ * nocc;
        if (do_K_) total += (naux_ + 3 * maxP) * nocc * nocc;
    }
    return total;
}

void DFDerivBlocks::compute_shell(int P) {
    nP_ = auxiliary_->shell(P).nfunction();
    oP_ = auxiliary_->shell(P).function_index();
    centerP_ = auxiliary_->shell(P).ncenter();
    const auto& pairs = shell_pairs();
    for (auto& dA : dAmn_) dA->zero();

#pragma omp parallel num_threads(nthread_)
    {
        // (A|m^x n)
        auto& Amn_ints = Amn_ints_[thread_id()];
#pragma omp for schedule(dynamic, 8)
        for (size_t MN = 0; MN < pairs.size(); ++MN) {
            const int M = pairs[MN].first, N = pairs[MN].second;
            const int nM = primary_->shell(M).nfunction(), oM = primary_->shell(M).function_index();
            const int nN = primary_->shell(N).nfunction(), oN = primary_->shell(N).function_index();
            Amn_ints->compute_shell_deriv1(P, 0, M, N);
            const auto& buffers = Amn_ints->buffers();
            for (int x = 0; x < 3; ++x) {
                double** dA = dAmn_[x]->pointer();
                const double* m_buffer = buffers[3 + x];
                const double* n_buffer = buffers[6 + x];
                for (int p = 0; p < nP_; ++p) {
                    double** dAp = &dA[p * nso_];
                    for (int m = oM; m < oM + nM; ++m) {
                        for (int n = oN; n < oN + nN; ++n) {
                            dAp[m][n] = *m_buffer++;
                            if (M != N) dAp[n][m] = *n_buffer++;
                        }
                    }
                }
            }
        }

        // (A^x|Q)
        auto& AQ_ints = AQ_ints_[thread_id()];
#pragma omp for schedule(dynamic, 8)
        for (int Q = 0; Q < auxiliary_->nshell(); ++Q) {
            const int nQ = auxiliary_->shell(Q).nfunction(), oQ = auxiliary_->shell(Q).function_index();
            AQ_ints->compute_shell_deriv1(P, 0, Q, 0);
            const auto& buffers = AQ_ints->buffers();
            for (int x = 0; x < 3; ++x) {
                for (int p = 0; p < nP_; ++p) {
                    std::copy_n(buffers[x] + p * nQ, nQ, &dAQ_[x]->pointer()[p][oQ]);
                }
            }
        }

        // Occupied transformations
#pragma omp for collapse(2) schedule(dynamic)
        for (int x = 0; x < 3; ++x) {
            for (int p = 0; p < nP_; ++p) {
                for (size_t s = 0; s < C_.size(); ++s) {
                    const int nocc = C_[s]->colspi()[0];
                    if (!nocc) continue;
                    double* Cp = C_[s]->pointer()[0];
                    double* dAmi = dAmi_[s][x]->pointer()[p * nso_];
                    C_DGEMM('N', 'N', nso_, nocc, nso_, 1.0, dAmn_[x]->pointer()[p * nso_], nso_, Cp, nocc, 0.0, dAmi,
                            nocc);
                    if (do_K_) {
                        C_DGEMM('T', 'N', nocc, nocc, nso_, 1.0, Cp, nocc, dAmi, nocc, 0.0, dAij_[s][x]->pointer()[p],
                                nocc);
                    }
                }
            }
        }
    }
}

void DFDerivBlocks::coulomb_block(int x, double* w) const {
    const int X = x / 3, k = x % 3;
    const int m0 = so_start_[X], nX = so_start_[X + 1] - m0;
    const int Q0 = aux_start_[X], nQ = aux_start_[X + 1] - Q0;
    double** dA = dAmn_[k]->pointer();
    double** dAQ = dAQ_[k]->pointer();
    double** Dp = Dt_->pointer();
    for (int p = 0; p < nP_; ++p) {
        w[p] = nX ? 2.0 * C_DDOT(nX * (size_t)nso_, dA[p * nso_ + m0], 1, Dp[m0], 1) : 0.0;
        // (A|Q^x) = -(A^x|Q)
        w[p] += C_DDOT(nQ, &dAQ[p][Q0], 1, d_.data() + Q0, 1);
        if (X == centerP_) {
            w[p] -= 2.0 * C_DDOT(nso_ * (size_t)nso_, dA[p * nso_], 1, Dp[0], 1);
            w[p] -= C_DDOT(naux_, dAQ[p], 1, d_.data(), 1);
        }
    }
}

void DFDerivBlocks::exchange_block(int x, int s, double* W) const {
    const int X = x / 3, k = x % 3;
    const int m0 = so_start_[X], nX = so_start_[X + 1] - m0;
    const int Q0 = aux_start_[X], nQ = aux_start_[X + 1] - Q0;
    const int nocc = C_[s]->colspi()[0];
    const size_t nij = nocc * (size_t)nocc;
    if (!nocc) return;

    // (A|ij)^x = S[i][j] + S[j][i], where only the function carrying i is differentiated
    std::vector<double> S(nij);
    for (int p = 0; p < nP_; ++p) {
        std::fill(S.begin(), S.end(), 0.0);
        if (nX) {
            C_DGEMM('T', 'N', nocc, nocc, nX, 1.0, C_[s]->pointer()[m0], nocc, dAmi_[s][k]->pointer()[p * nso_ + m0],
                    nocc, 0.0, S.data(), nocc);
        }
        if (X == centerP_) C_DAXPY(nij, -1.0, dAij_[s][k]->pointer()[p], 1, S.data(), 1);
        double* Wp = &W[p * nij];
        for (int i = 0; i < nocc; ++i) {
            for (int j = 0; j < nocc; ++j) Wp[i * nocc + j] = S[i * nocc + j] + S[j * nocc + i];
        }
    }

    // -(A|Q)^x B[Q][ij]
    double** dAQ = dAQ_[k]->pointer();
    double** Bp = Bij_[s]->pointer();
    if (nQ) C_DGEMM('N', 'N', nP_, nij, nQ, 1.0, &dAQ[0][Q0], naux_, Bp[Q0], nij, 1.0, W, nij);
    if (X == centerP_) C_DGEMM('N', 'N', nP_, nij, naux_, -1.0, dAQ[0], naux_, Bp[0], nij, 1.0, W, nij);
}

std::vector<SharedMatrix> DFDerivBlocks::fock_derivatives(double Kscale) {
    // F^x[m][i] = (A|mj)^x (d[A] - K B[A])[j][i] + B[A][m][j] (w[x][A] - K W[x][A])[j][i]
    const int nx = 3 * (so_start_.size() - 1);
    const int maxP = auxiliary_->max_function_per_shell();
    int maxocc = 0;
    std::vector<SharedMatrix> F, R, CR;
    for (const auto& C : C_) {
        const int nocc = C->colspi()[0];
        maxocc = std::max(maxocc, nocc);
        F.push_back(std::make_shared<Matrix>("F^x[m][i]", nx, nso_ * nocc));
        R.push_back(std::make_shared<Matrix>("(d - K B)[A][j,i]", maxP, nocc * nocc));
        CR.push_back(std::make_shared<Matrix>("C (d - K B)[A][m,i]", maxP, nso_ * nocc));
    }

    for (int P = 0; P < auxiliary_->nshell(); ++P) {
        compute_shell(P);
#pragma omp parallel num_threads(nthread_)
        {
            std::vector<double> w(nP_), W(nP_ * (size_t)maxocc * maxocc);
            for (size_t s = 0; s < C_.size(); ++s) {
                const int nocc = C_[s]->colspi()[0];
                const size_t nij = nocc * (size_t)nocc;
                if (!nocc) continue;
                double* Cp = C_[s]->pointer()[0];
                double** Rp = R[s]->pointer();
                double** CRp = CR[s]->pointer();
#pragma omp for
                for (int p = 0; p < nP_; ++p) {
                    std::fill_n(Rp[p], nij, 0.0);
                    if (do_K_) C_DAXPY(nij, -Kscale, Bij_[s]->pointer()[oP_ + p], 1, Rp[p], 1);
                    for (int i = 0; i < nocc; ++i) Rp[p][i * nocc + i] += d_[oP_ + p];
                    C_DGEMM('N', 'N', nso_, nocc, nocc, 1.0, Cp, nocc, Rp[p], nocc, 0.0, CRp[p], nocc);
                }
#pragma omp for schedule(dynamic)
                for (int x = 0; x < nx; ++x) {
                    const int X = x / 3, k = x % 3;
                    const int m0 = so_start_[X], nX = so_start_[X + 1] - m0;
                    double* Fx = F[s]->pointer()[x];
                    // Derivative of the integrals: first m on atom X, then n on atom X, then A on atom X
                    for (int p = 0; p < nP_; ++p) {
                        double** dA = &dAmn_[k]->pointer()[p * nso_];
                        double** dAmi = &dAmi_[s][k]->pointer()[p * nso_];
                        if (nX) {
                            C_DGEMM('N', 'N', nX, nocc, nocc, 1.0, dAmi[m0], nocc, Rp[p], nocc, 1.0,
                                    &Fx[m0 * (size_t)nocc], nocc);
                            C_DGEMM('T', 'N', nso_, nocc, nX, 1.0, dA[m0], nso_, &CRp[p][m0 * (size_t)nocc], nocc, 1.0,
                                    Fx, nocc);
                        }
                        if (X == centerP_) {
                            C_DGEMM('N', 'N', nso_, nocc, nocc, -1.0, dAmi[0], nocc, Rp[p], nocc, 1.0, Fx, nocc);
                            C_DGEMM('T', 'N', nso_, nocc, nso_, -1.0, dA[0], nso_, CRp[p], nocc, 1.0, Fx, nocc);
                        }
                    }
                    // Derivative of the fitting coefficients
                    coulomb_block(x, w.data());
                    std::fill_n(W.begin(), nP_ * nij, 0.0);
                    if (do_K_) {
                        exchange_block(x, s, W.data());
                        C_DSCAL(nP_ * nij, -Kscale, W.data(), 1);
                    }
                    for (int p = 0; p < nP_; ++p) {
                        for (int i = 0; i < nocc; ++i) W[p * nij + i * (nocc + 1)] += w[p];
                    }
                    C_DGEMM('N', 'N', nso_, nocc, nP_ * nocc, 1.0, &Bmi_[s]->pointer()[0][oP_ * (size_t)nocc],
                            naux_ * nocc, W.data(), nocc, 1.0, Fx, nocc);
                }
            }
        }
    }
    return F;
}

}  // namespace scfgrad
}  // namespace psi
