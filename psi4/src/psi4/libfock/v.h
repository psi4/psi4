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

#ifndef LIBFOCK_DFT_H
#define LIBFOCK_DFT_H
#include "psi4/libmints/typedefs.h"
#include "psi4/pragma.h"
#include <vector>
#include <map>
#include <unordered_map>
#include <string>

namespace psi {
class BasisSet;
class Options;
class DFTGrid;
class PointFunctions;
class SuperFunctional;
class BlockOPoints;

// => BASE CLASS <= //

/**
 * Class VBase
 *
 * Class to compute KS-V matrices and
 * K-matrix-vector products
 **/

class PSI_API VBase {
   protected:
    /// Debug flag
    int debug_;
    /// Print flag
    int print_;
    /// Number of threads
    int num_threads_;
    /// Number of basis functions;
    int nbf_;
    /// Rho threshold for the second derivative;
    double v2_rho_cutoff_;
    /// VV10 interior kernel threshold
    double vv10_rho_cutoff_;
    /// Options object, used to build grid
    Options& options_;
    /// Basis set used in the integration
    std::shared_ptr<BasisSet> primary_;
    /// Desired superfunctional kernel
    std::shared_ptr<SuperFunctional> functional_;
    /// Desired superfunctional kernel
    std::vector<std::shared_ptr<SuperFunctional>> functional_workers_;
    /// Point function computer (densities, gammas, basis values)
    std::vector<std::shared_ptr<PointFunctions>> point_workers_;
    /// Integration grid, built by KSPotential
    std::shared_ptr<DFTGrid> grid_;
    /// Quadrature values obtained during integration
    std::map<std::string, double> quad_values_;
    // Caches collocation grids
    std::unordered_map<size_t, std::map<std::string, SharedMatrix>> cache_map_;
    int cache_map_deriv_;

    /// AO2USO matrix (if not C1)
    SharedMatrix AO2USO_;
    SharedMatrix USO2AO_;

    /// Vector of C1 D matrices (built by USO2AO)
    std::vector<SharedMatrix> D_AO_;

    // GRAC data
    bool grac_initialized_;

    // VV10 dispersion, return vv10_nlc energy
    void prepare_vv10_cache(DFTGrid& nlgrid, SharedMatrix D,
                            std::vector<std::map<std::string, SharedVector>>& vv10_cache,
                            std::vector<std::shared_ptr<PointFunctions>>& nl_point_workers, int ansatz = 1);
    double vv10_nlc(SharedMatrix D, SharedMatrix ret);
    SharedMatrix vv10_nlc_gradient(SharedMatrix D);

    /// Set things up
    void common_init();

   public:
    VBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    virtual ~VBase();

    static std::shared_ptr<VBase> build_V(std::shared_ptr<BasisSet> primary,
                                          std::shared_ptr<SuperFunctional> functional, Options& options,
                                          const std::string& type = "RV");

    std::shared_ptr<BasisSet> basis() const { return primary_; }
    std::shared_ptr<SuperFunctional> functional() const { return functional_; }
    std::vector<std::shared_ptr<PointFunctions>> properties() const { return point_workers_; }
    std::shared_ptr<DFTGrid> grid() const { return grid_; }
    std::shared_ptr<BlockOPoints> get_block(int block);
    size_t nblocks();
    std::map<std::string, double>& quadrature_values() { return quad_values_; }

    // Creates a collocation cache map based on stride
    void build_collocation_cache(size_t memory);
    void clear_collocation_cache() { cache_map_.clear(); }

    void share_collocation_cache_from(VBase& source);

    // Set the D matrix, get it back if needed
    void set_D(std::vector<SharedMatrix> Dvec);
    const std::vector<SharedMatrix>& Dao() const { return D_AO_; }

    // Set the site of the grac shift
    void set_grac_shift(double value);

    /// Throws by default
    virtual void compute_V(std::vector<SharedMatrix> ret);
    /// Throws by default. Compute the orbital derivative of the KS potential for each spin,
    /// contract against Dx, and putting the result in ret.
    virtual void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret);
    virtual std::vector<SharedMatrix> compute_fock_derivatives();
    virtual SharedMatrix compute_gradient();
    virtual SharedMatrix compute_hessian();

    void set_print(int print) { print_ = print; }
    void set_debug(int debug) { debug_ = debug; }

    virtual void initialize();
    virtual void finalize();

    virtual void print_header() const;
};

// => Derived Classes <= //
class SAP : public VBase {
   protected:
   public:
    SAP(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~SAP() override;

    void initialize() override;
    void finalize() override;

    void compute_V(std::vector<SharedMatrix> ret) override;
    void print_header() const override;
};

class RV : public VBase {
   protected:
   public:
    RV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~RV() override;

    void initialize() override;
    void finalize() override;

    // compute_V assuming same orbitals for different spin. Computes V_alpha, not spin-summed V.
    void compute_V(std::vector<SharedMatrix> ret) override;
    /// Compute the orbital derivative of the KS potential, contract against Dx, and
    /// putting the result in ret. ret[i] is Vx where x = Dx[i]. The "true" vector has
    /// 2^-0.5 Dx[i] for each input spin case and returns **half** the α component of the output.
    /// The singlet flag controls whether to assume singlet spin-integration (β components
    /// are the α components) or triplet (β components are -α components)
    void compute_Vx_full(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret, bool singlet);
    /// A convenience function to call compute_Vx_full for singlets.
    /// And no, we can't just make singlet a default argument. Then compute_Vx has different signatures for
    /// different VBase subclasses, so we can't call compute_Vx from VBase, which breaks the hessian code.
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override { compute_Vx_full(Dx, ret, true); };
    std::vector<SharedMatrix> compute_fock_derivatives() override;
    SharedMatrix compute_gradient() override;
    SharedMatrix compute_hessian() override;

    /// Restricted V_xc / E_xc for K closed-shell microstate densities sharing one MO basis.
    /// Single-channel analogue of UV::compute_V_microstates: each microstate L has
    /// rho^L(r) = sum_p occ^L[p] |chi_p(r)|^2 with chi_p = sum_mu C_subset[mu,p] phi_mu.
    /// The restricted (nspin=1) functional eval and the single back-projection (rks_integrator)
    /// produce V[L] = V_alpha = V_beta for the closed-shell microstate. Use only when
    /// occ_alpha == occ_beta; the caller mirrors V into the beta slot.
    ///   C_subset [nbf x n_p]; occ [n_micro][n_p]; V[L] [nbf x nbf]; E_xc[L] scalar.
    void compute_V_microstates(SharedMatrix C_subset,
                               const std::vector<std::vector<double>>& occ,
                               std::vector<SharedMatrix>& V,
                               std::vector<double>& E_xc);

    void print_header() const override;
};

class UV : public VBase {
   protected:
   public:
    UV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~UV() override;

    void initialize() override;
    void finalize() override;

    void compute_V(std::vector<SharedMatrix> ret) override;
    /// Compute the orbital derivative of the KS potential, contract against Dx, and
    /// putting the result in ret. ret[i] is Vx where x = Dx[i].
    /// ret[2n], ret[2n+1] are alpha and beta Vx where x concatenates Dx[2n] (α) and Dx[2n+1] (β).
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override;
    std::vector<SharedMatrix> compute_fock_derivatives() override;
    SharedMatrix compute_gradient() override;
    SharedMatrix compute_hessian() override;

    /// Compute V_xc and E_xc for K microstate densities sharing one MO basis.
    ///
    /// Each microstate L has spin density rho^L^sigma(r) = sum_p occ^L_sigma[p] |chi_p(r)|^2,
    /// where chi_p = sum_mu C_subset[mu, p] phi_mu. By precomputing chi_p on the grid once
    /// and rebuilding rho per L from occupations, the per-microstate rho-build cost drops
    /// from O(N_grid * nlocal^2) (one `phi @ D` DGEMM per block) to O(N_grid * n_p)
    /// (a pointwise sum). The libxc evaluation and back-projection are unchanged per L.
    ///
    /// Mathematically equivalent to invoking compute_V() once per L with
    /// D^L^sigma_munu = sum_p occ^L_sigma[p] C_subset[mu, p] C_subset[nu, p],
    /// up to BLAS-reassociation drift (~1e-13 in double).
    ///
    /// Inputs:
    ///   C_subset    [nbf x n_p]      MO coefficient columns participating in densities
    ///                                (e.g. core ∪ active). Order must match occupation vectors.
    ///   occ_alpha   [n_micro][n_p]   per-microstate alpha occupations (1.0 for core).
    ///   occ_beta    [n_micro][n_p]   per-microstate beta occupations  (1.0 for core).
    ///
    /// Outputs (overwritten):
    ///   V_alpha[L]  [nbf x nbf]      alpha V_xc in AO basis for microstate L.
    ///   V_beta[L]   [nbf x nbf]      beta V_xc in AO basis for microstate L.
    ///   E_xc[L]                      integrated XC energy for microstate L.
    ///
    /// Side effects: does NOT touch quad_values_, D_AO_, or VV10 state. Callers that
    /// rely on quadrature_values()["FUNCTIONAL"] should read it before invoking this method.
    void compute_V_microstates(SharedMatrix C_subset,
                               const std::vector<std::vector<double>>& occ_alpha,
                               const std::vector<std::vector<double>>& occ_beta,
                               std::vector<SharedMatrix>& V_alpha,
                               std::vector<SharedMatrix>& V_beta,
                               std::vector<double>& E_xc);

    /// Grid-direct microstate XC. For K microstates sharing the MO basis Ca_full
    /// (all nmo columns), computes WITHOUT materializing a per-microstate AO V_xc:
    ///   - E_xc[L], tr_a[L]=tr(rho^L_a V_xc^L_a), tr_b[L]   (self-trace, grid form);
    ///   - arows_{a,b}[L] [n_active x nmo]: active MO rows of C^T V_xc^L C;
    ///   - diag_{a,b}[L]  [nmo]:            diagonal of C^T V_xc^L C;
    ///   - V_acc_{a,b} [nbf x nbf]: ONE C_L-weighted AO back-projection Sum_L C_L V_xc^L_{a,b}
    ///     (E1) for the F_acc bulk.
    /// occ over the first n_p = Ncore+n_active columns (active contiguous: active_mo[i]=Ncore+i).
    /// Exact reorganization of the per-L back-projection.
    void compute_V_microstates_mo(SharedMatrix Ca_full,
                                  int Ncore, int n_active,
                                  const std::vector<int>& active_mo,
                                  const std::vector<std::vector<double>>& occ_alpha,
                                  const std::vector<std::vector<double>>& occ_beta,
                                  const std::vector<double>& C_L,
                                  std::vector<SharedMatrix>& arows_a,
                                  std::vector<SharedMatrix>& arows_b,
                                  std::vector<std::vector<double>>& diag_a,
                                  std::vector<std::vector<double>>& diag_b,
                                  std::vector<double>& tr_a,
                                  std::vector<double>& tr_b,
                                  std::vector<double>& E_xc,
                                  SharedMatrix V_acc_a,
                                  SharedMatrix V_acc_b,
                                  bool need_diag);

    void print_header() const override;
};
}
#endif
