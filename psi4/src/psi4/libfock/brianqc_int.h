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

#ifndef LIBFOCK_BRIANQC_INT_H
#define LIBFOCK_BRIANQC_INT_H
#ifdef USING_BrianQC
#include <array>
#include <map>
#include <string>
#include <vector>

#include "cubature.h"
#include "integrator_manager.h"

namespace psi {

// auxiliary structures passing the grid to BrianQC
struct BrianRadialPoint {
    double r;
    double w;
};

struct BrianAngularPoint {
    double x, y, z;
    double w;
};

struct BrianBlock {
    std::vector<BrianRadialPoint> radialPoints;
    std::vector<BrianAngularPoint> angularPoints;
};

class BrianQCBase : public DensityFunctionalIntegratorManager {
   protected:
    static void initialize_named_grids();
    void grid_from_options(MolecularGrid::MolecularGridOptions const& opt, bool build_dft=true);
    static void grid_from_prune_spec(StandardGridMgr::PruneSpec const& spec, const std::string& radscheme, std::vector<BrianBlock>& brian_blocks);

    /// SG0 and SG1... It's an array of 4 for historical reasons.
    /// Array specifies which named grid. Outer vector specifies atom.
    static inline std::array<std::vector<std::vector<BrianBlock>>, 4> brian_standard_grids;
    std::shared_ptr<SuperFunctional> functional_;
    // Should be set and then never changed again.
    MolecularGrid::MolecularGridOptions grid_options_;

   public:
    BrianQCBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options)
        : DensityFunctionalIntegratorManager(primary, options), functional_(functional) {}
    /// Hands grid and functional to BrianQC (brianCOMInitDFT). Throws, so that the dispatcher
    /// can fall back to the next integrator, if BrianQC has not been enabled (BRIANQC_ENABLE).
    void initialize() override;
    std::shared_ptr<SuperFunctional> functional() const override { return functional_; }
    void print_header() const override;
    std::string get_name() const override { return "BrianQC"; }

};

class BrianRV : public BrianQCBase {
   using BrianQCBase::BrianQCBase;

   public:
    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    std::string get_timer_name() const override { return "BrianRV"; }
};

class BrianUV : public BrianQCBase {
   using BrianQCBase::BrianQCBase;

   public:
    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    std::string get_timer_name() const override { return "BrianUV"; }
};
}

#endif
#endif

