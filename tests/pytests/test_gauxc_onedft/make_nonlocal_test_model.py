#
# @BEGIN LICENSE
#
# Psi4: an open-source quantum chemistry software package
#
# Copyright (c) 2007-2025 The Psi4 Developers.
#
# The copyrights for code used from other parties are included in
# the corresponding files.
#
# This file is part of Psi4.
#
# Psi4 is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, version 3.
#
# Psi4 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License along
# with Psi4; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#
# @END LICENSE
#
"""Write ``nonlocal_test.fun``, a synthetic GauXC OneDFT model (protocol 2) that uses the nonlocal features.

GauXC's bundled models (lda/pbe/tpss.fun) read only per-point features. Learned functionals like Skala also read
grid coordinates, atomic coordinates, and per-atom grid information, which take a separate path through GauXC
(gathering points into atom order, gradients with respect to points and atoms). This model is not a physical
functional; it is smooth, translation- and rotation-invariant, and exercises that path:

    e(r) = e_x^LDA(rho_a, rho_b)(r) * [1 + A sum_K tanh(N_K / N0) exp(-|r - R_K|^2 / S^2)]

where N_K = sum_{i in grid of atom K} w_raw_i rho(r_i) integrates the density with atom K's raw (unpartitioned)
grid weights, so the potential is nonlocal.

Run with any Python that has PyTorch (the .fun is committed; Psi4 itself does not need Python torch):
    python make_nonlocal_test_model.py [outdir]
"""

import json
import sys
from pathlib import Path
from typing import Dict

import torch

FEATURES = [
    "density", "grid_weights", "grid_coords", "coarse_0_atomic_coords", "atomic_grid_weights", "atomic_grid_sizes",
    "atomic_grid_size_bound_shape"
]


class NonlocalTestFunctional(torch.nn.Module):

    def __init__(self):
        super().__init__()
        self.amp = 0.2
        self.n0 = 4.0
        self.width2 = 1.5

    @torch.jit.export
    def get_exc_density(self, mol: Dict[str, torch.Tensor]) -> torch.Tensor:
        rho = mol["density"]  # [2, npts] spin densities
        points = mol["grid_coords"]  # [npts, 3], points grouped by parent atom
        atoms = mol["coarse_0_atomic_coords"]  # [natoms, 3]
        raw_w = mol["atomic_grid_weights"]  # [npts] unpartitioned atomic-grid weights
        sizes = mol["atomic_grid_sizes"]  # [natoms] points per atom
        max_size = mol["atomic_grid_size_bound_shape"].shape[0]
        if int(sizes.max().item()) != max_size:
            raise RuntimeError("atomic_grid_size_bound_shape disagrees with atomic_grid_sizes")

        # spin-polarized Slater exchange energy density
        cx = -0.75 * (6.0 / torch.pi)**(1.0 / 3.0)
        ex = cx * torch.sum(torch.clamp(rho, min=0.0)**(4.0 / 3.0), dim=0)

        # per-atom integrated density with raw atomic-grid weights
        natoms = atoms.shape[0]
        owner = torch.repeat_interleave(torch.arange(natoms, device=rho.device), sizes.to(rho.device))
        rho_tot = torch.sum(rho, dim=0)
        n_atom = torch.zeros(natoms, dtype=rho.dtype, device=rho.device).index_add(0, owner, raw_w * rho_tot)

        # atom-centered Gaussians of the grid points
        d2 = torch.sum((points.unsqueeze(1) - atoms.unsqueeze(0))**2, dim=2)  # [npts, natoms]
        gauss = torch.exp(-d2 / self.width2)
        factor = 1.0 + self.amp * torch.sum(gauss * torch.tanh(n_atom / self.n0).unsqueeze(0), dim=1)
        return ex * factor


def main(outdir: Path):
    model = torch.jit.script(NonlocalTestFunctional())
    extra = {
        "features": json.dumps(FEATURES),
        "protocol_version": json.dumps(2),
        "metadata": json.dumps({"description": "Psi4 synthetic nonlocal OneDFT test model; not a real functional"}),
    }
    out = outdir / "nonlocal_test.fun"
    torch.jit.save(model, str(out), _extra_files=extra)
    print(f"wrote {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)
