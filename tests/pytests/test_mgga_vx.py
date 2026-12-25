"""Validate the meta-GGA Vx (fxc) contraction against finite differences
of the XC potential.

The reference is Psi4's own compute_V — whose meta-GGA terms are
long-standing — differentiated numerically along a random density
displacement on the same grid, with Richardson extrapolation:

  RKS singlet:  d/dh Vxc[D + h X]            = 2 compute_Vx(X)
  RKS triplet:  d/dh Vxc_a[(D + hX, D - hX)] = 2 compute_Vx_full(X, singlet=False)
  UKS:          d/dh Vxc_s[(Da + hXa, Db + hXb)] = compute_Vx([Xa, Xb])_s

The factors of two follow the convention that the restricted Vx routines
return the alpha block divided by two. The GGA case is included as a
control of the harness itself.
"""
import numpy as np
import pytest

import psi4

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick, pytest.mark.dft]


def _mat(a):
    return psi4.core.Matrix.from_array(a)


def _fd_v(vpot, dens_plus, dens_minus, h, nbf, comp):
    out = []
    for dens in (dens_plus, dens_minus):
        vpot.set_D([_mat(d) for d in dens])
        vs = [psi4.core.Matrix(nbf, nbf) for _ in dens]
        vpot.compute_V(vs)
        out.append(vs[comp].to_array())
    return (out[0] - out[1]) / (2 * h)


def _richardson(f, h):
    return (4.0 * f(h / 2) - f(h)) / 3.0


def _scf(func, ref, geom):
    psi4.core.clean()
    psi4.set_options({"basis": "6-31G", "reference": ref, "scf_type": "pk",
                      "dft_spherical_points": 194, "dft_radial_points": 40,
                      "e_convergence": 1e-9, "d_convergence": 1e-8,
                      "maxiter": 200})
    mol = psi4.geometry(geom)
    _, wfn = psi4.energy(func, return_wfn=True, molecule=mol)
    return wfn


@pytest.mark.parametrize("func", ["SVWN", "PBE", "SCAN", "TPSS", "M06-L"])
def test_rks_vx_fd(func):
    wfn = _scf(func, "rks", """
        O  0.000  0.000  0.117
        H  0.000  0.755 -0.469
        H  0.000 -0.755 -0.469
        symmetry c1
        noreorient""")
    vpot = wfn.V_potential()
    nbf = wfn.nmo()
    Da = wfn.Da().to_array()
    rng = np.random.default_rng(7)
    X = rng.standard_normal((nbf, nbf)) * 0.01
    X = 0.5 * (X + X.T)

    # singlet
    vpot.set_D([wfn.Da()])
    ret = [psi4.core.Matrix(nbf, nbf)]
    vpot.compute_Vx([_mat(X)], ret)
    fd = _richardson(lambda h: _fd_v(vpot, [Da + h * X], [Da - h * X], h, nbf, 0), 2e-4)
    assert np.allclose(2.0 * ret[0].to_array(), fd, atol=5e-7)

    # triplet, referenced through an unrestricted twin potential
    vpot.set_D([wfn.Da()])
    ret = [psi4.core.Matrix(nbf, nbf)]
    vpot.compute_Vx_full([_mat(X)], ret, False)
    sup_u = psi4.driver.dft.build_superfunctional(func, False)[0]
    vpot_u = psi4.core.VBase.build(wfn.basisset(), sup_u, "UV")
    vpot_u.initialize()
    fd = _richardson(lambda h: _fd_v(vpot_u, [Da + h * X, Da - h * X],
                                     [Da - h * X, Da + h * X], h, nbf, 0), 2e-4)
    assert np.allclose(2.0 * ret[0].to_array(), fd, atol=5e-7)


@pytest.mark.parametrize("func", ["SVWN", "PBE", "SCAN", "TPSS", "M06-L"])
def test_uks_vx_fd(func):
    wfn = _scf(func, "uks", """
        0 2
        N  0.000  0.000  0.000
        H  0.000  0.800  0.600
        H  0.000 -0.800  0.600
        symmetry c1
        noreorient""")
    vpot = wfn.V_potential()
    nbf = wfn.nmo()
    Da, Db = wfn.Da().to_array(), wfn.Db().to_array()
    rng = np.random.default_rng(11)
    Xa = rng.standard_normal((nbf, nbf)) * 0.01
    Xb = rng.standard_normal((nbf, nbf)) * 0.01
    Xa, Xb = 0.5 * (Xa + Xa.T), 0.5 * (Xb + Xb.T)

    vpot.set_D([wfn.Da(), wfn.Db()])
    ret = [psi4.core.Matrix(nbf, nbf), psi4.core.Matrix(nbf, nbf)]
    vpot.compute_Vx([_mat(Xa), _mat(Xb)], ret)
    for comp in (0, 1):
        fd = _richardson(lambda h: _fd_v(vpot, [Da + h * Xa, Db + h * Xb],
                                         [Da - h * Xa, Db - h * Xb], h, nbf, comp), 2e-4)
        assert np.allclose(ret[comp].to_array(), fd, atol=5e-7)


@pytest.mark.parametrize("func", ["SVWN", "PBE", "TPSS"])
def test_uks_rks_hessian_consistency(func):
    """Closed shell through the UV path must reproduce the RV explicit
    XC Hessian to machine precision."""
    wfn = _scf(func, "rks", """
        O  0.000  0.000  0.117
        H  0.000  0.755 -0.469
        H  0.000 -0.755 -0.469
        symmetry c1
        noreorient""")
    vpot = wfn.V_potential()
    vpot.set_D([wfn.Da()])
    H_rv = vpot.compute_hessian().to_array()
    sup_u = psi4.driver.dft.build_superfunctional(func, False)[0]
    vpot_u = psi4.core.VBase.build(wfn.basisset(), sup_u, "UV")
    vpot_u.initialize()
    vpot_u.set_D([wfn.Da(), wfn.Da()])
    nbf = wfn.nmo()
    vpot_u.compute_V([psi4.core.Matrix(nbf, nbf), psi4.core.Matrix(nbf, nbf)])
    H_uv = vpot_u.compute_hessian().to_array()
    assert np.allclose(H_rv, H_uv, atol=1e-10)


def test_uks_hessian_explicit_fd():
    """The explicit UKS XC Hessian against mixed finite differences of
    the quadrature energy with both spin densities frozen. The residual
    is the fixed-grid convention (grid-motion + weight classes), a few
    1e-4 at this grid; term bugs show up orders of magnitude larger."""
    geom = """
        0 2
        N  0.000  0.000  0.142
        H  0.000  0.802 -0.496
        H  0.000 -0.802 -0.496
        symmetry c1
        noreorient"""
    psi4.core.clean()
    psi4.set_options({"basis": "6-31G", "reference": "uks", "scf_type": "pk",
                      "dft_spherical_points": 590, "dft_radial_points": 99,
                      "e_convergence": 1e-9, "d_convergence": 1e-8,
                      "maxiter": 200})
    mol = psi4.geometry(geom)
    _, wfn = psi4.energy("TPSS", return_wfn=True, molecule=mol)
    Da, Db = wfn.Da().to_array(), wfn.Db().to_array()
    vpot = wfn.V_potential()
    vpot.set_D([wfn.Da(), wfn.Db()])
    Hx = vpot.compute_hessian().to_array()
    coords0 = mol.geometry().to_array()

    def exc_at(coords):
        m = psi4.geometry(geom)
        m.set_geometry(psi4.core.Matrix.from_array(coords))
        m.update_geometry()
        basis = psi4.core.BasisSet.build(m, "ORBITAL", "6-31G")
        sup = psi4.driver.dft.build_superfunctional("TPSS", False)[0]
        vp = psi4.core.VBase.build(basis, sup, "UV")
        vp.initialize()
        vp.set_D([_mat(Da), _mat(Db)])
        nbf = basis.nbf()
        vp.compute_V([psi4.core.Matrix(nbf, nbf), psi4.core.Matrix(nbf, nbf)])
        return vp.quadrature_values()["FUNCTIONAL"]

    h = 2e-3
    for (A, x, B, y) in [(0, 2, 0, 2), (0, 2, 1, 1)]:
        def E(sa, sb):
            c = coords0.copy()
            c[A, x] += sa * h
            c[B, y] += sb * h
            return exc_at(c)
        if (A, x) == (B, y):
            fd = (E(1, 0) - 2 * E(0, 0) + E(-1, 0)) / h**2
        else:
            fd = (E(1, 1) - E(1, -1) - E(-1, 1) + E(-1, -1)) / (4 * h**2)
        assert abs(Hx[3 * A + x][3 * B + y] - fd) < 2e-3


# ==========================================================================
# End-to-end DFT_GRID_RESPONSE coverage: with grid response on, the analytic
# XC gradient/Hessian become the exact derivatives of the computed energy.
# These exercise the full driver path (CPKS + nuclear + JK + XC), the grid-
# response term classes, and the analytic first/second quadrature-weight
# derivatives -- none of which the fixed-grid unit tests above touch.
# ==========================================================================

# C2v water / NH2, kept symmetric so the driver's finite-difference builds only
# the symmetry-unique displacements. The frame is fixed (noreorient/no_com), as
# grid response requires (the grid rides its parent atoms rigidly).
_WATER = """
    O  0.000  0.000  0.117
    H  0.000  0.755 -0.469
    H  0.000 -0.755 -0.469
    noreorient
    no_com"""

_NH2 = """
    0 2
    N  0.000  0.000  0.142
    H  0.000  0.802 -0.496
    H  0.000 -0.802 -0.496
    noreorient
    no_com"""


def _gr_opts(ref, response):
    # Atomic blocking + orientation off are required for the analytic weight
    # Jacobian; toggling `response` on the same grid isolates the grid-response
    # terms. `points 5` gives the driver a 5-point findif stencil, accurate
    # enough to resolve the ~1e-10 agreement (the default 3-point is not). The
    # grid is deliberately coarse: this is an analytic-vs-findif consistency
    # check on one and the same grid, so density costs rigor nothing.
    return {"basis": "6-31G", "reference": ref, "scf_type": "pk",
            "dft_spherical_points": 110, "dft_radial_points": 30,
            "e_convergence": 1e-10, "d_convergence": 1e-9, "maxiter": 200,
            "dft_block_scheme": "atomic", "dft_grid_orientation": False,
            "dft_grid_response": response, "points": 5}


@pytest.mark.parametrize("func", ["SVWN", "PBE", "TPSS"])  # LDA, GGA, meta-GGA
@pytest.mark.parametrize("ref,geom", [("rks", _WATER), ("uks", _NH2)])
def test_gradient_grid_response(func, ref, geom):
    """With DFT_GRID_RESPONSE on, the analytic XC gradient is the exact
    derivative of the energy: it matches the driver's 5-point finite-difference
    gradient (dertype=0) to the findif floor, whereas the fixed-grid gradient on
    the same grid is off by the grid-motion/weight convention (~1e-4). Run for
    an LDA, a GGA, and a meta-GGA functional, restricted and unrestricted, so
    every ansatz branch of the grid-motion/weight-Jacobian classes is driven."""
    psi4.core.clean()
    psi4.set_options(_gr_opts(ref, True))
    mol = psi4.geometry(geom)
    g_analytic = np.array(psi4.gradient(func, dertype=1, molecule=mol))

    psi4.core.clean()
    psi4.set_options(_gr_opts(ref, True))
    g_findif = np.array(psi4.gradient(func, dertype=0, molecule=mol))
    assert np.max(np.abs(g_analytic - g_findif)) < 1e-8      # grid-response gradient is exact

    psi4.core.clean()
    psi4.set_options(_gr_opts(ref, False))
    g_fixed = np.array(psi4.gradient(func, dertype=1, molecule=mol))
    assert np.max(np.abs(g_fixed - g_findif)) > 1e-5         # fixed-grid gradient is not


@pytest.mark.d2ints
@pytest.mark.parametrize("func", ["SVWN", "PBE", "TPSS", "B3LYP", "CAM-B3LYP"])  # LDA, GGA, meta-GGA, hybrids
@pytest.mark.parametrize("ref,geom", [("rks", _WATER), ("uks", _NH2)])
def test_hessian_grid_response(func, ref, geom):
    """End-to-end analytic Hessian (dertype=2) through the full driver
    (CPKS + nuclear + JK + XC) with grid response on, against the driver's
    5-point finite difference of the analytic gradients (dertype=1). Exercises
    the Hessian grid-response classes, including the second weight derivatives,
    over the whole matrix. Run for an LDA, a GGA, and a meta-GGA functional,
    restricted and unrestricted, to drive every ansatz branch of the newly
    enabled GGA/meta-GGA analytic Hessians and their grid-response terms, and
    for global and range-separated hybrids to combine them with exact exchange."""
    psi4.core.clean()
    psi4.set_options(_gr_opts(ref, True))
    mol = psi4.geometry(geom)
    H_analytic = np.array(psi4.hessian(func, dertype=2, molecule=mol))
    assert np.allclose(H_analytic, H_analytic.T, atol=1e-8)

    psi4.core.clean()
    psi4.set_options(_gr_opts(ref, True))
    H_findif = np.array(psi4.hessian(func, dertype=1, molecule=mol))
    assert np.max(np.abs(H_analytic - H_findif)) < 1e-6


@pytest.mark.d2ints
@pytest.mark.parametrize("scf_type", ["mem_df", "disk_df"])
@pytest.mark.parametrize("ref,geom", [("rks", _WATER), ("uks", _NH2)])
def test_hessian_range_separated_df(scf_type, ref, geom):
    """Analytic Hessian of a range-separated hybrid with density fitting, where the
    long-range exchange has mixed Coulomb and erf three-index integrals. The
    tolerance is looser than with exact integrals, since the DF response code
    does not treat the left and right orbitals of long-range exchange alike."""
    hessians = []
    for dertype in (2, 1):
        psi4.core.clean()
        psi4.set_options({**_gr_opts(ref, True), "scf_type": scf_type})
        mol = psi4.geometry(geom)
        hessians.append(np.array(psi4.hessian("CAM-B3LYP", dertype=dertype, molecule=mol)))
    assert np.max(np.abs(hessians[0] - hessians[1])) < 1e-5


# Distorted water and NH2 placed off every symmetry plane, so that every
# Cartesian component of the weight Jacobian is nonzero.
_WATER_C1 = """
    O   0.031  -0.042   0.117
    H   0.212   0.781  -0.402
    H  -0.153  -0.699  -0.571
    symmetry c1
    noreorient
    no_com"""

_NH2_C1 = """
    0 2
    N   0.027   0.035   0.142
    H   0.240   0.812  -0.461
    H  -0.183  -0.744  -0.562
    symmetry c1
    noreorient
    no_com"""


def _cartesian_fd_gradient(func, geom, opts, h=0.005):
    """5-point finite-difference gradient over every Cartesian coordinate.

    The driver's findif (dertype=0) projects out rotations. With
    DFT_GRID_ORIENTATION false the atomic grids do not rotate with the
    molecule, so the energy is not rotationally invariant and its exact
    gradient carries a torque, which only a full Cartesian difference keeps."""
    mol = psi4.geometry(geom)
    x0 = mol.geometry().to_array()
    grad = np.zeros_like(x0)
    for a in range(x0.shape[0]):
        for d in range(3):
            energies = []
            for k in (-2, -1, 1, 2):
                x = x0.copy()
                x[a, d] += k * h
                psi4.core.clean()
                psi4.set_options(opts)
                m = psi4.geometry(geom)
                m.set_geometry(psi4.core.Matrix.from_array(x))
                m.update_geometry()
                energies.append(psi4.energy(func, molecule=m))
            grad[a, d] = (energies[0] - 8 * energies[1] + 8 * energies[2] - energies[3]) / (12 * h)
    return grad


@pytest.mark.parametrize("scheme", ["NAIVE", "BECKE", "TREUTLER", "STRATMANN", "SBECKE"])
@pytest.mark.parametrize("ref,geom", [("rks", _WATER_C1), ("uks", _NH2_C1)])
def test_gradient_grid_response_nuclear_schemes(scheme, ref, geom):
    """Every nuclear partitioning scheme has its own branch in the analytic
    weight Jacobian (computeNuclearWeightGradient). Check each one on a
    geometry without symmetry, in two ways: the total gradient carries no net
    force once the quadrature response is included (translational invariance,
    which the fixed-grid gradient breaks), and it matches a 5-point Cartesian
    finite-difference gradient, including the torque that the grid's fixed
    orientation gives the energy."""
    opts = {**_gr_opts(ref, True), "dft_nuclear_scheme": scheme,
            "e_convergence": 1e-11, "d_convergence": 1e-10}

    psi4.core.clean()
    psi4.set_options(opts)
    mol = psi4.geometry(geom)
    g_analytic = np.array(psi4.gradient("PBE", dertype=1, molecule=mol))
    assert np.max(np.abs(g_analytic.sum(axis=0))) < 1e-9     # no net force

    psi4.core.clean()
    psi4.set_options({**opts, "dft_grid_response": False})
    g_fixed = np.array(psi4.gradient("PBE", dertype=1, molecule=mol))
    assert np.max(np.abs(g_fixed.sum(axis=0))) > 1e-7        # the fixed-grid gradient has one

    g_fd = _cartesian_fd_gradient("PBE", geom, opts)
    assert np.max(np.abs(g_analytic - g_fd)) < 1e-8


@pytest.mark.parametrize("bad", [{"dft_block_scheme": "octree"}, {"dft_grid_orientation": True}])
def test_grid_response_requires_atomic_unoriented_grid(bad):
    """DFT_GRID_RESPONSE with a blocking scheme other than ATOMIC, or with the
    grid rotated into the standard orientation, is rejected up front with an
    error that reaches Python."""
    psi4.core.clean()
    psi4.set_options({**_gr_opts("rks", True), **bad})
    mol = psi4.geometry(_WATER)
    with pytest.raises(Exception, match="DFT_GRID_RESPONSE requires"):
        psi4.gradient("PBE", dertype=1, molecule=mol)
