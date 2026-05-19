"""REKS validation suite configuration.

Add a new molecule  -> append to MOLECULES.
Add a new variant   -> append to VARIANTS (key used in MOLECULES["..."]["variants"]).
Tighten/loosen tol  -> ATOL_E.

Each test case is one (molecule, scan_group, variant) triple. A scan group is
a list of R values along the same dissociation coordinate; within each group
the suite verifies that orbital-read guess between neighbouring points
reproduces the cold (SAD-guess) energy.
"""

# ---- shared SCF options (every calculation) -----------------------------
BASE_OPTS = {
    "basis": "6-31g(d)",
    "scf_type": "pk",
    "reference": "reks",
    "df_scf_guess": False,
    "maxiter": 150,
    "e_convergence": 8,
    "d_convergence": 6,
    "dft_grid_name": "SG1",
    "scf_initial_accelerator": "NONE",
    "scf_initial_start_diis_transition": 0.1,
    "scf_initial_finish_diis_transition": 1e-4,
    "diis": False,
    "diis_start": 1,
    "diis_max_vecs": 10,
    "diis_rms_error": True,
    "soscf": False,
    "soscf_start_convergence": 1e-2,
    "damping_percentage": 0.0,
    "reks_localization": "none",
    "level_shift_cutoff": 0.0,
    "reks_debug": 1,
    "fail_on_maxiter": False,
}

# ---- per-calc REKS knobs (merged on top of BASE_OPTS) -------------------
PER_CALC_OPTS = {
    "level_shift": 0.6,
    "level_shift_adapt": True,
    "reks_use_trah": True,
    "reks_gvb_diis": False,
    "guess": "SAD",
}

FUNCTIONAL = "bhhlyp"

# Energy comparison tolerance. e_convergence = 1e-8, leave one decade slack.
ATOL_E = 1e-7
# FON comparison tolerance. d_convergence = 1e-6, FONs are bounded in [0, 2]
# and converge a touch slower than energy, so 1e-5 is safe.
ATOL_FON = 1e-5
# Per-state observables (natural occupations, permanent / transition dipoles,
# oscillator strengths). All are linear functionals of the density matrix and
# track its precision (~1e-6); 1e-5 leaves a safe margin.
ATOL_OBS = 1e-5
# SI overlap matrix elements (dimensionless, ~exact for S=I; for S!=I they
# come from microstate inner products and converge tighter than energy).
ATOL_S = 1e-9
# Penalty-state filter: a state is treated as non-physical if any natural
# occupation lies outside [-PENALTY_TOL, 2 + PENALTY_TOL]. Rank-deficient
# generalized eigenproblems (S != I) produce |occ| up to ~1e9 for spurious
# eigenvectors -- skip them to keep regression noise out of the suite.
PENALTY_TOL = 0.05

# ---- variants -----------------------------------------------------------
# Format of "reks": [n_act_e, n_act_o, scheme, n_SA, n_SI, _, weight, spin].
# weights length matches n_SA (last entry is HS when n_SA = n_singlets+1).
VARIANTS = {
    "2sa_3si": {
        "reks": [2, 2, 0, 2, 3, 2, 0.5, 0],
        "reks_sa_weights": [0.5, 0.5],
    },
    "3sa_3si": {
        "reks": [2, 2, 0, 3, 3, 2, 1.0 / 3.0, 0],
        "reks_sa_weights": [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        "sa_reks_extra": [[1, 1, 0, 0]],
    },
    "3sa_9si": {
        "reks": [4, 4, 0, 3, 9, 2, 1.0 / 3, 0],
        "reks_sa_weights": [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        "reks_m_fon": 1.99999999,
    },
    "3sa_18si": {
        "reks": [4, 4, 0, 3, 18, 2, 1.0 / 3, 0],
        "reks_sa_weights": [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        "reks_m_fon": 1.99999999,
    },
    "4sa_9si": {
        "reks": [4, 4, 0, 4, 9, 2, 0.25, 0],
        "reks_sa_weights": [0.25, 0.25, 0.25, 0.25],
        "reks_m_fon": 1.99999999,
        "sa_reks_extra": [[1, 1, 1, 1, 0, 0, 0, 0]],
    },
    "4sa_18si": {
        "reks": [4, 4, 0, 4, 18, 2, 0.25, 0],
        "reks_sa_weights": [0.25, 0.25, 0.25, 0.25],
        "reks_m_fon": 1.99999999,
        "sa_reks_extra": [[1, 1, 1, 1, 0, 0, 0, 0]],
    },
    "4sa_27si": {
        "reks": [6, 6, 0, 4, 27, 2, 0.25, 0],
        "reks_sa_weights": [0.25, 0.25, 0.25, 0.25],
        "reks_m_fon": 1.99999999,
    },
    "5sa_27si": {
        "reks": [6, 6, 0, 5, 27, 2, 0.2, 0],
        "reks_sa_weights": [0.2, 0.2, 0.2, 0.2, 0.2],
        "reks_m_fon": 1.99999999,
        "sa_reks_extra": [[1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0]],
    },
    # REKS(4,4) 18si run with a 9-state SI subset that matches the legacy
    # 9si module exactly. Indices map 18si -> 9si:
    #   K = 0  PPS1, 1 OSS1, 2 OSS2  (SA configs, identical in both)
    #   K = 4  OSS3, 5 OSS4, 6 DES1, 7 DES2  (9si K=3..6)
    #   K = 16 DOSS_SPS1_0, 17 DOSS_SPS1_1   (9si K=7..8)
    # PPS2 (18si K=3) and the high-DES / OSS_DES / DDES rows (K=8..15) are
    # skipped. Reference SI energies must match the corresponding
    # h4_g3_3sa_9si reference within 1e-10.
    "3sa_18si_subset_9like": {
        "reks": [4, 4, 0, 3, 18, 2, 1.0 / 3, 0],
        "reks_sa_weights": [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        "reks_m_fon": 1.99999999,
        "reks_si_config_indices": [0, 1, 2, 4, 5, 6, 7, 16, 17],
    },
}

# ---- debug profile ------------------------------------------------------
# Set DEBUG_PROFILE = None for full production suite. When non-None,
# `python test.py debug` runs ONLY the configured slice. Edit this dict
# in place to focus a session on one specific solver / mode comparison.
#
# Profile fields (all optional):
#   molecules     explicit list of molecule names from MOLECULES dict (e.g.
#                 ["h2-debug", "h4-debug"]). Includes only entries whose
#                 molecule is in the list. None / missing = no filter.
#   variants      explicit list of variant names from VARIANTS dict (e.g.
#                 ["2sa_3si", "3sa_9si"]). Includes only (mol, group,
#                 variant) entries whose variant is in the list. molecules
#                 and variants are independent AND-filters.
#   modes         subset of ["cold", "read"] (default both).
#   solver_packs  list of (pack_name, opts_override). Each test is expanded
#                 into one instance per pack with name "{test}__{pack}".
#                 Two semantics, decided implicitly by length:
#                   - >=2 packs: results are compared pairwise (pack[0] is
#                                the baseline; all others diffed against
#                                it). Used for "TRAH vs GVB-DIIS"-style
#                                cross-solver drift detection. No reference
#                                file is consulted.
#                   - 0 or 1 pack: each instance is compared to its entry
#                                  in reference_debug.json (mirror of
#                                  production mode but limited to the
#                                  profile slice).
#   compare_only  list of section keys (E_sa / n_iter / E_si / fon / dft_e
#                 / H_si / S_si / nat_occ / mu_perm / mu_trans / f_osc)
#                 that are validated. All others are
#                 stored in the result file but ignored on diff. Use to
#                 filter out downstream noise (dipoles / oscillator
#                 strengths) when iterating on the SCF solver. Default:
#                 None means everything compared.
DEBUG_PROFILE = {
    "molecules": ["h2-debug", "h4-debug", "h6-debug"],
    "variants": ["2sa_3si", "3sa_18si", "4sa_27si"],
    "modes": ["cold", "read"],
    "solver_packs": [
        ("trah", {"reks_use_trah": True, "reks_gvb_diis": False}),
        ("gvb_diis", {"reks_use_trah": False, "reks_gvb_diis": True}),
    ],
    "compare_only": ["E_sa", "n_iter", "fon", "E_si"],
}


# ---- molecules ----------------------------------------------------------
MOLECULES = {
    "h2-debug": {
        "n_atoms": 2,
        "groups": [
            [1.60, 1.65],
        ],
        "variants": [
            "2sa_3si",
        ],
    },
    "h4-debug": {
        "n_atoms": 4,
        "groups": [
            [2.25, 2.30, 2.35, 2.40, 2.45],
        ],
        "variants": ["3sa_18si"],
    },
    "h6-debug": {
        "n_atoms": 6,
        "groups": [
            [2.30, 2.35, 2.40, 2.45, 2.50],
        ],
        "variants": ["4sa_27si"],
    },
    "h2": {
        "n_atoms": 2,
        "groups": [
            [0.80, 0.85],
            [1.60, 1.65],
            [4.50, 4.55],
        ],
        "variants": ["2sa_3si", "3sa_3si"],
    },
    "h4": {
        "n_atoms": 4,
        "groups": [
            [1.00, 1.05],
            [1.60, 1.65],
            [2.30, 2.35, 2.40, 2.45],
            [2.90, 2.95],
            [4.50, 4.55],
        ],
        "variants": ["3sa_9si", "3sa_18si", "4sa_9si", "4sa_18si"],
    },
    # Focused entry that exercises REKS_SI_CONFIG_INDICES: 18si module run at
    # the h4 g3 geometry with a 9-state SI subset. Reference must match
    # h4_g3_3sa_9si to <=1e-10.
    "h4-subset": {
        "n_atoms": 4,
        "groups": [
            [2.90, 2.95],
        ],
        "variants": ["3sa_18si_subset_9like"],
    },
    "h6": {
        "n_atoms": 6,
        "groups": [
            [1.00, 1.05],
            [1.60, 1.65, 1.70, 1.75, 1.80],
        ],
        "variants": ["4sa_27si", "5sa_27si"],
    },
}


# ---- axis tests ---------------------------------------------------------
# Cross-cut a small representative subset of the production grid with
# overrides on a single SCF/solver knob. Goal: catch regressions in JK
# builders (scf_type) and the GVB-DIIS path that the main grid (PK + TRAH)
# does not exercise. Each anchor must already exist in MOLECULES; AXIS_PACKS
# entries are merged on top of (BASE_OPTS + PER_CALC_OPTS + VARIANT).
#
# Final test name = f"{mol}_g{group_idx}_{variant}_{suffix}".
AXIS_ANCHORS = [
    # (mol_name, group_idx, variant_name)
    ("h2", 1, "2sa_3si"),     # smallest: 2-electron / 4-microstate, fastest
    ("h4", 1, "3sa_18si"),    # 18si + m-FON, full SA+SI machinery
]
AXIS_PACKS = [
    # (suffix, opts_override). PK + TRAH is already the production baseline.
    ("scfdf",     {"scf_type": "df"}),
    ("scfdirect", {"scf_type": "direct"}),
    ("scfcd",     {"scf_type": "cd"}),
    ("scfmemdf",  {"scf_type": "mem_df"}),
    ("scfooc",    {"scf_type": "out_of_core"}),
    ("gvbdiis",   {"reks_use_trah": False, "reks_gvb_diis": True}),
]


# ---- HF cross-solver smoke tests ----------------------------------------
# Pure-HF (no XC, no DFT grid) sweep across orbital solvers at one stretched
# geometry per active space. Catches HF-specific divergence (no XC damping,
# sharper Fock surface) that production bhhlyp grid cannot see.
#
# Each row: (mol, variant, R_list, solvers). The solvers list selects which
# HF_SOLVER_PACKS are emitted for that row; combos that do not converge are
# left out explicitly (see comments).
HF_FUNCTIONAL = "hf"
HF_SOLVER_PACKS = {
    "trah":        {"reks_use_trah": True,  "reks_gvb_diis": False},
    "gvbdiis_cfm": {"reks_use_trah": False, "reks_gvb_diis": True,
                    "reks_diis_formulation": "CFM"},
    "gvbdiis_orb": {"reks_use_trah": False, "reks_gvb_diis": True,
                    "reks_diis_formulation": "ORBITAL"},
}
# ---- HF + (screening, JK builder) cells ---------------------------------
# One cell = one (suffix, override) pair, emitted as its own test.
#   - DENSITY screening: DIRECT and DFDIRJ+LINK (the two builders that
#     accept density screening AND build a K matrix; DFDIRJ alone has no K
#     and rejects HF). Compatibility list: psi4/src/psi4/libfock/jk.cc:84-109.
#   - PK / DF builders: kept under default CSAM screening to exercise
#     HF on the two most common JK paths (mirrors AXIS_PACKS but for HF).
HF_SCREEN_CELLS = [
    ("density_direct",      {"scf_type": "direct",      "screening": "density"}),
    ("density_dfdirj_link", {"scf_type": "dfdirj+link", "screening": "density"}),
    ("csam_pk",             {"scf_type": "pk",          "screening": "csam"}),
    ("csam_df",             {"scf_type": "df",          "screening": "csam"}),
]
HF_SCREEN_TESTS = [
    ("h2", "2sa_3si",  [1.6]),
    ("h4", "3sa_18si", [1.6]),
]


HF_TESTS = [
    ("h2", "2sa_3si",  [1.6], ["trah", "gvbdiis_cfm", "gvbdiis_orb"]),
    ("h4", "3sa_9si",  [1.6], ["trah", "gvbdiis_cfm", "gvbdiis_orb"]),
    ("h4", "3sa_18si", [1.6], ["trah", "gvbdiis_cfm", "gvbdiis_orb"]),
    # REKS(6,6) HF: chosen R=2.0 -- only geometry in [1.0, 2.5] where all
    # three solvers converge in <=30 iter (TRAH=29, CFM=24, ORB=25 at
    # E=-2.56987191 Ha). Other geometries fail at least one solver:
    #   R=1.0: TRAH=27, CFM=25, ORB no-conv (60+)
    #   R=1.6: TRAH=26, CFM=43, ORB no-conv (multi-basin ratchet to 800+)
    #   R=1.8: TRAH=24, CFM no-conv, ORB=27
    #   R=2.2: CFM=20 but TRAH=57, ORB=54
    # ORB on REKS(6,6) HF is the limiting solver: equilibrium band
    # R in [1.0, 1.5] is its dead zone (frozen-DIIS or basin-ratchet).
    ("h6", "4sa_27si", [2.0], ["trah", "gvbdiis_cfm", "gvbdiis_orb"]),
]


def iter_tests(profile=None):
    """Enumerate (test_name, mol, n_atoms, group_idx, R_values, variant, opts, functional).

    profile=None              -> production grid (full MOLECULES x VARIANTS) +
                                 AXIS_ANCHORS x AXIS_PACKS suffix sweep +
                                 HF_TESTS x HF_SOLVER_PACKS smoke set +
                                 HF_SCREEN_TESTS x HF_SCREEN_BUILDERS sweep.
    profile=DEBUG_PROFILE     -> regex-filtered, R-truncated, pack-expanded slice
                                 (axis / HF tests are NOT included).

    `functional` is per-entry. Default = production FUNCTIONAL ('bhhlyp');
    HF_TESTS / HF_SCREEN_TESTS entries override to HF_FUNCTIONAL ('hf').
    """
    base = []
    for mol_name, mol in MOLECULES.items():
        for g_idx, R_list in enumerate(mol["groups"]):
            for variant in mol["variants"]:
                test_name = f"{mol_name}_g{g_idx}_{variant}"
                opts = {**BASE_OPTS, **PER_CALC_OPTS, **VARIANTS[variant]}
                base.append(
                    (
                        test_name,
                        mol_name,
                        mol["n_atoms"],
                        g_idx,
                        list(R_list),
                        variant,
                        opts,
                        FUNCTIONAL,
                    )
                )

    # Axis sweep: append after the main grid. Only emitted in production mode
    # (profile is None) so DEBUG_PROFILE stays solver-pack-driven.
    axis = []
    if profile is None:
        for mol_name, g_idx, variant in AXIS_ANCHORS:
            mol = MOLECULES[mol_name]
            R_list = mol["groups"][g_idx]
            base_opts = {**BASE_OPTS, **PER_CALC_OPTS, **VARIANTS[variant]}
            for suffix, override in AXIS_PACKS:
                test_name = f"{mol_name}_g{g_idx}_{variant}_{suffix}"
                axis.append(
                    (
                        test_name,
                        mol_name,
                        mol["n_atoms"],
                        g_idx,
                        list(R_list),
                        variant,
                        {**base_opts, **override},
                        FUNCTIONAL,
                    )
                )

    # HF smoke sweep: pure HF, no XC, single-R per (mol, variant), per-row
    # subset of orbital solvers (TRAH / GVB-DIIS-CFM / GVB-DIIS-ORB).
    # Production-only.
    hf = []
    if profile is None:
        for mol_name, variant, R_list, solver_keys in HF_TESTS:
            mol = MOLECULES[mol_name]
            base_opts = {**BASE_OPTS, **PER_CALC_OPTS, **VARIANTS[variant]}
            for suffix in solver_keys:
                override = HF_SOLVER_PACKS[suffix]
                test_name = f"hf_{mol_name}_{variant}_{suffix}"
                hf.append(
                    (
                        test_name,
                        mol_name,
                        mol["n_atoms"],
                        0,
                        list(R_list),
                        variant,
                        {**base_opts, **override},
                        HF_FUNCTIONAL,
                    )
                )

    # HF + (screening, JK builder) cells: DENSITY+DIRECT and CSAM+{PK,DF}.
    # Production-only (skipped for DEBUG_PROFILE).
    hf_screen = []
    if profile is None:
        for mol_name, variant, R_list in HF_SCREEN_TESTS:
            mol = MOLECULES[mol_name]
            base_opts = {**BASE_OPTS, **PER_CALC_OPTS, **VARIANTS[variant]}
            for suffix, override in HF_SCREEN_CELLS:
                test_name = f"hf_{mol_name}_{variant}_{suffix}"
                hf_screen.append(
                    (
                        test_name,
                        mol_name,
                        mol["n_atoms"],
                        0,
                        list(R_list),
                        variant,
                        {**base_opts, **override},
                        HF_FUNCTIONAL,
                    )
                )

    if profile is None:
        yield from base
        yield from axis
        yield from hf
        yield from hf_screen
        return

    keep_variants = set(profile["variants"]) if profile.get("variants") else None
    keep_molecules = set(profile["molecules"]) if profile.get("molecules") else None
    packs = profile.get("solver_packs") or [("", {})]

    for entry in base:
        name, mol, na, g, R, variant, opts, func = entry
        if keep_variants is not None and variant not in keep_variants:
            continue
        if keep_molecules is not None and mol not in keep_molecules:
            continue
        for pack_name, pack_opts in packs:
            full_name = f"{name}__{pack_name}" if pack_name else name
            full_opts = {**opts, **pack_opts}
            yield (full_name, mol, na, g, R, variant, full_opts, func)
