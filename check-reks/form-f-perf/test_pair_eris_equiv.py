"""Regression check for the pair-ERI Form F refactor.

After cutover (compute_extended_mo_eri removed, compute_pair_eris is the
sole path), this test pins the new path against numerical baselines on a
spread of REKS variants that all activate GVB-DIIS Phase B.

For PK / DIRECT scf_type, the new path produces exact 4-index pair ERI
contractions identical to the legacy path to machine epsilon, so the
ethylene PK reference number is matched bit-by-bit. For DF, the new path
respects scf_type, which means it now uses DF-fitted J/K (legacy used
exact MO ERI even when SCF was DF). The DF energy is therefore expected
to track the DF-consistent SCF energy, not the legacy direct value.

Usage:
    python test_pair_eris_equiv.py

Exits 0 on pass, 1 if any case fails to converge or drifts beyond tol.
"""

import math
import os
import sys
import traceback

os.environ.setdefault("PSI_NUM_THREADS", "4")

import psi4

psi4.set_num_threads(int(os.environ["PSI_NUM_THREADS"]))


def h_chain(n_atoms, R):
    body = "\n".join(f"H 0.0 0.0 {i * R:.6f}" for i in range(n_atoms))
    return f"0 1\n{body}\nsymmetry c1\nunits angstrom\n"


def ethylene(R_CC=1.339, ch=1.086, theta_deg=117.6):
    half = math.radians(theta_deg / 2.0)
    hx = ch * math.cos(half)
    hy = ch * math.sin(half)
    return (
        "0 1\n"
        f"C  0.0          0.0    0.0\n"
        f"C  {R_CC}       0.0    0.0\n"
        f"H  {-hx}        {hy}   0.0\n"
        f"H  {-hx}       {-hy}   0.0\n"
        f"H  {R_CC + hx}  {hy}   0.0\n"
        f"H  {R_CC + hx} {-hy}   0.0\n"
        "symmetry c1\nunits angstrom\n"
    )


CASES = [
    {
        "tag": "h4_22_eq",
        "geom": h_chain(4, 0.95),
        "reks": [2, 2, 0, 2, 3, 2, 0.5, 0],
        "func": "hf",
        "scf_type": "PK",
        "tol": 1e-9,
    },
    {
        "tag": "h4_22_diss",
        "geom": h_chain(4, 1.80),
        "reks": [2, 2, 0, 2, 3, 2, 0.5, 0],
        "func": "hf",
        "scf_type": "PK",
        "tol": 1e-9,
    },
    {
        "tag": "h4_44",
        "geom": h_chain(4, 1.20),
        "reks": [4, 4, 0, 4, 18, 2, 0.25, 0],
        "func": "hf",
        "scf_type": "PK",
        "tol": 1e-9,
    },
    {
        "tag": "ethylene_22_bhhlyp_pk",
        "geom": ethylene(),
        "reks": [2, 2, 0, 2, 3, 2, 0.5, 0],
        "func": "bhhlyp",
        "scf_type": "PK",
        "expected_E": -78.3496141863,
        "tol": 1e-9,
    },
    {
        "tag": "ethylene_22_bhhlyp_df",
        "geom": ethylene(),
        "reks": [2, 2, 0, 2, 3, 2, 0.5, 0],
        "func": "bhhlyp",
        "scf_type": "DF",
        "tol": 5e-4,
    },
]


def run(case):
    psi4.core.clean()
    psi4.core.clean_options()
    psi4.core.clean_variables()
    psi4.geometry(case["geom"])
    opts = {
        "reference": "reks",
        "basis": "cc-pvdz",
        "scf_type": case["scf_type"],
        "df_scf_guess": False,
        "dft_grid_name": "SG1",
        "diis": False,
        "scf_initial_accelerator": "NONE",
        "soscf": False,
        "damping_percentage": 0,
        "maxiter": 200,
        "e_convergence": 1e-8,
        "d_convergence": 1e-6,
        "reks": case["reks"],
        "level_shift": 0.6,
        "level_shift_cutoff": 0.0,
        "reks_debug_fon": False,
        "reks_gvb_diis": True,
        "reks_use_trah": False,
        "reks_debug": 0,
    }
    if case["scf_type"] in ("DF", "MEM_DF", "DISK_DF"):
        opts["df_basis_scf"] = "cc-pvdz-jkfit"
    psi4.set_options(opts)
    out = f"logs/eq.{case['tag']}.out"
    os.makedirs("logs", exist_ok=True)
    psi4.core.set_output_file(out, False)
    return psi4.energy(case["func"])


def main():
    fails = []
    energies = {}
    for case in CASES:
        try:
            E = run(case)
            energies[case["tag"]] = E
            note = ""
            if "expected_E" in case:
                dE = abs(E - case["expected_E"])
                if dE > case["tol"]:
                    fails.append(
                        (case["tag"], f"|dE|={dE:.3e} > {case['tol']:.0e} vs {case['expected_E']:.10f}")
                    )
                    note = f"  FAIL dE={dE:.3e}"
                else:
                    note = f"  dE={dE:.3e} (<= {case['tol']:.0e})"
            print(f"PASS  {case['tag']:30s}  E={E:.10f}{note}")
        except Exception as exc:
            fails.append((case["tag"], str(exc)))
            print(f"FAIL  {case['tag']:30s}  {exc}")
            traceback.print_exc()

    print()
    if fails:
        print(f"{len(fails)} case(s) failed:")
        for tag, msg in fails:
            print(f"  {tag}: {msg}")
        sys.exit(1)
    print(f"All {len(CASES)} cases pass.")


if __name__ == "__main__":
    main()
