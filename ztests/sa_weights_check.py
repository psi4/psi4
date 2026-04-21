"""Sanity check for REKS_SA_WEIGHTS option.

Run three REKS(4,4) 4SA (include_hs) calculations on the same H4 chain:
  (1) default  -- no REKS_SA_WEIGHTS (equal distribution via REKS[6]=0.25)
  (2) explicit equal weights [0.25, 0.25, 0.25, 0.25]
  (3) custom weights [0.2, 0.2, 0.2, 0.4]

Expected:
  (1) == (2) to SCF tolerance (override path produces identical result)
  (3) != (2) (different SCF target -> different converged energy)
"""

import psi4

psi4.core.set_output_file("sa_weights_check.out", False)

MOL = """
0 1
H  0.0 0.0 0.0
H  0.0 0.0 2.0
H  0.0 0.0 4.0
H  0.0 0.0 6.0
symmetry c1
"""

COMMON = {
    "reference": "reks",
    "basis": "cc-pvdz",
    "scf_type": "pk",
    "df_scf_guess": False,
    "dft_grid_name": "SG1",
    "diis": False,
    "scf_initial_accelerator": "NONE",
    "soscf": False,
    "damping_percentage": 0,
    "maxiter": 300,
    "e_convergence": 1e-8,
    "d_convergence": 1e-6,
    "reks": [4, 4, 0, 4, 18, 2, 0.25, 0],  # 4SA include_hs
    "level_shift": 0.6,
    "level_shift_cutoff": 0.0,
    "reks_debug_fon": False,
    "reks_gvb_diis": False,
    "reks_use_trah": True,
    "reks_debug": 0,
}


def run_case(tag, extra):
    psi4.geometry(MOL)
    psi4.set_options({**COMMON, **extra})
    E, wfn = psi4.energy("bhhlyp", return_wfn=True)
    psi4.core.clean()
    return E, wfn


# (1) Default: REKS[6]=0.25 implicit equal distribution
E1, w1 = run_case("default",        {})
# (2) Explicit equal weights via REKS_SA_WEIGHTS
E2, w2 = run_case("explicit_equal", {"reks_sa_weights": [0.25, 0.25, 0.25, 0.25]})
# (3) Custom weights [0.2, 0.2, 0.2, 0.4]
E3, w3 = run_case("custom",         {"reks_sa_weights": [0.2, 0.2, 0.2, 0.4]})

print()
print("=" * 78)
print("REKS(4,4) 4SA include_hs  --  H4 chain R=2.0 Bohr  --  bhhlyp / cc-pvdz")
print("=" * 78)
print(f"(1) default       E_sa = {E1:.10f}")
print(f"(2) explicit [0.25]*4 E_sa = {E2:.10f}")
print(f"(3) custom  [0.2,0.2,0.2,0.4] E_sa = {E3:.10f}")
print()
print(f"|E1 - E2| = {abs(E1 - E2):.3e}  (expect ~0 -- override path matches default)")
print(f"|E2 - E3| = {abs(E2 - E3):.3e}  (expect > 0 -- custom weights shift SCF target)")
print(f"E3 - E2   = {E3 - E2:+.6f} Ha")
print()
for tag, wfn in [("(1)", w1), ("(2)", w2), ("(3)", w3)]:
    if "REKS SA_WEIGHTS" in wfn.array_variables():
        saw = wfn.array_variable("REKS SA_WEIGHTS")
        vals = [saw.get(0, i) for i in range(saw.cols())]
        print(f"{tag} REKS SA_WEIGHTS variable: {vals}")
    else:
        print(f"{tag} REKS SA_WEIGHTS variable: <absent> (default path, expected)")
