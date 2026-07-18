include(TestingMacros)

add_regression_test(reks-guess-reorder "psi;reks;noc1")

# Runs the REKS DIIS self-checks in-process; APPEND keeps the macro's PYTHONPATH.
set_property(TEST reks-guess-reorder APPEND PROPERTY ENVIRONMENT "REKS_DIIS_ADAPTER_SELFCHECK=1")
