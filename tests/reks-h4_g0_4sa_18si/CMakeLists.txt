include(TestingMacros)

add_regression_test(reks-h4_g0_4sa_18si "psi;reks;noc1")

# Broken test: skipped by default. To enable, drop this line.
set_tests_properties(reks-h4_g0_4sa_18si PROPERTIES DISABLED TRUE)
