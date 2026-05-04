include(TestingMacros)

add_regression_test(reks-h6-debug_g0_4sa_27si "psi;reks;noc1;long")

# Heavy test: skipped by default. To enable, drop this line.
set_tests_properties(reks-h6-debug_g0_4sa_27si PROPERTIES DISABLED TRUE)
