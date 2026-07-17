include(TestingMacros)

add_regression_test(reks-hf_h2_2sa_3si_sigrad1 "psi;reks;noc1")

# Broken test: skipped by default. To enable, drop this line.
set_tests_properties(reks-hf_h2_2sa_3si_sigrad1 PROPERTIES DISABLED TRUE)
