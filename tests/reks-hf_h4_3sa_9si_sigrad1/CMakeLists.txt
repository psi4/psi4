include(TestingMacros)

add_regression_test(reks-hf_h4_3sa_9si_sigrad1 "psi;reks;noc1")

# Broken test: skipped by default. To enable, drop this line.
set_tests_properties(reks-hf_h4_3sa_9si_sigrad1 PROPERTIES DISABLED TRUE)
