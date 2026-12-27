include(TestingMacros)

if(ENABLE_Einsums)
    add_regression_test(mp2f12-extern1 "psi;f12;extern")
endif()
