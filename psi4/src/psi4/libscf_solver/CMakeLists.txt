list(APPEND sources
  cuhf.cc
  frac.cc
  hf.cc
  mom.cc
  reks.cc
  reks22_scheme0_spin0_2sa_2si_postscf.cc
  reks22_scheme0_spin0_2sa_2si_scf.cc
  reks22_scheme0_spin0_2sa_3si_postscf.cc
  reks22_scheme0_spin0_2sa_3si_scf.cc
  reks22_scheme0_spin0_3sa_3si_postscf.cc
  reks22_scheme0_spin0_3sa_3si_scf.cc
  reks23_scheme0_spin0_4sa_6si_postscf.cc
  reks23_scheme0_spin0_4sa_6si_scf.cc
  reks33_scheme0_spin1_2_2sa_3si_postscf.cc
  reks33_scheme0_spin1_2_2sa_3si_scf.cc
  reks44_scheme0_spin0_3sa_9si_postscf.cc
  reks44_scheme0_spin0_3sa_9si_scf.cc
  reks44_scheme0_spin0_3sa_18si_postscf.cc
  reks44_scheme0_spin0_3sa_18si_scf.cc
  reks44_scheme0_spin0_4sa_9si_postscf.cc
  reks44_scheme0_spin0_4sa_9si_scf.cc
  reks44_scheme0_spin0_4sa_18si_postscf.cc
  reks44_scheme0_spin0_4sa_18si_scf.cc
  reks44_scheme1_spin0_3sa_9si_postscf.cc
  reks44_scheme1_spin0_3sa_9si_scf.cc
  reks44_scheme1_spin0_3sa_18si_postscf.cc
  reks44_scheme1_spin0_3sa_18si_scf.cc
  reks44_scheme1_spin0_4sa_9si_postscf.cc
  reks44_scheme1_spin0_4sa_9si_scf.cc
  reks44_scheme1_spin0_4sa_18si_postscf.cc
  reks44_scheme1_spin0_4sa_18si_scf.cc
  reks66_scheme0_spin0_4sa_27si_postscf.cc
  reks66_scheme0_spin0_4sa_27si_scf.cc
  reks66_scheme0_spin0_5sa_27si_postscf.cc
  reks66_scheme0_spin0_5sa_27si_scf.cc
  reks_active_space.cc
  rhf.cc
  rohf.cc
  sad.cc
  uhf.cc
  )
psi4_add_module(lib scf_solver sources)
if(ENABLE_GTFOCK)
    add_dependencies(scf_solver INTERFACE GTFockInt GTFockCInt)
endif()

target_link_libraries(scf_solver PUBLIC diis)

if(TARGET ECPINT::ecpint)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_ecpint
    )
  target_link_libraries(scf_solver
    PUBLIC
      ECPINT::ecpint
    )
endif()

if(TARGET gauxc::gauxc)
  target_include_directories(scf_solver
    PUBLIC
      $<TARGET_PROPERTY:gauxc::gauxc,INTERFACE_INCLUDE_DIRECTORIES>
    )
endif()

if(TARGET BrianQC::static_wrapper)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_BrianQC
    )
  target_include_directories(scf_solver
    PUBLIC
      $<TARGET_PROPERTY:BrianQC::static_wrapper,INTERFACE_INCLUDE_DIRECTORIES>
    )
endif()

if(TARGET OpenOrbitalOptimizer::OpenOrbitalOptimizer)
  target_compile_definitions(scf_solver
    PUBLIC
      USING_OpenOrbitalOptimizer
    )
  target_link_libraries(scf_solver
    PUBLIC
      OpenOrbitalOptimizer::OpenOrbitalOptimizer
    )
endif()
