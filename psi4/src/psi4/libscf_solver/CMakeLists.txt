list(APPEND sources
  cuhf.cc
  frac.cc
  hf.cc
  mom.cc
  reks.cc
  reks22_scheme0_spin0.cc
  reks22_scheme0_spin0_2sa_scf.cc
  reks22_scheme0_spin0_2si_postscf.cc
  reks22_scheme0_spin0_3si_postscf.cc
  reks44_scheme0_spin0.cc
  reks44_scheme0_spin0_3sa_scf.cc
  reks44_scheme0_spin0_9si_postscf.cc
  reks44_scheme0_spin0_18si_postscf.cc
  reks44_scheme1_spin0.cc
  reks44_scheme1_spin0_3sa_scf.cc
  reks44_scheme1_spin0_9si_postscf.cc
  reks44_scheme1_spin0_18si_postscf.cc
  reks66_scheme0_spin0.cc
  reks66_scheme0_spin0_4sa_scf.cc
  reks66_scheme0_spin0_27si_postscf.cc
  reks_active_space.cc
  reks_arch.cc
  reks_cassette.cc
  reks_colorist.cc
  reks_director.cc
  reks_editor.cc
  reks_lab_tech.cc
  reks_reel.cc
  reks_second_unit.cc
  rhf.cc
  rohf.cc
  sad.cc
  uhf.cc
  )
psi4_add_module(lib scf_solver sources)

option(REKS_DEVEL_PROBES "Enable REKS development invariant probes" OFF)
if(REKS_DEVEL_PROBES)
    target_compile_definitions(scf_solver PRIVATE REKS_DEVEL_PROBES)
endif()

option(REKS_STUDIO_SELFCHECK "Run Studio dispatch against legacy codegen at runtime (Phase 0.5)" OFF)
if(REKS_STUDIO_SELFCHECK)
    target_compile_definitions(scf_solver PRIVATE REKS_STUDIO_SELFCHECK)
endif()
if(ENABLE_GTFOCK)
    add_dependencies(scf_solver INTERFACE GTFockInt GTFockCInt)
endif()

# REKS SA separability validator: enforces the H_nm = 0 invariant across
# all SA SCF modules (PPS helpers read only n_geminals_, OSSx_oss_fon*
# helpers read only m_geminals_, non-oss_fon OSSx bodies emit no indexed
# dC/d2C). Re-runs only when a SA SCF source or the script changes.
set(_reks_sa_scf_sources
    ${CMAKE_CURRENT_SOURCE_DIR}/reks22_scheme0_spin0_2sa_scf.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/reks44_scheme0_spin0_3sa_scf.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/reks44_scheme1_spin0_3sa_scf.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/reks66_scheme0_spin0_4sa_scf.cc
    )
set(_reks_separability_stamp ${CMAKE_CURRENT_BINARY_DIR}/reks_separability.stamp)
add_custom_command(
    OUTPUT ${_reks_separability_stamp}
    COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/cmake/scripts/validate_reks_separability.py
            ${CMAKE_CURRENT_SOURCE_DIR}
    COMMAND ${CMAKE_COMMAND} -E touch ${_reks_separability_stamp}
    DEPENDS ${_reks_sa_scf_sources}
            ${CMAKE_SOURCE_DIR}/cmake/scripts/validate_reks_separability.py
    COMMENT "Validating REKS SA separability (H_nm = 0 theorem)"
    VERBATIM
    )
add_custom_target(reks_separability_validator
    DEPENDS ${_reks_separability_stamp}
    )
add_dependencies(scf_solver reks_separability_validator)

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
