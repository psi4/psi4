
// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(2,3) active space (6 SI states)
    static std::unique_ptr<REKSActiveSpace> create_2_3_6si(double w_pps = 1.0/4.0);

// ======================================================================
// SECTION 3: FACTORY IMPLEMENTATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: after existing "REKSActiveSpace::create_*" implementations
// ======================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_2_3_6si(double w_pps) {
    return std::make_unique<REKS23_Scheme0_Spin0_4SA_6SI>(w_pps);
}

// ======================================================================
// SECTION 4: REGISTRY ENTRY
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside "static const std::map<Key, FactoryFn> registry = {"
// ======================================================================

        {{2,3,0,6,1},  &REKSActiveSpace::create_2_3_6si},

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks23_scheme0_spin0_4sa_6si_postscf.cc
  reks23_scheme0_spin0_4sa_6si_scf.cc
