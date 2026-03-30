
// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(4,4) active space (18 SI states)
    static std::unique_ptr<REKSActiveSpace> reks44_scheme0_spin0_4sa_18si(double w_pps = 1.0/4.0);

// ======================================================================
// SECTION 3: FACTORY IMPLEMENTATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: after existing "REKSActiveSpace::create_*" implementations
// ======================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme0_spin0_4sa_18si(double w_pps) {
    return std::make_unique<REKS44_Scheme0_Spin0_4SA_18SI>(w_pps);
}

// ======================================================================
// SECTION 4: REGISTRY ENTRY
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside "static const std::map<Key, FactoryFn> registry = {"
// ======================================================================

        {{4,4,0, 4,18,2,0},  &REKSActiveSpace::reks44_scheme0_spin0_4sa_18si},

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks44_scheme0_spin0_4sa_18si_postscf.cc
  reks44_scheme0_spin0_4sa_18si_scf.cc
