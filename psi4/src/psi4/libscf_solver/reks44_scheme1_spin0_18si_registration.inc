
// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(4,4) active space (18 SI states)
    static std::unique_ptr<REKSActiveSpace> reks44_scheme1_spin0_18si(double w_pps = 1.0/3.0);

// ======================================================================
// SECTION 3: FACTORY IMPLEMENTATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: after existing "REKSActiveSpace::create_*" implementations
// ======================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::reks44_scheme1_spin0_18si(double w_pps) {
    return std::make_unique<REKS44_Scheme1_Spin0_18SI>(w_pps);
}

// ======================================================================
// SECTION 4: REGISTRY ENTRY
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside "static const std::map<Key, FactoryFn> registry = {"
// ======================================================================

        {{4,4,0, 3,18,2,1},  &REKSActiveSpace::reks44_scheme1_spin0_18si},

// ======================================================================
// SECTION 4: HEADER INCLUDE
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: in the generated includes block
// ======================================================================

#include "reks44_scheme1_spin0_18si.h"

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks44_scheme1_spin0_18si_postscf.cc
