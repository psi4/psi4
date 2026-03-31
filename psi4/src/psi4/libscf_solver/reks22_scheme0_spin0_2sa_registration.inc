
// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(2,2) active space (0 SI states)
    static std::unique_ptr<REKSActiveSpace> reks22_scheme0_spin0_2sa(double w_pps = 1.0/2.0);

// ======================================================================
// SECTION 3: CREATE_SA DISPATCH
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside REKSActiveSpace::create_sa()
// ======================================================================

    if (N == 2 && M == 2 && S == 0 && scheme == 0) {
        return std::make_unique<REKS22_Scheme0_Spin0_2SA>(w_pps, include_hs);
    }

// ======================================================================
// SECTION 4: HEADER INCLUDE
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: in the generated includes block
// ======================================================================

#include "reks22_scheme0_spin0_2sa.h"

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks22_scheme0_spin0_2sa_scf.cc
