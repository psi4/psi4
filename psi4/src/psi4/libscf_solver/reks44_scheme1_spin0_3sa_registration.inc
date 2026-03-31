
// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(4,4) active space (0 SI states)
    static std::unique_ptr<REKSActiveSpace> reks44_scheme1_spin0_3sa(double w_pps = 1.0/3.0);

// ======================================================================
// SECTION 3: CREATE_SA DISPATCH
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside REKSActiveSpace::create_sa()
// ======================================================================

    if (N == 4 && M == 4 && S == 0 && scheme == 1) {
        return std::make_unique<REKS44_Scheme1_Spin0_3SA>(w_pps, include_hs);
    }

// ======================================================================
// SECTION 4: HEADER INCLUDE
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: in the generated includes block
// ======================================================================

#include "reks44_scheme1_spin0_3sa.h"

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks44_scheme1_spin0_3sa_scf.cc
