
// ======================================================================
// SECTION 1: CLASS DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: before "}  // namespace reks"
// ======================================================================

/**
 * @class REKS66_Scheme0_Spin0_4SA_27SI
 * @brief REKS(6,6) active space: 6 electrons in 6 orbitals, 27 SI states
 *
 * 3 GVB pairs: (a,f), (b,e), (c,d)
 * 27 configs: PPS1, OSS1, OSS2, OSS3, OSS4, OSS5, OSS6, OSS7, OSS8, OSS9, OSS10, OSS11, OSS12, OSS13, OSS14, OSS15, OSS16, OSS17, OSS18, DES1, DES2, DES3, TOSS_SPS1_0, TOSS_SPS1_1, TOSS_SPS1_2, TOSS_SPS1_3, TOSS_SPS1_4
 */
class REKS66_Scheme0_Spin0_4SA_27SI final : public REKSGeneratedSpace {
public:
    explicit REKS66_Scheme0_Spin0_4SA_27SI(double w_pps = 1.0/4.0);

    void compute_config_weights(int K, std::vector<double>& C_L) const override;
    void compute_config_weight_derivs(int K, int pair_idx,
        std::vector<double>& dC, std::vector<double>& d2C) const override;
    void compute_config_weight_mixed_derivs(int K, int pair_i, int pair_j,
        std::vector<double>& d2C_mixed) const override;

    bool compute_config_fon_derivs(int K, int j,
        std::vector<double>& dC, std::vector<double>& d2C) const override;

    bool compute_config_fon_mixed_derivs(int K, int j1, int j2,
        std::vector<double>& d2C_mixed) const override;

    void fill_SI_hamiltonian(
        std::vector<double>& H, int n,
        const std::vector<double>& E_micro,
        const std::vector<SharedMatrix>& F_alpha_MO,
        const std::vector<SharedMatrix>& F_beta_MO,
        const std::vector<double>& lagrangians,
        const std::vector<int>& active_mo_indices,
        const std::vector<double>& active_eri) const override;

    void print_si_results(
        const std::vector<double>& E_micro,
        const SIResult& si_result) const override;

    void fill_SI_overlap(
        std::vector<double>& S, int n) const override;

private:
    void init_microstates();

    // Config weight functions
    void compute_weights_PPS1(std::vector<double>& C_L) const;
    void compute_weights_OSS1(std::vector<double>& C_L) const;
    void compute_weights_OSS2(std::vector<double>& C_L) const;
    void compute_weights_OSS3(std::vector<double>& C_L) const;
    void compute_weights_OSS4(std::vector<double>& C_L) const;
    void compute_weights_OSS5(std::vector<double>& C_L) const;
    void compute_weights_OSS6(std::vector<double>& C_L) const;
    void compute_weights_OSS7(std::vector<double>& C_L) const;
    void compute_weights_OSS8(std::vector<double>& C_L) const;
    void compute_weights_OSS9(std::vector<double>& C_L) const;
    void compute_weights_OSS10(std::vector<double>& C_L) const;
    void compute_weights_OSS11(std::vector<double>& C_L) const;
    void compute_weights_OSS12(std::vector<double>& C_L) const;
    void compute_weights_OSS13(std::vector<double>& C_L) const;
    void compute_weights_OSS14(std::vector<double>& C_L) const;
    void compute_weights_OSS15(std::vector<double>& C_L) const;
    void compute_weights_OSS16(std::vector<double>& C_L) const;
    void compute_weights_OSS17(std::vector<double>& C_L) const;
    void compute_weights_OSS18(std::vector<double>& C_L) const;
    void compute_weights_DES1(std::vector<double>& C_L) const;
    void compute_weights_DES2(std::vector<double>& C_L) const;
    void compute_weights_DES3(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_0(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_1(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_2(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_3(std::vector<double>& C_L) const;
    void compute_weights_TOSS_SPS1_4(std::vector<double>& C_L) const;

    // SA weight derivative functions
    void compute_weight_derivs_PPS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS1(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS2(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;
    void compute_weight_derivs_OSS3(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2, int pair_idx) const;

    // Per-config FON derivative functions
    void compute_weight_derivs_OSS1_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS1_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS2_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS3_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS4_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS5_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS5_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS6_oss_fon_af(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS6_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS7_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS7_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS8_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS8_oss_fon_cd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS9_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS9_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS10_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS10_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS11_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS11_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS12_oss_fon_ae(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS12_oss_fon_bd(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS13_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS13_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS14_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS14_oss_fon_ce(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS15_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS15_oss_fon_bf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS16_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS16_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS17_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS17_oss_fon_cf(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS18_oss_fon_ad(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;
    void compute_weight_derivs_OSS18_oss_fon_be(
        std::vector<double>& dC_dfon, std::vector<double>& d2C_dfon2) const;

    // Per-config FON mixed derivative functions
    void compute_weight_derivs_OSS1_oss_fon_mixed_be_cd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS2_oss_fon_mixed_af_cd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS3_oss_fon_mixed_af_be(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS4_oss_fon_mixed_bd_ce(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS5_oss_fon_mixed_af_ce(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS6_oss_fon_mixed_af_bd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS7_oss_fon_mixed_bf_cd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS8_oss_fon_mixed_ae_cd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS9_oss_fon_mixed_ae_bf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS10_oss_fon_mixed_bd_cf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS11_oss_fon_mixed_ae_cf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS12_oss_fon_mixed_ae_bd(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS13_oss_fon_mixed_bf_ce(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS14_oss_fon_mixed_ad_ce(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS15_oss_fon_mixed_ad_bf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS16_oss_fon_mixed_be_cf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS17_oss_fon_mixed_ad_cf(
        std::vector<double>& d2C_mixed) const;
    void compute_weight_derivs_OSS18_oss_fon_mixed_ad_be(
        std::vector<double>& d2C_mixed) const;

};

// ======================================================================
// SECTION 2: FACTORY DECLARATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.h
// Location: after existing "static ... create_*" declarations
// ======================================================================

    /// Create REKS(6,6) active space (27 SI states)
    static std::unique_ptr<REKSActiveSpace> create_6_6_27si(double w_pps = 1.0/4.0);

// ======================================================================
// SECTION 3: FACTORY IMPLEMENTATION
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: after existing "REKSActiveSpace::create_*" implementations
// ======================================================================

std::unique_ptr<REKSActiveSpace> REKSActiveSpace::create_6_6_27si(double w_pps) {
    return std::make_unique<REKS66_Scheme0_Spin0_4SA_27SI>(w_pps);
}

// ======================================================================
// SECTION 4: REGISTRY ENTRY
// File: psi4/src/psi4/libscf_solver/reks_active_space.cc
// Location: inside "static const std::map<Key, FactoryFn> registry = {"
// ======================================================================

        {{6,6,0,27,2,0},  &REKSActiveSpace::create_6_6_27si},

// ======================================================================
// SECTION 5: CMAKE
// File: psi4/src/psi4/libscf_solver/CMakeLists.txt
// Location: in list(APPEND sources ...), alphabetically among reks* entries
// ======================================================================

  reks66_scheme0_spin0_4sa_27si_postscf.cc
  reks66_scheme0_spin0_4sa_27si_scf.cc
