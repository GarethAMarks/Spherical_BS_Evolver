#ifndef FINITE_TEMP_RELAXER_SOLVER_H_
#define FINITE_TEMP_RELAXER_SOLVER_H_

#include <cstddef>
#include <memory>
#include <set>
#include <string>
#include <vector>
#include "compactification.h"

struct RelaxerParams
{
    int n_gridpoints = 257;
    double rbar_min = 0.0;
    double rbar_max = 1.0;

    double G = 1.0;
    double mu = 1.0;
    double lambda = 0.0;
    bool solitonic = false;
    double sigma_scale = 1.0;

    double sigma_central = 0.08;
    double alpha_central = 1.0;
    double mu_chem_infty = 0.85;

    bool use_shooting_seed = true;
    double seed_R = 40.0;
    int seed_n_gridpoints = 2001;
    int seed_eigen = 0;
    double seed_frequency_guess = 0.85;
    double seed_freq_epsilon = 1e-10;
    double seed_r_match_fac = 0.75;

    double temperature_target = 0.0;
    double temperature_step = 0.0;
    bool force_continue = false;
    bool first_thermalized_only = false;
    bool use_suppression_factor = true;
    double cutoff_percent = 99.0;
    int decay_exponent = 10;
    double cph_epsilon = 1e-8;
    double pressure_interp_power = 1.0;
    // crossover_mode 0: P_th = (P_ph^-q + P_gas^-q)^(-1/q) (draft eq. 31).
    // crossover_mode 1: convex blend P_th = w(sigma^2) P_ph + g(sigma^2) P_gas with
    //   w = 1 - exp(-(sigma / sigma_phonon)^k), g = exp(-(sigma / sigma_gas)^k), k = crossover_exponent.
    //   The weights depend on sigma only, so P stays convex in (T, mu, Pi) and Upsilon > 0 for suitable sigma_phonon,
    //   which the finite-T evolution needs (mode 0 is not hyperbolic in the crossover shell).
    // crossover_mode 2: one-loop Bogoliubov quasiparticle pressure (notes sec:bogoliubov, ../bogoliubov.h); no
    //   sigma_phonon, sigma_gas or q. gas_statistics is ignored (the sigma -> 0 limit is the Bose-Einstein gas).
    // crossover_mode 3: recommended EoS "R" (notes microphysics/phonons_beyond_GO.tex, sec:R):
    //   P_th = w(sigma) P_qp(T, mu, mu_c; sigma^2, Delta_X) + (1 - w(sigma)) P_BE(T, mu),
    //   P_qp = Bogoliubov quasiparticles (scaling form of bogoliubov.h, kinetic mass mu_c) with the scale-height gap
    //   Delta_X = X / (2 m sigma^2) (X = grad sigma . grad sigma), P_BE = free Bose-Einstein gas decoupled from the
    //   superflow, w = 1 - exp(-(sigma / sigma_decouple)^decouple_exponent). P depends on X, so Y = 1 - 2 dP/dX != 1
    //   enters the sigma equation and the radial pressure.
    // crossover_mode 4: Hartree-Fock thermal gas ("EoS H"), a single Bose-Einstein gas everywhere whose rest energy is
    //   raised inside the condensate: P_th = P_BE(T, mu - Delta(sigma^2)),
    //   Delta = hf_factor (sqrt(V' + sigma^2 V'') - m) + hf_gap_slope (sqrt(sigma^2 + hf_gap_sigma^2) - hf_gap_sigma).
    //   First term: Hartree-Fock mean field of the condensate on a thermal particle (m_eff^2 = m^2 + 4 lambda sigma^2);
    //   second: zero-point (finite-size) energy of the excitations, which a local gas misses. No phonons, no dependence
    //   on X or Xi: Y = 1, Upsilon = sigma^2 (no entrainment, no Landau pole), F_th = -2 n dDelta/dsigma^2.
    int crossover_mode = 0;
    double hf_factor = 1.0;
    double hf_gap_slope = 3.0;
    double hf_gap_sigma = 0.003;
    double sigma_decouple = 0.003;
    double decouple_exponent = 8.0;
    double gap_soft = 0.0; // mode 3: gradient gap delta_eff = (delta + sqrt(delta^2 + gap_soft^2))/2 (0: max(delta, 0)); smooth for X <= 0 in evolutions
    // sigma0 continuation: if the omega continuation fails (e.g. at a fold of omega_inf(sigma0)), continue the family from
    // the last converged model in steps of -sigma0_step in the central amplitude, with omega_inf solved for (0: off)
    double sigma0_step = 0.0;
    int sigma0_models = 0;
    // after the sigma0 continuation stops, continue with pseudo-arclength steps of this size in the
    // scaled (sigma0/0.01, omega_inf/0.01) plane, to follow the family through a fold (0: off)
    double arclength_step = 0.0;
    int arclength_models = 0;
    int box_outer_bc = 1; // rbar_max < 1 (box): 1 = extrapolate Xs at the box instead of imposing Xs = 1 (0: old behaviour)
    double compactification_scale = 1.0; // r = L rbar / (1 - rbar); L > 1 resolves large radii (gas halo, boxed runs)
    int use_thermal_Y = 1; // mode 3: 0 drops the X-dependence of P_th from the field equations (Y = 1), for diagnostics
    // crossover_mode 2: width (in units of T) of the softened phase-mode gap at mu_c = m; 0 = hard max (kink)
    double bogoliubov_gap_width = 1.0;
    // crossover_mode 2: the phase-mode gap (m - mu_c) is switched off where sigma >> bogoliubov_sigma_gap (exp(-(sigma/sigma_gap)^4));
    //   0 = gap (m - mu_c)_+ set by mu_c alone (non-convex at mu_c = m, see bogoliubov.h)
    double bogoliubov_sigma_gap = 0.005;
    // gas_statistics 0: Boltzmann gas (draft eq. 31); 1: Bose-Einstein gas, P_gas = (m/2pi)^{3/2} T^{5/2} Li_{5/2}(e^{(mu-m)/T}) (see bose_gas.h)
    int gas_statistics = 0;
    double sigma_phonon = 0.023;
    double sigma_gas = 0.017;
    double crossover_exponent = 20.0;

    double omega_target = 0.885;
    double omega_step = 0.001;
    double charge_step = 1e-4;
    double sigma_jump_on_fail = 5.0;
    bool increment_omega = false;
    int num_models = 100;

    std::vector<double> hi_sigma_vals;
    std::vector<double> lo_sigma_vals;
    double resolution_factor = 1.0;

    int max_newton_iterations = 16;
    double newton_tolerance = 1e-10;
    double jacobian_fd_step = 1e-6;
    double line_search_shrink = 0.5;
    double line_search_min_step = 1e-4;
    int solver_mode = 0;
    bool qball_mode = false;

    std::string output_profile = "profile.dat";
    bool save_model_profiles = false; // write model_NNNN.dat for every converged family member
};

struct RelaxerState
{
    std::vector<double> rbar;
    std::vector<double> sigma;
    std::vector<double> eta;
    std::vector<double> alpha;
    std::vector<double> Xs;
    std::vector<double> omega;
    std::vector<double> rho;
};

class FiniteTempRelaxer
{
public:
    FiniteTempRelaxer(std::shared_ptr<Compactification> comp = nullptr)
        : compactification_(comp ? comp : std::make_shared<StandardCompactification>()) {}

    struct ThermoConjugates
    {
        double s = 0.0;
        double n = 0.0;
        double F = 0.0;
        double Upsilon = 0.0;
        double Y = 1.0;
    };

    void read_parameters(bool quiet = false);
    void read_parameters(const std::string& filename, bool quiet = false);
    bool run(bool quiet = false);
    void write_profile(const std::string& filename = "finite_temp_profile.dat") const;
    void refine_grid(double res_factor);

    // ---- Interface used by SBSE (Spherical_BS_Evolver) to read relaxed backgrounds ----

    // Load a profile previously written by write_profile(). The rbar grid is taken from the file and the
    // omitted outer point (rbar = rbar_max, i.e. r = infinity) is re-appended with its boundary values.
    // The global (Tolman) temperature T_inf = T_local * alpha is recovered from the file. The EoS and
    // potential parameters are NOT stored in the file; they come from params() as currently set.
    bool load_profile(const std::string& filename, bool quiet = false);

    // One Newton relaxation of the current state at the current temperature (boundary values re-imposed first).
    // Returns true if the residual reached newton_tolerance. Used by SBSE to polish the final model, which also
    // relaxes a bare shooting seed when run() stopped at T = 0 without a Newton stage.
    bool relax_current_state();
    double last_residual_norm() const { return last_residual_norm_; }

    RelaxerParams& params() { return p_; }
    const RelaxerParams& params() const { return p_; }
    const RelaxerState& state() const { return state_; }
    double temperature() const { return current_temperature_; } // T_inf (local T = T_inf / alpha)
    double omega_infinity() const { return state_.omega.empty() ? p_.mu_chem_infty : state_.omega.back(); }

    // Thermodynamics of a static background point: local T = T_inf / alpha, mu = omega / alpha,
    // X = eta^2 (= g^rr (d_r sigma)^2), Xi = -mu^2 (draft sign convention, phi ~ sigma e^{-i omega t}).
    struct PointThermo
    {
        double T = 0.0;       // local temperature
        double mu = 0.0;      // local chemical potential (> 0 in the draft convention)
        double X = 0.0;
        double Xi = 0.0;
        double P = 0.0;       // total pressure P = L + P_thermal
        double s = 0.0;       // entropy density
        double n = 0.0;       // normal number density
        double F = 0.0;
        double Upsilon = 0.0;
        double w = 0.0;       // normal enthalpy density T s + mu n
        double rho = 0.0;     // energy density n^a n^b T_ab = mu^2 Upsilon + w - P (static, v = 0)
    };
    PointThermo thermo_at(double sigma, double eta, double alpha, double omega, double r = 0.0) const;

    // EoS P(T, mu, sigma^2, X, Xi) and its conjugates. Note: with use_suppression_factor the thermal
    // part depends on the central amplitude state().sigma.front(), so a profile must be loaded first.
    // r is the areal radius, used only by the (radius-based) suppression factor; r = 0 means unsuppressed.
    double pressure_Pthermal(double T, double mu_chem, double sigma_sq, double X, double Xi, double r = 0.0) const;
    ThermoConjugates conjugates_from_pressure(double T, double mu_chem, double sigma_sq, double X, double Xi, double r = 0.0) const;

    double areal_radius(double rbar) const;
    double asymptotic_mass() const;
    double radius_at_mass_fraction(double mass_fraction) const;
    double particle_number() const;

private:
    std::shared_ptr<Compactification> compactification_;
    enum class SolverMode
    {
        DenseLegacy = 0,
        BlockBanded = 1,
    };

    struct Residuals
    {
        std::vector<double> sigma;
        std::vector<double> eta;
        std::vector<double> alpha;
        std::vector<double> Xs;
        std::vector<double> omega;
        std::vector<double> rho;
    };

    RelaxerParams p_{};
    RelaxerState state_{};
    double current_temperature_ = 0.0;
    double r_cutoff_ = 0.0;
    int last_newton_iterations_ = 0;
    double last_residual_norm_ = 0.0;
    double target_particle_number_ = 0.0;
    double last_saved_sigma0_ = 0.0;
    double last_sigma_step_ = 0.0;
    bool fix_sigma0_ = false;      // sigma0 continuation: sigma(0) = sigma0_target_ imposed, omega_inf unknown
    double sigma0_target_ = 0.0;
    bool arclength_ = false;       // with fix_sigma0_: R.omega[0] is the pseudo-arclength constraint below
    double al_tsig_ = 0.0, al_tom_ = 0.0, al_sig_prev_ = 0.0, al_om_prev_ = 0.0, al_ds_ = 0.0;
    double arclength_row(double sigma0, double omega0) const
    {
        return al_tsig_ * (sigma0 - al_sig_prev_) / 0.01 + al_tom_ * (omega0 - al_om_prev_) / 0.01 - al_ds_;
    }
    int model_counter_ = 0;
    std::set<double> crossed_hi_sigma_thresholds_;
    std::set<double> crossed_lo_sigma_thresholds_;

    void build_grid();
    void initialize_seed();
    void enforce_boundary_values();
    void append_model_summary(const std::string& filename) const;

    double metric_mass(double r, double Xs) const;
    double qball_total_energy() const;
    double particle_number_from_rho() const;
    size_t active_field_count() const;

    double potential(double sigma) const;
    double potential_of_sigma_sq(double sigma_sq) const;
    double d_potential_d_sigma2(double sigma) const;
    double ddV(double sigma_sq) const;
    double cph_sq(double sigma_sq, double Xi) const;
    double scalar_pressure_term(double sigma_sq, double X, double Xi) const;
    double thermal_pressure_term(double T, double mu_chem, double sigma_sq, double X, double Xi) const;
    double bogoliubov_pressure(double T, double mu_chem, double sigma_sq, double Xi) const;
    double hf_gap(double sigma_sq, double& dDelta_ds2) const; // crossover_mode 4
    bool boxed_outer_xs() const { return p_.box_outer_bc && p_.rbar_max < 1.0 - 1e-9 && !p_.qball_mode; }
    double gapped_qp_pressure(double T, double mu_chem, double mu_c, double sigma_sq, double X) const; // crossover_mode 3
    double thermal_Y(double T, double mu_chem, double sigma_sq, double X, double Xi, double r) const;
    // crossover_mode 3: eta * (dY/dr) / Y along the profile, from the local state and its radial derivatives
    double eta_dlnY_dr(double sigma, double eta, double alpha, double omega, double r,
                       double ds_dr, double de_dr, double da_dr, double Y0) const;
    double compute_suppression_factor(double r) const;
    ThermoConjugates conjugates_analytic(double T, double mu_chem, double sigma_sq, double X, double Xi, double r) const;

    double d1_rbar(const std::vector<double>& u, int i, double h) const;
    double d2_rbar(const std::vector<double>& u, int i, double h) const;
    double d1_r_from_rbar(double u_b, double rbar) const;
    double d2_r_from_rbar(double u_b, double u_bb, double rbar) const;

    double local_temperature(double alpha) const;

    std::vector<double> pack_state() const;
    void unpack_state(const std::vector<double>& x);
    std::vector<double> pack_state_interleaved() const;
    void unpack_state_interleaved(const std::vector<double>& x);

    Residuals compute_residuals() const;
    std::vector<double> pack_residual_vector(const Residuals& R) const;
    std::vector<double> pack_residual_vector_interleaved(const Residuals& R) const;

    double residual_norm(const Residuals& R) const;
    double vector_norm_inf(const std::vector<double>& v) const;

    void build_jacobian_fd(const std::vector<double>& x_base,
                           const std::vector<double>& r_base,
                           std::vector<double>& J) const;
    bool solve_linear_system(std::vector<double> A,
                             std::vector<double> b,
                             std::vector<double>& x) const;
    bool solve_banded_system(std::vector<double> A,
                             std::vector<double> b,
                             std::vector<double>& x,
                             size_t half_bandwidth) const;
    bool solve_compact_banded_system(std::vector<double> A,
                                     std::vector<double> b,
                                     std::vector<double>& x,
                                     size_t half_bandwidth) const;
    bool solve_bordered_banded_system(const std::vector<double>& J,
                                      const std::vector<double>& rhs,
                                      std::vector<double>& x) const;
    bool newton_solve_stage();

    std::vector<double> stage_targets(bool charge_mode, double start_value) const;
    bool shoot_for_sigma(double sigma0);

    // Diagnostic methods
    void print_field_diagnostics(const std::string& label) const;
    void print_residual_components(int index) const;
};

#endif // FINITE_TEMP_RELAXER_SOLVER_H_