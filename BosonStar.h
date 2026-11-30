#ifndef BOSONSTAR_HPP_
#define BOSONSTAR_HPP_

#include<vector>
#include<math.h>
#include <iostream>
#include<string>
#include <fstream>
#include <quadmath.h>
#include "FiniteTempBackground.h"


//holds field amplitude, conformal factor, their derivative, and the lapse
struct FieldState
{
    double A {}; // scalar field modulus
    double X {}; // conformal factor (squared)
    double phi {}; // log(lapse)
    double eta {}; // conformal factor gradient
    FieldState() = default;
    FieldState(double A_, double X_, double phi_, double eta_) : A(A_), X(X_), phi(phi_), eta(eta_) {}
};

//overloads for adding/subtracting//scalar mult by FieldState struct
FieldState operator+(const FieldState& s1, const FieldState& s2);
FieldState operator-(const FieldState& s1, const FieldState& s2);
FieldState operator*(double c, const FieldState& s);

class BosonStar
{
    private:
        double mu; //scalar mass
        double lambda; //interaction term coefficient
        bool solitonic; //1 for solitonic BS, 0 for mini
        double G;
        double sigma;
        int eigen; //desired eigenvalue, 0 for ground state
        double alpha_central; //central lapse

        double frequency_guess; //initial guess for eigenfrequency
        double r_match_fac;


        std::vector<FieldState> state;
        std::vector<double> radius_array; // radius

        std::vector<double> omega_array; // frequency array, used in relaxation method
        std::vector<double> x_array; // compactified coordinate array, used in relaxation method.

        std::vector<double> phi_iso_array; // log(lapse) in isotropic coords
        std::vector<double> psi_iso_array; // conformal factor in isotropic coords
        std::vector<double> A_iso_array; // field amplitude in isotropic coords
        std::vector<double> rsf_iso_array; // real scalar field (psi) in isotropic coords
        std::vector<double> pert_iso_array; // field amplitude of perturbation in isotropic coords
        std::vector<double> pert_array; // field amplitude of perturbation in isotropic coords

        std::vector<double> r_iso_array; // isotropic radii given in terms of areal indices
        std::vector<double> rsf_array; // real scalar field (psi) on areal grid


        double V (const double p);
        double dV (const double p);
        double ddV (const double p);

        FieldState state_RHS(const double radius, long double frequency, FieldState  s, bool asymptotic_region, bool given_A = 0);
        FieldState state_expansion(const double radius, long double frequency);
        void enforce_continuity(int n);


        double D;
        double R; //max radius of computational domain
        int n_gridpoints; // number of spatial gridpoints
        double courant_factor;
        double stop_time;
        int blowup_point; //gridpoint at which the solution first blows up
        double freq_epsilon;//tolerance for the frequency finder
        bool uniform_data; //only relevant for reading thinshell files; determines whether to use uniformly spaced data files or interpolate from originals
        int thinshell_res_fac; //must be power of 2. If >1, thinshell model will be brought in using resolution raised by this factor.
        int relax_iterations; //number of relaxation iterations to perform

        //whether to perturb, and the height + "standard deviation" of the perturbation


        int count_zero_crossings();
        long double find_frequency(bool quiet = 0);
        int find_last_minimum();
        bool fill_asymptotic(bool quiet = 0);
        double m(int j);
        void rescale_lapse (double phi_shift);
        double f_RHS(double r, double f);
        double r_areal (int j_iso);



    public:
        double A_central; //central field modulus
        long double omega_pre_rescale; //frequency before rescaling to enforce lapse BC, suitable
        long double omega; //solved frequency
        double M; //solved mass
        double M_total; //mass including rsf contribution, if applicable
        double binding_energy; //M - mu*N
        double noether_charge;
        double compactness;
        double r_99; //solved radius containing 99% of mass
        bool gaussian_start;
        bool perturb;
        double perturb_amp; //amplitude, center and st. dev. of gaussian perturbation
        double perturb_spread;
        double perturb_center;
        // Optional massless real scalar field initial profile (injected before evolution)
        bool add_real_field = false; // whether to add a real scalar field to initial data
        double real_amp = 0.0;      // amplitude of the real scalar Gaussian
        double real_sigma = 0.0;    // width (sigma) of the Gaussian
        double real_center = 0.0;   // center position of the Gaussian
        bool mirror_gaussian; //if true, add an equal and opposite gaussian 2 standard deviations outside the original.
        double enforced_freq; //enforced frequency for arbitrary scalar cloud starts

        double A0;
        double dA;
        int n_stars;

        bool isotropic; //whether we will use isotropic coordinates (otherwise polar-areal)

        bool cycle_only = 0;
        bool pert_only = 0;
        bool write_column_files = 0;

        // Finite-temperature backgrounds from the relaxation solver in finite_temp/ (D = 4, areal coordinates only).
        bool finite_temp = 0;            // if true, use a finite-T background instead of solving the T = 0 BS
        bool ft_relax = 0;               // 1: run the relaxer now (reads ft_par_file); 0: read ft_profile_file
        std::string ft_par_file = "FiniteTempRelaxer.par";
        int ft_profile_filter = 0;       // passes of a 1-2-1 filter on the relaxer knots (removes odd-even noise)
        std::string ft_profile_file = "profile.dat"; // relaxer profile on the compactified grid (input or output)
        double ft_max_residual = 1e-6; //ft_relax = 1: abort if the relaxed model's residual (inf-norm) exceeds this
        bool ft_evolve = 1;              // evolve the finite-T matter; 0: evolve the condensate as SBSE's plain complex field
        double ft_sigma_atm = 1e-5;      // below this condensate amplitude the CSF evolves the field itself (FTM slaved, no normal fluid)
        double ft_theta1 = 0.;           // conversion coefficient theta_1 (capped locally for explicit stability)
        double ft_theta_cfl = 0.5;
        double ft_fluid_atm_frac = 1e-6;
        double ft_fluid_sigma_min = 0.;   // freeze the normal fluid where sigma < this // normal fluid frozen where N_N < this * max N_N
        bool ft_draft_phase = 1;         // phi ~ e^{-i omega t} (draft sign, matches ft_state); 0: SBSE's e^{+i omega t}
        double T_inf = 0.;               // global temperature; local T = T_inf / alpha
        double ft_fluid_atm_taper = 1.;  // >1: smooth taper of the normal-fluid RHS above the atmosphere floor
        int ft_fluid_atm_fixed = 0;      // 1: atmosphere floor from the initial max N_N
        double ft_av_quad = 0., ft_av_lin = 0., ft_av_cs = 0.1; // artificial viscosity on the normal fluid
        int ft_hrsc = 0;                 // 1: HRSC (LLF + MC) transport for the normal fluid
        double ft_hrsc_cmax = 1.;
        double ft_hrsc_csafety = 1.;
        int ft_hrsc_energy = 0;
        double ft_excise_frac = 0.;
        int ft_atm_reset = 0;
        double ft_T_cap = 0.;
        double ft_landau_cut = 0.;       // ft_hrsc = 2: remove the normal fluid where B < ft_landau_cut c^2
        int ft_hrsc_dual = 0;            // ft_hrsc = 2: dual energy (entropy in smooth flow, energy in shock cells)
        int ft_hrsc_cma = 0;             // ft_hrsc = 2: entropy flux = number flux x upwind s/n
        double ft_shock_eps = 0.2;
        double ft_shock_mach = 0.5;      // dual energy: and a velocity jump > ft_shock_mach * c_n across the cell       // dual energy: shock flag needs neighbour pressure ratio > 1 + ft_shock_eps            // ft_hrsc = 2: low-density cells recovering T > ft_T_cap are reset to the atmosphere            // ft_hrsc = 2: reset sub-floor normal-fluid cells to vacuum every step      // >0: remove the normal fluid inside ft_excise_frac * (apparent-horizon radius)          // ft_hrsc = 2: evolve the normal-fluid energy instead of the entropy (Sigma slot)     // ft_hrsc = 2: factor on the characteristic-speed bound of the LLF flux
        int ft_theta_implicit = 0;
        double ft_theta_pole_p = 0.;     // >0: implicit conversion rate enhanced by (c^2/B)^p near the Landau pole      // 1: theta_1 conversion applied implicitly (operator split) after each step
        double ft_B_floor = 0.;         // convex floor on phonon B factor (evolution only)
        double ft_cph_epsilon = 1e-8;    // relaxer EoS parameters, needed to evolve the same EoS
        double ft_q = 1.;                // pressure_interp_power
        int ft_crossover_mode = 0;       // relaxer crossover_mode and its parameters
        int ft_gas_statistics = 0;       // relaxer gas_statistics
        double ft_sigma_phonon = 0.023, ft_sigma_gas = 0.017, ft_crossover_k = 20., ft_phonon_gap_kappa = 0.;
        double ft_bogoliubov_gap_width = 1.; // relaxer bogoliubov_gap_width (crossover_mode 2)
        double ft_bogoliubov_sigma_gap = 0.005; // relaxer bogoliubov_sigma_gap (crossover_mode 2)
        bool ft_suppression = 0;         // relaxer use_suppression_factor (not a local EoS: evolutions need 0)
        std::vector<FiniteTempPoint> ft_state; // background thermodynamics on radius_array (draft sign convention)
        void read_finite_temp();         // fill state/radius_array/omega/ft_state from the relaxer; rank 0 only
        void write_finite_temp(std::string filename = "FiniteTempBackground.dat");

        BosonStar() = default;
        //BosonStar(const BosonStar& boson_star); //copy constructor(don't seem to need for now)
        void rk4_solve (const long double freq);
        void read_parameters(bool quiet = 0);
        void read_thinshell();
        void write_field(std::string filename="BSdata.dat");
        void convergence_test(long double freq = 0.);
        void double_resolution();
        bool solve(bool quiet = 0);
        bool solve_finding_A(long double freq, double A_guess, double A_range, bool quiet = 0);
        double get_noether_charge();
        double get_c4(); //get compactness corresponding to Collodel et. al's C4 definition, defined as the radius within which X is within 0.999 of its Schwarzchild value.
        double get_cmax(); //get maximum of aspect mass / r

        bool relax();

        void read_isotropic_data();
        void fill_isotropic_arrays();
        double tangherlini_mu() const;
        void write_isotropic();

        bool fill_given_A( const long double freq, bool fully_fixed = 0);
        void clear_BS();
        void default_metric_vars();

        void add_perturbation(double a, double k, double center);

        void cycle_models(int n_stars, double A_0, double delta_A);

        void broadcast();

    // Real scalar field helpers
    bool resolve_with_rsf(); // fill rsf_array and re-solve for X and phi keeping A and eta fixed; returns true on success
    FieldState rsf_RHS(const double radius, long double frequency, FieldState s);




    friend class BSSNSlice;  //declare friend classes so we can construct them from a boson_star object accessing private members
    friend class Spacetime;
    friend class LinearPerturbation;


};





#endif /* BOSONSTAR_HPP_ */
