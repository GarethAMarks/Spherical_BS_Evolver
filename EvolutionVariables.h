#ifndef EVOLUTIONVARIABLES_HPP_
#define EVOLUTIONVARIABLES_HPP_
#include <vector>
#include <math.h>
#include <iostream>
#include <string>
#include <fstream>
#include "BosonStar.h"
#include "ComplexScalarField.h" // for CSF in composite State
#include "RealScalarField.h"   // for RSF in composite State
#include "ChargedScalarField.h" // for EMF (Maxwell field) in composite State

class ComplexScalarField; // forward declaration for friendship

//enum class for the BSSN evolved variables. v_ prefix is to prevent ambiguity with numerical state values
enum bssn_var
{
    v_chi,
    v_h_zz,
    v_h_ww,
    v_A_zz,
    v_A_ww,
    v_K,
    v_c_chris_Z,
    v_phi_re,
    v_phi_im,
    v_K_phi_re,
    v_K_phi_im,
    v_alpha,
    v_beta,
    v_theta, //this isn't a BSSN var (CCZ4), but added for derivatives.
    v_psi,
    v_K_psi,
    v_A_z,   // Maxwell field (charged matter): radial vector potential (odd)
    v_E_z,   // contravariant radial electric field (odd)
    v_Phi_e  // scalar potential -n^a A_a (even)
};
static constexpr int N_BSSN_VARS = 19; // number of entries in bssn_var

struct BSSNState
{
    double chi; //BSSN conformal factor
    double h_zz; //radial component of the conformally rescaled (unit det) metric
    double h_ww; // w denotes auxiliary metric components; everything is finally evaluated on w = 0
    double A_zz; //conformally rescaled traceless extrinsic curvature
    double A_ww;
    double K; //trace of extrinsic curvature
    double c_chris_Z; //z component of contracted conformal christoffel symbols

    double alpha; //lapse
    double beta; //shift (only z component nonzero)
};

// Composite state holding geometry/gauge (BSSNState) and matter (CSF)
// Long-term plan: remove matter fields from BSSNState and access them via State::csf only.
struct State {
    CSF csf;         // complex scalar field variables
    BSSNState bssn;  // geometric and gauge variables
    RSF rsf;        // real scalar field variables if enabled
    EMF em;         // Maxwell field variables if the charged matter model is enabled (zero otherwise)
};

//the BSSN variables, along with some auxiliary quantities, on a single time slice.
class BSSNSlice
{
    public:
        static int origin_mirror_shift; // ghost index -k maps to k - origin_mirror_shift across z = 0 (1 for cell-centred grids)
        static bool one_sided_outer;    // if true, d_z uses one-sided 5-point stencils at the two outermost points (CPBCs)
        static int outer_last_j; //index of the outermost active point (set in initialize(); -1 = n_gridpoints - 1)
        //Berger-Oliger subcycling: while a coarse level is stepped, its buffer points inside the finer region must use the
        //coarse stencil spacing; d_z then uses forced_res_fac for indices <= forced_below_j (0 = no override)
        static int forced_res_fac;
        static int forced_below_j;
        //precomputed refinement level per index (Spacetime::refinement_levels), used by d_z when its size matches the slice
        static const std::vector<int>* level_table;
        //non-uniform grid (Spacetime::nonuniform_grid): physical radius z_j, 1 / (dz/dx) and (d2z/dx2) / (dz/dx) at each
        //index, where x is the uniform computational coordinate x_j = (j + offset) dr. Null on a uniform grid, in which
        //case derivatives are taken directly in z exactly as before.
        static const std::vector<double>* map_z;
        static const std::vector<double>* map_inv_zx;
        static const std::vector<double>* map_zxx_over_zx;
        static double z_at(int j, double dr, double offset) { return map_z ? (*map_z)[j] : (j + offset) * dr; }

    //public vars are BSSN evolution/gauge variables; privates are auxiliary quantities used in evolution/diagnostic equations
    private:

    bool has_BH = 0;

    bool use_CCZ4;

    double make_tangherlini(double m, double min_chi, double D);
    double refinement_level;

    public:
        std::vector<State> states2;    // composite state (geometry + matter) on this time slice
        std::vector<double> theta; //array of theta-values, only to be allocated if CCZ4 is used

        std::vector<int> refinement_points; //points at which refinement should be halved; to be copied from spacetime version at start of each step

        void read_BS_data(BosonStar& boson_star,int BS_resolution_factor = 1., bool isotropic = 1, bool cell_centered = 0);
        void read_checkpoint(int time, int n_gridpoints);
        void write_slice( std::string file_name = "SliceData.dat");

        int get_refinement_level(int j, std::vector<int>& refinement_points);
        std::vector<bool> active_points; //for now just give each slice a copy of the active_points array; can probably be optimized

        bool smooth_lapse();

        //BSSNState end_state1; //states off the boundary, computed by assuming outward spherical wave propagation and used in the evolution of the endpoints via Sommerfeld BCs
        //BSSNState end_state2;

        double R;
        //finite-difference stencil at one index: the five indices (origin mirrors and outer one-sided / clamped stencils
        //applied), the spacing, and which values must be sign-flipped for odd-parity variables
        struct DerivStencil { int J[5]; double h, h2; int outer_pos; bool flip0, flip1; int index; }; //h2 = pow(h, 2), as used by fivePointDeriv
        //chain rule on a non-uniform grid: converts x-derivatives at index j to z-derivatives (no-op when map_inv_zx is null)
        static double to_z_deriv(int j, int order, double dx1, double dx2)
        {
            const double iz = (*map_inv_zx)[j];
            return (order == 1) ? dx1 * iz : (dx2 - (*map_zxx_over_zx)[j] * dx1) * iz * iz;
        }
        void build_stencil(int index, DerivStencil& st) const;
        double d_z_with(bssn_var var, const DerivStencil& st, int order) const; //derivative from a prebuilt stencil
        double d_z(bssn_var var, int index, int order); //takes z derivative of a BSSN variable on the current slice centred on given index
        double d_zz(bssn_var var, int index);  //second z-derivative, basically syntactic sugar for d_z(var, index, 2)

    friend class Spacetime; //Spacetime should be able to access private BSSNSlice members
    friend BSSNSlice operator+(const BSSNSlice& slice1, const BSSNSlice& slice2);
    friend BSSNSlice operator*(double c, const BSSNSlice& slice);

};

//holds state information for entire spacetime, and auxiliary quantities on current slice.
class Spacetime
{
    public:
        // Initialize CSF model with this spacetime context
        Spacetime();
        std::vector<BSSNSlice> slices;//vector of entire time slices

        
        void initialize(BosonStar& boson_star, bool skip_read = false);// If skip_read is true, do not read BSParams.par again (use existing in-memory settings).
        void write_diagnostics(std::string file_name = "Diagnostics.dat");
        void evolve();
        void write_current_slice( std::string file_name = "SliceData.dat");
        //void read_isotropic_data();

        void halve_resolution();
        void fourier_transform_A0();

        // Apparent horizon search on a given slice.
        // Returns -1 if not found; otherwise the outermost radius (code units) where the AH condition holds.
        double apparent_horizon_search(const BSSNSlice* slice_ptr);

        // Critical search: tune a member parameter by bisection so that hi is supercritical and lo is subcritical.
        // The tuning_param reference should typically bind to a Spacetime member (e.g., a perturbation amplitude).
        // in case initialize() overwrites it via params. Exits the program upon success or failure.
        void tune_to_critical(double& tuning_param, double hi_guess, double lo_guess, BosonStar* bs);

        double slice_mass(BSSNSlice* slice_ptr);
        // Misner-Sharp mass m = (n Omega_n / 16 pi) R^{n-1} (1 - nabla_a R nabla^a R), n = D - 2, R the areal radius.
        // ms_mass_at_point is local (no MPI); slice_ms_mass evaluates it at the active gridpoint nearest z = r_frac * R
        // (R = evolution-domain outer radius) and is collective under MPI.
        double ms_mass_at_point(BSSNSlice* slice_ptr, int j);
        double slice_ms_mass(BSSNSlice* slice_ptr, double r_frac);
        double ms_radius_frac = 0.25;
        double flux_z1 = -1., flux_z2 = -1., flux_z3 = -1.; // extraction radii (coordinate z) for the charge-flux diagnostic; <0: 0.3, 0.5, 0.8 of the evolved radius   // extraction radius of the reported MS mass (constraint_norms.dat, supercritical.dat)
        double ms_bc_radius_frac = 0.8; // extraction radius of the MS mass M_bc used in the Sommerfeld asymptotics
        bool output_ms_profile = 0;     // if true, write the MS mass profile and its complex/real-field parts (cumulative from the
                                        // centre) as the last three columns of Diagnostics.dat
        bool gamma_constraint_BC = 1;   // if true, outer BC on Gamma^z preserves G^z = Gamma^z - Gamma^z(h) instead of Sommerfeld
        int KO_outer_cutoff = 10;           // no KO dissipation at the outermost KO_outer_cutoff points (in units of the local
                                            // resolution); 3 reproduces the old behaviour, which destabilises CCZ4 (slow global Theta/K mode)
        double k1_theta_inner_factor = 1.; // CCZ4: factor on the kappa1 damping of the Theta equation inside inner_damp_frac * R_AH
                                           // (0 reduces the puncture-driven horizon-mass drift by ~30%); 1 = unchanged
        double inner_damp_frac = 0.6;      // switch radius for that scaling as a fraction of the apparent-horizon radius
        //non-uniform radial grid: a uniform computational coordinate x (spacing dr = R / (n_gridpoints - 1)) is mapped to
        //the physical radius z by dz/dx = 1 / (1 + exp(grid_beta x^2 + grid_delta)) (cf. Jimenez-Vazquez & Alcubierre,
        //arXiv:2206.01389, Eq. 42), giving spacing ~ dr / (1 + e^grid_delta) at the origin and dz/dx -> 1 far out.
        //Derivatives are taken in x and converted with the chain rule. R is then the computational extent.
        bool nonuniform_grid = 0;
        bool cfl_dt = 0;               //variable time step from the local characteristic speeds (see cfl_time_step)
        double cfl_dt_max_factor = 20.; //cfl_dt: cap on dt in units of courant_factor * (smallest spacing)
        double cfl_time_step(const BSSNSlice& sl);
        int ricci_track_steps = 0;    //critical studies: if > 0, update the max 4-Ricci scalar every this many steps (else only
                                      //when Diagnostics.dat is written, as before)
        double ricci_min_time = 10.;  //critical studies: the recorded max 4-Ricci scalar ignores times before this
        double grid_delta = 5.;
        double grid_beta = -1.;
        std::vector<double> z_coord, inv_zx_coord, zxx_over_zx_coord, zx_coord; //per index; empty on a uniform grid
        void fill_grid_map();                       //fills the arrays above and points the BSSNSlice statics at them
        double grid_map_g(double x) const;          //dz/dx
        double grid_map_r(double x) const;          //z(x), by Gauss-Legendre quadrature from the nearest node below
        double gl_integral(double a, double b) const; //int_a^b (dz/dx) dx
        double zpos(int j) const { return nonuniform_grid ? z_coord[j] : (j + grid_offset) * dr; } //physical radius of index j
        bool constraints_from_metric = 1;   // report the Hamiltonian constraint with the Ricci scalar built from the metric alone
                                            // (Gamma(h) in place of the evolved Gamma-tilde / Gamma-hat, no Z terms)
        double KO_chi_outer_frac = 0.5;     // CCZ4 only: KO dissipation on chi tapered to zero beyond this fraction of the outer
                                            // radius (chi is a zero-speed field; dissipating it in the outer region drives a slow
                                            // global Theta / K mode at weak damping). <= 0: no taper
        double shift_taper_frac = 0.8;      // with CPBCs and an evolving shift: the Gamma-driver coupling gamma_fac is tapered to zero
                                            // beyond this fraction of the outer radius, so the shift decays there (the CPBC analysis
                                            // assumes zero shift at the boundary). <= 0: no taper
        bool constraint_preserving_BCs = 1; // Alcubierre & Torres (arXiv:1407.8529) CPBCs, extended to CCZ4 and general D
        void constraint_preserving_BC(BSSNSlice& rhs, int res_fac, BSSNSlice* slice_ptr, const BSSNState interior_rhs[2],
                                      const double interior_theta_rhs[2]);
        double slice_charge(BSSNSlice* slice_ptr);

        double ricci_4_val(int j) const; // Compute the 4D Ricci scalar at a grid point
        double ricci_4_matter(int j) const; // Compute the 4D Ricci scalar via R = -8*Pi*T
        double get_ah_mass() const;
        void get_ah_charge(double& Q_ah, double& R_ah_areal) const;
        // extraction spheres (charged runs): Gauss charge, outward matter-charge flux and MS + field mass at z = flux_z[k]
        void flux_extract(BSSNSlice* slice_ptr, double Qg[3], double F[3], double Mf[3]);
        double flux_z[3] = {-1., -1., -1.};
        double flux_Q0[3] = {0., 0., 0.}, flux_int[3] = {0., 0., 0.}, flux_prev[3] = {0., 0., 0.};
        double flux_Qg[3] = {0., 0., 0.}, flux_M[3] = {0., 0., 0.};

        bool critical_study; // whether to perform critical study analysis (bisection etc)
        bool critical_gaussian_start = false; // if true (with critical_study), tune perturb_amp using gauss_initialize sequence instead of real_amp
        double past_super_time = 0.0; // if > 0, continue evolving this long after horizon detection before ending a supercritical run
        double super_ah_radius = 0.0; // AH radius captured at end of supercritical run (past_super_time after detection)
        double super_M = 0.0; // ADM mass captured at end of supercritical run
        double super_ah_mass = 0.0; // AH mass captured at end of supercritical run
        double super_ms_mass = 0.0; // Misner-Sharp mass captured at end of supercritical run
        int critical_state; // to be tracked by critical study handler: 0 for subcritical, 1 for supercritical
        double critical_eps; // tolerance for critical parameter
        double hi_guess;
        double lo_guess;
        double real_amp;       // amplitude of real field
        double sub_min_time;   // minimum time before declaring subcritical based on amplitude decrease
        double subcritical_time; // if no AH by this time, assume subcritical in critical study
        double ricci_4_ctr_max; //maximum 4D Ricci scalar at grid center over evolution, for critical study diagnostics
        double ricci_4_grid_max = 0.0; //maximum of ricci_4_matter over the whole grid, updated by write_diagnostics
        bool fill_subcritical = false; //whether to add additional subcritical runs after tuning complete
        double A_thresh; //if A_ctr larger than this, designate supercritial.

        double E_phi; // complex scalar field energy
        double E_psi; // real scalar field energy
        double M_ms_phi; // complex-field part of the Misner-Sharp mass, Omega_n int R^n (rho R' - j_z R K^theta_theta) dz
        double M_ms_psi; // real-field part of the Misner-Sharp mass (same integral with the real field's rho, j_z)
        void ms_split_integrand(BSSNSlice* slice_ptr, int j, double& f_phi, double& f_psi); // integrands of the two parts at j
        
        void compute_scalar_energies(BSSNSlice* slice_ptr); // Compute scalar-field energies on a given slice and store in E_phi/E_psi

    //auxiliary variables held on a particular time slice-- CONVENTION: upper/lowercase r,w denote upstairs/downstairs indices where relevent
    private:
        friend class ComplexScalarField; // allow matter models to access potential V, dV
        friend class RealScalarField;    // allow RSF to access spacetime internals (e.g., D, min_z)
        friend class ChargedScalarField; // charged scalar + Maxwell model: V, dV, D, min_z

        // Matter model instances reused across evaluations to avoid per-point construction
        ComplexScalarField csf_model;
        RealScalarField    rsf_model;
        ChargedScalarField chsf_model;   // used instead of csf_model when charged = 1

    public:
        // Charged boson stars (charged = 1): the complex field is minimally coupled to a Maxwell field with coupling q_charge.
        // Initial data are read from charged_BSdata.dat (see charged_bs/make_charged_id.py) via BosonStar::read_charged_data.
        bool charged = 0;
        double q_charge = 0.;
        double Gauss_L2 = 0.;           // L2 norm of the Gauss constraint (normalised by 4 pi |rho_e| at the centre initially)
        double rho_e0_init = 1.;
        double slice_electric_charge(BSSNSlice* slice_ptr); // Q = int rho_e dV (collective)
        // D_i V^i = (1/W) d_z (W V^z), W = z^n sqrt(gamma), on the current slice at index, for V^z = E^z (var = v_E_z)
        // or V^z = A^z = chi h^zz A_z (var = v_A_z); (n + 1) d_z V^z at the origin
        double maxwell_divergence(bssn_var var, int index);
        double E_em = 0.;               // electromagnetic field energy int rho_em dV (in compute_scalar_energies)
    private:
        std::vector<double> Gauss;      // Gauss constraint D_i E^i - 4 pi rho_e
        std::vector<double> rho_e;      // charge density
        BSSNSlice* current_slice_ptr; //pointer to current slice, updated on each time step
        
        double D;

        bool use_CCZ4; //0 for BSSN, 1 for CCZ4
        double c1; //CCZ4 damping params
        double c2;
        double c3 = 0.5;          // CCZ4 kappa3 (1 = fully covariant shift terms); was implicitly 1 + 1.5 sigma_BSSN before
        double k1_outer = 0., k1_outer_zmin = -1.; //with k1_zmax: kappa1 = k1_outer beyond k1_outer_zmin
        double theta_damping_factor = -1.; //CCZ4: KO strength for Theta only (< 0: same as damping_factor)
        //periodic constraint re-solve in the core (constraint_resolve): every cr_interval (> 0) time units, for z < cr_zmax
        //(all points must be on the finest refinement level), reset Gamma-tilde to Gamma(h) and re-solve Gauss (E^z),
        //momentum (A_zz, A_ww) and Hamiltonian (chi) constraints by cr_iters defect-correction sweeps; tanh taper to 0 at cr_zmax
        double cr_interval = -1., cr_zmax = -1., cr_tstart = 0., cr_relax = 1., cr_ham_relax = -1.; //cr_ham_relax > 0: under-relaxation for the Ham sweeps only
        int cr_verbose = 0, cr_iters = 3, cr_gamma = 1, cr_gauss = 1, cr_mom = 1, cr_ham = 1, cr_stop_at_AH = 1;
        double rsf_damping_factor = -1., rsf_ko_zmax = -1.; //KO strength for the real scalar field (< 0: as damping_factor), optionally only at z < rsf_ko_zmax
        double theta_zmax = -1.; //CCZ4: if > 0, Theta is evolved only at z < theta_zmax and relaxed to zero beyond it
        double k1_zmax = -1.; //CCZ4: if > 0, kappa1 damping acts only at z < k1_zmax (tanh taper)
        int KO_vars = 0; //0: KO on all non-Maxwell variables; 1: BSSN variables only; 2: conformal-traceless sector only
        double KO_zmax = -1.; //if > 0, the non-Maxwell KO dissipation acts only at z < KO_zmax (tanh taper)
        double shift_speed_pow = 0.; //if > 0, the whole Gamma-driver rhs (driving and eta damping) is multiplied by (alpha^2 chi)^shift_speed_pow: 1 makes the shift mode luminal in deep potential wells
        double shift_zmax = -1.; //if > 0, the Gamma-driver coupling is tapered to zero beyond z = shift_zmax (tanh, width 0.05 shift_zmax): a shift local to a black hole
        double cn_zmin = 0.; //constraint norms exclude z < cn_zmin (e.g. the stuffed interior of a hairy-BH slice), and rho0_init / rho_e0_init are then maxima over z >= cn_zmin
        double freeze_z = -1.; //if > 0, every evolution rhs is multiplied by 0.5 (1 + tanh((z - freeze_z) / (0.1 freeze_z))): a frozen (effectively excised) black-hole interior inside the throat
        double lapse_freeze_z = -1.; //if > 0, the slicing condition is switched off at z < lapse_freeze_z (rhs of alpha times 0.5 (1 + tanh((z - lapse_freeze_z) / (0.1 lapse_freeze_z)))): freezes the lapse in a black-hole slice's stuffed interior
        double cn_ah_fac = 0.; //if > 0 and an AH exists, constraint norms also exclude z < cn_ah_fac * (AH coordinate radius)
        double Phi_e_inf = 0.; //asymptotic value of Phi_e in its Sommerfeld condition (nonzero in the A_t(r_H) = 0 gauge of hairy-BH data; read from the data file)
        double gamma_damp_zmax = -1.; //if > 0, gamma_damp acts only at z < gamma_damp_zmax (tapered from 0.8 gamma_damp_zmax)
        double gamma_damp = 0.; //rate of the shift-independent damping term -gamma_damp (Gamma^z - Gamma^z(h))
        bool shift_gamma_subtract = 0; //if 1, the Gamma-driver drives Gamma^z towards its initial value instead of 0 (no drift to isotropic-like gauge)
        bool covariant_Z4 = 1;    // if true, kappa1 damping terms are not multiplied by the lapse (needed for punctures)
        bool theta_off; //disable theta evolution, essentially reducing to re-formulated BSSN-- deprecated now

        double one_log_fac;//factor in in 1+log slicing condition, f = one_log_fac / alpha

        bool shock_gauge; //enables shock-avoiding gauge with kappa = shock_fac
        double shock_fac;

        bool stop_on_migrate;
        double lapse_thresh; // central lapse threshold for BH formation trigger

        std::vector<double> h_WW;//inverse metric components
        std::vector<double> h_ZZ;


        std::vector<double> chris_Zww;
        std::vector<double> chris_Zzz;//christoffel symbol components we need in evolution eqns

        //maybe unnecessary!
        /*std::vector<double> chris_zww;
        std::vector<double> chris_wwz;
        std::vector<double> chris_Wwz;*/

        std::vector<double> aux_constraint;//auxiliary constraint times divergence of shift

        std::vector<double> D_zz_alpha; //physical 2nd covariant 3-derivatives of lapste
        std::vector<double> D_ww_alpha;
        std::vector<double> D_zz_alpha_TF;//trace-free versions
        std::vector<double> D_ww_alpha_TF;

        std::vector<double> R_zz; //3D Riemann tensor components and trace-free versions
        std::vector<double> R_ww;
        std::vector<double> R_zz_TF;
        std::vector<double> R_ww_TF;

        std::vector<double>  rho; //energy density
        std::vector<double>  j_z; //momentum density
        std::vector<double>  S_zz; //stress tensor
        std::vector<double>  S_ww;

        std::vector<double>  S_zz_TF; //trace and trace-free parts
        std::vector<double>  S_ww_TF;
        std::vector<double>  S;

        std::vector<double>  theta_Z; //CCZ4 spatial vector z-component

        //Hamiltionian and Momentum constraints, and determinant of h
        std::vector<double>  Ham;      // Hamiltonian constraint with the Ricci terms built from the evolved Gamma variable
        std::vector<double>  Ham_adm;  // reported Hamiltonian constraint (metric-only Ricci if constraints_from_metric)
        std::vector<double>  ham_corr; // Ham - Ham_adm: contamination from (Gamma_evolved - Gamma(h)) and the CCZ4 Z terms
        std::vector<double>  Mom_Z;
        std::vector<double>  det_h;

        bool store_A0;
        std::vector<double>  A0_values; // if store_A0 true will hold an array of central field amplitudes
        std::vector<int> refinement_points; //points at which refinement should be halved
        std::vector<bool> active_points; //determines whether each point needs to be updated; 1 if active 0 if not
        std::vector<double> quad_weights; //radial quadrature weight of each gridpoint: dr * (local spacing of active points), 0 if inactive
        void fill_quad_weights();

        //mesh refinement: inactive points (those skipped in coarser levels) are not evolved, but are refreshed by cubic
        //interpolation from neighbouring active points after every RK stage, so that no stencil reads stale data.
        //Refinement boundary points (points of the refinement pattern whose centred derivative stencil would reach an
        //inactive point) are treated the same way, with a symmetric stencil over active points.
        std::vector<int> refinement_boundary_points;
        struct InactiveStencil { int j; int idx[4]; double w[4]; };
        std::vector<InactiveStencil> inactive_stencils;
        void build_inactive_stencils();
        void fill_inactive_points(BSSNSlice& slice);
        void finalize_refinement(); //drop refinement points that do not fit the final (trimmed) grid and rebuild level arrays

        //Berger-Oliger subcycling (adaptive_timestep = 1): level L (1 = finest, at the origin) is advanced with
        //dt_L = 2^(L-1) dt_fine. Coarse levels step first over owned + buffer points (buffer: coarse-lattice points inside
        //the finer region, so the coarse step is self-contained); finer levels then take two half-steps, reading the coarse
        //neighbours ("zone") from a cubic Hermite interpolant in time; the buffer is finally overwritten by the fine solution.
        struct BOLevel
        {
            int level = 1, res_fac = 1, region_lo = 0, region_hi = 0; //active points with region_lo <= j <= region_hi are owned
            std::vector<int> owned, buffer, comp, zone;               //comp = owned + buffer (points stepped with this level)
            std::vector<int> bdry_stencils;                           //indices into inactive_stencils of the inactive points this level's stencils read
            //Hermite data at the zone points (filled when this level steps; read by the next finer level)
            double t_old = 0., dt = 0.;
            std::vector<State> y_old, f_old, y_new, f_new;
            std::vector<double> th_old, fth_old, th_new, fth_new;
            BSSNSlice k1, k2, k3, k4, fN; //preallocated RHS storage for this level's RK stages / interpolant
        };
        std::vector<BOLevel> bo_levels; //index L - 1
        double dt_fine = 0.;            //finest-level time step when adaptive_timestep is on (dt is then the coarsest step)
        void bo_setup();
        void bo_fill_zone(int L, double tau, BSSNSlice& W);              //W(zone of level L) <- Hermite interpolant at time tau
        void bo_fill_bdry(const BOLevel& lev, BSSNSlice& W);             //spatially interpolate the level's refinement boundary points
        void bo_advance_level(int L, double t_L, double dt_L, BSSNSlice& W);

        std::vector<int> refinement_levels; //lists the refinement levels of each point.

        int last_active_j;//outermost active gridpoint, for bdry purposes

        //some commonly-used derivatives that we store to avoid re-evaluating across update procedure.
        double d_z_chi ;
        double d_z_h_zz;
        double d_z_h_ww;
        double d_z_K;
        double d_z_phi_re;
        double d_z_phi_im;
        double d_z_alpha;
        double d_z_beta;

        double rho0_init; //initial central field energy density
        bool cell_centered; //if true, use cell-centered grid and BCs; else vertex-centered
        double grid_offset; //0.5 for cell-centered, 0 for vertex-centered

        //L2 norms of hamiltonian/momentum constraints
        double Ham_L2;
        double Mom_L2;
        double dtK_L2;
        bool only_BS_violation; // if true, only counts violation inside BS radius r_99 towards Ham/Mom norms

        int max_stored_slices; //will only hold this many previous slices in memory
        int BS_resolution_factor;
        double min_chi;

        double R; //max radius of computational domain
        int n_gridpoints; // number of spatial gridpoints

        // ---- MPI domain decomposition -----------------------------------
        // Populated by init_domain_decomposition() from n_gridpoints + rank/size.
        // In serial builds (no USE_MPI) these degenerate to a single owning
        // rank with global_lo=0, global_hi=n_gridpoints, local_N=n_gridpoints,
        // and ghost slots that are never referenced.
        static constexpr int NGHOST = 3; // widest stencil: 7-point KO dissipation

        int mpi_rank = 0;
        int mpi_size = 1;
        int local_N   = 0; // owned points on this rank (excludes ghosts)
        int global_lo = 0; // global index of first owned point
        int global_hi = 0; // one past last owned point (global index)

        void init_domain_decomposition(); // sets rank/size/local_N/global_lo/global_hi

        // Number of doubles per gridpoint on the wire: 9 BSSN + 4 CSF + 2 RSF + 3 EMF
        static constexpr int NDOF_STATE = 9 + 4 + 2 + 3;

        // Fill left/right NGHOST ghost slots of slice.states2 (and slice.theta
        // when use_CCZ4) with owned data from the left/right neighbor.
        // No-op on interior boundaries where the rank owns the edge (rank 0
        // has no left neighbor; last rank has no right neighbor).
        // Expects slice.states2 sized >= n_gridpoints (replicated full-grid storage model).
        void exchange_ghosts(BSSNSlice& slice);

        // Gather this rank's owned-range doubles into a full-grid buffer on rank 0.
        // local_owned must hold local_N * doubles_per_point contiguous doubles
        // (rank r's global offset is global_lo_r * doubles_per_point). On rank 0,
        // full_buf is resized to n_gridpoints * doubles_per_point and filled;
        // on non-root ranks full_buf is left untouched. Serial builds just copy.
        void gather_owned_to_root(const std::vector<double>& local_owned,
                                  std::vector<double>& full_buf,
                                  int doubles_per_point) const;

        // All-ranks variant: every rank ends up with the full-grid buffer.
        // Used by apparent_horizon_search so all ranks can walk the same indicator array.
        void allgather_owned(const std::vector<double>& local_owned,
                             std::vector<double>& full_buf,
                             int doubles_per_point) const;

        // Collective checkpoint write: all ranks pack + gather; rank 0 writes to file.
        // Passes through to BSSNSlice::write_slice on rank 0 with a scratch slice
        // populated by gathered data, leaving the input slice untouched everywhere.
        void write_checkpoint(BSSNSlice& slice, const std::string& file_name);

        bool owns_origin() const { return mpi_rank == 0; }
        bool owns_outer()  const { return mpi_rank == mpi_size - 1; }

        // Convert between a global gridpoint index and this rank's local
        // slab index. Local layout is [NGHOST ghosts | local_N owned | NGHOST ghosts],
        // so an owned point with global index j has local index (j - global_lo + NGHOST).
        // Iteration bounds over this rank's owned range, in GLOBAL indices.
        // Under the replicated-storage model, arrays are sized n_gridpoints on
        // every rank and each rank only writes indices in [owned_begin, owned_end).
        // Ghost data (from neighbors) lands in the array at global positions
        // [global_lo - NGHOST, global_lo) and [global_hi, global_hi + NGHOST).
        int owned_begin() const { return global_lo; }
        int owned_end()   const { return global_hi; }
        // -----------------------------------------------------------------
        double courant_factor;
        double stop_time;
        double dt;
        double dr;

        double critical_time;

        int start_time;
        int checkpoint_time;
        int dump_time = 0;

        //inherited BS parameters
        double sigma;
        double mu;
        double lambda;
        bool solitonic;
        double omega;
        bool isotropic; //whether we will use isotropic coordinates (otherwise polar-areal)
        double M;
        double M_bc = 0.; // mass used by the Sommerfeld asymptotics: Misner-Sharp mass at ms_radius_frac * R
        double r_99;

        double sigma_BSSN; //multiplier of constraint term in the gamma evolution equation
        double eta; //gamma driver condition parameter
        double gamma_fac; //factor on gamma in the gamma-driver condition; usually 0.75
        double damping_factor; //multiplier for kreiss-oliger damping
        double em_damping_factor = -1.; //KO multiplier for the Maxwell variables only (< 0: use damping_factor)
        int matter_cpbc = 0; //scalar-field outer BCs (needs constraint_preserving_BCs): 0 Sommerfeld on (phi, K_phi) and (psi, K_psi) at both outer points; 1 interior equations at the second point and for phi, psi at the outermost point, Sommerfeld only on K_phi, K_psi there (keeps d_t phi = -2 alpha K_phi + ... exact, so the matter equations of motion, hence div T = 0 and charge conservation, hold except in one equation at one point)
        int matter_bc_speed = 0; //Sommerfeld speed for the scalar fields (and Maxwell with em_cpbc = 0): 0 = 1 (flat space); 1 = local radial light speed alpha sqrt(chi / h_zz) (removes the reflection of outgoing pulses, ~ (1 - v) / 2 in amplitude)
        int em_cpbc = 0; //Maxwell outer BCs (needs constraint_preserving_BCs): 0 Sommerfeld on A_z, E^z, Phi_e; 1 E^z by its own (zero-speed) equation, Sommerfeld on A_z, Phi_e; 2 as 1 + Sommerfeld only on the incoming Lorenz-gauge characteristic Phi_e - sqrt(gamma^zz) A_z
        bool em_damp_E = 1; //if 0, the Maxwell KO acts on A_z and Phi_e only (E^z is left undissipated so Gauss is not degraded)
        int write_interval;
        int write_CN_interval;
        double min_z; //minimum z-value below which z-> regularizations will be used
        bool evolve_shift; //if false, shift is forced to be zero
        bool try_K_fix; //if true, will attempt to manipulate initial field momenta to satisfy Hamiltonian constraint
        bool run_quietly;
        bool read_thinshell;
        double cutoff_frac;
        bool spatially_varying_BC;

        bool run_spacetime_solver;
        bool BS_perturbed;
        bool make_tangherlini;
        bool wave_mode; //testing purposes only, converts to wave eq'n solver

        bool adaptive_timestep; // whether to use adaptive timestep based on refinement level

        // Optional massless real scalar field configuration (injected before evolution)
        bool add_real_field;   // whether to add a real scalar field pulse before evolution
        double real_sigma;     // Gaussian width (sigma)
        double real_center;    // Gaussian center position

        void read_parameters(bool quiet = 0); //read auxiliary parameters

        void auxiliary_quantities_at_point(BSSNSlice* slice_ptr, int j);
        void compute_auxiliary_quantities(BSSNSlice* slice_ptr, bool derivatives_computed = 0);
        //point_list: evaluate only at these indices (Berger-Oliger level steps); do_outer_BC: apply the outer boundary condition
        BSSNSlice slice_rhs(BSSNSlice* slice_ptr, int skipped_levels = 0, const std::vector<int>* point_list = nullptr, bool do_outer_BC = true);
        //same, writing into preallocated storage (entries outside point_list are left untouched)
        void slice_rhs_into(BSSNSlice* slice_ptr, BSSNSlice& rhs, int skipped_levels, const std::vector<int>* point_list, bool do_outer_BC);
        //per-point weights of the shift taper and of the CCZ4 outer chi-dissipation taper (fixed in time; filled in evolve())
        std::vector<double> shift_taper_w, chi_ko_w;
        std::vector<double> c_chris_Z0; //Gamma^z of the first slice the shift sees (shift_gamma_subtract)
        void fill_taper_weights();
        void make_A_traceless(BSSNSlice* slice_ptr);
        void compute_diagnostics(BSSNSlice* slice_ptr);
        void update_outer_boundary(double time_step);
        void fix_initial_field_mom();
        std::vector<double> ham_init_rhs(double r, double chi, double eta, double x = -1.); //x >= 0: non-uniform grid, interpolate in x
        void solve_initial_ham(bool quiet = false);
        void constraint_resolve(BSSNSlice* slice_ptr, double t);
        void prepare_ham_solve(); //EXPERIMENTAL: try to return to pure isotropic coords + solve Ham constraint mid-run
        void resize_temp_arrays();
        void add_spacetime_pert(double a, double k, double center);
        // Add a massless real scalar Gaussian to rsf on a slice (psi gaussian, K_psi=0)
        void add_real_gaussian(BSSNSlice& slice);

    // Compute RK4 update slice with optional outer refinement-level preservation.
    // If skipped_levels == 0, update_slice is set to (dt/6)*(s1 + 2*s2 + 2*s3 + s4).
    // If skipped_levels > 0, the outermost 'skipped_levels' refinement levels keep their
    // existing values in update_slice, while interior points are set to the RK4 combination.
    void get_update_slice(const BSSNSlice& s1,
                  const BSSNSlice& s2,
                  const BSSNSlice& s3,
                  const BSSNSlice& s4,
                  BSSNSlice& update_slice,
                  double dt,
                  int skipped_levels);

    // result[j] = base[j] + c * rhs[j] on this rank's owned range [owned_begin, owned_end).
    // Non-owned slots of result are left untouched (callers must ensure exchange_ghosts
    // is called before any reads of result's ghost zones). In serial mode owned range
    // covers the full grid, so behavior matches the full-grid BSSNSlice operator+/* .
    void slice_axpy(BSSNSlice& result, const BSSNSlice& base, double c, const BSSNSlice& rhs);

        void fill_active_points();
        void fill_refinement_levels();
        void compute_dtK(int time_index);

        // Apply high-order damping at gridpoint j: updates rhs arrays in place
        void apply_damping_at_point(int j,
                        BSSNSlice* slice_ptr,
                        std::vector<State>& rhs_states2,
                        std::vector<double>& rhs_theta);

        // Apply Sommerfeld-like outer boundary conditions to rhs
        void sommerfeld_BC(BSSNSlice& rhs, int res_fac_outer, BSSNSlice* slice_ptr);
        void maxwell_cpbc(BSSNSlice& rhs, int res_fac, BSSNSlice* slice_ptr, const EMF em_interior_rhs[2]);

        double ah_indicator_at(const BSSNSlice* slice_ptr, int j); // Helper for AH search.
        double ah_radius; //stores radius of apparent horizon when found
        double do_ah_search; //flag to enable/disable apparent horizon search each timestep
        int AH_search_steps = 25;

        double V(const double A);
        double dV(const double A);

        // Tangherlini mass parameter mu (f = 1 - mu / r^{D-3}) corresponding to ADM mass M
        double tangherlini_mu() const;

        double chi_asymp(double r); 
        double alpha_asymp(double r);

        double d_chi_asymp(double r);
        double d_alpha_asymp(double r);

        // asymptotic conformal metric and contracted conformal Christoffel (nontrivial only for areal coordinates)
        double h_zz_asymp(double r);
        double h_ww_asymp(double r);
        double chris_Z_asymp(double r);
        double d_h_zz_asymp(double r);
        double d_h_ww_asymp(double r);
        double d_chris_Z_asymp(double r);

        double d_z(bssn_var var, int index, int order); //just syntactic sugar to call d_z, d_zz on current slice
        double d_zz(bssn_var var, int index);
        //one-entry cache of the stencil at the last (slice, index) used by d_z / d_zz: the RHS evaluates ~24 derivatives
        //per point, so the index set is built once per point instead of once per call
        BSSNSlice::DerivStencil deriv_cache;
        double deriv_vals[N_BSSN_VARS][5];                 //stencil values of every variable at the cached point (parity applied)
        const BSSNSlice* deriv_cache_slice = nullptr;
        int deriv_cache_index = -1, deriv_cache_n = -1, deriv_cache_frf = 0, deriv_cache_fbj = -1;
        double deriv_cache_R = -1.;

        double test_ctr;
};




#endif /*EVOLUTIONVARIABLES*/
