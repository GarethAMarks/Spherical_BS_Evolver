#ifndef SPACEDIM
#define SPACEDIM 3
#endif

#ifndef BOSONSTAR_CPP_
#define BOSONSTAR_CPP_

#include "BosonStar.h"
#include "mathutils.h"
#include "mpi_helpers.h"
#include "spline.h"
#include <sstream>
#include<iomanip>

using namespace std;


//overloads for addition/subtraction/scalar multiplication of fieldstate vars, useful for simplifying RK4 evolution code
FieldState operator+(const FieldState& s1, const FieldState& s2)
{
    return FieldState{s1.A + s2.A, s1.X + s2.X, s1.phi + s2.phi, s1.eta + s2.eta};
}

FieldState operator-(const FieldState& s1, const FieldState& s2)
{
    return FieldState{s1.A - s2.A, s1.X - s2.X, s1.phi - s2.phi, s1.eta - s2.eta};
}

FieldState operator*(double c, const FieldState& s)
{
    return FieldState{c * s.A, c * s.X, c * s.phi, c * s.eta};
}

//potential and its  derivative (wrt |phi|^2)
double BosonStar::V( const double A)
{
    if (!solitonic)
        return mu * mu * A * A + lambda * pow(A,4);

    else
        return mu * mu * A * A * pow((1. - 2. * pow(A / sigma, 2)), 2) + lambda * pow(A,4);

}

double BosonStar::dV( const double A)
{
    if (!solitonic)
        return mu * mu + 2 * A * A * lambda;

    else
        return mu * mu - 8. * mu * mu * pow(A / sigma, 2) + 12. * mu * mu * pow(A / sigma, 4) + 2 * A * A * lambda ;

}

double BosonStar::ddV( const double A)
{
    if (!solitonic)
        return 2. * lambda;

    else
        return - 8. * mu * mu * pow(1. / sigma, 2) + 24. * mu * mu * A * A * pow(1. / sigma, 4) + 2.* lambda ;

}

//read parameters in from file BSParams.par. TODO: default values
void BosonStar::read_parameters(bool quiet)
{
    ifstream params{ "BSParams.par" };

    // Print an error and exit if file cannot open
    if (!params)
    {
        std::cerr << "Could not open BSParams.par\n";
        abort();
    }

    string current_line{};

    while (getline(params, current_line))
    {
        fill_parameter(current_line, "D = ", D, quiet);
        fill_parameter(current_line, "mu = ", mu, quiet);
        fill_parameter(current_line, "lambda = ", lambda, quiet);
        fill_parameter(current_line, "solitonic = ", solitonic, quiet);
        fill_parameter(current_line, "G = ", G, quiet);
        fill_parameter(current_line, "sigma = ", sigma, quiet);
        fill_parameter(current_line, "eigen = ", eigen, quiet);
        fill_parameter(current_line, "alpha_central = ", alpha_central, quiet);
        fill_parameter(current_line, "A_central = ", A_central, quiet);
        fill_parameter(current_line, "frequency_guess = ", frequency_guess, quiet);
        fill_parameter(current_line, "freq_epsilon = ", freq_epsilon, quiet);
        fill_parameter(current_line, "isotropic = ", isotropic, quiet);
        fill_parameter(current_line, "r_match_fac = ", r_match_fac, quiet);

        fill_parameter(current_line, "R = ", R, quiet);
        fill_parameter(current_line, "courant_factor = ", courant_factor, quiet);
        fill_parameter(current_line, "n_gridpoints = ", n_gridpoints, quiet);
        fill_parameter(current_line, "stop_time = ", stop_time, quiet);
        fill_parameter(current_line, "uniform_data = ", uniform_data, quiet);
        fill_parameter(current_line, "thinshell_res_fac = ", thinshell_res_fac, quiet);
        fill_parameter(current_line, "perturb = ", perturb, quiet);
        fill_parameter(current_line, "perturb_amp = ", perturb_amp, quiet);
        fill_parameter(current_line, "perturb_spread = ", perturb_spread, quiet);
        fill_parameter(current_line, "perturb_center = ", perturb_center, quiet);
        fill_parameter(current_line, "mirror_gaussian = ", mirror_gaussian, quiet);
        fill_parameter(current_line, "gaussian_start = ", gaussian_start, quiet);

        // Optional real scalar field parameters
        fill_parameter(current_line, "add_real_field = ", add_real_field, quiet);
        fill_parameter(current_line, "real_amp = ", real_amp, quiet);
        fill_parameter(current_line, "real_sigma = ", real_sigma, quiet);
        fill_parameter(current_line, "real_center = ", real_center, quiet);
        fill_parameter(current_line, "write_column_files = ", write_column_files, quiet);

        fill_parameter(current_line, "enforced_freq = ", enforced_freq, quiet);
        fill_parameter(current_line, "pert_only = ", pert_only, quiet);
        fill_parameter(current_line, "cycle_only = ", cycle_only, quiet);
        fill_parameter(current_line, "A0 = ", A0, quiet);
        fill_parameter(current_line, "dA = ", dA, quiet);
        fill_parameter(current_line, "n_stars = ", n_stars, quiet);
        fill_parameter(current_line, "charged = ", charged, quiet);
    }
}

//right-hand side of the EKG system of equations
FieldState BosonStar::state_RHS(const double radius, const long double frequency, FieldState  s, bool asymptotic_region, bool given_A)
{
    //enforce minimum radius epsilon if needed
    double epsilon = 0.0000001;
    double r = ((radius == 0.) ? epsilon : radius);

    //helper terms that appear multiple times / should be zeroed at r = 0
    double T1 = 0.5 * (D - 3.) * (s.X * s.X - 1) / r;
    double T2 =  s.eta * s.eta + frequency * frequency * s.A * s.A / exp(2 * s.phi) ;
    double T3 = s.eta / r;

    double F1 = 4. * M_PI * G * r * s.X * s.X / (D - 2.);

    //zero out terms that should be zeroed at origin as eta = 0, X = 1 there
    if (radius == 0.)
        {T1 = 0; T3 = 0;}

    double dPhi = T1 + F1 * (T2 - V(s.A));
    double eta_corr = (radius == 0.) ? (1. / (D - 1.)) : 1.;

    //in the asymptotic region, evolve phi and X normally but do not update A, eta (these will be hard-coded to asymptotic expressions)
    if (asymptotic_region)
    {
        return  FieldState{0., s.X * ( F1 * (T2 + V(s.A)) - T1 ), dPhi, 0.};
    }
    else if (given_A) //return RHS of field state variables outside of asymptotic region, A excepted
    {
        return  FieldState{0, s.X * ( F1 * (T2 + V(s.A)) - T1 ), dPhi,
        static_cast<double>(eta_corr *(-(D - 2.) * T3 - s.eta * dPhi + s.X * s.A * (dV(s.A) - frequency * frequency  / exp(2 * s.phi)))) };
    }

    else //return RHS of field state variables outside of asymptotic region
    {
        return  FieldState {s.X * s.eta, s.X * ( F1 * (T2 + V(s.A)) - T1 ), dPhi,
        static_cast<double>(eta_corr * (-(D - 2.) * T3 - s.eta * dPhi + s.X * s.A * (dV(s.A) - frequency * frequency  / exp(2 * s.phi))))};
    }
}

//returns the small-r expansion in X and alpha, currently to 2nd order. Improves accuracy for D > 4 to use this at second-to-innermost gridpoint.
FieldState BosonStar::state_expansion(const double radius, long double frequency)
{

    const double& r = radius, A0 = A_central, alpha0 = alpha_central;
    double fac_1 = frequency * frequency * A_central * A_central / (alpha_central * alpha_central);

    double X2 = 8. * M_PI * fac_1 / ((D -  2.) * (D - 1.));
    double alpha2 = alpha_central * ( 0.5 * (D - 3.) * X2 + 4. * M_PI * fac_1) / (D - 2.);

    double A2 = (fac_1 - A_central * dV(A_central)) / (1. - D);

    double X4 = (144*M_PI*alpha0 * alpha0 * alpha0*(X2*r*r+2./3.)*V(A0)+96*A0*A2*dV(A0)*M_PI*r*r*
    alpha0 * alpha0 * alpha0+(((-9*D*D+45*D-54)*X2 * X2+96*M_PI*A2 * A2)*r*r-12*X2*(-1+D)*(D-2))*
    alpha0 * alpha0 * alpha0+96*frequency*frequency*M_PI*((3./2.*X2*A0+A2)*r*r+A0)*A0*alpha0-96*A0*A0*M_PI*frequency*frequency*r*r*alpha2)/(D-2)/(alpha0 * alpha0 * alpha0)/(r*r)/(1+D);

    double alpha4 = 0.25*(-48*(2*(X2*r*r+1)*alpha0+alpha2*r*r)*M_PI*alpha0 * alpha0*V(A0)
    -96*A2*A0*dV(A0)*M_PI*r*r*alpha0 * alpha0 * alpha0+((3*(D*D-5*D+6)*X2 * X2+96*M_PI*A2 * A2+D*D*
    X4-5*D*X4+6*X4)*r*r+12*X2*(D-2)*(D-3))*alpha0 * alpha0 * alpha0+6*(-4+(D-3)*X2*r*r)
    *alpha2*(D-2)*alpha0 * alpha0+96*A0*M_PI*frequency*frequency*((A0*X2+A2)*r*r+A0)*
    alpha0-48*A0*A0*M_PI*frequency*frequency*r*r*alpha2)/(alpha0 * alpha0)/(D-2)/(r*r);

    // currently 4th-order in X, alpha; 2nd-order in A, eta
    return FieldState{A_central + 0.5 * A2 * r * r,
                         1. + 0.5 * X2 * r * r + X4 * pow(r,4.) / 24.,
                        log(alpha_central + 0.5 * alpha2 * r * r + alpha4 * pow(r,4.) / 24.),
                        A2 * r
                        };
}

// Skeleton RHS for evolution including a real scalar field. User will fill physics here.
FieldState BosonStar::rsf_RHS(const double radius, long double frequency, FieldState s)
{
    //enforce minimum radius epsilon if needed
    double epsilon = 0.0000001;
    double r = ((radius == 0.) ? epsilon : radius);
    double rsf_deriv = -real_amp * (r - real_center) / (real_sigma * real_sigma)
                            * exp(-0.5 * (r - real_center) * (r - real_center) / (real_sigma * real_sigma));
    FieldState return_state = state_RHS(radius, frequency, s, 0, 0); //get the RHS contributions from the complex scalar field alone, to preserve these in the solve for X and phi below
    
    return_state.phi += 4. * M_PI / (D - 2.) * r * rsf_deriv * rsf_deriv; //add contribution of real scalar field to X' RHS
    return_state.X += 4. * M_PI * r * s.X / (D - 2.) * rsf_deriv * rsf_deriv; 
    
    return return_state;
}

// Fill rsf_array from real_* parameters and re-solve for metric variables X and phi
// while preserving state.A and state.eta. Returns true on success, false if NaNs
// were encountered during the RK4 solve.
bool BosonStar::resolve_with_rsf()
{
    // Ensure rsf_array has correct size
    rsf_array.resize(n_gridpoints);

    double dr = R / (n_gridpoints - 1);

    // Guard against degenerate sigma
    if (real_sigma == 0.0)
    {
        for (int j = 0; j < n_gridpoints; ++j) rsf_array[j] = 0.0;
    }
    else
    {
        for (int j = 0; j < n_gridpoints; ++j)
        {
            double r = j * dr;
            rsf_array[j] = real_amp * exp(-0.5 * (r - real_center) * (r - real_center) / (real_sigma * real_sigma));
        }
    }

    // Store original A and eta to preserve them after the metric solve
    std::vector<double> A_vals(n_gridpoints), eta_vals(n_gridpoints), X_vals(n_gridpoints);
    for (int j = 0; j < n_gridpoints; ++j)
    {
        A_vals[j] = state[j].A;
        eta_vals[j] = state[j].eta;
        X_vals[j] = state[j].X;
    }

    // RK4-like solve for X and phi using rsf_RHS as RHS provider
    FieldState s1, s2, s3, s4;

    for (int j = 0; j < n_gridpoints - 1; ++j)
    {
        double r = j * dr;

        s1 = rsf_RHS(r, omega, state[j]);
        s2 = rsf_RHS(r + dr / 2., omega, state[j] + 0.5 * dr * s1);
        s3 = rsf_RHS(r + dr / 2., omega, state[j] + 0.5 * dr * s2);
        s4 = rsf_RHS(r + dr, omega, state[j] + dr * s3);

        // update full state but we'll restore A and eta below
        state[j + 1] = state[j] + (dr / 6.0) * (s1 + 2.0 * s2 + 2.0 * s3 + s4);

        // Restore original matter values
        state[j + 1].A = A_vals[j + 1];
        state[j + 1].eta = eta_vals[j + 1] * X_vals[j + 1] / state[j + 1].X; 

        if (isnan(state[j].A) || isnan(state[j].X) || isnan(state[j].phi) || isnan(state[j].eta))
        {
            //cerr << "State values have become nan on step " << j << endl;
            return false;
        }
    }

    //offset all phi values by phi_shift, equivalent to rescaling lapse by exp(phi_shift), and store new combined mass
    double phi_shift = -log(state[n_gridpoints - 1].X) - state[n_gridpoints - 1].phi;
    rescale_lapse (phi_shift);
    M_total = m(n_gridpoints - 1);
    return true;
}

void BosonStar::rk4_solve (const long double freq)
{
    state = {FieldState{A_central, 1.0, log(alpha_central), 0.0 }};
    radius_array = {0.};

    blowup_point = n_gridpoints; //make this 1 larger than max possible value to start, in case solution does not break

    state.resize(n_gridpoints);
    radius_array.resize(n_gridpoints);

    //cout << " \nInitialized state "  << endl;

    double dr = R / (n_gridpoints - 1);
    //double dt = dr * courant_factor;

    //inter-level state values for RK4 evolution
    FieldState s1, s2, s3, s4;

    //fill in grid using RK4 scheme
    for (int j = 0; j < n_gridpoints - 1; j++)
    {
        double r = j * dr;

        //something like this may be strictly necessary, but it doesnt seem important at current order of expansion.
        if (D > 100. && j < 1.)
        {
            s1 = state_RHS(r, freq, state[j], 0);

            FieldState t1 = state[j] + 0.5 * dr * s1;
            FieldState r2_state = state_expansion(r + 0.5 * dr, freq);
            t1.X =  r2_state.X;
            t1.phi = r2_state.phi;

            s2 = state_RHS(r + dr / 2., freq, t1, 0);

            FieldState t2 = state[j] + 0.5 * dr * s2;
            t2.X =  r2_state.X;
            t2.phi = r2_state.phi;

            s3 = state_RHS(r + dr / 2., freq, t2, 0);

            FieldState t3 = state[j] + 0.5 * dr * s3;
            FieldState r_state = state_expansion(r + dr, freq);
            t3.X =  r_state.X;
            t3.phi = r_state.phi;

            s4 = state_RHS(r + dr, freq, t3, 0);

            //update state variables and radius array
            state[j + 1] = state[j] + (dr / 6.) * (s1 + 2 * s2 + 2 * s3 + s4);
            radius_array[j + 1] = (j + 1) * dr;

        }
        else
        {
            s1 = state_RHS(r, freq, state[j], 0);
            s2 = state_RHS(r + dr / 2., freq, state[j] + 0.5 * dr * s1, 0);
            s3 = state_RHS(r + dr / 2., freq, state[j] + 0.5 * dr * s2, 0);
            s4 = state_RHS(r + dr, freq, state[j] + dr * s3, 0);

            //update state variables and radius array
            state[j + 1] = state[j] + (dr / 6.) * (s1 + 2 * s2 + 2 * s3 + s4);
            radius_array[j + 1] = (j + 1) * dr;
        }


        //use series expansions for X, Phi near origin for D > 4: this seems to be sufficient for now
        if (D > 4. && j < 1.)
        {
            FieldState small_state = state_expansion(r + dr, freq);

            // replace near-origin values with small-radius series expansion
            state[j + 1].X = small_state.X;
            state[j + 1].phi = small_state.phi;
        }

        //cout << "A = " << state[j].A << ", X = " << state[j].X << ", phi = " << state[j].phi << ", eta = " << state[j].A << ", m = " <<  r  / 2. * (1 - (1 / (state[j].X * state[j].X)))<< endl;

        if (isnan(state[j].A) || isnan(state[j].X) || isnan(state[j].phi) || isnan(state[j].eta))
        {
            //cerr << "State values have become nan on step " << j << endl;
            blowup_point = j;
            return;
        }
    }
    //cout << "\n" << "Finished RK4 evolution" << endl;
}

double BosonStar::m(int j)
{
    if (j >= n_gridpoints || j < 0)
        {
            cerr << "ERROR: invalid index passed to m(r)" << endl;
            exit(1);
        }
    //return pow(radius_array[j], D - 3.)  / 2. * (1 - (1 / (state[j].X * state[j].X))); //schwarzchild mass

    return (D - 2.) * pow(M_PI, 0.5 * (D - 3.)) * pow(radius_array[j], D - 3.)   * (1. - (1. / (state[j].X * state[j].X))) / (8. * tgamma(0.5 * (D - 1.))); //adm mass???
}

//writes field values to BSdata.dat
void BosonStar::write_field(string filename)
{

    std::ofstream data_file{filename};
    //double dr = R / (n_gridpoints - 1);

    // If we couldn't open the output file stream for writing
    if (!data_file)
    {
        // Print an error and exit
        std::cerr << "BSdata.dat could not be opened for writing!\n";
        exit(1);
    }

    // Header
    data_file << "# r A X phi eta m";
    if (add_real_field) data_file << " rsf";
    data_file << "\n";

    for (int j = 0; j < n_gridpoints - 1; ++j)
    {
        data_file << std::setprecision (10) << radius_array[j] << "   " << state[j].A << "    " << state[j].X << "    " << state[j].phi << "    " << state[j].eta << "    " << m(j);
        if (add_real_field)
        {
            double rsf_val = 0.0;
            if (rsf_array.size() >= static_cast<size_t>(n_gridpoints)) rsf_val = rsf_array[j];
            data_file << "    " << rsf_val;
        }
        data_file << std::endl;
    }

    if (write_column_files)
    {
        std::ofstream A_file{"A.dat"};
        std::ofstream m_file{"m.dat"};
        std::ofstream phi_file{"Phi.dat"};

        if (!A_file || !m_file || !phi_file)
        {
            std::cerr << "A.dat, m.dat, or Phi.dat could not be opened for writing!\n";
            exit(1);
        }

        for (int j = 0; j < n_gridpoints - 1; ++j)
        {
            A_file   << std::setprecision(10) << radius_array[j] << "   " << state[j].A   << std::endl;
            m_file   << std::setprecision(10) << radius_array[j] << "   " << m(j)         << std::endl;
            phi_file << std::setprecision(10) << radius_array[j] << "   " << state[j].phi << std::endl;
        }
    }

}
void BosonStar::double_resolution()
{
    n_gridpoints = 2 * n_gridpoints - 1;
}

//convergence test for the RK4 solver
void BosonStar::convergence_test(long double freq)
{
    //FieldState vectors for low, medium, high resolution, each off by factor of 2
    std::vector<FieldState> state_l, state_m, state_h;

    if (freq == 0.) freq = omega_pre_rescale; //if no frequency provided (for rk4 solver) use omega

    //fill in state vectors at low, mid, high resolution
    solve(1); // rk4_solve(freq);

    cout << setprecision(10) << static_cast<double>(omega) << endl;

    state_l = state;

    n_gridpoints = 2 * n_gridpoints - 1;
    solve(1); //rk4_solve(freq);
    state_m = state;

    cout <<  setprecision(10) << static_cast<double>(omega) << endl;

    n_gridpoints = 2 * n_gridpoints - 1;
    solve(1); //rk4_solve(freq);
    state_h = state;

    cout << setprecision(10) << static_cast<double>(omega) << endl;

    //write to file
    std::ofstream conv_file{ "conv.dat" };

    // If we couldn't open the output file stream for writing
    if (!conv_file)
    {
        // Print an error and exit
        std::cerr << "Error: conv.dat could not be opened for writing\n";
        exit(1);
    }

    //write change in A between med/low and high/med resolution to file.
    for (int j = 0; j < (n_gridpoints +3) / 4; j++)
    {
        conv_file << radius_array[4*j] << "   " << state_m[2*j].A -  state_l[j].A << "    " << 8.*(state_h[4*j].A -  state_m[2*j].A) << endl;
    }
}

//returns number of zero crossings in A for BS solution. Must call rk4_solve() first! Could optimize by doing during RK4 if needed?
int BosonStar::count_zero_crossings()
{
    int zero_crossings = 0;

    //check for zero crossings up to blowup point (neglecting one extra point as we sometimes get spurious zero crossings on explosion)
    for (int j = 1; j < blowup_point - 1; j++)
    {
        if ((state[j].A == 0.) || (state[j].A > 0. && state[j - 1].A < 0.) || (state[j].A < 0. && state[j - 1].A > 0.) )
            {zero_crossings++;}
    }

    //cout << "\n" << zero_crossings << " zero crossings found" << endl;

    return zero_crossings;
}

//interval bisection algorithm-- initial_guess must be greater than true value for search to work
long double BosonStar::find_frequency(bool quiet)
{
    //lower bound on frequency
    long double lower_guess = frequency_guess;

    //tolerance for uncertainty in frequency, as well as minimum frequency to try
    long double epsilon = freq_epsilon;

    //at first, compute BS models, halving frequency each time until we find one with fewer/equal zero crossings to the number desired
    rk4_solve(lower_guess);
    if (count_zero_crossings() <= eigen && !quiet)
    {
        cerr << "WARNING: initial guess of "<< frequency_guess << " too small for A_central = " << A_central << endl;
        //exit(1);
    }

    while (count_zero_crossings() > eigen && lower_guess > epsilon)
    {
        lower_guess /= 2;
        rk4_solve(lower_guess);
    }

    if (lower_guess <= epsilon)
    {
        cerr << "ERROR: could not find suitable lower frequency bound for A_central = " << A_central << endl;
        //exit(1);
    }

    //upper bound on frequency
    long double upper_guess = lower_guess * 2.;
    long double midpoint = 0.5 * (upper_guess + lower_guess);

    int num_solves = 0;

    //now use interval bisection to converge to correct frequency
    while ( (upper_guess - lower_guess) > epsilon && num_solves < 100)
    {
        //replace upper/lower bound with midpoint if it has greater/as many or fewer zero crossings than desired, so both ultimately converge on boundary value between eigen and eigen + 1 zero crossings as needed
        midpoint = 0.5 * (upper_guess + lower_guess);
        rk4_solve(midpoint);
        if (count_zero_crossings() > eigen)
            upper_guess = midpoint;
        else
            lower_guess = midpoint;

        num_solves++;

    }

    omega = lower_guess; //use lower_guess for frequency so we are guarenteed to have right # zero crossings in principle...
    rk4_solve(omega);

    if (count_zero_crossings() != eigen)
        cerr << "WARNING: zero crossing count may be incorrect for A_central = " << A_central << ", found " << count_zero_crossings() << endl;


    if (!quiet) cout << " \nFound solution in eigenstate " << eigen  << " with frequency " << static_cast<double>(omega) << endl;

    return lower_guess;


}

//returns the index of the last minimum of |A|, searching inwards from the blowup point.
int BosonStar::find_last_minimum()
{

    for (int j = blowup_point - 2; j > 1; j--)
    {
     if (abs(state[j].A) <= abs(state[j - 1].A) && abs(state[j].A) <= abs(state[j + 1].A) && state[j].A < 0.05 * A_central  )
        return j;
    }

    //case where our frequency guess is good enough that the solution does not blow up within the grid
    if (blowup_point == n_gridpoints && abs(state[n_gridpoints - 1].A) <= abs(state[n_gridpoints - 2].A ))
        return (n_gridpoints - 1);


    return -1; //signifies that next function should skip
}
//fill up the solution in the region after the blowup point, using asymptotic matching for A and eta and integrating phi and X. Returns 1 if successful
bool BosonStar:: fill_asymptotic(bool quiet)
{

    int min_index = find_last_minimum();

    if (min_index == -1 && !quiet)
        cerr << "ERROR: No local minimum in |A| found for A_central = " << A_central << endl;

    if (min_index == -1)
        return 0;

    //double r_match_fac = 0.75;
    int j_match = round( r_match_fac * min_index); //index at which matching takes place

    //cout<< "Found last minimum at index j= " << j_match << endl;

    double dr = R / (n_gridpoints - 1);
    double r_match = dr * j_match; //matching radius

    double phi_match = state[j_match].phi; //match values in current gauge
    double A_match = state[j_match].A;
    //double eta_match = state[j_match].eta;
    //double deta_match = (state[j_match].eta - state[j_match - 1].eta) / dr; //estimate for derivative of eta at r_match, used to crudely fit exponential falloff for eta to first order

    //ensures continuity of A
    double A_factor = A_match * exp(sqrt( mu * mu - pow(omega / exp(phi_match), 2)) * r_match) * pow(r_match, 0.5*(D - 2.));

    //fit exponential of form B * exp(-k * r) to eta in exponential region. If eta is already zero, just keep it there (will likely not happen in practice)
    /*double k;  , B;
    if (eta_match != 0.)
    {
        k = abs(deta_match / eta_match);
        B = exp(k * r_match) * eta_match;
    }
    else
    {
        k = 0.; B = 0.;
    }*/

    FieldState s1, s2, s3, s4;
    for (int j = j_match; j < n_gridpoints - 1; j++)
    {
        long double r = j * dr;

        s1 = state_RHS(r, omega, state[j], 1);
        s2 = state_RHS(r + dr / 2.,  omega, state[j] + 0.5 * dr * s1, 1);
        s3 = state_RHS(r + dr / 2.,  omega, state[j] + 0.5 * dr * s2, 1);
        s4 = state_RHS(r + dr,  omega, state[j] + dr * s3, 1);

        //update state variables and radius array
        state[j + 1] = state[j] + (dr / 6.) * (s1 + 2 * s2 + 2 * s3 + s4);
        radius_array[j + 1] = (j + 1) * dr;

        //cout << A_factor * exp(-sqrt( 1 - pow(omega / exp(phi_match), 2)) * radius_array[j + 1]) / radius_array[j + 1]  << endl;

        //fix asymptotic values for A, eta
        state[j + 1].A = A_factor * exp(-sqrt( mu * mu - pow(omega / exp(phi_match), 2)) * radius_array[j + 1]) / pow(radius_array[j + 1], 0.5*(D - 2.));
        state[j + 1].eta = - (0.5*(D - 2.) /radius_array[j + 1] + sqrt( mu * mu - pow(omega / exp(phi_match), 2)) ) * state[j + 1].A;

        //cout << "A = " << state[j].A << ", X = " << state[j].X << ", phi = " << state[j].phi << ", eta = " << state[j].A << ", m = " <<  r  / 2. * (1 - (1 / (state[j].X * state[j].X)))<< endl;

        if (isnan(state[j].A) || isnan(state[j].X) || isnan(state[j].phi) || isnan(state[j].eta))
        {
            cerr << "WARNING: During asymptotic phase, state values became nan on step " << j <<  " with A_central = " << A_central << endl;
            return 0;
        }
    }

    //finally, enforce Schwarzchild condition Phi = - ln(X) at grid boundary to approximate Phi(infty) = 0
    double phi_shift = -log(state[n_gridpoints - 1].X) - state[n_gridpoints - 1].phi;

    //offset all phi values by phi_shift, equivalent to rescaling lapse by exp(phi_shift)
    omega_pre_rescale = omega;
    rescale_lapse (phi_shift);

    //fills total mass
    M = m(n_gridpoints - 1);

    //fills radius
    int j = 0;
    double cutoff_dev = 0.01;
    while (j < n_gridpoints - 1 && m(j) < (1 - cutoff_dev) * M)
    {
        //just uses linear interpolation to find r_99 for now
        if ( m(j + 1) != m(j) )
            r_99 = dr * j + dr * ((1 - cutoff_dev) * M - m(j) ) / (m(j + 1) - m(j));

        j++;
    }

     noether_charge = get_noether_charge();
     binding_energy = M - mu * noether_charge;
     compactness = M / r_99;

     if (!quiet)
     {
        cout << "\nFinal frequency after enforcing lapse condition is " << static_cast<double>(omega) << endl;
        cout << "\nMass is M =  " << M << endl;
        cout << "\nBinding energy is E = " << binding_energy << endl;
     }

     return 1;
}

//rescales lapse by e^(phi_shift) as well as the frequency
void BosonStar::rescale_lapse (double phi_shift)
{
     for (FieldState& s: state)
        s.phi += phi_shift;

     omega *= exp(phi_shift);
}

//simply calls find_frequency and fill_asymptotic in one; return 1 iff successful
bool BosonStar::solve(bool quiet)
{
    //A_central = 0: no boson star (e.g. pure real-scalar-field collapse). Flat background with zero complex field; with a
    //real field the metric is then solved for in its presence by resolve_with_rsf as usual.
    if (A_central == 0.)
    {
        state.assign(n_gridpoints, FieldState{0., 1., 0., 0.});
        const double dr = R / (n_gridpoints - 1.);
        radius_array.resize(n_gridpoints);
        for (int j = 0; j < n_gridpoints; j++)
            radius_array[j] = j * dr;
        omega = mu;
        M = 0.;
        r_99 = 0.;
        if (!quiet)
            cout << "A_central = 0: no boson star; flat background" << (add_real_field ? " plus real scalar field" : "") << endl;
        if (add_real_field)
            return resolve_with_rsf();
        return true;
    }

    find_frequency(quiet);
    bool success = fill_asymptotic(quiet);
    
    if (add_real_field)
    {
        bool rsf_ok = resolve_with_rsf();
        if (!rsf_ok)
            return false;
    }

    return success;
}

//returns the noether charge associated with the model. Must have computed model + frequency first (polar)
double BosonStar::get_noether_charge()
{

    double Q = 0.; //charge to return
    double dr = R / (n_gridpoints - 1);

    //integrate charge over radius
    for (int j = 0; j < n_gridpoints; j++)
    {
        double J_0 = 2 * omega * state[j].A * state[j].A; //0th component of the conserved current covector
        double r = j * dr;
        Q += pow(r, D - 2.) * dr * state[j].X * J_0 * exp(-1. * state[j].phi);
    }

    if (D == 4.0) Q *= 2 * M_PI;
    else Q *=  pow(M_PI, 0.5 * (D - 1.)) / tgamma(0.5 * (D - 1.));
    return Q;
}

//get compactness corresponding to Collodel et. al's C4 definition, defined using the radius within which X is within 0.999 of its Schwarzchild value. Must have computed M!
double BosonStar::get_c4()
{
    double r4 = R;
    double cutoff_dev = 0.001; //relative deviation from Schwarzschild at which we define BS boundary

    for (int j = n_gridpoints - 3; j > 0; j--)
    {
        double dr = R / (n_gridpoints - 1);
        double r = j * dr;

        double BH_X_sq = 1. /(1. - 2. * M / r);
        double BS_X_sq = state[j].X * state[j].X;

        if (abs((BS_X_sq - BH_X_sq) / BH_X_sq) > cutoff_dev )
        {
            //linearly interpolate to estimate exactly where the relative deviation = cutoff_dev
            double f1 = abs((BS_X_sq - BH_X_sq) / BH_X_sq);

            double BH_X2_sq = 1. /(1. - 2. * M / (r + dr) );
            double f2 = abs((state[j + 1].X * state[j + 1].X  - BH_X2_sq) / BH_X2_sq);

            r4 = r + dr * (cutoff_dev - f1) / (f2 - f1);
            break;
        }

        if (j == 1)
            cout <<"WARNING: get_c4() failed to establish deviation from Schwarzschild BH!" << endl;
    }

    return (M / r4);
}

//return the maximum value of the compactness as defined by c = m(r) / r with m the aspect mass.
double BosonStar::get_cmax()
{
    double cmax = 0.;

    for (int j = 0; j < n_gridpoints - 1; j++)
    {
        double dr = R / (n_gridpoints - 1);
        double r = j * dr;
        double c = m(j) / r;

        if (c > cmax )
            cmax = c;
    }

    return cmax;
}

//returns right-hand side for the ODE that f solves. r is areal radius
double BosonStar::f_RHS(double r, double f)
{
    //indices of gridpoints bounding the desired value of r
    int j_low = floor((r / R) * (n_gridpoints - 1));
    int j_high = ceil((r / R) * (n_gridpoints - 1));

    double dr = R / (n_gridpoints - 1);
    double gap_frac = (r - dr * j_low) / dr; //portion of reached between gridpoints

    double X = (1 - gap_frac) * state[j_low].X + gap_frac * state[j_high].X; //linearly interpolates X; may need better interpolation method!

    int j0 = bound(j_low - 1, 0, n_gridpoints - 4);

    X = cubic_interp(r, state[j0].X, state[j0 + 1].X, state[j0 + 2].X, state[j0 + 3].X, j0, dr); //may need smth better at 0; exploit symmetry!

    double r2 = (r == 0.) ? 10e-10 : r;
    double rhs = f * (X - 1.) / r2;

    return rhs;

}

//returns areal radius corresponding to a given isotropic index
double BosonStar::r_areal(int j_iso)
{
    if (j_iso == 0)
        return 0.;

    double dr = R / (n_gridpoints - 1);
    double r_iso = dr * j_iso;

    int j_areal = 0; //index of the upper bound of r(R)

    while (j_areal < n_gridpoints && r_iso > r_iso_array[j_areal])
        j_areal++;

    //use asymptotic expression at large r (where we'd be out of the areal array range)
    if(j_areal == n_gridpoints)
    {
        //cerr << "WARNING: extrapolating to find areal radius corresponding to isotropic index " << j_iso << endl;
        //exit(1);

        // exterior Tangherlini: r = rho (1 + mu / (4 rho^{D-3}))^{2/(D-3)}; = rho + M + M^2/(4 rho) + ... in D = 4
        return r_iso * pow(1. + 0.25 * tangherlini_mu() / pow(r_iso, D - 3.), 2. / (D - 3.));
    }

    int j0 = bound(j_areal - 2, -2, n_gridpoints - 4);

    vector<int> j{0, 1, 2, 3};
    vector<double> r(4);
    vector<double> r_areal(4);
    for (int& index : j)
        {r[index] = r_iso_array[j0 + index];
        r_areal[index] = (j0 + index) * dr;
        }

    //use symmetry thru z = 0 at inner boundary
    if (j0 == -1)
        r = {r_iso_array[1], r_iso_array[0], r_iso_array[1], r_iso_array[2]};

    if (j0 == -2)
        r = {r_iso_array[2], r_iso_array[1], r_iso_array[0], r_iso_array[1]};


    return lagrange_interp(r_iso, r, r_areal);

}

//Tangherlini mass parameter mu (f = 1 - mu / r^{D-3}) for ADM mass M: mu = 16 pi M / ((D-2) Omega_{D-2}), = 2M in D = 4
double BosonStar::tangherlini_mu() const
{
    const double Omega = 2. * pow(M_PI, 0.5 * (D - 1.)) / tgamma(0.5 * (D - 1.));
    return 16. * M_PI * M / ((D - 2.) * Omega);
}

//fill out arrays for radius, field amplitude, and conformal factor in isotropic coordinates. Must have solved BS model first!
void BosonStar::fill_isotropic_arrays()
{
    double dr = R / (n_gridpoints - 1);

    double f1, f2, f3, f4; //, g1, g2, g3, g4; //intermediate rk4 values

    //local array to store values of f, the ratio between isotropic and areal radii; assumed = 1 at the origin for now and later to be rescaled
    vector<double> f_array(n_gridpoints);
    vector<double> r_areal_array(n_gridpoints);
    f_array[0] = 1.;

    r_iso_array.resize(n_gridpoints);
    psi_iso_array.resize(n_gridpoints);
    phi_iso_array.resize(n_gridpoints);
    A_iso_array.resize(n_gridpoints);
    if (add_real_field) rsf_iso_array.resize(n_gridpoints);

    if (perturb)
    { pert_iso_array.resize(n_gridpoints);
      pert_array.resize(n_gridpoints);

      for (int j = 0; j < n_gridpoints; j++)
        pert_array[j] = perturb_amp * exp ( -pow (j * dr - perturb_center, 2.) / (perturb_spread * perturb_spread))
                        -mirror_gaussian * perturb_amp * exp ( -pow (j * dr - perturb_center - 2. * perturb_spread, 2.) / (perturb_spread * perturb_spread));
    }

    r_iso_array[0] = 0;

    //evolve f using RK4 evolution and fill out R_iso array
    for (int j = 0; j < n_gridpoints - 1; j++)
    {
        double r = j * dr;

        f1 = f_RHS(r, f_array[j]);
        f2 = f_RHS(r + dr / 2., f_array[j] + 0.5 * dr * f1);
        f3 = f_RHS(r + dr / 2.,  f_array[j] + 0.5 * dr * f2);
        f4 = f_RHS(r + dr, f_array[j] + dr * f3);

        //update f and isotropic radius array
        f_array[j + 1] = f_array[j] + (dr / 6.) * (f1 + 2 * f2 + 2 * f3 + f4);
        r_iso_array[j + 1] = f_array[j + 1] * (r + dr);

    }

    //rescale factors to match R_iso to asymptotic Schwarzschild-Tangherlini at boundary: invert
    //r = rho (1 + mu / (4 rho^{D-3}))^{2/(D-3)} via y = rho^{(D-3)/2}: y^2 - R^{(D-3)/2} y + mu/4 = 0
    const double s_R = pow(R, 0.5 * (D - 3.));
    const double rho_R = pow(0.5 * (s_R + sqrt(s_R * s_R - tangherlini_mu())), 2. / (D - 3.));
    double iso_scale_factor = rho_R / r_iso_array[n_gridpoints - 1];

    //rescale entire isotropic radius array and f array
    for (double& r_iso: r_iso_array)
        r_iso *= iso_scale_factor;

    for (double& f: f_array)
        f *= iso_scale_factor;

    //fill in A, phi, psi arrays
    for (int j = 0; j < n_gridpoints; j++)
    {
        r_areal_array[j] = r_areal(j);

        //upper/lower index bounds on areal radius
        int j_areal_low = floor(r_areal_array[j] / dr);
        int j_areal_high = ceil (r_areal_array[j] / dr);

        //double gap_frac = (r_areal_array[j] - dr * j_areal_low) / dr; //portion between gap between gridpoints

        double f;

        //linearly interpolate from the radial array data where we won't go OOB in radial array
        if (j_areal_high <= n_gridpoints - 1)
        {

            //cubic spline interpolation for all but boundaries of domain
            int j0 = bound(j_areal_low - 1, 0, n_gridpoints - 4);

            phi_iso_array[j] = cubic_interp(r_areal_array[j], state[j0].phi, state[j0 + 1].phi, state[j0 + 2].phi, state[j0 + 3].phi, j0, dr );
            A_iso_array[j] = cubic_interp(r_areal_array[j], state[j0].A, state[j0 + 1].A, state[j0 + 2].A, state[j0 + 3].A, j0, dr );
            if (add_real_field)
            {
                if (rsf_array.size() >= static_cast<size_t>(n_gridpoints))
                    rsf_iso_array[j] = cubic_interp(r_areal_array[j], rsf_array[j0], rsf_array[j0 + 1], rsf_array[j0 + 2], rsf_array[j0 + 3], j0, dr );
                else
                    rsf_iso_array[j] = 0.0;
            }
            f = cubic_interp(r_areal_array[j], f_array[j0], f_array[j0 + 1], f_array[j0 + 2], f_array[j0 + 3], j0, dr );

            if (perturb) pert_iso_array[j] = cubic_interp(r_areal_array[j], pert_array[j0], pert_array[j0 + 1], pert_array[j0 + 2], pert_array[j0 + 3], j0, dr );
        }


        else //extrapolation case; will kick in near boundary
        {

            phi_iso_array[j] = state[n_gridpoints - 1].phi  + (r_areal_array[j] - R) * (state[n_gridpoints - 1].phi - state[n_gridpoints - 2].phi ) / dr;
            A_iso_array[j] = state[n_gridpoints - 1].A  + (r_areal_array[j] - R) * (state[n_gridpoints - 1].A - state[n_gridpoints - 2].A ) / dr;
            if (add_real_field)
            {
                if (rsf_array.size() >= static_cast<size_t>(n_gridpoints))
                    rsf_iso_array[j] = rsf_array[n_gridpoints - 1]  + (r_areal_array[j] - R) * (rsf_array[n_gridpoints - 1] - rsf_array[n_gridpoints - 2] ) / dr;
                else
                    rsf_iso_array[j] = 0.0;
            }
            f = f_array[n_gridpoints - 1]  + (r_areal_array[j] - R) * (f_array[n_gridpoints - 1] - f_array[n_gridpoints - 2] ) / dr;

            if (perturb) pert_iso_array[j] = pert_array[n_gridpoints - 1]  + (r_areal_array[j] - R) * (pert_array[n_gridpoints - 1] - pert_array[n_gridpoints - 2] ) / dr;
        }

        //linearly transition between interpolated and asymptotic f in this region. u_frac must be small enough that we have non-extrapolated r_areal values there
        double l_frac = 0.8;
        double u_frac = 0.9;

        //blend to exterior Tangherlini f = rho / r = (1 + mu / (4 rho^{D-3}))^{-2/(D-3)}
        if (j > n_gridpoints * l_frac)
        {
            double portion_crossed = min((j - n_gridpoints * l_frac) / (n_gridpoints * (u_frac - l_frac)), 1.);

            f = f * (1 - portion_crossed) + pow(1. + 0.25 * tangherlini_mu() / pow(dr * j, D - 3.), -2. / (D - 3.)) * portion_crossed;
        }
    //psi is simply 1 / sqrt(f)
    psi_iso_array[j] = 1. / sqrt(/*g_array[j]*/f);
    }
}

//writes isotropic values to isotropic.dat
void BosonStar::write_isotropic()
{

    std::ofstream data_file{ "isotropic.dat" };
    double dr = R / (n_gridpoints - 1);

    // If we couldn't open the output file stream for writing
    if (!data_file)
    {
        // Print an error and exit
        std::cerr << "isotropic.dat could not be opened for writing!\n";
        exit(1);
    }

    // Header
    data_file << "# r r_iso r_areal psi_iso A_iso phi_lap X_lap";
    if (add_real_field) data_file << " rsf_iso";
    data_file << "\n";

    for (int j = 1; j < n_gridpoints - 1; j++)
    {
        double phi_lap = (-2. * phi_iso_array[j] + phi_iso_array[j - 1] + phi_iso_array[j + 1] ) / (dr * dr);
        double X_lap = (-2. * state[j].X + state[j - 1].X + state[j + 1].X ) / (dr * dr);

        data_file << std::setprecision (10) << radius_array[j] << "   " << r_iso_array[j] << "    " << r_areal(j) << "    " << psi_iso_array[j]  <<  "    " << A_iso_array[j]  <<  "    "
        << phi_lap <<  "    " << X_lap;

        if (add_real_field)
        {
            double rsf_iso_val = 0.0;
            if (rsf_iso_array.size() >= static_cast<size_t>(n_gridpoints)) rsf_iso_val = rsf_iso_array[j];
            data_file << "    " << rsf_iso_val;
        }

        data_file << std::endl;
    }
}

//attempts to construct solution corresponding to a given frequency by finding A.
//currently assumes omega decreasing with A
//tried to use for cycle_models; currently defunct
bool BosonStar::solve_finding_A(long double freq, double A_guess, double A_range, bool quiet)
{
    long double A_upper = A_guess + A_range;
    long double A_lower = A_guess - A_range;


    //interval bisection to find A, assuming omega is decreasing with A. may need to first figure out sign of d_A(omega)/d_omega
    while (A_upper - A_lower > freq_epsilon)
    {
        long double midpoint = 0.5 * (A_upper + A_lower);


        rk4_solve(midpoint);
        if (count_zero_crossings() > eigen)
            A_upper = midpoint;
        else
            A_lower = midpoint;

        //cout << count_zero_crossings() << endl;
    }

    A_central = A_upper;
    rk4_solve(freq);
    fill_asymptotic(quiet);

    return 1;

}

//attempts to solve for X and alpha given a profile in A and eta. Returns 0 if failed, 1 if successful
bool BosonStar::fill_given_A(const long double freq, bool fully_fixed)
{
    //state.resize(n_gridpoints);
    //radius_array.resize(n_gridpoints);

    int num_points = state.size();

    //copy old A-values to use later in RK4 loop
    vector<double> A_vals(num_points);
    vector<double> eta_vals(num_points);
    vector<double> X_vals(num_points);
    vector<double> phi_vals(num_points);

    for (int j = 0; j < num_points; j++)
        {A_vals[j] = state[j].A; X_vals[j] = state[j].X; eta_vals[j] = state[j].eta; phi_vals[j] = state[j].phi;  }

    blowup_point = num_points; //make this 1 larger than max possible value to start, in case solution does not break

    double dr = R / (num_points - 1);

    //inter-level state values for RK4 evolution
    FieldState s1, s2, s3, s4;

    //fill out X and phi at higher resolution (by factor thinshell_res_fac)
    for (int j = 0; j < num_points - 1; j++)
    {
        double r = j * dr;

        double freq_correction = 0; //frequency correction due to perturbation; disabled as seems to make things worse

        //if (perturb && state[j].A != 0.)
           // freq_correction +=  2. * pert_array[j] / state[j].A;


        s1 = state_RHS(r, freq + freq_correction, state[j], fully_fixed, 0);
        s2 = state_RHS(r + dr / 2., freq + freq_correction, state[j] + 0.5 * dr * s1, fully_fixed, 0);
        s3 = state_RHS(r + dr / 2., freq + freq_correction, state[j] + 0.5 * dr * s2, fully_fixed, 0);
        s4 = state_RHS(r + dr, freq + freq_correction, state[j] + dr * s3, fully_fixed, 0);

        //update state variables and radius array
        state[j + 1] = state[j] + (dr / 6.) * (s1 + 2 * s2 + 2 * s3 + s4);

        state[j + 1].A = A_vals[j + 1]; //replace original A,eta, allowing for "natural" evolutions at mid-step stages. We also use the old lapse
        state[j + 1].eta = eta_vals[j + 1] * X_vals[ j + 1] / state[j + 1].X; //correct factor of X in eta at each stage

        radius_array[j + 1] = (j + 1) * dr;

        if (isnan(state[j].A) || isnan(state[j].X) || isnan(state[j].phi) || isnan(state[j].eta))
        {
            //cerr << "State values have become nan on step " << j << endl;
            blowup_point = j;
            cout << "WARNING: obtained nan's during fill_given_A routine on step " << j << ". Will return to original alpha + X " << endl;

            for (int j = 0; j < num_points; j++)
                {state[j].X = X_vals[j]; state[j].phi = phi_vals[j]; state[j].A = A_vals[j]; state[j].eta = eta_vals[j];  }

            return 0;
        }
    }
    //state.resize(n_gridpoints);
    //radius_array.resize(n_gridpoints);

    cout << n_gridpoints << endl;

    //may need to rescale lapse here


    double phi_shift = -log(state[num_points - 1].X) - state[num_points - 1].phi;
    omega_pre_rescale = omega;
    rescale_lapse (phi_shift);

    cout << "Omega discrepency is " << omega - omega_pre_rescale << endl;

    return 1;

}


//reads in data files from Uli's thin shell code
void BosonStar::read_thinshell()
{

    if ((thinshell_res_fac & (thinshell_res_fac - 1)) != 0 || thinshell_res_fac <= 0)
        {
            cerr << "ERROR: thinshell_res_fac must be a natural power of 2" << endl;
            exit(1);
        }


    string A_filename = "A.dat";
    string m_filename = "m.dat";
    string eta_filename = "thet.dat";
    string phi_filename = "Phi.dat";

    if (uniform_data)
        { A_filename = "unif_A.dat"; m_filename = "unif_m.dat"; eta_filename = "unif_thet.dat"; phi_filename = "unif_Phi.dat";}

    ifstream A_file(A_filename);
    ifstream m_file(m_filename);
    ifstream eta_file(eta_filename);
    ifstream phi_file(phi_filename);
    ifstream info_file("output.dat");

    solitonic = 1;

    if (!A_file.is_open() ||!phi_file.is_open() ||!info_file.is_open() || !m_file.is_open() || !eta_file.is_open() )
    {
        cerr << "Error reading thinshell files!" << endl;
        exit(1);
    }

    int line_count = 0;
    string line1, lineA, linePhi, lineInfo, lineThet, linem;
    while (std::getline(A_file, line1)) {
        ++line_count;
    }
    cout << line_count << endl;
    A_file.clear();
    A_file.seekg(0, ios::beg);

    //if (uniform_data) //no longer needed with new python workflow
        //n_gridpoints = line_count;

    state.resize(n_gridpoints * thinshell_res_fac - thinshell_res_fac + 1);
    radius_array.resize(line_count);

    if (state.size() != radius_array.size())
        cout <<"WARNING: line count = " << radius_array.size() << " does not agree with state size = " << state.size() << "; likely a problem with thinshell_res_fac (try making 1)" << endl;

    cout<< state.size() << endl;

    int j = 0;

    radius_array.resize(n_gridpoints * thinshell_res_fac - thinshell_res_fac + 1);

    //holds the A, phi, and r values from the nonuniform r-y hybrid grid. Needed for interpolation
    vector<double> A_vals(line_count);
    vector<double> phi_vals(line_count);
    vector<double> thet_vals(line_count);
    vector<double> m_vals(line_count);
    vector<double> r_vals(line_count);

    j = 0;

    while (std::getline(A_file, lineA))
    {
        std::istringstream iss(lineA);
        if(iss >> r_vals[j] >> A_vals[j])
            j++;
    }

    //in case of uniformly spaced data (interpolated from numpy) get n_gridpoints and R from file
    if (uniform_data)
        R = r_vals[r_vals.size() - 1];

   j = 0;

    while (std::getline(eta_file, lineThet))
    {
        std::istringstream iss(lineThet);
        if(iss >> r_vals[j] >> thet_vals[j])
            j++;
    }

    j = 0;

    while (std::getline(m_file, linem))
    {
        std::istringstream iss(linem);
        if(iss >> r_vals[j] >> m_vals[j])
            j++;
    }

    j = 0;

    double phi_offset;

    //read in info values including omega, M, r_99, C
    while (std::getline(info_file, lineInfo))
    {
        std::istringstream iss(lineInfo);
        if (!lineInfo.empty() && lineInfo[0] != '#') //ignore leading commented lines
        {
            double junk;
            if (!(iss >> A_central >> omega_pre_rescale >> junk >> omega >> phi_offset >> M >> junk >> junk >> compactness >> r_99 >> junk >> junk >> junk ))
                cout << "WARNING: reading thinshell output.dat may have failed " << endl;
        }
    }

    //read in phi-values, accounting for offset
    while (std::getline(phi_file, linePhi))
    {
        std::istringstream iss(linePhi);
        if(iss >> r_vals[j] >> phi_vals[j] )
        {
            phi_vals[j] -= phi_offset; //enforce phi(infty) = 0
            j++;

        }
    }

    double dr = R / (n_gridpoints * thinshell_res_fac - thinshell_res_fac);
    //interpolate to fill uniform grid with A, phi, eta
    for (int k = 0; k < n_gridpoints * thinshell_res_fac - thinshell_res_fac + 1; k++)
    {
        radius_array[k] = dr * k;

        if (uniform_data)
        {
            state[k].A = A_vals[k];
            state[k].X = 1 /sqrt(1 - 2 * m_vals[k] / (pow(dr * k, D - 3.)));
            state[k].phi = phi_vals[k];
            state[k].eta = thet_vals[k] * exp(-state[k].phi - phi_offset );
        }

        else
        {
            int l = 0;

            while (r_vals[l] < k * dr) //finds nearest r-value to uniform grid point
                 l++;

            //interpolation order; must be odd!
            int interp_order = 3;

            //extracts 4 surrounding grid points and their associated A, phi values
            int l0 = bound(l - interp_order + 1, 0, n_gridpoints - interp_order - 1);
            vector<int> L(interp_order + 1);
            for (int i = 0; i < interp_order + 1; i++ )
                L[i] = i;

            vector<double> r(interp_order + 1);
            vector<double> A(interp_order + 1);
            vector<double> m(interp_order + 1);
            vector<double> phi(interp_order + 1);
            vector<double> thet(interp_order + 1);

            for (int& index : L)
            {
                r[index] = r_vals[l0 + index];
                phi[index] = phi_vals[l0 + index];
                m[index] = m_vals[l0 + index];
                A[index] = A_vals[l0 + index];
                thet[index] = thet_vals[l0 + index];
            }

            double mass_val = lagrange_interp(k * dr, r, m);
            state[k].phi = lagrange_interp(k * dr, r, phi);

            state[k].A = lagrange_interp(k * dr, r, A);
            state[k].eta = lagrange_interp(k * dr, r, thet) * exp(-state[k].phi - phi_offset ) ;
            state[k].X = 1 /sqrt(1 - 2 * mass_val / (  pow(dr * k, D - 3.)));
        }
    }
    state[0].X = 1; //interpolation for m seems to fail at r = 0, so just hardcode this as it's true by def'n

    //write_field("BSdata1.dat");

    if (perturb)
    {
        add_perturbation(perturb_amp, perturb_spread, perturb_center);
        fill_given_A(omega);
    }

    //return to original resolution
    vector<FieldState> hi_res_state = state;

    state.resize(n_gridpoints);
    radius_array.resize(n_gridpoints);
    dr = R / (n_gridpoints - 1);

    for (int j = 0; j < n_gridpoints; j++)
    {
        state[j] = hi_res_state[j * thinshell_res_fac];
        radius_array[j] = dr * j;
    }

    noether_charge = get_noether_charge();
    binding_energy = M - mu * get_noether_charge();
    cout << "Successfully read thinshell model with central amplitude A = " << A_central << ", mass M = " << M << ", noether charge N = " << noether_charge <<  ", and binding energy E = " << binding_energy << endl;
}

//reads a charged boson star produced by charged_bs/make_charged_id.py (see BosonStar.h for the file format) and
//interpolates it onto the uniform BS grid (exactly, if the file was written at the grid nodes)
void BosonStar::read_charged_data(std::string filename)
{
    ifstream file(filename);
    if (!file.is_open())
    {
        cerr << "ERROR: could not open charged boson star data file " << filename << endl;
        exit(1);
    }

    double sigma_file = sigma, mu_file = mu, N_file = 0., r99_file = -1.;
    bool iso_file = false; // file written with make_charged_id.py write --isotropic: r is the isotropic radius, X column = psi
    vector<double> r, A, X, L, E, P, W, Psi;
    string line;
    while (getline(file, line))
    {
        if (line.empty()) continue;
        if (line[0] == '#')
        {
            // header: "# key = value"
            std::istringstream iss(line.substr(1));
            string key, eq; double val;
            if (iss >> key >> eq >> val && eq == "=")
            {
                if (key == "sigma") sigma_file = val;
                else if (key == "mu") mu_file = val;
                else if (key == "q") q_charge = val;
                else if (key == "omega") omega = val;
                else if (key == "M") M = val;
                else if (key == "Q") Q_charge = val;
                else if (key == "Phi_inf") Phi_e_inf = val;
                else if (key == "lapse_linear") lapse_linear = (val != 0.);
                else if (key == "N") N_file = val;
                else if (key == "r_99" && r99_file < 0.) r99_file = val;
                else if (key == "r_norm") r99_file = val;
                else if (key == "isotropic") iso_file = (val != 0.); // radius enclosing all but 1e-6 of N: sets the constraint-norm domain
            }
            continue;
        }
        std::istringstream iss(line);
        double v[7];
        if (iss >> v[0] >> v[1] >> v[2] >> v[3] >> v[4] >> v[5] >> v[6])
        {
            r.push_back(v[0]); A.push_back(v[1]); X.push_back(v[2]); L.push_back(v[3]);
            E.push_back(v[4]); P.push_back(v[5]); W.push_back(v[6]);
            double psi_v; // optional 8th column: massless real scalar (make_charged_id.py --rsf)
            if (iss >> psi_v) Psi.push_back(psi_v);
        }
    }
    if (r.size() < 8)
    {
        cerr << "ERROR: too few data rows in " << filename << endl;
        exit(1);
    }
    if (r.back() < R * (1. - 1e-12))
    {
        cerr << "ERROR: " << filename << " extends to r = " << r.back() << " < R = " << R
             << "; regenerate it with make_charged_id.py for this grid" << endl;
        exit(1);
    }
    if (std::abs(sigma_file - sigma) > 1e-12 * sigma || std::abs(mu_file - mu) > 1e-12 * mu || !solitonic || lambda != 0. || D != 4.)
        cout << "WARNING: charged star data use sigma = " << sigma_file << ", mu = " << mu_file
             << " (solitonic, lambda = 0, D = 4); overriding the BSParams.par values" << endl;
    sigma = sigma_file; mu = mu_file; solitonic = 1; lambda = 0.; D = 4.;
    charged = true;
    if (iso_file != (bool)isotropic)
    {
        cerr << "ERROR: " << filename << " is in " << (iso_file ? "isotropic" : "polar-areal") << " coordinates but isotropic = "
             << isotropic << "; regenerate it (make_charged_id.py write" << (isotropic ? " --isotropic" : "") << ") or change isotropic" << endl;
        exit(1);
    }

    const double dr = R / (n_gridpoints - 1.);
    state.assign(n_gridpoints, FieldState{});
    radius_array.resize(n_gridpoints);
    E_array.resize(n_gridpoints); Phi_e_array.resize(n_gridpoints); Omega_array.resize(n_gridpoints);

    // file written at the grid nodes: copy directly; otherwise cubic-spline interpolation (r may be nonuniform)
    bool on_nodes = (r.size() >= (size_t)n_gridpoints);
    for (int k = 0; on_nodes && k < n_gridpoints; k++)
        if (std::abs(r[k] - k * dr) > 1e-9 * dr) on_nodes = false;

    tk::spline sA, sX, sL, sE, sP, sW;
    if (!on_nodes)
    {
        cout << "Interpolating charged star data onto the grid (write it at the grid nodes for exact data)" << endl;
        sA.set_points(r, A); sX.set_points(r, X); sL.set_points(r, L);
        sE.set_points(r, E); sP.set_points(r, P); sW.set_points(r, W);
    }
    for (int k = 0; k < n_gridpoints; k++)
    {
        const double rk = k * dr;
        radius_array[k] = rk;
        if (on_nodes)
        {
            state[k] = FieldState{A[k], X[k], L[k], 0.};
            E_array[k] = E[k]; Phi_e_array[k] = P[k]; Omega_array[k] = W[k];
        }
        else
        {
            state[k] = FieldState{sA(rk), sX(rk), sL(rk), 0.};
            E_array[k] = sE(rk); Phi_e_array[k] = sP(rk); Omega_array[k] = sW(rk);
        }
    }
    // massless real scalar written by make_charged_id.py --rsf (already included in the metric constraint solve)
    if (add_real_field)
    {
        if (Psi.size() != r.size())
        {
            cerr << "ERROR: add_real_field = 1 but " << filename << " has no psi column; regenerate it with "
                 << "make_charged_id.py write --rsf AMP CENTER SIGMA" << endl;
            exit(1);
        }
        rsf_array.assign(n_gridpoints, 0.);
        tk::spline sPsi;
        if (!on_nodes) sPsi.set_points(r, Psi);
        for (int k = 0; k < n_gridpoints; k++)
            rsf_array[k] = on_nodes ? Psi[k] : sPsi(k * dr);
    }
    else if (!Psi.empty())
        cout << "WARNING: " << filename << " has a real scalar (psi) column but add_real_field = 0; it is ignored "
             << "and the metric in the file includes its energy" << endl;

    // isotropic data: the file's radius is already the isotropic one and its X column is the conformal factor psi
    // (gamma_ij = psi^4 delta_ij); the evolution reads these arrays directly (no fill_isotropic_arrays for charged stars)
    if (iso_file)
    {
        psi_iso_array.resize(n_gridpoints); phi_iso_array.resize(n_gridpoints); A_iso_array.resize(n_gridpoints);
        for (int k = 0; k < n_gridpoints; k++)
        {
            psi_iso_array[k] = state[k].X; phi_iso_array[k] = state[k].phi; A_iso_array[k] = state[k].A;
        }
        if (add_real_field) rsf_iso_array = rsf_array;
    }

    // eta: A' = X eta (only used by diagnostics of the BS solver)
    for (int k = 1; k < n_gridpoints - 1; k++)
        state[k].eta = (state[k + 1].A - state[k - 1].A) / (2. * dr * state[k].X);

    A_central = state[0].A;
    omega_pre_rescale = omega;
    noether_charge = N_file;
    binding_energy = M - mu * noether_charge;
    r_99 = (r99_file > 0.) ? r99_file : R;
    compactness = M / r_99;

    cout << "Read charged boson star from " << filename << ": q = " << q_charge << ", omega = " << (double)omega
         << ", M = " << M << ", Q = " << Q_charge << ", N = " << noether_charge << ", r_99 = " << r_99 << endl;
}

//ensures all field arrays are zero
void BosonStar::clear_BS()
{
    // Ensure isotropic-related arrays are large enough before writing
    if (A_iso_array.size() < static_cast<size_t>(n_gridpoints))
        A_iso_array.resize(n_gridpoints);
    if (psi_iso_array.size() < static_cast<size_t>(n_gridpoints))
        psi_iso_array.resize(n_gridpoints);
    if (phi_iso_array.size() < static_cast<size_t>(n_gridpoints))
        phi_iso_array.resize(n_gridpoints);

    for (int j = 0; j < n_gridpoints; j++)
    {
        A_iso_array[j] = 0.;
        state[j].A = 0;
        state[j].eta = 0.;
    }
}

//sets lapse and X to 1 uniformly
void BosonStar::default_metric_vars()
{
    for (int j = 0; j < n_gridpoints; j++)
    {
        state[j].X = 1.;
        state[j].phi = 0.;

        psi_iso_array[j] = 1.;
        phi_iso_array[j] = 0.;
    }
}


//adds a gaussian perturbation of the form a * exp (-(r - center)^2 / k ^2) to the BS.
void BosonStar::add_perturbation(double a, double k, double center)
{

    int num_points = state.size();
    double k2 = k*k;
    pert_array.resize(num_points);

    //apply perturbation to A
    for (int j = 0; j < num_points; j++)
    {
        double r = radius_array[j];
        pert_array[j] = a * exp ( -pow (r - center, 2.) / k2) - mirror_gaussian * a *  exp ( -pow (r - center - 2. * k, 2.) / k2);
        state[j].A += pert_array[j];
        state[j].eta += -2. * a * (r - center) * exp ( -pow (r - center, 2.) / k2) / (k2 * state[j].X)
                        + mirror_gaussian * 2. * a * (r - center - 2. * k) * exp ( -pow (r - center - 2. * k, 2.) / k2) / (k2 * state[j].X);
    }

    //rerun constraint solver to fill out X, alpha
    //fill_given_A(omega);

    //replace original lapse
    //for (int j = 0; j < num_points; j++)
        //state[j].phi = phi_vals[j];

    cout << "\nAdded Gaussian perturbation with central value " << a << " and effective radius " << k << endl;
}

//WIP: apply a relaxation algorithm to solve for BS; based on the Siemonsen + East approach...
bool BosonStar::relax()
{
    x_array.resize(n_gridpoints);

    for (int j = 0; j < n_gridpoints; j++)
        x_array[j] = j / (n_gridpoints - 1.);
    
    // relaxation not implemented fully yet
    return false;
}

//force 2nd derivatives of X, Phi to be continuous; now deprecated;
void BosonStar::enforce_continuity(int n) {
    int N = state.size();
    if (N < 3 || n >= N - 1) return;

    cout << "Enforcing from X[1] = " << state[1].X   << endl;

    // 1. Create x, y arrays excluding indices 1 to n
    std::vector<double> x;
    std::vector<double> X_vals, phi_vals;

    for (int i = 0; i < N; ++i) {
        if (i == 0 || i > n) {
            x.push_back(static_cast<double>(i));
            X_vals.push_back(state[i].X);
            phi_vals.push_back(state[i].phi);
        }
    }

    for (size_t k = 0; k < state.size(); k++)
    {
        if (isnan(state[k].X))
            cout << "found a nan at pos " << k << endl;
    }

    std::vector<double> X_dd, phi_dd;
    computeSplineCoefficients(X_vals, X_dd);
    computeSplineCoefficients(phi_vals, phi_dd);

    cout << X_vals[1] << endl;

    // 2. Evaluate spline at indices 1 to n using segments from x
    for (int i = 1; i <= n; ++i) {
        double xi = static_cast<double>(i);

        // Find appropriate segment [x_j, x_j+1] such that x_j <= xi <= x_j+1
        int seg = -1;
        for (size_t j = 0; j < x.size() - 1; ++j) {
            if (xi >= x[j] && xi <= x[j + 1]) {
                seg = static_cast<int>(j);
                break;
            }
        }
        if (seg == -1) continue; // Out of range, skip

        state[i].X = evaluateSplineSegment(x, X_vals, X_dd, seg, xi);
        state[i].phi = evaluateSplineSegment(x, phi_vals, phi_dd, seg, xi);

    }
    cout << "Now X[1] = " << state[1].X << endl;
}

void BosonStar::cycle_models(int n_stars, double A_0, double delta_A)
{
    read_parameters(0);
    ofstream data_file{"BosonStars.dat"};
    data_file << "# A_central M r_99 noether_charge binding_energy omega omega_unrescaled phi0 C4 Cmax\n";
    omega_pre_rescale = frequency_guess;

    //initial # of gridpoints (we'll increase for larger models)
    int N_gridpoints_init = n_gridpoints;

    //double refinement whenever we pass a refine_threshold
    unsigned int threshold_counter = 0;

    // mini BS: {0.3, 0.375, 0.425, 0.475, 0.525, 0.575, 0.62, 0.66, 0.7, 0.73} is good with n_gridpoints = 2000 from patams file
    //sigma = 0.2: {0.25,0.325,0.375, 0.425, 0.475, 0.525, 0.575};
    //sigma = 0.1: {0.05, 0.15, 0.2, 0.25,0.325,0.375, 0.425, 0.475, 0.525, 0.575};
    vector<double> refine_thresholds{0.3, 0.375, 0.425, 0.475, 0.525, 0.575, 0.62, 0.66, 0.7, 0.73};
    //bool passed_last_threshold; //set to 1 after last threshold reached

    //frequency from previous guess for use in update
    //long double omega_prev = frequency_guess;

    //holds all unrescaled omega / A / phi[0] values yet computed-
    vector<long double> omega_values(n_stars);
    vector<long double> A_values(n_stars);
    vector<long double> phi0_values(n_stars);

    long double phi0_prev = 0.;

    bool var_dA_method = 0;

    double guess_buffer = 0.05;

    double trouble_start = 10.0991;
    double trouble_end = 10.1004;

    int guess_layer = 0;
    const int max_guess_layer = 50;

    double f_start = frequency_guess;
    double f_search_interval = f_start / max_guess_layer;
    double dA_factor = 1;

    double alpha_start = -1.0;
    double alpha_end = -1.0;

    bool alpha_flag = 0;


    A_central = A_0;

    //double n_gridpoints_no_error = n_gridpoints; //stores number of gridpoints with exponential correction keeping the fractional part to avoid roundoff error accumulating

    for (int j = 0; j < n_stars; j++)
    {

        if (!var_dA_method)
            A_central +=  delta_A * dA_factor;

        if (j!= 0)
            {

                if(j > 2 && !alpha_flag)
                {
                    alpha_central =  exp(2 * phi0_values[j - 1] - phi0_values[j - 2]);
                }

                alpha_central = exp(2 * state[0].phi - phi0_prev);
                //omega_prev = omega;
                phi0_prev = state[0].phi;
            }

        if (j > 3 && var_dA_method)
        {
            double theta = atan(10 * (omega_values[j - 1] - omega_values[j - 2]) / (A_values[j - 1] - A_values[j - 2]));
            double theta_prev = atan(10 * (omega_values[j - 2] - omega_values[j - 3]) / (A_values[j - 2] - A_values[j - 3]));

            //account for branch cut in atan
            if (theta > 0 && theta_prev < 0)
                theta_prev += M_PI;

            double theta_new = theta + delta_A * (theta - theta_prev);

            cout << theta_new << endl;

            //cout << theta << endl;

            //linear extrapolation works fine for angles not too steep
            if (/*abs(theta) < 31. * M_PI / 32.*/ j > 20 )
                {
                    A_central = A_values[j - 1] + delta_A * cos(theta_new);
                    frequency_guess = omega_values[j - 1] +  sin(theta_new) * delta_A * 10. + guess_buffer ;
                }

            else
            {
                //cout << "Switched interp method" << endl;

                double A_central_extrap = A_values[j - 3] - 3 * A_values[j - 2] + 3 * A_values[j - 1];
                double omega_central_extrap = omega_values[j - 3] - 3 * omega_values[j - 2] + 3 * omega_values[j - 1];
                double extrap_mag = sqrt( pow(A_central_extrap - A_values[j - 1], 2) + pow(omega_central_extrap - omega_values[j - 1], 2) );

                A_central = A_values[j - 1]  + delta_A * (A_central_extrap - A_values[j - 1]) / extrap_mag;
                frequency_guess = omega_values[j - 1]  + delta_A * (omega_central_extrap - omega_values[j - 1]) / extrap_mag + guess_buffer;
            }
        }

        if (A_central > trouble_start && alpha_start < 0)
            alpha_start = exp(phi0_values[j - 1]);

        alpha_flag = 0;
        //vertical searching of manually entered trouble range using variety of frequency guesses
       if (A_central > trouble_end && guess_layer <= max_guess_layer)
       {
            A_central = trouble_start;
            alpha_central = alpha_start;
            alpha_end = exp(phi0_values[j - 1]);
            frequency_guess -= f_search_interval;
            dA_factor = 0.1;
            guess_layer++;
            alpha_flag = 1;
       }

       if (A_central > trouble_end && guess_layer > max_guess_layer)
            {frequency_guess = f_start; dA_factor = 1.; alpha_central = alpha_end; alpha_flag = 1;}

        //updates resolution according to # of threshold A-values passed
        while ( threshold_counter < refine_thresholds.size() - 1 && A_central > refine_thresholds[threshold_counter])
        {
            threshold_counter++;
            cout << "n_gridpoints = " << n_gridpoints << " at threshold " << threshold_counter << endl;
        }

        if (threshold_counter > 0)
        {

            double A_upper = refine_thresholds[threshold_counter];
            double A_lower =  refine_thresholds[threshold_counter - 1];
            double k = log(2) / (A_upper - A_lower); //factor in exponential to ensure number of gridpoints doubles exponentially/smoothly between thresholds

            n_gridpoints = ceil(N_gridpoints_init * pow(2., threshold_counter - 1) * exp (k * (A_central - A_lower)));
        }

         if (!solve(1) )
        {
            cout << "Failed to solve with A = " << A_central << endl;
            omega = 0;
            //exit(1);
        }
        else data_file << std::setprecision (10) <<  A_central << "     " << M << "     " << r_99 << "     " << noether_charge <<  "     " << binding_energy
        << "     "  << static_cast<double>(omega) << "     " << static_cast<double>(omega_pre_rescale) << "     " << state[0].phi << "     " << get_c4()
        << "     " << get_cmax() << endl;

        A_values[j] = A_central;
        omega_values[j]  = omega;
        phi0_values[j] = state[0].phi;

        //cout << frequency_guess << endl;
    }
}


void BosonStar::broadcast()
{
#ifdef USE_MPI
    // Broadcast scalars that solve() sets.
    // omega is long double; we transmit as double (precision loss is physics-irrelevant).
    double buf[3] = {R, (double)omega, (double)omega_pre_rescale};
    bss_mpi::bcast_doubles(buf, 3);
    R               = buf[0];
    omega           = (long double)buf[1];
    omega_pre_rescale = (long double)buf[2];

    int ibuf[2] = {n_gridpoints, blowup_point};
    bss_mpi::bcast_ints(ibuf, 2);
    n_gridpoints = ibuf[0];
    blowup_point = ibuf[1];

    // Helper lambda to broadcast a vector<double>.
    auto bcast_vec = [](std::vector<double>& v)
    {
        int sz = (int)v.size();
        bss_mpi::bcast_ints(&sz, 1);
        v.resize(sz);
        if (sz > 0)
            bss_mpi::bcast_doubles(v.data(), sz);
    };

    // state: vector<FieldState>, each FieldState is 4 contiguous doubles (A, X, phi, eta).
    {
        int sz = (int)state.size();
        bss_mpi::bcast_ints(&sz, 1);
        state.resize(sz);
        if (sz > 0)
            bss_mpi::bcast_doubles(reinterpret_cast<double*>(state.data()), sz * 4);
    }

    bcast_vec(psi_iso_array);
    bcast_vec(A_iso_array);
    bcast_vec(phi_iso_array);
    bcast_vec(rsf_iso_array);
    bcast_vec(pert_iso_array);
    bcast_vec(pert_array);
    bcast_vec(rsf_array);
    bcast_vec(radius_array);
    bcast_vec(E_array); // charged stars: Maxwell data (re-read on rank 0 with BS_resolution_factor > 1)
    bcast_vec(Phi_e_array);
    bcast_vec(Omega_array);
#endif
}

#endif /* BOSONSTAR_CPP_ */
