#include "FiniteTempMatter.h"
#include "bose_gas.h"
#include "bogoliubov_table.h"
#include "EvolutionVariables.h"
#include "mathutils.h"

#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <iostream>

using std::max;
using std::min;

// ---------------------------------------------------------------------------------------------------------------------
// FTM arithmetic
FTM operator+(const FTM& a, const FTM& b) { return FTM{a.K_sigma + b.K_sigma, a.N_S + b.N_S, a.N_N + b.N_N, a.Sigma + b.Sigma, a.P_z + b.P_z, a.E + b.E}; }
FTM operator-(const FTM& a, const FTM& b) { return FTM{a.K_sigma - b.K_sigma, a.N_S - b.N_S, a.N_N - b.N_N, a.Sigma - b.Sigma, a.P_z - b.P_z, a.E - b.E}; }
FTM operator*(const FTM& a, const FTM& b) { return FTM{a.K_sigma * b.K_sigma, a.N_S * b.N_S, a.N_N * b.N_N, a.Sigma * b.Sigma, a.P_z * b.P_z, a.E * b.E}; }
FTM operator*(double c, const FTM& a) { return FTM{c * a.K_sigma, c * a.N_S, c * a.N_N, c * a.Sigma, c * a.P_z, c * a.E}; }

// ---------------------------------------------------------------------------------------------------------------------
// Equation of state (same function as FiniteTempRelaxer::pressure_Pthermal with use_suppression_factor = 0, but with
// analytic derivatives instead of finite differences)
double FiniteTempEoS::V(double s2) const
{
    s2 = max(0., s2);
    if (!solitonic) return m * m * s2 + lambda * s2 * s2;
    const double sc2 = max(1e-12, sigma_scale * sigma_scale);
    const double sh = 1. - 2. * s2 / sc2;
    return m * m * s2 * sh * sh + lambda * s2 * s2;
}
double FiniteTempEoS::dV(double s2) const
{
    if (!solitonic) return m * m + 2. * lambda * s2;
    const double x = s2 / max(1e-24, sigma_scale * sigma_scale);
    return m * m * (1. - 8. * x + 12. * x * x) + 2. * lambda * s2;
}
double FiniteTempEoS::ddV(double s2) const
{
    if (!solitonic) return 2. * lambda;
    const double sc2 = max(1e-12, sigma_scale * sigma_scale);
    return -8. * m * m / sc2 + 24. * m * m * s2 / (sc2 * sc2) + 2. * lambda;
}
double FiniteTempEoS::dddV(double /*s2*/) const
{
    if (!solitonic) return 0.;
    const double sc2 = max(1e-12, sigma_scale * sigma_scale);
    return 24. * m * m / (sc2 * sc2);
}

// phonon speed^2 and the factor B = 1 + (1 - c^2) mu^2 / Xi (B = c^2 in Josephson equilibrium, B = 0 at the Landau pole)
void FiniteTempEoS::phonon_B(double mu, double sigma_sq, double Xi, double& c2, double& B) const
{
    const double s2 = max(0., sigma_sq);
    const double Xs = (std::abs(Xi) < 1e-12) ? ((Xi >= 0.) ? 1e-12 : -1e-12) : Xi;
    const double a = s2 * ddV(s2);
    double den = a - 2. * Xs;
    if (std::abs(den) < 1e-12) den = (den >= 0.) ? 1e-12 : -1e-12;
    c2 = max(1e-12, (a + max(0., cph_epsilon)) / den);
    B = 1. + (1. - c2) * mu * mu / Xs;
}

FiniteTempEoS::Thermo FiniteTempEoS::thermal(double T, double mu, double sigma_sq, double Xi) const
{
    Thermo th;
    if (!(T >= 1e-12)) return th;

    if (crossover_mode == 2)
    {
        // Bogoliubov quasiparticle pressure, tabulated (bogoliubov_table.h); mu_c = sqrt(-Xi), a = sigma^2 V''
        if (!(Xi < 0.)) return th;
        const double s2b = max(0., sigma_sq);
        const double mu_c = std::sqrt(-Xi);
        const double a = s2b * ddV(s2b), a_p = ddV(s2b) + s2b * dddV(s2b);
        double dg_ds2 = 0.;
        const double gfac = bogoliubov::gap_factor(s2b, bogoliubov_sigma_gap, &dg_ds2);
        double P, P_T, P_mu, P_a, P_c, P_g;
        bogoliubov::pressure_table(T, mu, mu_c, a, m, bogoliubov_gap_width, gfac, P, P_T, P_mu, P_a, P_c, P_g);
        if (!std::isfinite(P) || !std::isfinite(P_T) || !std::isfinite(P_mu) || !std::isfinite(P_a) || !std::isfinite(P_c)
            || !std::isfinite(P_g)) return th;
        th.P_th = P; th.s = P_T; th.n = P_mu;
        th.dF = 2. * (P_a * a_p + P_g * dg_ds2);
        th.dUps = P_c / mu_c; // -2 dP/dXi, dmu_c/dXi = -1/(2 mu_c)
        return th;
    }

    const double s2 = max(0., sigma_sq);
    const double Xs = (std::abs(Xi) < 1e-12) ? ((Xi >= 0.) ? 1e-12 : -1e-12) : Xi;

    // phonon speed (same regularisation as the relaxer)
    const double vpp = ddV(s2);
    const double a = s2 * vpp;
    const double a_p = vpp + s2 * dddV(s2); // da / d(sigma^2)
    const double num = a + max(0., cph_epsilon);
    double den = a - 2. * Xs;
    if (std::abs(den) < 1e-12) den = (den >= 0.) ? 1e-12 : -1e-12;
    double c2 = num / den;
    double dc2_dXi = 2. * num / (den * den);
    double dc2_ds2 = a_p * (den - num) / (den * den);
    if (c2 < 1e-12) { c2 = 1e-12; dc2_dXi = 0.; dc2_ds2 = 0.; }
    const double c = std::sqrt(c2);

    const double B0 = 1. + (1. - c2) * mu * mu / Xs;
    const double B_mu = 2. * (1. - c2) * mu / Xs, B_c2 = -mu * mu / Xs, B_Xs = -(1. - c2) * mu * mu / (Xs * Xs);
    // optional convex floor on B (B_floor = beta > 0): B_eff = B for B >= B1 = beta c^2, B_eff = B1^2/(2 B1 - B) below.
    // Equilibrium has B = c^2, so the background is untouched for beta < 1; the floor removes the pole of P_ph at B = 0
    // (and the non-convex B < 0 branch). B_eff is C^1, monotone and keeps P_ph convex in mu.
    double B = B0, Be_B = 1., Be_c2 = 0.;
    const double B1 = B_floor * c2;
    if (B_floor > 0. && B0 < B1)
    {
        const double d = 2. * B1 - B0; // > B1 > 0
        B = B1 * B1 / d; Be_B = B * B / (B1 * B1); Be_c2 = B_floor * 2. * B1 * (B1 - B0) / (d * d);
    }
    if (std::abs(B) < 1e-12) B = (B >= 0.) ? 1e-12 : -1e-12;

    const double kph = M_PI * M_PI / 90.;
    const double T4 = T * T * T * T;
    const double Pph = kph * c * T4 / (B * B);
    // partial derivatives of P_ph
    const double Pph_T = 4. * Pph / T;
    const double Pph_mu = -2. * Pph / B * Be_B * B_mu;
    const double Pph_c2 = Pph * (0.5 / c2 - 2. / B * (Be_B * B_c2 + Be_c2));
    const double Pph_Xi = -2. * Pph / B * Be_B * B_Xs + Pph_c2 * dc2_dXi;
    const double Pph_s2 = Pph_c2 * dc2_ds2;

    // free gas (Boltzmann or Bose-Einstein), P_g = (m/2pi)^{3/2} T^{5/2} F(x), x = (mu - m)/T
    const double xg = (mu - m) / T;
    double lnF, kap;
    bose_gas::lnF_kappa(xg, gas_statistics, lnF, kap);
    const double lnPg = 1.5 * std::log(m / (2. * M_PI)) + 2.5 * std::log(T) + lnF;
    const double Pg_T_over_Pg = (2.5 - xg * kap) / T;
    const double Pg_mu_over_Pg = kap / T;

    if (crossover_mode == 1)
    {
        // convex blend P_th = w(s2) P_ph + g(s2) P_gas
        const double kh = 0.5 * crossover_exponent;
        if (!(s2 > 0.))
        {
            if (!(sigma_gas > 0.)) return th;
            const double Pg = std::exp(lnPg);
            th.P_th = Pg; th.s = Pg * Pg_T_over_Pg; th.n = Pg * Pg_mu_over_Pg;
            return th;
        }
        const double x_ph0 = std::pow(s2 / (sigma_phonon * sigma_phonon), kh);
        const double x_g = (sigma_gas > 0.) ? std::pow(s2 / (sigma_gas * sigma_gas), kh) : 0.;
        const double w0 = -std::expm1(-x_ph0);
        const double w0_s2 = std::exp(-x_ph0) * x_ph0 * kh / s2;
        // optional gapped-phonon factor E = exp(-kappa/(s2 T)): folded into w (w = w0 E); its T derivative goes into s below
        const double Eg = (phonon_gap_kappa > 0.) ? std::exp(-phonon_gap_kappa / (s2 * T)) : 1.;
        const double lnE_T = (phonon_gap_kappa > 0.) ? phonon_gap_kappa / (s2 * T * T) : 0.;
        const double lnE_s2 = (phonon_gap_kappa > 0.) ? phonon_gap_kappa / (s2 * s2 * T) : 0.;
        const double w = w0 * Eg;
        const double w_s2 = w0_s2 * Eg + w * lnE_s2;
        const bool gas_on = sigma_gas > 0.; // sigma_gas <= 0: no free-gas component (phonons only)
        const double Pg = gas_on ? std::exp(lnPg - x_g) : 0.;  // g P_gas
        const double Pg_s2 = -Pg * x_g * kh / s2; // d(g P_gas)/d(s2)
        const bool ph = (w > 0.) && std::isfinite(Pph);
        th.P_th = (ph ? w * Pph : 0.) + Pg;
        th.s = (ph ? w * (Pph_T + lnE_T * Pph) : 0.) + Pg * Pg_T_over_Pg;
        th.n = (ph ? w * Pph_mu : 0.) + Pg * Pg_mu_over_Pg;
        th.dF = 2. * ((ph ? w * Pph_s2 + w_s2 * Pph : 0.) + Pg_s2);
        th.dUps = ph ? -2. * w * Pph_Xi : 0.;
        if (!std::isfinite(th.s) || !std::isfinite(th.n) || !std::isfinite(th.dF) || !std::isfinite(th.dUps)) { th = Thermo{}; th.P_th = Pg; }
        return th;
    }

    // q-norm interpolation, in logs: P_th = (P_ph^-q + P_g^-q)^(-1/q)
    const double qq = max(1e-12, q);
    if (!(Pph > 0.))
    {
        // degenerate phonon branch (B^2 -> inf etc.): fall back to the gas
        const double Pg = std::exp(lnPg);
        th.P_th = Pg; th.s = Pg * Pg_T_over_Pg; th.n = Pg * Pg_mu_over_Pg;
        return th;
    }
    const double lnPph = std::log(Pph);
    const double u1 = -qq * lnPph, u2 = -qq * lnPg;
    const double umax = max(u1, u2);
    const double lse = umax + std::log1p(std::exp(min(u1, u2) - umax));
    const double lnPth = -lse / qq;
    const double Pth = std::exp(lnPth);
    const double w_ph = std::exp((1. + qq) * (lnPth - lnPph)); // (P_th / P_ph)^{1+q}
    const double w_g = std::exp((1. + qq) * (lnPth - lnPg));
    const double Pg = std::exp(lnPg);

    th.P_th = Pth;
    th.s = w_ph * Pph_T + w_g * Pg * Pg_T_over_Pg;
    th.n = w_ph * Pph_mu + w_g * Pg * Pg_mu_over_Pg;
    th.dF = 2. * w_ph * Pph_s2;
    th.dUps = -2. * w_ph * Pph_Xi;
    if (!std::isfinite(th.s) || !std::isfinite(th.n)) { th = Thermo{}; th.P_th = Pth; }
    return th;
}

// ---------------------------------------------------------------------------------------------------------------------
// helpers

double FiniteTempMatter::deriv(const BSSNSlice* slice, const std::vector<double>& f, int j, int order, bool odd) const
{
    BSSNSlice::DerivStencil stn;
    slice->build_stencil(j, stn);
    double F[5];
    for (int k = 0; k < 5; k++) F[k] = f[stn.J[k]];
    if (odd && stn.flip0) F[0] = -F[0];
    if (odd && stn.flip1) F[1] = -F[1];
    const double h = stn.h;
    if (stn.outer_pos != 0)
    {
        if (order == 1)
            return (stn.outer_pos == 5) ? p5_stencil(h, F[0], F[1], F[2], F[3], F[4]) : p4_stencil(h, F[0], F[1], F[2], F[3], F[4]);
        return (stn.outer_pos == 5) ? (11. * F[0] - 56. * F[1] + 114. * F[2] - 104. * F[3] + 35. * F[4]) / (12. * h * h)
                                    : (-F[0] + 4. * F[1] + 6. * F[2] - 20. * F[3] + 11. * F[4]) / (12. * h * h);
    }
    return fivePointDeriv(h, order, F[0], F[1], F[2], F[3], F[4]);
}

namespace
{
bool solve4(double A[4][4], double b[4], double x[4])
{
    int idx[4] = {0, 1, 2, 3};
    double M[4][5];
    for (int i = 0; i < 4; i++) { for (int k = 0; k < 4; k++) M[i][k] = A[i][k]; M[i][4] = b[i]; }
    for (int c = 0; c < 4; c++)
    {
        int p = c;
        for (int r = c + 1; r < 4; r++) if (std::abs(M[r][c]) > std::abs(M[p][c])) p = r;
        if (!(std::abs(M[p][c]) > 1e-300)) return false;
        if (p != c) for (int k = 0; k < 5; k++) std::swap(M[p][k], M[c][k]);
        for (int r = c + 1; r < 4; r++)
        {
            const double f = M[r][c] / M[c][c];
            for (int k = c; k < 5; k++) M[r][k] -= f * M[c][k];
        }
    }
    for (int i = 3; i >= 0; i--)
    {
        double s = M[i][4];
        for (int k = i + 1; k < 4; k++) s -= M[i][k] * x[k];
        x[i] = s / M[i][i];
    }
    (void)idx;
    return true;
}
} // namespace

// Primitive recovery: find (T, mu, v, Pi_psi) with W n = N_N, W s = Sigma, w W^2 gamma_zz v = P_z, -Upsilon Pi = N_S.
bool FiniteTempMatter::recover(const FTM& U, double floor, const BSSNState& b, double sigma, double dz_sigma, double dz_psi,
                               double K_sigma, Point& p, double& res, bool use_E) const
{
    const double Evar = hrsc_energy ? U.Sigma : U.E;
    (void)dz_sigma; (void)K_sigma; // the thermal EoS has no X dependence (delta Y = 0)
    const double chi = max(st->min_chi, b.chi);
    const double g_zz = b.h_zz / chi;
    const double g_ZZ = chi / b.h_zz;
    const double s2 = sigma * sigma;
    const double grad_psi2 = g_ZZ * dz_psi * dz_psi;

    const bool no_fluid = !(U.N_N > floor) || !(U.Sigma > floor);
    if (no_fluid)
    {
        // T = 0: Upsilon = sigma^2 exactly
        p.T = 0.; p.v = 0.;
        if (s2 > 1e-300) p.Pi = -U.N_S / s2;
        p.mu = -p.Pi;
        res = 0.;
        return true;
    }

    // unknowns y = (ln T, mu, sqrt(g_zz) v, Pi)
    double y[4] = {std::log(max(1e-300, p.T > 0. ? p.T : 1e-3)), p.mu, std::sqrt(g_zz) * p.v, p.Pi};
    const double scale_S = max(std::abs(U.N_S), 1e-300);

    auto residual = [&](const double* yy, double* r) -> bool
    {
        const double T = std::exp(yy[0]), mu = yy[1], u = yy[2], Pi = yy[3];
        if (!(u * u < 1.)) return false;
        const double W = 1. / std::sqrt(1. - u * u);
        const double Xi = -Pi * Pi + grad_psi2;
        const FiniteTempEoS::Thermo th = eos.thermal(T, mu, s2, Xi);
        const double w = T * th.s + mu * th.n;
        const double Ups = s2 + th.dUps;
        r[0] = W * th.n / U.N_N - 1.;
        r[1] = use_E ? ((w * W * W - th.P_th) / Evar - 1.) : (W * th.s / U.Sigma - 1.);
        // P_z = w W^2 g_zz v = w W^2 sqrt(g_zz) u, scaled by the enthalpy density W w ~ T Sigma + mu N_N
        r[2] = (w * W * W * std::sqrt(g_zz) * u - U.P_z) / (std::sqrt(g_zz) * max(1e-300, T * U.Sigma + mu * U.N_N));
        r[3] = (-Ups * Pi - U.N_S) / scale_S;
        return std::isfinite(r[0]) && std::isfinite(r[1]) && std::isfinite(r[2]) && std::isfinite(r[3]);
    };
    auto norm = [](const double* r) { return max(max(std::abs(r[0]), std::abs(r[1])), max(std::abs(r[2]), std::abs(r[3]))); };

    double r[4];
    if (!residual(y, r))
    {
        // reset to the T -> 0 guess
        y[0] = std::log(1e-3); y[2] = 0.; if (s2 > 1e-300) y[3] = -U.N_S / s2; y[1] = -y[3];
        if (!residual(y, r)) { res = 1e300; return false; }
    }
    double nr = norm(r);
    int it = 0;
    for (; it < c2p_max_iter && nr > c2p_tol; it++)
    {
        double J[4][4];
        for (int k = 0; k < 4; k++)
        {
            double yp[4] = {y[0], y[1], y[2], y[3]};
            const double hk = 1e-7 * max(1., std::abs(y[k]));
            yp[k] += hk;
            double rp[4];
            if (!residual(yp, rp))
            {
                yp[k] = y[k] - hk;
                if (!residual(yp, rp)) { res = nr; return false; }
                for (int i = 0; i < 4; i++) J[i][k] = (r[i] - rp[i]) / hk;
            }
            else
                for (int i = 0; i < 4; i++) J[i][k] = (rp[i] - r[i]) / hk;
        }
        double rhs[4] = {-r[0], -r[1], -r[2], -r[3]}, dy[4];
        if (!solve4(J, rhs, dy)) { res = nr; return false; }
        // limit the ln T step and backtrack on the residual norm
        const double lim = 1.0;
        double fac = 1.;
        if (std::abs(dy[0]) > lim) fac = lim / std::abs(dy[0]);
        bool accepted = false;
        for (int ls = 0; ls < 30; ls++)
        {
            double yt[4], rt[4];
            for (int k = 0; k < 4; k++) yt[k] = y[k] + fac * dy[k];
            if (residual(yt, rt) && norm(rt) < nr)
            {
                for (int k = 0; k < 4; k++) { y[k] = yt[k]; r[k] = rt[k]; }
                nr = norm(r);
                accepted = true;
                break;
            }
            fac *= 0.5;
        }
        if (!accepted) break;
    }

    p.T = std::exp(y[0]); p.mu = y[1]; p.v = y[2] / std::sqrt(g_zz); p.Pi = y[3];
    res = nr;
    return nr <= 1e-8;
}

// ---------------------------------------------------------------------------------------------------------------------

// normal-fluid (adiabatic, fixed s/n and fixed condensate) sound speed^2 c_n^2 = (dP/de)_{s/n}; 1 if undefined
double FiniteTempMatter::normal_sound_speed2(double T, double mu, double s2, double Xi) const
{
    const FiniteTempEoS::Thermo t0 = eos.thermal(T, mu, s2, Xi);
    if (!(t0.s > 0.) || !(t0.n > 0.)) return 1.;
    const double hT = 1e-5 * T, hm = 1e-5 * max(1e-3, std::abs(mu));
    const FiniteTempEoS::Thermo tp = eos.thermal(T + hT, mu, s2, Xi), tm = eos.thermal(T - hT, mu, s2, Xi);
    const FiniteTempEoS::Thermo up = eos.thermal(T, mu + hm, s2, Xi), um = eos.thermal(T, mu - hm, s2, Xi);
    const double s_T = (tp.s - tm.s) / (2. * hT), n_T = (tp.n - tm.n) / (2. * hT);
    const double s_m = (up.s - um.s) / (2. * hm), n_m = (up.n - um.n) / (2. * hm);
    const double x = t0.s / t0.n;
    const double dT = s_m - x * n_m, dm = -(s_T - x * n_T); // d(s/n) = 0
    const double dP = t0.s * dT + t0.n * dm;
    const double de = T * (s_T * dT + s_m * dm) + mu * (n_T * dT + n_m * dm);
    const double c2 = dP / de;
    return (std::isfinite(c2) && c2 > 0.) ? min(1., c2) : 1.;
}

void FiniteTempMatter::prepare(BSSNSlice* slice)
{
    const int N = (int)slice->states2.size();
    pts.resize(N);
    f_sigma.resize(N); f_T.resize(N); f_mu.resize(N);
    coef_S.resize(N); flux_S.resize(N); atm.assign(N, 0); bath.assign(N, 0); atm_w.assign(N, 0.); vel_V.assign(N, 0.); av_Q.assign(N, 0.); av_theta.assign(N, 0.); flux_N.resize(N); flux_Sig.resize(N); flux_P.resize(N);
    f_aPv.assign(N, 0.); flux_E.assign(N, 0.); f_aPi.assign(N, 0.);
    f_aP.assign(N, 0.); f_lam.assign(N, 0.); f_s2.assign(N, 0.); f_Xi.assign(N, 0.);
    hrsc_c2p_reset = 0;
    landau_removed = 0;
    const bool hr2 = (hrsc_mode == 2);
    const bool dual = hr2 && hrsc_dual;
    f_E.assign(N, 0.);
    energy_used = 0;
    std::vector<double> cn_old = f_cn;
    f_cn.assign(N, 0.);
    if (dual)
    {
        std::vector<char> sf(N, 0);
        if ((int)pts.size() == N)
            for (int j = 1; j + 1 < N; j++)
            {
                const Point& a = pts[j - 1]; const Point& c = pts[j + 1];
                if (!(a.T > 0.) || !(c.T > 0.) || !(a.P_th > 0.) || !(c.P_th > 0.)) continue;
                const double ratio = max(a.P_th, c.P_th) / min(a.P_th, c.P_th);
                const double cn = ((int)cn_old.size() == N) ? cn_old[j] : 1.;
                if (a.v - c.v > shock_mach * cn && ratio > 1. + shock_eps) sf[j] = 1;
            }
        shock_flag.assign(N, 0);
        for (int j = 0; j < N; j++)
            if (sf[j]) for (int k = max(0, j - 1); k <= min(N - 1, j + 1); k++) shock_flag[k] = 1;
    }
    if ((int)guess.size() != N) guess.assign(N, Point{});

    for (int j = 0; j < N; j++)
    {
        const CSF& c = slice->states2[j].csf;
        f_sigma[j] = std::sqrt(c.phi_re * c.phi_re + c.phi_im * c.phi_im);
    }

    c2p_failures = 0;
    theta_capped = 0;
    max_c2p_res = 0.;
    fluid_atm.assign(N, 0);
    double max_NN = 0.;
    for (int j = 0; j < N; j++)
        if (!(f_sigma[j] < fluid_sigma_min)) max_NN = max(max_NN, slice->states2[j].ftm.N_N); // evolved fluid only
    if (fluid_atm_fixed && !(max_NN0 > 0.)) max_NN0 = max_NN; // freeze the reference at the first call (t = 0)
    const double floor = max(n_floor, fluid_atm_frac * ((fluid_atm_fixed && max_NN0 > 0.) ? max_NN0 : max_NN));
    for (int j = 0; j < N; j++)
    {
        State& s = slice->states2[j];
        const BSSNState& b = s.bssn;
        const double chi = max(st->min_chi, b.chi);
        const double g_zz = b.h_zz / chi, g_ZZ = chi / b.h_zz;
        const double sig = f_sigma[j];
        const double s2 = sig * sig;
        const double dre = slice->d_z(v_phi_re, j, 1), dim = slice->d_z(v_phi_im, j, 1);
        const double cross = s.csf.phi_re * dim - s.csf.phi_im * dre; // sigma^2 d_z psi
        const double dz_psi = (s2 > 1e-300) ? cross / s2 : 0.;
        const double dz_sigma = (sig > 1e-300) ? (s.csf.phi_re * dre + s.csf.phi_im * dim) / sig : 0.;

        const double alpha = b.alpha;
        atm[j] = !(sig >= sigma_atm);
        if (atm[j])
        {
            // CSF owns (phi, K_phi) here: slave K_sigma and N_S to it, normal component absent
            const double Kre = s.csf.K_phi_re, Kim = s.csf.K_phi_im;
            s.ftm.K_sigma = (sig > 1e-300) ? (s.csf.phi_re * Kre + s.csf.phi_im * Kim) / sig : 0.;
            s.ftm.N_S = 2. * (s.csf.phi_re * Kim - s.csf.phi_im * Kre);
            Point p{};
            p.sigma = sig; p.dz_sigma = dz_sigma; p.dz_psi = dz_psi; p.cross = cross;
            p.Pi = (s2 > 1e-300) ? -s.ftm.N_S / s2 : 0.;
            p.mu = -p.Pi; p.W = 1.; p.Ups = s2;
            p.Xi = -p.Pi * p.Pi + g_ZZ * dz_psi * dz_psi;
            pts[j] = p;
            fluid_atm[j] = 1;
            s.ftm.P_z = 0.;
            // only enter s T' + n mu' next to the fluid edge: continue them with the Tolman/Klein laws (T, mu ~ 1 / alpha)
            // so that the edge points stay in hydrostatic balance
            const double ar = (j > 0) ? slice->states2[j - 1].bssn.alpha / alpha : 1.;
            f_T[j] = (j > 0) ? f_T[j - 1] * ar : 0.;
            f_mu[j] = (j > 0) ? f_mu[j - 1] * ar : p.mu;
            coef_S[j] = alpha * g_ZZ;
            flux_S[j] = coef_S[j] * cross;
            flux_N[j] = flux_Sig[j] = flux_P[j] = 0.;
            vel_V[j] = -b.beta;
            f_lam[j] = std::abs(b.beta);
            f_aPi[j] = alpha * p.Pi;
            f_s2[j] = s2; f_Xi[j] = p.Xi;
            continue;
        }

        Point p = guess[j];
        double res = 0.;
        bath[j] = (sig < fluid_sigma_min) && j < (int)T_alpha0.size() && T_alpha0[j] > 0.;
        if (hr2) { s.ftm.N_N = max(0., s.ftm.N_N); s.ftm.Sigma = max(0., s.ftm.Sigma); } // positivity (round-off level)
        if (excise_r > 0. && ((double)j + st->grid_offset) * st->dr < excise_r) { s.ftm.N_N = 0.; s.ftm.Sigma = 0.; s.ftm.P_z = 0.; }
        fluid_atm[j] = !(s.ftm.N_N > floor) || !(s.ftm.Sigma > floor) || bath[j];
        // smooth taper of the normal-fluid evolution between floor and fluid_atm_taper * floor (1 = hard switch)
        if (fluid_atm[j]) atm_w[j] = 0.;
        else if (fluid_atm_taper > 1. && !hr2)
        {
            const double x = min(1., max(0., (s.ftm.N_N / floor - 1.) / (fluid_atm_taper - 1.)));
            atm_w[j] = x * x * (3. - 2. * x);
        }
        else atm_w[j] = 1.;
        if (fluid_atm[j]) s.ftm.P_z = 0.;
        if (fluid_atm[j] && hr2 && atm_reset && !bath[j]) { s.ftm.N_N = 0.; s.ftm.Sigma = 0.; }
        if (bath[j])
        {
            // 1D Newton for Pi at T = T_bath, mu = mu_bath, v = 0: -Upsilon(T, mu, Xi(Pi)) Pi = N_S
            const double Tb = T_alpha0[j] / b.alpha, mub = mu_alpha0[j] / b.alpha;
            const double gp2 = g_ZZ * dz_psi * dz_psi;
            auto fres = [&](double Pi) { return -(s2 + eos.thermal(Tb, mub, s2, -Pi * Pi + gp2).dUps) * Pi - s.ftm.N_S; };
            double Pi = (p.Pi < 0.) ? p.Pi : ((s2 > 1e-300) ? -s.ftm.N_S / s2 : -1.);
            bool ok = false;
            for (int it = 0; it < 40; it++)
            {
                const double f0 = fres(Pi);
                if (std::abs(f0) <= 1e-13 * max(1e-300, std::abs(s.ftm.N_S))) { ok = true; break; }
                const double h = 1e-7 * max(1., std::abs(Pi));
                const double df = (fres(Pi + h) - fres(Pi - h)) / (2. * h);
                if (!(std::abs(df) > 0.)) break;
                double step = -f0 / df;
                if (std::abs(step) > 0.2 * std::abs(Pi)) step = std::copysign(0.2 * std::abs(Pi), step);
                Pi += step;
            }
            if (!ok) c2p_failures++;
            p.T = Tb; p.mu = mub; p.Pi = Pi; p.v = 0.;
            res = 0.;
        }
        else if (!recover(s.ftm, floor, b, sig, dz_sigma, dz_psi, s.ftm.K_sigma, p, res, hrsc_energy))
        {
            if (hr2 && s.ftm.N_N < 10. * floor)
            {
                // a barely resolved cell next to the vacuum edge: reset it to the atmosphere (keeps N_N, Sigma; drops P_z)
                hrsc_c2p_reset++;
                p.T = 0.; p.v = 0.; p.Pi = (s2 > 1e-300) ? -s.ftm.N_S / s2 : 0.; p.mu = -p.Pi; res = 0.;
                fluid_atm[j] = 1; atm_w[j] = 0.; s.ftm.P_z = 0.;
            }
            else c2p_failures++;
            static const bool dbg = std::getenv("FT_C2P_DEBUG") != nullptr;
            if (dbg)
                std::cerr << "[c2p fail] j=" << j << " sigma=" << sig << " N_N=" << s.ftm.N_N << " Sigma=" << s.ftm.Sigma
                          << " N_S=" << s.ftm.N_S << " P_z=" << s.ftm.P_z << " -> T=" << p.T << " mu=" << p.mu << " Pi=" << p.Pi
                          << " v=" << p.v << " res=" << res << '\n';
        }
        if (hr2 && landau_cut > 0. && !fluid_atm[j] && p.T > 0.)
        {
            double c2b, Bb;
            eos.phonon_B(p.mu, s2, -p.Pi * p.Pi + g_ZZ * dz_psi * dz_psi, c2b, Bb);
            if (!(Bb > landau_cut * c2b))
            {
                landau_removed++;
                p.T = 0.; p.v = 0.; p.Pi = (s2 > 1e-300) ? -s.ftm.N_S / s2 : 0.; p.mu = -p.Pi; res = 0.;
                fluid_atm[j] = 1; atm_w[j] = 0.; s.ftm.P_z = 0.; s.ftm.N_N = 0.; s.ftm.Sigma = 0.; s.ftm.E = 0.;
            }
        }
        if (hr2 && T_cap > 0. && !fluid_atm[j] && p.T > T_cap && s.ftm.N_N < 1e-2 * max_NN)
        {
            hrsc_c2p_reset++;
            p.T = 0.; p.v = 0.; p.Pi = (s2 > 1e-300) ? -s.ftm.N_S / s2 : 0.; p.mu = -p.Pi; res = 0.;
            fluid_atm[j] = 1; atm_w[j] = 0.; s.ftm.P_z = 0.;
            if (atm_reset) { s.ftm.N_N = 0.; s.ftm.Sigma = 0.; }
        }
        if (std::isfinite(res)) max_c2p_res = max(max_c2p_res, res);
        bool used_E = false;
        if (dual && !fluid_atm[j] && !bath[j] && shock_flag[j] && p.T > 0. && s.ftm.E > floor)
        {
            Point pe = p; double re = 0.;
            if (recover(s.ftm, floor, b, sig, dz_sigma, dz_psi, s.ftm.K_sigma, pe, re, true) && pe.T > 0.) { p = pe; used_E = true; energy_used++; }
        }
        guess[j] = p;

        p.sigma = sig; p.dz_sigma = dz_sigma; p.dz_psi = dz_psi; p.cross = cross;
        p.Xi = -p.Pi * p.Pi + g_ZZ * dz_psi * dz_psi;
        const FiniteTempEoS::Thermo th = eos.thermal(p.T, p.mu, s2, p.Xi);
        const double u2 = min(1. - 1e-15, g_zz * p.v * p.v);
        p.W = 1. / std::sqrt(1. - u2);
        p.P_th = th.P_th; p.s = th.s; p.n = th.n; p.dF = th.dF; p.dUps = th.dUps;
        p.w = p.T * p.s + p.mu * p.n;
        p.Ups = s2 + th.dUps;
        if (bath[j]) { s.ftm.N_N = p.n; s.ftm.Sigma = hrsc_energy ? (p.w - p.P_th) : p.s; }
        if (dual)
        {
            if (used_E) s.ftm.Sigma = p.W * p.s;                                  // shock: entropy from the energy
            else s.ftm.E = (fluid_atm[j] || !(p.T > 0.)) ? 0. : p.w * p.W * p.W - p.P_th; // smooth: energy from the entropy
        }
        f_E[j] = hrsc_energy ? s.ftm.Sigma : s.ftm.E;
        if (theta1 > 0. && !fluid_atm[j] && p.T > 0.)
        {
            p.J = p.W * (p.Pi + p.v * dz_psi) + p.mu;
            const double hmu = 1e-6 * max(1e-3, std::abs(p.mu));
            const double n_mu = (eos.thermal(p.T, p.mu + hmu, s2, p.Xi).n - eos.thermal(p.T, p.mu - hmu, s2, p.Xi).n) / (2. * hmu);
            const double rate = b.alpha * (1. / max(1e-300, p.W * n_mu) + 1. / max(1e-300, p.Ups));
            p.theta = theta_implicit ? 0. : theta1; // implicit: applied by relax_conversion after each step instead
            if (!theta_implicit && dt > 0. && theta1 * rate * dt > theta_cfl) { p.theta = theta_cfl / (rate * dt); theta_capped++; }
            if (!(n_mu > 0.) || !(p.Ups > 0.)) p.theta = 0.;
        }
        pts[j] = p;

        // derived SBSE momenta: K_phi = (phi / sigma) K_sigma - (i / 2) phi Pi_psi
        const double ks = (sig > 1e-300) ? s.ftm.K_sigma / sig : 0.;
        s.csf.K_phi_re = s.csf.phi_re * ks + 0.5 * s.csf.phi_im * p.Pi;
        s.csf.K_phi_im = s.csf.phi_im * ks - 0.5 * s.csf.phi_re * p.Pi;

        const double ar = (j > 0) ? slice->states2[j - 1].bssn.alpha / alpha : 1.;
        const bool cont = fluid_atm[j] && !bath[j] && j > 0 && !(p.T > 0.);
        f_T[j] = cont ? f_T[j - 1] * ar : p.T;
        f_mu[j] = cont ? f_mu[j - 1] * ar : p.mu;
        // alpha Upsilon gamma^zz d_z psi, with Upsilon d_z psi = (Upsilon / sigma^2) (sigma^2 d_z psi)
        coef_S[j] = (s2 > 1e-300) ? alpha * g_ZZ * (p.Ups / s2) : alpha * g_ZZ;
        flux_S[j] = coef_S[j] * cross;
        vel_V[j] = alpha * p.v - b.beta;
        flux_N[j] = alpha * s.ftm.N_N * p.v;
        flux_Sig[j] = alpha * s.ftm.Sigma * p.v;
        flux_P[j] = alpha * s.ftm.P_z * p.v;
        f_s2[j] = s2; f_Xi[j] = p.Xi;
        if (hr2)
        {
            f_aP[j] = alpha * p.P_th;
            f_aPv[j] = alpha * p.P_th * p.v;
            flux_E[j] = alpha * p.w * p.W * p.W * p.v;
            f_aPi[j] = alpha * p.Pi;
            double lam = std::abs(vel_V[j]);
            if (!fluid_atm[j] && p.T > 0.)
            {
                const double cs2 = normal_sound_speed2(p.T, p.mu, s2, p.Xi);
                const double c = std::sqrt(min(1., max(0., cs2)));
                f_cn[j] = c;
                const double u = std::sqrt(g_zz) * p.v;
                const double lp = (u + c) / (1. + u * c), lm = (u - c) / (1. - u * c);
                lam = max(std::abs(alpha * lp / std::sqrt(g_zz) - b.beta), std::abs(alpha * lm / std::sqrt(g_zz) - b.beta));
            }
            f_lam[j] = lam;
        }
    }

    // artificial bulk viscosity on the normal fluid (von Neumann-Richtmyer + linear term), active only in compression:
    // Q = w [c_q (dr theta)^2 + c_l c_s dr |theta|] for theta = div v < 0
    if (av_quad > 0. || av_lin > 0.)
    {
        std::vector<double> fv(N);
        for (int j = 0; j < N; j++) fv[j] = pts[j].v;
        const double d = st->D - 2.;
        for (int j = 0; j < N; j++)
        {
            av_Q[j] = 0.; av_theta[j] = 0.;
            if (atm[j] || fluid_atm[j] || !(pts[j].T > 0.)) continue;
            BSSNSlice::DerivStencil stn;
            slice->build_stencil(j, stn);
            const double z = (double)j * stn.h + st->grid_offset * stn.h; // uniform grid without refinement
            const double vz = deriv(slice, fv, j, 1, true);
            const double th = (z > st->min_z) ? (vz + d * fv[j] / z) : (d + 1.) * vz;
            av_theta[j] = th;
            if (th < 0.)
            {
                const double h = stn.h;
                av_Q[j] = pts[j].w * (av_quad * h * h * th * th + av_lin * av_cs * h * (-th));
            }
        }
    }
}

void FiniteTempMatter::initialize_static(BSSNSlice& slice, const std::vector<FiniteTempPoint>& bg)
{
    const int N = (int)slice.states2.size();
    guess.assign(N, Point{});
    T_alpha0.assign(N, 0.);
    mu_alpha0.assign(N, 0.);
    for (int j = 0; j < N; j++)
    {
        State& s = slice.states2[j];
        const double s2 = s.csf.phi_re * s.csf.phi_re + s.csf.phi_im * s.csf.phi_im;
        const double T = (j < (int)bg.size()) ? bg[j].T : 0.;
        const double mu = (j < (int)bg.size()) ? bg[j].mu : 0.;
        const FiniteTempEoS::Thermo th = eos.thermal(T, mu, s2, -mu * mu);
        s.ftm.K_sigma = 0.;
        s.ftm.N_S = (s2 + th.dUps) * mu;
        s.ftm.N_N = th.n;
        s.ftm.Sigma = hrsc_energy ? (T * th.s + mu * th.n - th.P_th) : th.s;
        s.ftm.E = T * th.s + mu * th.n - th.P_th;
        s.ftm.P_z = 0.;
        guess[j].T = T; guess[j].mu = mu; guess[j].v = 0.; guess[j].Pi = -mu;
        T_alpha0[j] = T * s.bssn.alpha;
        mu_alpha0[j] = mu * s.bssn.alpha;
    }
}

FTM FiniteTempMatter::rhs(BSSNSlice* slice, int j, double z, double d_z_alpha, double d_z_chi, double d_z_h_zz,
                          double d_z_h_ww, double d_z_beta, double chris_Zzz, double chris_Zww) const
{
    const State& s = slice->states2[j];
    const BSSNState& b = s.bssn;
    const Point& p = pts[j];
    const double D = st->D;
    const double d = D - 2.;
    const double min_z = st->min_z;
    const double alpha = b.alpha, beta = b.beta, K = b.K;
    const double chi = max(st->min_chi, b.chi);
    const double h_ZZ = 1. / b.h_zz, h_WW = 1. / b.h_ww;
    const double g_ZZ = chi * h_ZZ;

    // volume-element gradient used by Div[F] (exact for arbitrary h_zz, h_ww)
    const double g_ln = 0.5 * d_z_h_zz * h_ZZ + 0.5 * d * d_z_h_ww * h_WW - 0.5 * (D - 1.) * d_z_chi / chi;
    // divergence of an odd radial flux F (F/z -> F' at the origin) or of an even O(z^2) flux (F/z -> 0)
    auto div_odd = [&](const std::vector<double>& F) {
        const double Fz = deriv(slice, F, j, 1, true);
        return (z > min_z) ? (Fz + F[j] * (g_ln + d / z)) : ((d + 1.) * Fz + F[j] * g_ln);
    };
    auto div_even = [&](const std::vector<double>& F) {
        const double Fz = deriv(slice, F, j, 1, false);
        return (z > min_z) ? (Fz + F[j] * (g_ln + d / z)) : (Fz + F[j] * g_ln);
    };

    FTM r{};

    // condensate amplitude: d_t K_sigma = beta K_sigma' + alpha K K_sigma - (gamma^zz alpha' sigma' + alpha Lap sigma)/2
    //                                     + alpha (V' + Xi - delta F) sigma / 2
    const double sz = deriv(slice, f_sigma, j, 1, false);
    const double szz = deriv(slice, f_sigma, j, 2, false);
    const double sz_over_z = (z > min_z) ? sz / z : szz;
    const double lap = chi * (h_ZZ * (szz - chris_Zzz * sz) + d * h_WW * (sz_over_z - chris_Zww * sz))
                       - 0.5 * (D - 3.) * h_ZZ * d_z_chi * sz;
    const double sig = p.sigma;
    r.K_sigma = beta * slice->d_z(v_K_sigma, j, 1) + alpha * K * s.ftm.K_sigma
                - 0.5 * (g_ZZ * d_z_alpha * sz + alpha * lap)
                + 0.5 * alpha * (eos.dV(sig * sig) + p.Xi - p.dF) * sig;

    // superfluid charge
    // Div[alpha Upsilon gamma^zz psi'] written as Div[C X] with C = alpha gamma^zz Upsilon / sigma^2 (even) and
    // X = sigma^2 psi' = phi_re phi_im' - phi_im phi_re' (odd), using X' = phi_re phi_im'' - phi_im phi_re'' so that the
    // phase Laplacian uses compact second-derivative stencils (a derivative of a derivative leaves the 2h mode
    // undamped and goes unstable at the origin); at T = 0 this is exactly what the CSF Klein-Gordon equation discretizes.
    {
        const double C = coef_S[j], Cz = deriv(slice, coef_S, j, 1, false);
        const double X = p.cross;
        const double Xz = s.csf.phi_re * slice->d_z(v_phi_im, j, 2) - s.csf.phi_im * slice->d_z(v_phi_re, j, 2);
        const double div_S = (z > min_z) ? (Cz * X + C * Xz + C * X * (g_ln + d / z)) : ((d + 1.) * C * Xz + C * X * g_ln);
        r.N_S = beta * slice->d_z(v_N_S, j, 1) + alpha * K * s.ftm.N_S - div_S;
    }

    // HRSC option for the normal-fluid transport: the principal part -(V U)' with coordinate velocity V = alpha v - beta
    // is a finite-volume difference of local Lax-Friedrichs fluxes from MC-limited reconstructions of U and V; the
    // remaining (lower-order) pieces of beta U' - Div[alpha v U] are added pointwise.
    BSSNSlice::DerivStencil stn;
    slice->build_stencil(j, stn);
    const bool fv = hrsc && stn.outer_pos == 0 && !stn.flip0 && !stn.flip1; // centred scheme on the two points next to the origin
    auto mc = [](double a, double b) {
        if (a * b <= 0.) return 0.;
        const double m = min(2. * std::abs(a), min(2. * std::abs(b), 0.5 * std::abs(a + b)));
        return std::copysign(m, a);
    };
    // d/dz of the flux V U at j; u_odd: parity of U (V is odd)
    auto fv_flux_dz = [&](auto get, bool u_odd) {
        double u[5], V[5];
        for (int k = 0; k < 5; k++)
        {
            const int jj = stn.J[k];
            const bool fl = (k == 0 && stn.flip0) || (k == 1 && stn.flip1);
            u[k] = get(slice->states2[jj].ftm) * ((fl && u_odd) ? -1. : 1.);
            V[k] = vel_V[jj] * (fl ? -1. : 1.);
        }
        double su[3], sV[3];
        for (int k = 1; k <= 3; k++) { su[k - 1] = mc(u[k] - u[k - 1], u[k + 1] - u[k]); sV[k - 1] = mc(V[k] - V[k - 1], V[k + 1] - V[k]); }
        auto flux = [&](double uL, double uR, double VL, double VR) {
            const double a = max(std::abs(VL), std::abs(VR)) + alpha * hrsc_cmax;
            return 0.5 * (VL * uL + VR * uR) - 0.5 * a * (uR - uL);
        };
        const double Fp = flux(u[2] + 0.5 * su[1], u[3] - 0.5 * su[2], V[2] + 0.5 * sV[1], V[3] - 0.5 * sV[2]);
        const double Fm = flux(u[1] + 0.5 * su[0], u[2] - 0.5 * su[1], V[1] + 0.5 * sV[0], V[2] - 0.5 * sV[1]);
        return (Fp - Fm) / stn.h;
    };
    const double geo = (z > min_z) ? (g_ln + d / z) : g_ln;
    const bool fv2 = (hrsc_mode == 2) && stn.outer_pos == 0 && !stn.flip0 && !stn.flip1 && z > min_z;
    // mode 2: interface fluxes (N_N, Sigma, P_z) between stencil points kL and kL + 1
    auto llf2 = [&](int kL, double F[3]) {
        double q[5][9];
        for (int k = 0; k < 5; k++)
        {
            const int jj = stn.J[k];
            const FTM& U = slice->states2[jj].ftm;
            q[k][0] = U.N_N; q[k][1] = U.Sigma; q[k][2] = U.P_z; q[k][3] = vel_V[jj]; q[k][4] = f_aP[jj]; q[k][5] = f_lam[jj];
            q[k][6] = f_aPv[jj];
            q[k][7] = hrsc_energy ? U.Sigma : U.E;
            q[k][8] = (U.N_N > 0.) ? U.Sigma / U.N_N : 0.;
        }
        double L[9], R[9];
        for (int c = 0; c < 9; c++)
        {
            const double sl = mc(q[kL][c] - q[kL - 1][c], q[kL + 1][c] - q[kL][c]);
            const double sr = mc(q[kL + 1][c] - q[kL][c], q[kL + 2][c] - q[kL + 1][c]);
            L[c] = q[kL][c] + 0.5 * sl;
            R[c] = q[kL + 1][c] - 0.5 * sr;
        }
        const double a = hrsc_csafety * max(q[kL][5], q[kL + 1][5]);
        for (int c = 0; c < 3; c++)
        {
            // pressure work in the energy flux: alpha P_th v
            const double PL = (c == 2) ? L[4] : ((c == 1 && hrsc_energy) ? L[6] : 0.);
            const double PR = (c == 2) ? R[4] : ((c == 1 && hrsc_energy) ? R[6] : 0.);
            const double FL = L[3] * L[c] + PL;
            const double FR = R[3] * R[c] + PR;
            F[c] = 0.5 * (FL + FR) - 0.5 * a * (R[c] - L[c]);
        }
        // energy (dual mode): F = V E + alpha P_th v
        F[3] = 0.5 * (L[3] * L[7] + L[6] + R[3] * R[7] + R[6]) - 0.5 * a * (R[7] - L[7]);
        // consistent multi-fluid advection of s/n: entropy flux = number flux x upwind s/n
        if (hrsc_cma) F[1] = F[0] * ((F[0] >= 0.) ? L[8] : R[8]);
    };
    double dF2[4] = {0., 0., 0., 0.};
    if (fv2)
    {
        double Fp[4], Fm[4];
        llf2(2, Fp); llf2(1, Fm);
        for (int c = 0; c < 4; c++) dF2[c] = (Fp[c] - Fm[c]) / stn.h;
    }

    // normal number and entropy
    if (fv2)
    {
        r.N_N = alpha * K * s.ftm.N_N - (dF2[0] + d_z_beta * s.ftm.N_N) - flux_N[j] * geo;
        r.Sigma = alpha * K * s.ftm.Sigma - (dF2[1] + d_z_beta * s.ftm.Sigma) - (hrsc_energy ? flux_E[j] : flux_Sig[j]) * geo;
    }
    else if (hrsc_energy)
    {
        r.N_N = beta * slice->d_z(v_N_N, j, 1) + alpha * K * s.ftm.N_N - div_odd(flux_N);
        r.Sigma = beta * slice->d_z(v_Sigma, j, 1) + alpha * K * s.ftm.Sigma - div_odd(flux_E);
    }
    else if (fv)
    {
        const double dN = fv_flux_dz([](const FTM& U) { return U.N_N; }, false);
        const double dS = fv_flux_dz([](const FTM& U) { return U.Sigma; }, false);
        const double fac = (z > min_z) ? 1. : (d + 1.);
        r.N_N = alpha * K * s.ftm.N_N - fac * (dN + d_z_beta * s.ftm.N_N) - flux_N[j] * geo;
        r.Sigma = alpha * K * s.ftm.Sigma - fac * (dS + d_z_beta * s.ftm.Sigma) - flux_Sig[j] * geo;
    }
    else
    {
        r.N_N = beta * slice->d_z(v_N_N, j, 1) + alpha * K * s.ftm.N_N - div_odd(flux_N);
        r.Sigma = beta * slice->d_z(v_Sigma, j, 1) + alpha * K * s.ftm.Sigma - div_odd(flux_Sig);
    }

    double rE = 0.;
    const bool dual = (hrsc_mode == 2) && hrsc_dual;
    if (dual)
    {
        if (fv2) rE = alpha * K * s.ftm.E - (dF2[3] + d_z_beta * s.ftm.E) - flux_E[j] * geo;
        else rE = beta * deriv(slice, f_E, j, 1, false) + alpha * K * s.ftm.E - div_odd(flux_E);
    }
    // normal momentum (Valencia-type sources; pressure force s grad T + n grad mu)
    const double Tz = deriv(slice, f_T, j, 1, false);
    const double muz = deriv(slice, f_mu, j, 1, false);
    const double dz_gzz = d_z_h_zz / chi - b.h_zz * d_z_chi / (chi * chi);
    const double wW2 = p.w * p.W * p.W;
    const double transport_P = fv ? (-fv_flux_dz([](const FTM& U) { return U.P_z; }, true) - flux_P[j] * geo)
                                  : (beta * slice->d_z(v_P_z, j, 1) - div_even(flux_P) + s.ftm.P_z * d_z_beta);
    if (fv2)
    {
        // conservative form: -alpha (s T' + n mu') = -(alpha P_th)' + P_th alpha' + alpha (dF (sigma^2)' - dUps Xi') / 2,
        // with (alpha P_th)' in the finite-volume flux difference
        const double s2z = deriv(slice, f_s2, j, 1, false), Xiz = deriv(slice, f_Xi, j, 1, false);
        r.P_z = -dF2[2] - flux_P[j] * geo + alpha * K * s.ftm.P_z + 0.5 * alpha * wW2 * p.v * p.v * dz_gzz
                - (wW2 - p.P_th) * d_z_alpha + 0.5 * alpha * (p.dF * s2z - p.dUps * Xiz);
    }
    else
    r.P_z = transport_P + alpha * K * s.ftm.P_z
            + 0.5 * alpha * wW2 * p.v * p.v * dz_gzz - wW2 * d_z_alpha - alpha * (p.s * Tz + p.n * muz);
    if (av_quad > 0. || av_lin > 0.)
    {
        // viscous pressure force and the matching entropy production Q (-theta) / T >= 0
        r.P_z -= alpha * deriv(slice, av_Q, j, 1, false);
        if (p.T > 0. && !hrsc_energy) r.Sigma += alpha * av_Q[j] * (-av_theta[j]) / p.T;
    }
    if (p.theta > 0.)
    {
        // conversion (draft theta_1 terms); N_S + N_N is conserved, entropy is produced
        const double c = alpha * p.theta * p.J;
        r.N_S += c;
        r.N_N -= c;
        r.Sigma += hrsc_energy ? c * p.Pi : c * p.J / p.T; // energy: -n.f with f^nu = -theta J d^nu psi
        rE += c * p.Pi;
        r.P_z -= c * p.dz_psi;
    }
    if (hrsc_energy || dual)
    {
        double& rEv = hrsc_energy ? r.Sigma : rE;
        // E = w W^2 - P_th: alpha K_ij S^ij - S^z alpha' + alpha (-n.f), f^nu = (dF d^nu sigma^2 - dUps d^nu Xi) / 2
        const double K_zz = (b.A_zz + b.h_zz * K / (D - 1.)) / chi;
        const double Sz = wW2 * p.v;
        rEv += alpha * (wW2 * K_zz * p.v * p.v + p.P_th * K) - Sz * d_z_alpha;
        if (!fluid_atm[j])
        {
            const double n_s2 = -4. * sig * s.ftm.K_sigma;                    // n.d sigma^2 (d_t sigma = beta sigma' - 2 alpha K_sigma)
            const double n_NS = (r.N_S - beta * slice->d_z(v_N_S, j, 1)) / alpha; // n.d N_S
            const double n_Pi = -(n_NS + p.Pi * n_s2) / max(1e-300, p.Ups);
            const double psz = p.dz_psi;
            const double K_ZZ = g_ZZ * g_ZZ * K_zz;
            const double aPiz = deriv(slice, f_aPi, j, 1, false);
            const double n_gZZ = 2. * K_ZZ - 2. * g_ZZ * d_z_beta / alpha;
            const double n_psz = (aPiz + d_z_beta * psz) / alpha;
            const double n_Xi = -2. * p.Pi * n_Pi + n_gZZ * psz * psz + 2. * g_ZZ * psz * n_psz;
            rEv += alpha * (-0.5 * p.dF * n_s2 + 0.5 * p.dUps * n_Xi);
        }
    }
    r.E = dual ? rE : 0.;
    {
        // debugging: report right-hand sides far above their natural scale (env FT_RHS_TRACE)
        static const bool tr = std::getenv("FT_RHS_TRACE") != nullptr;
        static int ntr = 0;
        if (tr && ntr < 40)
        {
            const double big = 1e2;
            if (!(std::abs(r.K_sigma) < big) || !(std::abs(r.N_S) < big) || !(std::abs(r.N_N) < big) || !(std::abs(r.Sigma) < big) || !(std::abs(r.P_z) < big))
            {
                ntr++;
                std::cerr << "[rhs] j=" << j << " z=" << z << " r: Ks=" << r.K_sigma << " NS=" << r.N_S << " NN=" << r.N_N << " Sg=" << r.Sigma << " Pz=" << r.P_z
                          << " | p: sig=" << p.sigma << " T=" << p.T << " mu=" << p.mu << " v=" << p.v << " Pi=" << p.Pi << " Xi=" << p.Xi << " Ups=" << p.Ups
                          << " dF=" << p.dF << " dUps=" << p.dUps << " Pth=" << p.P_th << " W=" << p.W << " dzpsi=" << p.dz_psi << " | alpha=" << alpha << " K=" << K
                          << " chi=" << chi << " fatm=" << (int)fluid_atm[j] << " fv2=" << fv2 << " dF2=" << dF2[0] << "," << dF2[1] << "," << dF2[2] << '\n';
            }
        }
    }
    if (fluid_atm[j] && fv2) r.P_z = 0.; // evolved atmosphere: N_N, Sigma keep their flux updates, v = 0
    else if (fluid_atm[j]) { r.N_N = 0.; r.Sigma = 0.; r.P_z = 0.; r.E = 0.; }
    else if (atm_w[j] < 1.) { r.N_N *= atm_w[j]; r.Sigma *= atm_w[j]; r.P_z *= atm_w[j]; }
    return r;
}

void FiniteTempMatter::stress_energy(const BSSNState& b, int j, double& rho, double& j_z, double& S_zz, double& S_ww) const
{
    const Point& p = pts[j];
    const double chi = max(st->min_chi, b.chi);
    const double g_zz = b.h_zz / chi;
    const double wW2 = p.w * p.W * p.W;
    const double P_z = wW2 * g_zz * p.v;
    rho = wW2 - p.P_th + p.dUps * p.Pi * p.Pi;
    j_z = P_z - p.dUps * p.Pi * p.dz_psi;
    S_zz = P_z * g_zz * p.v + p.P_th * b.h_zz / chi + p.dUps * p.dz_psi * p.dz_psi;
    S_ww = p.P_th * b.h_ww / chi;
}

FTM FiniteTempMatter::atmosphere_rhs(const State& s, const State& r) const
{
    const CSF& c = s.csf;
    const CSF& d = r.csf;
    const double sg = std::sqrt(c.phi_re * c.phi_re + c.phi_im * c.phi_im);
    FTM out{0., 0., 0., 0., 0.};
    out.N_S = 2. * (d.phi_re * c.K_phi_im + c.phi_re * d.K_phi_im - d.phi_im * c.K_phi_re - c.phi_im * d.K_phi_re);
    if (sg > 1e-300)
    {
        const double sg_dot = (c.phi_re * d.phi_re + c.phi_im * d.phi_im) / sg;
        const double Ks = (c.phi_re * c.K_phi_re + c.phi_im * c.K_phi_im) / sg;
        out.K_sigma = (d.phi_re * c.K_phi_re + c.phi_re * d.K_phi_re + d.phi_im * c.K_phi_im + c.phi_im * d.K_phi_im) / sg
                      - Ks * sg_dot / sg;
    }
    return out;
}

// Implicit (backward-Euler) theta_1 conversion, applied by operator splitting after each full RK4 step:
// at every evolved-fluid point find the converted charge d with d = alpha theta_1 h J(U0 + d e), where
// e = (dN_S, dN_N, dSigma, dP_z) = (1, -1, J/T, -d_z psi). Unconditionally stable for any theta_1 h; for
// theta_1 h -> infinity it projects onto chemical equilibrium J = 0.
void FiniteTempMatter::relax_conversion(BSSNSlice* slice, double h)
{
    if (!(theta1 > 0.) || !(h > 0.)) return;
    prepare(slice);
    const int N = (int)slice->states2.size();
    double max_NN = 0.;
    for (int j = 0; j < N; j++)
        if (!(f_sigma[j] < fluid_sigma_min)) max_NN = max(max_NN, slice->states2[j].ftm.N_N);
    if (fluid_atm_fixed && !(max_NN0 > 0.)) max_NN0 = max_NN; // freeze the reference at the first call (t = 0)
    const double floor = max(n_floor, fluid_atm_frac * ((fluid_atm_fixed && max_NN0 > 0.) ? max_NN0 : max_NN));
    for (int j = 0; j < N; j++)
    {
        if (atm[j] || fluid_atm[j]) continue;
        const Point p0 = pts[j];
        if (!(p0.T > 0.)) continue;
        State& st_j = slice->states2[j];
        const BSSNState& b = st_j.bssn;
        const FTM U0 = st_j.ftm;
        const double g_zz = b.h_zz / max(st->min_chi, b.chi);
        const double s2 = p0.sigma * p0.sigma;
        const double k0 = b.alpha * theta1 * h;
        // pole-enhanced rate theta_1 (c^2 / B)^p: unchanged in equilibrium (B = c^2), diverges at the Landau pole B -> 0
        auto rate_k = [&](const Point& q, double Xi_q) {
            if (!(theta_pole_p > 0.)) return k0;
            double c2, B;
            eos.phonon_B(q.mu, s2, Xi_q, c2, B);
            if (!(B > 1e-12 * c2)) return 1e12 * k0;
            return k0 * min(1e12, std::pow(c2 / B, theta_pole_p));
        };
        const double J0 = p0.W * (p0.Pi + p0.v * p0.dz_psi) + p0.mu;
        const double JT0 = hrsc_energy ? p0.Pi : J0 / p0.T; // energy form: dE = Pi dd
        FTM Ubest = U0;
        // evaluate g(d) = d - k J(U(d)); jt is the entropy factor J/T used for Sigma (trapezoidal in d)
        auto eval = [&](double d, double& g, double& jt, FTM& U) -> bool
        {
            double JT1 = JT0;
            Point q = p0;
            for (int pass = 0; pass < 2; pass++)
            {
                U = U0;
                U.N_S += d; U.N_N -= d; U.Sigma += d * 0.5 * (JT0 + JT1); U.P_z -= d * p0.dz_psi;
                if (!(U.N_N > floor) || !(U.Sigma > floor)) return false;
                double res = 0.;
                q = p0;
                if (!recover(U, floor, b, p0.sigma, p0.dz_sigma, p0.dz_psi, U0.K_sigma, q, res, hrsc_energy)) return false;
                if (!(q.T > 0.)) return false;
                const double W = 1. / std::sqrt(1. - min(1. - 1e-15, g_zz * q.v * q.v));
                const double J = W * (q.Pi + q.v * p0.dz_psi) + q.mu;
                JT1 = hrsc_energy ? q.Pi : J / q.T;
                const double gzz_inv = 1. / g_zz;
                g = d - rate_k(q, -q.Pi * q.Pi + gzz_inv * p0.dz_psi * p0.dz_psi) * J;
            }
            jt = JT1;
            return true;
        };
        // linearised first guess: dJ/dd ~ -(1/(W n_mu) + 1/Upsilon)
        const double hmu = 1e-6 * max(1e-3, std::abs(p0.mu));
        const double n_mu = (eos.thermal(p0.T, p0.mu + hmu, s2, p0.Xi).n - eos.thermal(p0.T, p0.mu - hmu, s2, p0.Xi).n) / (2. * hmu);
        const double rate = 1. / max(1e-300, p0.W * n_mu) + 1. / max(1e-300, p0.Ups);
        if (!(n_mu > 0.) || !(p0.Ups > 0.)) continue;
        const double k = rate_k(p0, p0.Xi);
        double da = 0., ga = 0. - k * J0;
        double db = k * J0 / (1. + k * rate), gb, jt;
        FTM U;
        bool ok = false;
        for (int it = 0; it < 30; it++)
        {
            int shrink = 0;
            while (!eval(db, gb, jt, U) && shrink < 20) { db = 0.5 * (da + db); shrink++; }
            if (shrink == 20) break;
            Ubest = U;
            if (std::abs(gb) <= 1e-12 * max(1e-12, std::abs(db)) + 1e-16) { ok = true; break; }
            const double denom = gb - ga;
            if (!(std::abs(denom) > 0.)) { ok = true; break; }
            const double dn = db - gb * (db - da) / denom;
            da = db; ga = gb; db = dn;
        }
        if (ok || Ubest.N_S != U0.N_S) st_j.ftm = Ubest;
    }
}
