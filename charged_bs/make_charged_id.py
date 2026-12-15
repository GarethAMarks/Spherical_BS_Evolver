#!/usr/bin/env python3
"""
Charged thin-shell (solitonic) boson stars as initial data for SBSE.

Uses the static Einstein-Maxwell-Klein-Gordon solver in this directory (emkg.py / emkg2.py / arc2.py: pseudo-arclength
continuation in the scaled central local frequency Wc = Omega_c / sigma0), then re-integrates the metric and Maxwell
equations to high accuracy for the converged scalar profile and writes the star at the nodes of the SBSE evolution grid.

Units G = mu = 1, Gaussian Maxwell, V = |phi|^2 (1 - 2|phi|^2/sigma0^2)^2 (SBSE: solitonic = 1, sigma = sigma0, mu = 1,
lambda = 0, D = 4); gauge coupling q = qhat * sigma0.

Subcommands
-----------
  trace   trace a family at fixed (sigma0, qhat) and keep every profile:
            python3 make_charged_id.py trace --s0 0.1 --qhat 1.0 --rmax 100 --out fam.pkl
          (both directions from Wc^2 = --W2a; prints M, N, Q/M along the family and its N extrema)
  pairs   list same-N pairs (one member on each side of an N maximum) in a traced family:
            python3 make_charged_id.py pairs --family fam.pkl --nfrac 0.98
  write   write one star at the grid nodes of an SBSE run (R, n_gridpoints taken from BSParams.par unless given):
            python3 make_charged_id.py write --family fam.pkl --index 123 [--R 200 --n 4001] --out charged_BSdata.dat

Output file (read by BosonStar::read_charged_data): header lines "# key = value", then columns
  r   A   X   ln(alpha)   E^z   Phi_e   Omega
with A the scalar amplitude (phi = A e^{+i omega t} in SBSE's convention), X^2 = g_rr (polar-areal), alpha normalised
to 1 at infinity, E^z = Q(r) / (r^2 X), Phi_e = -A_t / alpha (A_t -> 0 at infinity), Omega = (omega + q A_t) / alpha.
The Hamiltonian and Gauss constraints are satisfied by construction up to the ODE tolerance (1e-12): only the scalar
profile A(r) comes from the second-order solver (trapezoidal, ~h^2 error), which affects how stationary the star is,
not the constraints.
"""
import argparse
import os
import pickle
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

PI = np.pi


# ----------------------------------------------------------------------------------------------------------------------
# family tracing
# ----------------------------------------------------------------------------------------------------------------------
def trace(s0, qh, rmax, W2a=25.0, fine=False, nsteps=4000, both=True, verbose=True):
    import arc2
    kw = dict(hc=0.05, fac=0.04, hmax=0.02) if fine else {}
    fam = []

    def run(direction):
        rows = []

        def snap(o, mm, pt):
            Y, D, lam = pt
            rows.append(dict(obs=o, r=mm.r_of(D).copy(), Y=Y.copy(), lam=lam))

        Mmax = [0.0]

        def stop(o, out):
            # stop well past the mass maximum, or at a near-extremal end
            Mmax[0] = max(Mmax[0], o['Mhat'])
            return o['Mhat'] < 0.9 * Mmax[0] or arc2.fmin_ext(o) < 1e-4

        arc2.arc(s0, qh, rmax, W2a=W2a, nsteps=nsteps, stop=stop, verbose=verbose, save=False, direction=direction,
                 snap=snap, **kw)
        return rows

    fwd = run(+1)
    bwd = run(-1) if both else []
    fam = bwd[::-1] + fwd
    return dict(s0=s0, qh=qh, rmax=rmax, fine=fine, rows=fam)


def family_table(fam):
    o = [r['obs'] for r in fam['rows']]
    s0 = fam['s0']
    Nhat = np.array([x['N'] for x in o]) * s0**3
    return dict(Wc2=np.array([x['Wc2'] for x in o]), Mhat=np.array([x['Mhat'] for x in o]),
                Nhat=Nhat, QM=np.array([x['QM'] for x in o]), C=np.array([x['C'] for x in o]),
                M=np.array([x['M'] for x in o]), R=np.array([x['R'] for x in o]),
                alpha_c=np.array([x['alpha_c'] for x in o]))


def extrema(y):
    d = np.diff(y)
    return [i + 1 for i in range(len(d) - 1) if d[i] * d[i + 1] < 0]


# ----------------------------------------------------------------------------------------------------------------------
# high-accuracy re-integration of the metric + Maxwell field for a converged scalar profile
# ----------------------------------------------------------------------------------------------------------------------
POTENTIAL = 'solitonic'          # 'solitonic': V = |phi|^2 (1 - 2|phi|^2/sigma0^2)^2;  'mini': V = |phi|^2 (mu = 1)


def potential(A, s0):
    if POTENTIAL == 'mini':
        return A**2
    return A**2 * (1 - 2 * A**2 / s0**2)**2


FIXED_H = None    # set (write --fixed-step H) to integrate the constraint ODEs with fixed-step RK4: the data are then a smooth
                  # function of the perturbation amplitude (no adaptive step decisions), needed for tuning below ~1e-12


def _fixed_rk4(s0, q, splA, dsplA, Om_spl, ofac, psi_p, r1, y1, t_eval, h):
    """Classical RK4 on the uniform grid r1 + k h (fields pre-evaluated at the half steps), then quintic-spline output at
    t_eval. Same ODEs as build_star's rhs."""
    from types import SimpleNamespace
    K = int(np.ceil((t_eval[-1] - r1) / h)) + 3
    rh = r1 + 0.5 * h * np.arange(2 * K + 1)
    Ah = splA(rh); Aph = dsplA(rh)
    Vh = potential(Ah, s0)
    ps2 = psi_p(rh)**2 if psi_p is not None else np.zeros_like(rh)
    ofh = np.asarray(ofac(rh), dtype=float) * np.ones_like(rh)
    Omh = Om_spl(rh) * ofh if Om_spl is not None else None
    Ah, Aph, Vh, ps2, ofh, rl = Ah.tolist(), Aph.tolist(), Vh.tolist(), ps2.tolist(), ofh.tolist(), rh.tolist()
    Omh = Omh.tolist() if Omh is not None else None
    fourpi = 4 * PI
    def f(j, y):
        m, L, w, Q, N = y
        r = rl[j]; A = Ah[j]; Ap = Aph[j]
        X2 = 1.0 / (1.0 - 2.0 * m / r); X = X2**0.5
        Om = Omh[j] if Omh is not None else w * np.exp(-L) * ofh[j]
        kin = Om * Om * A * A + (Ap * Ap + ps2[j]) / X2
        rho = 0.5 * (kin + Vh[j]); p = 0.5 * (kin - Vh[j])
        eL = np.exp(L)
        return (fourpi * r * r * rho + Q * Q / (2 * r * r), X2 * (m + fourpi * r**3 * p - Q * Q / (2 * r)) / (r * r),
                q * eL * X * Q / (r * r), fourpi * r * r * X * q * Om * A * A, fourpi * r * r * X * Om * A * A)
    Y = np.empty((K + 1, 5)); y = tuple(float(v) for v in y1); Y[0] = y
    for k in range(K):
        j = 2 * k
        k1 = f(j, y)
        k2 = f(j + 1, tuple(a + 0.5 * h * b for a, b in zip(y, k1)))
        k3 = f(j + 1, tuple(a + 0.5 * h * b for a, b in zip(y, k2)))
        k4 = f(j + 2, tuple(a + h * b for a, b in zip(y, k3)))
        y = tuple(a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(y, k1, k2, k3, k4))
        Y[k + 1] = y
    rg = r1 + h * np.arange(K + 1)
    out = np.stack([make_interp_spline(rg, Y[:, i], k=5)(t_eval) for i in range(5)])
    return SimpleNamespace(success=True, y=out, message='')


def build_star(s0, q, r_sol, Y, r_nodes, rtol=1e-12, max_step=0.05, pert=None, rsf=None, deform=None):
    """Given the solver's profile (r_sol, Y = [a, b, mt, L, wt, Qt]) return dict of node arrays for SBSE.
    A(r) is represented by an even quintic spline through the solver values; m, ln alpha, omega + q A_t, Q (and the
    Noether charge) are integrated with DOP853 for that A(r).
    pert = (eps, r0, width): add eps * A(0) * exp(-(r - r0)^2 / width^2) to A(r) before re-integrating, giving a
    time-symmetric perturbed star that satisfies the Hamiltonian, momentum and Gauss constraints exactly (eps > 0 adds
    matter).
    rsf = (amp, r0, width): add a time-symmetric massless real scalar psi = amp exp(-(r - r0)^2 / (2 width^2)) (the SBSE
    real_amp/real_center/real_sigma convention) to the constraint solve; it is written as an 8th column.
    deform = dict(scale=s, stretch=lam, wfac=d): pure charged-scalar deformations of the star, applied before the
    constraint solve: A(r) -> (1 + s) A(r / lam), and the central (omega + q A_t)/alpha -> (1 + d) times the star's value.
    All keep the data time-symmetric with Pi = i Omega A, so the momentum density (and the momentum constraint) vanish
    identically; Hamiltonian, Gauss and the polar-slicing lapse are then re-integrated as ODEs as for the star."""
    v = s0 / np.sqrt(2.0)
    A_sol = v * Y[:, 0]
    w_c = s0 * Y[0, 4]                       # central omega + q A_t (unnormalised time, alpha(0) = 1)
    dfm = dict(scale=0.0, stretch=1.0, wfac=0.0); dfm.update(deform or {})
    w_c = w_c * (1.0 + dfm['wfac'])
    # even extension about r = 0 and exponential tail beyond the solver's outer radius
    rN = r_sol[-1]
    Om2N = s0**2 * Y[-1, 4]**2 * np.exp(-2 * Y[-1, 3])
    kap = np.sqrt(max(1 - Om2N, 1e-12))
    r_out = max(r_nodes[-1], rN) + 1.0
    r_tail = np.arange(rN + 0.5, r_out + 0.5, 0.5)
    A_tail = A_sol[-1] * (rN / r_tail) * np.exp(-kap * (r_tail - rN))
    rr = np.concatenate([-r_sol[::-1], r_sol, r_tail])
    AA = np.concatenate([A_sol[::-1], A_sol, A_tail])
    if pert is not None:
        eps, r0, wid = pert
        AA = AA + eps * A_sol[0] * (np.exp(-(np.abs(rr) - r0)**2 / wid**2) + (np.exp(-(np.abs(rr) + r0)**2 / wid**2) if r0 != 0 else 0.))
    AA = AA * (1.0 + dfm['scale'])
    for (be, br0, bw) in dfm.get('bumps', []):       # extra Gaussian bumps eps * A(0) * exp(-(r - r0)^2 / w^2)
        AA = AA + be * A_sol[0] * (np.exp(-(np.abs(rr) - br0)**2 / bw**2) + np.exp(-(np.abs(rr) + br0)**2 / bw**2))
    rr = rr * dfm['stretch']
    obumps = list(dfm.get('obumps', []))             # Omega -> Omega * (1 + sum eps exp(-(r - r0)^2 / w^2)) (free data)
    def ofac(r):
        f = 1.0
        for (oe, o0, ow) in obumps:
            f = f + oe * np.exp(-(r - o0)**2 / ow**2)
        return f
    keep = np.concatenate([[True], np.diff(rr) > 1e-10])
    splA = make_interp_spline(rr[keep], AA[keep], k=5)
    if dfm.get('A_spline') is not None:              # replace A(r) by a given even spline (areal r), e.g. an interpolation
        splA = dfm['A_spline']                       # between two stars; scale/stretch/bumps above are then ignored
    dsplA = splA.derivative()
    Om_spl = dfm.get('Om_spline')                    # optional free-data Omega(r) profile replacing (omega + q A_t)/alpha
    if Om_spl is not None:
        w_c = float(Om_spl(0.0))

    if rsf is not None:
        ramp, rc, rw = rsf
        psi_f = lambda r: ramp * np.exp(-0.5 * (r - rc)**2 / rw**2)
        psi_p = lambda r: -(r - rc) / rw**2 * psi_f(r)

    def rhs(r, y):
        m, L, w, Q, N = y
        A = splA(r); Ap = dsplA(r)
        X2 = 1.0 / (1.0 - 2.0 * m / r)
        X = np.sqrt(X2)
        Om = (Om_spl(r) if Om_spl is not None else w * np.exp(-L)) * ofac(r)
        V = potential(A, s0)
        kin = Om**2 * A**2 + Ap**2 / X2
        if rsf is not None:
            kin = kin + psi_p(r)**2 / X2
        rho = 0.5 * (kin + V)
        p = 0.5 * (kin - V)
        return [4 * PI * r**2 * rho + Q**2 / (2 * r**2),
                X2 * (m + 4 * PI * r**3 * p - Q**2 / (2 * r)) / r**2,
                q * np.exp(L) * X * Q / r**2,
                4 * PI * r**2 * X * q * Om * A**2,
                4 * PI * r**2 * X * Om * A**2]

    # series start at small r
    A_c = float(splA(0.0)); Om_c = w_c
    V_c = potential(A_c, s0)
    rho_c = 0.5 * (Om_c**2 * A_c**2 + V_c); p_c = 0.5 * (Om_c**2 * A_c**2 - V_c)
    r1 = 1e-4
    y1 = [4 * PI / 3 * rho_c * r1**3, 2 * PI / 3 * (rho_c + 3 * p_c) * r1**2,
          w_c + 2 * PI / 3 * q * q * Om_c * A_c**2 * r1**2,
          4 * PI / 3 * q * Om_c * A_c**2 * r1**3, 4 * PI / 3 * Om_c * A_c**2 * r1**3]
    t_eval = r_nodes[r_nodes > r1]
    if FIXED_H:
        sol = _fixed_rk4(s0, q, splA, dsplA, Om_spl, ofac, psi_p if rsf is not None else None, r1, y1, t_eval, FIXED_H)
    else:
        sol = solve_ivp(rhs, (r1, r_nodes[-1]), y1, method='DOP853', rtol=rtol, atol=1e-14, t_eval=t_eval,
                        max_step=max_step)
    if not sol.success:
        raise RuntimeError(sol.message)
    nz = len(r_nodes) - len(t_eval)                 # nodes at r <= r1 (the origin)
    m = np.concatenate([np.zeros(nz), sol.y[0]])
    L = np.concatenate([np.zeros(nz), sol.y[1]])
    w = np.concatenate([np.full(nz, w_c), sol.y[2]])
    Q = np.concatenate([np.zeros(nz), sol.y[3]])
    Nr = np.concatenate([np.zeros(nz), sol.y[4]])
    r = r_nodes
    A = splA(r)
    X = 1.0 / np.sqrt(1.0 - 2.0 * np.where(r > 0, m / np.maximum(r, 1e-300), 0.0))
    # normalise to Reissner-Nordstrom at the outer node
    rE = r[-1]
    M = m[-1] + Q[-1]**2 / (2 * rE)
    f = 1 - 2 * M / rE + Q[-1]**2 / rE**2
    ainf = np.exp(L[-1]) / np.sqrt(f)
    lnalpha = L - np.log(ainf)
    alpha = np.exp(lnalpha)
    omega = w[-1] / ainf + q * Q[-1] / rE
    Omega = (Om_spl(r) if Om_spl is not None else w * np.exp(-L)) * ofac(r)   # (omega + q A_t)/alpha unless Omega given (x Omega deformation)
    A_t = (w / ainf - omega) / q if q != 0 else np.zeros_like(r)
    Phi_e = -A_t / alpha
    Ez = np.where(r > 0, Q / np.maximum(r, 1e-300)**2 / X, 0.0)
    Ntot = Nr[-1]
    # radii: wall (A^2 = sigma0^2/4, i.e. a^2 = 1/2), 99% of N, and the constraint-norm radius (N within 1e-6 of total)
    a2 = (A / v)**2
    iw = np.where(a2 > 0.5)[0]
    R_wall = r[iw[-1]] if len(iw) else np.nan
    r_99 = float(np.interp(0.99 * Ntot, Nr, r))
    r_norm = float(np.interp((1 - 1e-6) * Ntot, Nr, r))
    psi = psi_f(r) if rsf is not None else None
    return dict(r=r, A=A, X=X, lnalpha=lnalpha, Ez=Ez, Phi_e=Phi_e, Omega=Omega, psi=psi,
                meta=dict(sigma=s0, mu=1.0, solitonic=0 if POTENTIAL == 'mini' else 1, q=q, qhat=q / s0, omega=omega, M=M, Q=Q[-1], N=Ntot, QoverM=Q[-1] / M,
                          R_wall=R_wall, r_99=r_99, r_norm=r_norm, C=M / R_wall, alpha_c=alpha[0], Wc=Y[0, 4],
                          Mhat=s0**2 * M, Nhat=s0**3 * Ntot))


def to_isotropic(s0, q, r_sol, Y, z_nodes, pert=None, rsf=None, h_fine=0.002, deform=None):
    """Rewrite the star at isotropic-radius nodes z_nodes (gamma_ij = psi^4 delta_ij, psi = sqrt(R / z)).
    Pass 1 builds the areal star on a fine grid and integrates ln z = ln R + int_0^R (X - 1) / R' dR' + C, with C fixed so
    that z(R) matches the Reissner-Nordstrom isotropic radius at the outer point. Pass 2 re-integrates the star at the
    areal radii R(z_j) (DOP853 dense output, so all fields are exact ODE values there); only the map R(z) carries the
    quintic-spline interpolation error of pass 1. E^z is converted to the isotropic radial component, E^z = Q z / R^3."""
    from scipy.integrate import cumulative_trapezoid
    # areal outer radius needed: z_out + M + a margin (z ~ R - M far out)
    R_out = z_nodes[-1] * 1.25 + 80.0
    Rf = np.arange(0.0, R_out + h_fine / 2, h_fine)
    fine = build_star(s0, q, r_sol, Y, Rf, pert=pert, rsf=rsf, deform=deform)
    M, Q = fine['meta']['M'], fine['meta']['Q']
    X = fine['X']
    g = np.zeros_like(Rf); g[1:] = (X[1:] - 1.0) / Rf[1:]
    # (X - 1)/R -> 0 linearly at the origin: Simpson-accurate cumulative integral via a quintic spline of g
    sg = make_interp_spline(Rf, g, k=5)
    I = sg.antiderivative()(Rf) - sg.antiderivative()(0.0)
    Re = Rf[-1]
    z_RN = 0.5 * (Re - M + np.sqrt((Re - M)**2 + Q**2 - M**2))
    C = np.log(z_RN) - np.log(Re) - I[-1]
    zf = np.zeros_like(Rf); zf[1:] = Rf[1:] * np.exp(I[1:] + C)
    if zf[-1] < z_nodes[-1]:
        raise RuntimeError('isotropic map does not reach the outer node; increase R_out')
    # R(z): spline in z of the ratio R/z (smooth, -> exp(-C) at the origin)
    ratio = np.empty_like(Rf); ratio[1:] = Rf[1:] / zf[1:]; ratio[0] = np.exp(-C)
    sR = make_interp_spline(zf, ratio, k=5)
    Rz = z_nodes * sR(z_nodes)
    star = build_star(s0, q, r_sol, Y, Rz, pert=pert, rsf=rsf, deform=deform)
    # Q(R) back from the areal E^z = Q / (R^2 X)
    Qr = star['Ez'] * Rz**2 * star['X']
    psi_c = np.sqrt(sR(z_nodes))                     # conformal factor sqrt(R / z)
    Ez_iso = np.where(z_nodes > 0, Qr * z_nodes / np.maximum(Rz, 1e-300)**3, 0.0)
    out = dict(star)
    out.update(r=z_nodes, X=psi_c, Ez=Ez_iso, R_areal=Rz)
    # radii in the metadata (R_wall, r_99, r_norm: r_norm sets SBSE's constraint-norm domain) -> isotropic radius,
    # from the fine areal star (pass 2 only samples the wall at the isotropic node spacing)
    fm = fine['meta']
    iso_radii = {k: float(np.interp(fm[k], Rf, zf)) for k in ('R_wall', 'r_99', 'r_norm')}
    out['meta'] = dict(star['meta'], **iso_radii, R_wall_areal=fm['R_wall'], r_norm_areal=fm['r_norm'], isotropic=1, iso_R_of_z_err=float(np.max(np.abs(sR(zf[::50]) * zf[::50] - Rf[::50]))))
    return out


def write_star(star, fname, extra=None):
    meta = dict(star['meta'])
    if extra:
        meta.update(extra)
    with open(fname, 'w') as fh:
        fh.write('# charged %s boson star for SBSE (charged = 1); written by charged_bs/make_charged_id.py\n' % ('mini' if POTENTIAL == 'mini' else 'solitonic'))
        for k, val in meta.items():
            fh.write('# %s = %.16g\n' % (k, val))
        if meta.get('isotropic'):
            fh.write('# isotropic data: r is the isotropic radius and the X column is the conformal factor psi\n')
        cols = [star['r'], star['A'], star['X'], star['lnalpha'], star['Ez'], star['Phi_e'], star['Omega']]
        if star.get('psi') is not None:
            cols.append(star['psi'])
            fh.write('# columns: r A X ln(alpha) E^z Phi_e Omega psi\n')
        else:
            fh.write('# columns: r A X ln(alpha) E^z Phi_e Omega\n')
        dat = np.column_stack(cols)
        np.savetxt(fh, dat, fmt='%.17g')


def read_par(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.split('#')[0]
            if '=' in line:
                k, val = line.split('=', 1)
                out[k.strip()] = val.strip()
    return out


def refine_row(fam, row, tol=1e-11):
    """Re-converge a stored profile at its own parameter with a tight tolerance (returns r, Y)."""
    from emkg2 import MM, make_xi
    s0, qh, rmax = fam['s0'], fam['qh'], fam['rmax']
    o = row['obs']
    kw = dict(hc=0.05, fac=0.04, hmax=0.02) if fam['fine'] else dict(hc=0.1, fac=0.08, hmax=0.03)
    u = np.sqrt(max(o['fR_out'], 1e-12))
    hf = min(kw['hmax'], kw['fac'] * u)
    xi, kwall = make_xi(o['R'], hf, rmax, hc=kw['hc'])
    mm = MM(s0, qh * s0, xi, kwall)
    Y0 = np.stack([np.interp(xi, row['r'], row['Y'][:, k]) for k in range(row['Y'].shape[1])], axis=1)
    Y, D, ok, _ = mm.solve(Y0, 0.0, row['lam'], tol=tol)
    if not ok:
        print('  tight re-solve failed; using the stored profile')
        return row['r'], row['Y']
    return mm.r_of(D), Y


# ----------------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    t = sub.add_parser('trace')
    t.add_argument('--s0', type=float, required=True)
    t.add_argument('--qhat', type=float, required=True)
    t.add_argument('--rmax', type=float, required=True)
    t.add_argument('--W2a', type=float, default=25.0)
    t.add_argument('--fine', action='store_true')
    t.add_argument('--one-way', action='store_true', help='only trace towards smaller Wc (more compact)')
    t.add_argument('--out', required=True)
    p = sub.add_parser('pairs')
    p.add_argument('--family', required=True)
    p.add_argument('--nfrac', type=float, nargs='+', default=[0.99, 0.97, 0.95])
    w = sub.add_parser('write')
    w.add_argument('--family', required=True)
    w.add_argument('--index', type=int, required=True)
    w.add_argument('--par', default='BSParams.par')
    w.add_argument('--R', type=float)
    w.add_argument('--n', type=int)
    w.add_argument('--no-refine', action='store_true')
    w.add_argument('--out', default='charged_BSdata.dat')
    w.add_argument('--rsf', type=float, nargs=3, metavar=('AMP', 'CENTER', 'SIGMA'),
                   help='add a time-symmetric massless real scalar Gaussian (evolve with add_real_field = 1)')
    w.add_argument('--pert', type=float, nargs=3, metavar=('EPS', 'R0', 'WIDTH'),
                   help='add EPS*A(0)*exp(-(r-R0)^2/WIDTH^2) to the scalar amplitude (EPS > 0 adds matter)')
    w.add_argument('--scale', type=float, default=0.0, help='deformation A -> (1 + SCALE) A')
    w.add_argument('--stretch', type=float, default=1.0, help='deformation A(r) -> A(r / STRETCH) (areal r)')
    w.add_argument('--wfac', type=float, default=0.0, help='deformation: central (omega + q A_t)/alpha -> (1 + WFAC) x')
    w.add_argument('--bump', type=float, nargs=3, action='append', default=[], metavar=('EPS', 'R0', 'WIDTH'),
                   help='extra Gaussian bump EPS*A(0)*exp(-(r-R0)^2/WIDTH^2), repeatable (areal r)')
    w.add_argument('--obump', type=float, nargs=3, action='append', default=[], metavar=('EPS', 'R0', 'WIDTH'),
                   help='Omega deformation Omega -> Omega (1 + EPS exp(-(r-R0)^2/WIDTH^2)), repeatable (areal r)')
    w.add_argument('--fixed-step', type=float, default=0.0,
                   help='integrate the constraints with fixed-step RK4 of this step (smooth in the perturbation amplitude)')
    w.add_argument('--isotropic', action='store_true',
                   help='write at isotropic-radius nodes (evolve with isotropic = 1); --rsf/--pert radii stay areal')
    a = ap.parse_args()

    if a.cmd == 'trace':
        fam = trace(a.s0, a.qhat, a.rmax, W2a=a.W2a, fine=a.fine, both=not a.one_way)
        pickle.dump(fam, open(a.out, 'wb'))
        T = family_table(fam)
        print('%5s %10s %10s %10s %10s %8s %8s' % ('idx', 'Wc2', 'Mhat', 'Nhat', 'Q/M', 'C', 'alpha_c'))
        for i in range(0, len(T['Wc2']), max(1, len(T['Wc2']) // 60)):
            print('%5d %10.5f %10.6f %10.6f %10.6f %8.4f %8.4f' % (i, T['Wc2'][i], T['Mhat'][i], T['Nhat'][i], T['QM'][i],
                                                                 T['C'][i], T['alpha_c'][i]))
        print('N extrema at indices', extrema(T['Nhat']), ' M extrema at', extrema(T['Mhat']))
    elif a.cmd == 'pairs':
        fam = pickle.load(open(a.family, 'rb'))
        T = family_table(fam)
        N = T['Nhat']
        for k in extrema(N):
            for fr in a.nfrac:
                target = fr * N[k]
                lo = [i for i in range(1, k + 1) if (N[i - 1] - target) * (N[i] - target) <= 0]
                hi = [i for i in range(k, len(N)) if (N[i - 1] - target) * (N[i] - target) <= 0]
                if lo and hi:
                    i, j = lo[-1], hi[0]
                    print('extremum %d (Nhat=%.6f): N/Next=%.3f  side A idx %d (Wc2=%.4f C=%.4f Q/M=%.5f)  side B idx %d '
                          '(Wc2=%.4f C=%.4f Q/M=%.5f)' % (k, N[k], fr, i, T['Wc2'][i], T['C'][i], T['QM'][i],
                                                          j, T['Wc2'][j], T['C'][j], T['QM'][j]))
    elif a.cmd == 'write':
        fam = pickle.load(open(a.family, 'rb'))
        row = fam['rows'][a.index]
        global POTENTIAL, FIXED_H
        POTENTIAL = fam.get('pot', 'solitonic')
        FIXED_H = a.fixed_step if a.fixed_step > 0 else None
        if POTENTIAL == 'mini':
            a.no_refine = True               # mini families (mini_cbs.py) are shot to machine precision; no emkg2 re-solve
        par = read_par(a.par) if os.path.exists(a.par) else {}
        R = a.R if a.R else float(par['R'])
        n = a.n if a.n else int(par['n_gridpoints'])
        if par:
            s_par = float(par.get('sigma', fam['s0']))
            if POTENTIAL != 'mini' and (abs(s_par - fam['s0']) > 1e-12 or par.get('solitonic', '1') != '1'):
                print('WARNING: BSParams.par has sigma = %s, solitonic = %s; the star has sigma0 = %g (SBSE will use the '
                      'star\'s values)' % (par.get('sigma'), par.get('solitonic'), fam['s0']))
        r_sol, Y = (row['r'], row['Y']) if a.no_refine else refine_row(fam, row)
        r_nodes = np.linspace(0.0, R, n)
        dfm = dict(scale=a.scale, stretch=a.stretch, wfac=a.wfac, bumps=[tuple(b) for b in a.bump], obumps=[tuple(b) for b in a.obump])
        if a.isotropic:
            star = to_isotropic(fam['s0'], fam['qh'] * fam['s0'], r_sol, Y, r_nodes, pert=a.pert, rsf=a.rsf, deform=dfm)
        else:
            star = build_star(fam['s0'], fam['qh'] * fam['s0'], r_sol, Y, r_nodes, pert=a.pert, rsf=a.rsf, deform=dfm)
        write_star(star, a.out, extra=dict(family_index=a.index, Wc2=row['lam']**2, **({} if a.pert is None else dict(pert_eps=a.pert[0], pert_r0=a.pert[1], pert_width=a.pert[2])), **({} if a.rsf is None else dict(real_amp=a.rsf[0], real_center=a.rsf[1], real_sigma=a.rsf[2])), deform_scale=a.scale, deform_stretch=a.stretch, deform_wfac=a.wfac))
        mt = star['meta']
        print('wrote %s: sigma0=%g qhat=%g Wc2=%.5f  M=%.6g Q=%.6g Q/M=%.6f N=%.6g omega=%.6g R_wall=%.3f C=%.4f '
              'alpha_c=%.4g r_norm=%.2f' % (a.out, fam['s0'], fam['qh'], row['lam']**2, mt['M'], mt['Q'], mt['QoverM'],
                                           mt['N'], mt['omega'], mt['R_wall'], mt['C'], mt['alpha_c'], mt['r_norm']))
        o = row['obs']
        print('   solver values:  M=%.6g Q=%.6g N=%.6g omega=%.6g' % (o['M'], o['Q'], o['N'], o['omega']))


if __name__ == '__main__':
    main()
