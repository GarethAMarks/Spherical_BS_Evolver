"""Initial data for SBSE (charged = 1, isotropic = 1) from a static hairy black hole of the thin-shell charged model
(horizon inside the condensate; solver hbh_full.py of the hairy-BH thread).

Slice: the time-symmetric t = const slice through the bifurcation sphere, in isotropic radius rho (gamma_ij = psi^4 delta_ij).
  - exterior rho >= rho_H: exact. The metric/Maxwell ODEs are re-integrated (DOP853) in s = ln(rho/rho_H) for the solver's
    scalar profile A(r) (quintic spline), so Hamiltonian and Gauss converge with the evolution resolution.
  - rho_m <= rho < rho_H: exact mirror image (inversion isometry through the throat).
  - rho < rho_m: smooth, constraint-violating "stuffing" (even/odd quartic matched C^2 at rho_m), as in turduckening:
    regular at rho = 0, no puncture singularity on the grid. Lies inside the horizon.
Gauge: A_t(r_H) = 0 (omega = 0): the scalar is real and static, Phi_e = -Omega/q, Phi_e(inf) != 0 (pass it to SBSE's
Sommerfeld condition with em_Phi_inf). Lapse: alpha0 = sqrt(alpha_static^2 H + eps^2), H a C^2 step that switches the
mirrored static lapse off inside the throat, eps = eps0 inside and tapered to 0 by s = s_eps: exactly the static lapse
beyond s_eps, positive (non-Killing) at the throat so that the hole region can evolve towards a trumpet.
Optional --rsf AMP R0 SIG: time-symmetric massless real scalar psi = AMP exp(-(r-R0)^2/(2 SIG^2)) (r areal) included in
the constraint solve (8th column).
"""
import numpy as np, pickle, argparse, sys
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline
PI = np.pi

def smoothstep(x):
    x = np.clip(x, 0., 1.)
    return x**3 * (10 - 15 * x + 6 * x**2)

def build(sol, z_nodes, f_m=0.5, eps0=None, s_eps=None, rsf=None, rtol=1e-12, max_step=2e-3, killing=False):
    Y, rr = sol['Y'], sol['r']; s0, q = sol['s0'], sol['qh'] * sol['s0']; v = s0 / np.sqrt(2)
    o = sol['o']; rH = rr[0]
    A_sol = v * Y[:, 0]
    # exponential tail beyond the solver's outer radius (as make_charged_id.build_star)
    rN = rr[-1]; Om2N = s0**2 * Y[-1, 4]**2 * np.exp(-2 * Y[-1, 3]); kap = np.sqrt(max(1 - Om2N / (1 - 2 * Y[-1, 2] / s0**2 / rN), 1e-12))
    rt = np.arange(rN + 0.5, 4000., 0.5)
    At = A_sol[-1] * (rN / rt) * np.exp(-kap * (rt - rN))
    keep = np.concatenate([[True], np.diff(rr) > 1e-10])
    splA = make_interp_spline(np.concatenate([rr[keep], rt]), np.concatenate([A_sol[keep], At]), k=5)
    dA = splA.derivative()
    if rsf is not None:
        ramp, rc, rw = rsf
        psp = lambda r: -(r - rc) / rw**2 * ramp * np.exp(-0.5 * (r - rc)**2 / rw**2)
    def rhs(s, y):
        r, m, L, w, Q = y
        N = max(1 - 2 * m / r, 0.); sN = np.sqrt(N); sig = np.exp(L)
        A = splA(r); Ap = dA(r)
        V = A**2 * (1 - 2 * A**2 / s0**2)**2
        g2 = Ap**2 + (psp(r)**2 if rsf is not None else 0.)
        # kin/N = w^2 A^2/(sig^2 N^2) + A'^2 ; written with sqrt(N) factors so that every term is finite at N = 0
        wN = w / max(N, 1e-300)
        drds = r * sN
        dm = drds * (4 * PI * r**2 * 0.5 * (w**2 * A**2 / (sig**2 * max(N, 1e-300)) + N * g2 + V) + Q**2 / (2 * r**2))
        dL = 4 * PI * r**2 * (w**2 * A**2 / (sig**2 * max(N, 1e-300)**1.5) + g2 * sN)
        dw = q * sig * Q * sN / r
        dQ = 4 * PI * r**3 * q * A**2 / sig * (w / sN if sN > 0 else 0.)
        return [drds, dm, dL, dw, dQ]
    # horizon data and series start
    AH = float(splA(rH)); ApH = float(dA(rH)); QH = Y[0, 5] / s0**2
    VH = AH**2 * (1 - 2 * AH**2 / s0**2)**2
    N1 = (1 - 8 * PI * rH**2 * 0.5 * VH - QH**2 / rH**2) / rH
    w1 = q * QH / rH**2
    g2H = ApH**2 + (psp(rH)**2 if rsf is not None else 0.)
    L1 = 4 * PI * rH * (w1**2 * AH**2 / N1**2 + g2H)
    m1 = 4 * PI * rH**2 * 0.5 * VH + QH**2 / (2 * rH**2)
    Q1 = 4 * PI * rH**2 * q * w1 * AH**2 / N1
    sa = 1e-4
    x = N1 * rH**2 * sa**2 / 4
    y0 = [rH + x, rH / 2 + m1 * x, L1 * x, w1 * x, QH + Q1 * x]
    def big(s, y): return y[0] - 3000.
    big.terminal = True
    S = solve_ivp(rhs, (sa, 40.), y0, method='DOP853', rtol=rtol, atol=1e-14, dense_output=True, max_step=max_step, events=big)
    se = S.t[-1]; ye = S.y[:, -1]
    re, me, Le, we, Qe = ye
    M = me + Qe**2 / (2 * re); f = 1 - 2 * M / re + Qe**2 / re**2
    c = np.exp(Le) * np.sqrt(1 - 2 * me / re) / np.sqrt(f)       # sigma_inf
    rho_e = 0.5 * ((re - M) + np.sqrt((re - M)**2 + Qe**2 - M**2))
    rhoH = rho_e / np.exp(se)
    z = np.asarray(z_nodes, float)
    s = np.log(np.maximum(z, 1e-300) / rhoH)
    s_m = np.log(f_m)
    sa_abs = np.abs(s)
    # exterior/mirror values at |s|
    def ext(sv):
        out = np.zeros((5, len(sv)))
        lo = sv < sa
        if np.any(~lo): out[:, ~lo] = S.sol(sv[~lo])
        if np.any(lo):
            xx = N1 * rH**2 * sv[lo]**2 / 4
            out[:, lo] = np.array([rH + xx, rH / 2 + m1 * xx, L1 * xx, w1 * xx, QH + Q1 * xx])
        return out
    sg = np.sign(s)
    use = s >= s_m
    E = ext(sa_abs[use])
    r_, m_, L_, w_, Q_ = E
    N_ = np.maximum(1 - 2 * m_ / r_, 0.); sN = np.sqrt(N_) * sg[use]
    psi_c = np.sqrt(r_ / z[use])
    A_ = splA(r_)
    alpha_s = np.exp(L_) * sN / c
    Om = np.where(np.abs(sN) > 0, w_ / (np.exp(L_) * np.where(sN == 0, 1, sN)), 0.)
    # w/sqrt(N) -> 0 at the throat
    Ez = Q_ * z[use] / r_**3
    cols = dict(psi=np.zeros_like(z), A=np.zeros_like(z), Ez=np.zeros_like(z), Om=np.zeros_like(z), a2=np.zeros_like(z), r=np.zeros_like(z))
    cols['psi'][use] = psi_c; cols['A'][use] = A_; cols['Ez'][use] = Ez; cols['Om'][use] = Om; cols['a2'][use] = alpha_s**2; cols['r'][use] = r_
    # C^2 quartic stuffing for rho < rho_m, matched to the exact mirror at rho_m
    rho_m = f_m * rhoH
    hm = 1e-4 * rho_m
    def vals(fun):  # value, 1st, 2nd rho-derivative at rho_m from the mirror solution (finite differences)
        pts = rho_m + hm * np.array([-2, -1, 0, 1, 2.])
        F = fun(pts)
        return F[2], (F[1] - F[3]) / (-2 * hm) * 1., (F[3] - 2 * F[2] + F[1]) / hm**2
    def mirror_fields(pts):
        sv = np.abs(np.log(pts / rhoH)); Ee = ext(sv); r2, m2, L2, w2, Q2 = Ee
        N2 = np.maximum(1 - 2 * m2 / r2, 0.); sN2 = -np.sqrt(N2)
        return dict(psi=np.sqrt(r2 / pts), A=splA(r2), Ez=Q2 * pts / r2**3, Om=w2 / (np.exp(L2) * sN2), a2=(np.exp(L2) * sN2 / c)**2, r=r2)
    zin = z[~use]
    for key, parity in (('psi', 0), ('A', 0), ('Ez', 1), ('Om', 0), ('a2', 0)):
        f0, f1, f2 = vals(lambda p, key=key: mirror_fields(p)[key])
        if parity == 0:   # a + b x^2 + c x^4
            # f = a + b x^2 + c x^4; f' = 2bx + 4cx^3; f'' = 2b + 12 c x^2
            M3 = np.array([[1, rho_m**2, rho_m**4], [0, 2 * rho_m, 4 * rho_m**3], [0, 2, 12 * rho_m**2]])
            a, b, cc = np.linalg.solve(M3, [f0, f1, f2]); cols[key][~use] = a + b * zin**2 + cc * zin**4
        else:             # x (a + b x^2 + c x^4)
            M3 = np.array([[rho_m, rho_m**3, rho_m**5], [1, 3 * rho_m**2, 5 * rho_m**4], [0, 6 * rho_m, 20 * rho_m**3]])
            a, b, cc = np.linalg.solve(M3, [f0, f1, f2]); cols[key][~use] = a * zin + b * zin**3 + cc * zin**5
    # lapse
    H = smoothstep((s - s_m) / (0. - s_m))
    if eps0 is None:
        eps0 = 0.5 * float(np.exp(ext(np.array([0.7]))[2][0]) * np.sqrt(max(1 - 2 * ext(np.array([0.7]))[1][0] / ext(np.array([0.7]))[0][0], 0)) / c)
    if s_eps is None: s_eps = 1.0
    eps = eps0 * (1 - smoothstep(s / s_eps))
    alpha0 = np.sqrt(np.maximum(cols['a2'], 0.) * H + eps**2)
    if killing:
        # Killing (static) lapse, odd through the throat (negative on the mirror side), tapered to 0 before the stuffing
        # (taper over the exact mirror region s_m..s_m/2, so the stuffing has alpha = 0 exactly)
        alpha0 = np.sign(s) * np.sqrt(np.maximum(cols['a2'], 0.)) * smoothstep((s - s_m) / (-0.5 * s_m))
    Phi_e = -cols['Om'] / q
    Phi_inf = -(we / c + q * Qe / re) / q   # -omega/q: Phi_e at infinity in the A_t(r_H) = 0 gauge (Coulomb tail removed)
    psi_r = (rsf[0] * np.exp(-0.5 * (cols['r'] - rsf[1])**2 / rsf[2]**2) * use) if rsf is not None else None
    meta = dict(sigma=s0, mu=1.0, q=q, qhat=sol['qh'], omega=0.0, M=M, Q=Qe, N=o['Nn'], QoverM=Qe / M, rho_H=rhoH, rho_m=rho_m,
                r_H=rH, k=QH / rH, Q_H=QH, eps0=eps0, s_eps=s_eps, Phi_inf=Phi_inf, sig_inf=c, M_solver=o['M'], Q_solver=o['Q'],
                R_wall_areal=o['R'], isotropic=1, hairy_bh=1, T=o['T'])
    # isotropic wall radius and constraint-norm radius
    zz = np.exp(np.linspace(0, se, 20001)) * rhoH; Ez_ = S.sol(np.linspace(0, se, 20001))
    meta['R_wall'] = float(np.interp(o['R'], Ez_[0], zz))
    meta['r_norm'] = float(np.interp(o['R'] + 15., Ez_[0], zz))
    if killing: meta['lapse_linear'] = 1; meta['eps0'] = 0.
    return dict(r=z, A=cols['A'], X=cols['psi'], lnalpha=(alpha0 if killing else np.log(alpha0)), Ez=cols['Ez'], Phi_e=Phi_e, Omega=cols['Om'], psi=psi_r,
                areal=cols['r'], alpha_static=np.sqrt(np.maximum(cols['a2'], 0)) * np.sign(s), meta=meta)

def write_star(star, fname):
    meta = star['meta']
    with open(fname, 'w') as fh:
        fh.write('# hairy black hole (thin-shell charged model) for SBSE (charged = 1, isotropic = 1); charged_bs/hairy/hbh_id.py\n')
        for k, val in meta.items(): fh.write('# %s = %.16g\n' % (k, val))
        fh.write('# isotropic data: r is the isotropic radius and the X column is the conformal factor psi\n')
        cols = [star['r'], star['A'], star['X'], star['lnalpha'], star['Ez'], star['Phi_e'], star['Omega']]
        if star.get('psi') is not None:
            cols.append(star['psi']); fh.write('# columns: r A X ln(alpha) E^z Phi_e Omega psi\n')
        else: fh.write('# columns: r A X ln(alpha) E^z Phi_e Omega\n')
        np.savetxt(fh, np.column_stack(cols), fmt='%.17g')

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('pkl'); p.add_argument('--R', type=float, required=True); p.add_argument('--n', type=int, required=True)
    p.add_argument('--fm', type=float, default=0.5); p.add_argument('--eps0', type=float, default=None); p.add_argument('--seps', type=float, default=None)
    p.add_argument('--rsf', type=float, nargs=3, default=None); p.add_argument('--out', default='charged_BSdata.dat'); p.add_argument('--killing', action='store_true', help='static (Killing) lapse, odd through the throat; 4th column is alpha (lapse_linear = 1)')
    a = p.parse_args()
    sol = pickle.load(open(a.pkl, 'rb'))
    z = np.arange(a.n) * a.R / (a.n - 1)
    st = build(sol, z, f_m=a.fm, eps0=a.eps0, s_eps=a.seps, rsf=tuple(a.rsf) if a.rsf else None, killing=a.killing)
    write_star(st, a.out)
    print({k: round(v, 6) for k, v in st['meta'].items()})
