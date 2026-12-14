"""Charged mini boson stars (V = |phi|^2, mu = G = 1, Gaussian), same equations/conventions as emkg.py.
Shooting in the central w = omega + q Phi (alpha(0) = 1 normalisation) for the nodeless ground state."""
import numpy as np
from scipy.integrate import solve_ivp
PI = np.pi

def rhs_factory(q):
    def rhs(r, y):
        A, Ap, m, L, w, Q, N = y
        X2 = 1.0 / (1.0 - 2.0 * m / r)
        X = np.sqrt(abs(X2))
        Om = w * np.exp(-L)
        kin = Om**2 * A**2 + Ap**2 / X2
        V = A**2
        rho = 0.5 * (kin + V); p = 0.5 * (kin - V)
        mp = 4 * PI * r**2 * rho + Q**2 / (2 * r**2)
        Lp = X2 * (m + 4 * PI * r**3 * p - Q**2 / (2 * r)) / r**2
        XpX = X2 * (mp / r - m / r**2)
        App = X2 * (A - Om**2 * A) - Ap * (2 / r + Lp - XpX)
        return [Ap, App, mp, Lp, q * np.exp(L) * X * Q / r**2, 4 * PI * r**2 * X * q * Om * A**2,
                4 * PI * r**2 * X * Om * A**2]
    return rhs

def start(Ac, wc, q, r1):
    rho = 0.5 * (wc**2 * Ac**2 + Ac**2); p = 0.5 * (wc**2 * Ac**2 - Ac**2)
    App0 = (Ac - wc**2 * Ac) / 3.0
    return [Ac + 0.5 * App0 * r1**2, App0 * r1, 4 * PI / 3 * rho * r1**3, 2 * PI / 3 * (rho + 3 * p) * r1**2,
            wc + 2 * PI / 3 * q * q * wc * Ac**2 * r1**2, 4 * PI / 3 * q * wc * Ac**2 * r1**3, 4 * PI / 3 * wc * Ac**2 * r1**3]

def shoot(Ac, wc, q, rmax=6000.0, dense=False):
    """returns (+1 if A turns up (wc too small), -1 if A crosses zero (wc too large), sol)"""
    rhs = rhs_factory(q)
    def ev_zero(r, y): return y[0]
    ev_zero.terminal = True
    def ev_up(r, y): return y[1] if y[0] < 0.5 * Ac else -1.0
    ev_up.terminal = True; ev_up.direction = 1
    def ev_hz(r, y): return 1 - 2 * y[2] / r - 1e-6
    ev_hz.terminal = True
    r1 = 1e-5
    sol = solve_ivp(rhs, (r1, rmax), start(Ac, wc, q, r1), method='DOP853', rtol=1e-13, atol=1e-16,
                    events=[ev_zero, ev_up, ev_hz], dense_output=dense)
    if sol.t_events[0].size: return -1, sol
    if sol.t_events[1].size: return +1, sol
    if sol.t_events[2].size: return +1, sol   # too compact / nonsense: treat as too small w
    return 0, sol

def solve(Ac, q, w_lo=None, w_hi=None, rmax=6000.0):
    # bracket: small w -> A turns up; large w -> crosses
    if w_lo is None: w_lo, w_hi = 0.01, 20.0
    s_lo, _ = shoot(Ac, w_lo, q, rmax); s_hi, _ = shoot(Ac, w_hi, q, rmax)
    if not (s_lo == 1 and s_hi == -1):
        raise RuntimeError('bad bracket %g %g -> %d %d' % (w_lo, w_hi, s_lo, s_hi))
    for _ in range(200):
        wm = 0.5 * (w_lo + w_hi)
        if wm == w_lo or wm == w_hi: break
        s, _ = shoot(Ac, wm, q, rmax)
        if s == 1: w_lo = wm
        elif s == -1: w_hi = wm
        else: w_lo = wm; break
    return w_lo, w_hi

def observables(Ac, wc, q, rmax=6000.0):
    s, sol = shoot(Ac, wc, q, rmax, dense=True)
    y = sol.y; r = sol.t
    A = y[0]
    # truncate where |A| is minimal relative before the divergence (last point with monotone decay)
    k = len(r) - 1
    # find first index after which A grows in magnitude or crosses
    absA = np.abs(A)
    imin = int(np.argmin(absA[len(r)//10:])) + len(r)//10
    rt = r[:imin + 1]; Y = y[:, :imin + 1]
    m, L, w, Q, N = Y[2, -1], Y[3, -1], Y[4, -1], Y[5, -1], Y[6, -1]
    rE = rt[-1]
    M = m + Q**2 / (2 * rE)
    f = 1 - 2 * M / rE + Q**2 / rE**2
    ainf = np.exp(L) / np.sqrt(f)
    omega = w / ainf + q * Q / rE
    return dict(r=rt, Y=Y, M=M, Q=Q, N=N, omega=omega, alpha_c=1 / ainf, QM=Q / M, rcut=rE, Acut=absA[imin] / Ac,
                R99=float(np.interp(0.99 * N, Y[6], rt)))


def to_row(Ac, q, wc=None):
    """Family row in the emkg scaled format used by make_charged_id.py, with s0 = sqrt(2) (so a = A, mt = 2 m,
    wt = w / sqrt2, Qt = 2 Q); fam['pot'] = 'mini' makes make_charged_id use V = |phi|^2."""
    s0 = np.sqrt(2.0)
    if wc is None:
        wc, _ = solve(Ac, q)
    o = observables(Ac, wc, q)
    A, Ap, m, L, w, Q, N = o['Y']
    Y = np.stack([A, Ap, s0**2 * m, L, w / s0, s0**2 * Q], axis=1)
    obs = {k: o[k] for k in ('M', 'Q', 'N', 'omega', 'alpha_c', 'QM', 'R99', 'rcut', 'Acut')}
    return dict(r=o['r'], Y=Y, lam=w[0] / s0, Ac=Ac, wc=wc, obs=obs)


def family(q, Acs):
    return dict(s0=np.sqrt(2.0), qh=q / np.sqrt(2.0), q=q, pot='mini', rmax=None, fine=False,
                rows=[to_row(Ac, q) for Ac in Acs])


if __name__ == '__main__':
    import argparse, pickle
    ap = argparse.ArgumentParser(description='charged mini boson star family (V = |phi|^2) for make_charged_id.py write')
    ap.add_argument('--q', type=float, required=True)
    ap.add_argument('--Ac', type=float, nargs='+', required=True, help='central amplitudes (or lo hi n with --geom)')
    ap.add_argument('--geom', action='store_true')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    Acs = np.geomspace(a.Ac[0], a.Ac[1], int(a.Ac[2])) if a.geom else np.array(a.Ac)
    fam = family(a.q, Acs)
    pickle.dump(fam, open(a.out, 'wb'))
    for i, r in enumerate(fam['rows']):
        o = r['obs']
        print('%3d Ac %.6g wc %.12f M %.9f N %.9f Q/M %.8f omega %.8f alpha_c %.5f R99 %.2f' %
              (i, r['Ac'], r['wc'], o['M'], o['N'], o['QM'], o['omega'], o['alpha_c'], o['R99']))
