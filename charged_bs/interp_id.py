"""Fixed-N interpolation between two charged boson stars (e.g. a stable star and its same-N unstable partner).

A_lam(r)  = (1 - lam) A_1(r R_1 / R_lam) + lam A_2(r R_2 / R_lam)
Om_lam(r) = (1 - lam) Om_1(r R_1 / R_lam) + lam Om_2(r R_2 / R_lam)
with the walls aligned (each star's profile is scaled to the common wall radius R_lam), and
R_lam = [(1 - lam) R_1 + lam R_2] * (1 + k), where k is solved so that the Noether charge N (and so Q = q N) equals
N_1 (or a given target). Omega is free data (time-symmetric, Pi = i Omega A, zero momentum density); m, the lapse
and Q are re-integrated with make_charged_id.build_star, so Hamiltonian, momentum and Gauss constraints hold exactly.

Usage:
  interp_id.py map  FAM1 ROW1 FAM2 ROW2 [lam ...]
  interp_id.py write FAM1 ROW1 FAM2 ROW2 LAM --R R --n N --out FILE [--isotropic] [--Nfac F]
"""
import sys, pickle, argparse, numpy as np, warnings
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from make_charged_id import build_star, to_isotropic, write_star, refine_row

warnings.filterwarnings('ignore')
H = 0.002          # areal grid step for the source profiles
RIN = 120.0        # profiles are kept to this areal radius; beyond it A = 0 (tails ~ exp(-kappa (r - R_wall)))


def load_star(fam_path, row, refine=False):
    fam = pickle.load(open(fam_path, 'rb'))
    rw = fam['rows'][row]
    r_sol, Y = refine_row(fam, rw) if refine else (rw['r'], rw['Y'])
    s0 = fam['s0']; q = fam['qh'] * s0
    r = np.arange(0.0, RIN + H / 2, H)
    st = build_star(s0, q, r_sol, Y, r)
    return dict(s0=s0, q=q, r_sol=r_sol, Y=Y, r=r, A=st['A'], Om=st['Omega'], meta=st['meta'], Wc2=rw['lam']**2)


def even_spline(r, f, pad_to=5000.0):
    """Even quintic spline of f(r) on [-pad_to, pad_to]; f set to 0 (A) / last value (Omega) beyond the source grid."""
    rt = np.linspace(r[-1] + 1.0, pad_to, 200)
    ft = np.full_like(rt, f[-1])
    rr = np.concatenate([-rt[::-1], -r[:0:-1], r, rt])
    ff = np.concatenate([ft[::-1], f[:0:-1], f, ft])
    return make_interp_spline(rr, ff, k=5)


class Interp:
    def __init__(self, s1, s2):
        self.s1, self.s2 = s1, s2
        self.R1, self.R2 = s1['meta']['R_wall'], s2['meta']['R_wall']
        A1 = np.where(s1['r'] > s1['r'][-1] - 10, 0.0, s1['A']); A2 = np.where(s2['r'] > s2['r'][-1] - 10, 0.0, s2['A'])
        self.fA1, self.fA2 = make_interp_spline(s1['r'], A1, k=5), make_interp_spline(s2['r'], A2, k=5)
        self.fO1, self.fO2 = make_interp_spline(s1['r'], s1['Om'], k=5), make_interp_spline(s2['r'], s2['Om'], k=5)

    def profiles(self, lam, k):
        Rl = ((1 - lam) * self.R1 + lam * self.R2) * (1 + k)
        r = self.s1['r']
        x1 = np.minimum(r * self.R1 / Rl, r[-1]); x2 = np.minimum(r * self.R2 / Rl, r[-1])
        A = (1 - lam) * self.fA1(x1) + lam * self.fA2(x2)
        Om = (1 - lam) * self.fO1(x1) + lam * self.fO2(x2)
        A = np.where(r > r[-1] - 12, 0.0, A)
        return r, A, Om

    def deform(self, lam, k):
        r, A, Om = self.profiles(lam, k)
        return dict(A_spline=even_spline(r, A), Om_spline=even_spline(r, Om))

    def star(self, lam, k, r_nodes):
        s = self.s1
        return build_star(s['s0'], s['q'], s['r_sol'], s['Y'], r_nodes, deform=self.deform(lam, k))

    def fixN(self, lam, Ntarget, r_nodes=None):
        r_nodes = self.s1['r'] if r_nodes is None else r_nodes
        f = lambda k: self.star(lam, k, r_nodes)['meta']['N'] - Ntarget
        k0, f0 = 0.0, f(0.0)                          # secant; dN/dk ~ 4 N (N ~ R^2 at fixed amplitude, plus gravity)
        k1 = -f0 / (4.0 * Ntarget); f1 = f(k1)
        for _ in range(8):
            if abs(f1) < 1e-9 * Ntarget:
                break
            k0, f0, k1 = k1, f1, k1 - f1 * (k1 - k0) / (f1 - f0)
            f1 = f(k1)
        return k1


def main():
    p = argparse.ArgumentParser()
    p.add_argument('cmd', choices=['map', 'write'])
    p.add_argument('fam1'); p.add_argument('row1', type=int); p.add_argument('fam2'); p.add_argument('row2', type=int)
    p.add_argument('lam', type=float, nargs='*', default=[0, .1, .2, .3, .4, .5, .6, .8, 1.0])
    p.add_argument('--R', type=float); p.add_argument('--n', type=int); p.add_argument('--out')
    p.add_argument('--isotropic', action='store_true')
    p.add_argument('--Nfac', type=float, default=1.0, help='target N = NFAC * N_1')
    a = p.parse_args()
    s1, s2 = load_star(a.fam1, a.row1), load_star(a.fam2, a.row2)
    I = Interp(s1, s2)
    N1, M1, Q1 = s1['meta']['N'], s1['meta']['M'], s1['meta']['Q']
    print('star1 Wc2 %.4f N %.6f M %.6f Q/M %.6f R_wall %.3f alpha_c %.4f' % (s1['Wc2'], N1, M1, s1['meta']['QoverM'], I.R1, s1['meta']['alpha_c']))
    print('star2 Wc2 %.4f N %.6f M %.6f Q/M %.6f R_wall %.3f alpha_c %.4f' % (s2['Wc2'], s2['meta']['N'], s2['meta']['M'], s2['meta']['QoverM'], I.R2, s2['meta']['alpha_c']))
    Nt = a.Nfac * N1
    if a.cmd == 'map':
        print('%6s %10s %12s %12s %10s %10s %9s %8s' % ('lam', 'k', 'M', 'E_exc', 'Q/M', 'M-Q', 'alpha_c', 'max2m/r'))
        for lam in a.lam:
            try:
                k = I.fixN(lam, Nt)
            except Exception as e:
                print('%6.3f  failed: %s' % (lam, e)); continue
            st = I.star(lam, k, s1['r']); mt = st['meta']
            c2 = np.max(1 - 1 / st['X'][1:]**2)
            print('%6.3f %10.6f %12.6f %12.6f %10.6f %10.6f %9.5f %8.4f' % (lam, k, mt['M'], mt['M'] - M1, mt['QoverM'], mt['M'] - mt['Q'], mt['alpha_c'], c2), flush=True)
    else:
        lam = a.lam[0]
        k = I.fixN(lam, Nt)
        z = np.linspace(0.0, a.R, a.n)
        s = s1
        dfm = I.deform(lam, k)
        star = (to_isotropic if a.isotropic else build_star)(s['s0'], s['q'], s['r_sol'], s['Y'], z, deform=dfm)
        write_star(star, a.out, extra=dict(interp_lam=lam, interp_k=k, interp_row1=a.row1, interp_row2=a.row2))
        mt = star['meta']
        print('wrote %s: lam %.4f k %.6f M=%.6f Q=%.6f Q/M=%.6f N=%.6f E_exc=%.6f R_wall=%.3f alpha_c=%.4g r_norm=%.2f'
              % (a.out, lam, k, mt['M'], mt['Q'], mt['QoverM'], mt['N'], mt['M'] - M1, mt['R_wall'], mt['alpha_c'], mt['r_norm']))


if __name__ == '__main__':
    main()
