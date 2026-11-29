#!/usr/bin/env python3
# Misner-Sharp mass plus exterior field energy, m_MS + Q(r)^2/(2R), from SliceData_<t>.dat dumps of a charged run.
# usage: ms_mass_from_slices.py run_dir [...]
import sys, glob, re, numpy as np
def ms(S, zz):
    z, chi, hzz, hww, Aww, K, Ez = S[:,0], S[:,1], S[:,2], S[:,3], S[:,5], S[:,6], S[:,-2]
    R = z*np.sqrt(hww/chi); dR = np.gradient(R, z, edge_order=2)
    Kth = Aww/hww + K/3.
    g = (chi/hzz)*dR**2 - R**2*Kth**2
    m = R/2*(1-g); Q = R**2*np.sqrt(hzz/chi)*Ez
    k = np.argmin(abs(z-zz)); return m[k], Q[k], R[k], m[k] + Q[k]**2/(2*R[k])
for d in sys.argv[1:]:
    fs = sorted(glob.glob(d+'/SliceData_*.dat'), key=lambda f: int(re.findall(r'_(\d+)\.dat', f)[0]))
    print(d)
    for f in fs:
        t = int(re.findall(r'_(\d+)\.dat', f)[0]); S = np.loadtxt(f)
        out = [ms(S, zz) for zz in (50, 100, 140)]
        print('  t=%5d ' % t + '  '.join('z=%d: m_MS=%.4f R=%.2f M_MS+Q2/2R=%.5f' % (zz, o[0], o[2], o[3]) for zz, o in zip((50, 100, 140), out)))
