# Compare constraint_norms.dat of a check run with the cloud reference at matching times (exact times where they
# agree to 1e-6; otherwise, as with the variable cfl_dt step, the reference is interpolated linearly in t).
import sys, numpy as np
a = np.loadtxt(sys.argv[1], comments='#', ndmin=2); b = np.loadtxt(sys.argv[2], comments='#', ndmin=2)
tb = {round(t, 6): i for i, t in enumerate(b[:, 0])}
rows = [(i, tb[round(t, 6)]) for i, t in enumerate(a[:, 0]) if round(t, 6) in tb]
names = {1: 'Ham_L2', 2: 'Mom_L2', 6: 'M_ADM', 23: 'Q_AH', 24: 'R_AH', 31: 'Q(z3)', 33: 'M(z3)'}
if len(rows) >= 0.9 * min(len(a), len(b)):
    ia, ib = map(list, zip(*rows)); A = a[ia]; Bm = b[ib]; how = 'exact times'
else:
    m = (a[:, 0] >= b[0, 0]) & (a[:, 0] <= b[-1, 0]) & (a[:, 0] > 1.0)      # skip t < 1 (AH finder switches on)
    if not m.any(): sys.exit('no overlapping times (check run reached t = %.2f)' % a[-1, 0])
    A = a[m]; Bm = np.column_stack([np.interp(A[:, 0], b[:, 0], b[:, c]) for c in range(b.shape[1])]); how = 'interpolated'
print('compared %d rows (%s), t up to %.3f' % (len(A), how, A[-1, 0]))
worst = 0
for c, n in names.items():
    x, y = A[:, c], Bm[:, c]; rel = np.max(np.abs(x - y) / (np.abs(y) + 1e-12))
    worst = max(worst, rel if c not in (1, 2) else 0); print('  %-7s max rel diff %.2e' % (n, rel))
print('PASS' if worst < 1e-6 else 'CHECK: differences above 1e-6 in a physical quantity')
