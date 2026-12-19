# Compare constraint_norms.dat of a check run with the cloud reference at matching times.
import sys, numpy as np
a = np.loadtxt(sys.argv[1], comments='#', ndmin=2); b = np.loadtxt(sys.argv[2], comments='#', ndmin=2)
tb = {round(t, 6): i for i, t in enumerate(b[:, 0])}
rows = [(i, tb[round(t, 6)]) for i, t in enumerate(a[:, 0]) if round(t, 6) in tb]
if not rows: sys.exit('no matching times (check run reached t = %.2f)' % a[-1, 0])
ia, ib = map(list, zip(*rows))
names = {1: 'Ham_L2', 2: 'Mom_L2', 6: 'M_ADM', 23: 'Q_AH', 24: 'R_AH', 31: 'Q(z3)', 33: 'M(z3)'}
print('compared %d rows, t up to %.3f' % (len(rows), a[ia[-1], 0]))
worst = 0
for c, n in names.items():
    x, y = a[ia, c], b[ib, c]; rel = np.max(np.abs(x - y) / (np.abs(y) + 1e-12))
    worst = max(worst, rel if c not in (1, 2) else 0); print('  %-7s max rel diff %.2e' % (n, rel))
print('PASS' if worst < 1e-6 else 'CHECK: differences above 1e-6 in a physical quantity')
