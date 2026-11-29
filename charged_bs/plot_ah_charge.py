#!/usr/bin/env python3
# Plot apparent-horizon charge Q_AH, areal radius, Q_AH/R_AH and horizon masses from constraint_norms.dat of charged runs.
# usage: plot_ah_charge.py "label@run/constraint_norms.dat" [...] out.png   (M_adm, Q_tot below are for the pair-3 unstable star)
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
runs = sys.argv[1:-1]; out = sys.argv[-1]
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
M_adm = 30.3769; Q_tot = 30.3808
for r in runs:
    lab, f = r.rsplit('@', 1)
    d = np.genfromtxt(f, comments='#', invalid_raise=False)
    t, ah, ac, QAH, RAH = d[:, 0], d[:, 5], d[:, 10], d[:, 23], d[:, 24]
    m = (ah > 0) & (RAH > 0)
    Mc = RAH / 2 + QAH**2 / (2 * RAH)
    ax[0, 0].plot(t[m], QAH[m], '.', ms=1.5, label=lab)
    ax[0, 1].plot(t[m], RAH[m], '.', ms=1.5, label=lab)
    ax[1, 0].plot(t[m], QAH[m] / RAH[m], '.', ms=1.5, label=lab)
    ax[1, 1].plot(t[m], Mc[m], '.', ms=1.5, label=lab + ' Christodoulou M')
    ax[1, 1].plot(t[m], RAH[m] / 2, '.', ms=1, alpha=.4, label=lab + ' M_irr')
    ax[0, 0].plot(t, np.where(t > 0, ac * 1000, np.nan), lw=.6, alpha=.5, label=lab + ' 1000 x central lapse')
ax[0, 0].axhline(Q_tot, color='k', ls=':', lw=.8); ax[0, 0].set_title('Q_AH (Gauss flux through AH); total Q dotted'); ax[0, 0].set_ylim(0, 35)
ax[0, 1].set_title('AH areal radius R_AH')
ax[1, 0].axhline(1, color='r', ls='--', lw=.8); ax[1, 0].set_title('Q_AH / R_AH  (>1 = superextremal)'); ax[1, 0].set_ylim(0.6, 1.05)
ax[1, 1].axhline(M_adm, color='k', ls=':', lw=.8); ax[1, 1].set_title('horizon masses; ADM mass dotted')
for a in ax.flat: a.legend(fontsize=7, markerscale=5)
for a in ax[1]: a.set_xlabel('t')
fig.suptitle('Unstable Q>M star (sigma0=0.08, qhat=2.4, Q/M=1.00013): apparent-horizon charge')
fig.tight_layout(); fig.savefig(out, dpi=130); print('wrote', out)
