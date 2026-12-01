# Figures reproducing Kondati Natarajan et al. 2021 Figs 3-6 (HF on TiO2) from this work's QE data
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
C = ['#257de0', '#f47230', '#00b894']
plt.rcParams.update({'font.family': 'Arial', 'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
def finish(ax, title):
    ax.axhline(0, color=INK2, lw=1); ax.grid(axis='y', color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel('Temperature (K)'); ax.set_title(title, loc='left', color=INK, fontsize=11)
def label_end(ax, T, y, text, color, dy=0.0):
    ax.plot(T[-1], y[-1], 'o', ms=6, color=color, mec='white', mew=2)
    ax.text(T[-1] + 15, y[-1] + dy, text, color=INK, fontsize=9.5, va='center')

# ---- Fig 3: contributions to dG(CVE1) ----
d = json.load(open(ROOT + 'decompose_CVE1.json')); T = np.array(d['T'])
fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=200)
terms = [('dE', 'ΔE', INK2, (0, (4, 3))), ('dZPE', 'ΔZPE', INK2, (0, (1, 2))),
         ('dW', 'ΔW', C[0], '-'), ('mTdS', '−TΔS', C[1], '-'), ('RTlnQ', 'RT ln Q', C[2], '-')]
d['mTdS'] = (-np.array(d['TdS'])).tolist()
offs = {'dE': 0, 'dZPE': 0.04, 'dW': -0.07, 'mTdS': 0, 'RTlnQ': 0.02}
for k, lab, c, ls in terms:
    y = np.array(d[k]); ax.plot(T, y, color=c, lw=2, ls=ls); label_end(ax, T, y, lab, c, offs[k])
y = np.array(d['dG']); ax.plot(T, y, color=INK, lw=2.5); label_end(ax, T, y, 'ΔG (sum)', INK)
ax.set_xlim(0, 1000); ax.set_ylim(-1.8, 1.1); ax.set_ylabel('eV per TiO$_2$')
finish(ax, 'Fig. 3 analogue: contributions to ΔG of TiO$_2$ + 4HF → TiF$_4$ + 2H$_2$O (0.2 / 0.01 Torr)')
fig.savefig(ROOT + 'figs/paper_fig3_decomposition.png', bbox_inches='tight'); plt.close(fig)

# ---- Fig 4: all CVE and SL reactions ----
r = json.load(open(ROOT + 'dG_TiO2_all.json')); T = np.array(r['T'])
fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=200)
names = {'1': 'TiF$_4$', '2': 'TiOF$_2$', '3': 'TiF$_3$'}
offs = {'CVE1': 0, 'CVE2': -0.09, 'CVE3': 0.09, 'SL1': 0.05, 'SL2': -0.12, 'SL3': 0.08}
for n, c in zip('123', C):
    for kind, ls in (('CVE', '-'), ('SL', (0, (5, 3)))):
        k = kind + n; y = np.array(r[k]); ax.plot(T, y, color=c, lw=2, ls=ls)
        label_end(ax, T, y, f'{k}  {names[n]}({"g" if kind == "CVE" else "surf"})', c, offs[k])
ax.set_xlim(0, 1000); ax.set_ylim(-2.6, 2.6); ax.set_ylabel('ΔG per TiO$_2$ (eV)')
ax.text(20, -2.45, 'solid line = CVE (volatile product), dashed = SL (surface-bound)', color=INK2, fontsize=9)
finish(ax, 'Fig. 4 analogue: CVE and SL reactions of HF with TiO$_2$')
fig.savefig(ROOT + 'figs/paper_fig4_all_reactions.png', bbox_inches='tight'); plt.close(fig)

# ---- Fig 5: CVE1 vs SL1 regions ----
cve, sl = np.array(r['CVE1']), np.array(r['SL1'])
tx = r['cross_CVE1_SL1'][0]; i = np.where(np.diff(np.sign(sl)) != 0)[0][0]
tsl = T[i] - sl[i] * (T[i + 1] - T[i]) / (sl[i + 1] - sl[i])
fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=200)
for x0, x1, col, txt in ((0, tx, '#f3f3f3', 'preferred\nself-limiting'), (tx, tsl, '#eef4fc', 'preferred\netching'),
                         (tsl, 1000, '#fdf0e8', 'purely\netching')):
    xm = (x0 + x1) / 2 if x1 < 1000 else 900
    ax.axvspan(x0, x1, color=col, zorder=0); ax.text(xm, 0.85, txt, ha='center', va='center', color=INK2, fontsize=10)
ax.plot(T, cve, color=C[0], lw=2); label_end(ax, T, cve, 'CVE1 → TiF$_4$(g)', C[0])
ax.plot(T, sl, color=C[0], lw=2, ls=(0, (5, 3)))
ax.text(515, 0.45, 'SL1 → "TiF$_4$"(surf)', color=INK, fontsize=9.5, va='center', ha='right')
for x, s in ((tx, f'{tx:.0f} K\n(paper 360 K)'), (tsl, f'{tsl:.0f} K\n(paper ~700 K)')):
    ax.axvline(x, color=INK2, lw=1, ls=(0, (3, 3))); ax.text(x + 8, -2.3, s, color=INK2, fontsize=9, va='bottom')
ax.set_xlim(0, 1000); ax.set_ylim(-2.5, 1.2); ax.set_ylabel('ΔG per TiO$_2$ (eV)')
finish(ax, 'Fig. 5 analogue: process regions for HF on TiO$_2$ (0.2 / 0.01 Torr)')
fig.savefig(ROOT + 'figs/paper_fig5_regions.png', bbox_inches='tight'); plt.close(fig)

# ---- Fig 6: maps vs T and p(HF) ----
m = np.load(ROOT + 'dG_map_TiO2.npz')
cmap = LinearSegmentedColormap.from_list('div', ['#1757ac', '#84b9f3', '#efefef', '#f6a57a', '#c4501a'])
norm = TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=2.5)
fig, axs = plt.subplots(1, 3, figsize=(13, 3.9), dpi=200, sharey=True)
for ax, Z, title in ((axs[0], m['CVE1'], '(a) ΔG CVE1'), (axs[1], m['SL1'], '(b) ΔG SL1'),
                     (axs[2], m['CVE1'] - m['SL1'], '(c) CVE1 − SL1 (min. thermo. barrier)')):
    pc = ax.pcolormesh(m['T'], m['p'], Z, cmap=cmap, norm=norm, shading='auto')
    cs = ax.contour(m['T'], m['p'], Z, levels=[0], colors=INK, linewidths=1.5)
    if len(cs.allsegs[0]): ax.clabel(cs, fmt={0: '0'}, fontsize=9)
    ax.set_yscale('log'); ax.set_xlabel('Temperature (K)'); ax.set_title(title, loc='left', fontsize=10.5, color=INK)
axs[0].set_ylabel('p(HF) (Torr)')
cb = fig.colorbar(pc, ax=axs, shrink=0.9, pad=0.015); cb.set_label('eV per TiO$_2$ (blue = negative)')
fig.savefig(ROOT + 'figs/paper_fig6_maps.png', bbox_inches='tight'); plt.close(fig)
print('wrote figs/paper_fig3..6')
