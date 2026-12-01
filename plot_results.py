# Figures: dG vs T (fixed pressures) and dG_CVE maps vs T and p(HF), for TiO2 and Al2O3
import json, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
os.makedirs(ROOT + 'figs', exist_ok=True)
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
d = json.load(open(ROOT + 'dG_vs_T.json')); T = np.array(d['T'])
keys = [k for k in d if k not in ('T', 'dE0')]
style = {keys[0]: ('#257de0', 'TiO$_2$ → TiF$_4$(g)  (etch)'),
         keys[1]: ('#f47230', 'Al$_2$O$_3$ → AlF$_3$(g)  (etch)'),
         keys[2]: ('#00b894', 'Al$_2$O$_3$ → AlF$_3$(s)  (fluorinate only)')}

# ---- Figure 1: dG vs T ----
fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=200)
ti, al = np.array(d[keys[0]]), np.array(d[keys[1]])
ONSET = json.load(open(ROOT + 'dG_TiO2_all.json'))['cross_CVE1_SL1'][0]   # this work: CVE1 = SL1 on TiO2(110)
win = (ti < 0) & (al > 0) & (T >= ONSET)   # below the onset TiO$_2$ self-limits (surface fluorination wins)
ax.axvspan(T[win].min(), T[win].max(), color='#eef4fc', zorder=0)
ax.text(0.5 * (T[win].min() + T[win].max()), 0.75, 'Selective window:\nTiO$_2$ etches, Al$_2$O$_3$ does not', ha='center', va='center', color=INK2, fontsize=10)
ax.axhline(0, color=INK2, lw=1)
ax.axvline(ONSET, color=INK2, lw=1, ls=(0, (3, 3)))
ax.text(ONSET + 6, -2.25, 'TiO$_2$ etch onset %.0f K\n(this work; paper 360 K)' % ONSET, color=INK2, fontsize=9, va='bottom')
for k in keys:
    c, lab = style[k]; y = np.array(d[k])
    ax.plot(T, y, color=c, lw=2)
    ax.text(T[-1] + 12, y[-1], lab, color=INK, fontsize=9.5, va='center')
    ax.plot(T[-1], y[-1], 'o', ms=6, color=c, mec='white', mew=2)
ax.set_xlim(0, 1000); ax.set_ylim(-2.4, 1.0)
ax.set_xlabel('Temperature (K)'); ax.set_ylabel('ΔG per metal atom (eV)')
ax.grid(axis='y', color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.set_title('HF exposure: p(HF) = 0.2 Torr, products 0.01 Torr (PBE + solid phonons)', loc='left', color=INK, fontsize=11)
fig.savefig(ROOT + 'figs/dG_vs_T.png', bbox_inches='tight'); plt.close(fig)

# ---- Figure 2: dG_CVE maps vs T and p(HF) ----
m = np.load(ROOT + 'dG_map.npz')
cmap = LinearSegmentedColormap.from_list('div', ['#1757ac', '#84b9f3', '#efefef', '#f6a57a', '#c4501a'])
norm = TwoSlopeNorm(vmin=-2.0, vcenter=0.0, vmax=2.0)
fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.9), dpi=200, sharey=True)
for ax, key, title in [(axs[0], 'Ti', 'TiO$_2$ + 4HF → TiF$_4$(g) + 2H$_2$O'),
                       (axs[1], 'Al', '½Al$_2$O$_3$ + 3HF → AlF$_3$(g) + 1.5H$_2$O')]:
    pc = ax.pcolormesh(m['T'], m['p'], m[key], cmap=cmap, norm=norm, shading='auto')
    cs = ax.contour(m['T'], m['p'], m[key], levels=[0], colors=INK, linewidths=1.5)
    if len(cs.allsegs[0]): ax.clabel(cs, fmt={0: 'ΔG = 0'}, fontsize=9)
    ax.set_yscale('log'); ax.set_xlabel('Temperature (K)'); ax.set_title(title, loc='left', fontsize=10.5, color=INK)
axs[0].set_ylabel('p(HF) (Torr)')
cb = fig.colorbar(pc, ax=axs, shrink=0.9, pad=0.02); cb.set_label('ΔG etch per metal atom (eV)\nblue = etching favourable')
fig.savefig(ROOT + 'figs/dG_CVE_maps.png', bbox_inches='tight'); plt.close(fig)
print('figures written to', ROOT + 'figs/')
