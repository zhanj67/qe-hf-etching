# Paper reproduction (Kondati Natarajan 2021, Table 1, Figs 4-6): CVE1-3 and SL1-3 for HF on TiO2
#   CVE1 TiO2(b) + 4HF -> TiF4(g) + 2H2O            SL1 TiO2(surf) + 4HF -> "TiF4"(surf) + 2H2O
#   CVE2 TiO2(b) + 2HF -> TiOF2(g) + H2O            SL2 TiO2(surf) + 2HF -> "TiOF2"(surf) + H2O
#   CVE3 TiO2(b) + 3HF -> TiF3(g) + 1.5H2O + 0.25O2 SL3 TiO2(surf) + 3HF -> "TiF3"(surf) + 1.5H2O + 0.25O2
# Gases: ideal gas RRHO.  Bulk solids: E (+ DFPT phonon free energy if phon/<name>/<name>.dos exists, PHON=1).
# Slabs: E only (one unit bulk per 2x1 cell). Energies in eV per unit bulk (u.b.).
import json, os, sys, numpy as np
sys.path.insert(0, '/Users/6127qaz/q-e-qe-7.2/hf_ale')
from ase.io import read
from ase.units import kB, invcm
from ase.thermochemistry import IdealGasThermo
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
TORR = 133.322
PHON = os.environ.get('PHON', '1') == '1'
vib = json.load(open(ROOT + 'vib/vib_energies_eV.json'))
#          geometry, symmetry number, spin S
GEOM = {'HF': ('linear', 1, 0), 'H2O': ('nonlinear', 2, 0), 'TiF4': ('nonlinear', 12, 0),
        'TiOF2': ('nonlinear', 2, 0), 'TiF3': ('nonlinear', 6, 0.5), 'O2': ('linear', 2, 1)}
NMODE = {'linear': lambda n: 3 * n - 5, 'nonlinear': lambda n: 3 * n - 6}
E, gas = {}, {}
for m, (g, sig, S) in GEOM.items():
    if not os.path.exists(ROOT + f'mol/{m}.out') or m not in vib: continue
    a = read(ROOT + f'mol/{m}.out', index=-1); E[m] = a.get_potential_energy(); a.pbc = False
    ve = sorted(vib[m])[-NMODE[g](len(a)):]
    gas[m] = IdealGasThermo(vib_energies=ve, geometry=g, potentialenergy=E[m], atoms=a,
                            symmetrynumber=sig, spin=S, ignore_imag_modes=True)
E['TiO2'] = read(ROOT + 'bulk/TiO2_rutile.out', index=-1).get_potential_energy() / 2

from phonon_thermo import load_fvib
_fv = load_fvib() if PHON else {}
FV = {'TiO2': _fv['TiO2_rutile']} if 'TiO2_rutile' in _fv else {}
def Gsol(k, T): return E[k] + (FV[k](T) if k in FV else 0.0)

slab = {}
for s in ('clean', 'SL1', 'SL2', 'SL3'):
    f = ROOT + f'slab/{s}.out'
    if os.path.exists(f):
        try: slab[s] = read(f, index=-1).get_potential_energy()
        except Exception: pass

def G(m, T, p):
    if T < 1: return E[m] + gas[m].get_ZPE_correction()
    return gas[m].get_gibbs_energy(T, p * TORR, verbose=False)

def reactions(T, pHF=0.2, pp=0.01):
    g = lambda m, p=pp: G(m, T, p)
    hf = lambda n: n * G('HF', T, pHF)
    R = {}
    if 'TiF4' in gas: R['CVE1'] = g('TiF4') + 2 * g('H2O') - Gsol('TiO2', T) - hf(4)
    if 'TiOF2' in gas: R['CVE2'] = g('TiOF2') + g('H2O') - Gsol('TiO2', T) - hf(2)
    if 'TiF3' in gas and 'O2' in gas: R['CVE3'] = g('TiF3') + 1.5 * g('H2O') + 0.25 * g('O2') - Gsol('TiO2', T) - hf(3)
    if 'clean' in slab:
        c = slab['clean']
        if 'SL1' in slab: R['SL1'] = slab['SL1'] + 2 * g('H2O') - c - hf(4)
        if 'SL2' in slab: R['SL2'] = slab['SL2'] + g('H2O') - c - hf(2)
        if 'SL3' in slab and 'O2' in gas: R['SL3'] = slab['SL3'] + 1.5 * g('H2O') + 0.25 * g('O2') - c - hf(3)
    return R

def crossings(T, y):
    s = np.sign(y); i = np.where(np.diff(s) != 0)[0]
    return [float(T[j] - y[j] * (T[j + 1] - T[j]) / (y[j + 1] - y[j])) for j in i]

if __name__ == '__main__':
    print('solid phonons:', list(FV) or 'none', '| slabs:', list(slab))
    # 0 K electronic reaction energies (no ZPE), Table 1
    E0 = {k: v for k, v in reactions(0).items()}
    zpe = lambda m: gas[m].get_ZPE_correction()
    Ts = np.arange(0, 1001, 10)
    R = {k: np.array([reactions(T)[k] for T in Ts]) for k in reactions(300)}
    paper = {'CVE1': -1.4, 'CVE2': 2.0, 'CVE3': 2.1, 'SL1': -2.5, 'SL2': -1.3, 'SL3': -0.4}
    print('%-5s %8s %8s %8s %8s  %s' % ('rxn', 'paper', 'G(0K)', 'G300', 'G600', 'dG=0 at (K)'))
    for k, y in R.items():
        print('%-5s %8.2f %8.2f %8.2f %8.2f  %s' % (k, paper[k], y[0], y[30], y[60], [round(x) for x in crossings(Ts, y)]))
    out = {'T': Ts.tolist(), 'phonons': list(FV), **{k: v.tolist() for k, v in R.items()}}
    if 'SL1' in R:
        x = crossings(Ts, R['CVE1'] - R['SL1']); print('CVE1 = SL1 crossover at', [round(v) for v in x], 'K  (paper 360 K)')
        out['cross_CVE1_SL1'] = x
        ps = np.logspace(-2, np.log10(4), 40); Tm = np.arange(100, 1001, 20)
        M = {k: np.array([[reactions(T, p)[k] for T in Tm] for p in ps]) for k in ('CVE1', 'SL1')}
        np.savez(ROOT + 'dG_map_TiO2.npz', T=Tm, p=ps, CVE1=M['CVE1'], SL1=M['SL1'])
    json.dump(out, open(ROOT + 'dG_TiO2_all.json', 'w'), indent=1)
