# Stage 3: reaction free energies vs T and p (Kondati Natarajan / Elliott approach), per metal atom
#   CVE (continuous vapour etch, volatile product) vs SL (self-limiting fluorination, solid product)
#   TiO2 + 4HF -> TiF4(g) + 2H2O            (CVE, Ti)
#   1/2 Al2O3 + 3HF -> AlF3(g) + 3/2 H2O    (CVE, Al)
#   1/2 Al2O3 + 3HF -> AlF3(s) + 3/2 H2O    (fluorination of Al2O3 to the solid fluoride; self-limiting)
# Gases: ideal gas (rigid rotor / harmonic oscillator, ASE IdealGasThermo) at partial pressure p.
# Solids: DFT energy + DFPT harmonic phonon free energy (stage 3b) when available; PHON=0 reverts to E only.
import json, os, sys, numpy as np, matplotlib
sys.path.insert(0, '/Users/6127qaz/q-e-qe-7.2/hf_ale')
from phonon_thermo import load_fvib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.io import read
from ase.thermochemistry import IdealGasThermo
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
TORR = 133.322  # Pa
vib = json.load(open(ROOT + 'vib/vib_energies_eV.json'))
GEOM = {'HF': ('linear', 1), 'H2O': ('nonlinear', 2), 'TiF4': ('nonlinear', 12), 'AlF3': ('nonlinear', 6)}
NMODE = {'linear': lambda n: 3 * n - 5, 'nonlinear': lambda n: 3 * n - 6}

E, gas = {}, {}
for m, (g, sigma) in GEOM.items():
    a = read(ROOT + f'mol/{m}.out', index=-1); E[m] = a.get_potential_energy(); a.pbc = False
    ve = sorted(vib[m])[-NMODE[g](len(a)):]           # drop translations/rotations (lowest 5/6)
    gas[m] = IdealGasThermo(vib_energies=ve, geometry=g, potentialenergy=E[m], atoms=a,
                            symmetrynumber=sigma, spin=0, ignore_imag_modes=True)
for s, nmetal in [('TiO2_rutile', 2), ('Al2O3_corundum', 4), ('AlF3_alpha', 2)]:
    E[s] = read(ROOT + f'bulk/{s}.out', index=-1).get_potential_energy() / nmetal   # per metal atom

FV = load_fvib() if os.environ.get('PHON', '1') == '1' else {}
def Gs(s, T): return E[s] + (FV[s](T) if s in FV else 0.0)   # per metal atom

def G(m, T, p_torr):
    if T < 1: return gas[m].get_ZPE_correction() + E[m]
    return gas[m].get_gibbs_energy(T, p_torr * TORR, verbose=False)

def reactions(T, pHF, pprod):
    g = lambda m, p: G(m, T, p)
    return {
        'CVE TiO2 → TiF4(g)': g('TiF4', pprod) + 2 * g('H2O', pprod) - Gs('TiO2_rutile', T) - 4 * g('HF', pHF),
        'CVE Al2O3 → AlF3(g)': g('AlF3', pprod) + 1.5 * g('H2O', pprod) - Gs('Al2O3_corundum', T) - 3 * g('HF', pHF),
        'SL Al2O3 → AlF3(s)': Gs('AlF3_alpha', T) + 1.5 * g('H2O', pprod) - Gs('Al2O3_corundum', T) - 3 * g('HF', pHF),
    }

if __name__ == '__main__':
    print('solid phonons:', list(FV) or 'none'); print('0 K reaction energies (no ZPE), eV per metal atom:')
    dE = {'CVE Ti': E['TiF4'] + 2 * E['H2O'] - E['TiO2_rutile'] - 4 * E['HF'],
          'CVE Al': E['AlF3'] + 1.5 * E['H2O'] - E['Al2O3_corundum'] - 3 * E['HF'],
          'SL  Al (solid AlF3)': E['AlF3_alpha'] + 1.5 * E['H2O'] - E['Al2O3_corundum'] - 3 * E['HF']}
    for k, v in dE.items(): print('  %-22s %+.2f' % (k, v))
    Ts = np.arange(0, 1001, 10)
    R = {k: [] for k in reactions(300, 0.2, 0.01)}
    for T in Ts:
        for k, v in reactions(T, 0.2, 0.01).items(): R[k].append(v)
    for k in R:
        R[k] = np.array(R[k]); s = np.sign(R[k]); x = np.where(np.diff(s) != 0)[0]
        print('  %-26s dG(300K)=%+.2f dG(600K)=%+.2f  sign change at %s K' % (k, R[k][30], R[k][60], [int(Ts[i]) for i in x]))
    json.dump({'T': Ts.tolist(), **{k: v.tolist() for k, v in R.items()}, 'dE0': dE}, open(ROOT + 'dG_vs_T.json', 'w'), indent=1)
    # T x p(HF) map of the CVE free energy for both oxides
    ps = np.logspace(-2, np.log10(4), 40); Tm = np.arange(200, 1001, 20)
    M = {k: np.array([[reactions(T, p, 0.01)[k] for T in Tm] for p in ps]) for k in list(R)[:2]}
    np.savez(ROOT + 'dG_map.npz', T=Tm, p=ps, **{('Ti' if 'Ti' in k else 'Al'): v for k, v in M.items()})
    print('saved dG_vs_T.json, dG_map.npz')
