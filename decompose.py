# Stage A (paper Fig. 3): contributions to dG of CVE1  TiO2(b) + 4HF(g) -> TiF4(g) + 2H2O(g)
#   dG = dE + dZPE + dW(T) - T dS(T, p0) + RT ln Q,   p0 = 1 bar, Q from partial pressures (HF 0.2 Torr, products 0.01 Torr)
# Solid TiO2: E + DFPT phonons (split into ZPE, W = U_vib - ZPE, and T*S_vib). dW = integral of Cp (ASE enthalpy minus E minus ZPE).
import json, sys, numpy as np
sys.path.insert(0, "/Users/6127qaz/q-e-qe-7.2/hf_ale")
from ase.units import kB
from free_energy import gas, E, G, Gs, FV, TORR, ROOT
P0 = 1e5
nu = {'TiF4': 1, 'H2O': 2, 'HF': -4}             # gas stoichiometry (products +, reactants -)
pp = {'TiF4': 0.01, 'H2O': 0.01, 'HF': 0.2}      # Torr
Ts = np.arange(0, 1001, 10)
out = {k: [] for k in ('T', 'dE', 'dZPE', 'dW', 'TdS', 'RTlnQ', 'dG', 'dG_check')}
dE = sum(n * E[m] for m, n in nu.items()) - E['TiO2_rutile']
Fs = FV.get('TiO2_rutile', lambda T: 0.0)
def solid_parts(T):          # returns ZPE, W, T*S of solid TiO2 per unit
    z = Fs(0)
    if T < 1: return z, 0.0, 0.0
    S = -(Fs(T + 0.5) - Fs(T - 0.5))
    return z, Fs(T) - z + T * S, T * S
dZPE = sum(n * gas[m].get_ZPE_correction() for m, n in nu.items()) - solid_parts(0)[0]
for T in Ts:
    if T == 0:
        dW = TdS = RTlnQ = 0.0
    else:
        dW = sum(n * (gas[m].get_enthalpy(T, verbose=False) - E[m] - gas[m].get_ZPE_correction()) for m, n in nu.items())
        TdS = T * sum(n * gas[m].get_entropy(T, P0, verbose=False) for m, n in nu.items())
        _, Ws, TSs = solid_parts(T); dW -= Ws; TdS -= TSs
        RTlnQ = kB * T * sum(n * np.log(pp[m] * TORR / P0) for m, n in nu.items())
    dG = dE + dZPE + dW - TdS + RTlnQ
    chk = G('TiF4', T, 0.01) + 2 * G('H2O', T, 0.01) - Gs('TiO2_rutile', T) - 4 * G('HF', T, 0.2)
    for k, v in zip(out, (T, dE, dZPE, dW, TdS, RTlnQ, dG, chk)): out[k].append(float(v))
err = np.max(np.abs(np.array(out['dG']) - np.array(out['dG_check'])))
print('dE %.3f  dZPE %.3f eV' % (dE, dZPE))
for T in (300, 600, 1000):
    i = list(Ts).index(T)
    print('T=%4d  dW %+.3f  TdS %+.3f  RTlnQ %+.3f  dG %+.3f' % (T, out['dW'][i], out['TdS'][i], out['RTlnQ'][i], out['dG'][i]))
print('max |sum - dG(free_energy.py)| = %.2e eV' % err)
json.dump(out, open(ROOT + 'decompose_CVE1.json', 'w'), indent=1)
