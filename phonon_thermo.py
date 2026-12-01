# Harmonic vibrational free energy of bulk solids from matdyn.x phonon DOS (DFPT, stage 3b)
import os, numpy as np
from ase.units import kB, invcm
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
def fvib_dos(path, nat, nunits):
    """F_vib(T) [eV] per unit (e.g. per metal atom); imaginary/near-zero bins (< 1 cm-1) dropped, DOS normalised to 3N"""
    d = np.loadtxt(path); w, g = d[:, 0], d[:, 1]
    keep = w > 1.0; w, g = w[keep] * invcm, g[keep]
    g = g / np.trapezoid(g, w) * 3 * nat
    def F(T):
        f = 0.5 * w if T < 1 else 0.5 * w + kB * T * np.log1p(-np.exp(-w / (kB * T)))
        return float(np.trapezoid(g * f, w) / nunits)
    return F
# name: (atoms in cell, metal atoms in cell)
SOLIDS = {'TiO2_rutile': (6, 2), 'Al2O3_corundum': (10, 4), 'AlF3_alpha': (8, 2)}
def load_fvib():
    out = {}
    for s, (nat, nm) in SOLIDS.items():
        p = ROOT + f'phon/{s}/{s}.dos'
        if os.path.exists(p): out[s] = fvib_dos(p, nat, nm)
    return out
