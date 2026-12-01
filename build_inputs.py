# HF thermal etching selectivity demo (Kondati Natarajan / Elliott free-energy approach)
# Materials: rutile TiO2 (volatile TiF4) vs corundum Al2O3 (non-volatile AlF3)
# Writes vc-relax inputs for bulk solids and relax inputs for gas molecules. Plain PBE (as in the paper), USPP pslibrary 1.0.0.
from ase.spacegroup import crystal
from ase import Atoms
from ase.io import write
import numpy as np
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
PP = {'Ti': 'Ti.pbe-spn-rrkjus_psl.1.0.0.UPF', 'Al': 'Al.pbe-n-rrkjus_psl.1.0.0.UPF', 'F': 'F.pbe-n-rrkjus_psl.1.0.0.UPF',
      'O': 'O.pbe-n-rrkjus_psl.1.0.0.UPF', 'H': 'H.pbe-rrkjus_psl.1.0.0.UPF'}
ECUT = {'ecutwfc': 55, 'ecutrho': 580}
CTRL = {'pseudo_dir': '/Users/6127qaz/q-e-qe-7.2/pseudo_pbe', 'tprnfor': True, 'tstress': True,
        'forc_conv_thr': 1e-4, 'etot_conv_thr': 1e-5}

def pp(a): return {s: PP[s] for s in set(a.get_chemical_symbols())}

# ---- bulk solids (experimental structures as start) ----
bulk = {
  'TiO2_rutile': (crystal(['Ti', 'O'], [(0, 0, 0), (0.3048, 0.3048, 0)], spacegroup=136,
                          cellpar=[4.594, 4.594, 2.959, 90, 90, 90]), (5, 5, 8)),
  'Al2O3_corundum': (crystal(['Al', 'O'], [(0, 0, 0.3522), (0.3064, 0, 0.25)], spacegroup=167,
                             cellpar=[4.759, 4.759, 12.991, 90, 90, 120], primitive_cell=True), (5, 5, 5)),
  'AlF3_alpha': (crystal(['Al', 'F'], [(0, 0, 0), (0.4302, 0, 0.25)], spacegroup=167,
                         cellpar=[4.9254, 4.9254, 12.4477, 90, 90, 120], primitive_cell=True), (5, 5, 5)),
}
for name, (a, k) in bulk.items():
    print(name, a.get_chemical_formula(), len(a), 'atoms')
    write(ROOT + f'bulk/{name}.in', a, format='espresso-in', pseudopotentials=pp(a), kpts=k,
          input_data={'control': {**CTRL, 'calculation': 'vc-relax', 'prefix': name, 'outdir': f'./tmp_{name}'},
                      'system': {**ECUT, 'occupations': 'fixed'},
                      'electrons': {'conv_thr': 1e-9, 'mixing_beta': 0.5},
                      'ions': {'ion_dynamics': 'bfgs'}, 'cell': {'cell_dynamics': 'bfgs', 'press_conv_thr': 0.5}})

# ---- gas molecules in a 14 A box ----
def tetra(M, X, d):
    v = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3) * d
    return Atoms(M + X * 4, positions=[[0, 0, 0]] + list(v))
def trig(M, X, d):
    ang = np.radians([90, 210, 330])
    return Atoms(M + X * 3, positions=[[0, 0, 0]] + [[d * np.cos(t), d * np.sin(t), 0] for t in ang])
mols = {
  'HF': Atoms('HF', positions=[[0, 0, 0], [0, 0, 0.93]]),
  'H2O': Atoms('OH2', positions=[[0, 0, 0], [0.76, 0.59, 0], [-0.76, 0.59, 0]]),
  'TiF4': tetra('Ti', 'F', 1.76),
  'AlF3': trig('Al', 'F', 1.64),
}
for name, a in mols.items():
    a.cell = [14, 14.5, 15]; a.center(); a.pbc = True
    a.rattle(0.01, seed=1)  # break exact symmetry slightly; nosym anyway
    write(ROOT + f'mol/{name}.in', a, format='espresso-in', pseudopotentials=pp(a), kpts=None,
          input_data={'control': {**CTRL, 'calculation': 'relax', 'prefix': name, 'outdir': f'./tmp_{name}', 'tstress': False},
                      'system': {**ECUT, 'nosym': True, 'assume_isolated': 'mt'},
                      'electrons': {'conv_thr': 1e-9, 'mixing_beta': 0.5},
                      'ions': {'ion_dynamics': 'bfgs'}})
print('inputs written')
