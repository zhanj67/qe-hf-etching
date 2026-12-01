# Stage 3 inputs: extra gas molecules (TiOF2, TiF3, O2) for CVE2/CVE3 and TiO2(110) slabs for SL1-SL3
# (Kondati Natarajan et al. 2021, Table 1 / Fig. 2). Same PBE/USPP settings as build_inputs.py.
import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.build import surface
from ase.constraints import FixAtoms
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
PP = {'Ti': 'Ti.pbe-spn-rrkjus_psl.1.0.0.UPF', 'Al': 'Al.pbe-n-rrkjus_psl.1.0.0.UPF', 'F': 'F.pbe-n-rrkjus_psl.1.0.0.UPF',
      'O': 'O.pbe-n-rrkjus_psl.1.0.0.UPF', 'H': 'H.pbe-rrkjus_psl.1.0.0.UPF'}
ECUT = {'ecutwfc': 55, 'ecutrho': 580}
CTRL = {'pseudo_dir': '/Users/6127qaz/q-e-qe-7.2/pseudo_pbe', 'tprnfor': True, 'tstress': True,
        'forc_conv_thr': 1e-4, 'etot_conv_thr': 1e-5}
def pp(a): return {s: PP[s] for s in set(a.get_chemical_symbols())}
import os
os.makedirs(ROOT + 'slab', exist_ok=True)

# ---------------- molecules ----------------
d_TiF, d_TiO = 1.76, 1.62
ang = np.radians([90, 210, 330])
mols = {
  'TiOF2': (Atoms('TiOF2', positions=[[0, 0, 0], [0, d_TiO, 0],
                                      [d_TiF * np.sin(np.radians(-120)), d_TiF * np.cos(np.radians(-120)), 0],
                                      [d_TiF * np.sin(np.radians(120)), d_TiF * np.cos(np.radians(120)), 0]]), 0),
  'TiF3': (Atoms('TiF3', positions=[[0, 0, 0]] + [[d_TiF * np.cos(t), d_TiF * np.sin(t), 0] for t in ang]), 1),
  'O2': (Atoms('O2', positions=[[0, 0, 0], [0, 0, 1.23]]), 2),
}
for name, (a, mag) in mols.items():
    a.cell = [14, 14.5, 15]; a.center(); a.pbc = True; a.rattle(0.01, seed=1)
    sysd = {**ECUT, 'nosym': True, 'assume_isolated': 'mt'}
    if mag: sysd.update({'nspin': 2, 'tot_magnetization': mag})
    write(ROOT + f'mol/{name}.in', a, format='espresso-in', pseudopotentials=pp(a), kpts=None,
          input_data={'control': {**CTRL, 'calculation': 'relax', 'prefix': name, 'outdir': f'./tmp_{name}', 'tstress': False},
                      'system': sysd, 'electrons': {'conv_thr': 1e-9, 'mixing_beta': 0.5}, 'ions': {'ion_dynamics': 'bfgs'}})

# ---------------- TiO2(110) slab: 4 O-Ti-O trilayers, (1x2) along [001] -> 48 atoms ----------------
b = read(ROOT + 'bulk/TiO2_rutile.out', index=-1)
s = surface(b, (1, 1, 0), layers=4, vacuum=None, periodic=True)
# ASE puts the lower bridging O of the bottom trilayer on top; move the topmost O down by the slab repeat
z = s.positions[:, 2]; top = np.argmax(z); s.positions[top, 2] -= s.cell[2, 2]
s = s.repeat((1, 2, 1))
s.positions[:, 2] -= s.positions[:, 2].min()
LZ = s.positions[:, 2].max() + 15.0
s.cell[2] = [0, 0, LZ]; s.pbc = True
s.translate([0, 0, 1.0])
z = s.positions[:, 2]; sym = np.array(s.get_chemical_symbols())
planes = np.unique(np.round(z[sym == 'Ti'], 1)); print('Ti planes', planes)
assert len(planes) == 4
s.set_constraint(FixAtoms(mask=z < planes[1] + 1.5))          # bottom 2 trilayers (incl. their bridging O) fixed
ztop = planes[-1]
iObr = [i for i in range(len(s)) if sym[i] == 'O' and z[i] > ztop + 0.5]       # top bridging O
iTi_top = [i for i in range(len(s)) if sym[i] == 'Ti' and abs(z[i] - ztop) < 0.2]
def dxy(i, j):
    v = s.get_distance(i, j, mic=True, vector=True); return np.hypot(v[0], v[1])
iTi5c = [i for i in iTi_top if min(dxy(i, o) for o in iObr) > 2.5]           # Ti not under a bridging O
print('slab', s.get_chemical_formula(), 'bridging O', iObr, 'Ti5c', iTi5c, 'Lz %.2f' % LZ)
assert len(iObr) == 2 and len(iTi5c) == 2
A = np.linalg.norm(np.cross(s.cell[0], s.cell[1])); print('area %.2f A2' % A)

def fluorinate(n_br, n_top):
    """replace n_br bridging O by F (same site), add n_top F atop Ti5c"""
    a = s.copy(); a.set_constraint()
    for i in iObr[:n_br]: a[i].symbol = 'F'
    for i in iTi5c[:n_top]: a += Atoms('F', positions=[a.positions[i] + [0, 0, 1.85]])
    a.set_constraint(FixAtoms(mask=a.positions[:, 2] < planes[1] + 1.5))
    return a
# per unit bulk (u.b.): SL1 -2O+4F, SL2 -1O+2F, SL3 -2O+3F  (one u.b. per cell)
# bridging F at the removed-O sites keeps the count: SL1 = 2 O->F + 2 F atop; SL2 = 1 O->F + 1 atop; SL3 = 2 O->F + 1 atop
slabs = {'clean': s, 'SL1': fluorinate(2, 2), 'SL2': fluorinate(1, 1), 'SL3': fluorinate(2, 1)}
for name, a in slabs.items():
    sysd = {**ECUT, 'occupations': 'smearing', 'smearing': 'gaussian', 'degauss': 0.005,
            'edir': 3, 'emaxpos': 0.90, 'eopreg': 0.08, 'eamp': 0.0}
    if name == 'SL3': sysd.update({'nspin': 2, 'starting_magnetization': {'Ti': 0.2}})
    calc = 'relax'
    write(ROOT + f'slab/{name}.in', a, format='espresso-in', pseudopotentials=pp(a), kpts=(3, 3, 1),
          input_data={'control': {**CTRL, 'calculation': calc, 'prefix': name, 'outdir': f'./tmp_{name}', 'tstress': False,
                                  'tefield': True, 'dipfield': True, 'forc_conv_thr': 5e-4},
                      'system': sysd, 'electrons': {'conv_thr': 1e-8, 'mixing_beta': 0.3},
                      'ions': {'ion_dynamics': 'bfgs'}})
    print(name, a.get_chemical_formula(), len(a))
# unrelaxed clean-slab SCF for the surface-energy check
write(ROOT + 'slab/clean_scf.in', s, format='espresso-in', pseudopotentials=pp(s), kpts=(3, 3, 1),
      input_data={'control': {**CTRL, 'calculation': 'scf', 'prefix': 'clean_scf', 'outdir': './tmp_clean_scf', 'tstress': False,
                              'tefield': True, 'dipfield': True},
                  'system': {**ECUT, 'occupations': 'smearing', 'smearing': 'gaussian', 'degauss': 0.005,
                             'edir': 3, 'emaxpos': 0.90, 'eopreg': 0.08, 'eamp': 0.0},
                  'electrons': {'conv_thr': 1e-8, 'mixing_beta': 0.3}})
write(ROOT + 'slab/slabs_preview.xyz', list(slabs.values()))
print('inputs written')
