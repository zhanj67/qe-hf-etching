# Stage 3b inputs: DFPT phonons of the bulk solids (paper uses Phonopy/DFPT for bulk H and S)
# scf (relaxed vc-relax structure) -> ph.x on a q grid -> q2r.x -> matdyn.x phonon DOS -> F_vib(T) in thermo_solids.py
import os
from ase.io import read, write
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
PP = {'Ti': 'Ti.pbe-spn-rrkjus_psl.1.0.0.UPF', 'Al': 'Al.pbe-n-rrkjus_psl.1.0.0.UPF', 'F': 'F.pbe-n-rrkjus_psl.1.0.0.UPF',
      'O': 'O.pbe-n-rrkjus_psl.1.0.0.UPF'}
SOL = {'TiO2_rutile': ((5, 5, 8), (2, 2, 3), (24, 24, 36)),
       'Al2O3_corundum': ((5, 5, 5), (2, 2, 2), (24, 24, 24)),
       'AlF3_alpha': ((5, 5, 5), (2, 2, 2), (24, 24, 24))}
for name, (k, q, qd) in SOL.items():
    wd = ROOT + f'phon/{name}/'; os.makedirs(wd, exist_ok=True)
    a = read(ROOT + f'bulk/{name}.out', index=-1)
    write(wd + 'scf.in', a, format='espresso-in', pseudopotentials={s: PP[s] for s in set(a.get_chemical_symbols())}, kpts=k,
          input_data={'control': {'calculation': 'scf', 'prefix': name, 'outdir': './tmp', 'pseudo_dir': '/Users/6127qaz/q-e-qe-7.2/pseudo_pbe'},
                      'system': {'ecutwfc': 55, 'ecutrho': 580, 'occupations': 'fixed'},
                      'electrons': {'conv_thr': 1e-12, 'mixing_beta': 0.5}})
    open(wd + 'ph.in', 'w').write(f"""phonons {name}
&inputph
  prefix = '{name}', outdir = './tmp', fildyn = '{name}.dyn',
  tr2_ph = 1.0d-15, ldisp = .true., nq1 = {q[0]}, nq2 = {q[1]}, nq3 = {q[2]}
/
""")
    open(wd + 'q2r.in', 'w').write(f"&input\n  fildyn = '{name}.dyn', zasr = 'crystal', flfrc = '{name}.fc'\n/\n")
    open(wd + 'matdyn.in', 'w').write(f"""&input
  asr = 'crystal', flfrc = '{name}.fc', dos = .true., fldos = '{name}.dos',
  nk1 = {qd[0]}, nk2 = {qd[1]}, nk3 = {qd[2]}, deltaE = 2.0
/
""")
    print(name, len(a), 'atoms, q grid', q)
