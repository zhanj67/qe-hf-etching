# Stage 2: harmonic vibrations of the relaxed gas molecules (finite differences, ASE + pw.x)
import os, sys, json
from ase.io import read
from ase.vibrations import Vibrations
from ase.calculators.espresso import Espresso, EspressoProfile
ROOT = '/Users/6127qaz/q-e-qe-7.2/hf_ale/'
PP = {'Ti': 'Ti.pbe-spn-rrkjus_psl.1.0.0.UPF', 'Al': 'Al.pbe-n-rrkjus_psl.1.0.0.UPF', 'F': 'F.pbe-n-rrkjus_psl.1.0.0.UPF',
      'O': 'O.pbe-n-rrkjus_psl.1.0.0.UPF', 'H': 'H.pbe-rrkjus_psl.1.0.0.UPF'}
os.environ['OPENBLAS_NUM_THREADS'] = '1'; os.environ['OMP_NUM_THREADS'] = '1'
prof = EspressoProfile(command='mpirun -np 6 /Users/6127qaz/q-e-qe-7.2/bin/pw.x',
                       pseudo_dir='/Users/6127qaz/q-e-qe-7.2/pseudo_pbe')
SPIN = {'TiF3': 1, 'O2': 2}   # tot_magnetization (unpaired electrons)
JS = ROOT + 'vib/vib_energies_eV.json'
out = json.load(open(JS)) if os.path.exists(JS) else {}
for name in sys.argv[1:] or ['HF', 'H2O', 'AlF3', 'TiF4']:
    a = read(ROOT + f'mol/{name}.out', index=-1); a.calc = None
    wd = ROOT + f'vib/{name}'; os.makedirs(wd, exist_ok=True)
    a.calc = Espresso(profile=prof, directory=wd + '/calc', kpts=None,
                      pseudopotentials={s: PP[s] for s in set(a.get_chemical_symbols())},
                      input_data={'control': {'calculation': 'scf', 'tprnfor': True, 'prefix': name, 'outdir': './tmp'},
                                  'system': {'ecutwfc': 55, 'ecutrho': 580, 'nosym': True, 'assume_isolated': 'mt',
                                             **({'nspin': 2, 'tot_magnetization': SPIN[name]} if name in SPIN else {})},
                                  'electrons': {'conv_thr': 1e-10, 'mixing_beta': 0.5}})
    v = Vibrations(a, name=wd + '/vib', delta=0.01, nfree=2)
    v.run()
    e = v.get_energies()
    v.summary(log=wd + '/summary.txt')
    out[name] = [complex(x).real if abs(complex(x).imag) < 1e-12 else -abs(complex(x).imag) for x in e]
    print(name, 'modes (meV):', ' '.join('%.1f' % (1000 * x) for x in out[name]), flush=True)
    json.dump(out, open(JS, 'w'), indent=1)   # save after each molecule (merged)
print('done')
