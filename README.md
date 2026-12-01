# HF etching of TiO₂ with Quantum ESPRESSO

This repo reproduces the reaction energetics of thermal HF etching of TiO₂ from
Kondati Natarajan *et al.* (2021) using Quantum ESPRESSO 7.2 (PBE). It also contains
a small TiO₂ vs Al₂O₃ etching-selectivity demonstration that uses the same method.

## Headline: agreement with the paper

Reaction energies ΔE (eV per TiO₂). CVE means the product leaves as a volatile gas;
SL means it stays bound to the surface (self-limiting).

| Reaction | Paper | This work |
|---|---|---|
| CVE1  TiO₂ + 4HF → TiF₄(g) + 2H₂O | −1.4 | −1.55 |
| CVE2  TiO₂ + 2HF → TiOF₂(g) + H₂O | +2.0 | +1.82 |
| CVE3  TiO₂ + 3HF → TiF₃(g) + 1.5H₂O + ¼O₂ | +2.1 | +2.14 |
| SL1  fully fluorinated TiO₂(110) surface | −2.5 | −2.30 |
| SL2  partly fluorinated TiO₂(110) surface | −1.3 | −1.46 |

- **Only TiF₄ formation leads to etching.** The TiOF₂ and TiF₃ routes are uphill in
  both the paper and this work.
- **Entropy drives ΔG.** TΔS of CVE1 at 1000 K is −0.86 eV here and −0.73 eV in the
  paper. This term needs the DFPT phonons of bulk TiO₂.
- **Same process regions.** Surface fluorination wins at low temperature and etching
  wins at high temperature. The onset does not depend on p(HF).
- **Ti–F stretch.** The computed value is 770 cm⁻¹; FTIR gives 777 cm⁻¹.

The paper's figures are reproduced in `figs/paper_fig3_decomposition.png` through
`figs/paper_fig6_maps.png`.

## Known differences

- **Etch onset.** The crossover between CVE1 and SL1 is at 249 K here and 360 K in the
  paper. A difference of 0.1–0.2 eV in the surface energies moves it by about 100 K.
- **SL3** (TiF₃ bound to the surface) is −0.72 eV here and −0.4 eV in the paper. Ti³⁺
  is delocalised because no +U is used.
- **Thinner slab.** The slab has 4 trilayers, (1×2), 48 atoms. The paper uses
  5 trilayers.
- **Slab vibrations.** Surface atoms have no vibrational correction.
- **Soft mode in rutile.** About 4 % of the rutile phonon DOS is imaginary in PBE. It is
  dropped and the rest of the DOS is renormalised.
- **Activation energy.** The 42 kJ/mol value in the paper is experimental. It is not
  computed here, because that would need NEB.

## Method

- **DFT settings.** PBE with pslibrary 1.0.0 ultrasoft potentials (Ti spn, Al, F, O, H),
  ecutwfc 55 Ry and ecutrho 580 Ry. Molecules sit in a 14 Å box with Martyna–Tuckerman
  isolation.
- **Gases.** Ideal-gas rigid-rotor harmonic-oscillator free energies from ASE
  `IdealGasThermo`. Vibrations come from ASE finite differences; TiF₃ (S = ½) and
  O₂ (S = 1) are spin-polarised.
- **Bulk solids.** Total energy plus harmonic F_vib(T), computed with the DFPT chain
  `ph.x` → `q2r.x` → `matdyn.x` DOS.
- **Slabs.** TiO₂(110) with the bottom two trilayers fixed and a dipole correction.
  SL1 replaces both bridging O with F and adds 2 terminal F. SL2 has 1 bridging F and
  1 terminal F. SL3 has 2 bridging F and 1 terminal F.
- **Conditions.** p(HF) is 0.2 Torr and the products are at 0.01 Torr. Energies are per
  TiO₂ unit.

## Workflow

| Step | Script | Output |
|---|---|---|
| 1. Molecules and bulk relax | `build_inputs.py`, `run_stage1.sh` | `mol/`, `bulk/` |
| 2. Molecular vibrations | `vib_mols.py`, `run_stage2.sh` | `vib/vib_energies_eV.json` |
| 3. TiOF₂, TiF₃, O₂ and slabs | `build_stage3.py`, `run_stage3.sh`, `run_stage3c.sh` | `mol/`, `slab/` |
| 4. Bulk phonons | `build_phon.py`, `run_stage3b.sh` | `phon/*/*.dos` |
| 5. Free energies | `phonon_thermo.py`, `free_energy_ti.py`, `decompose.py` | `dG_TiO2_all.json`, `dG_map_TiO2.npz`, `decompose_CVE1.json` |
| 6. Figures | `plot_paper.py` | `figs/paper_fig*.png` |
| Selectivity demo | `free_energy.py`, `plot_results.py` | `dG_vs_T.json`, `figs/dG_*.png` |

### Running it

- **Requirements.** Python with ASE, numpy and matplotlib, plus a QE 7.2 build with
  `pw.x`, `ph.x`, `q2r.x` and `matdyn.x`.
- **Hard-coded paths.** The scripts point at the original machine (`ROOT`,
  `pseudo_dir`, the QE `bin/`). Edit those lines before running.
- **Missing files.** The pseudopotential files are not included; get them from
  pslibrary. Wavefunction scratch directories (`tmp*`) are not included either.
- **Rebuilding the results.** The `.out` files are included, so steps 5–6 rerun from
  them without any DFT.
- **Phonons switch.** `PHON=0` disables the solid phonons. Note that
  `free_energy_ti.py` then overwrites `dG_TiO2_all.json`.

## Reference

T. Kondati Natarajan *et al.*, thermodynamic study of HF thermal etching of TiO₂ (2021).
