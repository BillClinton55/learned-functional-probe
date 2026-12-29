# What did a learned density functional learn?

[![tests](https://github.com/BillClinton55/learned-functional-probe/actions/workflows/tests.yml/badge.svg)](https://github.com/BillClinton55/learned-functional-probe/actions/workflows/tests.yml)

Kohn-Sham density functional theory gets the kinetic energy of the electrons from orbitals, and that is what makes it
expensive for large systems. Orbital-free theory would write that energy directly in terms of the electron density, but
no formula is known that is accurate for molecules. [STRUCTURES25](https://doi.org/10.1021/jacs.5c06219) (Remme et al.,
*JACS* 2025) puts a neural network in its place, and for small organic molecules its energies agree with Kohn-Sham
theory to about 1 millihartree.

This repository takes the released network and asks **which function it learned**: how its value, slope, curvature and
third derivative compare with the exact ones, how it responds to an electric field, and which part of the network
supplies what. The exact values come from Kohn-Sham calculations with the same functional and basis the network was
trained on.

**In short:** the network is accurate for what it was trained on, energies and slopes near the ground state. Its
curvature is only roughly right, so its molecules respond to an electric field about three times too strongly.

This is an independent project. It is not affiliated with the authors of STRUCTURES25.

## Findings

Measured on 33 small molecules from the QM9 set. Of the 21 from the start of that set, 18 were training molecules of the
network; the 12 held-out ones are all test molecules, by a
[reconstruction](docs/methods.md#which-molecules-the-network-has-seen) of the authors' split. Both groups give the same
picture. [`docs/methods.md`](docs/methods.md) defines every quantity.

1. **Where it was trained, it is accurate.** At the Kohn-Sham density the exact slope is known from the Euler equation,
   and the network misses it by 0.15% to 0.68%. The energy of its own ground state is off by 0.88 mHa on average (the
   authors report 0.64 mHa on their test set).
2. **Its curvature is only roughly right, and only for soft changes of the density.** On the 50 softest modes, the
   density changes that cost the least kinetic energy, the kinetic curvature is off by 3% to 18% (Thomas-Fermi theory, a
   formula without orbitals: 29% to 50%). Along its weakest direction inside those modes the network has 0.27 to 0.95 of
   the exact curvature, depending on the molecule. Towards stiffer modes the agreement fades, in the same way in smaller
   and larger molecules: network / exact is 0.95 for modes with an exact curvature below 10 atomic units, 0.83 from 10
   to 100, 0.19 from 100 to 1000 and 0.004 above (medians).
3. **So it responds far too strongly to an electric field.** Its polarisability is 2.3 to 3.4 times the Kohn-Sham one
   for all 33 molecules. The excess comes from the stiffer modes: when only the 100 softest modes may move, it is 0.94
   to 1.24 times the exact one. The small basis set is not the explanation: the network gives 94.7 a.u. for ethanol,
   against 28.4 from Kohn-Sham in the training basis and 35.5 in the much larger aug-cc-pVTZ basis.
4. **Its third derivative is wrong.** Along the density change caused by a small potential on one atom it is -24 to +8
   times the exact value in seven molecules.
5. **It is not a functional of the density alone.** Take a density with nothing on the basis functions of one hydrogen
   of ethanol. Moving that hydrogen by 0.05 bohr leaves the density exactly as it was, yet the network's T_s + E_xc
   changes by up to 9.3 mHa. This is by design: the network is told where the atoms are.

None of this contradicts what the authors claim. They report ground-state energies and densities of equilibrium organic
molecules, and their paper names the limits of that scope. The network was trained on energies and slopes, at Kohn-Sham
densities of randomly perturbed potentials. Curvatures and responses were never a training target.
A [later paper](https://arxiv.org/abs/2604.20458) by two of the authors defines functionals only by where the density
optimisation ends, not by fidelity to the physical functional.

![Stiffness of the density modes of ethanol: exact, network and Thomas-Fermi](figures/curvature.png)

![Polarisability of the network relative to Kohn-Sham for every molecule](figures/polarisability.png)

| Median (lowest to highest) | Start of QM9 (21) | Held-out test molecules (12) |
| --- | --- | --- |
| Energy error at the network's own ground state (mHa) | -0.06 (-1.97 to +4.64) | +0.29 (-0.32 to +6.82) |
| Density error there | 0.28% (0.16% to 0.39%) | 0.19% (0.14% to 0.47%) |
| Slope left over | 0.27% (0.16% to 0.54%) | 0.19% (0.15% to 0.68%) |
| Curvature error on the 50 softest modes | 10% (4% to 18%) | 7% (3% to 14%) |
| The same for the inverse matrices (softness) | 13% (4% to 64%) | 7% (3% to 81%) |
| Polarisability, network / Kohn-Sham | 3.11 (2.65 to 3.36) | 3.11 (2.33 to 3.41) |

The numbers for every molecule are in [`results/summary.md`](results/summary.md).

### Inside the network

- **A fixed table does much of the work.** By the authors' design the output is the sum of a table of 483 numbers
  computed from the training data, and a learned sum over atoms with 18.7 million trained numbers. The table alone
  leaves 12.7% of the slope on average (Thomas-Fermi: 38%), the whole network 0.27%. The table is linear in the density,
  so all of the curvature is learned.
- **Atoms influence each other only through attention.** If every attention head is made to look only at its own atom,
  the part of the network's Hessian that couples different atoms vanishes, and 12.5% to 13.0% of the slope is left over
  in three molecules, against 12.9% to 13.1% with the table alone.
- **A simple list of atom types cannot replace the learned part.** Replacing it by the average over atoms with the same
  element and the same bonded neighbours in the other molecules leaves 8.4% of the slope. For all four molecules with a
  three-membered ring this is worse than the table alone.

![Slope left over for a formula, the fixed table, a library of atoms and the network](figures/slope.png)

### Two practical notes for users of the package

- **Molecules with fewer than three heavy atoms have no well-defined answer.** The package places dummy atoms at random
  positions to define the frames of their atoms, so the result depends on the random seed: four set-ups of ammonia gave
  energy errors from +74 to +85 mHa.
- **Third derivatives need care.** In PyTorch 2.4.1 on the CPU, three nested backward passes through the built-in layer
  norm, which the network uses, return a wrong value: off by 5% in a minimal test and by 0.3% and 0.8% for the whole
  network along two directions. Finite differences of Hessian-vector products avoid this.

## The tool

`probe` runs the same battery of tests on a small neutral molecule of H, C, N, O and F and writes a readable report, for
example [ethanol](results/reports/gdb_14.md):

```bash
python -m probe.run gdb_14             # one molecule: eight tests, one report
python -m probe.run --quick my.xyz     # your own geometry, without the two slow tests
python -m probe.library                # can the learned part be written down as a library of atoms?
python -m probe.collect                # one table over the 33 molecules used here
```

| Test | Question |
| --- | --- |
| checks | Is the network a well-defined function for this molecule? Was it a training molecule? |
| agreement | How right are value, slope, curvature and the response to a field? |
| solution | How far is the network's own ground state from the Kohn-Sham one? |
| parts | What does the authors' fixed table supply, and what do the trained numbers add? |
| responds_to | Which change of the density raises each atom's learned output fastest? |
| wiring | Where do the attention heads look? |
| switch_off | What breaks when attention heads are switched off? |
| descent | How far does a parabola describe the network's descent to its ground state? |

The tests talk to three objects in [`probe/adapters.py`](probe/adapters.py): the case, the exact reference and the
network. Another model that replaces a solver would need its own three. That has not been tried.

## How the statements were checked

[`validation/`](validation/) holds eight scripts, one per claim. Each says how the right answer is known, gets it in
more than one way where that is possible, and states its pass marks. For the polarisability, for example, three routes
agree: linear response, direct minimisation of the network's energy in a field, and the authors' own optimiser.
[`studies/`](studies/) holds three side questions: what the random frames do to the smallest molecules, how much of the
polarisability gap the basis set explains, and whether the network's energy has a second minimum.
[`docs/pitfalls.md`](docs/pitfalls.md) lists the wrong turns. A [test](tests/test_readme_numbers.py) that runs on every
push rebuilds the numbers quoted above from [`results/`](results/) and fails if one of them differs.

The results were computed on a laptop. A second [workflow](.github/workflows/reproduce.yml), started by hand, installs
everything on a clean GitHub machine, recomputes one molecule and compares. For formamide (`gdb_12`) the seven compared
numbers were the same to six digits.

## Limits

- One released checkpoint (`trained-on-qm9`), one functional (PBE), one orbital basis and one density basis.
- Small molecules of H, C, N and O: 3 to 6 heavy atoms, at most 16 atoms in all. None contains fluorine, the fifth
  element the network knows.
- "Exact" means Kohn-Sham PBE/6-31G(2df,p) in the network's own density basis, not the exact many-electron answer. For
  the stiffest modes the exact curvature is largely a property of the finite basis sets.
- Which molecules the network was trained on is a reconstruction from the authors' published code, not read from their
  split file.
- Switching attention heads off takes the network outside anything it was trained on. It shows that a piece is used, not
  what it computes.
- The results have not been peer reviewed.

## Install and reproduce

Python 3.11 on Linux (or WSL), no GPU needed. `mldft` is the authors' package. Its set-up command asks for two folders
and then offers to download the two released checkpoints; only the QM9 one is used here.

```bash
pip install -r requirements.txt
mldft_setup
python -m probe.run --set all --quick && python -m probe.run gdb_12 gdb_14 gdb_15
python -m probe.library && python -m probe.collect
bash validation/run_all.sh
python -m studies.extra_minima && python -m studies.small_molecules && python -m studies.polarisability_basis
python figures/make_figures.py
python -m unittest
```

`studies.small_molecules` and molecules outside [`geometries/`](geometries/) also need the QM9 geometry file; see
[`probe/paths.py`](probe/paths.py). The whole set takes several hours on a laptop.

## How this was made

The questions and the direction of this project are mine. The code, the calculations and this text were produced with an
AI assistant (Claude, by Anthropic).

## References

- R. Remme et al., *Stable and Accurate Orbital-Free Density Functional Theory Powered by Machine Learning*, J. Am.
  Chem. Soc. **147**, 28851 (2025), [doi:10.1021/jacs.5c06219](https://doi.org/10.1021/jacs.5c06219),
  [arXiv:2503.00443](https://arxiv.org/abs/2503.00443). Code:
  [sciai-lab/structures25](https://github.com/sciai-lab/structures25) (LGPL-3.0);
  [checkpoints](https://huggingface.co/sciai-lab/structures25) on Hugging Face (CC0).
- R. Remme, F. A. Hamprecht, *Surrogate Functionals for Machine-Learned Orbital-Free Density Functional Theory* (2026),
  [arXiv:2604.20458](https://arxiv.org/abs/2604.20458). The later paper mentioned above.
- H. Zhang et al., *Overcoming the barrier of orbital-free density functional theory for molecular systems using deep
  learning*, Nat. Comput. Sci. **4**, 210 (2024),
  [doi:10.1038/s43588-024-00605-8](https://doi.org/10.1038/s43588-024-00605-8). The network's atomic reference table
  goes back to this model.
- R. Ramakrishnan, P. O. Dral, M. Rupp, O. A. von Lilienfeld, *Quantum chemistry structures and properties of 134 kilo
  molecules*, Sci. Data **1**, 140022 (2014), [doi:10.1038/sdata.2014.22](https://doi.org/10.1038/sdata.2014.22). Source
  of the geometries (CC0).
- Q. Sun et al., *Recent developments in the PySCF program package*, J. Chem. Phys. **153**, 024109 (2020),
  [doi:10.1063/5.0006074](https://doi.org/10.1063/5.0006074).

The code in this repository is released under the [MIT licence](LICENSE).
