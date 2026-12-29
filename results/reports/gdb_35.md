# What the network does on gdb_35 (C3H6O)

Written by `python -m probe.run` on 28 December 2026. 10 atoms, 32 electrons, 563 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 112 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a validation molecule (rebuilt split).
- Against Kohn-Sham: value off by -0.69 mHa, 0.23% of the slope left over, curvature on the 50 softest modes off by 16% and 35%, polarisability 3.06 times the exact one.
- Its own ground state: energy off by -0.72 mHa, density off by 0.22%.
- The fixed table alone gives the value to 0.264 Ha and leaves 11.6% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 53% to 71% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 9 to 13 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a validation molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -0.69 mHa.
- Slope: 0.23% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.9%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 16% and 35% in the two pictures (Thomas-Fermi: 38% and 98%; a featureless constant: 34% and 50%).
- Along single directions inside those modes its curvature is 0.41 to 0.98 times the exact one (median 0.90); 73% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.06 times the exact one (111.6 against 36.4 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.201 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (164.8394 Ha) | off by -0.69 mHa | off by -17.77 Ha |
| Slope | left over in the Euler equation | 0.23% | 37.9% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 16% and 35% | 38% and 98% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.9 | 2.1 | 1.07 |
| 25 | 9.7 | 12.2 | 1.27 |
| 50 | 14.5 | 17.3 | 1.20 |
| 100 | 18.7 | 21.7 | 1.16 |
| 200 | 26.3 | 30.4 | 1.16 |
| 300 | 36.3 | 57.6 | 1.59 |
| all | 36.4 | 111.6 | 3.06 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.72 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.071 electrons, 0.22% of the 32 in the molecule.
- The package's optimiser took 275 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.264 Ha and leaves 11.6% of the slope.
- The learned part (18,692,586 trained numbers) adds -264.2 mHa to the value, brings the slope left over down to 0.23%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.2635 Ha | off by -0.69 mHa |
| Slope left over | 11.6% | 0.23% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 53% to 71% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 18% to 37% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 8% s, 14% p, 25% d, 38% f, 15% g.
- By element: 77% on C, 5% on H, 19% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCHH] | 1 | 53% | 37% | 10% | 9% | 23% | 27% | 13% | 28% |
| C[CHHH] | 1 | 71% | 18% | 11% | 8% | 5% | 10% | 51% | 26% |
| C[CHO] | 1 | 68% | 24% | 8% | 22% | 14% | 27% | 27% | 10% |
| O[C] | 1 | 61% | 33% | 6% | 9% | 28% | 55% | 3% | 4% |
| H on C[CCHH] | 2 | 66% | 18% | 15% | 99% | 0% | 1% | 0% | 0% |
| H on C[CHHH] | 3 | 64% | 22% | 15% | 99% | 1% | 1% | 0% | 0% |
| H on C[CHO] | 1 | 68% | 17% | 15% | 99% | 0% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 9 to 13 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 86% there, where uniform attention would put 18%.
- Per layer, 6 to 7 heads put more than half on atoms that are not bonded, where uniform attention would put 72%.
- Between the Kohn-Sham density and the starting guess (a density 8.5% away) an attention weight changes by 0.004 to 0.017 on average, where a weight is 0.10 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.10 | 0.18 | 0.72 |  |  |  |
| Layer 1 | 0.23 | 0.44 | 0.33 | 13 | 6 | 13 |
| Layer 2 | 0.27 | 0.44 | 0.28 | 11 | 6 | 15 |
| Layer 3 | 0.28 | 0.43 | 0.29 | 9 | 7 | 16 |
| Layer 4 | 0.31 | 0.41 | 0.28 | 11 | 6 | 15 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
