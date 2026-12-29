# What the network does on gdb_11 (C2H4O)

Written by `python -m probe.run` on 28 December 2026. 7 atoms, 24 electrons, 414 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 80 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.11 mHa, 0.42% of the slope left over, curvature on the 50 softest modes off by 8% and 6%, polarisability 2.95 times the exact one.
- Its own ground state: energy off by -0.00 mHa, density off by 0.39%.
- The fixed table alone gives the value to 0.293 Ha and leaves 10.4% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 45% to 72% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 11 to 12 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.11 mHa.
- Slope: 0.42% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.6%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 8% and 6% in the two pictures (Thomas-Fermi: 47% and 98%; a featureless constant: 42% and 57%).
- Along single directions inside those modes its curvature is 0.85 to 1.08 times the exact one (median 0.94); 33% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 2.95 times the exact one (74.8 against 25.4 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.225 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (131.9857 Ha) | off by +0.11 mHa | off by -14.16 Ha |
| Slope | left over in the Euler equation | 0.42% | 37.6% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 8% and 6% | 47% and 98% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.9 | 2.0 | 1.00 |
| 25 | 7.7 | 7.9 | 1.03 |
| 50 | 11.5 | 11.8 | 1.03 |
| 100 | 16.2 | 17.0 | 1.05 |
| 200 | 25.2 | 36.2 | 1.44 |
| 300 | 25.4 | 62.9 | 2.48 |
| all | 25.4 | 74.8 | 2.95 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.00 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.093 electrons, 0.39% of the 24 in the molecule.
- The package's optimiser took 298 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.293 Ha and leaves 10.4% of the slope.
- The learned part (18,692,586 trained numbers) adds -292.7 mHa to the value, brings the slope left over down to 0.42%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.2928 Ha | off by +0.11 mHa |
| Slope left over | 10.4% | 0.42% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 45% to 72% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 23% to 35% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 11% s, 21% p, 34% d, 26% f, 8% g.
- By element: 64% on C, 8% on H, 28% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHH] | 1 | 45% | 35% | 20% | 18% | 13% | 27% | 16% | 26% |
| C[CHO] | 1 | 72% | 23% | 5% | 18% | 13% | 27% | 31% | 12% |
| O[C] | 1 | 61% | 34% | 5% | 11% | 28% | 53% | 3% | 4% |
| H on C[CHHH] | 3 | 61% | 19% | 20% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHO] | 1 | 62% | 20% | 18% | 99% | 0% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 11 to 12 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 85% there, where uniform attention would put 24%.
- Per layer, 5 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 61%.
- Between the Kohn-Sham density and the starting guess (a density 8.4% away) an attention weight changes by 0.006 to 0.024 on average, where a weight is 0.14 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.14 | 0.24 | 0.61 |  |  |  |
| Layer 1 | 0.25 | 0.46 | 0.29 | 12 | 6 | 14 |
| Layer 2 | 0.29 | 0.45 | 0.26 | 11 | 6 | 15 |
| Layer 3 | 0.29 | 0.45 | 0.26 | 11 | 6 | 15 |
| Layer 4 | 0.33 | 0.42 | 0.25 | 11 | 5 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
