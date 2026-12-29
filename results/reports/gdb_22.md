# What the network does on gdb_22 (C3H8O)

Written by `python -m probe.run` on 28 December 2026. 12 atoms, 34 electrons, 603 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 165 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by -0.01 mHa, 0.24% of the slope left over, curvature on the 50 softest modes off by 9% and 12%, polarisability 3.16 times the exact one.
- Its own ground state: energy off by -0.06 mHa, density off by 0.22%.
- The fixed table alone gives the value to 0.098 Ha and leaves 14.2% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 68% to 83% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 7 to 10 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -0.01 mHa.
- Slope: 0.24% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 38.5%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 9% and 12% in the two pictures (Thomas-Fermi: 34% and 98%; a featureless constant: 32% and 43%).
- Along single directions inside those modes its curvature is 0.71 to 1.00 times the exact one (median 0.95); 73% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.16 times the exact one (124.4 against 39.3 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.218 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (165.2161 Ha) | off by -0.01 mHa | off by -17.80 Ha |
| Slope | left over in the Euler equation | 0.24% | 38.5% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 9% and 12% | 34% and 98% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.6 | 1.6 | 1.04 |
| 25 | 9.7 | 10.8 | 1.11 |
| 50 | 15.0 | 16.3 | 1.08 |
| 100 | 19.5 | 20.8 | 1.07 |
| 200 | 26.5 | 28.8 | 1.09 |
| 300 | 39.0 | 54.8 | 1.40 |
| all | 39.3 | 124.4 | 3.16 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.06 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.074 electrons, 0.22% of the 34 in the molecule.
- The package's optimiser took 230 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.098 Ha and leaves 14.2% of the slope.
- The learned part (18,692,586 trained numbers) adds +97.8 mHa to the value, brings the slope left over down to 0.24%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by -0.0978 Ha | off by -0.01 mHa |
| Slope left over | 14.2% | 0.24% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 68% to 83% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 15% to 22% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 6% s, 11% p, 26% d, 39% f, 17% g.
- By element: 72% on C, 3% on H, 25% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCHO] | 1 | 77% | 21% | 2% | 12% | 10% | 31% | 24% | 23% |
| C[CHHH] | 2 | 69% | 21% | 10% | 7% | 8% | 11% | 48% | 25% |
| O[CH] | 1 | 83% | 15% | 2% | 14% | 36% | 35% | 11% | 5% |
| H on C[CCHO] | 1 | 76% | 13% | 11% | 99% | 0% | 1% | 0% | 0% |
| H on C[CHHH] | 6 | 65% | 21% | 14% | 98% | 0% | 1% | 0% | 0% |
| H on O[CH] | 1 | 77% | 12% | 11% | 99% | 1% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 7 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 83% there, where uniform attention would put 15%.
- Per layer, 6 to 7 heads put more than half on atoms that are not bonded, where uniform attention would put 76%.
- Between the Kohn-Sham density and the starting guess (a density 8.7% away) an attention weight changes by 0.004 to 0.013 on average, where a weight is 0.08 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.08 | 0.15 | 0.76 |  |  |  |
| Layer 1 | 0.23 | 0.42 | 0.36 | 10 | 7 | 15 |
| Layer 2 | 0.26 | 0.43 | 0.31 | 9 | 6 | 17 |
| Layer 3 | 0.27 | 0.42 | 0.31 | 8 | 7 | 17 |
| Layer 4 | 0.29 | 0.39 | 0.32 | 7 | 7 | 18 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
