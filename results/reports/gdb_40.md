# What the network does on gdb_40 (C3H8O)

Written by `python -m probe.run` on 28 December 2026. 12 atoms, 34 electrons, 603 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 144 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.30 mHa, 0.17% of the slope left over, curvature on the 50 softest modes off by 10% and 17%, polarisability 3.27 times the exact one.
- Its own ground state: energy off by +0.28 mHa, density off by 0.18%.
- The fixed table alone gives the value to 0.091 Ha and leaves 12.1% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 57% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 8 to 10 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.30 mHa.
- Slope: 0.17% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 38.6%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 10% and 17% in the two pictures (Thomas-Fermi: 34% and 98%; a featureless constant: 32% and 43%).
- Along single directions inside those modes its curvature is 0.62 to 1.01 times the exact one (median 0.95); 74% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.27 times the exact one (128.4 against 39.3 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.225 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (165.2026 Ha) | off by +0.30 mHa | off by -17.80 Ha |
| Slope | left over in the Euler equation | 0.17% | 38.6% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 10% and 17% | 34% and 98% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.6 | 1.7 | 1.06 |
| 25 | 9.8 | 11.3 | 1.15 |
| 50 | 15.2 | 16.8 | 1.10 |
| 100 | 19.6 | 21.2 | 1.08 |
| 200 | 26.3 | 28.7 | 1.09 |
| 300 | 38.8 | 53.5 | 1.38 |
| all | 39.3 | 128.4 | 3.27 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +0.28 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.062 electrons, 0.18% of the 34 in the molecule.
- The package's optimiser took 242 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.091 Ha and leaves 12.1% of the slope.
- The learned part (18,692,586 trained numbers) adds -90.9 mHa to the value, brings the slope left over down to 0.17%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0912 Ha | off by +0.30 mHa |
| Slope left over | 12.1% | 0.17% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 57% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 13% to 36% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 7% s, 16% p, 31% d, 30% f, 16% g.
- By element: 62% on C, 3% on H, 35% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCHH] | 1 | 57% | 33% | 10% | 7% | 24% | 21% | 15% | 32% |
| C[CHHH] | 1 | 68% | 21% | 11% | 8% | 6% | 10% | 50% | 27% |
| C[CHHO] | 1 | 57% | 36% | 7% | 14% | 16% | 39% | 10% | 20% |
| O[CH] | 1 | 85% | 13% | 2% | 15% | 36% | 35% | 10% | 5% |
| H on C[CCHH] | 2 | 69% | 18% | 13% | 99% | 0% | 1% | 0% | 0% |
| H on C[CHHH] | 3 | 66% | 21% | 13% | 99% | 0% | 1% | 0% | 0% |
| H on C[CHHO] | 2 | 72% | 16% | 12% | 99% | 0% | 1% | 0% | 0% |
| H on O[CH] | 1 | 76% | 12% | 11% | 99% | 1% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 8 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 86% there, where uniform attention would put 15%.
- Per layer, 7 to 7 heads put more than half on atoms that are not bonded, where uniform attention would put 76%.
- Between the Kohn-Sham density and the starting guess (a density 8.7% away) an attention weight changes by 0.003 to 0.013 on average, where a weight is 0.08 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.08 | 0.15 | 0.76 |  |  |  |
| Layer 1 | 0.22 | 0.42 | 0.35 | 10 | 7 | 15 |
| Layer 2 | 0.26 | 0.44 | 0.30 | 9 | 7 | 16 |
| Layer 3 | 0.28 | 0.42 | 0.31 | 8 | 7 | 17 |
| Layer 4 | 0.29 | 0.40 | 0.30 | 10 | 7 | 15 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
