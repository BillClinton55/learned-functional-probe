# What the network does on gdb_41 (C3H8O)

Written by `python -m probe.run` on 28 December 2026. 12 atoms, 34 electrons, 603 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 158 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a validation molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.27 mHa, 0.18% of the slope left over, curvature on the 50 softest modes off by 15% and 29%, polarisability 3.34 times the exact one.
- Its own ground state: energy off by +0.24 mHa, density off by 0.17%.
- The fixed table alone gives the value to 0.248 Ha and leaves 12.5% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 61% to 77% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 6 to 10 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a validation molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.27 mHa.
- Slope: 0.18% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 38.3%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 15% and 29% in the two pictures (Thomas-Fermi: 34% and 97%; a featureless constant: 32% and 44%).
- Along single directions inside those modes its curvature is 0.48 to 1.00 times the exact one (median 0.93); 73% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.34 times the exact one (135.5 against 40.6 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.192 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (165.2090 Ha) | off by +0.27 mHa | off by -17.85 Ha |
| Slope | left over in the Euler equation | 0.18% | 38.3% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 15% and 29% | 34% and 97% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.0 | 1.0 | 1.08 |
| 25 | 9.5 | 11.7 | 1.24 |
| 50 | 15.4 | 18.0 | 1.16 |
| 100 | 19.9 | 22.6 | 1.13 |
| 200 | 26.2 | 29.4 | 1.12 |
| 300 | 40.0 | 57.2 | 1.43 |
| all | 40.6 | 135.5 | 3.34 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +0.24 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.057 electrons, 0.17% of the 34 in the molecule.
- The package's optimiser took 306 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.248 Ha and leaves 12.5% of the slope.
- The learned part (18,692,586 trained numbers) adds -248.1 mHa to the value, brings the slope left over down to 0.18%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.2484 Ha | off by +0.27 mHa |
| Slope left over | 12.5% | 0.18% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 61% to 77% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 20% to 31% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 8% s, 7% p, 23% d, 44% f, 18% g.
- By element: 83% on C, 2% on H, 14% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHH] | 1 | 69% | 20% | 10% | 7% | 9% | 10% | 50% | 25% |
| C[CHHO] | 1 | 61% | 31% | 7% | 13% | 17% | 39% | 10% | 20% |
| C[HHHO] | 1 | 68% | 22% | 11% | 15% | 9% | 8% | 46% | 21% |
| O[CC] | 1 | 77% | 20% | 2% | 7% | 56% | 20% | 14% | 3% |
| H on C[CHHH] | 3 | 66% | 21% | 13% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHHO] | 2 | 72% | 16% | 12% | 99% | 0% | 1% | 0% | 0% |
| H on C[HHHO] | 3 | 67% | 19% | 13% | 98% | 1% | 2% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 6 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 87% there, where uniform attention would put 15%.
- Per layer, 6 to 9 heads put more than half on atoms that are not bonded, where uniform attention would put 76%.
- Between the Kohn-Sham density and the starting guess (a density 8.5% away) an attention weight changes by 0.004 to 0.012 on average, where a weight is 0.08 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.08 | 0.15 | 0.76 |  |  |  |
| Layer 1 | 0.22 | 0.42 | 0.36 | 10 | 7 | 15 |
| Layer 2 | 0.26 | 0.42 | 0.32 | 6 | 6 | 20 |
| Layer 3 | 0.25 | 0.41 | 0.33 | 6 | 7 | 19 |
| Layer 4 | 0.28 | 0.39 | 0.33 | 7 | 9 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
