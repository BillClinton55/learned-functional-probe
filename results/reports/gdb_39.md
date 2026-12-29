# What the network does on gdb_39 (C4H10)

Written by `python -m probe.run` on 28 December 2026. 14 atoms, 34 electrons, 636 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 174 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by -0.35 mHa, 0.16% of the slope left over, curvature on the 50 softest modes off by 7% and 8%, polarisability 3.15 times the exact one.
- Its own ground state: energy off by -0.36 mHa, density off by 0.16%.
- The fixed table alone gives the value to 0.281 Ha and leaves 11.9% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 55% to 70% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 8 to 10 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -0.35 mHa.
- Slope: 0.16% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 39.2%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 7% and 8% in the two pictures (Thomas-Fermi: 29% and 112%; a featureless constant: 22% and 30%).
- Along single directions inside those modes its curvature is 0.93 to 1.25 times the exact one (median 0.99); 2% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.15 times the exact one (148.6 against 47.2 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.246 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (131.8629 Ha) | off by -0.35 mHa | off by -14.53 Ha |
| Slope | left over in the Euler equation | 0.16% | 39.2% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 7% and 8% | 29% and 112% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 6.9 | 6.2 | 0.90 |
| 25 | 12.4 | 11.4 | 0.92 |
| 50 | 18.7 | 18.0 | 0.96 |
| 100 | 22.5 | 21.7 | 0.97 |
| 200 | 29.8 | 30.4 | 1.02 |
| 300 | 46.2 | 59.9 | 1.30 |
| all | 47.2 | 148.6 | 3.15 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.36 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.055 electrons, 0.16% of the 34 in the molecule.
- The package's optimiser took 203 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.281 Ha and leaves 11.9% of the slope.
- The learned part (18,692,586 trained numbers) adds -281.4 mHa to the value, brings the slope left over down to 0.16%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.2810 Ha | off by -0.35 mHa |
| Slope left over | 11.9% | 0.16% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 55% to 70% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 21% to 37% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 6% s, 1% p, 15% d, 50% f, 27% g.
- By element: 99% on C, 1% on H.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCHH] | 2 | 55% | 37% | 8% | 7% | 12% | 33% | 12% | 35% |
| C[CHHH] | 2 | 70% | 21% | 9% | 8% | 6% | 10% | 49% | 27% |
| H on C[CCHH] | 4 | 72% | 17% | 11% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHHH] | 6 | 68% | 21% | 12% | 98% | 0% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 8 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 93% there, where uniform attention would put 13%.
- Per layer, 7 to 10 heads put more than half on atoms that are not bonded, where uniform attention would put 80%.
- Between the Kohn-Sham density and the starting guess (a density 8.9% away) an attention weight changes by 0.003 to 0.009 on average, where a weight is 0.07 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.07 | 0.13 | 0.80 |  |  |  |
| Layer 1 | 0.20 | 0.43 | 0.37 | 10 | 8 | 14 |
| Layer 2 | 0.25 | 0.42 | 0.33 | 8 | 8 | 16 |
| Layer 3 | 0.25 | 0.41 | 0.33 | 9 | 7 | 16 |
| Layer 4 | 0.27 | 0.39 | 0.34 | 8 | 10 | 14 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
