# What the network does on gdb_21 (C4H10)

Written by `python -m probe.run` on 28 December 2026. 14 atoms, 34 electrons, 636 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 176 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by -1.79 mHa, 0.22% of the slope left over, curvature on the 50 softest modes off by 5% and 5%, polarisability 3.04 times the exact one.
- Its own ground state: energy off by -1.84 mHa, density off by 0.19%.
- The fixed table alone gives the value to 0.072 Ha and leaves 14.2% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 70% to 76% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 6 to 10 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -1.79 mHa.
- Slope: 0.22% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 39.2%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 5% and 5% in the two pictures (Thomas-Fermi: 29% and 112%; a featureless constant: 22% and 30%).
- Along single directions inside those modes its curvature is 0.91 to 1.11 times the exact one (median 0.97); 3% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.04 times the exact one (142.8 against 46.9 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.245 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (131.8691 Ha) | off by -1.79 mHa | off by -14.53 Ha |
| Slope | left over in the Euler equation | 0.22% | 39.2% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 5% and 5% | 29% and 112% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 7.1 | 6.8 | 0.96 |
| 25 | 12.6 | 12.2 | 0.97 |
| 50 | 18.6 | 18.5 | 0.99 |
| 100 | 22.5 | 22.3 | 0.99 |
| 200 | 30.1 | 31.4 | 1.04 |
| 300 | 46.4 | 61.7 | 1.33 |
| all | 46.9 | 142.8 | 3.04 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -1.84 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.066 electrons, 0.19% of the 34 in the molecule.
- The package's optimiser took 220 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.072 Ha and leaves 14.2% of the slope.
- The learned part (18,692,586 trained numbers) adds -74.1 mHa to the value, brings the slope left over down to 0.22%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0723 Ha | off by -1.79 mHa |
| Slope left over | 14.2% | 0.22% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 70% to 76% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 21% to 22% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 5% s, 1% p, 15% d, 53% f, 26% g.
- By element: 99% on C, 1% on H.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCCH] | 1 | 76% | 22% | 2% | 6% | 10% | 33% | 19% | 32% |
| C[CHHH] | 3 | 70% | 22% | 8% | 8% | 6% | 10% | 50% | 26% |
| H on C[CCCH] | 1 | 75% | 15% | 9% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHHH] | 9 | 67% | 21% | 12% | 99% | 0% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 6 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 93% there, where uniform attention would put 13%.
- Per layer, 8 to 10 heads put more than half on atoms that are not bonded, where uniform attention would put 80%.
- Between the Kohn-Sham density and the starting guess (a density 8.9% away) an attention weight changes by 0.003 to 0.010 on average, where a weight is 0.07 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.07 | 0.13 | 0.80 |  |  |  |
| Layer 1 | 0.21 | 0.42 | 0.37 | 10 | 8 | 14 |
| Layer 2 | 0.25 | 0.42 | 0.33 | 8 | 8 | 16 |
| Layer 3 | 0.25 | 0.41 | 0.34 | 8 | 8 | 16 |
| Layer 4 | 0.27 | 0.37 | 0.36 | 6 | 10 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
