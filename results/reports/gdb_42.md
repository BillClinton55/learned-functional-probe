# What the network does on gdb_42 (C2H6O2)

Written by `python -m probe.run` on 28 December 2026. 10 atoms, 34 electrons, 570 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 131 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +1.06 mHa, 0.25% of the slope left over, curvature on the 50 softest modes off by 6% and 4%, polarisability 3.33 times the exact one.
- Its own ground state: energy off by +0.97 mHa, density off by 0.29%.
- The fixed table alone gives the value to 0.103 Ha and leaves 11.2% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 52% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 12 to 12 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +1.06 mHa.
- Slope: 0.25% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.9%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 6% and 4% in the two pictures (Thomas-Fermi: 39% and 91%; a featureless constant: 39% and 46%).
- Along single directions inside those modes its curvature is 0.90 to 1.08 times the exact one (median 0.97); 2% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.33 times the exact one (104.6 against 31.4 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.217 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (198.5501 Ha) | off by +1.06 mHa | off by -21.08 Ha |
| Slope | left over in the Euler equation | 0.25% | 37.9% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 6% and 4% | 39% and 91% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.5 | 1.5 | 1.01 |
| 25 | 7.0 | 6.9 | 0.99 |
| 50 | 11.5 | 11.5 | 1.00 |
| 100 | 16.4 | 16.6 | 1.01 |
| 200 | 22.4 | 24.3 | 1.08 |
| 300 | 31.2 | 51.0 | 1.63 |
| all | 31.4 | 104.6 | 3.33 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +0.97 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.100 electrons, 0.29% of the 34 in the molecule.
- The package's optimiser took 256 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.103 Ha and leaves 11.2% of the slope.
- The learned part (18,692,586 trained numbers) adds +104.3 mHa to the value, brings the slope left over down to 0.25%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by -0.1032 Ha | off by +1.06 mHa |
| Slope left over | 11.2% | 0.25% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 52% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 12% to 36% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 10% s, 18% p, 45% d, 18% f, 9% g.
- By element: 35% on C, 5% on H, 59% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHO] | 2 | 52% | 36% | 11% | 16% | 19% | 30% | 14% | 22% |
| O[CH] | 2 | 85% | 12% | 2% | 16% | 23% | 47% | 10% | 4% |
| H on C[CHHO] | 4 | 69% | 15% | 16% | 98% | 1% | 1% | 0% | 0% |
| H on O[CH] | 2 | 73% | 15% | 12% | 98% | 1% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 12 to 12 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 85% there, where uniform attention would put 18%.
- Per layer, 6 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 72%.
- Between the Kohn-Sham density and the starting guess (a density 8.5% away) an attention weight changes by 0.004 to 0.018 on average, where a weight is 0.10 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.10 | 0.18 | 0.72 |  |  |  |
| Layer 1 | 0.25 | 0.43 | 0.33 | 12 | 6 | 14 |
| Layer 2 | 0.29 | 0.44 | 0.28 | 12 | 6 | 14 |
| Layer 3 | 0.29 | 0.44 | 0.27 | 12 | 6 | 14 |
| Layer 4 | 0.33 | 0.42 | 0.26 | 12 | 6 | 14 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
