# What the network does on gdb_17 (C2H4O)

Written by `python -m probe.run` on 28 December 2026. 7 atoms, 24 electrons, 414 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 61 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.03 mHa, 0.34% of the slope left over, curvature on the 50 softest modes off by 12% and 41%, polarisability 3.00 times the exact one.
- Its own ground state: energy off by -0.04 mHa, density off by 0.30%.
- The fixed table alone gives the value to 0.094 Ha and leaves 15.5% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 72% to 84% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 11 to 15 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.03 mHa.
- Slope: 0.34% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.6%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 12% and 41% in the two pictures (Thomas-Fermi: 45% and 94%; a featureless constant: 42% and 54%).
- Along single directions inside those modes its curvature is 0.32 to 1.02 times the exact one (median 0.94); 73% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.00 times the exact one (72.9 against 24.3 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.211 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (131.9236 Ha) | off by +0.03 mHa | off by -14.19 Ha |
| Slope | left over in the Euler equation | 0.34% | 37.6% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 12% and 41% | 45% and 94% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 2.1 | 2.2 | 1.05 |
| 25 | 8.5 | 11.2 | 1.32 |
| 50 | 11.7 | 13.9 | 1.19 |
| 100 | 14.5 | 17.0 | 1.17 |
| 200 | 24.1 | 32.6 | 1.35 |
| 300 | 24.3 | 56.5 | 2.33 |
| all | 24.3 | 72.9 | 3.00 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.04 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.072 electrons, 0.30% of the 24 in the molecule.
- The package's optimiser took 230 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.094 Ha and leaves 15.5% of the slope.
- The learned part (18,692,586 trained numbers) adds -94.2 mHa to the value, brings the slope left over down to 0.34%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0942 Ha | off by +0.03 mHa |
| Slope left over | 15.5% | 0.34% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 72% to 84% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 14% to 27% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 6% s, 6% p, 39% d, 43% f, 6% g.
- By element: 87% on C, 3% on H, 11% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHO] | 2 | 84% | 14% | 2% | 6% | 15% | 22% | 45% | 12% |
| O[CC] | 1 | 72% | 27% | 1% | 11% | 13% | 49% | 24% | 4% |
| H on C[CHHO] | 4 | 57% | 27% | 16% | 99% | 1% | 0% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 11 to 15 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 80% there, where uniform attention would put 29%.
- Per layer, 4 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 57%.
- Between the Kohn-Sham density and the starting guess (a density 7.9% away) an attention weight changes by 0.006 to 0.018 on average, where a weight is 0.14 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.14 | 0.29 | 0.57 |  |  |  |
| Layer 1 | 0.26 | 0.48 | 0.26 | 12 | 6 | 14 |
| Layer 2 | 0.29 | 0.47 | 0.23 | 15 | 5 | 12 |
| Layer 3 | 0.30 | 0.46 | 0.24 | 11 | 6 | 15 |
| Layer 4 | 0.34 | 0.44 | 0.22 | 11 | 4 | 17 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
