# What the network does on gdb_19 (C2H5NO)

Written by `python -m probe.run` on 28 December 2026. 9 atoms, 32 electrons, 550 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 128 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by -1.05 mHa, 0.27% of the slope left over, curvature on the 50 softest modes off by 14% and 23%, polarisability 3.15 times the exact one.
- Its own ground state: energy off by -1.10 mHa, density off by 0.29%.
- The fixed table alone gives the value to 0.031 Ha and leaves 13.5% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 50% to 88% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 10 to 11 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -1.05 mHa.
- Slope: 0.27% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.7%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 14% and 23% in the two pictures (Thomas-Fermi: 40% and 97%; a featureless constant: 37% and 48%).
- Along single directions inside those modes its curvature is 0.48 to 1.00 times the exact one (median 0.92); 74% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.15 times the exact one (101.6 against 32.2 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.200 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (179.6756 Ha) | off by -1.05 mHa | off by -19.18 Ha |
| Slope | left over in the Euler equation | 0.27% | 37.7% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 14% and 23% | 40% and 97% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 2.3 | 2.5 | 1.06 |
| 25 | 8.1 | 9.4 | 1.16 |
| 50 | 11.7 | 13.3 | 1.14 |
| 100 | 17.2 | 19.2 | 1.11 |
| 200 | 23.6 | 26.4 | 1.12 |
| 300 | 32.1 | 51.0 | 1.59 |
| all | 32.2 | 101.6 | 3.15 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -1.10 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.092 electrons, 0.29% of the 32 in the molecule.
- The package's optimiser took 257 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.031 Ha and leaves 13.5% of the slope.
- The learned part (18,692,586 trained numbers) adds -32.1 mHa to the value, brings the slope left over down to 0.27%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0310 Ha | off by -1.05 mHa |
| Slope left over | 13.5% | 0.27% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 50% to 88% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 11% to 41% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 13% s, 22% p, 27% d, 31% f, 8% g.
- By element: 62% on C, 10% on H, 15% on N, 12% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHH] | 1 | 50% | 32% | 18% | 13% | 11% | 17% | 32% | 27% |
| C[CNO] | 1 | 88% | 11% | 0% | 16% | 3% | 17% | 52% | 12% |
| N[CHH] | 1 | 57% | 35% | 8% | 29% | 28% | 23% | 12% | 8% |
| O[C] | 1 | 52% | 41% | 7% | 12% | 28% | 54% | 3% | 3% |
| H on C[CHHH] | 3 | 61% | 20% | 19% | 98% | 1% | 1% | 0% | 0% |
| H on N[CHH] | 2 | 74% | 11% | 15% | 98% | 1% | 2% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 10 to 11 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 80% there, where uniform attention would put 20%.
- Per layer, 6 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 69%.
- Between the Kohn-Sham density and the starting guess (a density 8.2% away) an attention weight changes by 0.005 to 0.019 on average, where a weight is 0.11 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.11 | 0.20 | 0.69 |  |  |  |
| Layer 1 | 0.25 | 0.43 | 0.32 | 11 | 6 | 15 |
| Layer 2 | 0.29 | 0.44 | 0.28 | 10 | 6 | 16 |
| Layer 3 | 0.28 | 0.44 | 0.28 | 11 | 6 | 15 |
| Layer 4 | 0.32 | 0.41 | 0.27 | 10 | 6 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
