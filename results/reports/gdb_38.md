# What the network does on gdb_38 (C2H4O2)

Written by `python -m probe.run` on 28 December 2026. 8 atoms, 32 electrons, 530 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 90 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by -0.24 mHa, 0.29% of the slope left over, curvature on the 50 softest modes off by 10% and 13%, polarisability 3.11 times the exact one.
- Its own ground state: energy off by -0.32 mHa, density off by 0.29%.
- The fixed table alone gives the value to 0.077 Ha and leaves 11.1% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 52% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 12 to 13 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by -0.24 mHa.
- Slope: 0.29% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.2%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 10% and 13% in the two pictures (Thomas-Fermi: 42% and 91%; a featureless constant: 41% and 51%).
- Along single directions inside those modes its curvature is 0.65 to 1.01 times the exact one (median 0.94); 74% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.11 times the exact one (88.3 against 28.4 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.208 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (198.1875 Ha) | off by -0.24 mHa | off by -21.05 Ha |
| Slope | left over in the Euler equation | 0.29% | 37.2% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 10% and 13% | 42% and 91% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 2.1 | 2.1 | 1.03 |
| 25 | 7.1 | 7.8 | 1.10 |
| 50 | 11.1 | 12.1 | 1.09 |
| 100 | 15.6 | 16.8 | 1.08 |
| 200 | 21.9 | 24.7 | 1.13 |
| 300 | 28.3 | 50.5 | 1.79 |
| all | 28.4 | 88.3 | 3.11 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.32 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.092 electrons, 0.29% of the 32 in the molecule.
- The package's optimiser took 288 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.077 Ha and leaves 11.1% of the slope.
- The learned part (18,692,586 trained numbers) adds -76.8 mHa to the value, brings the slope left over down to 0.29%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0766 Ha | off by -0.24 mHa |
| Slope left over | 11.1% | 0.29% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 52% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 12% to 38% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 12% s, 21% p, 36% d, 23% f, 8% g.
- By element: 46% on C, 8% on H, 46% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHO] | 1 | 52% | 38% | 11% | 16% | 20% | 24% | 15% | 25% |
| C[CHO] | 1 | 67% | 23% | 10% | 23% | 14% | 26% | 26% | 11% |
| O[CH] | 1 | 85% | 12% | 3% | 15% | 24% | 46% | 11% | 5% |
| O[C] | 1 | 57% | 34% | 8% | 11% | 27% | 54% | 4% | 4% |
| H on C[CHHO] | 2 | 65% | 17% | 19% | 97% | 0% | 2% | 0% | 0% |
| H on C[CHO] | 1 | 63% | 20% | 18% | 97% | 0% | 2% | 0% | 0% |
| H on O[CH] | 1 | 70% | 15% | 15% | 97% | 2% | 2% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 12 to 13 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 82% there, where uniform attention would put 22%.
- Per layer, 4 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 66%.
- Between the Kohn-Sham density and the starting guess (a density 8.2% away) an attention weight changes by 0.006 to 0.024 on average, where a weight is 0.12 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.12 | 0.22 | 0.66 |  |  |  |
| Layer 1 | 0.26 | 0.45 | 0.29 | 12 | 6 | 14 |
| Layer 2 | 0.31 | 0.45 | 0.24 | 13 | 6 | 13 |
| Layer 3 | 0.32 | 0.44 | 0.23 | 12 | 6 | 14 |
| Layer 4 | 0.36 | 0.43 | 0.21 | 13 | 4 | 15 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
