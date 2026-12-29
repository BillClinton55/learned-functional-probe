# What the network does on gdb_69 (C3H6O2)

Written by `python -m probe.run` on 28 December 2026. 11 atoms, 40 electrons, 679 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 167 s, without the two slow tests.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a test molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.12 mHa, 0.24% of the slope left over, curvature on the 50 softest modes off by 8% and 9%, polarisability 3.12 times the exact one.
- Its own ground state: energy off by +0.05 mHa, density off by 0.24%.
- The fixed table alone gives the value to 0.012 Ha and leaves 12.7% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 58% to 82% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 8 to 11 of the 32 heads per layer look mostly along bonds.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a test molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.12 mHa.
- Slope: 0.24% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.5%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 8% and 9% in the two pictures (Thomas-Fermi: 36% and 91%; a featureless constant: 35% and 46%).
- Along single directions inside those modes its curvature is 0.76 to 0.99 times the exact one (median 0.94); 71% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.12 times the exact one (122.9 against 39.5 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.212 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (231.0416 Ha) | off by +0.12 mHa | off by -24.64 Ha |
| Slope | left over in the Euler equation | 0.24% | 37.5% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 8% and 9% | 36% and 91% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.9 | 2.0 | 1.02 |
| 25 | 8.8 | 9.6 | 1.08 |
| 50 | 14.0 | 15.0 | 1.08 |
| 100 | 20.2 | 21.5 | 1.07 |
| 200 | 25.6 | 27.7 | 1.08 |
| 300 | 38.1 | 55.2 | 1.45 |
| all | 39.5 | 122.9 | 3.12 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +0.05 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.095 electrons, 0.24% of the 40 in the molecule.
- The package's optimiser took 252 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.012 Ha and leaves 12.7% of the slope.
- The learned part (18,692,586 trained numbers) adds -11.9 mHa to the value, brings the slope left over down to 0.24%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0120 Ha | off by +0.12 mHa |
| Slope left over | 12.7% | 0.24% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 58% to 82% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 15% to 34% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 9% s, 17% p, 29% d, 32% f, 13% g.
- By element: 61% on C, 6% on H, 32% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CCHO] | 1 | 75% | 23% | 2% | 13% | 13% | 27% | 26% | 21% |
| C[CHHH] | 1 | 68% | 21% | 11% | 8% | 9% | 11% | 49% | 23% |
| C[CHO] | 1 | 65% | 25% | 9% | 26% | 17% | 24% | 22% | 10% |
| O[CH] | 1 | 82% | 15% | 2% | 16% | 35% | 35% | 10% | 4% |
| O[C] | 1 | 58% | 34% | 7% | 12% | 26% | 55% | 4% | 4% |
| H on C[CCHO] | 1 | 74% | 14% | 12% | 99% | 0% | 1% | 0% | 0% |
| H on C[CHHH] | 3 | 64% | 21% | 15% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHO] | 1 | 67% | 18% | 15% | 97% | 1% | 2% | 0% | 0% |
| H on O[CH] | 1 | 77% | 11% | 12% | 98% | 1% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 8 to 11 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 82% there, where uniform attention would put 17%.
- Per layer, 6 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 74%.
- Between the Kohn-Sham density and the starting guess (a density 8.3% away) an attention weight changes by 0.004 to 0.017 on average, where a weight is 0.09 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.09 | 0.17 | 0.74 |  |  |  |
| Layer 1 | 0.25 | 0.43 | 0.32 | 11 | 6 | 15 |
| Layer 2 | 0.29 | 0.44 | 0.28 | 11 | 6 | 15 |
| Layer 3 | 0.30 | 0.43 | 0.27 | 8 | 6 | 18 |
| Layer 4 | 0.33 | 0.41 | 0.26 | 10 | 6 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.
