# What the network does on gdb_15 (C2H6O)

Written by `python -m probe.run` on 28 December 2026. 9 atoms, 26 electrons, 454 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 295 s.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +0.06 mHa, 0.33% of the slope left over, curvature on the 50 softest modes off by 18% and 64%, polarisability 3.34 times the exact one.
- Its own ground state: energy off by -0.05 mHa, density off by 0.36%.
- The fixed table alone gives the value to 0.152 Ha and leaves 13.1% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 70% to 75% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 6 to 10 of the 32 heads per layer look mostly along bonds.
- With every attention head switched off the slope left over is 13.0%; the fixed table alone leaves 13.1%.
- Along its own descent the network's energy is a parabola to within a factor of 0.78 to 1.00.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +0.06 mHa.
- Slope: 0.33% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 38.2%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 18% and 64% in the two pictures (Thomas-Fermi: 41% and 95%; a featureless constant: 39% and 50%).
- Along single directions inside those modes its curvature is 0.27 to 0.98 times the exact one (median 0.89); 73% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.34 times the exact one (97.1 against 29.1 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.177 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (132.3494 Ha) | off by +0.06 mHa | off by -14.25 Ha |
| Slope | left over in the Euler equation | 0.33% | 38.2% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 18% and 64% | 41% and 95% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 2.5 | 3.0 | 1.21 |
| 25 | 8.6 | 12.9 | 1.49 |
| 50 | 11.9 | 15.5 | 1.30 |
| 100 | 15.5 | 19.3 | 1.24 |
| 200 | 28.6 | 41.8 | 1.46 |
| 300 | 29.1 | 66.5 | 2.29 |
| all | 29.1 | 97.1 | 3.34 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by -0.05 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.093 electrons, 0.36% of the 26 in the molecule.
- The package's optimiser took 309 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.152 Ha and leaves 13.1% of the slope.
- The learned part (18,692,586 trained numbers) adds -151.6 mHa to the value, brings the slope left over down to 0.33%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.1516 Ha | off by +0.06 mHa |
| Slope left over | 13.1% | 0.33% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 70% to 75% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 18% to 24% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 11% s, 8% p, 17% d, 47% f, 17% g.
- By element: 78% on C, 3% on H, 19% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[HHHO] | 2 | 70% | 19% | 11% | 15% | 8% | 8% | 48% | 22% |
| O[CC] | 1 | 75% | 24% | 1% | 8% | 52% | 23% | 14% | 3% |
| H on C[HHHO] | 6 | 63% | 22% | 15% | 98% | 1% | 2% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 6 to 10 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 87% there, where uniform attention would put 20%.
- Per layer, 6 to 9 heads put more than half on atoms that are not bonded, where uniform attention would put 69%.
- Between the Kohn-Sham density and the starting guess (a density 8.4% away) an attention weight changes by 0.005 to 0.017 on average, where a weight is 0.11 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.11 | 0.20 | 0.69 |  |  |  |
| Layer 1 | 0.23 | 0.43 | 0.34 | 10 | 8 | 14 |
| Layer 2 | 0.26 | 0.42 | 0.32 | 6 | 6 | 20 |
| Layer 3 | 0.25 | 0.42 | 0.33 | 9 | 7 | 16 |
| Layer 4 | 0.28 | 0.38 | 0.33 | 7 | 9 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.

## What breaks when attention heads are switched off?

- With every head switched off, the part of the network's Hessian that couples different atoms is 0.000% (full network: 2.55%): the atoms' densities inform each other only through attention.
- With every head switched off the slope left over is 13.0%; the fixed table alone leaves 13.1%.
- The numbers for a group of heads change a great deal with exactly which heads are in it, so no ranking of head types should be read from this table.

**A head is switched off by letting it look only at its own atom**

| Switched off | Heads (of 128) | Value error | Slope left over | Soft-mode curvature off by | Still a bowl? | Hessian between different atoms |
| --- | --- | --- | --- | --- | --- | --- |
| Nothing | 0 | +0.1 mHa | 0.33% | 18% and 64% | yes | 2.55% |
| All heads: no atom sees another | 128 | +579.0 mHa | 13.0% | 38% and 39% | yes | 0.00% |
| Heads mostly on bonded atoms | 32 | +454.6 mHa | 17.8% | 64% and 41% | no (-35 Ha) | 0.56% |
| Heads mostly on other atoms | 30 | +43.7 mHa | 9.3% | 29% and 29% | yes | 1.15% |
| A group of the remaining heads | 32 | +266.1 mHa | 25.6% | 1249% and 83% | no (-91 Ha) | 0.59% |

*How it was measured.* For each variant the value, the slope and a full Hessian are recomputed at the Kohn-Sham density. The network was never trained with heads switched off, so a large change shows that a piece is used, not what it computes.

## How far does a parabola describe the descent to its ground state?

- The starting guess is a density 8.4% away from the network's minimum and lies 279.6 mHa above it. A parabola with the curvature of the minimum predicts 244.1 mHa.
- Over the whole descent the parabola's prediction is 0.78 to 1.00 times the true energy.
- The energy stays within 1 mHa of the minimum from step 47 of 309.

**The descent, against a parabola with the curvature of the minimum**

| Step | Density difference to the minimum | Energy above the minimum (mHa) | Parabola (mHa) | Parabola / true |
| --- | --- | --- | --- | --- |
| 0 | 8.432% | 279.6 | 244.1 | 0.873 |
| 1 | 8.137% | 246.5 | 220.5 | 0.894 |
| 2 | 7.607% | 213.1 | 189.5 | 0.889 |
| 5 | 5.357% | 108 | 92.78 | 0.859 |
| 10 | 2.544% | 25.37 | 19.72 | 0.777 |
| 20 | 2.753% | 23.37 | 20.6 | 0.881 |
| 50 | 0.606% | 0.5823 | 0.5816 | 0.999 |
| 100 | 0.055% | 0.004728 | 0.004728 | 1.000 |
| 309 | 0.003% | 2.116e-05 | 2.116e-05 | 1.000 |

*How it was measured.* The package's own density optimisation is recorded step by step. Its end point is tightened to a projected slope below 1e-8 and the Hessian is taken there. A density difference is the integral of the absolute difference, divided by the number of electrons. This looks at the network's own energy surface; it does not compare that surface with the exact one away from the minimum.
