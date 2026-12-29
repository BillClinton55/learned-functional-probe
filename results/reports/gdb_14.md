# What the network does on gdb_14 (C2H6O)

Written by `python -m probe.run` on 28 December 2026. 9 atoms, 26 electrons, 454 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 368 s.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a training molecule (rebuilt split).
- Against Kohn-Sham: value off by +1.54 mHa, 0.29% of the slope left over, curvature on the 50 softest modes off by 10% and 23%, polarisability 3.36 times the exact one.
- Its own ground state: energy off by +1.47 mHa, density off by 0.27%.
- The fixed table alone gives the value to 0.010 Ha and leaves 13.1% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 56% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 8 to 11 of the 32 heads per layer look mostly along bonds.
- With every attention head switched off the slope left over is 12.8%; the fixed table alone leaves 13.1%.
- Along its own descent the network's energy is a parabola to within a factor of 0.77 to 1.02.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a training molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +1.54 mHa.
- Slope: 0.29% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 38.5%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 10% and 23% in the two pictures (Thomas-Fermi: 41% and 96%; a featureless constant: 39% and 50%).
- Along single directions inside those modes its curvature is 0.53 to 1.01 times the exact one (median 0.93); 72% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 3.36 times the exact one (95.0 against 28.2 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.215 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (132.3493 Ha) | off by +1.54 mHa | off by -14.20 Ha |
| Slope | left over in the Euler equation | 0.29% | 38.5% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 10% and 23% | 41% and 96% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 1.6 | 1.7 | 1.08 |
| 25 | 8.8 | 10.7 | 1.22 |
| 50 | 11.8 | 13.5 | 1.14 |
| 100 | 15.4 | 17.2 | 1.12 |
| 200 | 27.8 | 39.5 | 1.42 |
| 300 | 28.2 | 60.1 | 2.13 |
| all | 28.2 | 95.0 | 3.36 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +1.47 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.071 electrons, 0.27% of the 26 in the molecule.
- The package's optimiser took 245 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.010 Ha and leaves 13.1% of the slope.
- The learned part (18,692,586 trained numbers) adds -8.0 mHa to the value, brings the slope left over down to 0.29%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by +0.0095 Ha | off by +1.54 mHa |
| Slope left over | 13.1% | 0.29% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 56% to 85% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 13% to 37% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 8% s, 16% p, 32% d, 31% f, 13% g.
- By element: 59% on C, 4% on H, 38% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[CHHH] | 1 | 71% | 17% | 12% | 6% | 8% | 10% | 51% | 24% |
| C[CHHO] | 1 | 56% | 37% | 7% | 13% | 17% | 38% | 12% | 20% |
| O[CH] | 1 | 85% | 13% | 2% | 14% | 36% | 35% | 11% | 5% |
| H on C[CHHH] | 3 | 60% | 24% | 16% | 98% | 1% | 1% | 0% | 0% |
| H on C[CHHO] | 2 | 69% | 16% | 15% | 99% | 1% | 1% | 0% | 0% |
| H on O[CH] | 1 | 73% | 13% | 14% | 99% | 1% | 1% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 8 to 11 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 85% there, where uniform attention would put 20%.
- Per layer, 6 to 7 heads put more than half on atoms that are not bonded, where uniform attention would put 69%.
- Between the Kohn-Sham density and the starting guess (a density 8.7% away) an attention weight changes by 0.005 to 0.018 on average, where a weight is 0.11 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.11 | 0.20 | 0.69 |  |  |  |
| Layer 1 | 0.24 | 0.43 | 0.34 | 11 | 7 | 14 |
| Layer 2 | 0.27 | 0.45 | 0.29 | 11 | 6 | 15 |
| Layer 3 | 0.28 | 0.43 | 0.29 | 8 | 7 | 17 |
| Layer 4 | 0.31 | 0.40 | 0.29 | 11 | 7 | 14 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.

## What breaks when attention heads are switched off?

- With every head switched off, the part of the network's Hessian that couples different atoms is 0.000% (full network: 2.45%): the atoms' densities inform each other only through attention.
- With every head switched off the slope left over is 12.8%; the fixed table alone leaves 13.1%.
- The numbers for a group of heads change a great deal with exactly which heads are in it, so no ranking of head types should be read from this table.

**A head is switched off by letting it look only at its own atom**

| Switched off | Heads (of 128) | Value error | Slope left over | Soft-mode curvature off by | Still a bowl? | Hessian between different atoms |
| --- | --- | --- | --- | --- | --- | --- |
| Nothing | 0 | +1.5 mHa | 0.29% | 10% and 23% | yes | 2.45% |
| All heads: no atom sees another | 128 | +684.0 mHa | 12.8% | 32% and 35% | yes | 0.00% |
| Heads mostly on bonded atoms | 41 | +471.6 mHa | 25.6% | 76% and 128% | no (-307 Ha) | 1.45% |
| Heads mostly on other atoms | 27 | +87.0 mHa | 10.8% | 49% and 32% | yes | 0.93% |
| A group of the remaining heads | 41 | +355.3 mHa | 11.8% | 290% and 72% | no (-79 Ha) | 1.29% |

*How it was measured.* For each variant the value, the slope and a full Hessian are recomputed at the Kohn-Sham density. The network was never trained with heads switched off, so a large change shows that a piece is used, not what it computes.

## How far does a parabola describe the descent to its ground state?

- The starting guess is a density 8.7% away from the network's minimum and lies 325.6 mHa above it. A parabola with the curvature of the minimum predicts 284.5 mHa.
- Over the whole descent the parabola's prediction is 0.77 to 1.02 times the true energy.
- The energy stays within 1 mHa of the minimum from step 48 of 245.

**The descent, against a parabola with the curvature of the minimum**

| Step | Density difference to the minimum | Energy above the minimum (mHa) | Parabola (mHa) | Parabola / true |
| --- | --- | --- | --- | --- |
| 0 | 8.700% | 325.6 | 284.5 | 0.874 |
| 1 | 8.339% | 271.1 | 248.7 | 0.917 |
| 2 | 7.710% | 227.2 | 207.3 | 0.912 |
| 5 | 5.340% | 113 | 95.05 | 0.841 |
| 10 | 2.653% | 38.96 | 30.52 | 0.783 |
| 20 | 2.763% | 25.51 | 21.19 | 0.831 |
| 50 | 0.523% | 0.6192 | 0.6239 | 1.008 |
| 100 | 0.047% | 0.004716 | 0.004713 | 0.999 |
| 245 | 0.003% | 2.022e-05 | 2.022e-05 | 1.000 |

*How it was measured.* The package's own density optimisation is recorded step by step. Its end point is tightened to a projected slope below 1e-8 and the Hessian is taken there. A density difference is the integral of the absolute difference, divided by the number of electrons. This looks at the network's own energy surface; it does not compare that surface with the exact one away from the minimum.
