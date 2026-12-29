# What the network does on gdb_12 (CH3NO)

Written by `python -m probe.run` on 28 December 2026. 6 atoms, 24 electrons, 401 input coordinates (density coefficients). Network: the released STRUCTURES25 checkpoint trained-on-qm9 (18,692,586 trained numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). "Exact" means that reference. Run time 293 s.

All numbers are for this one molecule.

## In short

- The network is a well-defined function for this molecule; it was a validation molecule (rebuilt split).
- Against Kohn-Sham: value off by +4.84 mHa, 0.54% of the slope left over, curvature on the 50 softest modes off by 7% and 11%, polarisability 2.84 times the exact one.
- Its own ground state: energy off by +4.64 mHa, density off by 0.39%.
- The fixed table alone gives the value to 0.034 Ha and leaves 12.9% of the slope; the trained numbers supply the rest and all of the curvature.
- For the heavy atoms, 53% to 81% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients.
- 11 to 15 of the 32 heads per layer look mostly along bonds.
- With every attention head switched off the slope left over is 12.5%; the fixed table alone leaves 12.9%.
- Along its own descent the network's energy is a parabola to within a factor of 0.80 to 1.01.

## Is the network well defined for this molecule?

- Set up twice, the network returns the same value at the same density.
- By the split rebuilt from the package's code this is a validation molecule of the network (a reconstruction, see probe/molecules.py).

*How it was measured.* The molecule is set up a second time and the network is evaluated at the same density coefficients. The geometry is checked for atoms whose frame the package cannot define.

## Does it agree with Kohn-Sham, order by order?

- Value: the network's T_s + E_xc at the Kohn-Sham density is off by +4.84 mHa.
- Slope: 0.54% is left over in the Euler equation (Thomas-Fermi + PBE in its place: 37.3%).
- Curvature: on the 50 softest modes the network's kinetic curvature is off by 7% and 11% in the two pictures (Thomas-Fermi: 50% and 97%; a featureless constant: 44% and 56%).
- Along single directions inside those modes its curvature is 0.91 to 1.55 times the exact one (median 1.00); 2% of the direction with the lowest ratio sits on hydrogens.
- Response to a uniform field: its polarisability is 2.84 times the exact one (60.9 against 21.5 a.u., mean of three axes).
- Lowest curvature of the network's total energy at the Kohn-Sham density: +0.242 Ha.

**Agreement with Kohn-Sham, order by order**

| Order | What is compared | Network | Thomas-Fermi + PBE (a formula without orbitals) |
| --- | --- | --- | --- |
| Value | T_s + E_xc at the Kohn-Sham density (146.8168 Ha) | off by +4.84 mHa | off by -15.60 Ha |
| Slope | left over in the Euler equation | 0.54% | 37.3% |
| Curvature | kinetic curvature on the 50 softest modes, relative error in the stiffness and softness pictures | 7% and 11% | 50% and 97% |

**Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response may move**

| Modes free | Exact curvature | Network's curvature | Ratio |
| --- | --- | --- | --- |
| 10 | 2.5 | 2.4 | 0.95 |
| 25 | 6.5 | 6.0 | 0.93 |
| 50 | 9.0 | 8.6 | 0.95 |
| 100 | 14.4 | 14.3 | 0.99 |
| 200 | 21.3 | 29.7 | 1.39 |
| 300 | 21.5 | 57.3 | 2.67 |
| all | 21.5 | 60.9 | 2.84 |

*How it was measured.* Value: the Kohn-Sham total energy minus the terms that are known exactly. Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the Kohn-Sham response built from orbitals (validation V3 and V4). Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs.

## Does it find the right ground state?

- At the density its own optimisation finds, the total energy is off by +4.64 mHa.
- The integral of the absolute difference between that density and the fitted Kohn-Sham density is 0.094 electrons, 0.39% of the 24 in the molecule.
- The package's optimiser took 209 steps from its own starting guess.

*How it was measured.* The package's own density optimisation with the paper's settings (gradient descent, step 0.003, momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. The density error is the integral of the absolute difference, divided by the number of electrons.

## What does the fixed table supply, and what do the trained numbers add?

- The authors' fixed table (their atomic reference module: 483 numbers computed from the training data, not trained) alone gives the value to 0.034 Ha and leaves 12.9% of the slope.
- The learned part (18,692,586 trained numbers) adds +38.4 mHa to the value, brings the slope left over down to 0.54%, and supplies all of the curvature.

**Fixed table against the whole network**

| Quantity | Fixed table alone | Whole network |
| --- | --- | --- |
| Value | off by -0.0336 Ha | off by +4.84 mHa |
| Slope left over | 12.9% | 0.54% |
| Curvature | none: the table is linear in the density | all of it is learned |

*How it was measured.* By design the network's output is the sum of an atomic reference table and a learned sum over atoms. The table holds the average slope over the training data for every basis function of every element, and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself.

## Which change of the density raises each atom's learned number fastest?

- For the heavy atoms, 53% to 81% of the change that raises an atom's learned number fastest sits on that atom's own density coefficients, and 17% to 39% on the atoms bonded to it.
- By angular type, the slope of the whole learned part is 18% s, 26% p, 27% d, 23% f, 6% g.
- By element: 49% on C, 14% on H, 19% on N, 19% on O.

**Where that change sits, by kind of atom (shares of the squared size)**

| Kind of atom | Atoms | Own coefficients | Bonded atoms | Other atoms | Own part: s | Own part: p | Own part: d | Own part: f | Own part: g |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C[HNO] | 1 | 81% | 17% | 2% | 14% | 11% | 31% | 33% | 11% |
| N[CHH] | 1 | 53% | 37% | 10% | 29% | 27% | 26% | 10% | 8% |
| O[C] | 1 | 54% | 39% | 7% | 12% | 31% | 51% | 3% | 4% |
| H on C[HNO] | 1 | 60% | 21% | 19% | 98% | 1% | 2% | 0% | 0% |
| H on N[CHH] | 2 | 66% | 14% | 20% | 97% | 1% | 2% | 0% | 0% |

*How it was measured.* The slope of each atom's learned output with respect to all input coordinates, with the part that changes the number of electrons removed. The input coordinates are orthonormalised over the whole molecule, so an atom's own block already contains a little of its neighbours. How the output is divided between atoms is not a physical quantity; training fixes only the sum.

## Where do the attention heads look?

- Per layer, 11 to 15 of the 32 heads put more than half of their attention on bonded atoms; the strongest puts 83% there, where uniform attention would put 28%.
- Per layer, 3 to 6 heads put more than half on atoms that are not bonded, where uniform attention would put 56%.
- Between the Kohn-Sham density and the starting guess (a density 7.7% away) an attention weight changes by 0.007 to 0.029 on average, where a weight is 0.17 on average.

**Share of an atom's attention, averaged over atoms**

|  | On itself | On bonded atoms | On other atoms | Heads mostly on bonded atoms | Heads mostly on other atoms | Remaining heads |
| --- | --- | --- | --- | --- | --- | --- |
| Uniform attention, for comparison | 0.17 | 0.28 | 0.56 |  |  |  |
| Layer 1 | 0.28 | 0.47 | 0.25 | 15 | 6 | 11 |
| Layer 2 | 0.31 | 0.47 | 0.22 | 14 | 5 | 13 |
| Layer 3 | 0.33 | 0.46 | 0.22 | 11 | 6 | 15 |
| Layer 4 | 0.36 | 0.44 | 0.20 | 13 | 3 | 16 |

*How it was measured.* The attention weights of every layer and head are recorded during one evaluation. A head counts as looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. Attention shows where a head takes information from, not what it computes with it.

## What breaks when attention heads are switched off?

- With every head switched off, the part of the network's Hessian that couples different atoms is 0.000% (full network: 1.93%): the atoms' densities inform each other only through attention.
- With every head switched off the slope left over is 12.5%; the fixed table alone leaves 12.9%.
- The numbers for a group of heads change a great deal with exactly which heads are in it, so no ranking of head types should be read from this table.

**A head is switched off by letting it look only at its own atom**

| Switched off | Heads (of 128) | Value error | Slope left over | Soft-mode curvature off by | Still a bowl? | Hessian between different atoms |
| --- | --- | --- | --- | --- | --- | --- |
| Nothing | 0 | +4.8 mHa | 0.54% | 7% and 11% | yes | 1.93% |
| All heads: no atom sees another | 128 | +779.3 mHa | 12.5% | 26% and 34% | no (-4 Ha) | 0.00% |
| Heads mostly on bonded atoms | 53 | +697.4 mHa | 17.9% | 165% and 56% | no (-110 Ha) | 0.34% |
| Heads mostly on other atoms | 20 | +55.9 mHa | 7.2% | 19% and 29% | yes | 1.05% |
| A group of the remaining heads | 45 | +100.8 mHa | 7.2% | 58% and 86% | no (-52 Ha) | 0.94% |

*How it was measured.* For each variant the value, the slope and a full Hessian are recomputed at the Kohn-Sham density. The network was never trained with heads switched off, so a large change shows that a piece is used, not what it computes.

## How far does a parabola describe the descent to its ground state?

- The starting guess is a density 7.7% away from the network's minimum and lies 251.2 mHa above it. A parabola with the curvature of the minimum predicts 237.9 mHa.
- Over the whole descent the parabola's prediction is 0.80 to 1.01 times the true energy.
- The energy stays within 1 mHa of the minimum from step 48 of 209.

**The descent, against a parabola with the curvature of the minimum**

| Step | Density difference to the minimum | Energy above the minimum (mHa) | Parabola (mHa) | Parabola / true |
| --- | --- | --- | --- | --- |
| 0 | 7.742% | 251.2 | 237.9 | 0.947 |
| 1 | 7.304% | 213.9 | 203.3 | 0.950 |
| 2 | 6.566% | 160.3 | 159.4 | 0.995 |
| 5 | 4.619% | 95.42 | 85.27 | 0.894 |
| 10 | 2.743% | 33.49 | 26.8 | 0.800 |
| 20 | 2.196% | 20.89 | 18.44 | 0.883 |
| 50 | 0.450% | 0.6844 | 0.6819 | 0.996 |
| 100 | 0.042% | 0.003887 | 0.003882 | 0.999 |
| 209 | 0.002% | 1.312e-05 | 1.312e-05 | 1.000 |

*How it was measured.* The package's own density optimisation is recorded step by step. Its end point is tightened to a projected slope below 1e-8 and the Hessian is taken there. A density difference is the integral of the absolute difference, divided by the number of electrons. This looks at the network's own energy surface; it does not compare that surface with the exact one away from the minimum.
