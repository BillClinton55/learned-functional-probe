# Validation: one claim per script

Eight scripts, each testing one statement behind the main README. Every script says how the right answer is known, gets
it in more than one way where that is possible, and states its pass marks. Several include a control: a case in which
the test has to come out the other way, such as Thomas-Fermi theory in the network's place (V2, V4), the same molecule
set up again (V7) or a local perturbation (V8). The numbers are in
[`results/validation/summary.txt`](../results/validation/summary.txt); the third derivatives of all molecules are in
[`third_table.md`](../results/validation/third_table.md).

| Script | Claim | How the right answer is known | Run on |
| --- | --- | --- | --- |
| `v1_energy` | The pipeline evaluates the network as its authors do | A plain PySCF calculation | ethanol |
| `v2_first_derivative` | The slope is right at the ground state (a gate: the network was trained on it) | The Euler equation at the Kohn-Sham density | ethanol |
| `v3_exact_reference` | The exact response matrix is right (the network is not used) | Real Kohn-Sham runs with perturbed potentials | ethanol |
| `v4_second_derivative` | The curvature follows the exact one roughly on the softer modes, and not on the stiff ones | The inverse of that response, and a direct test without any inverse | four molecules |
| `v5_third_derivative` | The third derivative along real density changes is not the exact one | Second-order density changes from 21 Kohn-Sham runs, four routes | seven molecules |
| `v6_smoothness` | The wrong higher derivatives are not kinks or errors of automatic differentiation | Finite differences of the network's energy | ethanol |
| `v7_density_only` | The energy depends on the atom positions at an exactly fixed density | Two inputs that describe the identical density | ethanol |
| `v8_field_response` | The polarisability is more than twice the Kohn-Sham one | Finite-field Kohn-Sham runs; the network by three routes, one of them the authors' own optimiser | three molecules |

V5 is run on every molecule of the first set that has exactly three heavy atoms.

## About the pass marks

A `PASS` means that the script ran, its consistency checks hold and the claim is met with the stated mark. Most marks
were chosen after the first results were known, so the number of passes is not evidence; the numbers and the controls
are. Two kinds of failure are expected and are findings, not errors: V4's marks fail for some molecules, because the
curvature is only roughly right even on the soft modes, and one mark of V8 fails for dimethyl ether for the same reason.

## Run

```bash
python -m validation.v8_field_response gdb_14      # one script, one molecule
bash validation/run_all.sh                         # everything (a few hours on a laptop)
```
