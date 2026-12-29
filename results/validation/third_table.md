# Third derivatives along real density changes (V5)

Written by `python -m validation.third_table`. A density change is the Kohn-Sham response to a potential bump of 0.05 hartree on a heavy atom. Exact and network values are in hartree; a network with the right derivative would have network / exact = 1. The mixed derivative (three bumps on three atoms) is given as a multiple of the exact one-response value, because its own exact value is close to zero and a ratio to it would mean nothing.

| Molecule | Second derivative, network / exact | Third derivative along one response, exact | network | network / exact | Mixed third derivative, exact (multiple) | network (multiple) |
| --- | --- | --- | --- | --- | --- | --- |
| gdb_11 CC=O | 0.99 | +3.91e-06 | -6.90e-06 | -1.8 | -0.014 | +0.24 |
| gdb_12 NC=O | 1.04 | +2.29e-06 | -5.00e-05 | -21.8 | -0.077 | +1.54 |
| gdb_13 CCC | 1.11 | +3.97e-06 | -9.60e-05 | -24.2 | -0.007 | +0.73 |
| gdb_14 CCO | 0.91 | +3.93e-06 | -3.42e-05 | -8.7 | -0.006 | +2.10 |
| gdb_15 COC | 0.90 | +3.99e-06 | +9.70e-06 | +2.4 | -0.012 | +0.58 |
| gdb_16 C1CC1 | 0.98 | +4.03e-06 | +3.22e-05 | +8.0 | -0.012 | -0.73 |
| gdb_17 C1CO1 | 0.95 | +3.99e-06 | +1.49e-05 | +3.7 | -0.021 | +0.37 |
