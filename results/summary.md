# Summary over 33 molecules

Written by `python -m probe.collect` from `results/reports/`. "Exact" is Kohn-Sham PBE/6-31G(2df,p). [docs/methods.md](../docs/methods.md) defines every quantity.

**Median (lowest to highest)**

| Quantity | From the start of QM9 (21) | Held-out test molecules (12) |
| --- | --- | --- |
| Energy error at its own ground state (mHa) | -0.06 (-1.97 to +4.64) | +0.29 (-0.32 to +6.82) |
| Density error at its own ground state | 0.28% (0.16% to 0.39%) | 0.19% (0.14% to 0.47%) |
| Slope left over | 0.27% (0.16% to 0.54%) | 0.19% (0.15% to 0.68%) |
| Curvature error, 50 softest modes, stiffness picture | 10% (4% to 18%) | 7% (3% to 14%) |
| The same, softness picture | 13% (4% to 64%) | 7% (3% to 81%) |
| Lowest network / exact curvature along one direction in those modes | 0.71 (0.27 to 0.93) | 0.89 (0.27 to 0.95) |
| Network / exact stiffness, median over modes with an exact stiffness < 10 | 0.94 (0.86 to 1.04) | 0.97 (0.93 to 1.00) |
| The same, exact stiffness 10 to 100 | 0.82 (0.76 to 0.91) | 0.85 (0.80 to 0.90) |
| The same, 100 to 1000 | 0.19 (0.16 to 0.32) | 0.19 (0.14 to 0.24) |
| The same, above 1000 | 0.004 (0.003 to 0.005) | 0.005 (0.002 to 0.006) |
| Polarisability, 100 softest modes free, network / exact | 1.07 (0.94 to 1.24) | 1.02 (0.96 to 1.07) |
| Polarisability, network / exact | 3.11 (2.65 to 3.36) | 3.11 (2.33 to 3.41) |
| Slope left over with the fixed table alone | 12.5% (9.9% to 17.2%) | 12.2% (9.6% to 16.6%) |

Mean absolute energy error at the network's own ground state: 0.83 mHa (first, 21 molecules), 0.96 mHa (held-out, 12 molecules).

The held-out molecules are larger. A larger molecule has more soft modes, so its 50 or 100 softest are a softer selection. The rows sorted by exact stiffness do not depend on size in this way.

**Every molecule**

| Molecule | SMILES | Split (rebuilt) | Energy error at its own ground state (mHa) | Density error at its own ground state | Slope left over | Curvature error, 50 softest modes, stiffness picture | The same, softness picture | Lowest network / exact curvature along one direction in those modes | Polarisability, network / exact | Slope left over with the fixed table alone |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [gdb_11](reports/gdb_11.md) | CC=O | training | -0.00 | 0.39% | 0.42% | 8% | 6% | 0.85 | 2.95 | 10.4% |
| [gdb_12](reports/gdb_12.md) | NC=O | validation | +4.64 | 0.39% | 0.54% | 7% | 11% | 0.91 | 2.84 | 12.9% |
| [gdb_13](reports/gdb_13.md) | CCC | training | -1.97 | 0.28% | 0.25% | 15% | 20% | 0.91 | 3.14 | 12.9% |
| [gdb_14](reports/gdb_14.md) | CCO | training | +1.47 | 0.27% | 0.29% | 10% | 23% | 0.53 | 3.36 | 13.1% |
| [gdb_15](reports/gdb_15.md) | COC | training | -0.05 | 0.36% | 0.33% | 18% | 64% | 0.27 | 3.34 | 13.1% |
| [gdb_16](reports/gdb_16.md) | C1CC1 | training | -0.66 | 0.25% | 0.27% | 4% | 7% | 0.84 | 3.08 | 17.2% |
| [gdb_17](reports/gdb_17.md) | C1CO1 | training | -0.04 | 0.30% | 0.34% | 12% | 41% | 0.32 | 3.00 | 15.5% |
| [gdb_18](reports/gdb_18.md) | CC(C)=O | training | -0.98 | 0.22% | 0.25% | 8% | 8% | 0.87 | 3.06 | 11.3% |
| [gdb_19](reports/gdb_19.md) | CC(N)=O | training | -1.10 | 0.29% | 0.27% | 14% | 23% | 0.48 | 3.15 | 13.5% |
| [gdb_20](reports/gdb_20.md) | NC(N)=O | training | +0.61 | 0.32% | 0.32% | 11% | 16% | 0.69 | 3.15 | 14.8% |
| [gdb_21](reports/gdb_21.md) | CC(C)C | training | -1.84 | 0.19% | 0.22% | 5% | 5% | 0.91 | 3.04 | 14.2% |
| [gdb_22](reports/gdb_22.md) | CC(C)O | training | -0.06 | 0.22% | 0.24% | 9% | 12% | 0.71 | 3.16 | 14.2% |
| [gdb_28](reports/gdb_28.md) | O=CC=O | training | -0.37 | 0.29% | 0.32% | 9% | 6% | 0.81 | 2.65 | 9.9% |
| [gdb_35](reports/gdb_35.md) | CCC=O | validation | -0.72 | 0.22% | 0.23% | 16% | 35% | 0.41 | 3.06 | 11.6% |
| [gdb_36](reports/gdb_36.md) | CNC=O | training | +0.09 | 0.22% | 0.27% | 8% | 11% | 0.92 | 2.86 | 11.6% |
| [gdb_37](reports/gdb_37.md) | COC=O | training | -0.59 | 0.36% | 0.34% | 14% | 21% | 0.44 | 2.94 | 12.1% |
| [gdb_38](reports/gdb_38.md) | O=CCO | training | -0.32 | 0.29% | 0.29% | 10% | 13% | 0.65 | 3.11 | 11.1% |
| [gdb_39](reports/gdb_39.md) | CCCC | training | -0.36 | 0.16% | 0.16% | 7% | 8% | 0.93 | 3.15 | 11.9% |
| [gdb_40](reports/gdb_40.md) | CCCO | training | +0.28 | 0.18% | 0.17% | 10% | 17% | 0.62 | 3.27 | 12.1% |
| [gdb_41](reports/gdb_41.md) | CCOC | validation | +0.24 | 0.17% | 0.18% | 15% | 29% | 0.48 | 3.34 | 12.5% |
| [gdb_42](reports/gdb_42.md) | OCCO | training | +0.97 | 0.29% | 0.25% | 6% | 4% | 0.90 | 3.33 | 11.2% |
| [gdb_69](reports/gdb_69.md) | CC(O)C=O | test | +0.05 | 0.24% | 0.24% | 8% | 9% | 0.76 | 3.12 | 12.7% |
| [gdb_128](reports/gdb_128.md) | CCCC=O | test | -0.32 | 0.17% | 0.17% | 9% | 12% | 0.75 | 3.10 | 11.1% |
| [gdb_129](reports/gdb_129.md) | CCNC=O | test | -0.19 | 0.18% | 0.19% | 9% | 10% | 0.94 | 3.02 | 12.3% |
| [gdb_138](reports/gdb_138.md) | OCCCO | test | +0.51 | 0.21% | 0.18% | 7% | 7% | 0.95 | 3.41 | 11.7% |
| [gdb_151](reports/gdb_151.md) | CCN1CC1 | test | +0.48 | 0.19% | 0.23% | 3% | 3% | 0.95 | 3.09 | 16.6% |
| [gdb_155](reports/gdb_155.md) | OCC1CO1 | test | +0.90 | 0.20% | 0.19% | 6% | 6% | 0.84 | 3.13 | 14.2% |
| [gdb_156](reports/gdb_156.md) | C1=CCCC1 | test | +0.52 | 0.14% | 0.18% | 4% | 4% | 0.90 | 2.79 | 10.1% |
| [gdb_177](reports/gdb_177.md) | n1nnon1 | test | +6.82 | 0.47% | 0.68% | 9% | 81% | 0.27 | 2.33 | 9.6% |
| [gdb_210](reports/gdb_210.md) | Oc1c[nH]cn1 | test | -0.03 | 0.20% | 0.16% | 4% | 4% | 0.89 | 2.77 | 13.5% |
| [gdb_249](reports/gdb_249.md) | [H]N=COC(N)=O | test | +1.36 | 0.31% | 0.25% | 4% | 5% | 0.89 | 3.25 | 14.7% |
| [gdb_255](reports/gdb_255.md) | CC(C)CC=O | test | -0.29 | 0.18% | 0.17% | 7% | 7% | 0.86 | 3.11 | 12.1% |
| [gdb_260](reports/gdb_260.md) | CC(=O)CCO | test | +0.10 | 0.17% | 0.15% | 14% | 13% | 0.92 | 3.41 | 11.7% |
