# Can the learned part be written down as a library of atoms? (33 molecules, 342 atoms)

Written by `python -m probe.library`. Every molecule is predicted from the others.

## In short

- One entry per kind of atom (element and bonded neighbours) leaves 8.4% of the slope on average. The authors' fixed table alone leaves 12.7%, one entry per element 11.9%, and the network 0.27%.
- For the 25 molecules in which every atom has a like atom elsewhere, one entry per kind of atom leaves 7.5% on average.
- Best case gdb_28 O=CC=O (2.3%; the fixed table alone leaves 9.9%), worst case gdb_16 C1CC1 (19.8%; 17.2%).
- These libraries are built from Kohn-Sham data alone (8.38%); one built from what the network's learned part adds leaves 8.38%.

## Are atoms of the same kind alike?

**Likeness of two atoms of one element in different molecules (1 = the same pattern, 0 = unrelated)**

| Element | Same kind of atom | Different kind | Same kind, orientation removed | Different kind, orientation removed |
| --- | --- | --- | --- | --- |
| C | 0.60 | -0.00 | 0.96 | 0.93 |
| H | 0.79 | 0.69 | 0.81 | 0.77 |
| N | 0.79 | 0.03 | 0.98 | 0.88 |
| O | 0.74 | -0.23 | 0.98 | 0.93 |

**By kind of atom (at least three atoms in at least two molecules)**

| Kind of atom | Atoms | Molecules | Likeness | Lowest pair | Orientation removed |
| --- | --- | --- | --- | --- | --- |
| C[CCHH] | 16 | 10 | 0.53 | -0.33 | 0.97 |
| C[CCHO] | 3 | 3 | 0.26 | -0.03 | 0.98 |
| C[CHHH] | 24 | 17 | 0.66 | -0.03 | 0.96 |
| C[CHHN] | 4 | 2 | 0.14 | -0.21 | 0.94 |
| C[CHHO] | 13 | 9 | 0.38 | -0.35 | 0.98 |
| C[CHO] | 8 | 7 | 0.97 | 0.92 | 0.98 |
| C[HHHO] | 4 | 3 | 0.49 | 0.15 | 0.91 |
| C[HNO] | 4 | 4 | 0.88 | 0.74 | 0.98 |
| N[CCH] | 3 | 3 | 0.88 | 0.81 | 0.97 |
| N[CHH] | 5 | 4 | 0.76 | 0.52 | 0.99 |
| O[CC] | 6 | 6 | 0.34 | -0.30 | 0.94 |
| O[CH] | 12 | 10 | 0.33 | -0.36 | 0.99 |
| O[C] | 17 | 16 | 0.97 | 0.90 | 0.98 |
| H on C[CCHH] | 32 | 10 | 0.68 | -0.64 | 0.73 |
| H on C[CCHO] | 3 | 3 | 0.96 | 0.94 | 0.97 |
| H on C[CHHH] | 72 | 17 | 0.79 | -0.47 | 0.80 |
| H on C[CHHN] | 8 | 2 | 0.86 | 0.54 | 0.91 |
| H on C[CHHO] | 26 | 9 | 0.90 | 0.48 | 0.92 |
| H on C[CHO] | 8 | 7 | 0.77 | 0.39 | 0.77 |
| H on C[HHHO] | 12 | 3 | 0.86 | 0.51 | 0.88 |
| H on C[HNO] | 4 | 4 | 0.65 | 0.17 | 0.67 |
| H on N[CCH] | 3 | 3 | 1.00 | 1.00 | 1.00 |
| H on N[CHH] | 10 | 4 | 0.99 | 0.98 | 1.00 |
| H on O[CH] | 12 | 10 | 0.97 | 0.89 | 0.98 |

*How to read it.* A kind is an element with its bonded neighbours: C[CHHH] is a carbon bonded to one carbon and three hydrogens. The network writes an atom's density in a frame that follows its two nearest heavy atoms, so the frame does not turn with the hydrogens of a methyl, hydroxyl or amine group. "Orientation removed" keeps only the size of each shell. That comparison is cruder and also rates unlike atoms as fairly alike.

## Can it be written down?

**Slope left over in the Euler equation when each molecule is predicted from the others**

| Molecule | Fixed table alone | One entry per element | One entry per kind of atom | The network | Atoms with no like atom elsewhere |
| --- | --- | --- | --- | --- | --- |
| gdb_11 CC=O | 10.4% | 8.9% | 7.6% | 0.42% | 0 of 7 |
| gdb_12 NC=O | 12.9% | 10.9% | 2.9% | 0.54% | 0 of 6 |
| gdb_13 CCC | 12.9% | 11.7% | 4.2% | 0.25% | 0 of 11 |
| gdb_14 CCO | 13.1% | 11.5% | 6.2% | 0.29% | 0 of 9 |
| gdb_15 COC | 13.1% | 13.1% | 6.8% | 0.33% | 0 of 9 |
| gdb_16 C1CC1 | 17.2% | 18.7% | 19.8% | 0.27% | 0 of 9 |
| gdb_17 C1CO1 | 15.5% | 16.5% | 17.5% | 0.34% | 0 of 7 |
| gdb_18 CC(C)=O | 11.3% | 10.0% | 10.0% | 0.25% | 0 of 10 |
| gdb_19 CC(N)=O | 13.5% | 11.7% | 8.9% | 0.27% | 0 of 9 |
| gdb_20 NC(N)=O | 14.8% | 13.3% | 11.3% | 0.32% | 1 of 8 |
| gdb_21 CC(C)C | 14.2% | 13.2% | 3.6% | 0.22% | 0 of 14 |
| gdb_22 CC(C)O | 14.2% | 12.8% | 7.9% | 0.24% | 0 of 12 |
| gdb_28 O=CC=O | 9.9% | 8.3% | 2.3% | 0.32% | 0 of 6 |
| gdb_35 CCC=O | 11.6% | 10.1% | 3.4% | 0.23% | 0 of 10 |
| gdb_36 CNC=O | 11.6% | 10.1% | 4.5% | 0.27% | 4 of 9 |
| gdb_37 COC=O | 12.1% | 11.8% | 11.7% | 0.34% | 2 of 8 |
| gdb_38 O=CCO | 11.1% | 9.9% | 7.1% | 0.29% | 0 of 8 |
| gdb_39 CCCC | 11.9% | 10.8% | 4.5% | 0.16% | 0 of 14 |
| gdb_40 CCCO | 12.1% | 10.9% | 6.0% | 0.17% | 0 of 12 |
| gdb_41 CCOC | 12.5% | 12.2% | 5.6% | 0.18% | 0 of 12 |
| gdb_42 OCCO | 11.2% | 10.9% | 10.7% | 0.25% | 0 of 10 |
| gdb_69 CC(O)C=O | 12.7% | 11.3% | 7.7% | 0.24% | 0 of 11 |
| gdb_128 CCCC=O | 11.1% | 9.7% | 3.8% | 0.17% | 0 of 13 |
| gdb_129 CCNC=O | 12.3% | 10.7% | 6.7% | 0.19% | 0 of 12 |
| gdb_138 OCCCO | 11.7% | 10.9% | 7.3% | 0.18% | 0 of 13 |
| gdb_151 CCN1CC1 | 16.6% | 16.8% | 16.7% | 0.23% | 1 of 14 |
| gdb_155 OCC1CO1 | 14.2% | 15.0% | 15.6% | 0.19% | 0 of 11 |
| gdb_156 C1=CCCC1 | 10.1% | 10.2% | 8.3% | 0.18% | 4 of 13 |
| gdb_177 n1nnon1 | 9.6% | 12.4% | 12.4% | 0.68% | 5 of 5 |
| gdb_210 Oc1c[nH]cn1 | 13.5% | 13.8% | 12.3% | 0.16% | 5 of 10 |
| gdb_249 [H]N=COC(N)=O | 14.7% | 14.2% | 12.0% | 0.25% | 3 of 10 |
| gdb_255 CC(C)CC=O | 12.1% | 10.9% | 3.4% | 0.17% | 0 of 16 |
| gdb_260 CC(=O)CCO | 11.7% | 10.4% | 7.6% | 0.15% | 0 of 14 |
| Mean | 12.7% | 11.9% | 8.4% | 0.27% |  |

*How it was measured.* For every atom, what must be added to the fixed table's slope (from Kohn-Sham, through the Euler equation) is replaced by the average over atoms of the same kind in the other molecules. An atom with no like atom elsewhere gets the average of its element.
