# Geometries

Equilibrium geometries from the QM9 data set (B3LYP/6-31G(2df,p)), one xyz file per molecule, in Angstrom. `gdb_14` is
the 14th molecule of QM9. The data set is released under CC0:

- R. Ramakrishnan, P. O. Dral, M. Rupp, O. A. von Lilienfeld, *Quantum chemistry structures and properties of 134 kilo
  molecules*, Scientific Data **1**, 140022 (2014), doi:10.1038/sdata.2014.22; data doi:10.6084/m9.figshare.978904_D12

The files were extracted from the `gdb9.sdf` version of the data distributed with DeepChem. `index.json` lists the two
sets used in this repository, chosen by the rule in `probe/molecules.py`:

- **first:** every molecule among QM9 entries 1 to 42 for which the network is a well-defined function;
- **held_out:** the first 12 molecules of the network's test split (as rebuilt from the authors' code) for which it is.

"Well defined" excludes molecules with fewer than three heavy atoms, and molecules in which an atom and its two nearest
heavy atoms lie on a line (alkynes and nitriles). The SMILES are worked out from the geometries.
