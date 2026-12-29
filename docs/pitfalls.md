# Pitfalls met along the way

Each of these produced a wrong or misleading statement at some point in this project before it was caught. They are
listed because the same traps wait for anyone who tests a learned functional.

**A share explained flatters.** "99% of the Hessian explained" is one minus a squared error, so it means a 10% error,
and a constant times the identity already explains most of the size. The tables here quote relative errors and print the
featureless baseline next to them.

**Raw coefficients are not a measure of anything.** Nearly redundant basis functions carry large coefficients that
cancel. Matrices compared entry by entry in raw coefficients gave wrong conclusions about which atoms matter. All
comparisons here are made in orthonormal coordinates.

**A ratio with a vanishing denominator.** The exact third derivative along density changes caused by bumps on three
different atoms is close to zero, because such bumps hardly interact. "Network / exact" is then a large and meaningless
number. V5 quotes the ratio along one response instead.

**A fixed density that was not fixed.** The first test of the dependence on atom positions fitted the same Kohn-Sham
density to two slightly shifted basis sets. The two fitted densities were not the same function of space, so the test
proved nothing. V7 uses a density with zero coefficients on the hydrogen that is moved, which makes the two inputs
describe exactly the same density.

**A random number that looked like an error.** The network seemed to miss some of the smallest molecules by tens of mHa.
For molecules with fewer than three heavy atoms the package builds the atoms' frames from randomly placed dummy atoms,
so the result depends on the random seed: four set-ups of ammonia gave energy errors from +74 to +85 mHa
(`studies/small_molecules.py`). The frame check in `probe/molecules.py` now warns about such molecules, and about
molecules in which an atom's frame is decided by rounding noise. Neither kind is in the molecule sets used here.

**A ranking that depended on two attention heads.** Switching off the attention heads that look along bonds seemed to
hurt most per head. When the same rule classified 41 heads instead of 39, the numbers changed so much that the ranking
was withdrawn. The reports say so next to the table.

**A mode number that meant something else in every molecule.** For modes 201 to 300 the network looked far better on the
held-out molecules than on the first ones. The held-out molecules are larger and have more modes, so number 200 is
softer there. Sorted by their exact stiffness, the modes of both groups agree equally well.

**Automatic differentiation three levels deep.** In PyTorch 2.4.1 (CPU), three nested backward passes through the
built-in layer norm return a wrong third derivative. The same layer written with basic operations is right (V6). V5
takes third derivatives from finite differences of Hessian-vector products.

**Testing on the training set.** The first molecules studied here were nearly all training molecules of the network. The
held-out set was added for that reason.

**A path from someone else's computer.** `mldft` 0.0.2 contains a leftover `.env` file. If `DFT_MODELS` and `DFT_DATA`
are not set, importing the package sets them to folders that exist only on a developer's machine. `probe/__init__.py`
sets both before that can happen.
