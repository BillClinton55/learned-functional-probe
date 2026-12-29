# Methods

How each quantity is defined and where the exact values come from. Atomic units throughout (1 Ha = 27.2 eV = 627.5
kcal/mol, 1 mHa = 0.63 kcal/mol).

## The objects

The network represents a density by coefficients **p** in an atom-centred Gaussian basis, ρ(r) = Σ_μ p_μ ω_μ(r). It
returns E_TXC(**p**), an approximation to T_s + E_xc: the kinetic energy of the non-interacting Kohn-Sham electrons plus
the PBE exchange-correlation energy. The rest of the electronic energy is known exactly in this basis:

```math
E(\mathbf p) = E_{TXC}(\mathbf p) + \tfrac12\,\mathbf p^{T} J\,\mathbf p + \mathbf v\cdot\mathbf p
```

J is the Coulomb repulsion between basis functions and **v** the attraction of each one to the nuclei. With **w** the
integrals of the basis functions, **w·p** is the number of electrons.

**"Exact" in this repository** means the Kohn-Sham PBE/6-31G(2df,p) quantity the network was trained to reproduce,
expressed in the network's own density basis. It does not mean the exact many-electron answer.

**Coordinates.** All comparisons are made in the network's own input coordinates: coefficients in frames attached to the
atoms, then orthonormalised over the whole molecule. There the squared length of a coefficient vector is the integral of
the squared density. In raw coefficients such comparisons mean little, because nearly redundant basis functions have
large coefficients that cancel.

**Density differences** are integrals of the absolute difference, ∫|ρ₁ − ρ₂|, divided by the number of electrons. An
electron that moves from one place to another counts twice.

## Value

The Kohn-Sham total energy minus the nuclear repulsion, Hartree and nuclear-attraction terms gives the exact T_s + E_xc
at the fitted Kohn-Sham density. The density is fitted with the package's own procedure, the one used for its training
data.

## Slope

The ground state minimises E(**p**) at a fixed number of electrons, so the exact functional satisfies the Euler equation
at the Kohn-Sham density:

```math
\nabla E_{TXC}(\mathbf p) + J\,\mathbf p + \mathbf v = \mu\,\mathbf w
```

The slope of the unknown functional is therefore known at this one point. "Slope left over" is
|P(∇E + J**p** + **v**)| / |P(J**p** + **v**)|, where P removes the direction **w** that changes the number of electrons.

## Curvature

For non-interacting electrons the Euler equation reads δT_s/δρ(r) + v_s(r) = μ. Differentiating it once more gives

```math
\frac{\delta^2 T_s}{\delta\rho(\mathbf r)\,\delta\rho(\mathbf r')} = -\chi_s^{-1}(\mathbf r,\mathbf r'),\qquad
\chi_s(\mathbf r,\mathbf r') = 4\sum_i^{\mathrm{occ}}\sum_a^{\mathrm{empty}}\frac{\phi_i(\mathbf r)\phi_a(\mathbf r)\,\phi_i(\mathbf r')\phi_a(\mathbf r')}{\varepsilon_i-\varepsilon_a}
```

on changes that keep the number of electrons. The exact kinetic Hessian is minus the inverse of the response matrix
built from the Kohn-Sham orbitals. The network's kinetic Hessian is its Hessian (automatic differentiation) minus the
analytic PBE exchange-correlation Hessian.

Both are compared in the eigenmodes of the exact response, ordered from **soft** (the density moves easily) to
**stiff**. On the 50 softest modes the error is |K_net − K_exact| / |K_exact| in two pictures: for the stiffness
matrices themselves, and for their inverses (softness). The first is dominated by the stiffer of the 50 modes, the
second by the softest.

The number of a mode has no meaning across molecules, because a larger molecule has more modes of every kind: its 50
softest are a softer selection. The held-out molecules are larger than the first ones, so their somewhat smaller errors
on the 50 modes are partly an effect of size. To describe how the agreement fades,
[`results/summary.md`](../results/summary.md) therefore sorts the modes by their exact stiffness.

The exact response is checked against real perturbed Kohn-Sham calculations (V3) and against the Kohn-Sham
polarisability (V8). For the stiffest modes the "exact stiffness" is largely a property of the two finite basis sets.

## Response to a field

A uniform field f along x adds f **u·p** to the energy, with **u** the integrals of x with the basis functions. The
Euler equation with and without the field gives, on changes that keep the number of electrons,

```math
\alpha = \mathbf u\cdot(H+J)^{-1}\,\mathbf u
```

where H is the Hessian of E_TXC. The response is the push divided by the curvature, so a curvature that is too small
lets the density move too far. The minimum itself is not affected, because it is fixed by the slope. `probe.run` uses
this linear response for every molecule. V8 checks it for three molecules against direct minimisation of the network's
energy in a field, against the package's own optimiser, and against finite-field Kohn-Sham runs.

## Third derivative

With potentials switched on around three atoms, the mixed third derivative of the ground-state energy is a contraction
of second-order density changes, and it equals the third derivative of the exact T_s + E_xc along the first-order
density changes. V5 obtains it from Kohn-Sham runs in four ways that agree, and the network's value from finite
differences of Hessian-vector products.

## Inside the network

By the authors' design the output is the sum of two parts. The first is a fixed **atomic reference table**, computed
from the training data and not trained: a term linear in the density coefficients (the average slope for every basis
function of every element) and constants (one per element, one overall) fitted to the training energies. The second is a
**learned sum over atoms** computed by four attention layers. `probe.run` evaluates the table by itself, differentiates
each atom's learned output with respect to the density, records the attention weights, and measures what breaks when
attention heads are forced to look only at their own atom.

## The library test

What has to be added to the fixed table's slope is known on every atom from Kohn-Sham alone. `probe.library` replaces it
by the average over atoms of the same kind (element and bonded neighbours) in the other molecules, and measures the
slope left over in the molecule that was left out.

## Which molecules the network has seen

The authors' split file is part of a 249 GB data release and was not read. `probe/molecules.py` rebuilds the split from
their published code (same procedure, same random seed). Two things support it: the paper describes a random 80:10:10
split of 133,885 molecules, and the rebuilt test set has the 13,389 molecules of the authors' evaluation settings. It
remains a reconstruction. It assumes that every one of the 133,885 molecules has a label file; if one were missing, the
whole assignment would change.
