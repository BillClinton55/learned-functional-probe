"""V7: the network's energy depends on the atom positions even when the density is held fixed.

CLAIM
  The released network is given the density coefficients AND the atom positions. Its energy changes when one hydrogen's
  position is changed while the density, as a function of space, stays exactly the same. A functional of the density
  alone cannot do that. This is a known property of the model's design (positions are an input), not a hidden defect;
  the test measures how large the dependence is.

WHY IT IS EVIDENCE
  Part A (baseline). The same molecule rebuilt, rotated and shifted in space, or listed with its atoms in reverse order
          must give the same network energy. This sets the size of numerical noise.
  Part B (the claim). Take a density whose coefficients on ONE hydrogen's basis functions are all zero. Functions with
          zero coefficient contribute nothing, so the same coefficient vector describes the identical function of space
          wherever those functions are centred. Move that hydrogen by 0.02 or 0.05 bohr and evaluate the network again
          with the same coefficients. The script verifies that the density is identical: values on a grid, Hartree
          energy, electron count, Thomas-Fermi + xc energy. Two such densities are used: (i) the Kohn-Sham density
          fitted without that hydrogen's functions, (ii) the ordinary fit with that hydrogen's coefficients deleted.

LIMIT
  Both densities lack density near that hydrogen and are unlike anything the network was trained on. The existence of
  the dependence is rigorous; its size for ordinary densities is not measured here.

PASS IF  Part A: every change is below 0.05 mHa. Part B: the two inputs describe the same density (largest difference on
         the grid below 1e-10, Hartree energies equal to 1e-6 mHa) and for at least one hydrogen the network's energy
         changes by more than 1 mHa at 0.05 bohr with both densities. All hydrogens tried are reported, including any
         that show no effect. The 1 mHa mark was chosen after first results were known.

Run: python -m validation.v7_density_only [molecule]
"""
import sys

import numpy as np
import torch
from pyscf import df, dft, gto

from mldft.datagen.methods.density_fitting import get_density_fitting_function
from mldft.ml.data.components.basis_transforms import transform_tensor_with_sample
from mldft.ml.data.components.of_data import Representation
from mldft.ofdft.basis_integrals import (
    get_coulomb_matrix, get_normalization_vector, get_nuclear_attraction_matrix, get_nuclear_attraction_vector
)

from probe.system import C_TF, FLOOR, FUNCTIONAL, System
from validation.checklist import start

BOHR = 0.52917721092


def random_rotation(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def at_ks_density(network, atoms):
    system = System(network, atoms)
    return system.energy(system.p0), float(system.mf.e_tot), system


def network_energy(network, sample, p_raw):
    """Network energy for raw density coefficients p_raw on the density basis of `sample`."""
    p = transform_tensor_with_sample(
        sample, torch.as_tensor(np.asarray(p_raw), dtype=torch.float64), Representation.VECTOR
    )
    energy = network.net_energy(sample, p)[0].item()
    sample.coeffs = p.detach()
    return energy


def on_grid(aux, p_raw, grid):
    """Density values on the grid, and the Thomas-Fermi + PBE xc energy of that density."""
    coords, weights = grid
    simple, rho_all = 0.0, []
    for first in range(0, len(weights), 6000):
        ao = dft.numint.eval_ao(aux, coords[first:first + 6000], deriv=1)
        rho4 = np.einsum("xgm,m->xg", ao, p_raw)
        mask = rho4[0] > FLOOR
        w = weights[first:first + 6000]
        exc = dft.libxc.eval_xc(FUNCTIONAL, rho4 * mask, spin=0, deriv=0)[0]
        simple += float((w * mask * (C_TF * np.where(mask, rho4[0], 1.0) ** (5 / 3) + rho4[0] * exc)).sum())
        rho_all.append(rho4[0])
    return np.concatenate(rho_all), simple


if __name__ == "__main__":
    path, report, network, out = start("V7 density only", sys.argv)
    mol0 = gto.M(atom=path, unit="Angstrom")
    symbols = [mol0.atom_symbol(i) for i in range(mol0.natm)]
    coords = mol0.atom_coords()          # bohr
    as_angstrom = lambda c: [(sym, tuple(x * BOHR)) for sym, x in zip(symbols, c)]  # noqa: E731
    new_sample = lambda c: network.gen.get_sample_from_mol(         # noqa: E731
        gto.M(atom=[(sym, tuple(x)) for sym, x in zip(symbols, c)], unit="Bohr")
    )

    # ---- Part A: things that must not matter -------------------------------------------------
    base_e, base_ks, system = at_ks_density(network, as_angstrom(coords))
    rng = np.random.default_rng(7)
    changes = {}
    for label, c in {
        "rebuilt": coords,
        **{f"rotated and shifted {k}": coords @ random_rotation(rng).T + np.array([0.6, -0.4, 1.0]) for k in (1, 2)}
    }.items():
        e, ks, _ = at_ks_density(network, as_angstrom(c))
        changes[label] = (1000 * (e - base_e), 1000 * (ks - base_ks))
    e, ks, _ = at_ks_density(network, as_angstrom(coords)[::-1])
    changes["atoms in reverse order"] = (1000 * (e - base_e), 1000 * (ks - base_ks))
    report.check(
        "Part A: the same molecule rebuilt, rotated or reordered gives the same network energy",
        max(abs(v[0]) for v in changes.values()) < 0.05,
        "; ".join(f"{k}: network {v[0]:+.4f} mHa (Kohn-Sham itself {v[1]:+.4f})" for k, v in changes.items())
    )

    # ---- Part B: identical density, one hydrogen moved ----------------------------------------------
    mol_ks, dm0 = system.mol, system.dm0
    grid = (system.mf.grids.coords, system.mf.grids.weights)
    sample_a = new_sample(coords)
    aux_a = sample_a.mol
    coulomb_a, w_a = get_coulomb_matrix(aux_a), get_normalization_vector(aux_a)
    # Coulomb integrals of the Kohn-Sham density
    b_a = np.einsum("pqm,pq->m", df.incore.aux_e2(mol_ks, aux_a, intor="int3c2e"), dm0)
    p_std = np.asarray(
        get_density_fitting_function(
            "hartree+external_mofdft", mol_ks, aux_a, coulomb_a, get_nuclear_attraction_matrix(mol_ks),
            get_nuclear_attraction_vector(aux_a)
        )(dm0)
    )
    slices = aux_a.aoslice_by_atom()
    hydrogens = [i for i, sym in enumerate(symbols) if sym == "H"]
    chosen = sorted({hydrogens[0], hydrogens[len(hydrogens) // 2], hydrogens[-1]})
    rows = []
    for atom in chosen:
        neighbour = int(
            np.argmin([np.linalg.norm(coords[atom] - coords[j]) if j != atom else np.inf for j in range(mol0.natm)])
        )
        on_atom = np.zeros(aux_a.nao, dtype=bool)
        on_atom[slices[atom, 2]:slices[atom, 3]] = True
        rest = np.where(~on_atom)[0]
        refit = np.zeros(aux_a.nao)
        # (i) fitted without this hydrogen's functions
        refit[rest] = np.linalg.solve(coulomb_a[np.ix_(rest, rest)], b_a[rest])
        deleted = np.where(on_atom, 0.0, p_std)  # (ii) ordinary fit, this hydrogen's coefficients deleted
        for step in (0.02, 0.05):
            shifted = coords.copy()
            shifted[atom, 0] += step
            sample_b = new_sample(shifted)
            aux_b = sample_b.mol
            coulomb_b, w_b = get_coulomb_matrix(aux_b), get_normalization_vector(aux_b)
            for label, p in (("fitted without it", refit), ("coefficients deleted", deleted)):
                (rho_a, simple_a), (rho_b, simple_b) = on_grid(aux_a, p, grid), on_grid(aux_b, p, grid)
                row = {
                    "atom": f"H{atom} on {symbols[neighbour]}{neighbour}", "density": label, "step_bohr": step,
                    "network_change_mHa": 1000 * (
                        network_energy(network, sample_b, p) - network_energy(network, sample_a, p)
                    ), "largest_density_difference": float(np.abs(rho_b - rho_a).max()),
                    "hartree_change_mHa": 1000 * 0.5 * float(p @ coulomb_b @ p - p @ coulomb_a @ p),
                    "electron_change": float((w_b - w_a) @ p), "tf_xc_change_mHa": 1000 * (simple_b - simple_a),
                    "electrons": float(w_a @ p)
                }
                rows.append(row)
                print(
                    f"   {row['atom']:9s} {label:21s} {step:4.2f} bohr | network "
                    f"{row['network_change_mHa']:+8.3f} mHa | density difference "
                    f"{row['largest_density_difference']:.1e}, Hartree {row['hartree_change_mHa']:+.1e} mHa, "
                    f"electrons {row['electron_change']:+.1e}, TF + xc {row['tf_xc_change_mHa']:+.1e} mHa | "
                    f"{row['electrons']:.3f} of {mol0.nelectron} electrons", flush=True
                )
    report.check(
        "Part B: the two inputs describe the same density",
        max(
            r["largest_density_difference"] for r in rows
        ) < 1e-10 and max(abs(r["hartree_change_mHa"]) for r in rows) < 1e-6,
        f"largest density difference on the grid {max(r['largest_density_difference'] for r in rows):.1e}, "
        f"largest Hartree change {max(abs(r['hartree_change_mHa']) for r in rows):.1e} mHa"
    )
    big = {a: [r for r in rows if r["atom"].startswith(f"H{a} ") and r["step_bohr"] == 0.05] for a in chosen}
    report.check(
        "Part B, CLAIM: the network's energy changes although the density is identical",
        any(all(abs(r["network_change_mHa"]) > 1 for r in rs) for rs in big.values()),
        "0.05 bohr: " + "; ".join(
            f"{rs[0]['atom']}: " + ", ".join(f"{r['network_change_mHa']:+.2f} mHa ({r['density']})" for r in rs)
            for rs in big.values()
        )
    )
    report.number("part_a_changes_mHa", changes)
    report.number("part_b", rows)
    report.close(out)
