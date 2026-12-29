"""Does the network's energy have a second minimum next to its ground state?

For each hydrogen: lower an attractive Gaussian potential on it step by step (each minimum started from the previous
one), remove it, and minimise again. If the search does not return to where it started, the end point is a candidate for
a second minimum. The first candidate is then certified with the Hessian taken at that point (projected gradient, and
the lowest curvature on electron-conserving changes), and the package's own optimiser is started there.

Nothing of the kind is expected of the exact functional for a closed-shell molecule like this. A second minimum does not
affect the network's energy predictions when the energy difference is far below its accuracy; it shows that the density
it predicts can depend on where the search starts. The search is not exhaustive: finding none does not show that there
is none.

Run: python -m studies.extra_minima [molecule]
Output: results/studies/extra_minima_<molecule>.json
"""
import json
import sys
import time

import numpy as np
import torch
from pyscf import gto

from mldft.ofdft.density_optimization import density_optimization
from mldft.ofdft.optimizer import TorchOptimizer

from probe.minimise import Functional
from probe.molecules import find_geometry
from probe.network import Network
from probe.paths import RESULTS
from probe.system import System

DEPTHS = (-0.002, -0.004, -0.006, -0.008, -0.010, -0.012)      # Hartree

if __name__ == "__main__":
    path, name = find_geometry(sys.argv[1] if len(sys.argv) > 1 else "gdb_14")
    t0 = time.time()
    network = Network()
    system = System(network, path)
    hydrogens = [i for i in range(system.mol.natm) if system.mol.atom_symbol(i) == "H"]
    net = Functional(system)
    net.set_hessian(system.network_hessian())
    p1, e1, g1 = net.minimise(system.p0.numpy().copy(), net.v)

    def density_difference(a, b):
        """Integral of the absolute difference of two densities, divided by the number of electrons."""
        change = system.M_inv @ (a - b)
        return float(sum(w @ np.abs(ao @ change) for ao, w in system.grid_blocks(deriv=0))) / system.mol.nelectron

    out, candidate = {"molecule": name, "hydrogens": {}}, None
    for h in hydrogens:
        _, bump_raw = system.bump(system.mol.atom_coords()[h])
        u, p = system.dual(bump_raw).numpy(), p1.copy()
        for depth in DEPTHS:
            p, _, _ = net.minimise(p, net.v + depth * u)
        p2, e2, g2 = net.minimise(p, net.v)
        different = float(np.linalg.norm(p2 - p1)) > 1e-3
        out["hydrogens"][f"H{h}"] = {
            "different_state": different, "distance": float(np.linalg.norm(p2 - p1)),
            "energy_above_mHa": 1000 * (e2 - e1), "projected_gradient": g2
        }
        print(
            f"push on H{h} and release: {'A DIFFERENT STATE' if different else 'back at the ground state'}, "
            f"{1000 * (e2 - e1):+.4f} mHa, distance {np.linalg.norm(p2 - p1):.5f}, projected gradient {g2:.0e}   "
            f"[{time.time() - t0:.0f} s]", flush=True
        )
        if different and candidate is None:
            candidate = (h, p2)

    if candidate is not None:
        h, rough = candidate
        local = Functional(system)
        local.set_hessian(system.network_hessian(torch.as_tensor(rough)))
        p2, e2, g2 = local.minimise(rough, local.v)
        local.set_hessian(system.network_hessian(torch.as_tensor(p2)))
        sample = network.gen.get_sample_from_mol(gto.M(atom=path, unit="Angstrom"))
        optimizer = TorchOptimizer(torch.optim.SGD, convergence_tolerance=1e-6, max_cycle=8000, lr=3e-3, momentum=0.9)
        density_optimization(
            sample, sample.mol, optimizer, network.factory, lambda state: None,
            initialization=torch.as_tensor(rough, dtype=torch.float64), disable_printing=True, disable_pbar=True
        )
        package = sample.coeffs.detach().numpy()
        c = out["certified"] = {
            "found_by_pushing_on": f"H{h}", "projected_gradient": g2,
            "lowest_curvature_Ha": float(local.eigenvalues.min()), "energy_above_mHa": 1000 * (e2 - e1),
            "density_difference_to_ground_state": density_difference(p2, p1),
            "density_error_of_ground_state": density_difference(p1, system.p0.numpy()),
            "package_optimiser_ends_at_distance_from_it": float(np.linalg.norm(package - p2)),
            "package_optimiser_ends_at_distance_from_ground_state": float(np.linalg.norm(package - p1))
        }
        print(
            f"certified at the state itself: projected gradient {g2:.0e}, lowest curvature "
            f"{c['lowest_curvature_Ha']:+.3f} Ha, {c['energy_above_mHa']:+.4f} mHa above the ground state, "
            f"density {c['density_difference_to_ground_state']:.2%} away from it (which is itself "
            f"{c['density_error_of_ground_state']:.2%} away from the fitted Kohn-Sham density); "
            "the package's optimiser started there stays there: "
            f"{c['package_optimiser_ends_at_distance_from_it'] < 1e-3}"
        )
    folder = RESULTS / "studies"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"extra_minima_{name}.json").write_text(json.dumps(out, indent=1) + "\n")
