"""V8: the network's response to a uniform electric field (its dipole polarisability).

CLAIM
  When the network's own total energy is minimised in a small uniform electric field, the dipole moment it induces is
  more than twice the Kohn-Sham one. The response to a local potential (a Gaussian bump on a bond) is right to within
  25%. The excess appears when density changes outside the softest modes of the exact response are allowed to move:
  there the network's Hessian is far too soft (V4).

HOW THE RIGHT ANSWER IS KNOWN
  Kohn-Sham PBE/6-31G(2df,p) in the same field: polarisability = -(change of the integral of x rho) / field, from two
  runs with opposite fields. No density fitting and no response matrix are involved.

WHAT IT DOES
  1. Dipole integrals of the density basis functions two ways (analytic, and on the grid).
  2. Kohn-Sham polarisability along x, y, z from the density matrices, and again from the fitted densities.
  3. Network, route 1 (linear response): its Hessian H at the fitted Kohn-Sham density; solve (H + J) x = -u on
     electron-conserving changes. probe.run uses this route.
  4. Network, route 2 (direct minimisation): minimise E_net(p) + 1/2 p.J.p + (v + f u).p for field strengths 0, +f, -f.
     Only network energies and gradients decide the answer; every minimum is certified by its projected gradient.
  5. Network, route 3: the package's own optimiser with the paper's settings from its own initial guess (x axis only).
  6. Control: steps 2 and 4 for local Gaussian bumps, one on a bond (scored) and one on a hydrogen (reported, each sign
     separately, because the network's response there can depend on the sign).
  7. Where the excess comes from: the polarisability when only the k softest modes of the exact response may move, with
     the network's Hessian and with the exact one; and the exact response matrix with all modes against Kohn-Sham.

ABOUT THE PASS MARKS
  They were written down before the first run on ethanol, after a separate calculation on three other molecules had
  given ratios of 2.6 to 3.5. Dimethyl ether misses the mark on the 50 softest modes; that is a result, not an error.

PASS IF  integrals agree to 1e-4; fitted densities give the Kohn-Sham polarisability to 2%; Kohn-Sham at f and f/2
         agrees to 0.5%; H + J is positive on electron-conserving changes; every minimum has a projected gradient below
         1e-6; routes 1 and 2 agree to 10%; the network at f and f/2 agrees to 3%; CLAIM: network / Kohn-Sham above 2
         along every axis, and above 2 with the package's optimiser; bump on a bond within 25%; with only the 50 softest
         exact modes free the network is within 25% of the exact Hessian on every axis; the exact Hessian with all modes
         free gives the Kohn-Sham polarisability to 12%.

Run: python -m validation.v8_field_response [molecule]
"""
import sys
import time

import numpy as np
import torch
from pyscf import gto

from mldft.ml.data.components.basis_transforms import transform_tensor_with_sample
from mldft.ml.data.components.of_data import Representation
from mldft.ofdft.basis_integrals import get_basis_dipole
from mldft.ofdft.density_optimization import density_optimization
from mldft.ofdft.optimizer import TorchOptimizer

from probe.minimise import Functional
from probe.system import System
from validation.checklist import start

FIELD = 1e-3    # field strength, atomic units
BUMP = 0.01     # height of the local bumps, Hartree


def dipole_on_grid(system):
    """u[axis, k] = integral of r_axis times density basis function k, by numerical integration."""
    out, first = np.zeros((3, system.n)), 0
    coords = system.mf.grids.coords
    for ao, w in system.grid_blocks(deriv=0):
        out += (coords[first:first + len(w)] * w[:, None]).T @ ao
        first += len(w)
    return out


def kohn_sham_pair(system, v_ao, strength):
    """Two Kohn-Sham runs with +-strength * v. Returns the changes of the density matrix and of the fitted coefficients
    per unit strength, and both density matrices."""
    plus = system.kohn_sham(extra=strength * v_ao, dm0=system.dm0)
    minus = system.kohn_sham(extra=-strength * v_ao, dm0=system.dm0)
    dm_p, dm_m = np.array(plus.make_rdm1()), np.array(minus.make_rdm1())
    fitted = (np.asarray(system.fit(dm_p)) - np.asarray(system.fit(dm_m))) / (2 * strength)
    return (dm_p - dm_m) / (2 * strength), fitted, (dm_p, dm_m)


def network_pair(net, p_star, u, strength):
    """The network's minimum with +-strength * u added. Returns the first-order response, the largest projected gradient
    and both minima."""
    p_plus, _, g_plus = net.minimise(p_star, net.v + strength * u)
    p_minus, _, g_minus = net.minimise(p_star, net.v - strength * u)
    return (p_plus - p_minus) / (2 * strength), max(g_plus, g_minus), (p_plus, p_minus)


def package_optimiser(network, path, u_raw, strength):
    """The package's own density optimisation (the paper's QM9 settings) with strength * u added to the nuclear
    attraction. Returns (u.p, converged, steps)."""
    sample = network.gen.get_sample_from_mol(gto.M(atom=path, unit="Angstrom"))
    u_model = transform_tensor_with_sample(sample, torch.as_tensor(u_raw, dtype=torch.float64), Representation.GRADIENT)
    sample.nuclear_attraction_vector = sample.nuclear_attraction_vector + strength * u_model
    steps = []
    optimizer = TorchOptimizer(torch.optim.SGD, convergence_tolerance=1e-4, max_cycle=5000, lr=3e-3, momentum=0.9)
    _, _, converged, _ = density_optimization(
        sample, sample.mol, optimizer, network.factory, lambda state: steps.append(state["gradient_norm"]),
        initialization="sad_default", disable_printing=True, disable_pbar=True
    )
    return float(u_model @ sample.coeffs.detach()), bool(converged), len(steps)


if __name__ == "__main__":
    path, report, network, out = start("V8 field response", sys.argv)
    t0 = time.time()
    say = lambda text: print(f"   {text}   [{time.time() - t0:.0f} s]", flush=True)      # noqa: E731
    system = System(network, path)
    net, n = Functional(system), system.n

    # ---- dipole integrals and Kohn-Sham polarisability ---------------------------------------------
    u_raw, u_grid = np.asarray(get_basis_dipole(system.aux)), dipole_on_grid(system)
    error_dipole = max(float(np.linalg.norm(u_raw[a] - u_grid[a]) / np.linalg.norm(u_raw[a])) for a in range(3))
    report.check(
        "dipole integrals of the density basis: analytic against grid", error_dipole < 1e-4,
        f"largest relative difference {error_dipole:.1e}"
    )
    u = np.stack([system.dual(u_raw[a]).numpy() for a in range(3)])       # network coordinates
    x_ao = system.mol.intor_symmetric("int1e_r", comp=3)
    alpha_ks, alpha_fit = np.zeros(3), np.zeros(3)
    for a in range(3):
        d_dm, d_fit, _ = kohn_sham_pair(system, x_ao[a], FIELD)
        alpha_ks[a], alpha_fit[a] = -float(np.einsum("ij,ij->", d_dm, x_ao[a])), -float(u_raw[a] @ d_fit)
    half, _, _ = kohn_sham_pair(system, x_ao[0], FIELD / 2)
    alpha_half = -float(np.einsum("ij,ij->", half, x_ao[0]))
    say(f"Kohn-Sham polarisability xx yy zz {alpha_ks.round(3)} a.u.")
    fit_error = float(np.max(np.abs(alpha_fit / alpha_ks - 1)))
    report.check(
        "the fitted densities give the Kohn-Sham polarisability", fit_error < 0.02,
        f"largest difference {100 * fit_error:.2f}%"
    )
    report.check(
        "Kohn-Sham response is linear at this field", abs(alpha_half / alpha_ks[0] - 1) < 0.005,
        f"xx at f = {FIELD:g}: {alpha_ks[0]:.4f}, at f/2: {alpha_half:.4f}"
    )

    # ---- the network: linear response, then direct minimisation ---------------------------------------
    h_net = system.network_hessian()
    net.set_hessian(h_net)
    lowest = float(net.eigenvalues.min())
    report.check(
        "the network's Hessian plus J is positive on electron-conserving changes", lowest > 0,
        f"lowest eigenvalue {lowest:.3f} Ha"
    )
    alpha_lin = np.array([-float(u[a] @ net.linear_response(u[a])) for a in range(3)])
    say(f"network, linear response {alpha_lin.round(3)}")
    p_star, e_star, worst = net.minimise(system.p0.numpy().copy(), net.v)
    alpha_net = np.zeros(3)
    for a in range(3):
        x, g, _ = network_pair(net, p_star, u[a], FIELD)
        alpha_net[a], worst = -float(u[a] @ x), max(worst, g)
    x, g, _ = network_pair(net, p_star, u[0], FIELD / 2)
    alpha_net_half, worst, ratio = -float(u[0] @ x), max(worst, g), alpha_net / alpha_ks
    say(f"network, direct minimisation {alpha_net.round(3)}")
    report.check("every minimum in a field is converged", worst < 1e-6, f"largest projected gradient {worst:.1e}")
    report.check(
        "linear response and direct minimisation agree", float(np.max(np.abs(alpha_lin / alpha_net - 1))) < 0.10,
        f"ratio per axis {(alpha_lin / alpha_net).round(3)}"
    )
    report.check(
        "the network's response is linear at this field", abs(alpha_net_half / alpha_net[0] - 1) < 0.03,
        f"xx at f: {alpha_net[0]:.3f}, at f/2: {alpha_net_half:.3f}"
    )
    report.check(
        "CLAIM: the network's polarisability is more than twice the Kohn-Sham one on every axis",
        bool(np.all(ratio > 2)),
        f"network / Kohn-Sham: xx {ratio[0]:.2f}, yy {ratio[1]:.2f}, zz {ratio[2]:.2f}; mean polarisability "
        f"{alpha_net.mean():.2f} against {alpha_ks.mean():.2f} a.u."
    )

    # ---- control: local bumps ---------------------------------------------------------------------
    coords, symbols = system.mol.atom_coords(), [system.mol.atom_symbol(i) for i in range(system.mol.natm)]
    heavy = [i for i, sym in enumerate(symbols) if sym != "H"]
    i, j = min(
        ((i, j) for i in heavy for j in heavy if i < j), key=lambda ij: np.linalg.norm(coords[ij[0]] - coords[ij[1]])
    )
    hydrogen = symbols.index("H")
    bumps = []
    for label, centre in (
        (f"bond {symbols[i]}{i}-{symbols[j]}{j}", (coords[i] + coords[j]) / 2), (f"atom H{hydrogen}", coords[hydrogen])
    ):
        v_ao, ub_raw = system.bump(centre)
        d_dm, _, (dm_p, dm_m) = kohn_sham_pair(system, v_ao, BUMP)
        ub = system.dual(ub_raw).numpy()
        x, g, (p_plus, p_minus) = network_pair(net, p_star, ub, BUMP)
        ks_sides = [
            -float(np.einsum("ij,ij->", dm_p - system.dm0, v_ao)) / BUMP,
            -float(np.einsum("ij,ij->", system.dm0 - dm_m, v_ao)) / BUMP
        ]
        net_sides = [-float(ub @ (p_plus - p_star)) / BUMP, -float(ub @ (p_star - p_minus)) / BUMP]
        bumps.append(
            {
                "bump": label, "ratio": -float(ub @ x) / -float(np.einsum("ij,ij->", d_dm, v_ao)),
                "ratio_repulsive": net_sides[0] / ks_sides[0], "ratio_attractive": net_sides[1] / ks_sides[1],
                "gradient": g
            }
        )
        say(
            f"bump on {label}: network / Kohn-Sham response energy {bumps[-1]['ratio']:.3f} (repulsive "
            f"{bumps[-1]['ratio_repulsive']:.3f}, attractive {bumps[-1]['ratio_attractive']:.3f})"
        )
    report.check(
        "control: the response to a bump on a bond is right",
        abs(bumps[0]["ratio"] - 1) < 0.25 and bumps[0]["gradient"] < 1e-6,
        f"network / Kohn-Sham {bumps[0]['ratio']:.3f} on the bond; not scored, on a hydrogen: "
        f"{bumps[1]['ratio_repulsive']:.2f} for a repulsive bump of {BUMP} Ha, "
        f"{bumps[1]['ratio_attractive']:.2f} for an attractive one"
    )

    # ---- where the excess comes from ------------------------------------------------------------------
    r_model = system.response_to_model(system.response_matrix())
    softness, modes = system.soft_modes(r_model)
    h_xc = system.hessian_to_model(system.semilocal(system.p_raw, hessian=True)["xc"][2])
    by_modes = []
    for k in [m for m in (10, 25, 50, 100, 200, 300) if softness[m - 1] > 1e-8]:
        b = modes[:, :k]
        ub = b.T @ u.T
        a_net, a_exact = b.T @ (h_net + net.j) @ b, np.diag(1 / softness[:k]) + b.T @ (h_xc + net.j) @ b
        with_net = np.array([float(ub[:, a] @ np.linalg.solve(a_net, ub[:, a])) for a in range(3)])
        with_exact = np.array([float(ub[:, a] @ np.linalg.solve(a_exact, ub[:, a])) for a in range(3)])
        by_modes.append(
            {
                "k": k, "exact_stiffness_of_mode_k_Ha": float(1 / softness[k - 1]), "network": with_net.tolist(),
                "exact": with_exact.tolist()
            }
        )
    alpha_coupled = np.array(
        [-float(u[a] @ np.linalg.solve(np.eye(n) - r_model @ (net.j + h_xc), r_model @ u[a])) for a in range(3)]
    )
    at_50 = next(r for r in by_modes if r["k"] == 50)
    ratio_50 = np.array(at_50["network"]) / np.array(at_50["exact"])
    report.check(
        "with only the 50 softest exact modes free the network agrees with the exact Hessian",
        float(np.max(np.abs(ratio_50 - 1))) < 0.25, f"network / exact per axis: {ratio_50.round(3)}"
    )
    report.check(
        "the exact response matrix with all modes free gives the Kohn-Sham polarisability",
        float(np.max(np.abs(alpha_coupled / alpha_ks - 1))) < 0.12,
        f"response matrix / Kohn-Sham runs: {(alpha_coupled / alpha_ks).round(3)}"
    )

    # ---- the package's own optimiser --------------------------------------------------------------------
    (up, ok_p, steps_p), (um, ok_m, steps_m) = (
        package_optimiser(network, path, u_raw[0], sign * FIELD) for sign in (1, -1)
    )
    alpha_package = -(up - um) / (2 * FIELD)
    say(f"package optimiser: xx {alpha_package:.3f}, steps {steps_p - 1} and {steps_m - 1}")
    report.check(
        "the package's own optimiser gives the same excess", ok_p and ok_m and alpha_package / alpha_ks[0] > 2,
        f"network / Kohn-Sham along x: {alpha_package / alpha_ks[0]:.2f} (direct minimisation here: {ratio[0]:.2f})"
    )

    report.number("alpha_kohn_sham", alpha_ks.tolist())
    report.number("alpha_network_minimised", alpha_net.tolist())
    report.number("alpha_network_linear_response", alpha_lin.tolist())
    report.number("alpha_exact_response_matrix", alpha_coupled.tolist())
    report.number("alpha_package_optimiser_xx", alpha_package)
    report.number("ratio_network_to_kohn_sham", ratio.tolist())
    report.number("by_modes_free", by_modes)
    report.number("bumps", bumps)
    report.close(out)
