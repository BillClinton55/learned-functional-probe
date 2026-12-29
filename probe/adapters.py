"""The three objects the battery of tests talks to, written for the STRUCTURES25 network and Kohn-Sham PBE.

  Problem     one molecule: the reference solution in the network's input coordinates, the direction that must not
              be moved along (the number of electrons), which atom each input coordinate belongs to, which atoms
              are bonded, and the angular type (s, p, d, f, g) of each coordinate
  Reference   what is known exactly: value, slope and curvature of T_s + E_xc at the Kohn-Sham density, and the
              terms of the energy that are not learned (Hartree and nuclear attraction)
  Surrogate   the network: value, slope and curvature; its fixed table and its learned part; the output of each
              atom and what it responds to; its attention weights, with a switch to turn heads off; and its own
              search for the ground state

"Exact" means the Kohn-Sham PBE/6-31G(2df,p) quantity the network was trained to reproduce, in the network's own
density basis. It does not mean the exact many-electron answer.
"""
import contextlib

import numpy as np
import torch
from pyscf import gto

from mldft.ofdft.basis_integrals import get_basis_dipole
from mldft.ofdft.density_optimization import density_optimization
from mldft.ofdft.optimizer import TorchOptimizer

from probe.molecules import bonded_neighbours, find_geometry, frame_problems, kinds_of_atom, membership
from probe.system import System

ANGULAR = "spdfg"


class Problem:
    def __init__(self, network, name):
        self.xyz, self.name = find_geometry(name)
        self.system = System(network, self.xyz)
        s, mol = self.system, self.system.mol
        self.n, self.n_atoms, self.electrons = s.n, mol.natm, int(mol.nelectron)
        self.symbols = [mol.atom_pure_symbol(i) for i in range(mol.natm)]
        self.formula = "".join(
            f"{e}{self.symbols.count(e) if self.symbols.count(e) > 1 else ''}" for e in "CHNOF" if e in self.symbols
        )
        positions = mol.atom_coords(unit="Angstrom")
        self.bonded = bonded_neighbours(self.symbols, positions)
        self.kinds = kinds_of_atom(self.symbols, self.bonded)
        self.cautions = frame_problems(self.symbols, positions)
        self.membership = membership(self.name)
        sample = s.sample
        basis_index = sample.basis_function_ind.numpy()
        self.atom_of = sample.coeff_ind_to_node_ind.numpy()                                   # atom of every coordinate
        self.angular = np.asarray(sample.basis_info.l_per_basis_func)[basis_index]            # 0..4 = s, p, d, f, g
        self.shell = np.cumsum(np.asarray(sample.basis_info.shell_beginning_mask)[basis_index]) - 1
        w = s.w.numpy()
        self.w = w / np.linalg.norm(w)  # changes the number of electrons
        self.allowed = np.linalg.qr(np.concatenate([self.w[:, None], np.eye(self.n)], axis=1))[0][:, 1:self.n]
        self.p_ks = s.p0.numpy().copy()                                                       # fitted Kohn-Sham density

    def project(self, x):
        """Remove the part of a vector that would change the number of electrons."""
        return x - (x @ self.w) * self.w


class Reference:
    def __init__(self, problem):
        self.problem = problem
        s, p = problem.system, problem.p_ks
        self.total_energy, self.nuclear_repulsion = float(s.mf.e_tot), float(s.mol.energy_nuc())
        self.j = s.sample.coulomb_matrix.to(torch.float64).numpy()                 # Hartree: exactly quadratic
        self.v = s.sample.nuclear_attraction_vector.to(torch.float64).numpy()      # nuclear attraction: exactly linear
        # T_s + E_xc at the Kohn-Sham density
        self.value_target = self.total_energy - self.nuclear_repulsion - self.known_value(p)
        self.slope_target = problem.project(-self.known_slope(p))  # its slope there, from the Euler equation
        self.slope_scale = float(np.linalg.norm(self.slope_target))
        self._curvature = None

    def known_value(self, p):
        return float(0.5 * p @ self.j @ p + self.v @ p)

    def known_slope(self, p):
        return self.j @ p + self.v

    def leftover(self, slope):
        """What is left over in the Euler equation when `slope` stands in for the slope of T_s + E_xc, as a fraction of
        |J p + v|."""
        return float(np.linalg.norm(self.problem.project(slope) - self.slope_target) / self.slope_scale)

    def curvature(self):
        """The exact kinetic curvature in its own modes, softest first (minus the inverse of the Kohn-Sham response),
        the analytic PBE xc Hessian, and a formula for comparison (Thomas-Fermi + PBE xc)."""
        if self._curvature is None:
            s = self.problem.system
            simple = s.semilocal(s.p_raw, hessian=True)
            response = s.response_to_model(s.response_matrix())
            softness, modes = s.soft_modes(response)
            usable = softness > 1e-8
            self._curvature = {
                "response": response, "stiffness": 1 / softness[usable], "modes": modes[:, usable],
                "xc": s.hessian_to_model(simple["xc"][2]), "formula_kinetic": s.hessian_to_model(simple["tf"][2]),
                "formula_value": float(simple["tf"][0] + simple["xc"][0]),
                "formula_slope": s.dual(simple["tf"][1] + simple["xc"][1]).numpy()
            }
        return self._curvature

    def field(self):
        """Integrals of x, y, z with the basis functions: the push of a uniform electric field."""
        s = self.problem.system
        raw = np.asarray(get_basis_dipole(s.aux))
        return np.stack([s.dual(raw[axis]).numpy() for axis in range(3)])

    def density_difference(self, changes):
        """Integral of |density change|, in electrons, for each row of `changes` (network coordinates). An electron that
        moves from one place to another counts twice, once where it leaves and once where it arrives."""
        s = self.problem.system
        raw = s.M_inv @ np.atleast_2d(changes).T
        return sum(weights @ np.abs(ao @ raw) for ao, weights in s.grid_blocks(deriv=0))


def _watch(network):
    """Once per loaded network: record every layer's attention weights, and allow chosen heads to be forced to look
    only at their own atom. Returns the shared state."""
    state = getattr(network, "probe_state", None)
    if state is None:
        state = network.probe_state = {"masks": {}, "seen": {}, "self_edge": None}
        for k, layer in enumerate(network.net.gnn_module.g3d_layers):
            def wrapped(query_i, key_j, edge_attr, index, ptr, size_i, original=layer.compute_attention, k=k):
                alpha = original(query_i, key_j, edge_attr, index, ptr, size_i)
                mask = state["masks"].get(k)
                if mask is not None and mask.any():
                    alpha = torch.where(
                        torch.as_tensor(mask)[None, :], state["self_edge"][:, None].to(alpha.dtype), alpha
                    )
                state["seen"][k] = alpha.detach()
                return alpha
            layer.compute_attention = wrapped
    return state


class Surrogate:
    """The released network. By the authors' design its output is a fixed per-element table (their "atomic reference
    module", a constant per element plus a term linear in the density coefficients) plus a learned sum over atoms."""

    def __init__(self, network, problem):
        self.network, self.net, self.problem = network, network.net, problem
        self.sample = problem.system.sample
        self.state = _watch(network)
        self.state["self_edge"] = self.sample.edge_index[0] == self.sample.edge_index[1]
        self.state["masks"] = {}
        layers = list(self.net.gnn_module.g3d_layers)
        self.n_layers, self.n_heads = len(layers), int(layers[0].heads)
        self.trained_numbers = int(sum(p.numel() for p in self.net.parameters()))
        table = self.net.atom_ref_module
        self.fixed_numbers = int(table.t_z.numel() + 1 + table.g_z.numel())
        self.factor = float(getattr(self.net, "final_energy_factor", 1.0))

    def _tensor(self, p):
        return torch.as_tensor(np.asarray(p), dtype=torch.float64)

    def value_and_slope(self, p):
        energy, slope, _ = self.network.net_energy(self.sample, self._tensor(p))
        self.sample.coeffs = self.sample.coeffs.detach()
        return float(energy), slope.detach().numpy()

    def hessian(self, p=None):
        return self.problem.system.network_hessian(None if p is None else self._tensor(p))

    def fixed_part(self, p):
        """Value and slope of the fixed table. The slope does not depend on p, because the table is linear."""
        table = self.net.atom_ref_module
        self.sample.coeffs = self._tensor(p)
        return float(
            table.sample_forward(self.sample)
        ), table.g_z[self.sample.basis_function_ind].to(torch.float64).numpy()

    def atom_outputs(self, p):
        """The learned number of every atom and its slope with respect to all input coordinates."""
        c = self._tensor(p).clone().requires_grad_(True)
        self.sample.coeffs = c
        held = {}
        hook = self.net.energy_mlp.register_forward_hook(lambda module, inputs, output: held.__setitem__("e", output))
        try:
            with torch.enable_grad():
                self.net(self.sample)
                outputs = held["e"].reshape(-1) * self.factor
                slopes = torch.stack(
                    [torch.autograd.grad(outputs[a], c, retain_graph=True)[0] for a in range(self.problem.n_atoms)]
                )
        finally:
            hook.remove()
            self.sample.coeffs = c.detach()
        return outputs.detach().numpy(), slopes.detach().numpy()

    def attention(self, p):
        """For every layer: weights[atom, looked-at atom, head]. Each atom's weights add up to 1."""
        self.value_and_slope(p)
        source, target = self.sample.edge_index[0].numpy(), self.sample.edge_index[1].numpy()
        n, layers = self.problem.n_atoms, []
        for k in range(self.n_layers):
            alpha = self.state["seen"][k].numpy()
            weights = np.zeros((n, n, alpha.shape[1]))
            weights[target, source] = alpha
            if not np.allclose(weights.sum(axis=1), 1.0, atol=1e-6):
                weights = weights.transpose(1, 0, 2)
            assert np.allclose(weights.sum(axis=1), 1.0, atol=1e-6)
            layers.append(weights)
        return layers

    @contextlib.contextmanager
    def switched_off(self, masks):
        """Inside this block the heads marked True in masks[layer] look only at their own atom."""
        self.state["masks"] = masks
        try:
            yield
        finally:
            self.state["masks"] = {}

    def search(self, max_cycle=5000):
        """The package's own density optimisation (the paper's settings) from its own starting guess. Returns every
        step."""
        fresh = self.network.gen.get_sample_from_mol(gto.M(atom=self.problem.xyz, unit="Angstrom"))
        optimizer = TorchOptimizer(
            torch.optim.SGD, convergence_tolerance=1e-4, max_cycle=max_cycle, lr=3e-3, momentum=0.9
        )
        path = []
        density_optimization(
            fresh, fresh.mol, optimizer, self.network.factory,
            lambda step: path.append(step["coeffs"].detach().clone().to(torch.float64).numpy()),
            initialization="sad_default", disable_printing=True, disable_pbar=True
        )
        return np.array(path)

    def repeat_difference(self):
        """Set the molecule up a second time and evaluate at the same input: 0 if the network is a fixed function
        here."""
        fresh = self.network.gen.get_sample_from_mol(gto.M(atom=self.problem.xyz, unit="Angstrom"))
        p = self._tensor(self.problem.p_ks)
        return abs(self.network.total(fresh, p)[0]["e_txc"] - self.network.total(self.sample, p)[0]["e_txc"])
