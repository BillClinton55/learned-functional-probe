"""A careful minimiser of the network's own total energy, with an optional extra potential.

The package's optimiser stops at a projected gradient of 1e-4. Differences between two minima (a response to a
small field, two states next to each other) need more: this one goes on until the projected gradient is below
1e-8, and certifies every minimum by that number. Only network energies and gradients decide where the minimum
is; a Hessian is used to choose good coordinates for the search.
"""
import numpy as np
import torch
from scipy.optimize import minimize

SCALE = 0.01    # length unit of the search variables; keeps the first trial step small


class Functional:
    """The network's total energy E_net(p) + 1/2 p.J.p + lin.p on electron-conserving changes.
    All vectors are numpy arrays in the network's coordinates."""

    def __init__(self, system):
        self.system = system
        self.j = system.sample.coulomb_matrix.to(torch.float64).numpy().copy()
        self.v = system.sample.nuclear_attraction_vector.to(torch.float64).numpy().copy()
        w = system.w.numpy()
        # columns of q: an orthonormal basis of all changes that keep the number of electrons
        self.q = np.linalg.qr(
            np.concatenate([(w / np.linalg.norm(w))[:, None], np.eye(system.n)], axis=1)
        )[0][:, 1:system.n]
        self.calls = 0

    def value(self, p, lin):
        """Energy and gradient at p. `lin` is the whole linear term (nuclear attraction plus any extra potential)."""
        self.calls += 1
        s = self.system
        energy, gradient, _ = s.network.net_energy(s.sample, torch.as_tensor(p, dtype=torch.float64))
        total = float(energy) + 0.5 * float(p @ self.j @ p) + float(lin @ p)
        return total, gradient.detach().numpy() + self.j @ p + lin

    def set_hessian(self, h_net):
        a = self.q.T @ (h_net + self.j) @ self.q
        self.a = (a + a.T) / 2
        self.eigenvalues, vectors = np.linalg.eigh(self.a)
        self.white = self.q @ (vectors / np.sqrt(np.maximum(self.eigenvalues, 1e-2)))  # makes that Hessian the identity

    def linear_response(self, u):
        """x = -(H + J)^-1 u on electron-conserving changes: first-order shift of the minimum per unit strength of u."""
        return -self.q @ np.linalg.solve(self.a, self.q.T @ u)

    def minimise(self, start_point, lin, tries=4):
        """Minimum of the energy, searched from `start_point`. Returns (p, energy, size of the projected gradient).
        The search is restarted from where it stopped (up to `tries` times) until that size is below 1e-8."""
        p = start_point
        for _ in range(tries):
            p, e, size = self._minimise_once(p, lin)
            if size < 1e-8:
                break
        return p, e, size

    def _minimise_once(self, start_point, lin):
        e0, _ = self.value(start_point, lin)

        def fun(z):
            e, g = self.value(start_point + SCALE * (self.white @ z), lin)
            return e - e0, SCALE * (self.white.T @ g)

        res = minimize(fun, np.zeros(self.white.shape[1]), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=1500, maxfun=4000, gtol=1e-12, ftol=1e-17, maxcor=30))
        p = start_point + SCALE * (self.white @ res.x)
        e, g = self.value(p, lin)
        size = float(np.linalg.norm(self.q.T @ g))
        for _ in range(40):          # polish: Newton-like steps with the fixed Hessian, kept only while they help
            if size < 1e-9:
                break
            trial = p - self.q @ np.linalg.solve(self.a, self.q.T @ g)
            e_t, g_t = self.value(trial, lin)
            size_t = float(np.linalg.norm(self.q.T @ g_t))
            if size_t >= size:
                break
            p, e, g, size = trial, e_t, g_t, size_t
        return p, e, size
