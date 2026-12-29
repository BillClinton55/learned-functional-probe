"""One molecule: the network's view of it, its Kohn-Sham reference, and the exact quantities derived from that.

THE OBJECTS
  network      the released STRUCTURES25 checkpoint 'trained-on-qm9'. It returns E_TXC = T_s + E_xc
               (non-interacting kinetic energy plus PBE exchange-correlation energy) for a density
               given by coefficients p in an atom-centred Gaussian density basis.
  reference    Kohn-Sham PBE/6-31G(2df,p) with PySCF, the settings the network was trained against.
  fit          the package's own density fitting ('hartree+external_mofdft'): Kohn-Sham density
               matrix -> density coefficients p_raw in the density basis.

COORDINATES. The network does not work with p_raw but with p = M p_raw (per-atom local frames,
then orthonormalisation). All vectors handed to the network are in these coordinates:
  density-like vectors   x  ->  M x          (System.vec)
  derivative-like (dual) u  ->  M^-T u       (System.dual)     e.g. integrals of a potential
  Hessians               H  ->  M^-T H M^-1  (System.hessian_to_model)
  response matrices      R  ->  M R M^T      (System.response_to_model)
In these coordinates the ordinary length of a vector does not depend on how the basis functions are chosen.

THE ENERGY.  E(p) = E_TXC(p) + 1/2 p.J.p + v.p   (J: Coulomb matrix of the density basis, v: attraction
to the nuclei). Only E_TXC comes from the network; the other two terms are exact formulas.
"""
import numpy as np
import torch
from pyscf import df, dft, gto

from mldft.datagen.methods.density_fitting import get_density_fitting_function
from mldft.ml.data.components.basis_transforms import transform_tensor_with_sample
from mldft.ml.data.components.of_data import Representation
from mldft.ofdft.basis_integrals import get_coulomb_matrix, get_nuclear_attraction_matrix, get_nuclear_attraction_vector

ORBITAL_BASIS, FUNCTIONAL = "6-31G(2df,p)", "PBE"
C_TF = 0.3 * (3 * np.pi**2) ** (2 / 3)
FLOOR = 1e-9  # densities below this are ignored by the grid functionals


def norm(x):
    return float(torch.as_tensor(x).norm())


class System:
    def __init__(self, network, atoms, tight=False):
        """atoms: path of an xyz file in Angstrom, or a list of (symbol, (x, y, z)) in Angstrom."""
        self.network, self.atoms, self.tight = network, atoms, tight
        self.sample = network.gen.get_sample_from_mol(gto.M(atom=atoms, unit="Angstrom"))
        self.aux = self.sample.mol                      # the density basis, as the network sees it
        self.mol = gto.M(atom=atoms, basis=ORBITAL_BASIS, unit="Angstrom", verbose=0)
        assert np.allclose(self.aux.atom_coords(), self.mol.atom_coords(), atol=1e-8)
        self.n = self.aux.nao
        self.coulomb = get_coulomb_matrix(self.aux)     # J in raw coordinates
        self.overlap = self.aux.intor("int1e_ovlp")     # S in raw coordinates
        self.fit = get_density_fitting_function(
            "hartree+external_mofdft", self.mol, self.aux, self.coulomb, get_nuclear_attraction_matrix(self.mol),
            get_nuclear_attraction_vector(self.aux)
        )
        self.mf = self.kohn_sham()
        self.dm0 = np.array(self.mf.make_rdm1())        # a plain array (PySCF returns a tagged one)
        self.p_raw = self.fit(self.dm0)
        self.p0 = self.vec(self.p_raw)
        self.M = np.stack([self.vec(row).numpy() for row in np.eye(self.n)], axis=1)   # p = M p_raw
        self.M_inv = np.linalg.inv(self.M)
        self.w = self.sample.dual_basis_integrals.to(torch.float64)                    # w.p = number of electrons
        self._three_overlap = None

    # ---- Kohn-Sham ---------------------------------------------------------------------
    def kohn_sham(self, extra=None, dm0=None):
        """PBE/6-31G(2df,p). `extra` is added to the one-electron Hamiltonian (an extra potential)."""
        mf = dft.RKS(self.mol, xc=FUNCTIONAL)
        if hasattr(self, "mf"):
            mf.grids = self.mf.grids                    # every run of one molecule uses the same grid
        else:
            mf.grids.level = 3
            mf.grids.prune = dft.gen_grid.nwchem_prune
        mf.conv_tol = 1e-13 if self.tight else 1e-10
        if self.tight:
            mf.conv_tol_grad, mf.max_cycle, mf.direct_scf_tol = 1e-9, 200, 1e-14
        if extra is not None:
            hcore = mf.get_hcore() + extra
            mf.get_hcore = lambda *args, **kwargs: hcore
        mf.kernel(dm0=dm0)
        if not mf.converged:
            raise RuntimeError("Kohn-Sham did not converge")
        return mf

    # ---- maps between raw coefficients and the network's coordinates ----------------------
    def vec(self, x_raw):
        return transform_tensor_with_sample(
            self.sample, torch.as_tensor(np.asarray(x_raw), dtype=torch.float64), Representation.VECTOR
        )

    def dual(self, u_raw):
        return transform_tensor_with_sample(
            self.sample, torch.as_tensor(np.asarray(u_raw), dtype=torch.float64), Representation.GRADIENT
        )

    def hessian_to_model(self, h_raw):
        return self.M_inv.T @ h_raw @ self.M_inv

    def response_to_model(self, r_raw):
        return self.M @ r_raw @ self.M.T

    def project(self, v):
        """Remove the part of a vector that changes the number of electrons."""
        return self.network.project(self.sample, v)

    # ---- the network ----------------------------------------------------------------------
    def energy(self, p):
        return float(self.network.net_energy(self.sample, p)[0])

    def gradient(self, p):
        return self.network.net_energy(self.sample, p)[1].detach()

    def hvp(self, p, d, hartree=False):
        """(network Hessian [+ J]) applied to d at the density p: two backward passes, no approximation."""
        return self.network.hvp(self.sample, p, d, include_hartree=hartree)

    def classical_gradient(self, p):
        """Gradient of the exact terms 1/2 p.J.p + v.p."""
        return self.sample.coulomb_matrix @ p + self.sample.nuclear_attraction_vector

    def network_hessian(self, p=None):
        """The whole Hessian of the network energy: one backward pass per row through one retained graph of the
        gradient."""
        c = (self.p0 if p is None else p).detach().clone().requires_grad_(True)
        self.sample.coeffs = c
        with torch.enable_grad():
            energy = self.network.net(self.sample)[0].sum()
            gradient = torch.autograd.grad(energy, c, create_graph=True)[0]
        h = torch.stack([torch.autograd.grad(gradient[i], c, retain_graph=True)[0] for i in range(self.n)]).numpy()
        self.sample.coeffs = c.detach()
        return (h + h.T) / 2

    # ---- extra potentials: matrix between orbitals, and integrals with the density basis ----
    def three_overlap(self):
        if self._three_overlap is None:
            self._three_overlap = df.incore.aux_e2(self.mol, self.aux, intor="int3c1e")
        return self._three_overlap

    def smooth_random_potential(self, rng, scale=0.01):
        """v(r) = sum_n d_n w_n(r) with random d: lies exactly in the span of the density basis."""
        d = rng.normal(0.0, scale, size=self.n)
        return np.einsum("ijn,n->ij", self.three_overlap(), d), self.overlap @ d

    def bump(self, centre_bohr, exponent=1.0):
        """Unit-height Gaussian potential exp(-a |r - R|^2)."""
        probe = gto.M(
            atom=[["X", tuple(float(x) for x in centre_bohr)]], unit="Bohr", basis={"X": [[0, [exponent, 1.0]]]},
            verbose=0
        )
        # PySCF normalises the function
        height = probe.eval_gto("GTOval_sph", np.asarray([centre_bohr], dtype=float))[0, 0]
        v_ao = df.incore.aux_e2(self.mol, probe, intor="int3c1e")[:, :, 0] / height
        u_raw = gto.intor_cross("int1e_ovlp", self.aux, probe)[:, 0] / height
        return v_ao, u_raw

    def respond(self, v_ao, amplitude):
        """Two Kohn-Sham runs with +-amplitude * v. Returns first- and second-order changes of the fitted density per
        unit amplitude."""
        plus = self.kohn_sham(extra=amplitude * v_ao, dm0=self.dm0)
        minus = self.kohn_sham(extra=-amplitude * v_ao, dm0=self.dm0)
        dm_p, dm_m = np.array(plus.make_rdm1()), np.array(minus.make_rdm1())
        return {
            "first_raw": self.fit((dm_p - dm_m) / 2) / amplitude,
            "second_raw": self.fit(dm_p + dm_m - 2 * self.dm0) / amplitude**2, "e_plus": float(plus.e_tot),
            "e_minus": float(minus.e_tot), "dm_plus": dm_p, "dm_minus": dm_m
        }

    # ---- simple functionals on the fitted density (grid, block by block to save memory) -----
    def grid_blocks(self, deriv=1, size=6000):
        coords, weights = self.mf.grids.coords, self.mf.grids.weights
        for start in range(0, len(weights), size):
            yield dft.numint.eval_ao(self.aux, coords[start:start + size], deriv=deriv), weights[start:start + size]

    def semilocal(self, p_raw, hessian=False):
        """Thomas-Fermi kinetic energy and PBE xc energy of the fitted density: energy, gradient and
        (optionally) Hessian with respect to the raw coefficients."""
        n = self.n
        out = {"tf": [0.0, np.zeros(n), np.zeros((n, n))], "xc": [0.0, np.zeros(n), np.zeros((n, n))]}
        for ao, w in self.grid_blocks():
            ao0, ao1 = ao[0], ao[1:]
            rho4 = np.einsum("xgm,m->xg", ao, p_raw)
            mask = rho4[0] > FLOOR
            rho = np.where(mask, rho4[0], 1.0)
            wm = w * mask
            out["tf"][0] += float((wm * C_TF * rho ** (5 / 3)).sum())
            out["tf"][1] += (wm * (5 / 3) * C_TF * rho ** (2 / 3)) @ ao0
            masked = rho4 * mask
            exc, vxc, fxc = dft.libxc.eval_xc(FUNCTIONAL, masked, spin=0, deriv=2 if hessian else 1)[:3]
            out["xc"][0] += float((w * masked[0] * exc).sum())
            out["xc"][1] += (w * vxc[0]) @ ao0 + 2 * np.einsum("xg,xgm->m", w * vxc[1] * masked[1:], ao1)
            if hessian:
                out["tf"][2] += ao0.T @ ((wm * (10 / 9) * C_TF * rho ** (-1 / 3))[:, None] * ao0)
                grad_dot = 2 * np.einsum("xg,xgm->gm", masked[1:], ao1)       # change of |grad rho|^2 per coefficient
                out["xc"][2] += (
                    ao0.T @ ((wm * fxc[0])[:, None] * ao0) + ao0.T @ ((wm * fxc[1])[:, None] * grad_dot) + grad_dot.T
                    @ ((wm * fxc[1])[:, None] * ao0) + grad_dot.T @ ((wm * fxc[2])[:, None] * grad_dot) + 2
                    * sum(ao1[x].T @ ((wm * vxc[1])[:, None] * ao1[x]) for x in range(3))
                )
        for key in out:
            out[key][2] = (out[key][2] + out[key][2].T) / 2
        return out

    def density_on_grid(self, x_raw):
        return np.concatenate([ao @ x_raw for ao, _ in self.grid_blocks(deriv=0)])

    # ---- the exact non-interacting response, from orbitals ------------------------------------
    def response_matrix(self):
        """R in raw coordinates: a change u (integrals of the potential change with the density basis)
        of the Kohn-Sham potential changes the fitted density by dp = R u.  Sum over all pairs of an
        occupied orbital i and an empty orbital a, weight 4 / (e_i - e_a); the pair density is fitted in
        the Coulomb metric and the potential is expanded in the density basis. NOT symmetrised."""
        occ = self.mf.mo_occ > 0
        c_i, c_a = self.mf.mo_coeff[:, occ], self.mf.mo_coeff[:, ~occ]
        weight = 4.0 / (self.mf.mo_energy[occ][:, None] - self.mf.mo_energy[~occ][None, :])

        def pairs(three):
            half = np.tensordot(c_i.T, three, axes=([1], [0]))
            return np.einsum("iqm,qa->iam", half, c_a, optimize=True)

        pc, po = pairs(df.incore.aux_e2(self.mol, self.aux, intor="int3c2e")), pairs(self.three_overlap())
        r_d = np.linalg.solve(self.coulomb, (pc * weight[:, :, None]).reshape(-1, self.n).T @ po.reshape(-1, self.n))
        return r_d @ np.linalg.inv(self.overlap)

    def soft_modes(self, response_model):
        """Modes of the exact response on electron-conserving changes, softest first.
        Returns (softness values, modes as columns in the network's coordinates)."""
        w = self.w.numpy() / float(self.w.norm())
        q = np.linalg.qr(np.concatenate([w[:, None], np.eye(self.n)], axis=1))[0][:, 1:self.n]
        softness, modes = np.linalg.eigh(-q.T @ ((response_model + response_model.T) / 2) @ q)
        order = np.argsort(-softness)
        return softness[order], q @ modes[:, order]
