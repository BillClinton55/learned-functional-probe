"""The released network, wrapped so that it can be asked for its energy, slope and curvature at any density.

The checkpoint is loaded with the authors' own package (mldft) and nothing in it is changed. All vectors are
in the network's own input coordinates: density coefficients in frames attached to the atoms, orthonormalised
over the whole molecule. These are also the coordinates the package's density optimisation works in.
"""
import torch

from mldft.ml.models.components.loss_function import project_gradient
from mldft.ofdft.optimizer import TorchOptimizer
from mldft.ofdft.run_density_optimization import SampleGenerator, run_singlepoint_ofdft

from probe.paths import CHECKPOINT


class Network:
    def __init__(self, run_path=CHECKPOINT, device="cpu"):
        self.gen = SampleGenerator.from_run_path(run_path, device=device)      # also switches torch to float64
        self.model = self.gen.model
        self.net = self.model.net
        self.factory = self.gen.get_functional_factory()

    def optimise(self, mol, lr=3e-3, momentum=0.9, max_cycle=5000, tol=1e-4, init="sad_default"):
        """The network's own ground state: the package's density optimisation with the paper's QM9 settings.
        Returns (energies, converged, sample)."""
        optimizer = TorchOptimizer(
            torch.optim.SGD, convergence_tolerance=tol, max_cycle=max_cycle, lr=lr, momentum=momentum
        )
        energies, _, converged, sample = run_singlepoint_ofdft(
            mol, self.gen, self.factory, optimizer, initial_guess_str=init, return_sample=True,
            ofdft_kwargs=dict(disable_printing=True, disable_pbar=True))
        sample.coeffs = sample.coeffs.detach()
        return energies, converged, sample

    def net_energy(self, sample, coeffs, create_graph=False):
        """E_TXC = T_s + E_xc and its gradient with respect to the coefficients."""
        c = coeffs.detach().clone().requires_grad_(True)
        sample.coeffs = c
        with torch.enable_grad():
            energy = self.net(sample)[0].sum()
            grad = torch.autograd.grad(energy, c, create_graph=create_graph)[0]
        return energy, grad, c

    def total(self, sample, coeffs):
        """Electronic energy terms (network + Hartree + nuclear attraction) and the total gradient."""
        energy, grad, c = self.net_energy(sample, coeffs)
        c = c.detach()
        sample.coeffs = c
        coulomb, v_nuc = sample.coulomb_matrix, sample.nuclear_attraction_vector
        e_hartree, e_ext = 0.5 * c @ (coulomb @ c), v_nuc @ c
        parts = {
            "e_txc": energy.item(), "e_hartree": e_hartree.item(), "e_ext": e_ext.item(),
            "e_electronic": (energy + e_hartree + e_ext).item()
        }
        return parts, grad.detach() + coulomb @ c + v_nuc

    def project(self, sample, vec):
        """Remove the component of a vector that changes the number of electrons."""
        return project_gradient(vec, sample)

    def hvp(self, sample, coeffs, vec, include_hartree=True):
        """Hessian of the network energy (plus J if include_hartree) applied to a vector: two backward passes."""
        _, grad, c = self.net_energy(sample, coeffs, create_graph=True)
        hv = torch.autograd.grad(grad @ vec, c)[0].detach()
        sample.coeffs = c.detach()
        if include_hartree:
            hv = hv + sample.coulomb_matrix @ vec
        return hv
