"""V1: the pipeline evaluates the released network the way its authors do.

CLAIM
  The wrapper loads the published checkpoint and feeds it correctly. The network's own density optimisation
  converges and its total energy is within a few mHa of Kohn-Sham PBE/6-31G(2df,p). The paper reports a mean
  absolute error of 0.64 mHa on the QM9 test set.

WHY IT IS EVIDENCE
  Every other script uses the same wrapper. Wrong coordinates, a wrong basis or wrong units would show up here as
  errors of Hartrees, not millihartrees. The reference is an ordinary PySCF calculation.

WHAT IT DOES
  1. Kohn-Sham reference energy.
  2. The package's own density optimisation (its code, the paper's QM9 settings, its initial guess): the network
     finds its own ground state. Its total energy is compared with Kohn-Sham.
  3. The network's energy evaluated at the fitted Kohn-Sham density, without optimisation.
  4. The fitted density must hold the right number of electrons.

PASS IF  both energy errors are under 5 mHa in size, the optimisation converged, and the fitted density is within
         0.01 electrons of the true count.

Run: python -m validation.v1_energy [molecule]
"""
import sys

from pyscf import gto

from probe.system import System
from validation.checklist import start

if __name__ == "__main__":
    path, report, network, out = start("V1 energy", sys.argv)
    system = System(network, path)
    e_ks = float(system.mf.e_tot)

    energies, converged, _ = network.optimise(gto.M(atom=path, unit="Angstrom"))
    error_opt = 1000 * (float(energies.total_energy) - e_ks)
    parts, _ = network.total(system.sample, system.p0)
    error_ks = 1000 * (parts["e_electronic"] + float(system.mol.energy_nuc()) - e_ks)
    electrons = float(system.w @ system.p0)

    report.check("density optimisation converged", bool(converged), f"converged = {bool(converged)}")
    report.check("energy at the network's own ground state", abs(error_opt) < 5, f"error {error_opt:+.3f} mHa")
    report.check("energy at the fitted Kohn-Sham density", abs(error_ks) < 5, f"error {error_ks:+.3f} mHa")
    report.check(
        "electrons in the fitted density", abs(electrons - system.mol.nelectron) < 0.01,
        f"{electrons:.5f} against {system.mol.nelectron}"
    )
    report.number("kohn_sham_total_energy_Ha", e_ks)
    report.number("error_at_own_ground_state_mHa", error_opt)
    report.number("error_at_kohn_sham_density_mHa", error_ks)
    report.close(out)
