"""V2: the first derivative of the network is right at the true ground state.

CLAIM
  At the Kohn-Sham ground-state density the network's gradient cancels the gradient of the exact classical terms to
  better than 1%, which is what the Euler equation demands of the exact functional.

THE PHYSICS
  The ground state minimises E(p) = E_TXC(p) + 1/2 p.J.p + v.p at fixed electron number w.p, so
        grad E_TXC(p) + J p + v = mu w                                  (Euler equation)
  At the density found by ordinary Kohn-Sham the exact functional satisfies this. The right side is a constant times
  w, so after removing the w direction ("projecting") the left side must vanish.

WHY IT IS EVIDENCE
  -(J p + v) is computed from exact formulas; nothing about the unknown functional is assumed. A control shows that
  the test can fail: Thomas-Fermi kinetic energy plus PBE xc in the network's place leaves a large residual. A second
  control moves the density slightly off the ground state and the residual grows.

CAVEAT
  The network was trained on this quantity. Passing shows that training worked and that the set-up here is right. It
  is a gate for the later tests, not a discovery.

PASS IF  network residual < 1%; control residual > 20%; gradient matches finite differences to 1e-5; coordinate check
         < 1e-8; the residual at a displaced density is larger than at the ground state.

Run: python -m validation.v2_first_derivative [molecule]
"""
import sys

import torch

from probe.system import System, norm
from validation.checklist import start

if __name__ == "__main__":
    path, report, network, out = start("V2 first derivative", sys.argv)
    s = System(network, path)
    classical = s.classical_gradient(s.p0)
    scale = norm(s.project(classical))

    transform_error = norm(
        s.dual(s.coulomb @ s.p_raw) - s.sample.coulomb_matrix @ s.p0
    ) / norm(s.sample.coulomb_matrix @ s.p0)
    report.check(
        "coordinate maps", transform_error < 1e-8,
        f"J p from raw coordinates against the network side: relative difference {transform_error:.1e}"
    )

    torch.manual_seed(0)
    d = s.project(torch.randn_like(s.p0))
    d = d / d.norm()
    g_net = s.gradient(s.p0)
    h = 3e-4
    numerical = (s.energy(s.p0 + h * d) - s.energy(s.p0 - h * d)) / (2 * h)
    fd_error = abs(numerical - float(g_net @ d)) / abs(float(g_net @ d))
    report.check(
        "network gradient against finite differences of its energy", fd_error < 1e-5,
        f"relative difference {fd_error:.1e}"
    )

    residual = norm(s.project(g_net + classical)) / scale
    report.check(
        "Euler residual of the network at the Kohn-Sham density", residual < 0.01,
        f"{100 * residual:.3f}% of |P(J p + v)|"
    )

    simple = s.semilocal(s.p_raw)
    g_control = s.dual(simple["tf"][1] + simple["xc"][1])
    residual_control = norm(s.project(g_control + classical)) / scale
    report.check(
        "control: Thomas-Fermi + PBE xc in the network's place fails the same test", residual_control > 0.20,
        f"{100 * residual_control:.1f}%"
    )

    displaced = {}
    for step in (0.003, 0.01, 0.03):
        p = s.p0 + step * d
        displaced[step] = norm(s.project(s.gradient(p) + s.classical_gradient(p))) / scale
    report.check(
        "sensitivity: the residual grows when the density leaves the ground state", displaced[0.01] > 3 * residual,
        "; ".join(f"|dp| = {k}: {100 * v:.2f}%" for k, v in displaced.items())
    )
    report.number("residual_fraction", residual)
    report.number("control_residual_fraction", residual_control)
    report.number("displaced", displaced)
    report.close(out)
