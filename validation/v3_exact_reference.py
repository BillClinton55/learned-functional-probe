"""V3: the exact reference for second derivatives is right. The network is not used here.

CLAIM
  The response matrix R built from Kohn-Sham orbitals predicts how the fitted ground-state density really changes
  when the potential changes. The network's curvature is measured against it, so it has to be checked first.

THE PHYSICS
  Non-interacting electrons respond to a change of their potential through
        chi_s(r, r') = 4 sum_{i occupied, a empty} phi_i(r) phi_a(r) phi_i(r') phi_a(r') / (e_i - e_a).
  In the density basis this is a matrix R with dp = R u, where u holds the integrals of the potential change with the
  basis functions. In a real molecule an applied potential also changes the Hartree and exchange-correlation
  potentials, so the potential the orbitals feel changes by  u_eff = u_applied + J dp + H_xc dp.

WHY IT IS EVIDENCE
  dp comes from separately converged Kohn-Sham calculations with the potential switched on with both signs. R u_eff
  comes from the orbitals of the unperturbed molecule only. If the pair sum, the density fitting, the weight, the sign
  or the xc kernel were wrong, they would disagree.

WHAT IT DOES
  1. Analytic PBE xc Hessian on the fitted density against finite differences of the xc gradient.
  2. Three random smooth potentials in full Kohn-Sham runs: the real density change against R u_eff.
  3. Sum rule: a constant potential must cause no response (R w = 0).
  4. Symmetry: R is built with two fitting metrics, so it is not exactly symmetric. The later comparison uses its
     symmetric part; the antisymmetric part on the 100 softest modes must be negligible.
  5. Sign: on electron-conserving changes -R must be positive.

LIMIT
  The three test potentials lie in the span of the density basis. For a uniform field, which does not, V8 shows that R
  still gives the Kohn-Sham polarisability. The stiffest modes of R are largely a property of the two basis sets.

PASS IF  every predicted density change is within 5% of the real one; xc Hessian within 1e-3 of finite differences;
         constant-potential response below 1e-2 of the typical response; antisymmetric part below 1% on the 100
         softest modes; no negative softness larger than 1e-3 of the largest.

Run: python -m validation.v3_exact_reference [molecule]
"""
import sys

import numpy as np

from probe.system import System
from validation.checklist import start

if __name__ == "__main__":
    path, report, network, out = start("V3 exact reference", sys.argv)
    s = System(network, path)
    rng = np.random.default_rng(1)

    h_xc = s.semilocal(s.p_raw, hessian=True)["xc"][2]
    direction = rng.normal(size=s.n) * 1e-3 * np.abs(s.p_raw).mean()
    fd = (s.semilocal(s.p_raw + direction)["xc"][1] - s.semilocal(s.p_raw - direction)["xc"][1]) / 2
    xc_error = float(np.linalg.norm(h_xc @ direction - fd) / np.linalg.norm(fd))
    report.check(
        "analytic xc Hessian against finite differences", xc_error < 1e-3, f"relative difference {xc_error:.1e}"
    )

    response = s.response_matrix()
    errors = []
    for _ in range(3):
        v_ao, u_raw = s.smooth_random_potential(rng)
        dp = s.respond(v_ao, 1.0)["first_raw"]                    # the random potential is already small
        predicted = response @ (u_raw + s.coulomb @ dp + h_xc @ dp)
        errors.append(float(np.linalg.norm(s.M @ (predicted - dp)) / np.linalg.norm(s.M @ dp)))
    report.check(
        "R predicts real Kohn-Sham density changes", max(errors) < 0.05,
        "relative errors " + ", ".join(f"{100 * e:.2f}%" for e in errors)
    )

    x = s.response_to_model(response)
    softness, modes = s.soft_modes(x)
    w_raw = s.M.T @ s.w.numpy()
    leak = float(np.linalg.norm(s.M @ (response @ w_raw)) / (softness[0] * np.linalg.norm(s.w.numpy())))
    report.check(
        "constant potential causes no response", leak < 1e-2, f"|R w| is {leak:.1e} of (largest softness x |w|)"
    )

    v = modes[:, :100]
    anti = float(np.linalg.norm(v.T @ ((x - x.T) / 2) @ v) / np.linalg.norm(v.T @ ((x + x.T) / 2) @ v))
    whole = float(np.linalg.norm((x - x.T) / 2) / np.linalg.norm((x + x.T) / 2))
    report.check(
        "the reference is symmetric where it matters", anti < 0.01,
        f"antisymmetric part: {100 * anti:.3f}% on the 100 softest modes, {100 * whole:.2f}% overall"
    )
    held = np.cumsum(softness**2) / (softness**2).sum()
    report.check(
        "sign: -R is positive on electron-conserving changes", softness[-1] > -1e-3 * softness[0],
        f"softness from {softness[0]:.3f} down to {softness[-1]:.2e}; modes holding 90% / 99% of the response: "
        f"{int(np.searchsorted(held, 0.90) + 1)} / {int(np.searchsorted(held, 0.99) + 1)} of {s.n - 1}"
    )
    report.number("prediction_errors", errors)
    report.close(out)
