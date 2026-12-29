"""V4: the network's second derivative follows the exact one approximately on the softer modes, and not on the stiff
ones.

CLAIM
  On the softest modes of the exact response the kinetic part of the network's Hessian agrees roughly with the exact
  kinetic Hessian. The agreement fades towards stiffer modes, and on the stiffest there is none. A formula with no
  orbital content (Thomas-Fermi) does much worse on the soft modes. probe.run makes the same matrix comparison for every
  molecule; this script adds a second test that uses neither the response matrix nor an inverse.

THE PHYSICS
  For non-interacting electrons  d2 T_s / d rho d rho' = - chi_s^-1 : the kinetic curvature is the potential needed to
  produce a given change of density. With the response matrix R of V3,  K_exact = -R^-1  on electron-conserving
  changes. The network gives T_s + E_xc together, so its kinetic Hessian is K_net = H_net - H_xc, with H_xc the
  analytic PBE Hessian checked in V3. Both are compared in the eigenmodes of the exact response, soft to stiff.

WHY IT IS EVIDENCE
  (a) Matrix test: K_net against -R^-1 mode by mode, with R validated against real Kohn-Sham runs in V3.
  (b) Direct test: three real Kohn-Sham perturbations (Gaussian bumps). For the exact functional the Euler equation
      before and after gives (H + J) dp = -u on electron-conserving changes, so the curvature along the real density
      change is dp.(H + J).dp = -dp.u.
  In both, Thomas-Fermi in the network's place is the control that shows the test can fail.

HOW TO READ THE SCORES
  See probe/scores.py. "Share explained" is one minus a squared relative error and flatters: 90% is a 32% error. A
  featureless matrix (a constant times the identity) already explains most of the size, so it is printed as well.

LIMIT OF THE REFERENCE
  -R^-1 is checked against real Kohn-Sham responses inside roughly the 100 softest modes. The exact stiffness of the
  stiffest modes is largely a property of the two finite basis sets, so that band is reported and not scored.

PASS IF  on the 50 softest modes the network explains more than 90% in both pictures and Thomas-Fermi less than 60% in
         the softness picture; direct curvature ratios lie in 0.70 to 1.15 with the exact Hartree term on both sides
         and in 0.60 to 1.25 for the network's own part. These marks were chosen after seeing the first four molecules
         and are wide. They describe the result; read the numbers, not the PASS. Some molecules fail them.

Run: python -m validation.v4_second_derivative [molecule]
"""
import sys

import numpy as np
import torch

from probe.scores import along_directions, featureless_baseline, relative_error, share_explained
from probe.system import System, norm
from validation.checklist import start

if __name__ == "__main__":
    path, report, network, out = start("V4 second derivative", sys.argv)
    s = System(network, path)

    simple = s.semilocal(s.p_raw, hessian=True)
    h_net = s.network_hessian()
    k_net = h_net - s.hessian_to_model(simple["xc"][2])
    k_tf = s.hessian_to_model(simple["tf"][2])
    softness, modes = s.soft_modes(s.response_to_model(s.response_matrix()))
    usable = softness > 1e-8
    stiffness = 1 / softness[usable]
    v = modes[:, usable]
    in_modes = {"network": v.T @ k_net @ v, "Thomas-Fermi": v.T @ k_tf @ v}

    print("band (softest to stiffest)   exact stiffness (median)   network / exact   Thomas-Fermi / exact")
    bands = []
    for band in np.array_split(np.arange(len(stiffness)), 10):
        row = [float(np.median(stiffness[band]))] + [
            float(np.median(np.diag(m)[band] / stiffness[band])) for m in in_modes.values()
        ]
        bands.append(row)
        print(f"   modes {band[0]:3d} to {band[-1]:3d} {row[0]:22.1f} {row[1]:18.3f} {row[2]:18.3f}")
    print("relative error |K - K_exact| / |K_exact| on the k softest modes, stiffness picture / softness picture:")
    errors = {}
    for k in (10, 25, 50, 100):
        shares = {tag: share_explained(m[:k, :k], stiffness[:k]) for tag, m in in_modes.items()}
        errors[k] = {tag: (relative_error(a), relative_error(b)) for tag, (a, b, _) in shares.items()}
        errors[k]["featureless matrix"] = tuple(relative_error(x) for x in featureless_baseline(stiffness[:k]))
        print(
            f"   k = {k:3d}: "
            + "; ".join(f"{tag} {100 * a:5.1f}% / {100 * b:5.1f}%" for tag, (a, b) in errors[k].items())
        )
    ratios, _ = along_directions(in_modes["network"][:50, :50], stiffness[:50])
    print(
        f"network / exact stiffness along directions inside the 50 softest modes: lowest {ratios[0]:.3f}, median "
        f"{np.median(ratios):.3f}, highest {ratios[-1]:.3f}"
    )
    net, tf, flat = errors[50]["network"], errors[50]["Thomas-Fermi"], errors[50]["featureless matrix"]
    share = lambda e: 1 - e**2      # noqa: E731
    report.check(
        "network explains more than 90% of the exact kinetic Hessian on the 50 softest modes, in both pictures",
        share(net[0]) > 0.90 and share(net[1]) > 0.90,
        f"relative error {100 * net[0]:.0f}% and {100 * net[1]:.0f}% (90% explained is a 32% error); featureless "
        f"matrix {100 * flat[0]:.0f}% and {100 * flat[1]:.0f}%; softest direction {ratios[0]:.2f} of the exact "
        "stiffness"
    )
    report.check(
        "control: Thomas-Fermi does not", share(tf[1]) < 0.60,
        f"relative error {100 * tf[0]:.0f}% and {100 * tf[1]:.0f}%"
    )

    # ---- direct test on real Kohn-Sham density changes ---------------------------------------
    coords = s.mol.atom_coords()
    heavy = [i for i in range(s.mol.natm) if s.mol.atom_charge(i) > 1]
    first, last = heavy[0], heavy[-1]
    probes = {
        f"bump on {s.mol.atom_symbol(first)}{first}": coords[first],
        f"bump on {s.mol.atom_symbol(last)}{last}": coords[last],
        "bump between the first two heavy atoms": (coords[heavy[0]] + coords[heavy[1]]) / 2
    }
    j_model = s.sample.coulomb_matrix
    h_xc_model, k_tf_t = torch.as_tensor(s.hessian_to_model(simple["xc"][2])), torch.as_tensor(k_tf)
    rows = []
    print("direct test, real Kohn-Sham density changes (amplitude 0.02 Ha):")
    for label, centre in probes.items():
        v_ao, u_raw = s.bump(centre)
        dp = s.project(s.vec(s.respond(v_ao, 0.02)["first_raw"]))
        u = s.project(s.dual(u_raw))
        lhs = s.project(s.hvp(s.p0, dp, hartree=True))
        exact_curv, hartree_curv = -float(dp @ u), float(dp @ (j_model @ dp))
        row = {
            "probe": label, "with_hartree": float(dp @ lhs) / exact_curv,
            "network_part": (float(dp @ lhs) - hartree_curv) / (exact_curv - hartree_curv),
            "thomas_fermi_part": float(dp @ ((k_tf_t + h_xc_model) @ dp)) / (exact_curv - hartree_curv),
            "vector_equation_residual": norm(lhs + u) / norm(u)
        }
        rows.append(row)
        print(
            f"   {label:40s} curvature, network + Hartree / exact {row['with_hartree']:.3f}; network's own part "
            f"{row['network_part']:.3f}; Thomas-Fermi + xc in its place {row['thomas_fermi_part']:.3f}; "
            f"residual of the full vector equation {100 * row['vector_equation_residual']:.0f}% of |u|"
        )
    report.check(
        "direct test: curvature along real density changes",
        all(0.70 < r["with_hartree"] < 1.15 and 0.60 < r["network_part"] < 1.25 for r in rows),
        "network + Hartree / exact: " + ", ".join(
            f"{r['with_hartree']:.3f}" for r in rows
        ) + "; network's own part: " + ", ".join(f"{r['network_part']:.3f}" for r in rows)
    )
    print(
        "   (not scored) the network does not satisfy the full vector equation (H + J) dp = -u; the mismatch "
        "sits in stiff directions"
    )
    report.number("bands_exact_network_thomas_fermi", bands)
    report.number("relative_errors", {str(k): x for k, x in errors.items()})
    report.number(
        "ratio_along_directions",
        {"lowest": float(ratios[0]), "median": float(np.median(ratios)), "highest": float(ratios[-1])}
    )
    report.number("direct_test", rows)
    report.close(out)
