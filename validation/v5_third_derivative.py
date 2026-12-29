"""V5: the network's third derivative along real density changes is not the exact one.

CLAIM
  Along the density changes caused by potential bumps on heavy atoms, the network's third derivative differs from the
  exact one by a large factor or in sign, although its second-order energy along the same changes is about right.

THE PHYSICS
  Switch on potentials t_A V_A + t_B V_B + t_C V_C. The ground-state energy obeys dE/dt_C = u_C . p, so every higher
  derivative of E is a derivative of the density:
        d2E / dt_A dt_A            = u_A . dp_A
        d3E / dt_A dt_B dt_C       = u_C . d2p_AB = u_A . d2p_BC = u_B . d2p_AC
  Differentiating the Euler equation twice shows that this number is also the third derivative of the exact functional
  F = T_s + E_xc along the three first-order responses, F3[dp_A, dp_B, dp_C] = u_C . d2p_AB. So the exact third
  derivative of the unknown functional is available from Kohn-Sham runs alone.

WHY IT IS EVIDENCE
  The exact number is obtained four ways that must agree: the three orderings above (each uses a different set of
  Kohn-Sham runs) and the same contraction in the orbital basis, without density fitting. For one probe the ladder is
  also checked against finite differences of Kohn-Sham total energies, which involve no density matrices. The
  network's number is obtained from finite differences of Hessian-vector products at two step sizes and from network
  energies alone. A third nested backward pass is avoided on purpose (V6 shows why).

WHAT IT DOES
  21 tightly converged Kohn-Sham runs on one grid: the molecule, each bump with both signs, each pair of bumps with all
  four sign combinations, and one bump at double strength with both signs.

HOW TO READ THE RESULT
  The exact MIXED value (three bumps on three atoms) is tiny, because such bumps hardly interact. A ratio "network /
  exact" of the mixed values mostly measures how close to zero its denominator is and should not be quoted. The usable
  numbers are the ratio along ONE response, and the size of the network's mixed value compared with the exact
  one-response value. validation/third_table.py collects both for every molecule that has been run.

PASS IF  the three orderings agree within 2%; fitted and unfitted values within 5%; energies and density routes agree
         (second order within 1%, third within 10%); the network's value is stable with step size (5%) and its two
         routes agree (15%); the network's second-order energy along a real response is within 0.70 to 1.15 of exact;
         and, the claim: along one response, network / exact is negative, above 2, or below 1/2.

Run: python -m validation.v5_third_derivative [molecule with at least three heavy atoms]
"""
import itertools
import sys

import numpy as np

from probe.system import C_TF, FLOOR, System
from validation.checklist import start

AMP = 0.05  # Hartree: height of each potential bump

if __name__ == "__main__":
    path, report, network, out = start("V5 third derivative", sys.argv)
    s = System(network, path, tight=True)
    coords = s.mol.atom_coords()
    heavy = [i for i in range(s.mol.natm) if s.mol.atom_charge(i) > 1][:3]
    assert len(heavy) == 3, "needs three heavy atoms"
    v, u = {}, {}
    for tag, atom in zip("ABC", heavy):
        v_ao, u_raw = s.bump(coords[atom])
        v[tag], u[tag] = AMP * v_ao, s.project(s.dual(AMP * u_raw))
    print("probes:", {tag: f"{s.mol.atom_symbol(a)}{a}" for tag, a in zip("ABC", heavy)}, flush=True)

    dm, energy = {(): np.array(s.dm0)}, {(): float(s.mf.e_tot)}

    def run(*signed):
        mf = s.kohn_sham(extra=sum(sign * v[tag] for sign, tag in signed), dm0=s.dm0)
        dm[signed], energy[signed] = np.array(mf.make_rdm1()), float(mf.e_tot)

    for tag in "ABC":
        for sign in (1, -1):
            run((sign, tag))
    pairs = list(itertools.combinations("ABC", 2))
    for x, y in pairs:
        for sx, sy in itertools.product((1, -1), repeat=2):
            run((sx, x), (sy, y))
    for sign in (2, -2):
        run((sign, "A"))
    print(f"{len(dm)} Kohn-Sham runs done", flush=True)

    first = {t: (dm[((1, t),)] - dm[((-1, t),)]) / 2 for t in "ABC"}
    second = {
        (x, y): (
            dm[((1, x), (1, y))] - dm[((1, x), (-1, y))] - dm[((-1, x), (1, y))] + dm[((-1, x), (-1, y))]
        ) / 4 for x, y in pairs
    }
    dp_raw = {t: s.fit(first[t]) for t in "ABC"}
    dp = {t: s.vec(dp_raw[t]) for t in "ABC"}
    d2p = {k: s.vec(s.fit(m)) for k, m in second.items()}
    other = {("A", "B"): "C", ("A", "C"): "B", ("B", "C"): "A"}

    # ---- exact mixed third derivative, four ways ---------------------------------------------
    forms = {f"u_{other[k]} . d2p_{k[0]}{k[1]}": float(u[other[k]] @ d2p[k]) for k in pairs}
    unfitted = {f"tr(V_{other[k]} d2D_{k[0]}{k[1]})": float((v[other[k]] * second[k]).sum()) for k in pairs}
    exact_mixed = float(np.mean(list(forms.values())))
    spread = float(np.ptp(list(forms.values())) / abs(exact_mixed))
    report.check(
        "exact mixed value: three orderings agree", spread < 0.02, f"mean {exact_mixed:.4e}, spread {100 * spread:.3f}%"
    )
    fit_gap = abs(np.mean(list(unfitted.values())) - exact_mixed) / abs(exact_mixed)
    report.check("exact mixed value: fitted and unfitted agree", fit_gap < 0.05, f"difference {100 * fit_gap:.2f}%")

    # ---- the same ladder for one probe, against finite differences of total energies -----------
    e0, ep, em, e2p, e2m = energy[()], energy[((1, "A"),)], energy[
        ((-1, "A"),)
    ], energy[((2, "A"),)], energy[((-2, "A"),)]
    second_energy = (-e2p + 16 * ep - 30 * e0 + 16 * em - e2m) / 12
    third_energy = (e2p - 2 * ep + 2 * em - e2m) / 2
    twice = dm[((1, "A"),)] + dm[((-1, "A"),)] - 2 * s.dm0
    second_density, third_density = float((v["A"] * first["A"]).sum()), float((v["A"] * twice).sum())
    exact_one = float(u["A"] @ s.vec(s.fit(twice)))
    report.check(
        "one probe, second order: total energies against density route",
        abs(second_energy - second_density) < 0.01 * abs(second_density),
        f"from energies {second_energy:.6e}, from densities {second_density:.6e}, fitted {float(u['A'] @ dp['A']):.6e}"
    )
    report.check(
        "one probe, third order: total energies against density route",
        abs(third_energy - third_density) < 0.10 * abs(third_density),
        f"from energies {third_energy:.4e}, from densities {third_density:.4e}, fitted {exact_one:.4e}"
    )

    # ---- the network ------------------------------------------------------------------------------
    def third(x, y, z, h):
        return float(dp[x] @ (s.hvp(s.p0 + h * dp[z], dp[y]) - s.hvp(s.p0 - h * dp[z], dp[y]))) / (2 * h)

    def third_from_energies(h):
        total = 0.0
        for sx, sy, sz in itertools.product((1, -1), repeat=3):
            total += sx * sy * sz * s.energy(s.p0 + h * (sx * dp["A"] + sy * dp["B"] + sz * dp["C"]))
        return total / (8 * h**3)

    second_ratio = -float(dp["A"] @ s.hvp(s.p0, dp["A"], hartree=True)) / float(u["A"] @ dp["A"])
    report.check(
        "network's second-order energy along a real response", 0.70 < second_ratio < 1.15,
        f"network / exact = {second_ratio:.3f}"
    )
    mixed = {h: third("A", "B", "C", h) for h in (0.05, 0.01)}
    mixed_e = {h: third_from_energies(h) for h in (0.2, 0.1)}
    report.check(
        "network's mixed value is stable with step size", abs(mixed[0.05] - mixed[0.01]) < 0.05 * abs(mixed[0.01]),
        f"{mixed[0.05]:.4e} (h = 0.05), {mixed[0.01]:.4e} (h = 0.01)"
    )
    report.check(
        "network's mixed value: Hessian route and energies-only route agree",
        abs(mixed_e[0.1] - mixed[0.01]) < 0.15 * abs(mixed[0.01]),
        f"from energies {mixed_e[0.2]:.4e} (h = 0.2), {mixed_e[0.1]:.4e} (h = 0.1)"
    )
    one = {h: third("A", "A", "A", h) for h in (0.05, 0.01)}
    ratio = one[0.01] / exact_one
    report.check(
        "CLAIM: along one real response the network's third derivative is not the exact one",
        ratio < 0 or ratio > 2 or ratio < 0.5,
        f"network {one[0.01]:.4e} ({one[0.05]:.4e} at h = 0.05), exact {exact_one:.4e}, network / exact = {ratio:+.1f}"
    )

    rho = s.density_on_grid(s.p_raw)
    mask = rho > FLOOR
    changes = [s.density_on_grid(dp_raw[t]) for t in "ABC"]
    tf_mixed = float(
        (
            s.mf.grids.weights * mask * C_TF * (5 / 3) * (2 / 3) * (-1 / 3) * np.where(mask, rho, 1.0) ** (-4 / 3)
            * changes[0] * changes[1] * changes[2]
        ).sum()
    )
    report.number(
        "mixed",
        {
            "exact": exact_mixed, "exact_orderings": forms, "exact_unfitted": unfitted, "network": mixed[0.01],
            "network_h_0.05": mixed[0.05], "network_from_energies": mixed_e, "thomas_fermi": tf_mixed
        }
    )
    report.number(
        "one_response",
        {
            "exact": exact_one, "exact_from_energies": third_energy, "exact_from_densities": third_density,
            "network": one[0.01], "network_h_0.05": one[0.05], "ratio": ratio
        }
    )
    report.number("second_order_ratio", second_ratio)
    report.close(out)
