"""The battery of tests. Every test takes (problem, reference, surrogate, cache) and returns one section of the report:
    {"key", "title", "headline", "findings": [sentences], "tables": [{"caption", "columns", "rows"}], "numbers",
     "method"}

  checks        is the network a fixed function for this molecule; was it a training molecule
  agreement     value, slope, curvature and response to a field, against Kohn-Sham
  solution      the network's own ground state against the Kohn-Sham one
  parts         the authors' fixed table against the whole network
  responds_to   which change of the density raises each atom's learned number fastest
  wiring        where the attention heads look, and whether that depends on the density
  switch_off    heads forced to look only at their own atom: what breaks              (slow: a Hessian per variant)
  descent       the network's own descent to its ground state, against a parabola     (slow)
"""
from collections import defaultdict

import numpy as np

from probe.adapters import ANGULAR
from probe.minimise import Functional
from probe.paths import CACHE
from probe.scores import along_directions, featureless_baseline, relative_error, share_explained

SOFT = 50      # number of softest modes on which curvatures are compared


def pct(x, digits=1):
    return f"{100 * x:.{digits}f}%"


def checks(problem, reference, surrogate, cache):
    repeat = surrogate.repeat_difference()
    stable = repeat < 1e-8
    findings = [
        "Set up twice, the network returns "
        f"{'the same value' if stable else f'values that differ by {1000 * repeat:.1f} mHa'} at the same density."
    ]
    findings += problem.cautions
    if problem.membership:
        findings.append(
            f"By the split rebuilt from the package's code this is a {problem.membership} molecule of the "
            "network (a reconstruction, see probe/molecules.py)."
        )
    if not stable or problem.cautions:
        headline = (
            "CAUTION: the network is not a well-defined function for this molecule, so the numbers below are not "
            "reproducible or depend on rounding noise."
        )
    else:
        headline = "The network is a well-defined function for this molecule" + (
            f"; it was a {problem.membership} molecule (rebuilt split)." if problem.membership else "."
        )
    return {
        "key": "checks", "title": "Is the network well defined for this molecule?", "headline": headline,
        "findings": findings, "tables": [],
        "numbers": {
            "repeat_difference_Ha": repeat, "cautions": problem.cautions, "split_rebuilt": problem.membership,
            "atoms": problem.n_atoms, "inputs": problem.n, "electrons": problem.electrons
        },
        "method": "The molecule is set up a second time and the network is evaluated at the same density coefficients. "
        "The geometry is checked for atoms whose frame the package cannot define."
    }


def agreement(problem, reference, surrogate, cache):
    value, slope = surrogate.value_and_slope(problem.p_ks)
    curv, h = reference.curvature(), surrogate.hessian()
    cache.update(value=value, slope=slope, hessian=h)
    v, stiffness = curv["modes"], curv["stiffness"]
    k_net, k_formula = v.T @ (h - curv["xc"]) @ v, v.T @ curv["formula_kinetic"] @ v
    blocks = {}
    for k in (10, 25, 50, 100):
        if k <= len(stiffness):
            net, formula = share_explained(k_net[:k, :k], stiffness[:k]), share_explained(
                k_formula[:k, :k], stiffness[:k]
            )
            blocks[k] = {
                "network": [relative_error(net[0]), relative_error(net[1])],
                "formula": [relative_error(formula[0]), relative_error(formula[1])],
                "featureless": [relative_error(x) for x in featureless_baseline(stiffness[:k])],
                "network_median_ratio": net[2]
            }
    k = min(SOFT, len(stiffness))
    ratios, directions = along_directions(k_net[:k, :k], stiffness[:k])
    softest = v[:, :k] @ directions[:, 0]
    on_hydrogen = float(
        (softest[np.array([problem.symbols[a] == "H" for a in problem.atom_of])] ** 2).sum() / (softest**2).sum()
    )

    a = problem.allowed.T @ (h + reference.j) @ problem.allowed
    a = (a + a.T) / 2
    lowest = float(np.linalg.eigvalsh(a).min())
    u = reference.field()
    push = problem.allowed.T @ u.T
    alpha_net = np.array(
        [push[:, i] @ np.linalg.solve(a, push[:, i]) for i in range(3)]
    ) if lowest > 0 else np.full(3, np.nan)
    coupled = np.eye(problem.n) - curv["response"] @ (reference.j + curv["xc"])
    alpha_exact = np.array([-float(u[i] @ np.linalg.solve(coupled, curv["response"] @ u[i])) for i in range(3)])
    by_modes = []
    for m in (10, 25, 50, 100, 200, 300):
        if m <= len(stiffness):
            b = v[:, :m]
            pushed = b.T @ u.T
            with_net = [pushed[:, i] @ np.linalg.solve(b.T @ (h + reference.j) @ b, pushed[:, i]) for i in range(3)]
            with_exact = [
                pushed[:, i]
                @ np.linalg.solve(np.diag(stiffness[:m]) + b.T @ (curv["xc"] + reference.j) @ b, pushed[:, i])
                for i in range(3)
            ]
            by_modes.append([m, float(np.mean(with_exact)), float(np.mean(with_net))])
    ratio = float(alpha_net.mean() / alpha_exact.mean())
    numbers = {
        "value_target_Ha": reference.value_target, "value_error_mHa": 1000 * (value - reference.value_target),
        "slope_leftover": reference.leftover(slope),
        "formula_value_error_Ha": curv["formula_value"] - reference.value_target,
        "formula_slope_leftover": reference.leftover(curv["formula_slope"]), "curvature_relative_error": blocks,
        "ratio_along_directions": {
            "modes": k, "lowest": float(ratios[0]), "median": float(np.median(ratios)), "highest": float(ratios[-1]),
            "softest_direction_on_hydrogens": on_hydrogen
        }, "lowest_curvature_Ha": lowest,
        "polarisability": {
            "exact": alpha_exact.tolist(), "network": alpha_net.tolist(), "ratio_of_means": ratio,
            "by_modes_free": by_modes
        },
        "modes": {
            "exact_stiffness": [float(f"{x:.5g}") for x in stiffness],
            "network_stiffness": [float(f"{x:.5g}") for x in np.diag(k_net)],
            "formula_stiffness": [float(f"{x:.5g}") for x in np.diag(k_formula)]
        }
    }
    net, formula, flat = blocks[k]["network"], blocks[k]["formula"], blocks[k]["featureless"]
    rows = [
        [
            "Value", f"T_s + E_xc at the Kohn-Sham density ({reference.value_target:.4f} Ha)",
            f"off by {numbers['value_error_mHa']:+.2f} mHa", f"off by {numbers['formula_value_error_Ha']:+.2f} Ha"
        ],
        [
            "Slope", "left over in the Euler equation", pct(numbers["slope_leftover"], 2),
            pct(numbers["formula_slope_leftover"])
        ],
        [
            "Curvature",
            f"kinetic curvature on the {k} softest modes, relative error in the stiffness and softness pictures",
            f"{pct(net[0], 0)} and {pct(net[1], 0)}", f"{pct(formula[0], 0)} and {pct(formula[1], 0)}"
        ]
    ]
    findings = [
        f"Value: the network's T_s + E_xc at the Kohn-Sham density is off by {numbers['value_error_mHa']:+.2f} mHa.",
        f"Slope: {pct(numbers['slope_leftover'], 2)} is left over in the Euler equation (Thomas-Fermi + PBE in "
        f"its place: {pct(numbers['formula_slope_leftover'])}).",
        f"Curvature: on the {k} softest modes the network's kinetic curvature is off by {pct(net[0], 0)} and "
        f"{pct(net[1], 0)} in the two pictures "
        f"(Thomas-Fermi: {pct(formula[0], 0)} and {pct(formula[1], 0)}; a featureless constant: "
        f"{pct(flat[0], 0)} and {pct(flat[1], 0)}).",
        f"Along single directions inside those modes its curvature is {ratios[0]:.2f} to {ratios[-1]:.2f} times "
        f"the exact one (median {np.median(ratios):.2f})" + (
            f"; {pct(on_hydrogen, 0)} of the direction with the lowest ratio sits on hydrogens."
            if "H" in problem.symbols else "."
        ),
        (
            f"Response to a uniform field: its polarisability is {ratio:.2f} times the exact one "
            f"({alpha_net.mean():.1f} against {alpha_exact.mean():.1f} a.u., mean of three axes)." if lowest > 0
            else "The Kohn-Sham density is not at the bottom of a bowl of the network's energy, so it has no "
            "polarisability here."
        ), f"Lowest curvature of the network's total energy at the Kohn-Sham density: {lowest:+.3f} Ha."
    ]
    tables = [
        {
            "caption": "Agreement with Kohn-Sham, order by order",
            "columns": ["Order", "What is compared", "Network", "Thomas-Fermi + PBE (a formula without orbitals)"],
            "rows": rows
        },
        {
            "caption": "Polarisability (mean of three axes, a.u.) when only the softest modes of the exact response "
            "may move",
            "columns": ["Modes free", "Exact curvature", "Network's curvature", "Ratio"],
            "rows": [[m, f"{e:.1f}", f"{n:.1f}", f"{n / e:.2f}"] for m, e, n in by_modes] + [
                ["all", f"{alpha_exact.mean():.1f}", f"{alpha_net.mean():.1f}", f"{ratio:.2f}"]
            ]
        }
    ]
    headline = (
        f"Against Kohn-Sham: value off by {numbers['value_error_mHa']:+.2f} mHa, "
        f"{pct(numbers['slope_leftover'], 2)} of the slope left over, curvature on the {k} softest modes off by "
        f"{pct(net[0], 0)} and {pct(net[1], 0)}, polarisability {ratio:.2f} times the exact one."
    )
    return {
        "key": "agreement", "title": "Does it agree with Kohn-Sham, order by order?", "headline": headline,
        "findings": findings, "tables": tables, "numbers": numbers,
        "method": "Value: the Kohn-Sham total energy minus the terms that are known exactly. "
        "Slope: the Euler equation at the Kohn-Sham density, |P(slope + J p + v)| / |P(J p + v)|. "
        "Curvature: the network's Hessian minus the analytic PBE xc Hessian, against minus the inverse of the "
        "Kohn-Sham response built from orbitals (validation V3 and V4). "
        "Field: linear response at the Kohn-Sham density; validation V8 checks it against real finite-field runs."
    }


def solution(problem, reference, surrogate, cache):
    path = surrogate.search()
    cache["path"] = path
    p = path[-1]
    value, _ = surrogate.value_and_slope(p)
    error = 1000 * (value + reference.known_value(p) + reference.nuclear_repulsion - reference.total_energy)
    change = p - problem.p_ks
    difference = float(reference.density_difference(change)[0])
    numbers = {
        "energy_error_mHa": error, "density_difference_electrons": difference,
        "distance": float(np.linalg.norm(change)), "steps": len(path) - 1
    }
    findings = [
        f"At the density its own optimisation finds, the total energy is off by {error:+.2f} mHa.",
        f"The integral of the absolute difference between that density and the fitted Kohn-Sham density is "
        f"{difference:.3f} electrons, {pct(difference / problem.electrons, 2)} of the {problem.electrons} in the "
        "molecule.",
        f"The package's optimiser took {numbers['steps']} steps from its own starting guess."
    ]
    return {
        "key": "solution", "title": "Does it find the right ground state?",
        "headline": f"Its own ground state: energy off by {error:+.2f} mHa, density off by "
        f"{pct(difference / problem.electrons, 2)}.", "findings": findings, "tables": [], "numbers": numbers,
        "method": "The package's own density optimisation with the paper's settings (gradient descent, step 0.003, "
        "momentum 0.9, stop at a projected gradient of 1e-4) from its own superposition of average atomic densities. "
        "The density error is the integral of the absolute difference, divided by the number of electrons."
    }


def parts(problem, reference, surrogate, cache):
    fixed_value, fixed_slope = surrogate.fixed_part(problem.p_ks)
    cache["fixed_slope"] = fixed_slope
    value, slope = cache["value"], cache["slope"]
    numbers = {
        "fixed_numbers": surrogate.fixed_numbers, "trained_numbers": surrogate.trained_numbers,
        "fixed_value_error_Ha": fixed_value - reference.value_target,
        "fixed_slope_leftover": reference.leftover(fixed_slope), "learned_value_Ha": value - fixed_value,
        "value_error_mHa": 1000 * (value - reference.value_target), "slope_leftover": reference.leftover(slope)
    }
    rows = [
        ["Value", f"off by {numbers['fixed_value_error_Ha']:+.4f} Ha", f"off by {numbers['value_error_mHa']:+.2f} mHa"],
        ["Slope left over", pct(numbers["fixed_slope_leftover"]), pct(numbers["slope_leftover"], 2)],
        ["Curvature", "none: the table is linear in the density", "all of it is learned"]
    ]
    findings = [
        f"The authors' fixed table (their atomic reference module: {surrogate.fixed_numbers:,} numbers computed from "
        f"the training data, not trained) alone gives the value to {abs(numbers['fixed_value_error_Ha']):.3f} Ha "
        f"and leaves {pct(numbers['fixed_slope_leftover'])} of the slope.",
        f"The learned part ({surrogate.trained_numbers:,} trained numbers) adds "
        f"{1000 * numbers['learned_value_Ha']:+.1f} mHa to the value, brings the slope left over down to "
        f"{pct(numbers['slope_leftover'], 2)}, and supplies all of the curvature."
    ]
    headline = (
        f"The fixed table alone gives the value to {abs(numbers['fixed_value_error_Ha']):.3f} Ha and leaves "
        f"{pct(numbers['fixed_slope_leftover'])} of the slope; the trained numbers supply the rest and all of the "
        "curvature."
    )
    return {
        "key": "parts", "title": "What does the fixed table supply, and what do the trained numbers add?",
        "headline": headline, "findings": findings, "numbers": numbers,
        "tables": [
            {
                "caption": "Fixed table against the whole network",
                "columns": ["Quantity", "Fixed table alone", "Whole network"], "rows": rows
            }
        ],
        "method": "By design the network's output is the sum of an atomic reference table and a learned sum over "
        "atoms. The table holds the average slope over the training data for every basis function of every element, "
        "and constants (one per element, one overall) fitted to the training energies. It is evaluated by itself."
    }


def responds_to(problem, reference, surrogate, cache):
    if "value" not in cache:
        cache["value"] = surrogate.value_and_slope(problem.p_ks)[0]
    outputs, slopes = surrogate.atom_outputs(problem.p_ks)
    fixed_value, fixed_slope = surrogate.fixed_part(problem.p_ks)
    own = np.stack([problem.project(s) for s in slopes])
    learned, needed = problem.project(slopes.sum(axis=0)), reference.slope_target - problem.project(fixed_slope)
    groups, per_atom = defaultdict(list), []
    for a in range(problem.n_atoms):
        size = own[a] ** 2
        mine, near = problem.atom_of == a, np.isin(problem.atom_of, np.flatnonzero(problem.bonded[a]))
        row = {
            "atom": a, "kind": problem.kinds[a], "output_Ha": float(outputs[a]),
            "own": float(size[mine].sum() / size.sum()), "bonded": float(size[near].sum() / size.sum()),
            "others": float(size[~mine & ~near].sum() / size.sum()),
            "own_by_angular_type": [
                float(size[mine & (problem.angular == l)].sum() / size[mine].sum()) for l in range(5)
            ]
        }
        per_atom.append(row)
        groups[problem.kinds[a]].append(row)
    rows = []
    for kind, members in sorted(groups.items(), key=lambda item: (item[0].startswith("H"), item[0])):
        mean = lambda key: float(np.mean([m[key] for m in members]))      # noqa: E731
        types = np.mean([m["own_by_angular_type"] for m in members], axis=0)
        rows.append(
            [kind, len(members), pct(mean("own"), 0), pct(mean("bonded"), 0), pct(mean("others"), 0)]
            + [pct(t, 0) for t in types]
        )
    total = learned**2
    by_element = {
        e: float(total[np.array([problem.symbols[a] == e for a in problem.atom_of])].sum() / total.sum())
        for e in sorted(set(problem.symbols))
    }
    by_type = [float(total[problem.angular == l].sum() / total.sum()) for l in range(5)]
    heavy = [r for r in per_atom if not r["kind"].startswith("H")]
    numbers = {
        "atoms": per_atom, "learned_slope_by_element": by_element, "learned_slope_by_angular_type": by_type,
        "outputs_sum_check_Ha": float(outputs.sum() + fixed_value - cache["value"]),
        "learned_against_needed_cosine": float(learned @ needed / (np.linalg.norm(learned) * np.linalg.norm(needed)))
    }
    CACHE.mkdir(exist_ok=True)
    np.savez(
        CACHE / f"{problem.name}.npz", learned=learned, needed=needed, own=own, atom_of=problem.atom_of,
        symbols=np.array(problem.symbols), kinds=np.array(problem.kinds), shell=problem.shell, angular=problem.angular,
        w=problem.w, slope_scale=reference.slope_scale, formula=problem.formula
    )
    own_range = f"{pct(min(r['own'] for r in heavy), 0)} to {pct(max(r['own'] for r in heavy), 0)}"
    findings = [
        f"For the heavy atoms, {own_range} of the change that raises an atom's learned number fastest sits on "
        "that atom's own density coefficients, "
        f"and {pct(min(r['bonded'] for r in heavy), 0)} to {pct(max(r['bonded'] for r in heavy), 0)} on the "
        "atoms bonded to it.",
        "By angular type, the slope of the whole learned part is " + ", ".join(
            f"{pct(t, 0)} {ANGULAR[l]}" for l, t in enumerate(by_type)
        ) + ".",
        "By element: " + ", ".join(f"{pct(share, 0)} on {element}" for element, share in by_element.items()) + "."
    ]
    return {
        "key": "responds_to", "title": "Which change of the density raises each atom's learned number fastest?",
        "headline": f"For the heavy atoms, {own_range} of the change that raises an atom's learned number fastest sits "
        "on that atom's own density coefficients.",
        "findings": findings, "numbers": numbers,
        "tables": [
            {
                "caption": "Where that change sits, by kind of atom (shares of the squared size)",
                "columns": [
                    "Kind of atom", "Atoms", "Own coefficients", "Bonded atoms", "Other atoms"
                ] + [f"Own part: {t}" for t in ANGULAR], "rows": rows
            }
        ],
        "method": "The slope of each atom's learned output with respect to all input coordinates, with the part that "
        "changes the number of electrons removed. The input coordinates are orthonormalised "
        "over the whole molecule, so an atom's own block already contains a little of its neighbours. How the "
        "output is divided between atoms is not a physical quantity; training fixes only the sum."
    }


def wiring(problem, reference, surrogate, cache):
    weights = surrogate.attention(problem.p_ks)
    n, bonded = problem.n_atoms, problem.bonded
    uniform = [1 / n, float(bonded.sum(axis=1).mean() / n), float(1 - (1 + bonded.sum(axis=1)).mean() / n)]
    rows, numbers, heads = [
        ["Uniform attention, for comparison"] + [f"{u:.2f}" for u in uniform] + ["", "", ""]
    ], {"uniform": uniform, "layers": []}, {"bond": {}, "far": {}, "control": {}}
    for k, layer in enumerate(weights):
        itself = layer[np.arange(n), np.arange(n)]
        near = (layer * bonded[:, :, None]).sum(axis=1)
        per_head = np.stack([itself.mean(axis=0), near.mean(axis=0), (1 - itself - near).mean(axis=0)], axis=-1)
        bond, far, own = per_head[:, 1] > 0.5, per_head[:, 2] > 0.5, per_head[:, 0] > 0.5
        heads["bond"][k], heads["far"][k] = bond, far
        rest = np.flatnonzero(~bond & ~far & ~own)[:int(bond.sum())]
        heads["control"][k] = np.isin(np.arange(len(bond)), rest)
        mean = per_head.mean(axis=0)
        numbers["layers"].append(
            {
                "mean_shares": mean.tolist(), "bond_heads": int(bond.sum()), "far_heads": int(far.sum()),
                "strongest_bond_head": float(per_head[:, 1].max())
            }
        )
        rows.append(
            [f"Layer {k + 1}"] + [f"{m:.2f}" for m in mean]
            + [int(bond.sum()), int(far.sum()), int(len(bond) - bond.sum() - far.sum())]
        )
    heads["all"] = {k: np.ones(surrogate.n_heads, dtype=bool) for k in range(surrogate.n_layers)}
    cache["heads"] = heads
    start = cache["path"][0] if "path" in cache else surrogate.search(max_cycle=1)[0]
    other = surrogate.attention(start)
    change = [float(np.abs(other[k] - weights[k]).mean()) for k in range(len(weights))]
    largest = [float(np.abs(other[k] - weights[k]).max()) for k in range(len(weights))]
    difference = float(reference.density_difference(start - problem.p_ks)[0])
    numbers["change_with_density"] = {
        "density_difference_electrons": difference, "mean_change": change, "largest_change": largest,
        "typical_weight": 1 / n
    }
    bond_counts, far_counts = [
        layer["bond_heads"] for layer in numbers["layers"]
    ], [layer["far_heads"] for layer in numbers["layers"]]
    strongest = max(layer["strongest_bond_head"] for layer in numbers["layers"])
    findings = [
        f"Per layer, {min(bond_counts)} to {max(bond_counts)} of the {surrogate.n_heads} heads put more than "
        f"half of their attention on bonded atoms; the strongest puts {pct(strongest, 0)} there, "
        f"where uniform attention would put {pct(uniform[1], 0)}.",
        f"Per layer, {min(far_counts)} to {max(far_counts)} heads put more than half on atoms that are not "
        f"bonded, where uniform attention would put {pct(uniform[2], 0)}.",
        f"Between the Kohn-Sham density and the starting guess (a density {pct(difference / problem.electrons)} away) "
        f"an attention weight changes by {min(change):.3f} to {max(change):.3f} on average, "
        f"where a weight is {1 / n:.2f} on average."
    ]
    return {
        "key": "wiring", "title": "Where do the attention heads look?",
        "headline": f"{min(bond_counts)} to {max(bond_counts)} of the {surrogate.n_heads} heads per layer look mostly "
        "along bonds.", "findings": findings, "numbers": numbers,
        "tables": [
            {
                "caption": "Share of an atom's attention, averaged over atoms",
                "columns": [
                    "", "On itself", "On bonded atoms", "On other atoms", "Heads mostly on bonded atoms",
                    "Heads mostly on other atoms", "Remaining heads"
                ], "rows": rows
            }
        ],
        "method": "The attention weights of every layer and head are recorded during one evaluation. A head counts as "
        "looking along bonds if, averaged over atoms, more than half of its attention goes to bonded atoms. "
        "Attention shows where a head takes information from, not what it computes with it."
    }


def switch_off(problem, reference, surrogate, cache):
    p, curv, heads = problem.p_ks, reference.curvature(), cache["heads"]
    v, stiffness = curv["modes"], curv["stiffness"]
    k = min(SOFT, len(stiffness))
    same_atom = problem.atom_of[:, None] == problem.atom_of[None, :]

    def measure(value, slope, h):
        stiff, soft, _ = share_explained(v[:, :k].T @ (h - curv["xc"]) @ v[:, :k], stiffness[:k])
        a = problem.allowed.T @ (h + reference.j) @ problem.allowed
        return {
            "value_error_mHa": 1000 * (value - reference.value_target), "slope_leftover": reference.leftover(slope),
            "curvature_relative_error": [relative_error(stiff), relative_error(soft)],
            "lowest_curvature_Ha": float(np.linalg.eigvalsh((a + a.T) / 2).min()),
            "between_atoms_share": float((h[~same_atom] ** 2).sum() / (h**2).sum())
        }

    variants = {"Nothing": {**measure(cache["value"], cache["slope"], cache["hessian"]), "heads": 0}}
    for tag, key in (
        ("All heads: no atom sees another", "all"), ("Heads mostly on bonded atoms", "bond"),
        ("Heads mostly on other atoms", "far"), ("A group of the remaining heads", "control")
    ):
        with surrogate.switched_off(heads[key]):
            value, slope = surrogate.value_and_slope(p)
            h = surrogate.hessian()
        variants[tag] = {**measure(value, slope, h), "heads": int(sum(m.sum() for m in heads[key].values()))}
    rows = [
        [
            tag, r["heads"], f"{r['value_error_mHa']:+.1f} mHa",
            pct(r["slope_leftover"], 2 if r["slope_leftover"] < 0.01 else 1),
            f"{pct(r['curvature_relative_error'][0], 0)} and {pct(r['curvature_relative_error'][1], 0)}",
            "yes" if r["lowest_curvature_Ha"] > 0 else f"no ({r['lowest_curvature_Ha']:+.0f} Ha)",
            pct(r["between_atoms_share"], 2)
        ] for tag, r in variants.items()
    ]
    everything, fixed_leftover = variants["All heads: no atom sees another"], reference.leftover(cache["fixed_slope"])
    uncoupled = everything["between_atoms_share"] < 1e-12
    findings = [
        "With every head switched off, the part of the network's Hessian that couples different atoms is "
        f"{pct(everything['between_atoms_share'], 3)} (full network: "
        f"{pct(variants['Nothing']['between_atoms_share'], 2)})"
        + (": the atoms' densities inform each other only through attention." if uncoupled else "."),
        f"With every head switched off the slope left over is {pct(everything['slope_leftover'])}; the fixed "
        f"table alone leaves {pct(fixed_leftover)}.",
        "The numbers for a group of heads change a great deal with exactly which heads are in it, so no ranking "
        "of head types should be read from this table."
    ]
    headline = (
        f"With every attention head switched off the slope left over is {pct(everything['slope_leftover'])}; the fixed "
        f"table alone leaves {pct(fixed_leftover)}."
    )
    return {
        "key": "switch_off", "title": "What breaks when attention heads are switched off?", "headline": headline,
        "findings": findings, "numbers": {"modes": k, "variants": variants},
        "tables": [
            {
                "caption": "A head is switched off by letting it look only at its own atom",
                "columns": [
                    "Switched off", f"Heads (of {surrogate.n_layers * surrogate.n_heads})", "Value error",
                    "Slope left over", "Soft-mode curvature off by", "Still a bowl?", "Hessian between different atoms"
                ], "rows": rows
            }
        ],
        "method": "For each variant the value, the slope and a full Hessian are recomputed at the Kohn-Sham density. "
        "The network was never trained with heads switched off, so a large change shows that a piece is used, not "
        "what it computes."
    }


def descent(problem, reference, surrogate, cache):
    path = cache["path"] if "path" in cache else surrogate.search()
    functional = Functional(problem.system)
    functional.set_hessian(cache["hessian"])
    p_star, e_star, slope_size = functional.minimise(path[-1], functional.v)
    h_star = surrogate.hessian(p_star)
    a = problem.allowed.T @ (h_star + reference.j) @ problem.allowed
    a = (a + a.T) / 2
    difference = reference.density_difference(path - p_star)
    steps = []
    for k, p in enumerate(path):
        z = problem.allowed.T @ (p - p_star)
        steps.append(
            {
                "step": k, "density_difference_electrons": float(difference[k]),
                "energy_mHa": 1000 * (functional.value(p, functional.v)[0] - e_star),
                "parabola_mHa": 500 * float(z @ a @ z)
            }
        )
    ratios = [(s["parabola_mHa"] / s["energy_mHa"], s["step"]) for s in steps if s["energy_mHa"] > 1e-6]

    def stays_within(tolerance):
        first = None
        for ratio, step in reversed(ratios):
            if abs(ratio - 1) > tolerance:
                break
            first = step
        return first

    numbers = {
        "steps": len(path) - 1, "slope_at_minimum": slope_size,
        "lowest_curvature_at_minimum_Ha": float(np.linalg.eigvalsh(a).min()), "start": steps[0],
        "parabola_over_true_lowest": min(r[0] for r in ratios), "parabola_over_true_highest": max(r[0] for r in ratios),
        "within_10_percent_from_step": stays_within(0.10), "within_1_percent_from_step": stays_within(0.01),
        "below_1_mHa_from_step": 1 + max((s["step"] for s in steps if s["energy_mHa"] >= 1.0), default=-1),
        "path": steps
    }
    shown = sorted({0, 1, 2, 5, 10, 20, 50, 100, len(steps) - 1} & set(range(len(steps))))
    rows = [
        [
            k, pct(steps[k]["density_difference_electrons"] / problem.electrons, 3), f"{steps[k]['energy_mHa']:.4g}",
            f"{steps[k]['parabola_mHa']:.4g}",
            f"{steps[k]['parabola_mHa'] / steps[k]['energy_mHa']:.3f}" if steps[k]["energy_mHa"] > 1e-6 else ""
        ] for k in shown
    ]
    start = steps[0]
    findings = [
        f"The starting guess is a density {pct(start['density_difference_electrons'] / problem.electrons)} away from "
        f"the network's minimum and lies {start['energy_mHa']:.1f} mHa above it. "
        f"A parabola with the curvature of the minimum predicts {start['parabola_mHa']:.1f} mHa.",
        f"Over the whole descent the parabola's prediction is {numbers['parabola_over_true_lowest']:.2f} to "
        f"{numbers['parabola_over_true_highest']:.2f} times the true energy.",
        f"The energy stays within 1 mHa of the minimum from step {numbers['below_1_mHa_from_step']} of "
        f"{numbers['steps']}."
    ]
    return {
        "key": "descent", "title": "How far does a parabola describe the descent to its ground state?",
        "headline": "Along its own descent the network's energy is a parabola to within a factor of "
        f"{numbers['parabola_over_true_lowest']:.2f} to {numbers['parabola_over_true_highest']:.2f}.",
        "findings": findings, "numbers": numbers,
        "tables": [
            {
                "caption": "The descent, against a parabola with the curvature of the minimum",
                "columns": [
                    "Step", "Density difference to the minimum", "Energy above the minimum (mHa)", "Parabola (mHa)",
                    "Parabola / true"
                ], "rows": rows
            }
        ],
        "method": "The package's own density optimisation is recorded step by step. Its end point is tightened to a "
        "projected slope below 1e-8 and the Hessian is taken there. "
        "A density difference is the integral of the absolute difference, divided by the number of electrons. "
        "This looks at the network's own energy surface; it does not compare that surface with the exact one "
        "away from the minimum."
    }


QUICK = [checks, agreement, solution, parts, responds_to, wiring]
SLOW = [switch_off, descent]
