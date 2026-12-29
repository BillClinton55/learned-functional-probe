"""One table over the molecules of geometries/index.json: their reports -> results/summary.md and summary.json.

    python -m probe.collect

They are grouped as in that file: `first` (from the start of QM9, nearly all of them training molecules of the
network) and `held_out` (from its rebuilt test split). Reports on other molecules are left out.
"""
import json

import numpy as np

from probe.molecules import index
from probe.paths import RESULTS
from probe.report import markdown_table

QUANTITIES = {        # key: (label, how to print it)
    "own_energy_error_mHa": ("Energy error at its own ground state (mHa)", "{:+.2f}"),
    "density_error": ("Density error at its own ground state", "{:.2%}"),
    "slope_leftover": ("Slope left over", "{:.2%}"),
    "curvature_stiffness": ("Curvature error, 50 softest modes, stiffness picture", "{:.0%}"),
    "curvature_softness": ("The same, softness picture", "{:.0%}"),
    "softest_direction": ("Lowest network / exact curvature along one direction in those modes", "{:.2f}"),
    "stiffness_ratio_below_10": ("Network / exact stiffness, median over modes with an exact stiffness < 10", "{:.2f}"),
    "stiffness_ratio_10_to_100": ("The same, exact stiffness 10 to 100", "{:.2f}"),
    "stiffness_ratio_100_to_1000": ("The same, 100 to 1000", "{:.2f}"),
    "stiffness_ratio_above_1000": ("The same, above 1000", "{:.3f}"),
    "polarisability_ratio_100_modes": ("Polarisability, 100 softest modes free, network / exact", "{:.2f}"),
    "polarisability_ratio": ("Polarisability, network / exact", "{:.2f}"),
    "table_slope_leftover": ("Slope left over with the fixed table alone", "{:.1%}"),
}
STIFFNESS_BANDS = {        # exact stiffness in atomic units
    "below_10": (0, 10), "10_to_100": (10, 100), "100_to_1000": (100, 1000), "above_1000": (1000, np.inf)
}
PER_MOLECULE = (
    "own_energy_error_mHa", "density_error", "slope_leftover", "curvature_stiffness", "curvature_softness",
    "softest_direction", "polarisability_ratio", "table_slope_leftover"
)


def stiffness_ratio(modes, low, high):
    """Median of network / exact stiffness over the modes whose exact stiffness lies between low and high.
    Mode numbers would not do: a larger molecule has more modes of every kind, so number 200 is softer there."""
    network, exact = np.array(modes["network_stiffness"]), np.array(modes["exact_stiffness"])
    band = (exact >= low) & (exact < high)
    return float(np.median(network[band] / exact[band]))


def extract(report):
    s = report["sections"]
    a = s["agreement"]
    k = str(a["ratio_along_directions"]["modes"])
    error = a["curvature_relative_error"][k]
    return {
        "formula": report["formula"],
        "well_defined": s["checks"]["repeat_difference_Ha"] < 1e-8 and not s["checks"]["cautions"],
        "split_rebuilt": s["checks"]["split_rebuilt"], "own_energy_error_mHa": s["solution"]["energy_error_mHa"],
        "energy_error_at_ks_density_mHa": a["value_error_mHa"],
        "density_error": s["solution"]["density_difference_electrons"] / s["checks"]["electrons"],
        "electrons": s["checks"]["electrons"],
        "slope_leftover": a["slope_leftover"], "formula_slope_leftover": a["formula_slope_leftover"],
        "curvature_stiffness": error["network"][0], "curvature_softness": error["network"][1],
        "formula_curvature_stiffness": error["formula"][0], "formula_curvature_softness": error["formula"][1],
        "featureless_curvature_stiffness": error["featureless"][0],
        "featureless_curvature_softness": error["featureless"][1],
        "softest_direction": a["ratio_along_directions"]["lowest"],
        "median_direction": a["ratio_along_directions"]["median"],
        "stiffest_direction": a["ratio_along_directions"]["highest"],
        "softest_direction_on_hydrogens": a["ratio_along_directions"]["softest_direction_on_hydrogens"],
        **{
            f"stiffness_ratio_{label}": stiffness_ratio(a["modes"], *band)
            for label, band in STIFFNESS_BANDS.items()
        }, "lowest_curvature_Ha": a["lowest_curvature_Ha"],
        "polarisability_ratio_100_modes": next(
            network / exact for modes, exact, network in a["polarisability"]["by_modes_free"] if modes == 100
        ),
        "polarisability_exact": float(np.mean(a["polarisability"]["exact"])),
        "polarisability_network": float(np.mean(a["polarisability"]["network"])),
        "polarisability_ratio": a["polarisability"]["ratio_of_means"],
        "table_value_error_Ha": s["parts"]["fixed_value_error_Ha"],
        "table_slope_leftover": s["parts"]["fixed_slope_leftover"]
    }


def statistics(rows):
    """Median, lowest and highest of every number, and mean absolute errors of the energies."""
    out = {"molecules": len(rows)}
    for key in next(iter(rows.values())):
        values = [r[key] for r in rows.values()]
        if all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in values):
            out[key] = {
                "median": float(np.median(values)), "lowest": float(np.min(values)), "highest": float(np.max(values))
            }
    for key in ("own_energy_error_mHa", "energy_error_at_ks_density_mHa", "table_value_error_Ha"):
        out[key]["mean_absolute"] = float(np.mean([abs(r[key]) for r in rows.values()]))
    return out


def main():
    known, rows = index(), {}
    for name, about in known.items():
        path = RESULTS / "reports" / f"{name}.json"
        if path.exists():
            rows[name] = {**extract(json.loads(path.read_text())), "smiles": about["smiles"], "set": about["set"]}
    missing = [name for name in known if name not in rows]
    sets = {label: {k: r for k, r in rows.items() if r["set"] == label} for label in ("first", "held_out")}
    stats = {label: statistics(group) for label, group in {**sets, "all": rows}.items() if group}
    (RESULTS / "summary.json").write_text(
        json.dumps({"statistics": stats, "molecules": rows, "missing": missing}, indent=1) + "\n"
    )

    fmt = lambda key, x: QUANTITIES[key][1].format(x)        # noqa: E731
    lines = [
        f"# Summary over {len(rows)} molecules", "",
        "Written by `python -m probe.collect` from `results/reports/`. \"Exact\" is Kohn-Sham PBE/6-31G(2df,p). "
        "[docs/methods.md](../docs/methods.md) defines every quantity.", ""
    ]
    table = []
    for key, (label, _) in QUANTITIES.items():
        row = [label]
        for group in ("first", "held_out"):
            if group in stats:
                q = stats[group][key]
                row.append(f"{fmt(key, q['median'])} ({fmt(key, q['lowest'])} to {fmt(key, q['highest'])})")
        table.append(row)
    lines += markdown_table(
        "Median (lowest to highest)",
        ["Quantity"] + [
            f"{'From the start of QM9' if g == 'first' else 'Held-out test molecules'} ({stats[g]['molecules']})"
            for g in ("first", "held_out") if g in stats
        ], table
    )
    lines += [
        "",
        "Mean absolute energy error at the network's own ground state: " + ", ".join(
            f"{stats[g]['own_energy_error_mHa']['mean_absolute']:.2f} mHa ({g.replace('_', '-')}, "
            f"{stats[g]['molecules']} molecules)" for g in ("first", "held_out") if g in stats
        ) + ".", "",
        "The held-out molecules are larger. A larger molecule has more soft modes, so its 50 or 100 softest are a "
        "softer selection. The rows sorted by exact stiffness do not depend on size in this way.", ""
    ]
    lines += markdown_table(
        "Every molecule", ["Molecule", "SMILES", "Split (rebuilt)"] + [QUANTITIES[key][0] for key in PER_MOLECULE],
        [
            [f"[{k}](reports/{k}.md)", r["smiles"], r["split_rebuilt"]] + [fmt(key, r[key]) for key in PER_MOLECULE]
            for k, r in rows.items()
        ]
    )
    if missing:
        lines += ["", f"No report yet for: {', '.join(missing)}."]
    (RESULTS / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
