"""Draw the three figures of the README from results/. No calculation is made here.

Run: python figures/make_figures.py        (after probe.run, probe.library and probe.collect)
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
INK, SECOND, GRID, BLUE, ORANGE = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK, "axes.labelcolor": SECOND,
        "xtick.color": SECOND, "ytick.color": SECOND, "axes.edgecolor": GRID, "axes.spines.top": False,
        "axes.spines.right": False, "figure.facecolor": "white"
    }
)


def load(name):
    return json.loads((RESULTS / name).read_text())


def save(fig, name, title):
    """Title above everything, starting at the left edge of the figure."""
    fig.canvas.draw()
    box = fig.get_tightbbox()
    width, height = fig.get_size_inches()
    fig.text(box.x0 / width, box.y1 / height + 0.04, title, fontsize=11, fontweight="bold", va="bottom")
    fig.savefig(HERE / f"{name}.png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", f"figures/{name}.png")


def curvature(molecule="gdb_14", label="ethanol"):
    modes = load(f"reports/{molecule}.json")["sections"]["agreement"]["modes"]
    exact, network, formula = (
        np.array(modes[k]) for k in ("exact_stiffness", "network_stiffness", "formula_stiffness")
    )
    x = np.arange(1, len(exact) + 1)
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    ax.set_yscale("log")
    ax.grid(axis="y", color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    shown = x <= 300
    for values, colour, name in (
        (exact, INK, "Kohn-Sham (exact)"), (formula, ORANGE, "Thomas-Fermi"), (network, BLUE, "Network")
    ):
        ok = shown & (values > 0)
        ax.plot(x[ok], values[ok], color=colour, linewidth=2, solid_capstyle="round", solid_joinstyle="round")
        ax.annotate(
            name, (300, np.median(values[280:300])), xytext=(8, 0), textcoords="offset points", va="center",
            annotation_clip=False
        )
    ax.set_xlim(1, 300)
    ax.set_xlabel("Mode of the exact response, softest to stiffest")
    ax.set_ylabel("Kinetic stiffness of the mode (atomic units)")
    save(fig, "curvature", f"The network follows the exact curvature of {label} only on the softer modes")


def polarisability():
    molecules = load("summary.json")["molecules"]
    groups = (("first", "Start of QM9", BLUE), ("held_out", "Held-out test molecules", ORANGE))
    fig, ax = plt.subplots(figsize=(6.6, 2.5))
    ax.grid(axis="x", color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    top = max(r["polarisability_ratio"] for r in molecules.values())
    for row, (key, label, colour) in enumerate(groups):
        values = sorted(r["polarisability_ratio"] for r in molecules.values() if r["set"] == key)
        spread = [((i % 5) - 2) * 0.07 for i in range(len(values))]  # keeps neighbouring dots apart; carries no meaning
        ax.scatter(
            values, [1 - row + s for s in spread], s=60, color=colour, edgecolor="white", linewidth=1.2, zorder=3
        )
        ax.text(-0.02, (1 - row + 0.5) / 2, f"{label} ({len(values)})", transform=ax.transAxes, ha="right", va="center")
    ax.axvline(1, color=SECOND, linewidth=1.5, linestyle=(0, (4, 3)))
    ax.text(1.03, 1.47, "Kohn-Sham", color=SECOND, va="top")
    ax.set_ylim(-0.5, 1.5)
    ax.set_xlim(0, np.ceil(top * 2) / 2)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Static dipole polarisability, network / Kohn-Sham (mean of three axes)")
    save(fig, "polarisability", "The network's polarisability is far too large for every molecule")


def slope():
    statistics, mean = load("summary.json"), load("library.json")["mean"]
    formula = float(np.mean([r["formula_slope_leftover"] for r in statistics["molecules"].values()]))
    bars = [
        ("Thomas-Fermi + PBE, a formula", formula), ("The authors' fixed table alone", mean["table_alone"]),
        ("Table + one library entry per element", mean["per_element_from_needed"]),
        ("Table + one entry per kind of atom", mean["per_kind_from_needed"]), ("The whole network", mean["network"])
    ]
    fig, ax = plt.subplots(figsize=(6.6, 2.7))
    y = np.arange(len(bars))[::-1]
    values = [100 * v for _, v in bars]
    ax.barh(y, values, height=0.55, color=BLUE)
    for yi, v in zip(y, values):
        ax.text(v + 0.6, yi, f"{v:.1f}%", va="center")
    ax.set_yticks(y, [label for label, _ in bars], color=INK)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_xlim(0, max(values) * 1.12)
    count = len(statistics["molecules"])
    save(fig, "slope", f"Slope left over at the Kohn-Sham density, mean of {count} molecules")


if __name__ == "__main__":
    wanted = sys.argv[1:] or ["curvature", "polarisability", "slope"]
    for name in wanted:
        globals()[name]()
