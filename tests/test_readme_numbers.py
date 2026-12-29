"""Every calculated number quoted in README.md is rebuilt here from results/. If a result changes, these tests fail
until the text is changed as well. Run: python -m unittest"""
import json
import re
import unittest
from statistics import mean

import numpy as np

from probe.collect import STIFFNESS_BANDS
from probe.molecules import bonded_neighbours, read_xyz
from probe.paths import GEOMETRIES, RESULTS, ROOT

# Numbers in the results sections of README.md that are definitions or come from elsewhere, not from results/
NOT_CALCULATED_HERE = (
    "50 softest modes", "100 softest modes", "by 0.05 bohr", "PyTorch 2.4.1",
    "the authors report 0.64 mHa on their test set"
)

WORDS = {3: "three", 4: "four", 7: "seven"}


def load(name):
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def one_line(text):
    return " ".join(text.split())


def has_ring_of_three(name):
    symbols, xyz = read_xyz(GEOMETRIES / f"{name}.xyz")
    heavy = [i for i, s in enumerate(symbols) if s != "H"]
    bonded = bonded_neighbours(symbols, xyz)[np.ix_(heavy, heavy)].astype(int)
    return np.trace(bonded @ bonded @ bonded) > 0


def between(statistic, form):
    return f"{form.format(statistic['lowest'])} to {form.format(statistic['highest'])}"


def spread(statistic, form):
    return f"{form.format(statistic['median'])} ({between(statistic, form)})"


def quoted():
    """The passages of README.md that quote results, written from results/."""
    summary, library = load("summary.json"), load("library.json")
    molecules, statistics = summary["molecules"], summary["statistics"]
    first, held_out, everything = (statistics[key] for key in ("first", "held_out", "all"))
    stiffness = {band: everything[f"stiffness_ratio_{band}"]["median"] for band in STIFFNESS_BANDS}
    trained_on = sum(m["split_rebuilt"] == "training" for m in molecules.values() if m["set"] == "first")
    field = load("validation/v8_field_response_gdb_14.json")["numbers"]
    basis = load("studies/polarisability_basis_gdb_14.json")
    third = [row["ratio_one"] for row in load("validation/third_table.json").values()]
    moved = [
        row["network_change_mHa"] for row in load("validation/v7_density_only_gdb_14.json")["numbers"]["part_b"]
        if row["step_bohr"] == 0.05
    ]
    full_reports = {name: load(f"reports/{name}.json")["sections"] for name in ("gdb_12", "gdb_14", "gdb_15")}
    parts = full_reports["gdb_14"]["parts"]
    off = [r["switch_off"]["variants"]["All heads: no atom sees another"] for r in full_reports.values()]
    tables = [r["parts"]["fixed_slope_leftover"] for r in full_reports.values()]
    formula = mean(m["formula_slope_leftover"] for m in molecules.values())
    ammonia = next(m for m in load("studies/small_molecules.json") if m["name"] == "ammonia")["errors_mHa"]
    smooth = load("validation/v6_smoothness_gdb_14.json")["numbers"]
    nested, numerical = smooth["layer_norm_test"]["built-in layer norm"][:2]
    whole = [d["third_nested_relative_error"] for d in smooth["directions"].values()]
    sizes = json.loads((GEOMETRIES / "index.json").read_text(encoding="utf-8")).values()
    symbols = {symbol for name in molecules for symbol in read_xyz(GEOMETRIES / f"{name}.xyz")[0]}
    elements = [symbol for symbol in "HCNOF" if symbol in symbols]

    def row(label, key, form):
        return f"| {label} | {spread(first[key], form)} | {spread(held_out[key], form)} |"

    return {
        "molecules": f"{everything['molecules']} small molecules from the QM9 set",
        "split": f"Of the {first['molecules']} from the start of that set, {trained_on} were training molecules of the "
        f"network; the {held_out['molecules']} held-out ones are all test molecules",
        "slope": f"misses it by {between(everything['slope_leftover'], '{:.2%}')}",
        "energy": f"off by {everything['own_energy_error_mHa']['mean_absolute']:.2f} mHa on average",
        "curvature": f"off by {between(everything['curvature_stiffness'], '{:.0%}')}",
        "curvature_formula": between(everything["formula_curvature_stiffness"], "{:.0%}"),
        "curvature_worst": between(everything["softest_direction"], "{:.2f}"),
        "stiffness": f"network / exact is {stiffness['below_10']:.2f} for modes with an exact curvature below 10 "
        f"atomic units, {stiffness['10_to_100']:.2f} from 10 to 100, {stiffness['100_to_1000']:.2f} from 100 to 1000 "
        f"and {stiffness['above_1000']:.3f} above",
        "field": f"{between(everything['polarisability_ratio'], '{:.1f}')} times the Kohn-Sham one for all "
        f"{everything['molecules']} molecules",
        "field_soft": f"it is {between(everything['polarisability_ratio_100_modes'], '{:.2f}')} times",
        "field_ethanol": f"{mean(field['alpha_network_minimised']):.1f} a.u. for ethanol, against "
        f"{mean(field['alpha_kohn_sham']):.1f} from Kohn-Sham in the training basis and "
        f"{basis['aug-cc-pVTZ']['mean']:.1f} in the much larger aug-cc-pVTZ basis",
        "third": f"{min(third):+.0f} to {max(third):+.0f} times the exact value in {WORDS[len(third)]} molecules",
        "positions": f"by up to {max(abs(x) for x in moved):.1f} mHa",
        "table_first_line": f"| Median (lowest to highest) | Start of QM9 ({first['molecules']}) | "
        f"Held-out test molecules ({held_out['molecules']}) |",
        "table_energy": row("Energy error at the network's own ground state (mHa)", "own_energy_error_mHa", "{:+.2f}"),
        "table_density": row("Density error there", "density_error", "{:.2%}"),
        "table_slope": row("Slope left over", "slope_leftover", "{:.2%}"),
        "table_curvature": row("Curvature error on the 50 softest modes", "curvature_stiffness", "{:.0%}"),
        "table_softness": row("The same for the inverse matrices (softness)", "curvature_softness", "{:.0%}"),
        "table_field": row("Polarisability, network / Kohn-Sham", "polarisability_ratio", "{:.2f}"),
        "inside_sizes": f"{parts['fixed_numbers']} numbers computed from the training data, and a learned sum over "
        f"atoms with {parts['trained_numbers'] / 1e6:.1f} million trained numbers",
        "inside_slope": f"leaves {library['mean']['table_alone']:.1%} of the slope on average "
        f"(Thomas-Fermi: {formula:.0%}), the whole network {library['mean']['network']:.2%}",
        "inside_heads": f"{min(x['slope_leftover'] for x in off):.1%} to {max(x['slope_leftover'] for x in off):.1%} "
        f"of the slope is left over in {WORDS[len(off)]} molecules, against {min(tables):.1%} to {max(tables):.1%} "
        "with the table alone",
        "inside_library": f"leaves {library['mean']['per_kind_from_needed']:.1%} of the slope",
        "note_ammonia": f"{WORDS[len(ammonia)]} set-ups of ammonia gave energy errors from {min(ammonia):+.0f} to "
        f"{max(ammonia):+.0f} mHa",
        "note_layer_norm": f"off by {abs(nested / numerical - 1):.0%} in a minimal test and by {min(whole):.1%} and "
        f"{max(whole):.1%} for the whole network along two directions",
        "limits_sizes": f"Small molecules of {', '.join(elements[:-1])} and {elements[-1]}: "
        f"{min(m['heavy_atoms'] for m in sizes)} to {max(m['heavy_atoms'] for m in sizes)} heavy atoms, at most "
        f"{max(m['atoms'] for m in sizes)} atoms in all"
    }


class ReadmeNumbers(unittest.TestCase):
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    pitfalls = (ROOT / "docs" / "pitfalls.md").read_text(encoding="utf-8")

    def test_every_quoted_result_follows_from_the_results(self):
        text = one_line(self.readme)
        passages = quoted()
        for key, passage in passages.items():
            with self.subTest(key):
                self.assertIn(passage, text)
        self.assertIn(passages["note_ammonia"], one_line(self.pitfalls))

    def test_the_results_sections_contain_no_other_number(self):
        text = one_line(self.readme[self.readme.index("## Findings"):self.readme.index("## The tool")])
        for passage in (*quoted().values(), *NOT_CALCULATED_HERE):
            text = text.replace(passage, " ")
        text = re.sub(r"\]\([^)]*\)", "]", text)         # targets of links
        text = re.sub(r"(?<= )\d\. ", "", text)          # the numbers of a numbered list
        self.assertEqual(re.findall(r"\S*\d\S*", text), [])

    def test_statements_about_several_molecules(self):
        """Statements of README.md that are not a number."""
        molecules, library = load("summary.json")["molecules"], load("library.json")["leave_one_out"]
        self.assertEqual(load("summary.json")["missing"], [])
        self.assertTrue(all(m["well_defined"] for m in molecules.values()))
        self.assertTrue(all(m["split_rebuilt"] == "test" for m in molecules.values() if m["set"] == "held_out"))
        groups = load("summary.json")["statistics"]
        for band in STIFFNESS_BANDS:        # the agreement fades in the same way in smaller and larger molecules
            first, held_out = (groups[g][f"stiffness_ratio_{band}"]["median"] for g in ("first", "held_out"))
            self.assertLess(abs(first - held_out), 0.05)
        strained = [name for name in molecules if has_ring_of_three(name)]
        self.assertEqual(len(strained), 4)
        for name in strained:               # the library of atoms is worse than the table alone for all four
            self.assertGreater(library[name]["per_kind_from_needed"], library[name]["table_alone"])
        for name in ("gdb_12", "gdb_14", "gdb_15"):     # without attention the atoms do not influence each other
            variants = load(f"reports/{name}.json")["sections"]["switch_off"]["variants"]
            self.assertLess(variants["All heads: no atom sees another"]["between_atoms_share"], 1e-12)


if __name__ == "__main__":
    unittest.main()
