"""Can what the network learned be written down as a library of reusable atoms?

probe.run saves, for every atom, what has to be added to the authors' fixed table to get the slope of T_s + E_xc on
that atom's own density coefficients. Two versions are saved: `learned` (what the network's trained part adds) and
`needed` (what Kohn-Sham says must be added; no network). This script asks two questions of these vectors.

  1. Likeness. How alike are the vectors of two atoms of one element in different molecules (cosine; 1 = the same
     pattern, 0 = unrelated)? For atoms of the same kind (element and bonded neighbours), for different kinds, and with
     the orientation of the atom's frame removed (one number per shell: its length).
  2. Library. Leave one molecule out: predict its slope from the average over atoms of the same kind in the OTHER
     molecules, and measure what is left over in the Euler equation. For comparison: the fixed table alone, an average
     per element, and the network itself.

    python -m probe.library [MOLECULE ...]      default: every molecule in geometries/index.json

Run probe.run on the molecules first. Output: results/library.md and library.json.
"""
import json
import sys
from collections import defaultdict
from itertools import combinations

import numpy as np

from probe.molecules import index
from probe.paths import CACHE, RESULTS
from probe.report import markdown_table


def cosine(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def without_orientation(vector, shell, angular):
    """One number per shell of the atom: the value for an s shell, the length for the others."""
    return np.array(
        [
            vector[shell == s][0] if angular[shell == s][0] == 0 else np.linalg.norm(vector[shell == s])
            for s in np.unique(shell)
        ]
    )


def load(names):
    atoms, molecules = [], {}
    for name in names:
        file = CACHE / f"{name}.npz"
        if not file.exists():
            raise SystemExit(f"no saved vectors for {name}: run  python -m probe.run --quick {name}  first")
        data = np.load(file)
        scale = float(data["slope_scale"])
        m = molecules[name] = {
            "formula": str(data["formula"]), "atom_of": data["atom_of"], "symbols": [str(s) for s in data["symbols"]],
            "kinds": [str(k) for k in data["kinds"]], "needed": data["needed"], "w": data["w"], "scale": scale,
            "network": float(np.linalg.norm(data["learned"] - data["needed"]) / scale),
            "table_alone": float(np.linalg.norm(data["needed"]) / scale)
        }
        for a, (symbol, kind) in enumerate(zip(m["symbols"], m["kinds"])):
            block = m["atom_of"] == a
            atoms.append(
                {
                    "molecule": name, "element": symbol, "kind": kind, "learned": data["learned"][block],
                    "needed": data["needed"][block],
                    "shape": without_orientation(data["learned"][block], data["shell"][block], data["angular"][block])
                }
            )
    return atoms, molecules


def likeness(atoms):
    """Mean cosine between atoms of one element in different molecules: per element, and per kind of atom."""
    per_element, per_kind = defaultdict(dict), defaultdict(dict)
    for vector in ("learned", "shape", "needed"):
        for element in sorted({a["element"] for a in atoms}):
            same, different, by_kind = [], [], defaultdict(list)
            for x, y in combinations([a for a in atoms if a["element"] == element], 2):
                if x["molecule"] != y["molecule"]:
                    value = cosine(x[vector], y[vector])
                    if x["kind"] == y["kind"]:
                        same.append(value)
                        by_kind[x["kind"]].append(value)
                    else:
                        different.append(value)
            per_element[element][vector] = {
                "same_kind": float(np.mean(same)) if same else None,
                "different_kind": float(np.mean(different)) if different else None, "pairs": [len(same), len(different)]
            }
            for kind, values in by_kind.items():
                per_kind[kind][vector] = {
                    "mean": float(np.mean(values)), "lowest": float(np.min(values)), "pairs": len(values)
                }
    for kind in per_kind:
        members = [a for a in atoms if a["kind"] == kind]
        per_kind[kind]["atoms"], per_kind[kind]["molecules"] = len(members), len({a["molecule"] for a in members})
    return dict(per_element), dict(per_kind)


def leave_one_out(atoms, molecules):
    """Slope left over for every molecule when it is predicted from the other molecules."""
    out = {}
    for name, m in molecules.items():
        project = lambda x, w=m["w"]: x - (x @ w) * w        # noqa: E731
        row = {"table_alone": m["table_alone"], "network": m["network"]}
        for vector in ("needed", "learned"):
            per_element, per_kind, lonely = np.zeros_like(m["needed"]), np.zeros_like(m["needed"]), 0
            for a, (symbol, kind) in enumerate(zip(m["symbols"], m["kinds"])):
                block = m["atom_of"] == a
                elsewhere = [x[vector] for x in atoms if x["molecule"] != name and x["element"] == symbol]
                like = [x[vector] for x in atoms if x["molecule"] != name and x["kind"] == kind]
                per_element[block] = np.mean(elsewhere, axis=0) if elsewhere else 0.0
                per_kind[block] = np.mean(like, axis=0) if like else per_element[block]
                lonely += not like
            row[f"per_element_from_{vector}"] = float(np.linalg.norm(project(per_element) - m["needed"]) / m["scale"])
            row[f"per_kind_from_{vector}"] = float(np.linalg.norm(project(per_kind) - m["needed"]) / m["scale"])
        row["atoms"], row["atoms_without_like"] = len(m["kinds"]), int(lonely)
        out[name] = row
    return out


def main(names):
    known = index()
    names = names or list(known)
    if len(names) < 3:
        raise SystemExit("give at least three molecules")
    atoms, molecules = load(names)
    per_element, per_kind = likeness(atoms)
    rows = leave_one_out(atoms, molecules)
    covered = [r for r in rows.values() if r["atoms_without_like"] == 0]
    keys = ("table_alone", "per_element_from_needed", "per_kind_from_needed", "per_kind_from_learned", "network")
    mean = {key: float(np.mean([r[key] for r in rows.values()])) for key in keys}
    mean_covered = {key: float(np.mean([r[key] for r in covered])) for key in keys} if covered else {}
    p = lambda x, digits=1: f"{100 * x:.{digits}f}%"        # noqa: E731
    show = lambda x: "" if x is None else f"{x:.2f}"        # noqa: E731
    by_error = sorted(rows, key=lambda k: rows[k]["per_kind_from_needed"])
    best, worst = by_error[0], by_error[-1]
    label = lambda k: f"{k} {known.get(k, {}).get('smiles', molecules[k]['formula'])}"        # noqa: E731

    lines = [
        f"# Can the learned part be written down as a library of atoms? ({len(names)} molecules, {len(atoms)} atoms)",
        "", "Written by `python -m probe.library`. Every molecule is predicted from the others.", "", "## In short", "",
        f"- One entry per kind of atom (element and bonded neighbours) leaves {p(mean['per_kind_from_needed'])} "
        f"of the slope on average. The authors' fixed table alone leaves {p(mean['table_alone'])}, one entry per "
        f"element {p(mean['per_element_from_needed'])}, and the network {p(mean['network'], 2)}.",
        f"- For the {len(covered)} molecules in which every atom has a like atom elsewhere, one entry per kind "
        f"of atom leaves {p(mean_covered.get('per_kind_from_needed', float('nan')))} on average.",
        f"- Best case {label(best)} ({p(rows[best]['per_kind_from_needed'])}; the fixed table alone leaves "
        f"{p(rows[best]['table_alone'])}), worst case {label(worst)} ({p(rows[worst]['per_kind_from_needed'])}; "
        f"{p(rows[worst]['table_alone'])}).",
        f"- These libraries are built from Kohn-Sham data alone ({p(mean['per_kind_from_needed'], 2)}); one built from "
        f"what the network's learned part adds leaves {p(mean['per_kind_from_learned'], 2)}.", "",
        "## Are atoms of the same kind alike?", ""
    ]
    lines += markdown_table(
        "Likeness of two atoms of one element in different molecules (1 = the same pattern, 0 = unrelated)",
        [
            "Element", "Same kind of atom", "Different kind", "Same kind, orientation removed",
            "Different kind, orientation removed"
        ],
        [
            [
                e, show(v["learned"]["same_kind"]), show(v["learned"]["different_kind"]), show(v["shape"]["same_kind"]),
                show(v["shape"]["different_kind"])
            ] for e, v in per_element.items()
        ]
    )
    lines += [""] + markdown_table(
        "By kind of atom (at least three atoms in at least two molecules)",
        ["Kind of atom", "Atoms", "Molecules", "Likeness", "Lowest pair", "Orientation removed"],
        [
            [
                k, v["atoms"], v["molecules"], show(v["learned"]["mean"]), show(v["learned"]["lowest"]),
                show(v["shape"]["mean"])
            ] for k,
            v in sorted(
                per_kind.items(), key=lambda kv: (kv[0].startswith("H"), kv[0])
            ) if v["atoms"] >= 3 and v["molecules"] >= 2
        ]
    )
    lines += [
        "",
        "*How to read it.* A kind is an element with its bonded neighbours: C[CHHH] is a carbon bonded to one "
        "carbon and three hydrogens. The network writes an atom's density in a frame that follows its two "
        "nearest heavy atoms, "
        "so the frame does not turn with the hydrogens of a methyl, hydroxyl or amine group. \"Orientation "
        "removed\" keeps only the size of each shell. That comparison is cruder and also rates unlike atoms as "
        "fairly alike.", "", "## Can it be written down?", ""
    ]
    lines += markdown_table(
        "Slope left over in the Euler equation when each molecule is predicted from the others",
        [
            "Molecule", "Fixed table alone", "One entry per element", "One entry per kind of atom", "The network",
            "Atoms with no like atom elsewhere"
        ],
        [
            [
                label(k), p(r["table_alone"]), p(r["per_element_from_needed"]), p(r["per_kind_from_needed"]),
                p(r["network"], 2), f"{r['atoms_without_like']} of {r['atoms']}"
            ] for k, r in rows.items()
        ] + [[
            "Mean", p(mean["table_alone"]), p(mean["per_element_from_needed"]), p(mean["per_kind_from_needed"]),
            p(mean["network"], 2), ""
        ]]
    )
    lines += [
        "",
        "*How it was measured.* For every atom, what must be added to the fixed table's slope (from Kohn-Sham, "
        "through the Euler equation) is replaced by the average over atoms of the same kind in the other molecules. "
        "An atom with no like atom elsewhere gets the average of its element."
    ]
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "library.md").write_text("\n".join(lines) + "\n")
    (RESULTS / "library.json").write_text(
        json.dumps(
            {
                "molecules": names, "atoms": len(atoms), "likeness_per_element": per_element,
                "likeness_per_kind": per_kind, "leave_one_out": rows, "mean": mean,
                "mean_where_every_atom_has_a_like_atom": mean_covered,
                "molecules_where_every_atom_has_a_like_atom": len(covered)
            }, indent=1
        ) + "\n"
    )
    print("\n".join(lines[4:9]))


if __name__ == "__main__":
    main(sys.argv[1:])
