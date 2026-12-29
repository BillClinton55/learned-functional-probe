"""One table of the third-derivative results (V5) for every molecule it has been run on.

All numbers are per (0.05 Ha)^3 of bump height, in Hartree. The exact mixed value is close to zero, so the table gives
the network's mixed value relative to the exact ONE-response value instead of a ratio of the two mixed values.

Run: python -m validation.third_table
"""
import json

from probe.molecules import index
from probe.paths import RESULTS
from probe.report import markdown_table

if __name__ == "__main__":
    folder, smiles, rows, table = RESULTS / "validation", index(), {}, []
    for path in sorted(folder.glob("v5_third_derivative_*.json"), key=lambda p: int(p.stem.split("_")[-1])):
        name = "gdb_" + path.stem.split("_")[-1]
        d = json.loads(path.read_text())["numbers"]
        one, mixed = d["one_response"], d["mixed"]
        rows[name] = {
            "exact_one": one["exact"], "network_one": one["network"], "ratio_one": one["ratio"],
            "second_order_ratio": d["second_order_ratio"], "exact_mixed_over_exact_one": mixed["exact"] / one["exact"],
            "network_mixed_over_exact_one": mixed["network"] / one["exact"]
        }
        r = rows[name]
        table.append(
            [
                f"{name} {smiles.get(name, {}).get('smiles', '')}", f"{r['second_order_ratio']:.2f}",
                f"{r['exact_one']:+.2e}", f"{r['network_one']:+.2e}", f"{r['ratio_one']:+.1f}",
                f"{r['exact_mixed_over_exact_one']:+.3f}", f"{r['network_mixed_over_exact_one']:+.2f}"
            ]
        )
    lines = [
        "# Third derivatives along real density changes (V5)", "",
        "Written by `python -m validation.third_table`. A density change is the Kohn-Sham response to a potential bump "
        "of 0.05 hartree on a heavy atom. Exact and network values are in hartree; a network with the right derivative "
        "would have network / exact = 1. The mixed derivative (three bumps on three atoms) is given as a multiple of "
        "the exact one-response value, because its own exact value is close to zero and a ratio to it would mean "
        "nothing.", ""
    ] + markdown_table(
        "",
        [
            "Molecule", "Second derivative, network / exact", "Third derivative along one response, exact", "network",
            "network / exact", "Mixed third derivative, exact (multiple)", "network (multiple)"
        ], table
    )
    (folder / "third_table.md").write_text("\n".join(lines) + "\n")
    (folder / "third_table.json").write_text(json.dumps(rows, indent=1) + "\n")
    print("\n".join(lines))
