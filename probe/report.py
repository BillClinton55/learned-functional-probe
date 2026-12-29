"""Turns the sections produced by battery.py into one readable report (Markdown) and one file of numbers (JSON)."""
import json
import time

from probe.paths import RESULTS


def markdown_table(caption, columns, rows):
    lines = [f"**{caption}**", ""] if caption else []
    lines += ["| " + " | ".join(str(c) for c in columns) + " |", "| " + " | ".join("---" for _ in columns) + " |"]
    return lines + ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]


def write(problem, surrogate, sections, seconds, mode):
    """Writes results/reports/<molecule>.md and .json and returns the two paths."""
    folder = RESULTS / "reports"
    folder.mkdir(parents=True, exist_ok=True)
    lines = [
        f"# What the network does on {problem.name} ({problem.formula})", "",
        f"Written by `python -m probe.run` on {time.strftime('%d %B %Y')}. {problem.n_atoms} atoms, "
        f"{problem.electrons} electrons, {problem.n} input coordinates (density coefficients). "
        f"Network: the released STRUCTURES25 checkpoint trained-on-qm9 ({surrogate.trained_numbers:,} trained "
        "numbers). Reference: Kohn-Sham PBE/6-31G(2df,p). \"Exact\" means that reference. "
        f"Run time {seconds:.0f} s" + (", without the two slow tests." if mode == "quick" else "."), "",
        "All numbers are for this one molecule.", "", "## In short", ""
    ]
    lines += [f"- {section['headline']}" for section in sections]
    for section in sections:
        lines += ["", f"## {section['title']}", ""] + [f"- {finding}" for finding in section["findings"]]
        for t in section["tables"]:
            lines += [""] + markdown_table(t["caption"], t["columns"], t["rows"])
        lines += ["", f"*How it was measured.* {section['method']}"]
    (folder / f"{problem.name}.md").write_text("\n".join(lines) + "\n")
    numbers = {
        "molecule": problem.name, "formula": problem.formula, "mode": mode, "seconds": round(seconds),
        "sections": {section["key"]: section["numbers"] for section in sections}
    }
    (folder / f"{problem.name}.json").write_text(json.dumps(numbers, indent=1, default=float) + "\n")
    return folder / f"{problem.name}.md", folder / f"{problem.name}.json"
