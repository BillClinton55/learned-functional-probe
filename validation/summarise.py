"""Collect the PASS / FAIL lines of every validation run in results/validation/ into summary.txt.

Run: python -m validation.summarise
"""
import json

from probe.paths import RESULTS

if __name__ == "__main__":
    folder, lines = RESULTS / "validation", []
    key = lambda p: (p.stem.split("_")[0], int(p.stem.split("_")[-1]))      # noqa: E731
    for path in sorted(folder.glob("v[0-9]_*.json"), key=key):
        d = json.loads(path.read_text())
        lines.append(f"=== {d['title']} ===")
        lines += [f"[{'PASS' if c['passed'] else 'FAIL'}] {c['check']}: {c['detail']}" for c in d["checks"]]
        lines.append(f"--- {sum(c['passed'] for c in d['checks'])} of {len(d['checks'])} checks passed")
    (folder / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
