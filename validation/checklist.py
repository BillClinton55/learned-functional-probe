"""Shared opening and closing of the validation scripts: load the network, collect PASS / FAIL lines, write the
numbers to results/validation/."""
import json
from pathlib import Path

from probe.molecules import find_geometry
from probe.network import Network
from probe.paths import RESULTS

DEFAULT_MOLECULE = "gdb_14"      # ethanol: not linear, has C, O and H, 454 density coefficients


class Checklist:
    def __init__(self, title):
        self.title, self.checks, self.numbers = title, [], {}
        print(f"\n=== {title} ===", flush=True)

    def number(self, name, value):
        self.numbers[name] = value

    def check(self, name, passed, detail):
        self.checks.append({"check": name, "passed": bool(passed), "detail": detail})
        print(f"[{'PASS' if passed else 'FAIL'}] {name}: {detail}", flush=True)

    def close(self, out_path):
        ok = all(c["passed"] for c in self.checks)
        print(
            f"--- {self.title}: {'ALL CHECKS PASSED' if ok else 'AT LEAST ONE CHECK FAILED'} "
            f"({sum(c['passed'] for c in self.checks)}/{len(self.checks)})"
        )
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text(
            json.dumps(
                {"title": self.title, "all_passed": ok, "checks": self.checks, "numbers": self.numbers}, indent=1,
                default=float
            ) + "\n"
        )


def start(title, argv, default=DEFAULT_MOLECULE):
    """Returns (path of the geometry, checklist, loaded network, path for the results)."""
    path, name = find_geometry(argv[1] if len(argv) > 1 else default)
    return path, Checklist(f"{title} [{name}]"), Network(), RESULTS / "validation" / f"{Path(argv[0]).stem}_{name}.json"
