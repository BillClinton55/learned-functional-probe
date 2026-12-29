"""Does another machine get the numbers stored in results/? Compares two reports of the same molecule.

Run: python -m tests.compare_reports STORED.json NEW.json        (used by .github/workflows/reproduce.yml)
"""
import json
import sys

CHECKS = (        # what, where in the report, largest allowed difference
    ("energy error at the Kohn-Sham density (mHa)", ("agreement", "value_error_mHa"), 0.02),
    ("energy error at the network's own ground state (mHa)", ("solution", "energy_error_mHa"), 0.02),
    ("slope left over", ("agreement", "slope_leftover"), 2e-5),
    ("curvature error, stiffness picture", ("agreement", "curvature_relative_error", "50", "network", 0), 2e-3),
    ("curvature error, softness picture", ("agreement", "curvature_relative_error", "50", "network", 1), 2e-3),
    ("polarisability, network / exact", ("agreement", "polarisability", "ratio_of_means"), 0.01),
    ("slope left over with the fixed table alone", ("parts", "fixed_slope_leftover"), 2e-5),
)


def look_up(sections, path):
    for key in path:
        sections = sections[key]
    return sections


if __name__ == "__main__":
    stored, new = (json.load(open(path, encoding="utf-8")) for path in sys.argv[1:3])
    assert stored["molecule"] == new["molecule"]
    print(f"{stored['molecule']} ({stored['formula']})")
    agree = True
    for what, path, allowed in CHECKS:
        a, b = look_up(stored["sections"], path), look_up(new["sections"], path)
        same = abs(a - b) <= allowed
        agree &= same
        verdict = "same" if same else "DIFFERENT"
        print(f"[{verdict}] {what}: stored {a:.6g}, new {b:.6g} (allowed difference {allowed:g})")
    sys.exit(0 if agree else 1)
