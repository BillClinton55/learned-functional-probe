"""Put the released network through the battery of tests on one or more molecules and write a report for each.

    python -m probe.run [--quick] MOLECULE [MOLECULE ...]
    python -m probe.run [--quick] --set first|held_out|all [--part I/N]

MOLECULE is a name in geometries/ (gdb_14 is ethanol), any other gdb_<n> if the QM9 file is available (see
probe/paths.py), or the path of an xyz file in Angstrom. --set takes a molecule set from geometries/index.json.
--part 1/2 and --part 2/2 split a set between two processes. --quick leaves out the two slow tests.
Reports: results/reports/<molecule>.md and .json.
"""
import argparse
import time

from probe import battery, report
from probe.adapters import Problem, Reference, Surrogate
from probe.molecules import index
from probe.network import Network


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("molecules", nargs="*")
    parser.add_argument("--quick", action="store_true", help="leave out the two slow tests")
    parser.add_argument("--set", choices=("first", "held_out", "all"), help="a molecule set from geometries/index.json")
    parser.add_argument("--part", default="1/1", help="I/N: the I-th of N parts of the list")
    args = parser.parse_args()
    names = args.molecules + [k for k, v in index().items() if args.set in ("all", v["set"])]
    part, parts = (int(x) for x in args.part.split("/"))
    names = names[part - 1::parts]
    if not names:
        parser.error("name at least one molecule, or use --set")
    network = Network()
    for name in names:
        t0 = time.time()
        problem = Problem(network, name)
        reference, surrogate = Reference(problem), Surrogate(network, problem)
        cache, sections = {}, []
        print(
            f"\n===== {problem.name} ({problem.formula}): {problem.n_atoms} atoms, {problem.n} input coordinates =====",
            flush=True
        )
        for test in battery.QUICK + ([] if args.quick else battery.SLOW):
            section = test(problem, reference, surrogate, cache)
            sections.append(section)
            print(f"[{time.time() - t0:4.0f} s] {section['headline']}", flush=True)
        report.write(problem, surrogate, sections, time.time() - t0, "quick" if args.quick else "full")


if __name__ == "__main__":
    main()
