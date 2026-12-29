"""Molecules: geometries, bonded neighbours, frame check, and which of them the network was trained on.

    python -m probe.molecules select      choose the molecule sets of this repository and write geometries/

The sets are chosen by rule, not by result:
  first      every QM9 entry from 1 to 42 for which the network is a well-defined function (frame_problems is empty)
  held_out   the first 12 QM9 entries of the rebuilt test split for which it is
"""
import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

from probe.paths import GEOMETRIES, QM9_SDF

N_QM9 = 133885
FIRST_UP_TO, N_HELD_OUT = 42, 12
RADIUS = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57}     # covalent radii, Angstrom
NEARLY_ON_A_LINE = 0.05                                              # sine of the angle, about 3 degrees


def read_xyz(path):
    lines = Path(path).read_text().split("\n")
    rows = [line.split() for line in lines[2:2 + int(lines[0])]]
    return [r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])


@lru_cache(maxsize=1)
def _supplier():
    from rdkit import Chem

    return Chem.SDMolSupplier(str(QM9_SDF), removeHs=False, sanitize=False)


def qm9_entry(number):
    """(xyz text, SMILES) of QM9 molecule `number` from the local QM9 file. The bonds and charges listed in that file
    are wrong for some molecules, so the SMILES is worked out from the geometry of the neutral molecule instead."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    entry = _supplier()[number - 1]
    assert entry.GetProp("_Name") == f"gdb_{number}", entry.GetProp("_Name")
    text = Chem.MolToXYZBlock(entry)
    if sum(a.GetAtomicNum() > 1 for a in entry.GetAtoms()) < 2:
        return text, {"C": "C", "N": "N", "O": "O", "F": "F"}[
            next(a.GetSymbol() for a in entry.GetAtoms() if a.GetAtomicNum() > 1)
        ]
    plain = Chem.MolFromXYZBlock(text)
    rdDetermineBonds.DetermineBonds(plain, charge=0)
    return text, Chem.MolToSmiles(Chem.RemoveHs(plain), isomericSmiles=False)


def find_geometry(name):
    """(path of an xyz file, short name) for a path, a molecule in geometries/, or gdb_<n> from the local QM9 file."""
    path = Path(name)
    if path.exists():
        return str(path), path.stem
    path = GEOMETRIES / f"{name}.xyz"
    if not path.exists():
        if not (name.startswith("gdb_") and name[4:].isdigit() and QM9_SDF.exists()):
            raise FileNotFoundError(
                f"no geometry for {name}: give an xyz file, or a gdb_<n> with QM9_SDF pointing at gdb9.sdf"
            )
        path.write_text(qm9_entry(int(name[4:]))[0])
    return str(path), name


def bonded_neighbours(symbols, xyz):
    """Boolean matrix: which atoms are bonded (closer than 1.25 times the sum of covalent radii)."""
    distance = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    reach = 1.25 * np.add.outer([RADIUS[s] for s in symbols], [RADIUS[s] for s in symbols])
    return (distance < reach) & ~np.eye(len(symbols), dtype=bool)


def kinds_of_atom(symbols, bonded):
    """A label per atom: C[CHHH] is a carbon bonded to C, H, H, H; a hydrogen is labelled by the atom it sits on."""
    heavy = {
        i: f"{symbols[i]}[{''.join(sorted(symbols[j] for j in np.flatnonzero(bonded[i])))}]"
        for i in range(len(symbols)) if symbols[i] != "H"
    }
    return [
        heavy[i] if i in heavy else "H on " + "/".join(heavy[j] for j in np.flatnonzero(bonded[i]) if j in heavy)
        for i in range(len(symbols))
    ]


def frame_problems(symbols, xyz):
    """Reasons why the network is not a well-defined function for this molecule; empty if there are none.

    The package writes each atom's density coefficients in a frame built from the directions to its two nearest
    heavy (non-hydrogen) atoms. With fewer than three heavy atoms it places dummy atoms at random positions
    instead (mldft/ml/models/components/local_frames_module.py), so the answer changes from one set-up to the
    next. If an atom and its two nearest heavy atoms lie on a line, the frame is fixed by rounding noise, or by
    a random direction if they are exactly on a line."""
    heavy = [i for i, s in enumerate(symbols) if s != "H"]
    if len(heavy) < 3:
        return [
            f"Only {len(heavy)} heavy atom(s): the package builds the atoms' frames from randomly placed dummy "
            "atoms, so the network gives a different answer every time the molecule is set up."
        ]
    on_a_line = []
    for i in range(len(symbols)):
        near = sorted((j for j in heavy if j != i), key=lambda j: np.linalg.norm(xyz[j] - xyz[i]))[:2]
        a, b = (xyz[j] - xyz[i] for j in near)
        if np.linalg.norm(np.cross(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b)) < NEARLY_ON_A_LINE:
            on_a_line.append(f"{symbols[i]}{i}")
    if on_a_line:
        return [
            f"The frame of atom(s) {', '.join(on_a_line)} is nearly undefined (the atom and its two nearest "
            "heavy atoms lie on a line), so it is fixed by rounding noise. Results may change with tiny changes "
            "of the geometry."
        ]
    return []


@lru_cache(maxsize=1)
def rebuilt_split(n_files=N_QM9):
    """The authors' split into training, validation and test molecules, REBUILT from their package's code.

    Their split file is part of a 249 GB data release and was not read. mldft/utils/create_dataset_splits.py calls
    scikit-learn's train_test_split twice (80:20, then 50:50, shuffle, random_state 8) on the label files sorted by
    name, and the files are numbered by QM9 index. So position k in that list is QM9 molecule k + 1 PROVIDED every
    QM9 molecule has a label file. Support: the paper gives 133,885 molecules and a random 80:10:10 split (section
    S.1.1), and the evaluation settings in the authors' repository use 13,389 test molecules, the size this procedure
    gives for 133,881 to 133,890 files. If one file were missing the whole assignment would change, so this is a
    reconstruction and not a reading of the authors' file.
    Returns ({QM9 number: 'training' | 'validation' | 'test'}, sizes)."""
    from sklearn.model_selection import train_test_split

    train, rest = train_test_split(np.arange(n_files), train_size=0.8, test_size=0.2, shuffle=True, random_state=8)
    validation, test = train_test_split(rest, train_size=0.5, test_size=0.5, shuffle=True, random_state=8)
    where = {}
    for part, label in ((train, "training"), (validation, "validation"), (test, "test")):
        where.update({int(i) + 1: label for i in part})
    return where, {"training": len(train), "validation": len(validation), "test": len(test)}


def membership(name):
    """'training', 'validation' or 'test' by the rebuilt split for a QM9 molecule gdb_<n>, else None."""
    return rebuilt_split()[0].get(int(name[4:])) if name.startswith("gdb_") and name[4:].isdigit() else None


def index():
    """{name: {smiles, set, split, ...}} as written by `select`."""
    path = GEOMETRIES / "index.json"
    return json.loads(path.read_text()) if path.exists() else {}


def select():
    where, sizes = rebuilt_split()
    print(f"rebuilt split: {sizes}")
    out, skipped, number, held_out = {}, {}, 0, 0
    GEOMETRIES.mkdir(exist_ok=True)
    while number < FIRST_UP_TO or held_out < N_HELD_OUT:
        number += 1
        if number > FIRST_UP_TO and where[number] != "test":
            continue
        text, smiles = qm9_entry(number)
        path = GEOMETRIES / f"gdb_{number}.xyz"
        path.write_text(text)
        symbols, xyz = read_xyz(path)
        problems = frame_problems(symbols, xyz)
        if problems:
            path.unlink()
            skipped[f"gdb_{number}"] = smiles
            continue
        in_first = number <= FIRST_UP_TO
        held_out += where[number] == "test"
        out[f"gdb_{number}"] = {
            "smiles": smiles, "set": "first" if in_first else "held_out", "split_rebuilt": where[number],
            "atoms": len(symbols), "heavy_atoms": sum(s != "H" for s in symbols)
        }
    (GEOMETRIES / "index.json").write_text(json.dumps(out, indent=1) + "\n")
    for label in ("first", "held_out"):
        chosen = {k: v for k, v in out.items() if v["set"] == label}
        print(
            f"{label}: {len(chosen)} molecules: "
            + ", ".join(f"{k} {v['smiles']} ({v['split_rebuilt']})" for k, v in chosen.items())
        )
    print("skipped, frames not well defined: " + ", ".join(f"{k} {v}" for k, v in skipped.items()))


if __name__ == "__main__":
    if sys.argv[1:] != ["select"]:
        raise SystemExit(__doc__)
    select()
