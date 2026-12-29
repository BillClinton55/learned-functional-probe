"""Tests of the parts that need neither the checkpoint nor PySCF. Run: python -m unittest"""
import unittest

import numpy as np

from probe import library, scores
from probe.molecules import bonded_neighbours, frame_problems, kinds_of_atom, read_xyz
from probe.paths import GEOMETRIES

RNG = np.random.default_rng(0)


def random_rotation():
    q, r = np.linalg.qr(RNG.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    return q if np.linalg.det(q) > 0 else -q


class Scores(unittest.TestCase):
    stiffness = np.sort(np.exp(RNG.normal(2, 1, size=30)))

    def test_perfect_model_has_no_error(self):
        stiff, soft, ratio = scores.share_explained(np.diag(self.stiffness), self.stiffness)
        self.assertAlmostEqual(scores.relative_error(stiff), 0)
        self.assertAlmostEqual(scores.relative_error(soft), 0, places=6)
        self.assertAlmostEqual(ratio, 1)
        self.assertTrue(np.allclose(scores.along_directions(np.diag(self.stiffness), self.stiffness)[0], 1))

    def test_uniformly_soft_model(self):
        """A model that is 20% too soft everywhere is off by 20% in stiffness and 25% in softness."""
        stiff, soft, ratio = scores.share_explained(0.8 * np.diag(self.stiffness), self.stiffness)
        self.assertAlmostEqual(scores.relative_error(stiff), 0.20)
        self.assertAlmostEqual(scores.relative_error(soft), 0.25)
        self.assertAlmostEqual(ratio, 0.8)

    def test_one_soft_direction_is_found(self):
        d = RNG.normal(size=30)
        d /= np.linalg.norm(d)
        root = np.diag(np.sqrt(self.stiffness))
        model = root @ (np.eye(30) - 0.7 * np.outer(d, d)) @ root
        values, directions = scores.along_directions(model, self.stiffness)
        self.assertAlmostEqual(values[0], 0.3)
        self.assertAlmostEqual(values[1], 1.0)
        x = directions[:, 0]
        self.assertAlmostEqual((x @ model @ x) / (x @ np.diag(self.stiffness) @ x), 0.3)

    def test_featureless_baseline_is_the_best_constant(self):
        best = scores.featureless_baseline(self.stiffness)[0]
        for c in np.linspace(self.stiffness.min(), self.stiffness.max(), 50):
            self.assertLessEqual(scores.share_explained(c * np.eye(30), self.stiffness)[0], best + 1e-12)


class Library(unittest.TestCase):
    def test_orientation_is_removed(self):
        shell, angular = np.array([0, 1, 1, 1, 2, 2, 2]), np.array([0, 1, 1, 1, 1, 1, 1])
        x = RNG.normal(size=7)
        r = random_rotation()
        turned = np.concatenate([x[:1], r @ x[1:4], r @ x[4:]])
        self.assertTrue(
            np.allclose(
                library.without_orientation(x, shell, angular), library.without_orientation(turned, shell, angular)
            )
        )

    def test_identical_atoms_leave_nothing_over(self):
        """If every atom of a kind needs exactly the same correction, the library predicts each molecule perfectly."""
        entry = {"H on O[HH]": RNG.normal(size=3), "O[HH]": RNG.normal(size=5)}
        atoms, molecules = [], {}
        for name in ("a", "b", "c"):
            kinds = ["O[HH]", "H on O[HH]", "H on O[HH]"]
            needed = np.concatenate([entry[k] for k in kinds])
            w = np.zeros(len(needed))               # nothing is projected out in this toy
            molecules[name] = {
                "symbols": ["O", "H", "H"], "kinds": kinds, "atom_of": np.repeat([0, 1, 2], [5, 3, 3]),
                "needed": needed, "w": w, "scale": 10.0, "network": 0.0,
                "table_alone": float(np.linalg.norm(needed)) / 10
            }
            atoms += [
                {
                    "molecule": name, "element": k[0] if k[0] == "O" else "H", "kind": k, "learned": entry[k],
                    "needed": entry[k]
                } for k in kinds
            ]
        rows = library.leave_one_out(atoms, molecules)
        for r in rows.values():
            self.assertAlmostEqual(r["per_kind_from_needed"], 0)
            self.assertGreater(r["table_alone"], 0)


class Molecules(unittest.TestCase):
    def test_ethanol(self):
        symbols, xyz = read_xyz(GEOMETRIES / "gdb_14.xyz")
        bonded = bonded_neighbours(symbols, xyz)
        self.assertEqual(
            sorted(k for k in kinds_of_atom(symbols, bonded) if not k.startswith("H")), ["C[CHHH]", "C[CHHO]", "O[CH]"]
        )
        self.assertEqual(int(bonded.sum()) // 2, 8)
        self.assertEqual(frame_problems(symbols, xyz), [])

    def test_ill_defined_frames_are_reported(self):
        water = (["O", "H", "H"], np.array([[0, 0, 0.12], [0, 0.76, -0.47], [0, -0.76, -0.47]]))
        self.assertIn("randomly placed dummy atoms", frame_problems(*water)[0])
        nitrile = (["C", "C", "N"], np.array([[0, 0, 0], [0, 0, 1.46], [0, 0.0001, 2.62]]))
        self.assertIn("nearly undefined", frame_problems(*nitrile)[0])


if __name__ == "__main__":
    unittest.main()
