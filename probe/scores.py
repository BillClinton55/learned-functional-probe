"""Scores for comparing a model's curvature with the exact one in the modes of the exact response.

Two pictures of the same comparison, on the k softest modes:
  stiffness picture   |K_model - K_exact| / |K_exact|                 dominated by the stiffer of the k modes
  softness picture    the same for the inverses of the two k x k blocks    dominated by the softest modes
The norm is the square root of the sum of squared entries. "Share explained" is one minus the square of that
relative error, so 99% explained is a 10% error; this repository therefore quotes the relative error.
"""
import numpy as np


def share_explained(k_block, exact_stiffness):
    """(stiffness picture, softness picture, median ratio of the diagonal) for a k x k block in the exact modes."""
    exact = np.diag(exact_stiffness)
    stiff = 1 - float(((k_block - exact) ** 2).sum() / (exact**2).sum())
    soft_exact = np.diag(1 / exact_stiffness)
    try:
        soft = 1 - float(((np.linalg.inv((k_block + k_block.T) / 2) - soft_exact) ** 2).sum() / (soft_exact**2).sum())
    except np.linalg.LinAlgError:
        soft = float("nan")
    return stiff, soft, float(np.median(np.diag(k_block) / exact_stiffness))


def relative_error(share):
    return float(np.sqrt(max(0.0, 1 - share))) if np.isfinite(share) else float("nan")


def featureless_baseline(exact_stiffness):
    """Share explained by the best featureless model, a constant times the identity, in the two pictures."""
    stiff = 1 - float(((exact_stiffness.mean() - exact_stiffness) ** 2).sum() / (exact_stiffness**2).sum())
    inverse = 1 / exact_stiffness
    return stiff, 1 - float(((inverse.mean() - inverse) ** 2).sum() / (inverse**2).sum())


def along_directions(k_block, exact_stiffness):
    """x.K_model.x / x.K_exact.x over the space of the given modes: its stationary values, smallest first, and the
    directions (columns, in the modes) that give them. All values are 1 for a perfect model."""
    scale = 1 / np.sqrt(exact_stiffness)
    values, vectors = np.linalg.eigh(scale[:, None] * ((k_block + k_block.T) / 2) * scale[None, :])
    directions = scale[:, None] * vectors
    return values, directions / np.linalg.norm(directions, axis=0)
