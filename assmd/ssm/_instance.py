"""Shape instance generation from an SSM."""

import warnings

import numpy as np

from assmd.datatypes import SSM


def instance(ssm: SSM, i: int, sigma: float) -> np.ndarray:
    """Generate a shape instance for mode i at sigma.

    Returns vertices of shape (V, 3).
    Formula: mean + sigma * sqrt(eigvals[i]) * eigvecs[:, i].reshape(V, 3)
    """
    V = ssm.n_vertices
    lam = ssm.eigvals[i]
    if lam < 0.0:
        warnings.warn(
            f"eigvals[{i}] = {lam:.4e} < 0; clipping to 0 (numerical noise).",
            RuntimeWarning,
            stacklevel=2,
        )
        lam = 0.0
    offset = sigma * np.sqrt(lam) * ssm.eigvecs[:, i].reshape(V, 3)
    return ssm.mean + offset
