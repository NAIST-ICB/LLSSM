"""Rigid alignment utilities for the ASSMD pipeline.

Two engine-native ICP backends are provided and selected via ``icp_backend``:

* ``trimesh``   -- ``trimesh.registration.icp`` (rigid: no scale, no reflection).
* ``pytorch3d`` -- ``pytorch3d.ops.iterative_closest_point`` with
  ``estimate_scale=False`` and ``allow_reflection=False``; CPU or CUDA.

``"auto"`` resolves to pytorch3d when it (and torch) can be imported, otherwise
trimesh.

Public API
----------
rigid_align(moving, fixed, *, centering=False, icp=False,
            icp_backend="auto", device="cpu", max_iterations=50) -> Mesh
resolve_icp_backend(backend) -> str
"""

from __future__ import annotations

import numpy as np
import trimesh

from assmd.datatypes import Mesh


def resolve_icp_backend(backend: str) -> str:
    """Resolve ``"auto"`` to a concrete ICP backend name.

    Returns ``"pytorch3d"`` when both ``pytorch3d`` and ``torch`` are importable,
    ``"trimesh"`` otherwise.  Already-concrete values are returned unchanged.
    """
    if backend != "auto":
        return backend
    try:
        import torch  # noqa: F401
        import pytorch3d  # noqa: F401

        return "pytorch3d"
    except ImportError:
        return "trimesh"


def _bbox_center(verts: np.ndarray) -> np.ndarray:
    """Axis-aligned bounding-box center: ``min + (max - min) / 2``."""
    lo = verts.min(axis=0)
    hi = verts.max(axis=0)
    return lo + (hi - lo) * 0.5


def _icp_trimesh(
    moving_verts: np.ndarray, fixed_verts: np.ndarray, max_iterations: int
) -> np.ndarray:
    matrix, _transformed, _cost = trimesh.registration.icp(
        moving_verts,
        fixed_verts,
        max_iterations=max_iterations,
        scale=False,
        reflection=False,
    )
    ones = np.ones((moving_verts.shape[0], 1), dtype=moving_verts.dtype)
    verts_h = np.hstack([moving_verts, ones])
    return (matrix @ verts_h.T).T[:, :3]


def _icp_pytorch3d(
    moving_verts: np.ndarray,
    fixed_verts: np.ndarray,
    max_iterations: int,
    device: str,
) -> np.ndarray:
    import torch
    from pytorch3d.ops import iterative_closest_point

    # Map public device names to PyTorch device names.
    use_cuda = device == "gpu" and torch.cuda.is_available()
    dev = torch.device("cuda" if use_cuda else "cpu")

    # Use contiguous float32 arrays for consistent tensor conversion.
    moving_verts = np.ascontiguousarray(moving_verts)
    fixed_verts = np.ascontiguousarray(fixed_verts)

    X = torch.as_tensor(moving_verts, dtype=torch.float32, device=dev).unsqueeze(0)
    Y = torch.as_tensor(fixed_verts, dtype=torch.float32, device=dev).unsqueeze(0)

    solution = iterative_closest_point(
        X,
        Y,
        max_iterations=max_iterations,
        estimate_scale=False,
        allow_reflection=False,
    )
    aligned = solution.Xt.squeeze(0).detach().cpu().numpy()
    return aligned.astype(moving_verts.dtype, copy=False)


def rigid_align(
    moving: Mesh,
    fixed: Mesh,
    *,
    centering: bool = False,
    icp: bool = False,
    icp_backend: str = "auto",
    device: str = "cpu",
    max_iterations: int = 50,
) -> Mesh:
    """Return a rigidly aligned copy of *moving* toward *fixed*.

    Both switches default to OFF: with neither set the function returns a copy of
    *moving* unchanged (mode shapes are assumed to share a coordinate frame).

    Parameters
    ----------
    moving:
        Mesh to transform.
    fixed:
        Reference mesh, never modified.
    centering:
        Translate *moving* so its bounding-box center coincides with *fixed*'s.
        Applied before ICP when both flags are True.
    icp:
        Refine the rigid transform with ICP using ``icp_backend``.
    icp_backend:
        ``"auto"`` | ``"pytorch3d"`` | ``"trimesh"``.
    device:
        ``"cpu"`` | ``"gpu"`` -- only meaningful for the pytorch3d backend
        (falls back to CPU when CUDA is unavailable).
    max_iterations:
        Maximum ICP iterations.

    Returns
    -------
    Mesh
        New Mesh with transformed vertices; ``faces`` and ``structure_ids``
        copied from *moving*.

    Notes
    -----
    Translating only *moving* to *fixed*'s bbox center is ASSD-equivalent:
    shifting the whole pair by a constant leaves both surface distances and the
    subsequent relative ICP alignment unchanged.
    """
    verts = moving.vertices.copy()

    if centering:
        translation = _bbox_center(fixed.vertices) - _bbox_center(verts)
        verts = verts + translation

    if icp:
        resolved = resolve_icp_backend(icp_backend)
        if resolved == "pytorch3d":
            verts = _icp_pytorch3d(verts, fixed.vertices, max_iterations, device)
        else:
            verts = _icp_trimesh(verts, fixed.vertices, max_iterations)

    return Mesh(
        vertices=verts,
        faces=moving.faces.copy(),
        structure_ids=(
            moving.structure_ids.copy() if moving.structure_ids is not None else None
        ),
    )
