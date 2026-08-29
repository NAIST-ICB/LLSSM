"""ASSD computation for a pair of meshes.

The ASSD distance kernel is fixed to trimesh proximity (point-to-surface).
PyTorch3D is used only for ICP (see ``registration``), never for ASSD.
"""

from __future__ import annotations

import numpy as np
import trimesh

from assmd.datatypes import Mesh


def assd_with_distances(mesh_a: Mesh, mesh_b: Mesh) -> tuple[float, np.ndarray, np.ndarray]:
    """ASSD plus the two per-vertex distance arrays it is averaged from.

    Returns ``(assd, d_a_to_b, d_b_to_a)``.  ``d_a_to_b`` has one unsigned
    point-to-surface distance per vertex of *mesh_a* (distance to the closest
    point anywhere on the surface of *mesh_b*), and vice versa.  These are the
    same quantities ``vtkDistancePolyDataFilter`` produces with
    ``SetSignedDistance(False)``.
    """
    tri_a = trimesh.Trimesh(vertices=mesh_a.vertices, faces=mesh_a.faces, process=False)
    tri_b = trimesh.Trimesh(vertices=mesh_b.vertices, faces=mesh_b.faces, process=False)
    d_ab = tri_b.nearest.on_surface(mesh_a.vertices)[1]
    d_ba = tri_a.nearest.on_surface(mesh_b.vertices)[1]
    return float(0.5 * d_ab.mean() + 0.5 * d_ba.mean()), d_ab, d_ba


def assd(mesh_a: Mesh, mesh_b: Mesh) -> float:
    """Average Symmetric Surface Distance between two meshes (mm).

    Equal-weight average of the two point-to-surface directional means::

        0.5 * mean(d_a->b) + 0.5 * mean(d_b->a)

    This equal-weight definition differs from a pooled average only when the two
    meshes have unequal vertex counts; for equal counts (the shared-topology case)
    the two are identical.
    """
    return assd_with_distances(mesh_a, mesh_b)[0]
