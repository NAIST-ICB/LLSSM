"""Multi-structure mesh construction and single-structure extraction."""

from __future__ import annotations

import numpy as np

from assmd.datatypes import Mesh, StructureIndex


def build_multistructure(
    vertices: np.ndarray,
    faces: np.ndarray,
    structure_ids: np.ndarray,
) -> Mesh:
    """Wrap validated arrays into a multi-structure Mesh.

    Parameters
    ----------
    vertices:       (V, 3) float
    faces:          (F, 3) int, indices into vertices
    structure_ids:  (V,)   int, per-vertex structure label
    """
    vertices = np.asarray(vertices, dtype=float)
    faces = np.asarray(faces, dtype=np.intp)
    structure_ids = np.asarray(structure_ids, dtype=np.intp)

    if vertices.ndim != 2 or vertices.shape[1] != 3:
        raise ValueError(f"vertices must be (V, 3), got {vertices.shape}")
    if faces.ndim != 2 or faces.shape[1] != 3:
        raise ValueError(f"faces must be (F, 3), got {faces.shape}")
    if structure_ids.shape != (vertices.shape[0],):
        raise ValueError(
            f"structure_ids length {structure_ids.shape[0]} != "
            f"n_vertices {vertices.shape[0]}"
        )

    return Mesh(vertices=vertices, faces=faces, structure_ids=structure_ids)


def build_structure_index(
    faces: np.ndarray,
    structure_ids: np.ndarray,
    s: int,
) -> StructureIndex:
    """Build a StructureIndex for structure *s* from topology arrays.

    Vertex selection uses ascending original index order, which guarantees
    that two meshes sharing the same topology yield identically ordered
    sub-vertex arrays for the same structure (RMSE-safe).

    Parameters
    ----------
    faces:          (F, 3) int, indices into the source vertices
    structure_ids:  (V,)   int, per-vertex structure label
    s:              structure label to plan the extraction for
    """
    faces = np.asarray(faces)
    if faces.ndim != 2 or faces.shape[1] != 3:
        raise ValueError(f"faces must be (F, 3), got {faces.shape}")

    member = structure_ids == s  # (V,) bool
    orig_indices = np.where(member)[0]
    if orig_indices.size == 0:
        raise ValueError(f"Structure id {s} not found in mesh")
    # Face indices are assumed to lie in [0, len(structure_ids)), so each face
    # corner's membership can be read straight out of the per-vertex bool array.
    mask = member[faces].all(axis=1)
    selected_faces = faces[mask]
    remap = np.full(structure_ids.size, -1, dtype=np.intp)
    remap[orig_indices] = np.arange(orig_indices.size, dtype=np.intp)
    sub_faces = remap[selected_faces]
    return StructureIndex(
        structure_id=s,
        vertex_indices=orig_indices,
        faces=sub_faces,
        n_source_vertices=int(structure_ids.size),
    )


def build_structure_indices(
    faces: np.ndarray,
    structure_ids: np.ndarray,
    ids: list[int],
) -> dict[int, StructureIndex]:
    """Build a StructureIndex for each id in *ids* and return as a dict."""
    return {s: build_structure_index(faces, structure_ids, s) for s in ids}


def extract_structure_indexed(vertices: np.ndarray, index: StructureIndex) -> Mesh:
    """Extract a single-structure Mesh using a pre-built StructureIndex.

    Only performs a gather; all topology work has been done in build_structure_index.
    The vertex count is checked against the index so that a plan built from a
    different topology is rejected instead of silently gathering wrong vertices.
    """
    vertices = np.asarray(vertices)
    if vertices.ndim != 2 or vertices.shape[1] != 3:
        raise ValueError(f"vertices must be (V, 3), got {vertices.shape}")
    if vertices.shape[0] != index.n_source_vertices:
        raise ValueError(
            f"vertices length {vertices.shape[0]} != index.n_source_vertices "
            f"{index.n_source_vertices}"
        )

    return Mesh(
        vertices=vertices[index.vertex_indices],
        faces=index.faces,
        structure_ids=None,
    )


def extract_structure(multi_mesh: Mesh, s: int) -> Mesh:
    """Extract a single structure from a multi-structure mesh.

    Parameters
    ----------
    multi_mesh: Mesh with structure_ids set
    s:          structure label to extract

    Returns
    -------
    Mesh(sub_vertices, sub_faces, structure_ids=None)
    """
    if multi_mesh.structure_ids is None:
        raise ValueError("multi_mesh.structure_ids is None; not a multi-structure mesh")

    index = build_structure_index(multi_mesh.faces, multi_mesh.structure_ids, s)
    return extract_structure_indexed(multi_mesh.vertices, index)
