"""VTK polydata read / write helpers."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import vtk
from vtk.util import numpy_support

from assmd.datatypes import Mesh

# Candidate point-data array names treated as structure labels.
_LABEL_NAMES = ("label", "structure_ids", "structure_id", "Label", "StructureId")


def read_vtk(path: str | Path) -> Mesh:
    """Read a VTK legacy polydata file and return a Mesh.

    Parameters
    ----------
    path:
        Path to a ``.vtk`` polydata file (legacy ASCII or binary).

    Returns
    -------
    Mesh
        ``structure_ids`` is populated from the first point-data array whose
        name matches one of ``label``, ``structure_ids``, ``structure_id``,
        ``Label``, or ``StructureId``; ``None`` if none are found.
    """
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName(str(path))
    reader.Update()
    poly = reader.GetOutput()

    vertices = numpy_support.vtk_to_numpy(poly.GetPoints().GetData()).reshape(-1, 3).copy()

    # Triangles: cells stored as [3, i0, i1, i2, 3, i0, ...] in the flat array.
    flat = numpy_support.vtk_to_numpy(poly.GetPolys().GetData())
    n_cells = poly.GetNumberOfPolys()
    if flat.size != n_cells * 4:
        raise ValueError(
            f"Non-triangular faces detected in {path}. "
            f"Expected {n_cells * 4} values, got {flat.size}."
        )
    faces = flat.reshape(n_cells, 4)[:, 1:].copy()

    # Try to find a structure-label array in point data.
    structure_ids: Optional[np.ndarray] = None
    pd = poly.GetPointData()
    for name in _LABEL_NAMES:
        arr = pd.GetArray(name)
        if arr is not None:
            structure_ids = numpy_support.vtk_to_numpy(arr).copy().astype(np.int32)
            break

    return Mesh(
        vertices=vertices.astype(np.float64),
        faces=faces.astype(np.int32),
        structure_ids=structure_ids,
    )


def write_vtk(
    mesh: Mesh,
    path: str | Path,
    point_data: Optional[dict] = None,
) -> None:
    """Write a Mesh to a VTK legacy polydata file.

    Parameters
    ----------
    mesh:
        Mesh to write.
    path:
        Output file path (will be created/overwritten).
    point_data:
        Optional mapping of ``{name: ndarray}`` to attach as VTK point data.
        Each array must have shape ``(N,)`` or ``(N, k)`` where ``N`` equals
        ``mesh.n_vertices``.  ``mesh.structure_ids`` is written automatically
        under the name ``"structure_ids"`` when present.
    """
    poly = vtk.vtkPolyData()

    # Points.
    pts = vtk.vtkPoints()
    pts.SetData(numpy_support.numpy_to_vtk(mesh.vertices.astype(np.float64), deep=True))
    poly.SetPoints(pts)

    # Triangles.
    cells = vtk.vtkCellArray()
    n_faces = mesh.n_faces
    # Build flat [3, i0, i1, i2, ...] array expected by vtkCellArray.
    prefix = np.full((n_faces, 1), 3, dtype=np.int64)
    flat = np.hstack([prefix, mesh.faces.astype(np.int64)]).ravel()
    cell_arr = numpy_support.numpy_to_vtkIdTypeArray(flat, deep=True)
    cells.SetCells(n_faces, cell_arr)
    poly.SetPolys(cells)

    # Point data: mesh.structure_ids first (if any), then caller-supplied.
    combined: dict = {}
    if mesh.structure_ids is not None:
        combined["structure_ids"] = mesh.structure_ids
    if point_data:
        combined.update(point_data)

    for name, arr in combined.items():
        arr = np.asarray(arr)
        vtk_arr = numpy_support.numpy_to_vtk(arr.ravel() if arr.ndim == 1 else arr, deep=True)
        if arr.ndim == 2:
            vtk_arr.SetNumberOfComponents(arr.shape[1])
        vtk_arr.SetName(name)
        poly.GetPointData().AddArray(vtk_arr)

    writer = vtk.vtkPolyDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(poly)
    writer.Write()
