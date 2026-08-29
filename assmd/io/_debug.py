"""Debug mesh output helpers."""

from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence

import numpy as np

from assmd.datatypes import Mesh
from assmd.io._vtk import write_vtk

# Each debug item: (sigma, mesh, aux_data)
# aux_data: dict with optional keys "label" (N,) and "dist_err" (N,).
DebugItem = tuple[float, Mesh, dict]


def write_debug_meshes(
    items: Sequence[DebugItem],
    out_dir: str | Path,
    prefix: str = "debug",
    component: Optional[int] = None,
) -> None:
    """Write one VTK file per sigma value containing structure labels and
    per-vertex distance errors as point data.

    One file per sigma keeps output volume manageable (avoids per-structure
    proliferation).  File names follow the pattern::

        {prefix}_c{component:03d}_s{sigma_str}.vtk

    or, when ``component`` is None::

        {prefix}_s{sigma_str}.vtk

    Parameters
    ----------
    items:
        Sequence of ``(sigma, mesh, aux_data)`` tuples.  ``aux_data`` may
        contain ``"label"`` (per-vertex structure IDs, shape ``(N,)``) and/or
        ``"dist_err"`` (per-vertex unsigned point-to-surface distances to the
        other SSM, in mm, shape ``(N,)``).
    out_dir:
        Directory where VTK files are written.  Created if it does not exist.
    prefix:
        Filename prefix.
    component:
        If provided, embedded in the filename for traceability.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    for sigma, mesh, aux in items:
        sigma_str = f"{sigma:+.2f}".replace("+", "p").replace("-", "m").replace(".", "_")
        if component is not None:
            fname = f"{prefix}_c{component:03d}_s{sigma_str}.vtk"
        else:
            fname = f"{prefix}_s{sigma_str}.vtk"

        point_data: dict = {}
        if "label" in aux and aux["label"] is not None:
            point_data["label"] = np.asarray(aux["label"])
        if "dist_err" in aux and aux["dist_err"] is not None:
            point_data["dist_err"] = np.asarray(aux["dist_err"], dtype=np.float64)

        write_vtk(mesh, out_dir / fname, point_data=point_data if point_data else None)
