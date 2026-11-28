"""IO submodule for the assmd pipeline.

Public API
----------
read_vtk(path) -> Mesh
write_vtk(mesh, path, point_data=None)
load_ssm(eigvecs_path, eigvals_path, mean_vtk_path, structure_json_path=None) -> SSM
load_ssm_npz(npz_path, structure_json_path=None, max_modes=None) -> SSM
write_results_json(result, path)
write_results_excel(result, path)
write_debug_meshes(items, out_dir, ...)
"""

from assmd.io._vtk import read_vtk, write_vtk
from assmd.io._ssm import load_ssm, load_ssm_npz, apply_common_mean
from assmd.io._debug import write_debug_meshes

from assmd.io._results import write_results_json, write_results_excel

__all__ = [
    "read_vtk",
    "write_vtk",
    "load_ssm",
    "load_ssm_npz",
    "apply_common_mean",
    "write_results_json",
    "write_results_excel",
    "write_debug_meshes",
]
