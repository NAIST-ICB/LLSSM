"""File-based pipeline entry: load SSMs, run compute_assmd, write outputs."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np

from assmd.datatypes import AssmdResult, Config, StructureGroup
from assmd.config import Timer, load_structure_groups
from assmd import io
from assmd.pipeline._core import compute_assmd, validate_sigmas


def _derive_labels(ssm_a_paths: dict, ssm_b_paths: dict) -> tuple[str | None, str | None]:
    """Pick the deepest path component that differs between the two SSMs.

    Mean-shape files usually share a filename (``ssm.vtk``) and are told apart by
    their parent directory, so scanning from the deepest component outwards
    yields the SSM folder name.  Returns ``(None, None)`` when the paths are
    identical, leaving the caller on the "SSM_a"/"SSM_b" fallback.
    """
    parts_a = Path(ssm_a_paths.get("npz") or ssm_a_paths["mean_vtk"]).parts
    parts_b = Path(ssm_b_paths.get("npz") or ssm_b_paths["mean_vtk"]).parts
    for part_a, part_b in zip(reversed(parts_a), reversed(parts_b)):
        if part_a != part_b:
            return part_a, part_b
    return None, None


def run_from_config(
    ssm_a_paths: dict,
    ssm_b_paths: dict,
    *,
    config: Config,
    structure_groups_spec: dict | str | None = None,
    common_mean_path: str | None = None,
) -> AssmdResult:
    """Load SSMs from disk, compute ASSMD, and write configured outputs.

    Parameters
    ----------
    ssm_a_paths:
        Keys: "eigvecs", "eigvals", "mean_vtk", and optionally "structure_json".
        Alternatively: "npz" and optionally "structure_json" for NPZ models.
    ssm_b_paths:
        Same keys as ``ssm_a_paths`` for the second SSM.
    config:
        Runtime configuration; output switches and paths taken from here.
    structure_groups_spec:
        Dict or path/inline JSON describing structure groups.  Passed to
        ``load_structure_groups``.  When None, the group layers are skipped.

    common_mean_path:
        Optional NPZ or VTK mean shape applied to both models; modes remain unchanged.

    Returns
    -------
    AssmdResult
    """
    # Validate before loading SSM files.
    validate_sigmas(config.sigmas)

    derived_a, derived_b = _derive_labels(ssm_a_paths, ssm_b_paths)
    config = replace(
        config,
        ssm_a_label=config.ssm_a_label or derived_a,
        ssm_b_label=config.ssm_b_label or derived_b,
    )

    def load(paths, max_modes):
        if paths.get("npz"):
            if any(paths.get(key) is not None for key in ("eigvecs", "eigvals", "mean_vtk")):
                raise ValueError("npz cannot be combined with legacy SSM paths")
            return io.load_ssm_npz(paths["npz"],
                                   structure_json_path=paths.get("structure_json"),
                                   max_modes=max_modes)
        return io.load_ssm(eigvecs_path=paths["eigvecs"],
                           eigvals_path=paths["eigvals"],
                           mean_vtk_path=paths["mean_vtk"],
                           structure_json_path=paths.get("structure_json"),
                           max_modes=max_modes)

    ssm_a = load(ssm_a_paths, config.ssm_a_max_modes)
    ssm_b = load(ssm_b_paths, config.ssm_b_max_modes)

    if common_mean_path is not None:
        for side, model in (("SSM_a", ssm_a), ("SSM_b", ssm_b)):
            try:
                updated = io.apply_common_mean(model, common_mean_path)
            except ValueError as error:
                raise ValueError(f"{side}: {error}") from error
            if side == "SSM_a":
                ssm_a = updated
            else:
                ssm_b = updated

    ids_a = set(np.unique(ssm_a.structure_ids).tolist())
    ids_b = set(np.unique(ssm_b.structure_ids).tolist())
    common_ids = sorted(
        (ids_a & ids_b) - set(config.exclude_structure_ids)
    )

    structure_groups: list[StructureGroup] = load_structure_groups(
        structure_groups_spec, structure_ids=common_ids
    )

    timer: Timer | None = None
    if config.timing:
        timer = Timer(enabled=True, fine=config.timing_fine)

    result = compute_assmd(
        ssm_a,
        ssm_b,
        config=config,
        structure_groups=structure_groups,
        timer=timer,
        collect_debug_meshes=config.out_debug_meshes,
    )

    result.diagnostics["common_mean_path"] = common_mean_path

    out_dir = Path(config.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if config.out_json:
        io.write_results_json(result, out_dir / "assmd_result.json")

    if config.out_excel:
        io.write_results_excel(result, out_dir / "assmd_result.xlsx")

    if config.out_debug_meshes:
        debug_dir = out_dir / "debug_meshes"
        debug_meshes = result.diagnostics.get("debug_meshes", {})
        for (component, sigma), sides in debug_meshes.items():
            for prefix, item in sides.items():
                io.write_debug_meshes(
                    [item],
                    out_dir=debug_dir,
                    prefix=prefix,
                    component=component,
                )

    return result
