"""Core ASSMD pipeline: main computation loop and aggregation."""

from __future__ import annotations

import math
import multiprocessing
import warnings
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext

import numpy as np

from assmd.datatypes import (
    SSM,
    AssdRecord,
    AssmdResult,
    Config,
    GroupAggregate,
    GroupRecord,
    Mesh,
    PcGroupAggregate,
    PcStructureAggregate,
    StructureGroup,
)
from assmd import mesh, metrics, registration, ssm
from assmd.config._timer import Timer

# Default sigma values.
_CANONICAL_SIGMAS = frozenset((-1.0, 1.0))


def validate_sigmas(sigmas) -> None:
    """Raise ``ValueError`` for an invalid sigma collection."""
    if len(sigmas) == 0:
        raise ValueError(
            "config.sigmas is empty. At least one sigma value is required."
        )
    seen: set = set()
    dup: list = []
    for sv in sigmas:
        if not math.isfinite(float(sv)):
            raise ValueError(
                f"Non-finite sigma value: {sv!r}. All sigma values must be finite."
            )
        if sv in seen:
            dup.append(sv)
        seen.add(sv)
    if dup:
        raise ValueError(
            f"Duplicate sigma value(s): {dup}. Each sigma must appear at most once."
        )


def _structure_mean(values: dict, ids: list) -> float:
    """Return the plain mean of ``values[s]`` over *ids*."""
    return float(np.mean([values[s] for s in ids]))


def _resolve_active_groups(
    structure_groups: list | None,
    common_ids: list,
) -> list:
    """Restrict each group to its intersection with *common_ids*, dropping empties."""
    if not structure_groups:
        return []
    pairs = [
        (grp, sorted(set(grp.structure_ids) & set(common_ids)))
        for grp in structure_groups
    ]
    return [(grp, ids) for grp, ids in pairs if ids]


def _concat_debug_mesh(
    submeshes: list[Mesh],
    structure_ids: list[int],
    distances: list[np.ndarray],
) -> tuple[Mesh, np.ndarray, np.ndarray]:
    """Concatenate per-structure meshes into one multi-structure debug mesh.

    Returns the mesh plus its per-vertex structure-ID and distance arrays, all
    in the order *submeshes* was accumulated, so the three line up by index.
    """
    verts: list[np.ndarray] = []
    faces: list[np.ndarray] = []
    sids: list[np.ndarray] = []
    offset = 0
    for sub, sid in zip(submeshes, structure_ids):
        verts.append(sub.vertices)
        faces.append(sub.faces + offset)
        sids.append(np.full(sub.n_vertices, sid, dtype=np.intp))
        offset += sub.n_vertices

    all_sids = np.concatenate(sids, axis=0)
    multi = mesh.build_multistructure(
        np.concatenate(verts, axis=0),
        np.concatenate(faces, axis=0),
        all_sids,
    )
    return multi, all_sids, np.concatenate(distances, axis=0)


def compute_assmd(
    ssm_a: SSM,
    ssm_b: SSM,
    *,
    config: Config,
    structure_groups: list[StructureGroup] | None = None,
    timer: Timer | None = None,
    collect_debug_meshes: bool = False,
) -> AssmdResult:
    """Compute the Absolute Statistical Shape Model Distance (ASSMD).

    Iterates over (component i, sigma) pairs, builds multi-structure meshes,
    extracts per-structure single meshes, optionally aligns them, and computes
    ASSD for each triple (i, sigma, structure).  Aggregates to ASSMD.

    Parameters
    ----------
    ssm_a, ssm_b:
        Both SSMs must be pre-sorted by descending eigenvalue.
    config:
        Runtime settings (n_components, sigmas, icp_backend, ...).
    structure_groups:
        Resolved StructureGroup list for group-level aggregation.
        When None, no per-group aggregation is performed.
    timer:
        Optional phase timer; populated in-place if provided.
    collect_debug_meshes:
        When True, per-(i, sigma) multi-structure meshes are collected and
        stored in ``AssmdResult.diagnostics["debug_meshes"]``.

        Schema of ``diagnostics["debug_meshes"]``::

            {
                (component: int, sigma: float): {
                    "ssm_a": (sigma, multi_a_mesh, {"label": ids_a, "dist_err": d_a_to_b}),
                    "ssm_b": (sigma, multi_b_mesh, {"label": ids_b, "dist_err": d_b_to_a}),
                }
            }

        ``label`` is the per-vertex structure-ID array from the respective SSM,
        restricted to the structures that were actually compared.  ``dist_err``
        is the per-vertex unsigned distance to the closest point on the other
        SSM's surface - the same per-structure arrays the ASSD means are taken
        over.  The ssm_b mesh is the rigidly aligned one, so its geometry and
        its distances refer to the same shape.

    Returns
    -------
    AssmdResult
        Contains assmd scalar, every per-(i, sigma, s) record, per-structure
        and per-group aggregates, and diagnostics.

    Raises
    ------
    ValueError
        When the intersection of structure IDs in both SSMs is empty.
    """
    diagnostics: dict = {}
    all_warnings: list[str] = []

    # Validate execution and loading limits.
    if config.n_workers < 1:
        raise ValueError(
            f"config.n_workers={config.n_workers} is invalid. Must be >= 1. "
            "Use n_workers=1 for sequential execution (the default)."
        )
    if config.ssm_a_max_modes is not None and config.ssm_a_max_modes < config.n_components:
        raise ValueError(
            f"ssm_a_max_modes={config.ssm_a_max_modes} is less than "
            f"n_components={config.n_components}. "
            "ssm_a_max_modes must be >= n_components so that all M fixed-side "
            "rows 0..M-1 are present in the correlation matrix."
        )

    if config.ssm_b_max_modes is not None and config.ssm_b_max_modes < config.n_components:
        raise ValueError(
            f"ssm_b_max_modes={config.ssm_b_max_modes} is less than "
            f"n_components={config.n_components}. "
            "ssm_b_max_modes must be >= n_components so that all M candidate "
            "columns are present in the correlation matrix (n = min(M, Ka, Kb))."
        )

    # Match principal components.
    with (timer.phase("match") if timer else nullcontext()):
        match_result = ssm.match_components(ssm_a, ssm_b, config.n_components)

    perm = match_result.perm
    signs = match_result.signs
    correlations = match_result.correlations
    all_warnings.extend(match_result.warnings)

    diagnostics["match"] = {
        "perm": perm.tolist(),
        "signs": signs.tolist(),
        "correlations": correlations.tolist(),
    }

    # Find common structures.
    ids_a = set(np.unique(ssm_a.structure_ids).tolist())
    ids_b = set(np.unique(ssm_b.structure_ids).tolist())
    common_ids_before_exclude = sorted(ids_a & ids_b)
    if not common_ids_before_exclude:
        raise ValueError(
            "No common structure IDs between ssm_a and ssm_b. "
            f"ssm_a={sorted(ids_a)}, ssm_b={sorted(ids_b)}"
        )

    exclude_set = set(config.exclude_structure_ids)
    actually_excluded = sorted(exclude_set & set(common_ids_before_exclude))
    specified_but_absent = sorted(exclude_set - set(common_ids_before_exclude))
    common_ids = sorted(set(common_ids_before_exclude) - exclude_set)
    if not common_ids:
        raise ValueError(
            f"All common structure IDs were excluded by exclude_structure_ids={sorted(exclude_set)}. "
            f"Common IDs before exclusion: {common_ids_before_exclude}"
        )

    # Check whether the requested sigma values match the default definition.
    validate_sigmas(config.sigmas)

    sigma_set = set(config.sigmas)
    if sigma_set != _CANONICAL_SIGMAS:
        diagnostics["sigma_out_of_scope"] = True
        all_warnings.append(
            f"sigma set {sorted(sigma_set)} differs from the canonical {{-1, +1}} set; "
            "results may not be comparable to the default ASSMD definition."
        )
    else:
        diagnostics["sigma_out_of_scope"] = False

    # Determine the effective component count.
    K_a = ssm_a.n_modes
    K_b = ssm_b.n_modes
    n_eff = min(config.n_components, K_a, K_b, len(perm))

    if n_eff == 0:
        raise ValueError(
            f"n_eff=0: no components available to compute. "
            f"n_components={config.n_components}, ssm_a.n_modes={K_a}, "
            f"ssm_b.n_modes={K_b}, len(perm)={len(perm)}."
        )

    if n_eff < config.n_components:
        # Identify which constraint(s) caused the reduction.
        bottlenecks = []
        if K_a < config.n_components:
            bottlenecks.append(f"ssm_a.n_modes={K_a}")
        if K_b < config.n_components:
            bottlenecks.append(f"ssm_b.n_modes={K_b}")
        if len(perm) < config.n_components:
            bottlenecks.append(f"len(perm)={len(perm)}")
        msg = (
            f"n_components={config.n_components} requested but only n_eff={n_eff} "
            f"components are available (limited by: {', '.join(bottlenecks)}). "
            "ASSMD is computed over the reduced set."
        )
        all_warnings.append(msg)
        warnings.warn(msg, RuntimeWarning, stacklevel=2)

    # Compute per-component, per-sigma distances.
    records: list[AssdRecord] = []
    debug_meshes: dict = {}

    idx_a = mesh.build_structure_indices(ssm_a.faces, ssm_a.structure_ids, common_ids)
    idx_b = mesh.build_structure_indices(ssm_b.faces, ssm_b.structure_ids, common_ids)

    # Select the ASSD callable based on whether distance arrays are needed.
    _need_dist = collect_debug_meshes
    _assd_fn = metrics.assd_with_distances if _need_dist else metrics.assd

    # Reuse one worker pool for all component and sigma evaluations.
    _pool_ctx = (
        ProcessPoolExecutor(
            max_workers=config.n_workers,
            mp_context=multiprocessing.get_context("spawn"),
        )
        if config.n_workers > 1
        else nullcontext()
    )

    with _pool_ctx as _executor:
        for i in range(n_eff):
            b_mode_idx = int(perm[i])
            b_sign = float(signs[i])

            for sigma in config.sigmas:
                with (timer.phase("instance") if timer else nullcontext()):
                    with (timer.phase_fine(f"instance_i{i}_s{sigma}") if timer else nullcontext()):
                        verts_a = ssm.instance(ssm_a, i, sigma)
                        verts_b = ssm.instance(ssm_b, b_mode_idx, sigma * b_sign)

                # Extract and align all structures in common_ids order.
                _meshes_a: list[Mesh] = []
                _meshes_b: list[Mesh] = []
                for s in common_ids:
                    single_a = mesh.extract_structure_indexed(verts_a, idx_a[s])
                    single_b_raw = mesh.extract_structure_indexed(verts_b, idx_b[s])

                    if config.do_centering or config.do_icp:
                        single_b_aligned = registration.rigid_align(
                            moving=single_b_raw,
                            fixed=single_a,
                            centering=config.do_centering,
                            icp=config.do_icp,
                            icp_backend=config.icp_backend,
                            device=config.icp_device,
                            max_iterations=config.icp_max_iterations,
                        )
                    else:
                        single_b_aligned = single_b_raw

                    _meshes_a.append(single_a)
                    _meshes_b.append(single_b_aligned)

                # Collect worker results in structure order.
                with (timer.phase("assd") if timer else nullcontext()):
                    if _executor is None:
                        _raw_results = []
                        for s, ma, mb in zip(common_ids, _meshes_a, _meshes_b):
                            with (timer.phase_fine(f"assd_i{i}_s{sigma}_str{s}") if timer else nullcontext()):
                                _raw_results.append(_assd_fn(ma, mb))
                    else:
                        _raw_results = list(_executor.map(_assd_fn, _meshes_a, _meshes_b))

                _dbg_sub_a: list[Mesh] = []
                _dbg_sub_b: list[Mesh] = []
                _dbg_dist_a: list[np.ndarray] = []
                _dbg_dist_b: list[np.ndarray] = []

                for s, ma, mb, raw in zip(common_ids, _meshes_a, _meshes_b, _raw_results):
                    if _need_dist:
                        assd_val, d_a_to_b, d_b_to_a = raw
                    else:
                        assd_val = raw
                        d_a_to_b = d_b_to_a = None

                    if collect_debug_meshes:
                        _dbg_sub_a.append(ma)
                        _dbg_sub_b.append(mb)
                        _dbg_dist_a.append(d_a_to_b)
                        _dbg_dist_b.append(d_b_to_a)

                    sname = _resolve_structure_name(s, ssm_a, ssm_b)

                    records.append(
                        AssdRecord(
                            component=i,
                            sigma=sigma,
                            structure_id=s,
                            assd=assd_val,
                            structure_name=sname,
                        )
                    )

                if collect_debug_meshes:
                    _multi_a, _sids_a, _derr_a = _concat_debug_mesh(
                        _dbg_sub_a, common_ids, _dbg_dist_a
                    )
                    _multi_b, _sids_b, _derr_b = _concat_debug_mesh(
                        _dbg_sub_b, common_ids, _dbg_dist_b
                    )
                    debug_meshes[(i, sigma)] = {
                        "ssm_a": (sigma, _multi_a, {"label": _sids_a, "dist_err": _derr_a}),
                        "ssm_b": (sigma, _multi_b, {"label": _sids_b, "dist_err": _derr_b}),
                    }

    # Aggregate results.
    with (timer.phase("aggregate") if timer else nullcontext()):
        S = len(common_ids)
        n_sigmas = len(config.sigmas)

        expected_count = n_eff * n_sigmas * S
        if len(records) != expected_count:
            raise ValueError(
                f"records grid is incomplete: expected "
                f"{n_eff} components x {n_sigmas} sigmas x {S} structures "
                f"= {expected_count} records, got {len(records)}."
            )
        seen: set = set()
        for r in records:
            key = (r.component, r.sigma, r.structure_id)
            if key in seen:
                raise ValueError(
                    f"Duplicate record detected at (component={r.component}, "
                    f"sigma={r.sigma}, structure_id={r.structure_id})."
                )
            seen.add(key)
        expected_keys = {
            (i, sigma, s)
            for i in range(n_eff)
            for sigma in config.sigmas
            for s in common_ids
        }
        missing = expected_keys - seen
        if missing:
            sample = sorted(missing)[:3]
            raise ValueError(
                f"Missing records for cells (showing up to 3): {sample}. "
                f"Total missing: {len(missing)}."
            )

        non_finite = [
            (r.component, r.sigma, r.structure_id, r.assd)
            for r in records
            if not math.isfinite(r.assd)
        ]
        if non_finite:
            sample = non_finite[:3]
            raise ValueError(
                f"Non-finite ASSD detected in records (showing up to 3): "
                f"{[(c, s, sid, v) for c, s, sid, v in sample]}. "
                f"Total non-finite: {len(non_finite)}."
            )

        _rec_map: dict[tuple, float] = {(r.component, r.sigma, r.structure_id): r.assd for r in records}

        per_pc_structure: list[PcStructureAggregate] = []
        _pps_map: dict[tuple, float] = {}  # (i, s) -> mean_assd
        for i in range(n_eff):
            for s in common_ids:
                sigma_vals = [_rec_map[(i, sigma, s)] for sigma in config.sigmas]
                mean_val = float(np.mean(sigma_vals))
                sname = _resolve_structure_name(s, ssm_a, ssm_b)
                per_pc_structure.append(
                    PcStructureAggregate(
                        component=i,
                        structure_id=s,
                        mean_assd=mean_val,
                        structure_name=sname,
                    )
                )
                _pps_map[(i, s)] = mean_val

        per_structure: dict[int, float] = {}
        for s in common_ids:
            i_vals = [_pps_map[(i, s)] for i in range(n_eff)]
            per_structure[s] = float(np.mean(i_vals))

        assmd_val = _structure_mean(per_structure, common_ids)

        group_records: list[GroupRecord] = []
        per_pc_group: list[PcGroupAggregate] = []
        per_group: list[GroupAggregate] = []

        if structure_groups:
            active_groups = _resolve_active_groups(structure_groups, common_ids)

            _gr_map: dict[tuple, float] = {}  # (i, sigma, g_name) -> mean_assd
            for grp, ids in active_groups:
                n_s = len(ids)
                for i in range(n_eff):
                    for sigma in config.sigmas:
                        sigma_slice = {s: _rec_map[(i, sigma, s)] for s in ids}
                        mean_val = _structure_mean(sigma_slice, ids)
                        group_records.append(
                            GroupRecord(
                                component=i,
                                sigma=sigma,
                                group_name=grp.name,
                                mean_assd=mean_val,
                                n_structures=n_s,
                            )
                        )
                        _gr_map[(i, sigma, grp.name)] = mean_val

            _ppg_map: dict[tuple, float] = {}  # (i, g_name) -> mean_assd
            for grp, ids in active_groups:
                n_s = len(ids)
                for i in range(n_eff):
                    sigma_vals = [_gr_map[(i, sigma, grp.name)] for sigma in config.sigmas]
                    mean_val = float(np.mean(sigma_vals))
                    per_pc_group.append(
                        PcGroupAggregate(
                            component=i,
                            group_name=grp.name,
                            mean_assd=mean_val,
                            n_structures=n_s,
                        )
                    )
                    _ppg_map[(i, grp.name)] = mean_val

            for grp, ids in active_groups:
                n_s = len(ids)
                i_vals = [_ppg_map[(i, grp.name)] for i in range(n_eff)]
                per_group.append(
                    GroupAggregate(
                        group_name=grp.name,
                        mean_assd=float(np.mean(i_vals)),
                        n_structures=n_s,
                    )
                )

    resolved_names = ((s, _resolve_structure_name(s, ssm_a, ssm_b)) for s in common_ids)
    diagnostics["structure_names"] = {s: name for s, name in resolved_names if name is not None}

    diagnostics["ssm_labels"] = {
        "a": config.ssm_a_label or "SSM_a",
        "b": config.ssm_b_label or "SSM_b",
    }

    diagnostics["warnings"] = all_warnings
    if timer:
        diagnostics["timing"] = timer.report()

    diagnostics["icp_backend"] = (
        registration.resolve_icp_backend(config.icp_backend) if config.do_icp else None
    )
    diagnostics["n_components_effective"] = n_eff
    diagnostics["n_structures"] = S
    diagnostics["structures"] = common_ids
    diagnostics["exclude_structure_ids_specified"] = sorted(config.exclude_structure_ids)
    diagnostics["exclude_structure_ids_applied"] = actually_excluded
    diagnostics["exclude_structure_ids_not_found"] = specified_but_absent

    if collect_debug_meshes:
        diagnostics["debug_meshes"] = debug_meshes

    return AssmdResult(
        assmd=assmd_val,
        records=records,
        per_pc_structure=per_pc_structure,
        per_structure=per_structure,
        group_records=group_records,
        per_pc_group=per_pc_group,
        per_group=per_group,
        diagnostics=diagnostics,
    )


def _resolve_structure_name(
    structure_id: int,
    ssm_a: SSM,
    ssm_b: SSM,
) -> str | None:
    """Return the name for *structure_id*, checking ssm_a first then ssm_b."""
    for src in (ssm_a.structure_names, ssm_b.structure_names):
        if src is not None and structure_id in src:
            return src[structure_id]
    return None
