"""SSM loading helpers."""

from __future__ import annotations

import dataclasses
import json
import warnings
from pathlib import Path
from typing import Optional

import numpy as np

from assmd.datatypes import SSM
from assmd.io._vtk import read_vtk


# Helpers

def _drop_trailing_zero_modes(
    eigvals: np.ndarray,
    eigvecs: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Remove trailing modes whose eigenvalue is <= 0.

    Eigenvalues are assumed to be in descending order (PCA convention).  Only the
    trailing suffix of non-positive values is removed; a zero embedded in the middle
    of the spectrum is kept and reported separately.

    N-sample PCA has rank N-1, so the last eigenvalue is always 0; dropping it
    prevents a zero-amplitude mode from polluting match_components.

    Returns the trimmed (eigvals, eigvecs) pair.  Raises ValueError if all
    modes are non-positive.  Issues a RuntimeWarning when any modes are dropped.
    """
    K = len(eigvals)
    n_drop = 0
    for k in range(K - 1, -1, -1):
        if eigvals[k] <= 0.0:
            n_drop += 1
        else:
            break
    n_interior = int(np.sum(eigvals[: K - n_drop] <= 0.0))
    if n_interior:
        warnings.warn(
            f"load_ssm: {n_interior} eigenvalue(s) <= 0 sit above a positive one, so the "
            "spectrum is not in descending order. They are kept, but each contributes a "
            "zero-amplitude mode whose ASSD is just the distance between the two mean "
            "shapes -- check that the eigvals file is sorted and matches the eigvecs.",
            RuntimeWarning,
            stacklevel=3,
        )
    if n_drop == 0:
        return eigvals, eigvecs
    if n_drop == K:
        raise ValueError(
            f"All {K} eigenvalues are <= 0 -- check that the eigvals file is the "
            "PCA output belonging to this SSM (a mean-shape or all-zero file gives this)."
        )
    warnings.warn(
        f"load_ssm: dropping {n_drop} trailing mode(s) with eigenvalue <= 0 "
        f"(original K={K}, new K={K - n_drop}). "
        "These are null-space directions that produce no shape variation.",
        RuntimeWarning,
        stacklevel=3,  # report at load_ssm's caller, not inside io
    )
    keep = K - n_drop
    return eigvals[:keep], eigvecs[:, :keep]


def _assemble_ssm(
    eigvecs_vx3k: np.ndarray,  # (V*3, K) -- caller must ensure correct layout
    eigvals: np.ndarray,        # (K,)
    mean: np.ndarray,           # (V, 3)
    faces: np.ndarray,          # (F, 3)
    structure_ids: np.ndarray,  # (V,)
    structure_names: Optional[dict] = None,
) -> SSM:
    """Assemble an SSM dataclass from validated arrays."""
    return SSM(
        mean=mean.astype(np.float64),
        eigvecs=eigvecs_vx3k.astype(np.float64),
        eigvals=eigvals.astype(np.float64),
        structure_ids=structure_ids.astype(np.int32),
        faces=faces.astype(np.int32),
        structure_names=structure_names,
    )


# Public loaders

def load_ssm(
    eigvecs_path: str | Path,
    eigvals_path: str | Path,
    mean_vtk_path: str | Path,
    structure_json_path: Optional[str | Path] = None,
    max_modes: Optional[int] = None,
) -> SSM:
    """Load an SSM from separate array files and a mean-shape VTK.

    File conventions:

    eigvecs_path
        ``.npy`` or ``.txt`` file.  Expected shape on disk is ``(K, V*3)``
        (modes as rows) -- the function transposes to ``(V*3, K)``.  If the
        file already has ``(V*3, K)`` layout (i.e. the axis matching ``3*V``
        is axis-0), the transposition is skipped automatically.

    eigvals_path
        ``.npy`` or ``.txt`` file, shape ``(K,)``.  Raw variances -- no
        square root is applied here; ``ssm.instance`` takes ``sqrt(eigvals)``.

    mean_vtk_path
        VTK legacy polydata holding the mean shape.  ``structure_ids`` is
        read from its point data when available (see ``read_vtk``).

    structure_json_path
        Optional JSON file for ``structure_id`` to name resolution.
        Two schemas are auto-detected; see ``_parse_structure_json`` for details.
        Name-keyed mesh-concatenation JSON files are also accepted as a source of
        IDs and names.

    max_modes
        When specified, load only the first N principal components. Loading fewer
        modes can reduce memory use and load time.
    """
    # --- mean shape ---
    mean_mesh = read_vtk(mean_vtk_path)
    mean = mean_mesh.vertices  # (V, 3)
    faces = mean_mesh.faces
    v = mean.shape[0]

    if mean_mesh.structure_ids is not None:
        structure_ids = mean_mesh.structure_ids
    else:
        # Fallback: assign all vertices to structure 0.
        structure_ids = np.zeros(v, dtype=np.int32)

    # --- eigenvectors ---
    ep = Path(eigvecs_path)
    target = 3 * v

    if ep.suffix == ".npy":
        raw = np.load(ep)
        if raw.shape[0] == target and raw.shape[1] != target:
            eigvecs = raw if max_modes is None else raw[:, :max_modes]
        elif raw.shape[1] == target and raw.shape[0] != target:
            eigvecs = raw.T if max_modes is None else raw[:max_modes, :].T
        elif raw.shape[0] == raw.shape[1]:
            eigvecs = raw.T if max_modes is None else raw[:max_modes, :].T
        else:
            raise ValueError(
                f"Cannot determine eigvec orientation: shape {raw.shape}, V={v}. "
                f"Expected one axis to equal V*3={target}."
            )
    else:
        if max_modes is not None:
            # Determine orientation without loading all data: read first row only.
            first_row = np.loadtxt(ep, max_rows=1)
            if first_row.size != target:
                # Row width != V*3: disk layout is (V*3, K) -- rows are vertices.
                # max_rows would cut vertices, not modes.
                raise ValueError(
                    f"eigvecs file {ep} appears to have (V*3, K) layout on disk "
                    f"(first-row size {first_row.size} != V*3={target}). "
                    "max_modes cannot be applied safely via max_rows on this layout "
                    "(max_rows would cut vertices, not modes). "
                    "Convert to .npy or use (K, V*3) layout."
                )
            raw = np.atleast_2d(np.loadtxt(ep, max_rows=max_modes))
            eigvecs = raw.T
        else:
            raw = np.loadtxt(ep)
            if raw.shape[0] == target and raw.shape[1] != target:
                eigvecs = raw
            elif raw.shape[1] == target and raw.shape[0] != target:
                eigvecs = raw.T
            elif raw.shape[0] == raw.shape[1]:
                eigvecs = raw.T
            else:
                raise ValueError(
                    f"Cannot determine eigvec orientation: shape {raw.shape}, V={v}. "
                    f"Expected one axis to equal V*3={target}."
                )

    # --- eigenvalues ---
    vp = Path(eigvals_path)
    if vp.suffix == ".npy":
        eigvals = np.load(vp).ravel()
    else:
        eigvals = np.loadtxt(vp).ravel()

    if max_modes is not None:
        eigvals = eigvals[:max_modes]

    k = eigvals.shape[0]
    if eigvecs.shape != (target, k):
        raise ValueError(
            f"Shape mismatch after orientation fix: eigvecs {eigvecs.shape}, "
            f"expected ({target}, {k})."
        )

    # --- null-space modes ---
    eigvals, eigvecs = _drop_trailing_zero_modes(eigvals, eigvecs)

    # --- structure names (optional) ---
    structure_names: Optional[dict] = None
    if structure_json_path is not None:
        with open(structure_json_path, encoding="utf-8") as f:
            raw_map = json.load(f)
        structure_names = _parse_structure_json(raw_map)

    return _assemble_ssm(eigvecs, eigvals, mean, faces, structure_ids, structure_names)


def _npz_get(data, *keys: str):
    """Return the array stored under the first of ``keys`` present in ``data``.

    ``None`` if none of ``keys`` is present. Supports alternate key names for the
    shared npz schema (some producers use shorter aliases for the same field).
    """
    for key in keys:
        if key in data.files:
            return data[key]
    return None


def load_ssm_npz(
    npz_path: str | Path,
    structure_json_path: Optional[str | Path] = None,
    max_modes: Optional[int] = None,
) -> SSM:
    """Load an SSM from the shared npz schema (SMPL-equivalent format produced by
    ``convert-npz-ssm-modules``): ``v_template``/``shapedirs``/``faces``/
    ``explained_variance``/``point_data__vertex_labels``.

    The loader reads the shared schema directly with NumPy.

    ``v_template``/``shapedirs``/``explained_variance``/``point_data__vertex_labels``
    each accept a shorter alias key -- ``ssm_mean``/``ssm_pc``/``variance``/
    ``point_data_label`` respectively -- for producers that write the same data
    under a different name. The canonical key wins if both are present.

    ``shapedirs`` is ``(V,3,K)``; its flat per-vertex layout (vertex-major, xyz per
    vertex) already matches ``eigvecs``'s own convention (see module docstring in
    ``datatypes.py``), so ``reshape(V*3, K)`` needs no transpose (unlike the
    ``(K, V*3)``-on-disk orientation handled in ``load_ssm``).

    ``explained_variance``/``variance`` is optional. When present it is the raw
    (non-sqrt) mode variance, exactly like ``eigvals`` in ``load_ssm`` --
    ``ssm.instance`` takes ``sqrt(eigvals)``. When absent, ``shapedirs`` is assumed
    to already have ``sqrt(variance)`` baked in (SMPL "baked-in" convention), so
    ``eigvals`` defaults to all-ones (``sqrt(1.0) = 1.0`` is a no-op).

    ``point_data__vertex_labels``/``point_data_label`` is optional; when absent
    every vertex is assigned ``structure_id=0``, mirroring ``load_ssm``'s own
    fallback for a mean-shape VTK without point data.

    ``structure_json_path`` / ``max_modes``: same semantics as ``load_ssm``.
    """
    data = np.load(npz_path, allow_pickle=True)
    mean = _npz_get(data, "v_template", "ssm_mean")
    if mean is None:
        raise ValueError(f"neither 'v_template' nor 'ssm_mean' found in '{npz_path}'")
    faces = data["faces"]
    v = mean.shape[0]

    structure_ids = _npz_get(data, "point_data__vertex_labels", "point_data_label")
    if structure_ids is not None:
        if structure_ids.shape[0] != v:
            raise ValueError(
                f"point_data__vertex_labels length ({structure_ids.shape[0]}) != "
                f"v_template vertex count ({v}) in '{npz_path}'"
            )
    else:
        structure_ids = np.zeros(v, dtype=np.int32)

    shapedirs = _npz_get(data, "shapedirs", "ssm_pc")  # (V,3,K)
    if shapedirs is None:
        raise ValueError(f"neither 'shapedirs' nor 'ssm_pc' found in '{npz_path}'")
    if shapedirs.shape[0] != v:
        raise ValueError(
            f"shapedirs vertex count ({shapedirs.shape[0]}) != v_template vertex "
            f"count ({v}) in '{npz_path}'"
        )
    if max_modes is not None:
        shapedirs = shapedirs[:, :, :max_modes]
    k = shapedirs.shape[2]
    eigvecs = np.ascontiguousarray(shapedirs.reshape(v * 3, k))

    eigvals = _npz_get(data, "explained_variance", "variance")
    if eigvals is not None:
        if max_modes is not None:
            eigvals = eigvals[:max_modes]
        if eigvals.shape[0] != k:
            raise ValueError(
                f"explained_variance length ({eigvals.shape[0]}) != shapedirs mode "
                f"count ({k}) in '{npz_path}'"
            )
    else:
        eigvals = np.ones(k, dtype=np.float64)

    eigvals, eigvecs = _drop_trailing_zero_modes(eigvals, eigvecs)

    structure_names: Optional[dict] = None
    if structure_json_path is not None:
        with open(structure_json_path, encoding="utf-8") as f:
            raw_map = json.load(f)
        structure_names = _parse_structure_json(raw_map)

    return _assemble_ssm(eigvecs, eigvals, mean, faces, structure_ids, structure_names)


def _parse_structure_json(raw_map: dict) -> dict:
    """Convert either JSON schema into ``{int_id: name}``.

    See ``load_ssm`` docstring for the two supported schemas.

    For the name-keyed metadata schema the following filtering rules apply:

    1. Keys whose name ends with ``_`` are skipped (convention: deactivated /
       commented-out entries; e.g. ``skin_`` vs active ``skin``).
    2. Entries whose ``ext`` field is not a recognised mesh extension (``.vtk``,
       ``.stl``, ``.ply``, ``.obj``) are skipped (e.g. ``.fcsv`` coordinate
       point files are not meshes and their ``structure_id`` is not used).
    3. When two surviving entries share the same ``structure_id``:
       - If their resolved ``structure_name`` values agree, the later entry is
         accepted (idempotent; JSON iteration order is preserved by Python 3.7+).
       - If the names disagree, ``ValueError`` is raised rather than silently
         picking one (prevents silent data corruption from misconfigured tables).
    """
    if not raw_map:
        return {}
    # Detect name-keyed metadata schema by checking top-level keys,
    # consistent with load_structure_groups format detection.
    # A value being a dict but lacking "structure_id" would fall through to
    # the flat schema and raise a KeyError -- detect it explicitly instead.
    sample_val = next(iter(raw_map.values()))
    _is_name_keyed = (
        isinstance(sample_val, dict)
        and (
            "structure_id" in sample_val
            or any(
                isinstance(v, dict) and "structure_id" in v
                for v in raw_map.values()
            )
        )
    )
    if not _is_name_keyed and isinstance(sample_val, dict):
        raise ValueError(
            "Unrecognised structure JSON schema: values are dicts but none contain "
            "'structure_id'. Expected either a flat id-keyed schema "
            '({"1": "name", ...}) or a name-keyed metadata schema '
            '({"name": {"structure_id": 1, ...}, ...}).'
        )
    if _is_name_keyed:
        # Recognised mesh file extensions (lower-case).
        _MESH_EXTS = frozenset({".vtk", ".stl", ".ply", ".obj"})

        out: dict = {}
        for key, meta in raw_map.items():
            if not isinstance(meta, dict) or "structure_id" not in meta:
                continue
            # Skip deactivated keys.
            if key.endswith("_"):
                continue
            # Skip non-mesh entries.
            ext = str(meta.get("ext", ".vtk")).lower()
            if ext and ext not in _MESH_EXTS:
                continue
            sid = int(meta["structure_id"])
            name = meta.get("structure_name", key)
            # Reject conflicting IDs.
            if sid in out:
                if out[sid] != name:
                    raise ValueError(
                        f"structure_id {sid} is mapped to two different names: "
                        f"{out[sid]!r} (earlier) and {name!r} (key={key!r}). "
                        "Resolve the conflict in the structure JSON before loading."
                    )
                # Same name -> accept idempotently (no-op).
            else:
                out[sid] = name
        return out
    return {int(k): v for k, v in raw_map.items()}


def apply_common_mean(ssm: SSM, common_mean_path: str | Path) -> SSM:
    """Replace ``ssm.mean`` with vertex positions read from a shared external file.

    Topology (``faces``, ``structure_ids``) and modes (``eigvecs``, ``eigvals``)
    are kept from ``ssm``; only the mean vertex coordinates are replaced. The
    common-mean file's vertex count must exactly match ``ssm.mean``'s -- ``eigvecs``
    is laid out as ``(V*3, K)``, so a mismatched vertex count would silently
    misalign mode application (``ssm.instance``) rather than raise on its own.
    Raises ``ValueError`` immediately on mismatch (no warn-and-continue).
    """
    if Path(common_mean_path).suffix.lower() == ".npz":
        with np.load(common_mean_path, allow_pickle=False) as data:
            common_mean = _npz_get(data, "v_template", "ssm_mean")
            if common_mean is None:
                raise ValueError("NPZ common mean requires v_template or ssm_mean")
    else:
        common_mesh = read_vtk(common_mean_path)
        common_mean = common_mesh.vertices
    if common_mean.shape[0] != ssm.mean.shape[0]:
        raise ValueError(
            f"common_ssm_mean vertex count ({common_mean.shape[0]}) does not match "
            f"SSM vertex count ({ssm.mean.shape[0]}) for {common_mean_path}"
        )
    return dataclasses.replace(ssm, mean=common_mean.astype(np.float64))
