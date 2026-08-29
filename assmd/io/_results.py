"""Result serialisation helpers (JSON and Excel)."""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from assmd.datatypes import AssmdResult
from assmd.io._xlsx import get_workbook_class


class _NpEncoder(json.JSONEncoder):
    def default(self, obj: Any) -> Any:
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super().default(obj)


def _to_serialisable(obj: Any) -> Any:
    """Recursively convert numpy scalars/arrays inside dicts/lists."""
    if isinstance(obj, dict):
        return {k: _to_serialisable(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_to_serialisable(v) for v in obj]
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return obj


def write_results_json(result: AssmdResult, path: str | Path) -> None:
    """Write an AssmdResult to a JSON file.

    Structure
    ---------
    ::

        {
          "assmd": <float>,
          "records": [...],
          "per_pc_structure": [...],
          "per_structure": {"<id>": float, ...},
          "group_records": [...],          // only when groups present
          "per_pc_group": [...],           // only when groups present
          "per_group": [...],              // only when groups present
          "diagnostics": {...}
        }
    """
    # debug_meshes has tuple keys and Mesh objects -- excluded from JSON.
    _JSON_EXCLUDE = {"debug_meshes"}
    diagnostics_out = {k: v for k, v in result.diagnostics.items() if k not in _JSON_EXCLUDE}

    payload: dict = {
        "assmd": float(result.assmd),
        "records": [_to_serialisable(asdict(r)) for r in result.records],
        "per_pc_structure": [_to_serialisable(asdict(r)) for r in result.per_pc_structure],
        "per_structure": _to_serialisable(result.per_structure),
    }
    # Group layers only when groups were requested (non-empty)
    if result.group_records:
        payload["group_records"] = [_to_serialisable(asdict(r)) for r in result.group_records]
    if result.per_pc_group:
        payload["per_pc_group"] = [_to_serialisable(asdict(r)) for r in result.per_pc_group]
    if result.per_group:
        payload["per_group"] = [_to_serialisable(asdict(g)) for g in result.per_group]

    payload["diagnostics"] = _to_serialisable(diagnostics_out)

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, cls=_NpEncoder, indent=2, ensure_ascii=False)


def write_results_excel(result: AssmdResult, path: str | Path) -> None:
    """Write an AssmdResult to a multi-sheet Excel workbook.

    Sheets (always present)
    -----------------------
    summary
        Single row with the final ASSMD scalar and the two SSM display labels.
    records
        One row per (component, sigma, structure) ASSD term.
    per_pc_structure
        One row per (component, structure) with sigma-averaged mean ASSD.
    per_structure
        One row per structure ID with its (i, sigma)-averaged mean ASSD.

    Sheets (only when structure groups are defined)
    -----------------------------------------------
    group_records
        One row per (component, sigma, group) with mean ASSD.
    per_pc_group
        One row per (component, group) with sigma-averaged mean ASSD.
    per_group
        One row per group with (i, sigma)-averaged mean ASSD.

    Written with openpyxl when it is installed, otherwise with the equivalent
    standard-library writer in ``assmd.io._xlsx``.
    """
    Workbook = get_workbook_class()

    wb = Workbook()
    snames: dict[int, str] = result.diagnostics.get("structure_names", {})
    labels: dict[str, str] = result.diagnostics.get("ssm_labels", {})

    # --- summary ---
    ws = wb.active
    ws.title = "summary"
    ws.append(["assmd", "ssm_a_label", "ssm_b_label"])
    ws.append([
        float(result.assmd),
        labels.get("a", "SSM_a"),
        labels.get("b", "SSM_b"),
    ])

    # --- records ---
    ws_rec = wb.create_sheet("records")
    ws_rec.append(["component", "sigma", "structure_id", "structure_name", "assd"])
    for r in result.records:
        ws_rec.append([
            int(r.component),
            float(r.sigma),
            int(r.structure_id),
            r.structure_name if r.structure_name is not None else "",
            float(r.assd),
        ])

    # --- per_pc_structure ---
    ws_pps = wb.create_sheet("per_pc_structure")
    ws_pps.append(["component", "structure_id", "structure_name", "mean_assd"])
    for r in result.per_pc_structure:
        ws_pps.append([
            int(r.component),
            int(r.structure_id),
            snames.get(r.structure_id, r.structure_name or ""),
            float(r.mean_assd),
        ])

    # --- per_structure ---
    ws_ps = wb.create_sheet("per_structure")
    ws_ps.append(["structure_id", "structure_name", "mean_assd"])
    for sid, val in result.per_structure.items():
        ws_ps.append([int(sid), snames.get(sid, ""), float(val)])

    # --- group layers (only when groups were defined) ---
    if result.group_records:
        ws_gr = wb.create_sheet("group_records")
        ws_gr.append(["component", "sigma", "group_name", "mean_assd", "n_structures"])
        for r in result.group_records:
            ws_gr.append([
                int(r.component),
                float(r.sigma),
                r.group_name,
                float(r.mean_assd),
                int(r.n_structures),
            ])

    if result.per_pc_group:
        ws_ppg = wb.create_sheet("per_pc_group")
        ws_ppg.append(["component", "group_name", "mean_assd", "n_structures"])
        for r in result.per_pc_group:
            ws_ppg.append([
                int(r.component),
                r.group_name,
                float(r.mean_assd),
                int(r.n_structures),
            ])

    if result.per_group:
        ws_pg = wb.create_sheet("per_group")
        ws_pg.append(["group_name", "mean_assd", "n_structures"])
        for g in result.per_group:
            ws_pg.append([g.group_name, float(g.mean_assd), int(g.n_structures)])

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    wb.save(str(path))
