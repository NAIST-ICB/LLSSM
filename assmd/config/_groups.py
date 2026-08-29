"""Structure-group loading for the ASSMD pipeline."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Optional, Union

from assmd.datatypes import StructureGroup


def load_structure_groups(
    spec: Optional[Union[dict, str, Path]],
    structure_ids: Optional[list],
) -> list[StructureGroup]:
    """Resolve a list of StructureGroup from a spec dict/file or fallback.

    Supported spec formats:

    (a) Explicit list::

        {"muscles": [1, 2, 3], "bones": [4, 5]}

        Keys starting with ``_`` are skipped, so notes and standby groups can
        live in the same file.

    (b) Tag table + filter::

        {
          "structures": {
            "1": {"tissue": "muscle", "region": "thigh", "side": "L", "name": "RF"},
            ...
          },
          "groups": {
            "muscles": {"tissue": "muscle"},
            "left":    {"side": "L"}
          }
        }

        The leading-``_`` convention applies here too: such keys are skipped
        inside ``structures`` and ``groups`` as well as at the top level.

    Fallback (spec is None): no groups at all -- the group aggregation layers
    are skipped rather than filled with degenerate one-structure groups.
    """
    if spec is None:
        return _fallback_groups()

    if isinstance(spec, (str, Path)):
        with open(spec, encoding="utf-8") as fh:
            spec = json.load(fh)

    if not isinstance(spec, dict):
        raise TypeError(f"spec must be a dict or a path to a JSON file, got {type(spec)}")

    # Detect format (b): has both "structures" and "groups" keys
    if "structures" in spec and "groups" in spec:
        return _groups_from_tag_table(spec)

    # Format (a): keys are group names, values are id lists
    return _groups_from_explicit_lists(spec)


def _groups_from_explicit_lists(spec: dict) -> list[StructureGroup]:
    # JSON has no comments, so a leading '_' marks a key as inactive: it carries
    # notes or a group kept on standby.  Drop the '_' to activate it.
    groups = []
    for name, ids in spec.items():
        if name.startswith("_"):
            continue
        groups.append(StructureGroup(name=name, structure_ids=list(ids)))
    return groups


def _groups_from_tag_table(spec: dict) -> list[StructureGroup]:
    structures: dict = spec["structures"]  # {id_str: {tag_key: value, ...}}
    group_filters: dict = spec["groups"]   # {group_name: {tag_key: value, ...}}

    groups = []
    for group_name, filt in group_filters.items():
        if group_name.startswith("_"):
            continue
        matched_ids = []
        for id_str, tags in structures.items():
            if id_str.startswith("_"):
                continue
            if all(tags.get(k) == v for k, v in filt.items()):
                # Keys in JSON are strings; try to cast to int if possible
                try:
                    matched_ids.append(int(id_str))
                except ValueError:
                    matched_ids.append(id_str)
        groups.append(StructureGroup(name=group_name, structure_ids=matched_ids))
    return groups


def _fallback_groups() -> list[StructureGroup]:
    """Return empty list when no group spec is provided."""
    return []
