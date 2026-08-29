"""mesh - multi-structure mesh construction and single-structure extraction."""

from assmd.mesh._core import (
    StructureIndex,
    build_multistructure,
    build_structure_index,
    build_structure_indices,
    extract_structure,
    extract_structure_indexed,
)

__all__ = [
    "StructureIndex",
    "build_multistructure",
    "build_structure_index",
    "build_structure_indices",
    "extract_structure",
    "extract_structure_indexed",
]
