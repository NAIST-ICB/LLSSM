"""assmd -- Paper-faithful Absolute Statistical Shape Model Distance.

Computes the ASSMD between two statistical shape models (SSMs) by generating
mode-shape meshes and measuring per-structure surface distances.
"""

from assmd.datatypes import (
    AssdRecord,
    AssmdResult,
    Config,
    GroupAggregate,
    GroupRecord,
    MatchResult,
    Mesh,
    PcGroupAggregate,
    PcStructureAggregate,
    SSM,
    StructureGroup,
)

__all__ = [
    "AssdRecord",
    "AssmdResult",
    "Config",
    "GroupAggregate",
    "GroupRecord",
    "MatchResult",
    "Mesh",
    "PcGroupAggregate",
    "PcStructureAggregate",
    "SSM",
    "StructureGroup",
]

__version__ = "0.1.0"
