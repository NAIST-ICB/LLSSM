"""pipeline - ASSMD computation orchestrator.

Public API
----------
compute_assmd(ssm_a, ssm_b, *, config, structure_groups=None, timer=None, collect_debug_meshes=False) -> AssmdResult
run_from_config(ssm_a_paths, ssm_b_paths, *, config, structure_groups_spec=None) -> AssmdResult
"""

from assmd.pipeline._core import compute_assmd
from assmd.pipeline._run import run_from_config

__all__ = ["compute_assmd", "run_from_config"]
