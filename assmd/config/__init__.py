"""config - structure-group loading, phase timing, and CLI argument parsing."""

from assmd.config._timer import Timer
from assmd.config._groups import load_structure_groups
from assmd.config._args import build_arg_parser, config_from_args

__all__ = [
    "Timer",
    "load_structure_groups",
    "build_arg_parser",
    "config_from_args",
]
