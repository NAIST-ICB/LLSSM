"""Argument parser and Config factory for the assmd pipeline."""

from __future__ import annotations

import argparse
from pathlib import Path

from assmd.datatypes import Config


def _parse_n_components(value: str) -> int:
    """Parse --n-components: a bare int, or a path to a file containing one."""
    p = Path(value)
    if p.is_file():
        text = p.read_text(encoding="utf-8").strip()
        try:
            return int(text)
        except ValueError:
            raise argparse.ArgumentTypeError(
                f"--n-components file {value!r} must contain a bare integer, got {text!r}"
            )
    try:
        return int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"--n-components must be an integer or a path to a file containing one, got {value!r}"
        )


def build_arg_parser() -> argparse.ArgumentParser:
    """Return an ArgumentParser covering all Config fields."""
    p = argparse.ArgumentParser(
        description="Compute ASSMD between two Statistical Shape Models."
    )

    # core loop
    p.add_argument(
        "--n-components", "-M",
        type=_parse_n_components,
        default=10,
        metavar="M",
        help="Number of principal components. Accepts an int, or a path to a "
             "text file containing a bare int (default: 10)",
    )
    p.add_argument(
        "--sigmas",
        type=float,
        nargs="+",
        default=[-1.0, 1.0],
        metavar="SIGMA",
        help="Sigma values to evaluate (default: -1.0 1.0)",
    )

    # display labels
    p.add_argument(
        "--ssm-a-label",
        default=None,
        metavar="NAME",
        help="Display name for SSM-a (default: derive from paths)",
    )
    p.add_argument(
        "--ssm-b-label",
        default=None,
        metavar="NAME",
        help="Display name for SSM-b (default: derive from paths)",
    )

    # rigid registration
    p.add_argument(
        "--do-centering",
        action="store_true",
        default=False,
        help="Center shapes before comparison",
    )
    p.add_argument(
        "--do-icp",
        action="store_true",
        default=False,
        help="Apply ICP registration before comparison",
    )
    p.add_argument(
        "--icp-backend",
        default="auto",
        choices=["auto", "pytorch3d", "trimesh"],
        help="ICP engine (default: auto = pytorch3d if available else trimesh)",
    )
    p.add_argument(
        "--icp-device",
        default="cpu",
        choices=["cpu", "gpu"],
        help="Device for the pytorch3d ICP backend (default: cpu)",
    )
    p.add_argument(
        "--icp-max-iterations",
        type=int,
        default=50,
        metavar="N",
        help="Maximum ICP iterations (default: 50)",
    )

    # output
    p.add_argument(
        "--output-dir",
        default="output",
        metavar="DIR",
        help="Directory for output files (default: output)",
    )
    p.add_argument(
        "--no-json",
        action="store_true",
        default=False,
        help="Disable JSON output",
    )
    p.add_argument(
        "--no-excel",
        action="store_true",
        default=False,
        help="Disable Excel output",
    )
    p.add_argument(
        "--debug-meshes",
        action="store_true",
        default=False,
        help="Output debug meshes per sigma",
    )
    p.add_argument(
        "--command-out",
        action="store_true",
        default=False,
        help="Write the invoked command line to a text file "
             "(default: <output-dir>/execute_command.txt; override with --command-out-path).",
    )
    p.add_argument(
        "--command-out-path",
        default=None,
        metavar="PATH",
        help="Path for the command-out file. Only takes effect when --command-out is "
             "also given; ignored otherwise (default when --command-out alone is set: "
             "<output-dir>/execute_command.txt; use 'out-folder' to use "
             "that output-folder location)",
    )

    # SSM mode loading limits
    p.add_argument(
        "--ssm-a-max-modes",
        type=int,
        default=None,
        metavar="N",
        help="Maximum number of modes to load from SSM_a (default: no limit). "
             "Must be >= n_components.",
    )
    p.add_argument(
        "--ssm-b-max-modes",
        type=int,
        default=None,
        metavar="N",
        help="Maximum number of modes to load from SSM_b (default: no limit). "
             "Truncating SSM_b shrinks the matcher candidate pool (speed-vs-fidelity tradeoff).",
    )

    # structure filtering
    p.add_argument(
        "--exclude-structure-ids",
        type=int,
        nargs="+",
        default=[],
        metavar="ID",
        help="Structure IDs to exclude from ASSMD computation (default: none)",
    )

    # parallel workers
    p.add_argument(
        "--n-workers",
        type=int,
        default=1,
        metavar="N",
        help="Number of worker processes for ASSD computation (default: 1). "
             "Values > 1 use a ProcessPoolExecutor.",
    )

    # timing
    p.add_argument(
        "--timing",
        action="store_true",
        default=True,
        dest="timing",
        help="Enable phase-boundary timing (default: on)",
    )
    p.add_argument(
        "--no-timing",
        action="store_false",
        dest="timing",
        help="Disable phase-boundary timing",
    )
    p.add_argument(
        "--timing-fine",
        action="store_true",
        default=False,
        help="Enable per-(i, sigma) fine timing",
    )

    return p


def config_from_args(args: argparse.Namespace) -> Config:
    """Convert parsed argparse Namespace to a Config dataclass."""
    return Config(
        n_components=args.n_components,
        sigmas=tuple(args.sigmas),
        ssm_a_label=args.ssm_a_label,
        ssm_b_label=args.ssm_b_label,
        do_centering=args.do_centering,
        do_icp=args.do_icp,
        icp_backend=args.icp_backend,
        icp_device=args.icp_device,
        icp_max_iterations=args.icp_max_iterations,
        out_json=not args.no_json,
        out_excel=not args.no_excel,
        out_debug_meshes=args.debug_meshes,
        output_dir=args.output_dir,
        command_out=args.command_out,
        command_out_path=args.command_out_path,
        timing=args.timing,
        timing_fine=args.timing_fine,
        ssm_a_max_modes=args.ssm_a_max_modes,
        ssm_b_max_modes=args.ssm_b_max_modes,
        exclude_structure_ids=tuple(args.exclude_structure_ids),
        n_workers=args.n_workers,
    )
