"""CLI entry point: python -m assmd.pipeline ...

Extends the base Config argument parser with SSM path arguments and
invokes run_from_config.

Example
-------
python -m assmd.pipeline \\
    --ssm-a-eigvecs path/to/a_eigvecs.npy \\
    --ssm-a-eigvals path/to/a_eigvals.npy \\
    --ssm-a-mean-vtk path/to/a_mean.vtk \\
    --ssm-b-eigvecs path/to/b_eigvecs.npy \\
    --ssm-b-eigvals path/to/b_eigvals.npy \\
    --ssm-b-mean-vtk path/to/b_mean.vtk \\
    --n-components 10 \\
    --sigmas -1 1 \\
    --output-dir ./output

Shortcut: if SSM_a/SSM_b files follow the ssm_pc.txt / ssm_explained_variance.txt /
ssm.vtk naming convention, pass --ssm-a-dir / --ssm-b-dir instead of the three
individual path flags:

python -m assmd.pipeline \\
    --ssm-a-dir path/to/ssm_a \\
    --ssm-b-dir path/to/ssm_b \\
    --n-components 10 \\
    --output-dir ./output

--n-components also accepts a path to a text file containing a bare int (e.g. a
precomputed "M for CCR=0.99" file), or --n-components-ccr <ratio> can be given
instead to derive M directly from SSM-a's cumulative explained-variance ratio:

python -m assmd.pipeline \\
    --ssm-a-dir path/to/ssm_a \\
    --ssm-b-dir path/to/ssm_b \\
    --n-components-ccr 0.99 \\
    --output-dir ./output
"""

from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

import numpy as np

from assmd.config import build_arg_parser, config_from_args
from assmd.pipeline._run import run_from_config

# (fname, ext) defaults per file kind, joined via --ssm-*-template (default "{dir}/{fname}{ext}").
_SSM_FILE_DEFAULTS = {
    "eigvecs": ("ssm_pc", ".txt"),
    "eigvals": ("ssm_explained_variance", ".txt"),
    "mean_vtk": ("ssm", ".vtk"),
}
_DEFAULT_SSM_TEMPLATE = "{dir}/{fname}{ext}"


def _resolve_ssm_paths(parser, prefix: str, args):
    """Derive missing eigvecs/eigvals/mean_vtk paths from --ssm-*-dir.

    Each derived filename is `template.format(dir=DIR, fname=FNAME, ext=EXT)`,
    where fname/ext default to the ssm_pc.txt / ssm_explained_variance.txt / ssm.vtk
    naming convention and can be overridden per file via --ssm-*-<file>-fname/-ext.
    Explicit --ssm-*-eigvecs/-eigvals/-mean-vtk always take precedence over the
    directory-derived default.
    """
    npz = getattr(args, f"ssm_{prefix}_npz", None)
    if npz is not None:
        conflicting = ["dir"] + list(_SSM_FILE_DEFAULTS)
        conflicting += [f"{key}_{suffix}" for key in _SSM_FILE_DEFAULTS for suffix in ("fname", "ext")]
        if any(getattr(args, f"ssm_{prefix}_{key}", None) is not None for key in conflicting) or getattr(args, f"ssm_{prefix}_template") != _DEFAULT_SSM_TEMPLATE:
            parser.error(f"--ssm-{prefix}-npz cannot be combined with legacy SSM path options")
        return None, None, npz
    dir_path = getattr(args, f"ssm_{prefix}_dir")
    template = getattr(args, f"ssm_{prefix}_template")

    resolved = {}
    for key, (default_fname, default_ext) in _SSM_FILE_DEFAULTS.items():
        explicit = getattr(args, f"ssm_{prefix}_{key}")
        if explicit is not None:
            resolved[key] = explicit
        elif dir_path is not None:
            fname = getattr(args, f"ssm_{prefix}_{key}_fname") or default_fname
            ext = getattr(args, f"ssm_{prefix}_{key}_ext") or default_ext
            resolved[key] = template.format(dir=dir_path, fname=fname, ext=ext)
        else:
            resolved[key] = None

    missing = [
        f"--ssm-{prefix}-{key.replace('_', '-')}" for key, val in resolved.items() if val is None
    ]
    if missing:
        parser.error(
            f"missing required SSM-{prefix} input(s): {', '.join(missing)} "
            f"(or provide --ssm-{prefix}-dir to derive them)"
        )
    return resolved["eigvecs"], resolved["eigvals"], resolved["mean_vtk"]


def _add_ssm_args(ssm, prefix: str):
    """Add --ssm-<prefix>-* arguments: dir shortcut, per-file path/fname/ext overrides,
    join template, and structure-json for one SSM side (prefix is "a" or "b")."""
    ssm.add_argument(f"--ssm-{prefix}-npz", default=None, metavar="PATH",
                     help="Shared-schema NPZ model; alternative to VTK/TXT inputs")
    ssm.add_argument(f"--ssm-{prefix}-dir", default=None, metavar="DIR",
                     help=f"Shortcut: derive --ssm-{prefix}-eigvecs/-eigvals/-mean-vtk as "
                          "<DIR>/ssm_pc.txt, <DIR>/ssm_explained_variance.txt, <DIR>/ssm.vtk "
                          f"(filenames overridable via --ssm-{prefix}-<file>-fname/-ext, join "
                          f"pattern via --ssm-{prefix}-template). Explicit --ssm-{prefix}-* "
                          "path flags override the derived path.")
    ssm.add_argument(f"--ssm-{prefix}-template", default=_DEFAULT_SSM_TEMPLATE, metavar="TEMPLATE",
                     help="Format string combining {dir}/{fname}/{ext} when deriving a path "
                          f"from --ssm-{prefix}-dir (default: '{_DEFAULT_SSM_TEMPLATE}')")
    for flag, label in (("eigvecs", "Eigenvector"), ("eigvals", "Eigenvalue"), ("mean-vtk", "Mean shape VTK")):
        default_fname, default_ext = _SSM_FILE_DEFAULTS[flag.replace("-", "_")]
        ssm.add_argument(f"--ssm-{prefix}-{flag}", default=None, metavar="PATH",
                         help=f"{label} file for SSM-{prefix}")
        ssm.add_argument(f"--ssm-{prefix}-{flag}-fname", default=None, metavar="NAME",
                         help=f"Override filename stem for --ssm-{prefix}-dir derivation "
                              f"(default: {default_fname})")
        ssm.add_argument(f"--ssm-{prefix}-{flag}-ext", default=None, metavar="EXT",
                         help=f"Override file extension for --ssm-{prefix}-dir derivation "
                              f"(default: {default_ext})")
    ssm.add_argument(f"--ssm-{prefix}-structure-json", default=None, metavar="PATH",
                     help=f"Optional structure ID-to-name JSON for SSM-{prefix}")


def _parse_ccr_ratio(value: str) -> float:
    v = float(value)
    if not (0.0 < v <= 1.0):
        raise argparse.ArgumentTypeError(f"--n-components-ccr must be in (0, 1], got {value!r}")
    return v


def _n_components_from_ccr(eigvals_path: str, ccr: float) -> int:
    """Smallest M whose cumulative explained-variance ratio reaches `ccr`.

    Reads `eigvals_path` directly and in full, independent of --ssm-a-max-modes
    (which truncates the loaded eigvals and would corrupt the ratio's denominator).
    Trailing eigenvalues <= 0 are dropped before the ratio is taken, mirroring
    load_ssm's own definition of "total variance" (see _drop_trailing_zero_modes).
    """
    if Path(eigvals_path).suffix.lower() == ".npz":
        with np.load(eigvals_path, allow_pickle=False) as data:
            key = next((key for key in ("explained_variance", "variance") if key in data), None)
            if key is not None:
                eigvals = data[key].ravel()
            else:
                basis = data["shapedirs"] if "shapedirs" in data else data["ssm_pc"]
                eigvals = np.ones(basis.shape[2])
    else:
        eigvals = np.loadtxt(eigvals_path).ravel()
    k = len(eigvals)
    while k > 0 and eigvals[k - 1] <= 0.0:
        k -= 1
    eigvals = eigvals[:k]
    cum_ratio = np.cumsum(eigvals) / eigvals.sum()
    return int(np.searchsorted(cum_ratio, ccr)) + 1



_COMMON_MEAN_DEFAULT_FNAME = "ssm"
_COMMON_MEAN_DEFAULT_EXT = ".vtk"
_COMMON_MEAN_SAME_SSM_A = "same_ssm_a"
_COMMON_MEAN_SAME_SSM_B = "same_ssm_b"


def _add_common_mean_args(p):
    """Add --common-ssm-mean-* arguments: an optional shared mean-shape file applied
    to both SSM-a and SSM-b (overrides each SSM's own mean; topology/modes unchanged).

    Unlike --ssm-*-dir (required-file resolution, error on missing), this feature is
    fully optional: leaving both --common-ssm-mean-path and --common-ssm-mean-dir
    unset disables it (see _resolve_common_mean_path)."""
    g = p.add_argument_group("Common SSM mean (optional)")
    g.add_argument("--common-ssm-mean-path", default=None, metavar="PATH",
                   help="Shared mean-shape NPZ or VTK applied to both SSM-a and SSM-b "
                        "(overrides each SSM's own mean; topology/modes unchanged). "
                        f"Special values {_COMMON_MEAN_SAME_SSM_A!r} / {_COMMON_MEAN_SAME_SSM_B!r} "
                        "reuse SSM-a's / SSM-b's own resolved NPZ or mean-vtk path instead of a literal "
                        "file path. Takes precedence over --common-ssm-mean-dir.")
    g.add_argument("--common-ssm-mean-dir", default=None, metavar="DIR",
                   help="Directory to derive --common-ssm-mean-path as "
                        "<DIR>/<fname><ext> (default: ssm.vtk)")
    g.add_argument("--common-ssm-mean-fname", default=None, metavar="NAME",
                   help="Filename stem for --common-ssm-mean-dir derivation "
                        f"(default: {_COMMON_MEAN_DEFAULT_FNAME})")
    g.add_argument("--common-ssm-mean-ext", default=None, metavar="EXT",
                   help="File extension for --common-ssm-mean-dir derivation "
                        f"(default: {_COMMON_MEAN_DEFAULT_EXT})")

def _resolve_common_mean_path(args) -> str | None:
    """Resolve --common-ssm-mean-path / -dir / -fname / -ext to a single path or None.

    Unlike _resolve_ssm_paths, this is purely optional: when neither --common-ssm-mean-path
    nor --common-ssm-mean-dir is given, returns None (common-mean mode disabled, each SSM
    keeps its own mean) rather than erroring.

    --common-ssm-mean-path also accepts the sentinels "same_ssm_a" / "same_ssm_b", which
    resolve to args.ssm_a_mean_vtk / args.ssm_b_mean_vtk (SSM-a's / SSM-b's own already-resolved
    mean-vtk path) so the caller does not have to repeat a path it already gave via
    --ssm-a-mean-vtk / --ssm-a-dir. Requires those to already be resolved on `args`
    (true in main()'s call order: _resolve_ssm_paths() runs before this)."""
    if args.common_ssm_mean_path is not None:
        if args.common_ssm_mean_path == _COMMON_MEAN_SAME_SSM_A:
            return args.ssm_a_mean_vtk
        if args.common_ssm_mean_path == _COMMON_MEAN_SAME_SSM_B:
            return args.ssm_b_mean_vtk
        return args.common_ssm_mean_path
    if args.common_ssm_mean_dir is not None:
        fname = args.common_ssm_mean_fname or _COMMON_MEAN_DEFAULT_FNAME
        ext = args.common_ssm_mean_ext or _COMMON_MEAN_DEFAULT_EXT
        return f"{args.common_ssm_mean_dir}/{fname}{ext}"
    return None


def _build_full_parser():
    """Extend the base Config parser with SSM file path arguments."""
    p = build_arg_parser()

    p.add_argument(
        "--n-components-ccr", type=_parse_ccr_ratio, default=None, metavar="RATIO",
        help="Override --n-components with the smallest M whose cumulative "
             "explained-variance ratio (computed from SSM-a's full eigvals, "
             "independent of --ssm-a-max-modes truncation) reaches RATIO, e.g. 0.99",
    )

    ssm = p.add_argument_group("SSM inputs")
    _add_ssm_args(ssm, "a")
    _add_ssm_args(ssm, "b")
    _add_common_mean_args(p)

    # Structure groups
    ssm.add_argument("--structure-groups", default=None, metavar="PATH_OR_JSON",
                     help="Path to structure-groups JSON or inline JSON string")

    return p


def main(argv: list[str] | None = None) -> None:
    p = _build_full_parser()
    args = p.parse_args(argv)

    args.ssm_a_eigvecs, args.ssm_a_eigvals, args.ssm_a_mean_vtk = _resolve_ssm_paths(p, "a", args)
    args.ssm_b_eigvecs, args.ssm_b_eigvals, args.ssm_b_mean_vtk = _resolve_ssm_paths(p, "b", args)

    if args.n_components_ccr is not None:
        args.n_components = _n_components_from_ccr(args.ssm_a_npz or args.ssm_a_eigvals, args.n_components_ccr)

    config = config_from_args(args)

    if config.command_out:
        used_argv = argv if argv is not None else sys.argv[1:]
        command_line = "python -m assmd.pipeline " + shlex.join(used_argv)
        if config.command_out_path == "out-folder":
            cmd_out_path = Path(config.output_dir) / "execute_command.txt"
        else:
            cmd_out_path = Path(config.command_out_path) if config.command_out_path else Path(config.output_dir) / "execute_command.txt"
        cmd_out_path.parent.mkdir(parents=True, exist_ok=True)
        cmd_out_path.write_text(command_line + "\n", encoding="utf-8")

    ssm_a_paths = {
        "eigvecs": args.ssm_a_eigvecs,
        "eigvals": args.ssm_a_eigvals,
        "mean_vtk": args.ssm_a_mean_vtk,
    }
    if args.ssm_a_npz:
        ssm_a_paths = {"npz": args.ssm_a_npz}
    if args.ssm_a_structure_json:
        ssm_a_paths["structure_json"] = args.ssm_a_structure_json

    ssm_b_paths = {
        "eigvecs": args.ssm_b_eigvecs,
        "eigvals": args.ssm_b_eigvals,
        "mean_vtk": args.ssm_b_mean_vtk,
    }
    if args.ssm_b_npz:
        ssm_b_paths = {"npz": args.ssm_b_npz}
    if args.ssm_b_structure_json:
        ssm_b_paths["structure_json"] = args.ssm_b_structure_json

    common_mean_path = _resolve_common_mean_path(args)
    groups_spec = args.structure_groups

    result = run_from_config(
        ssm_a_paths,
        ssm_b_paths,
        config=config,
        structure_groups_spec=groups_spec,
        common_mean_path=common_mean_path,
    )

    print(f"ASSMD = {result.assmd:.6f} mm")
    if common_mean_path is not None:
        print(f"common_mean_path = {common_mean_path}")
    if result.diagnostics.get("sigma_out_of_scope"):
        import warnings
        warnings.warn(
            "Sigma values outside {-1, +1} produce exploratory results that may "
            "not be comparable to the default ASSMD definition.",
            UserWarning,
            stacklevel=1,
        )


if __name__ == "__main__":
    main()
