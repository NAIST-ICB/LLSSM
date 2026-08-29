"""Shared data carriers for the assmd pipeline.

Every submodule imports its data types from here so interfaces stay consistent
across the package. Behavior (algorithms, IO, aggregation) lives in the
individual submodules -- this file holds only plain data structures.

Coordinate convention: vertices are in millimetres, arrays are C-order. A flat
per-vertex vector is laid out ``[x0, y0, z0, x1, y1, z1, ...]`` so that
``flat.reshape(V, 3)`` and ``vertices.reshape(V * 3)`` are inverses. SSM
eigenvector columns follow the same flat layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np


@dataclass
class Mesh:
    """A triangular surface mesh.

    vertices: ``(N, 3)`` float coordinates in mm.
    faces: ``(F, 3)`` int triangle vertex indices.
    structure_ids: optional ``(N,)`` int per-vertex structure label (present for
        multi-structure meshes, ``None`` for a single extracted structure).
    """

    vertices: np.ndarray
    faces: np.ndarray
    structure_ids: Optional[np.ndarray] = None

    @property
    def n_vertices(self) -> int:
        return int(self.vertices.shape[0])

    @property
    def n_faces(self) -> int:
        return int(self.faces.shape[0])


# eq=False: the ndarray fields make a generated __eq__ raise "truth value is
# ambiguous", and a generated __hash__ unhashable.
@dataclass(frozen=True, eq=False)
class StructureIndex:
    """Topology-only extraction plan for a single structure.

    Built once from ``(faces, structure_ids)``; reused across all ``(i, sigma)``
    iterations where only vertices change.

    structure_id: the structure label this plan extracts.
    vertex_indices: ``(Ns,)`` ascending original vertex indices.
    faces: ``(Fs, 3)`` face indices remapped into the extracted sub-mesh.
    n_source_vertices: vertex count of the mesh this plan was built from; used to
        reject a vertex array coming from a different topology.
    """

    structure_id: int
    vertex_indices: np.ndarray
    faces: np.ndarray
    n_source_vertices: int


@dataclass
class SSM:
    """A statistical shape model, assumed pre-sorted by descending eigenvalue.

    mean: ``(V, 3)`` mean shape.
    eigvecs: ``(V*3, K)`` principal modes as columns; each column's flat layout
        matches ``mean.reshape(V*3)`` (see module docstring).
    eigvals: ``(K,)`` mode variances, descending.
    structure_ids: ``(V,)`` per-vertex structure label.
    faces: ``(F, 3)`` shared topology of the mean shape.
    structure_names: optional ``{structure_id: name}`` mapping.
    """

    mean: np.ndarray
    eigvecs: np.ndarray
    eigvals: np.ndarray
    structure_ids: np.ndarray
    faces: np.ndarray
    structure_names: Optional[dict] = None

    @property
    def n_vertices(self) -> int:
        return int(self.mean.shape[0])

    @property
    def n_modes(self) -> int:
        return int(self.eigvals.shape[0])


@dataclass
class MatchResult:
    """Outcome of pairing principal components of two SSMs.

    perm: ``(M,)`` index into the moving SSM's modes, aligned to fixed modes
        ``0..M-1``.
    signs: ``(M,)`` sign (+1/-1) to apply to each matched moving mode.
    correlations: ``(M,)`` matched correlation ``c_i`` (absolute value used for
        selection, stored signed).
    warnings: per-mode diagnostic messages (e.g. near-degenerate eigenvalues).
    """

    perm: np.ndarray
    signs: np.ndarray
    correlations: np.ndarray
    warnings: list = field(default_factory=list)


@dataclass
class AssdRecord:
    """A single ASSD term for one (component, sigma, structure) triple."""

    component: int
    sigma: float
    structure_id: int
    assd: float
    structure_name: Optional[str] = None


@dataclass
class PcStructureAggregate:
    """Mean ASSD for one (component, structure) pair -- sigma averaged out."""

    component: int
    structure_id: int
    mean_assd: float
    structure_name: Optional[str] = None


@dataclass
class GroupRecord:
    """Mean ASSD over a named structure group for one (component, sigma) pair."""

    component: int
    sigma: float
    group_name: str
    mean_assd: float
    # number of structures in this group (constant across (i, sigma))
    n_structures: int


@dataclass
class PcGroupAggregate:
    """Mean ASSD for one (component, group) pair -- sigma averaged out."""

    component: int
    group_name: str
    mean_assd: float
    n_structures: int


@dataclass
class GroupAggregate:
    """Mean ASSD over a named structure group -- both i and sigma averaged out."""

    group_name: str
    mean_assd: float
    n_structures: int


@dataclass
class AssmdResult:
    """Full ASSMD computation output.

    assmd: final scalar ASSMD.
    records: every per-(i, sigma, s) ASSD term.
    per_pc_structure: mean ASSD per (component, structure) -- sigma averaged out.
    per_structure: mean ASSD per structure -- (i, sigma) averaged out.
    group_records: mean ASSD per (component, sigma, group); empty when no groups.
    per_pc_group: mean ASSD per (component, group) -- sigma averaged out; empty
        when no groups.
    per_group: mean ASSD per group -- (i, sigma) averaged out; empty when no groups.
    diagnostics: matching info, warnings, timings, etc.
    """

    assmd: float
    records: list = field(default_factory=list)
    per_pc_structure: list = field(default_factory=list)
    per_structure: dict = field(default_factory=dict)
    group_records: list = field(default_factory=list)
    per_pc_group: list = field(default_factory=list)
    per_group: list = field(default_factory=list)
    diagnostics: dict = field(default_factory=dict)


@dataclass
class StructureGroup:
    """A named set of structures used for aggregation.

    structure_ids holds the resolved explicit membership; ``config`` builds this
    from tag filters or explicit lists at load time.
    """

    name: str
    structure_ids: list
    tag: Optional[str] = None


@dataclass
class Config:
    """Runtime configuration for the ASSMD pipeline.

    Grouped by concern; every output and timing switch defaults to a safe value
    so a bare ``Config()`` runs with rigid alignment off and JSON+Excel output.
    """

    # core loop
    n_components: int = 10  # M principal components
    sigmas: tuple = (-1.0, 1.0)

    # display labels (presentation only; None = derive from paths, else "SSM_a"/"SSM_b")
    ssm_a_label: Optional[str] = None
    ssm_b_label: Optional[str] = None

    # rigid registration (independent switches, both off by default)
    do_centering: bool = False
    do_icp: bool = False
    icp_backend: str = "auto"  # "auto" | "pytorch3d" | "trimesh" (ICP engine)
    icp_device: str = "cpu"  # "cpu" | "gpu" (pytorch3d ICP only)
    icp_max_iterations: int = 50

    # output switches
    out_json: bool = True
    out_excel: bool = True
    out_debug_meshes: bool = False
    output_dir: str = "output"
    command_out: bool = False
    command_out_path: Optional[str] = None

    # timing
    timing: bool = True  # phase-boundary timing
    timing_fine: bool = False  # per-(i, sigma) fine timing

    # SSM mode loading limits (None = no limit).
    # Truncating SSM_b can change component matching and results.
    ssm_a_max_modes: Optional[int] = None
    ssm_b_max_modes: Optional[int] = None

    # structure filtering
    exclude_structure_ids: tuple = ()

    # parallel workers (1 = sequential; N > 1 = ProcessPoolExecutor with N workers)
    n_workers: int = 1
