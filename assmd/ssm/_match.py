"""Principal component matching between two SSMs.

Greedy inner-product matching: for each mode i in SSM_a (0..M-1), pick the
unused mode in SSM_b with the highest |correlation|.  Sign ambiguity is
resolved by recording the sign of the raw correlation so the caller can flip
the eigenvector direction before generating mode shapes.

"""

import numpy as np

from assmd.datatypes import SSM, MatchResult

_DEGEN_THRESHOLD = 1e-3
# Relative cost of the cheapest alternative below which an assignment is called
# ambiguous, i.e. decided by rounding rather than by the data.
_MARGIN_THRESHOLD = 0.01


def _build_corr_matrix(eigvecs_a: np.ndarray, eigvecs_b: np.ndarray, Ka: int, Kb: int) -> np.ndarray:
    """Signed correlation matrix C[i,j] = (v_a_i . v_b_j) / (||v_a_i|| ||v_b_j||)."""
    va = eigvecs_a[:, :Ka]  # (D, Ka)
    vb = eigvecs_b[:, :Kb]  # (D, Kb)
    norms_a = np.linalg.norm(va, axis=0)  # (Ka,)
    norms_b = np.linalg.norm(vb, axis=0)  # (Kb,)
    # Avoid division by zero
    norms_a = np.where(norms_a == 0.0, 1.0, norms_a)
    norms_b = np.where(norms_b == 0.0, 1.0, norms_b)
    C = (va.T @ vb) / np.outer(norms_a, norms_b)  # (Ka, Kb)
    return C


def _greedy_match(C: np.ndarray, Ka: int, Kb: int, M: int):
    """One-pass greedy: fix a in order 0..M-1, pick best unused b."""
    n = min(M, Ka, Kb)
    perm = np.empty(n, dtype=int)
    signs = np.empty(n, dtype=float)
    correlations = np.empty(n, dtype=float)
    used_b = set()
    for i in range(n):
        row = np.abs(C[i, :Kb])
        # mask used columns
        for j in used_b:
            row[j] = -1.0
        j_best = int(np.argmax(row))
        c = C[i, j_best]
        perm[i] = j_best
        signs[i] = -1.0 if c < 0.0 else 1.0
        correlations[i] = c
        used_b.add(j_best)
    return perm, signs, correlations


def _degen_warnings(eigvals: np.ndarray, M: int, label: str) -> list:
    msgs = []
    K = len(eigvals)
    for i in range(min(M, K - 1)):
        lam_i = eigvals[i]
        lam_next = eigvals[i + 1]
        denom = max(abs(lam_i), 1e-12)
        if abs(lam_i - lam_next) / denom < _DEGEN_THRESHOLD:
            msgs.append(
                f"{label} mode {i}: near-degenerate eigenvalues "
                f"(lambda{i}={lam_i:.4e}, lambda{i+1}={lam_next:.4e})"
            )
    return msgs


def _greedy_margin_warnings(C: np.ndarray, perm: np.ndarray) -> list:
    """Flag assignments where the greedy choice is nearly tied with the runner-up.

    Greedy takes the best column left by *earlier* rows, so the contest is
    scored only against columns still free at each step.  Columns an earlier
    row already took were never on offer; columns a later row takes were on
    offer and lost.  Both are wrong to score against.
    """
    msgs = []
    taken: set = set()
    for i in range(len(perm)):
        row = np.abs(C[i]).copy()
        for j in taken:
            row[j] = -1.0
        taken.add(int(perm[i]))
        order = np.argsort(row)[::-1]
        if len(order) < 2 or row[order[1]] < 0.0:
            continue
        j1, j2 = int(order[0]), int(order[1])
        top1, top2 = row[j1], row[j2]
        if top1 < 1e-12:
            msgs.append(
                f"row {i}: every column still free has |C| ~0 (max {top1:.4e}); "
                f"assigned col {int(perm[i])} carries no correspondence"
            )
            continue
        margin = (top1 - top2) / top1
        if margin < _MARGIN_THRESHOLD:
            msgs.append(
                f"row {i}: among the columns still free, |C| top-2 are nearly tied "
                f"(col {j1}={top1:.4f}, col {j2}={top2:.4f}, relative margin "
                f"{margin:.4f} < {_MARGIN_THRESHOLD}); the pairing may be arbitrary"
            )
    return msgs


def match_components(
    ssm_a: SSM,
    ssm_b: SSM,
    M: int,
) -> MatchResult:
    """Match principal components of ssm_b to ssm_a using greedy inner-product matching.

    For each mode i in ssm_a (in order 0..M-1), picks the unused mode in ssm_b
    whose absolute correlation is largest.  Sign ambiguity is resolved so that
    the matched correlation is always non-negative from the caller's perspective.

    Parameters
    ----------
    ssm_a:
        Reference SSM (fixed).
    ssm_b:
        SSM to reorder (moving).
    M:
        Number of modes to match.  The effective count is
        ``min(M, ssm_a.n_modes, ssm_b.n_modes)``.

    Returns
    -------
    MatchResult
        perm[i]  -- index into ssm_b's modes that matches ssm_a's mode i.
        signs[i] -- sign (+1/-1) to apply to ssm_b's matched eigenvector.
        correlations[i] -- signed raw correlation at the matched pair.
        warnings -- near-degenerate eigenvalue and margin messages.
    """
    Ka = ssm_a.n_modes
    Kb = ssm_b.n_modes
    C = _build_corr_matrix(ssm_a.eigvecs, ssm_b.eigvecs, Ka, Kb)

    perm, signs, correlations = _greedy_match(C, Ka, Kb, M)

    # Degeneracy warnings for both SSMs
    warns: list = []
    warns += _degen_warnings(ssm_a.eigvals, M, "ssm_a")
    warns += _degen_warnings(ssm_b.eigvals, M, "ssm_b")

    warns += _greedy_margin_warnings(C, perm)

    return MatchResult(
        perm=perm,
        signs=signs,
        correlations=correlations,
        warnings=warns,
    )
