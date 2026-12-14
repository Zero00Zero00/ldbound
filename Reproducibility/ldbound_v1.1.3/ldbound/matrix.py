"""KxK matrix allele-frequency Frechet bounds and Dykstra's Frechet-PSD projection (Higham 2002)."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple
import numpy as np


@dataclass(frozen=True)
class MatrixCheckResult:
    """Summary of KxK external LD feasibility and Dykstra Frechet-PSD projection."""
    n_variants: int
    n_pairs: int
    n_oob_pairs: int
    oob_fraction: float
    max_oob_violation: float
    min_eig_raw: float
    min_eig_proj: float
    proj_frobenius_shift: float
    converged: bool
    n_iter: int
    final_max_diag_error: float
    final_max_box_violation: float
    conditioning_shrink: float


def frechet_matrix_bounds(eaf: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return KxK matrices (L, U) of exact pairwise signed-correlation bounds [r_min, r_max]."""
    eaf = np.asarray(eaf, dtype=np.float64)
    if np.any((eaf <= 0.0) | (eaf >= 1.0)):
        raise ValueError("All allele frequencies must lie strictly in (0, 1).")
    p = eaf[:, None]
    q = eaf[None, :]
    den = np.sqrt(np.maximum(p * (1.0 - p) * q * (1.0 - q), 1e-15))
    L = (np.maximum(0.0, p + q - 1.0) - p * q) / den
    U = (np.minimum(p, q) - p * q) / den
    np.fill_diagonal(L, 1.0)
    np.fill_diagonal(U, 1.0)
    return np.clip(L, -1.0, 1.0), np.clip(U, -1.0, 1.0)


def frechet_psd_project(
    R_ref: np.ndarray,
    eaf: np.ndarray,
    eps: float = 1e-4,
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
):
    """Project onto the frequency box and PSD cone, then condition separately.

    In ldbound v1.1.2, defaults adapt to locus scale:
    - K < 100: tol=1e-7, max_iter=200 (exact parity with v1.1.1)
    - K >= 100: tol=1e-4, max_iter=500 (practical tolerance for dense LD blocks)
    Post-conditioning always enforces exact unit diagonal, zero box residual (<=1e-6),
    and minimum eigenvalue >= eps - 1e-6.
    """
    R0 = np.asarray(R_ref, dtype=np.float64)
    eaf = np.asarray(eaf, dtype=np.float64)
    if (R0.ndim != 2 or not R0.shape[0] or R0.shape[0] != R0.shape[1]
            or eaf.shape != (R0.shape[0],) or not np.isfinite(R0).all()
            or not np.isfinite(eaf).all() or not 0 <= eps < 1):
        raise ValueError("Invalid LD, EAF or projection parameters")
    K = R0.shape[0]
    if tol is None:
        tol = 1e-7 if K < 100 else 1e-4
    if max_iter is None:
        max_iter = 200 if K < 100 else 500
    if max_iter < 1 or not (0 < tol <= 1e-3):
        raise ValueError("max_iter must be >= 1 and tol must lie in (0, 1e-3]")

    R0 = (R0 + R0.T) / 2.0
    L, U = frechet_matrix_bounds(eaf)

    def box_violation(R):
        return np.maximum(0.0, np.maximum(L - R, R - U))

    initial = box_violation(R0)
    np.fill_diagonal(initial, 0.0)
    initial_min_eig = float(np.linalg.eigvalsh(R0)[0])
    n_pairs = K * (K - 1) // 2
    n_oob = int(np.count_nonzero(np.triu(initial > 1e-6, 1)))
    X = R0.copy()
    d_box, d_psd = np.zeros_like(X), np.zeros_like(X)
    for n_iter in range(1, max_iter + 1):
        prev = X
        proposal = X + d_box
        Y = np.clip(proposal, L, U)
        d_box = proposal - Y
        proposal = Y + d_psd
        vals, vecs = np.linalg.eigh(proposal)
        X = (vecs * np.maximum(vals, 0.0)) @ vecs.T
        X = (X + X.T) / 2.0
        d_psd = proposal - X
        if np.max(np.abs(X - prev)) <= tol and box_violation(X).max() <= tol:
            break
    else:
        raise RuntimeError(f"Fréchet–PSD projection failed to converge in {max_iter} iterations (tol={tol:g})")

    # Separate downstream eigenvalue conditioning and unit-diagonal renormalization
    if eps:
        vals, vecs = np.linalg.eigh(X)
        X = (vecs * np.maximum(vals, eps)) @ vecs.T
    d = np.sqrt(np.diag(X))
    X = X / np.outer(d, d)
    X = (X + X.T) / 2.0
    np.fill_diagonal(X, 1.0)
    conditioning_shrink = 0.0
    if eps:
        high, low = X > U, X < L
        shrink_high = float((1.0 - U[high] / X[high]).max()) if high.any() else 0.0
        shrink_low = float((1.0 - L[low] / X[low]).max()) if low.any() else 0.0
        conditioning_shrink = max(0.0, shrink_high, shrink_low)
        if conditioning_shrink > 0.0:
            X = (1.0 - conditioning_shrink) * X + conditioning_shrink * np.eye(K)
    minimum = float(np.linalg.eigvalsh(X)[0])
    diag_error = float(np.abs(np.diag(X) - 1.0).max())
    box_error = float(box_violation(X).max())
    res_tol = 1e-6
    if box_error > res_tol or diag_error > res_tol or minimum < -res_tol or (eps and minimum < eps - res_tol):
        raise RuntimeError(
            f"Final residual failed: diagonal={diag_error:g}, box={box_error:g}, eigenvalue={minimum:g}"
        )
    return X, MatrixCheckResult(
        K, n_pairs, n_oob, n_oob / n_pairs if n_pairs else 0.0,
        float(initial.max()), initial_min_eig, minimum,
        float(np.linalg.norm(X - R0, "fro")), True, n_iter,
        diag_error, box_error, conditioning_shrink,
    )
