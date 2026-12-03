"""Post-residualization MDE_80% Power Certificate & Nested-CV Sparse Residual Booster."""
import math
from typing import Optional

import numpy as np
from scipy.stats import chi2, ncf, ncx2

from .glm_floors import _fit_ridge_glm_offset, glm_link_inv


def solve_ncp_80(df: int, crit: float, n_blocks: Optional[int] = None) -> float:
    """Solve for 80%-power non-centrality parameter (exact finite-C Hotelling ncf when n_blocks > df)."""
    use_f = n_blocks is not None and n_blocks > df
    def _power(lam: float) -> float:
        if use_f:
            return float(ncf.sf(crit / df, df, n_blocks - df, lam))
        return float(ncx2.sf(crit, df, lam))

    lo, hi = 0.0, max(50.0, crit * 3.0)
    while _power(hi) < 0.80:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _power(mid) < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_mde_80(
    w_eff_cell: float,
    df: int,
    n_cells: int,
    crit_override: Optional[float] = None,
    alpha: float = 0.05,
    n_blocks: Optional[int] = None,
) -> dict:
    """Analytical MDE_80% (FOUR_FLOOR_SPEC.md §5) for a cell of df degrees of freedom across M cells."""
    if crit_override is not None:
        crit = float(crit_override)
    else:
        alpha_eff = 1.0 - (1.0 - alpha) ** (1.0 / max(n_cells, 1))
        crit = float(chi2.isf(alpha_eff, df))
    lam80 = solve_ncp_80(df, crit, n_blocks=n_blocks)
    mde_beta = math.sqrt(lam80 / max(w_eff_cell, 1e-12))
    return {"df": df, "n_cells": n_cells, "crit_95": round(crit, 4), "ncp_80": round(lam80, 4), "mde_80_beta": round(mde_beta, 5)}


def nested_cv_sparse_booster(
    X_flagged: np.ndarray,
    y: np.ndarray,
    eta_base: np.ndarray,
    blocks: np.ndarray,
    family: str = "gaussian",
    n_folds: int = 5,
    ridge: float = 50.0,
    sigma2: float = 1.0,
    alpha_nb: float = 0.0,
    se: Optional[np.ndarray] = None,
) -> dict:
    """Block-grouped K-fold CV Sparse Residual Booster fitted on FWER-flagged features."""
    y = np.asarray(y, dtype=np.float64)
    eta_base = np.asarray(eta_base, dtype=np.float64)
    uniq_b, inv_b = np.unique(blocks, return_inverse=True)
    fold_of_block = np.arange(len(uniq_b)) % n_folds
    folds = fold_of_block[inv_b]
    eta_oof = eta_base.copy()
    if X_flagged.shape[1] > 0:
        for f in range(n_folds):
            tr = folds != f
            va = ~tr
            if not np.any(va) or not np.any(tr):
                continue
            se_tr = se[tr] if se is not None else None
            beta = _fit_ridge_glm_offset(X_flagged[tr], y[tr], eta_base[tr], family, ridge=ridge, sigma2=sigma2, alpha_nb=alpha_nb, se=se_tr)
            eta_oof[va] = eta_base[va] + beta[0] + X_flagged[va] @ beta[1:]
    mu_base = glm_link_inv(eta_base, family)
    mu_oof = glm_link_inv(eta_oof, family)
    if family == "gaussian":
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2_base = 1.0 - float(np.sum((y - mu_base) ** 2)) / max(ss_tot, 1e-12)
        r2_oof = 1.0 - float(np.sum((y - mu_oof) ** 2)) / max(ss_tot, 1e-12)
        return {"metric": "delta_R2", "base": round(r2_base, 6), "boosted": round(r2_oof, 6), "delta": round(r2_oof - r2_base, 6)}
    if family == "bernoulli":
        ll_base = float(np.mean(y * np.log2(mu_base) + (1.0 - y) * np.log2(1.0 - mu_base)))
        ll_oof = float(np.mean(y * np.log2(mu_oof) + (1.0 - y) * np.log2(1.0 - mu_oof)))
        return {"metric": "delta_LL_bits", "base": round(ll_base, 6), "boosted": round(ll_oof, 6), "delta": round(ll_oof - ll_base, 6)}
    # NB log-likelihood proxy (mean deviance reduction)
    dev_base = float(np.mean((y - mu_base) ** 2 / np.maximum(mu_base * (1.0 + alpha_nb * mu_base), 1e-8)))
    dev_oof = float(np.mean((y - mu_oof) ** 2 / np.maximum(mu_oof * (1.0 + alpha_nb * mu_oof), 1e-8)))
    return {"metric": "delta_pearson_dev", "base": round(dev_base, 6), "boosted": round(dev_oof, 6), "delta": round(dev_base - dev_oof, 6)}
