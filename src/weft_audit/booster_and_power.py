"""Post-residualization MDE_80% Power Certificate & True Nested-CV Sparse Residual Booster."""
import math
from typing import Callable, Optional

import numpy as np
from scipy.special import gammaln
from scipy.stats import chi2, ncf, ncx2

from .glm_floors import _fit_ridge_glm_offset, _select_ridge_cv, composition_basis_12df, glm_link_inv, glm_residuals_weights, order1_design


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
    c_eff: Optional[float] = None,
) -> dict:
    """Analytical MDE_80% (FOUR_FLOOR_SPEC.md §5) for a cell of df degrees of freedom across M cells.
    When blocks have unequal sizes (Kish effective block count c_eff < n_blocks), accounts for the
    exact uncentered-sandwich H1 attenuation factor 1 - lam80 * (1/c_eff - 1/n_blocks) of the
    sign-flip-invariant Hotelling statistic T = (C-D)*q/(C-q).
    """
    if crit_override is not None:
        crit = float(crit_override)
    else:
        alpha_eff = 1.0 - (1.0 - alpha) ** (1.0 / max(n_cells, 1))
        crit = float(chi2.isf(alpha_eff, df))
    c_df = int(round(c_eff)) if (c_eff is not None and c_eff > df + 2) else n_blocks
    lam80 = solve_ncp_80(df, crit, n_blocks=c_df)
    lam_req = lam80
    if n_blocks is not None and c_eff is not None and 0 < c_eff < n_blocks:
        excess = (1.0 / float(c_eff)) - (1.0 / float(n_blocks))
        lam_req = lam80 / max(1.0 - lam80 * excess, 0.25)
    mde_beta = math.sqrt(lam_req / max(w_eff_cell, 1e-12))
    return {
        "df": df,
        "n_cells": n_cells,
        "crit_95": round(crit, 4),
        "ncp_80": round(lam_req, 4),
        "mde_80_beta": round(mde_beta, 5),
    }


def compute_power_certificate(
    X_int: np.ndarray,
    resid: np.ndarray,
    blocks: np.ndarray,
    mode: str = "order1",
    crit_95: Optional[float] = None,
    n_cells: Optional[int] = None,
    block_local_center: bool = False,
    target_indicator: Optional[np.ndarray] = None,
) -> dict:
    """Committed Check-8 Power-Certificate Recipe (Steer 30 item 5).
    Projects a representative cell indicator orthogonal to the exact nuisance space
    ([1, C_12df] for order1; [1, order1, C_12df] for order2), computes empirical block DEFF
    and Kish effective cluster count c_eff, and returns MDE_80% in both raw residual units
    and standardized residual SD units (mde_80_std = mde_80_beta / sd_resid).
    """
    X_int = np.asarray(X_int, dtype=np.int8)
    resid = np.asarray(resid, dtype=np.float64)
    N, L = X_int.shape
    _, inv_b = np.unique(blocks, return_inverse=True)
    C = int(inv_b.max()) + 1
    var_r = max(float(np.var(resid, ddof=1)), 1e-12)
    sd_r = math.sqrt(var_r)

    if target_indicator is None:
        if mode == "order1":
            pos = L // 2
            ind = (X_int[:, pos] == 0).astype(np.float64)
        else:
            p1, p2 = max(0, L // 2 - 2), min(L - 1, L // 2 + 2)
            ind = ((X_int[:, p1] == 0) & (X_int[:, p2] == 2)).astype(np.float64)
    else:
        ind = np.asarray(target_indicator, dtype=np.float64)

    if mode == "order1":
        if block_local_center:
            bm = np.bincount(inv_b, weights=ind, minlength=C) / np.maximum(np.bincount(inv_b, minlength=C), 1)
            ind_o = ind - bm[inv_b]
        else:
            Z_1a = np.column_stack([np.ones(N), composition_basis_12df(X_int)[0]])
            Q_1a, _ = np.linalg.qr(Z_1a, mode="reduced")
            ind_o = ind - Q_1a @ (Q_1a.T @ ind)
        df = 3
        m_cells = L if n_cells is None else int(n_cells)
    else:
        Z_n = np.column_stack([np.ones(N), order1_design(X_int), composition_basis_12df(X_int)[0]])
        ind_loc = ind
        if block_local_center:
            bm = np.bincount(inv_b, weights=ind, minlength=C) / np.maximum(np.bincount(inv_b, minlength=C), 1)
            ind_loc = ind - bm[inv_b]
        Q_n, _ = np.linalg.qr(Z_n, mode="reduced")
        ind_o = ind_loc - Q_n @ (Q_n.T @ ind_loc)
        df = 9
        m_cells = (L * (L - 1)) // 2 if n_cells is None else int(n_cells)

    sc = ind_o * ((resid - resid.mean()) / var_r)
    v_iid = float(np.sum(sc ** 2))
    bs = np.bincount(inv_b, weights=sc, minlength=C)
    deff_emp = max(float(np.sum(bs ** 2)) / max(v_iid, 1e-12), 1.0)

    mc = np.bincount(inv_b, minlength=C).astype(np.float64)
    c_eff = float((mc.sum() ** 2) / max(float(np.sum(mc ** 2)), 1.0))
    n_eff = float(N / deff_emp)
    w_eff_cell = float(np.sum(ind_o ** 2)) / (var_r * deff_emp)
    mde = compute_mde_80(
        w_eff_cell, df=df, n_cells=m_cells, crit_override=crit_95, n_blocks=C, c_eff=c_eff
    )
    mde["n_sites"] = N
    mde["n_blocks"] = C
    mde["c_eff"] = round(c_eff, 2)
    mde["empirical_block_deff"] = round(deff_emp, 4)
    mde["n_eff"] = round(n_eff, 1)
    mde["mde_80_std"] = round(mde["mde_80_beta"] / sd_r, 5)
    return mde


def _nb_loglik_bits(y: np.ndarray, mu: np.ndarray, alpha_nb: float) -> float:
    """Exact Negative Binomial mean log-likelihood in bits/site (base-2)."""
    r = 1.0 / max(alpha_nb, 1e-6)
    mu_c = np.maximum(mu, 1e-8)
    y_c = np.maximum(y, 0.0)
    ll_nat = (
        gammaln(y_c + r)
        - gammaln(r)
        - gammaln(y_c + 1.0)
        + r * np.log(r / (r + mu_c))
        + y_c * np.log(mu_c / (r + mu_c))
    )
    return float(np.mean(ll_nat) / math.log(2.0))


def _default_infold_cluster_screen(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    eta_tr: np.ndarray,
    blocks_tr: np.ndarray,
    family: str,
    sigma2: float,
    alpha_nb: float,
    se_tr: Optional[np.ndarray],
    alpha_screen: float = 0.05,
) -> np.ndarray:
    """Block-clustered Wald score screen fitted STRICTLY inside a CV training fold (zero leakage!)."""
    P = X_tr.shape[1]
    if P == 0:
        return np.zeros(0, dtype=np.bool_)
    _, u, w = glm_residuals_weights(y_tr, eta_tr, family, sigma2=sigma2, alpha_nb=alpha_nb, se=se_tr)
    u_c = u - (np.sum(u) / max(float(np.sum(w)), 1e-12)) * w
    _, inv_b = np.unique(blocks_tr, return_inverse=True)
    C = int(inv_b.max()) + 1
    # Vectorized per-block feature score aggregation (C, P)
    G = np.zeros((C, P), dtype=np.float64)
    Xw_mean = (w @ X_tr) / max(float(np.sum(w)), 1e-12)
    X_c = X_tr - Xw_mean[None, :]
    np.add.at(G, inv_b, X_c * u_c[:, None])
    g_sum = G.sum(axis=0)
    v_cl = np.sum(G ** 2, axis=0) * (C / max(C - 1, 1))
    z2 = (g_sum ** 2) / np.maximum(v_cl, 1e-12)
    p_bonf = np.minimum(1.0, P * chi2.sf(z2, 1))
    return p_bonf <= alpha_screen


def nested_cv_sparse_booster(
    X_cand: np.ndarray,
    y: np.ndarray,
    eta_base: np.ndarray,
    blocks: np.ndarray,
    family: str = "gaussian",
    n_folds: int = 5,
    ridge: Optional[float] = None,
    sigma2: float = 1.0,
    alpha_nb: float = 0.0,
    se: Optional[np.ndarray] = None,
    alpha_screen: float = 0.05,
    selector_fn: Optional[Callable] = None,
) -> dict:
    """True Block-Grouped Nested-CV Sparse Residual Booster (Steer 26).
    Feature selection AND ridge tuning run STRICTLY inside each outer training fold (zero selection leakage!).
    Returns Gate B's exact metric: delta_R2 (gaussian) or delta_LL_bits (bernoulli, nb).
    """
    y = np.asarray(y, dtype=np.float64)
    eta_base = np.asarray(eta_base, dtype=np.float64)
    X_cand = np.asarray(X_cand, dtype=np.float64)
    uniq_b, inv_b = np.unique(blocks, return_inverse=True)
    # Steer 29: Assign folds to CONTIGUOUS runs of sorted blocks (not alternating neighbors!) so
    # multi-block spatial dependence (e.g. Habitat #1 2-5 Mb) cannot leak across adjacent fold boundaries!
    n_b = len(uniq_b)
    fold_of_block = np.minimum((np.arange(n_b) * n_folds) // max(n_b, 1), n_folds - 1)
    folds = fold_of_block[inv_b]
    eta_oof = eta_base.copy()
    n_selected_per_fold = []

    for f in range(n_folds):
        tr = folds != f
        va = ~tr
        if not np.any(va) or not np.any(tr):
            continue
        se_tr = se[tr] if se is not None else None
        if selector_fn is not None:
            sel_mask = np.asarray(selector_fn(X_cand[tr], y[tr], eta_base[tr], blocks[tr]), dtype=np.bool_)
        else:
            sel_mask = _default_infold_cluster_screen(
                X_cand[tr], y[tr], eta_base[tr], blocks[tr], family, sigma2, alpha_nb, se_tr, alpha_screen=alpha_screen
            )
        k_sel = int(np.sum(sel_mask))
        n_selected_per_fold.append(k_sel)
        if k_sel == 0:
            continue
        X_tr_sel = X_cand[tr][:, sel_mask]
        X_va_sel = X_cand[va][:, sel_mask]
        lam = (
            float(ridge)
            if ridge is not None
            else _select_ridge_cv(X_tr_sel, y[tr], eta_base[tr], family, sigma2, alpha_nb, se_tr, blocks=blocks[tr])
        )
        beta = _fit_ridge_glm_offset(X_tr_sel, y[tr], eta_base[tr], family, ridge=lam, sigma2=sigma2, alpha_nb=alpha_nb, se=se_tr)
        eta_oof[va] = eta_base[va] + beta[0] + X_va_sel @ beta[1:]

    mu_base = glm_link_inv(eta_base, family)
    mu_oof = glm_link_inv(eta_oof, family)
    if family == "gaussian":
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2_base = 1.0 - float(np.sum((y - mu_base) ** 2)) / max(ss_tot, 1e-12)
        r2_oof = 1.0 - float(np.sum((y - mu_oof) ** 2)) / max(ss_tot, 1e-12)
        return {
            "metric": "delta_R2",
            "base": round(r2_base, 6),
            "boosted": round(r2_oof, 6),
            "delta": round(r2_oof - r2_base, 6),
            "n_selected_per_fold": n_selected_per_fold,
        }
    if family == "bernoulli":
        ll_base = float(np.mean(y * np.log2(mu_base) + (1.0 - y) * np.log2(1.0 - mu_base)))
        ll_oof = float(np.mean(y * np.log2(mu_oof) + (1.0 - y) * np.log2(1.0 - mu_oof)))
        return {
            "metric": "delta_LL_bits",
            "base": round(ll_base, 6),
            "boosted": round(ll_oof, 6),
            "delta": round(ll_oof - ll_base, 6),
            "n_selected_per_fold": n_selected_per_fold,
        }
    # Exact Negative Binomial log-likelihood in bits/site (Steer 26)
    ll_base = _nb_loglik_bits(y, mu_base, alpha_nb)
    ll_oof = _nb_loglik_bits(y, mu_oof, alpha_nb)
    return {
        "metric": "delta_LL_bits",
        "base": round(ll_base, 6),
        "boosted": round(ll_oof, 6),
        "delta": round(ll_oof - ll_base, 6),
        "n_selected_per_fold": n_selected_per_fold,
    }
