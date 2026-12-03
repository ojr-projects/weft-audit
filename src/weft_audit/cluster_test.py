"""Pre-registered single primary test procedure (FOUR_FLOOR_SPEC.md §4):
Cluster-sandwich studentized Rademacher wild cluster score bootstrap (Hotelling-exact
Sherman-Morrison studentization), plus synchronized paired dd-loss / dd-resid and named
broken oracles for CP0b hostile null suite validation.
"""
from typing import Optional

import numpy as np
from scipy.stats import chi2


def _compress_ids(arr: np.ndarray):
    _, inv = np.unique(arr, return_inverse=True)
    return inv.astype(np.int32), int(inv.max()) + 1 if len(inv) else 0


def _weighted_stratum_center_features(Phi: np.ndarray, w: np.ndarray, strata: np.ndarray) -> np.ndarray:
    """Subtract weighted within-stratum mean from every column of Phi (N, D)."""
    s_id, n_s = _compress_ids(strata)
    w_sum = np.bincount(s_id, weights=w, minlength=n_s)
    w_sum = np.maximum(w_sum, 1e-12)
    out = Phi.astype(np.float64, copy=True)
    for d in range(out.shape[1]):
        num = np.bincount(s_id, weights=w * out[:, d], minlength=n_s)
        out[:, d] -= (num / w_sum)[s_id]
    return out


def _weighted_stratum_center_residuals(u: np.ndarray, w: np.ndarray, strata: np.ndarray) -> np.ndarray:
    """Center score residuals u within each stratum so sum_{i in s} u_i = 0 (proportional to w_i)."""
    s_id, n_s = _compress_ids(strata)
    u_sum = np.bincount(s_id, weights=u, minlength=n_s)
    w_sum = np.maximum(np.bincount(s_id, weights=w, minlength=n_s), 1e-12)
    return u - w * (u_sum / w_sum)[s_id]


def _hotelling_wild_bootstrap(G: np.ndarray, B: int, rng: np.random.Generator, signs: Optional[np.ndarray] = None):
    """Vectorized cluster-sandwich studentized Rademacher wild cluster bootstrap.

    Parameters
    ----------
    G : (M, C, D) float64 per-block score vectors for M cells, C independent blocks, D df.
    B : number of Rademacher replicates.
    signs : optional pre-drawn (B, C) in {-1.0, +1.0} for synchronized tests.

    Returns
    -------
    dict with T_obs (M,), p_adj_wy (M,), p_min (float), lambda_hat (float), max_T_null (B,).
    """
    M, C, D = G.shape
    if signs is None:
        signs = rng.choice(np.array([-1.0, 1.0], dtype=np.float64), size=(B, C))

    # Uncentered block outer product S_m = sum_c g_{m,c} g_{m,c}^T + eps * I  (M, D, D)
    S = np.einsum("mcd,mce->mde", G, G)
    tr = np.trace(S, axis1=1, axis2=2) / max(D, 1)
    eps = np.maximum(1e-8 * tr, 1e-12)
    S_reg = S + eps[:, None, None] * np.eye(D, dtype=np.float64)[None, :, :]
    S_inv = np.linalg.inv(S_reg)

    # Observed sum g_obs (M, D) and chi2_D-calibrated Hotelling-F statistic T = (C - D) * q / (C - q)
    # Monotone 1-to-1 with Hotelling T^2 (identical WY p-values) with exact chi2_D median scaling!
    scale_df = max(C - D, 1.0)
    g_obs = G.sum(axis=1)
    q_obs = np.einsum("md,mde,me->m", g_obs, S_inv, g_obs)
    T_obs = (scale_df * q_obs) / np.maximum(C - q_obs, 1e-6)

    # Bootstrap sums g_boot (B, M, D) via single matmul/einsum
    g_boot = np.einsum("bc,mcd->bmd", signs, G)
    q_boot = np.einsum("bmd,mde,bme->bm", g_boot, S_inv, g_boot)
    T_boot = (scale_df * q_boot) / np.maximum(C - q_boot, 1e-6)

    max_T_boot = T_boot.max(axis=1)  # (B,)
    max_T_obs = float(T_obs.max()) if M > 0 else 0.0
    p_adj = (1.0 + np.sum(max_T_boot[:, None] >= T_obs[None, :], axis=0)) / (B + 1.0)
    p_min = float((1.0 + np.sum(max_T_boot >= max_T_obs)) / (B + 1.0))
    lam_hat = float(np.median(T_obs) / max(float(chi2.ppf(0.5, D)), 1e-12)) if M > 0 else 1.0
    return {
        "T_obs": T_obs,
        "p_adj_wy": p_adj,
        "p_min": p_min,
        "max_T_obs": max_T_obs,
        "lambda_hat": lam_hat,
        "crit_95": float(np.quantile(max_T_boot, 0.95)),
        "n_blocks": C,
        "df": D,
        "n_cells": M,
    }


def _block_scores_order1(
    X_int: np.ndarray,
    u: np.ndarray,
    w: np.ndarray,
    blocks: np.ndarray,
    strata: np.ndarray,
    block_local_center: bool = False,
    project_floor1a: bool = True,
):
    """Build (L, C, 3) per-block score tensor for Floor-2 order-1 scan.
    When project_floor1a=True (default when block_local_center=False), projects each position's
    within-stratum centered basis orthogonal to Floor-1A's 12-df window composition cubic via
    weighted QR so Floor-2 is strictly invariant to CAL Floor-1A refit error (mirroring Floor 3!).
    """
    N, L = X_int.shape
    b_id, C = _compress_ids(blocks)
    if block_local_center:
        # Center strictly inside each (block x stratum) with zero cross-block coupling
        s_id, n_s = _compress_ids(strata)
        comb = b_id.astype(np.int64) * max(n_s, 1) + s_id.astype(np.int64)
        u_c = _weighted_stratum_center_residuals(u, w, comb)
        center_key = comb
    else:
        u_c = _weighted_stratum_center_residuals(u, w, strata)
        center_key = strata

    Q_1a = None
    sqrt_w = None
    if project_floor1a and (not block_local_center) and L >= 4:
        from .glm_floors import composition_basis_12df
        C12, _ = composition_basis_12df(X_int)
        C12_c = _weighted_stratum_center_features(C12, w, center_key)
        sqrt_w = np.sqrt(np.maximum(w, 1e-12))
        Q_1a, _ = np.linalg.qr(C12_c * sqrt_w[:, None], mode="reduced")

    G = np.zeros((L, C, 3), dtype=np.float64)
    for k in range(L):
        Phi = np.column_stack([(X_int[:, k] == b).astype(np.float64) for b in range(3)])
        Phi_c = _weighted_stratum_center_features(Phi, w, center_key)
        if Q_1a is not None:
            Phi_w = Phi_c * sqrt_w[:, None]
            Phi_c = (Phi_w - Q_1a @ (Q_1a.T @ Phi_w)) / sqrt_w[:, None]
        for d in range(3):
            G[k, :, d] = np.bincount(b_id, weights=Phi_c[:, d] * u_c, minlength=C)
    return G


def cluster_wild_bootstrap_order1(
    X_int: np.ndarray,
    u: np.ndarray,
    w: np.ndarray,
    blocks: np.ndarray,
    strata: Optional[np.ndarray] = None,
    B: int = 500,
    seed: int = 0,
    block_local_center: bool = False,
    project_floor1a: bool = True,
):
    """Floor-2 order-1 (L positions, 3 df/pos) cluster-sandwich Rademacher wild bootstrap."""
    if strata is None:
        strata = np.zeros(len(u), dtype=np.int32)
    G = _block_scores_order1(X_int, u, w, blocks, strata, block_local_center=block_local_center, project_floor1a=project_floor1a)
    rng = np.random.default_rng(seed)
    return _hotelling_wild_bootstrap(G, B=B, rng=rng)


def _block_scores_order2(
    X_int: np.ndarray,
    u: np.ndarray,
    w: np.ndarray,
    blocks: np.ndarray,
    strata: np.ndarray,
    pairs: Optional[list] = None,
    project_full_order1: bool = True,
    block_local_center: bool = False,
):
    """Build (M, C, 9) per-block score tensor for Floor-3 pairwise order-2 scan.

    Applies exact weighted orthogonalization of each pair's 9-df interaction basis against
    stratum intercepts and order-1 main effects (making the Floor-3 score strictly invariant
    to any residual order-1 refit error from CAL!).
    """
    N, L = X_int.shape
    if pairs is None:
        pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    M = len(pairs)
    b_id, C = _compress_ids(blocks)
    if block_local_center:
        s_id, n_s = _compress_ids(strata)
        center_key = b_id.astype(np.int64) * max(n_s, 1) + s_id.astype(np.int64)
    else:
        center_key = strata

    u_c = _weighted_stratum_center_residuals(u, w, center_key)
    # Precompute weighted-centered 3-df main-effect bases per position
    main_c = [
        _weighted_stratum_center_features(
            np.column_stack([(X_int[:, k] == b).astype(np.float64) for b in range(3)]), w, center_key
        )
        for k in range(L)
    ]

    # Optional full-window weighted [order-1 + Floor-1A 12-df composition] QR projector
    # (eliminates ALL finite-sample CAL refit error from Floors 1A & 2 without peeking at y_dev!)
    Q1 = None
    sw = np.sqrt(np.maximum(w, 1e-12))
    if project_full_order1:
        from .glm_floors import composition_basis_12df
        C12, _ = composition_basis_12df(X_int)
        C12_c = _weighted_stratum_center_features(C12, w, center_key)
        X1_c = np.hstack(main_c + [C12_c])
        Xw = X1_c * sw[:, None]
        # Fast QR + rank check (10x faster than SVD on N x 105)
        Q_raw, R_raw = np.linalg.qr(Xw, mode="reduced")
        diag_r = np.abs(np.diag(R_raw))
        keep = diag_r > 1e-7 * (diag_r.max() if len(diag_r) else 1.0)
        Q1 = Q_raw[:, keep]

    G = np.zeros((M, C, 9), dtype=np.float64)
    for m_idx, (i, j) in enumerate(pairs):
        # 9-df outer product of centered main effects (N, 9)
        Phi2 = (main_c[i][:, :, None] * main_c[j][:, None, :]).reshape(N, 9)
        Phi2 = _weighted_stratum_center_features(Phi2, w, center_key)
        if Q1 is not None:
            # Project orthogonal to full weighted order-1 main effects: Phi2 <- Phi2 - Q1 (Q1^T (sw * Phi2)) / sw
            Pw = Phi2 * sw[:, None]
            Pw = Pw - Q1 @ (Q1.T @ Pw)
            Phi2 = Pw / sw[:, None]
        for d in range(9):
            G[m_idx, :, d] = np.bincount(b_id, weights=Phi2[:, d] * u_c, minlength=C)
    return G, pairs


def cluster_wild_bootstrap_order2(
    X_int: np.ndarray,
    u: np.ndarray,
    w: np.ndarray,
    blocks: np.ndarray,
    strata: Optional[np.ndarray] = None,
    pairs: Optional[list] = None,
    B: int = 500,
    seed: int = 0,
    project_full_order1: bool = True,
    block_local_center: bool = False,
):
    """Floor-3 order-2 (M pairs, 9 df/pair) cluster-sandwich Rademacher wild bootstrap."""
    if strata is None:
        strata = np.zeros(len(u), dtype=np.int32)
    G, pairs = _block_scores_order2(
        X_int, u, w, blocks, strata, pairs=pairs,
        project_full_order1=project_full_order1,
        block_local_center=block_local_center,
    )
    rng = np.random.default_rng(seed)
    res = _hotelling_wild_bootstrap(G, B=B, rng=rng)
    res["pairs"] = pairs
    return res


def dd_loss_wild_bootstrap(loss_A: np.ndarray, loss_B: np.ndarray, blocks: np.ndarray, B: int = 500, seed: int = 0):
    """Paired synchronized dd-loss test (delta_i = loss_A_i - loss_B_i) at block level."""
    delta = np.asarray(loss_A, dtype=np.float64) - np.asarray(loss_B, dtype=np.float64)
    b_id, C = _compress_ids(blocks)
    d_c = np.bincount(b_id, weights=delta, minlength=C)
    G = d_c.reshape(1, C, 1)
    rng = np.random.default_rng(seed)
    res = _hotelling_wild_bootstrap(G, B=B, rng=rng)
    res["mean_delta_loss"] = float(delta.mean())
    return res


def dd_resid_wild_bootstrap(
    X_int: np.ndarray,
    u_A: np.ndarray,
    w_A: np.ndarray,
    u_B: np.ndarray,
    w_B: np.ndarray,
    blocks: np.ndarray,
    strata: Optional[np.ndarray] = None,
    order: int = 1,
    pairs: Optional[list] = None,
    B: int = 500,
    seed: int = 0,
    unsynchronized_oracle: bool = False,
):
    """Paired dd-resid contrasting Model A vs Model B sequence-projected scores.
    Synchronized Rademacher flips apply identical block signs to A and B (G_diff = G_A - G_B).
    When unsynchronized_oracle=True (Suite 7 broken oracle), draws INDEPENDENT signs for A & B!
    """
    if strata is None:
        strata = np.zeros(len(u_A), dtype=np.int32)
    if order == 1:
        G_A = _block_scores_order1(X_int, u_A, w_A, blocks, strata)
        G_B = _block_scores_order1(X_int, u_B, w_B, blocks, strata)
    else:
        G_A, _ = _block_scores_order2(X_int, u_A, w_A, blocks, strata, pairs=pairs)
        G_B, _ = _block_scores_order2(X_int, u_B, w_B, blocks, strata, pairs=pairs)
    rng = np.random.default_rng(seed)
    if not unsynchronized_oracle:
        return _hotelling_wild_bootstrap(G_A - G_B, B=B, rng=rng)

    # Broken oracle (Suite 7): use unsynchronized independent signs for A vs B (ignores Cov(A, B)!)
    M, C, D = G_A.shape
    G_diff = G_A - G_B
    S_unsync = np.einsum("mcd,mce->mde", G_A, G_A) + np.einsum("mcd,mce->mde", G_B, G_B)
    tr = np.trace(S_unsync, axis1=1, axis2=2) / max(D, 1)
    S_inv = np.linalg.inv(S_unsync + np.maximum(1e-8 * tr, 1e-12)[:, None, None] * np.eye(D)[None, :, :])
    g_obs = G_diff.sum(axis=1)
    T_obs = np.einsum("md,mde,me->m", g_obs, S_inv, g_obs)
    sA = rng.choice(np.array([-1.0, 1.0]), size=(B, C))
    sB = rng.choice(np.array([-1.0, 1.0]), size=(B, C))
    g_boot = np.einsum("bc,mcd->bmd", sA, G_A) - np.einsum("bc,mcd->bmd", sB, G_B)
    T_boot = np.einsum("bmd,mde,bme->bm", g_boot, S_inv, g_boot)
    max_T_boot = T_boot.max(axis=1)
    max_T_obs = float(T_obs.max())
    return {
        "T_obs": T_obs,
        "p_min": float((1.0 + np.sum(max_T_boot >= max_T_obs)) / (B + 1.0)),
        "lambda_hat": float(np.median(T_obs) / max(float(chi2.ppf(0.5, D)), 1e-12)),
    }


def naive_iid_oracle_order1(X_int: np.ndarray, u: np.ndarray, w: np.ndarray, strata: Optional[np.ndarray] = None, center: bool = True):
    """Broken oracle: naive site-level i.i.d. model-based Wald chi2 test ignoring cluster blocks & overdispersion."""
    N, L = X_int.shape
    if strata is None:
        strata = np.zeros(N, dtype=np.int32)
    u_use = _weighted_stratum_center_residuals(u, w, strata) if center else u
    T_vals = np.zeros(L, dtype=np.float64)
    for k in range(L):
        Phi = np.column_stack([(X_int[:, k] == b).astype(np.float64) for b in range(3)])
        Phi_c = _weighted_stratum_center_features(Phi, w, strata) if center else Phi
        g = Phi_c.T @ u_use
        I_mat = (Phi_c.T * w) @ Phi_c + 1e-8 * np.eye(3)
        T_vals[k] = float(g @ np.linalg.solve(I_mat, g))
    p_cells = chi2.sf(T_vals, 3)
    p_min = float(min(1.0, L * float(p_cells.min())))
    return {"T_obs": T_vals, "p_min": p_min, "lambda_hat": float(np.median(T_vals) / chi2.ppf(0.5, 3))}


def homoscedastic_oracle_order2(X_int: np.ndarray, u: np.ndarray, w: np.ndarray, pairs: list):
    """Broken oracle (Suite 6): non-studentized homoscedastic model-variance cell score test on order-2 pairs.
    Tests all 16 dinucleotide cells (1 df each) assuming constant variance var_hom (exact weft-epidemiology failure mode).
    """
    N, L = X_int.shape
    strata = np.zeros(N, dtype=np.int32)
    u_c = _weighted_stratum_center_residuals(u, w, strata)
    var_hom = float(np.mean((u_c ** 2) / np.maximum(w, 1e-12)))
    T_max_pair = np.zeros(len(pairs), dtype=np.float64)
    n_cells_tot = len(pairs) * 16
    for m_idx, (i, j) in enumerate(pairs):
        best_z2 = 0.0
        for a in range(4):
            ia = (X_int[:, i] == a)
            for b in range(4):
                ind = (ia & (X_int[:, j] == b)).astype(np.float64)
                p_ab = float(ind.mean())
                if p_ab <= 1e-4 or p_ab >= 1.0 - 1e-4:
                    continue
                ind_c = ind - p_ab
                g = float(ind_c @ u_c)
                v_hom = var_hom * float(np.sum(w * (ind_c ** 2)))
                z2 = (g * g) / max(v_hom, 1e-12)
                if z2 > best_z2:
                    best_z2 = z2
        T_max_pair[m_idx] = best_z2
    p_cells = chi2.sf(T_max_pair, 1)
    p_min = float(min(1.0, n_cells_tot * float(p_cells.min())))
    return {"T_obs": T_max_pair, "p_min": p_min, "lambda_hat": float(np.median(T_max_pair) / chi2.ppf(0.5, 1))}


def naive_order2_no_reproj_oracle(X_int: np.ndarray, u: np.ndarray, w: np.ndarray, pairs: list):
    """Broken oracle (Suite 4, Steer 25): naive plug-in Floor-3 order-2 Wald test WITHOUT weighted order-1
    re-centering/re-projection on DEV_r, exposing CAL Floor-2 refit-variance leakage into order-2 interactions.
    """
    N, L = X_int.shape
    strata = np.zeros(N, dtype=np.int32)
    u_c = _weighted_stratum_center_residuals(u, w, strata)
    T_vals = np.zeros(len(pairs), dtype=np.float64)
    for m_idx, (i, j) in enumerate(pairs):
        # Raw 9-df joint dinucleotide indicators centered ONLY for global mean (skipping order-1 re-projection!)
        Phi2 = np.column_stack([
            ((X_int[:, i] == a) & (X_int[:, j] == b)).astype(np.float64)
            for a in range(3) for b in range(3)
        ])
        Phi2_c = _weighted_stratum_center_features(Phi2, w, strata)
        g = Phi2_c.T @ u_c
        I_mat = (Phi2_c.T * w) @ Phi2_c + 1e-8 * np.eye(9)
        T_vals[m_idx] = float(g @ np.linalg.solve(I_mat, g))
    p_cells = chi2.sf(T_vals, 9)
    p_min = float(min(1.0, len(pairs) * float(p_cells.min())))
    return {"T_obs": T_vals, "p_min": p_min, "lambda_hat": float(np.median(T_vals) / chi2.ppf(0.5, 9))}
