"""Tier-1 GLM families (Gaussian+SE, Bernoulli, NB) and Sequential Floors 0 -> 1A -> 1B -> 2.
All nuisance parameters are fitted strictly on CAL and frozen before evaluating DEV.
"""
from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.special import expit, logit
from sklearn.isotonic import IsotonicRegression

_LUT = np.full(256, -1, dtype=np.int8)
_LUT[ord("A")] = 0
_LUT[ord("C")] = 1
_LUT[ord("G")] = 2
_LUT[ord("T")] = 3
_LUT[ord("a")] = 0
_LUT[ord("c")] = 1
_LUT[ord("g")] = 2
_LUT[ord("t")] = 3


def encode_seqs(seqs) -> np.ndarray:
    """Encode N equal-length ACGT strings into (N, L) int8 array (A=0, C=1, G=2, T=3)."""
    if isinstance(seqs, np.ndarray) and seqs.dtype == np.int8 and seqs.ndim == 2:
        return seqs
    n = len(seqs)
    if n == 0:
        return np.empty((0, 0), dtype=np.int8)
    L = len(seqs[0])
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, L)
    return _LUT[raw]


def _raw_composition_4(X_int: np.ndarray) -> np.ndarray:
    """Compute [GC%, G-count, AT%, distinct 3-mer count] for (N, L) int8 sequences."""
    N, L = X_int.shape
    is_g = (X_int == 2)
    is_c = (X_int == 1)
    gc_frac = (is_g | is_c).mean(axis=1)
    g_cnt = is_g.sum(axis=1).astype(np.float64) / max(L, 1)
    at_frac = ((X_int == 0) | (X_int == 3)).mean(axis=1)
    if L >= 3:
        codes = (X_int[:, :-2].astype(np.int16) << 4) | (X_int[:, 1:-1].astype(np.int16) << 2) | X_int[:, 2:].astype(np.int16)
        # Count distinct 3-mers per sequence via 64-bit bitmask
        bits = np.bitwise_or.reduce(np.uint64(1) << codes.astype(np.uint64), axis=1)
        # Fast vectorized popcount using uint8 LUT
        pop8 = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)
        bview = bits.view(np.uint8).reshape(N, 8)
        dist3 = pop8[bview].sum(axis=1).astype(np.float64) / min(64.0, float(L - 2))
    else:
        dist3 = np.zeros(N, dtype=np.float64)
    return np.column_stack([gc_frac, g_cnt, at_frac, dist3])


def composition_basis_12df(X_int: np.ndarray, stats=None):
    """Degree-3 polynomial basis in 4 composition features (12 df), standardized on CAL."""
    raw4 = _raw_composition_4(X_int)
    if stats is None:
        mu = raw4.mean(axis=0)
        sd = np.maximum(raw4.std(axis=0), 1e-6)
        stats = (mu, sd)
    else:
        mu, sd = stats
    z = (raw4 - mu) / sd
    cols = [z, z ** 2, z ** 3]
    B = np.hstack(cols)
    return B, stats


def order1_design(X_int: np.ndarray) -> np.ndarray:
    """(N, 3*L) float64 order-1 indicator matrix for bases (A=0, C=1, G=2) vs T=3."""
    N, L = X_int.shape
    out = np.zeros((N, 3 * L), dtype=np.float64)
    for b in range(3):
        out[:, b::3] = (X_int == b)
    return out


def glm_link_inv(eta: np.ndarray, family: str) -> np.ndarray:
    if family == "gaussian":
        return eta.astype(np.float64, copy=False)
    if family == "bernoulli":
        return np.clip(expit(np.clip(eta, -13.8, 13.8)), 1e-6, 1.0 - 1e-6)
    if family == "nb":
        return np.exp(np.clip(eta, -10.0, 12.0))
    raise ValueError(f"Unsupported Tier-1 family: {family}")


def glm_residuals_weights(
    y: np.ndarray,
    eta: np.ndarray,
    family: str,
    sigma2: float = 1.0,
    alpha_nb: float = 0.0,
    se: Optional[np.ndarray] = None,
):
    """Return canonical score residual u_i and Fisher weight w_i satisfying Var(u_i) = w_i under model."""
    y = np.asarray(y, dtype=np.float64)
    mu = glm_link_inv(eta, family)
    if family == "gaussian":
        tau = np.full(len(y), max(sigma2, 1e-8), dtype=np.float64)
        if se is not None:
            tau = tau + np.asarray(se, dtype=np.float64) ** 2
        u = (y - mu) / tau
        w = 1.0 / tau
    elif family == "bernoulli":
        u = y - mu
        w = mu * (1.0 - mu)
    elif family == "nb":
        tau = 1.0 + max(alpha_nb, 0.0) * mu
        u = (y - mu) / tau
        w = mu / tau
    else:
        raise ValueError(f"Unsupported family: {family}")
    return mu, u, w


def _fit_ridge_glm_offset(
    X: np.ndarray,
    y: np.ndarray,
    offset: np.ndarray,
    family: str,
    ridge: float = 10.0,
    sigma2: float = 1.0,
    alpha_nb: float = 0.0,
    se: Optional[np.ndarray] = None,
    max_iter: int = 12,
):
    """Fit ridge-penalized GLM with frozen offset and unpenalized intercept via damped IRLS."""
    N, P = X.shape
    Xd = np.column_stack([np.ones(N, dtype=np.float64), X])
    pen = np.zeros(P + 1, dtype=np.float64)
    pen[1:] = ridge
    beta = np.zeros(P + 1, dtype=np.float64)
    for _ in range(max_iter):
        eta = offset + Xd @ beta
        _, u, w = glm_residuals_weights(y, eta, family, sigma2=sigma2, alpha_nb=alpha_nb, se=se)
        # Fisher scoring step: (X^T W X + diag(pen)) delta = X^T u - pen * beta
        XtW = Xd.T * w
        H = XtW @ Xd
        H[np.arange(P + 1), np.arange(P + 1)] += pen + 1e-8
        grad = Xd.T @ u - pen * beta
        step = np.linalg.solve(H, grad)
        beta += step
        if float(np.max(np.abs(step))) < 1e-6:
            break
    return beta


def make_quantile_strata(f_raw: np.ndarray, n_bins: int = 10) -> np.ndarray:
    """Partition predictions f_raw into up to n_bins quantile strata (or exact discrete levels if <= n_bins)."""
    f_raw = np.asarray(f_raw, dtype=np.float64)
    uniq = np.unique(f_raw)
    if len(uniq) <= max(n_bins, 16):
        _, inv = np.unique(f_raw, return_inverse=True)
        return inv.astype(np.int32)
    edges = np.unique(np.quantile(f_raw, np.linspace(0.0, 1.0, n_bins + 1)[1:-1]))
    return np.digitize(f_raw, edges).astype(np.int32)


def _select_ridge_cv(X, y, offset, family, sigma2, alpha_nb, se, min_n_eff_ratio=0.02, blocks: Optional[np.ndarray] = None):
    """Choose ridge penalty via fast 3-fold block-grouped CV on CAL while enforcing p_eff / N_cal < 0.02."""
    N, P = X.shape
    if P == 0:
        return 1.0
    # Fast Gram eigenvalues (50x faster than full SVD of N x P!)
    s2 = np.maximum(np.linalg.eigvalsh(X.T @ X), 0.0)
    grid = [1.0, 10.0, 50.0, 200.0, 1000.0, 5000.0]
    valid_grid = [lam for lam in grid if float(np.sum(s2 / (s2 + lam))) <= max(1.0, min_n_eff_ratio * N)]
    if not valid_grid:
        valid_grid = [max(5000.0, float(s2.max()) * 5.0)]
    if len(valid_grid) == 1 or N < 60:
        return valid_grid[0]
    if blocks is not None:
        _, inv_b = np.unique(blocks, return_inverse=True)
        n_b = int(inv_b.max()) + 1
        if n_b >= 3:
            folds = (np.arange(n_b) % 3)[inv_b]
        else:
            folds = np.arange(N) % 3
    else:
        folds = np.arange(N) % 3
    best_lam, best_loss = valid_grid[0], float("inf")
    for lam in valid_grid:
        loss = 0.0
        for f in range(3):
            tr = folds != f
            va = ~tr
            se_tr = se[tr] if se is not None else None
            beta = _fit_ridge_glm_offset(X[tr], y[tr], offset[tr], family, lam, sigma2, alpha_nb, se_tr, max_iter=8)
            eta_va = offset[va] + beta[0] + X[va] @ beta[1:]
            mu_va = glm_link_inv(eta_va, family)
            if family == "gaussian":
                loss += float(np.sum((y[va] - mu_va) ** 2))
            elif family == "bernoulli":
                loss -= float(np.sum(y[va] * np.log(mu_va) + (1.0 - y[va]) * np.log(1.0 - mu_va)))
            else:
                # NB deviance proxy
                inv_a = 1.0 / max(alpha_nb, 1e-4)
                loss += float(np.sum(
                    (y[va] + inv_a) * np.log((mu_va + inv_a) / np.maximum(y[va] + inv_a, 1e-8))
                    - y[va] * np.log(np.maximum(mu_va, 1e-8) / np.maximum(y[va], 1e-8))
                ))
        if loss < best_loss:
            best_loss = loss
            best_lam = lam
    return best_lam


@dataclass
class SequentialFloorModel:
    """Sequential orthogonalized decomposition Floors 0 -> 1A -> 1B -> 2 fitted strictly on CAL."""
    family: str = "gaussian"
    enable_floor0: bool = True
    enable_floor1a: bool = True
    enable_floor1b: bool = True
    enable_floor2: bool = True
    iso_: Optional[IsotonicRegression] = None
    sigma2_: float = 1.0
    alpha_nb_: float = 0.0
    comp_stats_: Optional[tuple] = None
    reg_stats_: Optional[tuple] = None
    beta_1a_: Optional[np.ndarray] = None
    beta_1b_: Optional[np.ndarray] = None
    beta_2_: Optional[np.ndarray] = None
    ridge_2_: float = 10.0

    def _eta0(self, f_raw: np.ndarray) -> np.ndarray:
        f_raw = np.asarray(f_raw, dtype=np.float64)
        if not self.enable_floor0 or self.iso_ is None:
            return f_raw.copy()
        mu0 = self.iso_.predict(f_raw)
        if self.family == "gaussian":
            return mu0
        if self.family == "bernoulli":
            return logit(np.clip(mu0, 1e-5, 1.0 - 1e-5))
        if self.family == "nb":
            return np.log(np.maximum(mu0, 1e-4))
        raise ValueError(self.family)

    def fit(
        self,
        f_raw_cal: np.ndarray,
        y_cal: np.ndarray,
        X_int_cal: np.ndarray,
        z_reg_cal: Optional[np.ndarray] = None,
        se_cal: Optional[np.ndarray] = None,
        fixed_alpha_nb: Optional[float] = None,
        blocks_cal: Optional[np.ndarray] = None,
    ):
        f_raw_cal = np.asarray(f_raw_cal, dtype=np.float64)
        y_cal = np.asarray(y_cal, dtype=np.float64)
        # Floor 0: monotone PAVA recalibration on CAL
        if self.enable_floor0:
            iso = IsotonicRegression(out_of_bounds="clip")
            iso.fit(f_raw_cal, y_cal)
            self.iso_ = iso
        eta0 = self._eta0(f_raw_cal)
        mu0 = glm_link_inv(eta0, self.family)

        # Dispersion estimation on CAL
        if self.family == "gaussian":
            res0 = y_cal - mu0
            var_res = float(np.var(res0, ddof=1))
            if se_cal is not None:
                self.sigma2_ = max(1e-6, var_res - float(np.mean(np.asarray(se_cal, dtype=np.float64) ** 2)))
            else:
                self.sigma2_ = max(1e-6, var_res)
        elif self.family == "nb":
            if fixed_alpha_nb is not None:
                self.alpha_nb_ = float(max(0.0, fixed_alpha_nb))
            else:
                num = float(np.sum((y_cal - mu0) ** 2 - mu0))
                den = float(np.sum(mu0 ** 2))
                self.alpha_nb_ = max(0.0, num / max(den, 1e-8))

        # Floor 1A: 12-df window composition cubic
        eta1a = eta0
        if self.enable_floor1a:
            C_cal, self.comp_stats_ = composition_basis_12df(X_int_cal)
            lam1a = _select_ridge_cv(C_cal, y_cal, eta0, self.family, self.sigma2_, self.alpha_nb_, se_cal, min_n_eff_ratio=0.02, blocks=blocks_cal)
            self.beta_1a_ = _fit_ridge_glm_offset(C_cal, y_cal, eta0, self.family, lam1a, self.sigma2_, self.alpha_nb_, se_cal)
            eta1a = eta0 + self.beta_1a_[0] + C_cal @ self.beta_1a_[1:]

        # Floor 1B: Regional genomic covariates (optional)
        eta1b = eta1a
        if self.enable_floor1b and z_reg_cal is not None and z_reg_cal.shape[1] > 0:
            z_reg_cal = np.asarray(z_reg_cal, dtype=np.float64)
            mu_r = z_reg_cal.mean(axis=0)
            sd_r = np.maximum(z_reg_cal.std(axis=0), 1e-6)
            self.reg_stats_ = (mu_r, sd_r)
            Zr = (z_reg_cal - mu_r) / sd_r
            lam1b = _select_ridge_cv(Zr, y_cal, eta1a, self.family, self.sigma2_, self.alpha_nb_, se_cal, min_n_eff_ratio=0.02, blocks=blocks_cal)
            self.beta_1b_ = _fit_ridge_glm_offset(Zr, y_cal, eta1a, self.family, lam1b, self.sigma2_, self.alpha_nb_, se_cal)
            eta1b = eta1a + self.beta_1b_[0] + Zr @ self.beta_1b_[1:]

        # Floor 2: Link-additive 3L-df local sequence main effects
        if self.enable_floor2:
            X1 = order1_design(X_int_cal)
            self.ridge_2_ = _select_ridge_cv(X1, y_cal, eta1b, self.family, self.sigma2_, self.alpha_nb_, se_cal, min_n_eff_ratio=0.02, blocks=blocks_cal)
            self.beta_2_ = _fit_ridge_glm_offset(X1, y_cal, eta1b, self.family, self.ridge_2_, self.sigma2_, self.alpha_nb_, se_cal)
        return self

    def predict_floors(self, f_raw: np.ndarray, X_int: np.ndarray, z_reg: Optional[np.ndarray] = None) -> dict:
        eta0 = self._eta0(f_raw)
        eta1a = eta0
        if self.enable_floor1a and self.beta_1a_ is not None:
            C, _ = composition_basis_12df(X_int, stats=self.comp_stats_)
            eta1a = eta0 + self.beta_1a_[0] + C @ self.beta_1a_[1:]
        eta1b = eta1a
        if self.enable_floor1b and self.beta_1b_ is not None and z_reg is not None:
            mu_r, sd_r = self.reg_stats_
            Zr = (np.asarray(z_reg, dtype=np.float64) - mu_r) / sd_r
            eta1b = eta1a + self.beta_1b_[0] + Zr @ self.beta_1b_[1:]
        eta2 = eta1b
        if self.enable_floor2 and self.beta_2_ is not None:
            X1 = order1_design(X_int)
            eta2 = eta1b + self.beta_2_[0] + X1 @ self.beta_2_[1:]
        return {"eta0": eta0, "eta1a": eta1a, "eta1b": eta1b, "eta2": eta2}
