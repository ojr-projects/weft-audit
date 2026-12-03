"""WEFT-Audit Stage-1 Python Prototype (CP0b):
Sequential 4-Floor GLM Residual Decomposition (Gaussian, Bernoulli, NB),
Cluster-Sandwich Studentized Rademacher Wild Cluster Score Bootstrap,
Synchronized dd-loss / dd-resid, Sparse Residual Booster, & MDE_80% Power Certificates.
"""
from .glm_floors import (
    encode_seqs,
    composition_basis_12df,
    order1_design,
    make_quantile_strata,
    SequentialFloorModel,
    glm_residuals_weights,
)
from .cluster_test import (
    cluster_wild_bootstrap_order1,
    cluster_wild_bootstrap_order2,
    dd_loss_wild_bootstrap,
    dd_resid_wild_bootstrap,
    naive_iid_oracle_order1,
    homoscedastic_oracle_order2,
    naive_order2_no_reproj_oracle,
)
from .booster_and_power import (
    compute_mde_80,
    compute_power_certificate,
    nested_cv_sparse_booster,
)

__all__ = [
    "encode_seqs",
    "composition_basis_12df",
    "order1_design",
    "SequentialFloorModel",
    "glm_residuals_weights",
    "cluster_wild_bootstrap_order1",
    "cluster_wild_bootstrap_order2",
    "dd_loss_wild_bootstrap",
    "dd_resid_wild_bootstrap",
    "naive_iid_oracle_order1",
    "homoscedastic_oracle_order2",
    "compute_mde_80",
    "compute_power_certificate",
    "nested_cv_sparse_booster",
]
