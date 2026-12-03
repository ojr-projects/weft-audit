#!/usr/bin/env python3
"""Programmatic CP1-T1 Gate B & Control Summary Aggregator (AGENTS.md §2.6 — Zero Hard-Coded Numbers).

Reads ONLY committed DEV-only CP1-T1 JSON artifacts (VAL_DEV & VAULT_FINAL strictly sealed)
and emits results/cp1_t1_gate_b_summary.json with exact Gate B verdicts for all 3 Primary Gating
Habitats (#1, #2, #3), Control #5B, Secondary PRO-cap, and Steer 29 verification.
"""
import json
from pathlib import Path

ROOT = Path("/home/oliver/code/weft-audit")
RES = ROOT / "results"
OUT_JSON = RES / "cp1_t1_gate_b_summary.json"


def load_json(name: str) -> dict:
    p = RES / name
    if not p.exists():
        raise FileNotFoundError(f"Missing required CP1-T1 artifact: {p}")
    return json.loads(p.read_text())


def main():
    s29 = load_json("cp1_steer29_booster_null_oracle.json")
    h1 = load_json("cp1_habitat1_splicemap_dev.json")
    h1_ext = load_json("cp1_habitat1_sandbox_extended_diag.json")
    h2_v1 = load_json("cp1_habitat2_germline_dev.json")
    h2_v2 = load_json("cp1_habitat2_germline_dev_v2_muttype.json")
    h3 = load_json("cp1_habitat3_harpe_dev.json")
    c5b = load_json("cp1_control5b_basu_dev.json")

    h1_pass = bool(h1["HABITAT_1_GATE_B_PASS"])
    h2_pass = bool(h2_v2["gate_b_check"]["HABITAT_2_GATE_B_PASS"])
    h3_pass = bool(h3["HABITAT_3_GATE_B_PASS"])

    n_passed = int(h1_pass) + int(h2_pass) + int(h3_pass)
    if n_passed >= 2:
        verdict = "GO_TO_TIER2_AWS_PENDING_AUDIT1_AND_OJR"
    elif n_passed == 1:
        verdict = "NARROW_OR_PIVOT_HALT_AWS_CONSULT_OJR"
    else:
        verdict = "HARD_KILL"

    h1_5 = h1["views"]["5ss_donor"]
    h1_3 = h1["views"]["3ss_acceptor"]
    h3_p = h3["primary_harpe_dpr"]
    h3_pf = h3_p["puffin_card"]
    h3_pcn = h3_p["procapnet_fold3_card"]
    h3_dd = h3_p["paired_dd_ProCapNet_vs_Puffin"]
    h3_sec = h3["secondary_encode_k562_procap"]

    summary = {
        "checkpoint": "CP1-T1",
        "split_scope": "DEV_ONLY (CAL for Floors 0-2; VAL_DEV & VAULT_FINAL physically sealed)",
        "frozen_cluster_test_commit": "4ea8151",
        "steer_29_booster_null_oracle": {
            "STEER_29_PASS": bool(s29["STEER_29_PASS"]),
            "gaussian_infold_mean_dR2": s29["arms"]["gaussian_harpe_cal"]["infold_mean_delta"],
            "gaussian_leaky_oracle_mean_dR2": s29["arms"]["gaussian_harpe_cal"]["leaky_oracle_mean_delta"],
            "gaussian_paired_t": s29["arms"]["gaussian_harpe_cal"]["paired_t_leaky_minus_infold"],
            "nb_infold_mean_dLL": s29["arms"]["nb_procap_cal_chr10"]["infold_mean_delta"],
            "nb_leaky_oracle_mean_dLL": s29["arms"]["nb_procap_cal_chr10"]["leaky_oracle_mean_delta"],
            "nb_paired_t": s29["arms"]["nb_procap_cal_chr10"]["paired_t_leaky_minus_infold"],
        },
        "primary_gating_habitats": {
            "habitat_1_gtex_splicemap": {
                "GATE_B_PASS": h1_pass,
                "5ss_pangolin_r2_cal": h1_5["pangolin_card"]["r2_cal"]["eta0"],
                "5ss_pangolin_r2_dev": h1_5["pangolin_card"]["r2_dev"]["eta0"],
                "5ss_pangolin_f2_p": h1_5["pangolin_card"]["floor2_order1"]["p_min"],
                "5ss_pangolin_f3_p": h1_5["pangolin_card"]["floor3_order2_central21"]["p_min"],
                "5ss_pangolin_f3_n_flagged": h1_5["pangolin_card"]["floor3_order2_central21"]["n_flagged_fwer_005"],
                "5ss_pangolin_booster_dR2": h1_5["pangolin_card"]["nested_cv_booster"]["above_floor1b_f23_pool"]["delta"],
                "5ss_dd_loss_dR2_pg_minus_sa": h1_5["paired_dd_pangolin_vs_spliceai"]["dd_loss"]["delta_r2_pg_minus_sa"],
                "5ss_dd_resid_n_flagged": h1_5["paired_dd_pangolin_vs_spliceai"]["dd_resid_order1"]["n_flagged_fwer_005"],
                "3ss_pangolin_r2_cal": h1_3["pangolin_card"]["r2_cal"]["eta0"],
                "3ss_pangolin_r2_dev": h1_3["pangolin_card"]["r2_dev"]["eta0"],
                "3ss_pangolin_booster_dR2": h1_3["pangolin_card"]["nested_cv_booster"]["above_floor1b_f23_pool"]["delta"],
                "3ss_dd_loss_dR2_pg_minus_sa": h1_3["paired_dd_pangolin_vs_spliceai"]["dd_loss"]["delta_r2_pg_minus_sa"],
                "3ss_dd_resid_n_flagged": h1_3["paired_dd_pangolin_vs_spliceai"]["dd_resid_order1"]["n_flagged_fwer_005"],
                "sandbox_ext_201bp_pangolin_5ss_dR2": h1_ext["views"]["5ss_donor"]["pangolin"]["extended_201bp_booster_above_f1b"]["delta"],
                "sandbox_ext_201bp_pangolin_3ss_dR2": h1_ext["views"]["3ss_acceptor"]["pangolin"]["extended_201bp_booster_above_f1b"]["delta"],
                "failing_condition": "cond4_booster_delta_r2_ge_0005 (Pangolin locally saturated on +/-100 bp native GTEx sites; dd-audit strongly detects Pangolin > SpliceAI)",
            },
            "habitat_2_1000g_germline": {
                "GATE_B_PASS": h2_pass,
                "cal_floor0_dLL_bits_per_site": h2_v2["cal_floor0_delta_ll_vs_intercept_bits_per_site"],
                "dev_floor0_dLL_bits_per_site": h2_v1["delta_ll_bits_per_site"]["floor0_vs_intercept"],
                "f2_order1_block_local_p": h2_v1["floor2_order1_block_local"]["p_min"],
                "f2_order1_n_flagged": h2_v1["floor2_order1_block_local"]["n_flagged_fwer_005"],
                "f3_hoeffding_orth_p": h2_v2["floor3_hoeffding_order1_orth_block_local"]["p_min"],
                "f3_hoeffding_orth_n_flagged": h2_v2["floor3_hoeffding_order1_orth_block_local"]["n_flagged_fwer_005"],
                "v1_pooled_booster_dLL_bits_per_site": h2_v2["delta_ll_bits_per_site"]["v1_pooled_scalar_booster_above_f1b"],
                "v2_centered_6class_booster_dLL_bits_per_site": h2_v2["delta_ll_bits_per_site"]["v2_centered_6class_booster_above_f1b"],
                "v2_total_bits_gained_chr22": h2_v2["delta_ll_bits_per_site"]["v2_total_bits_gained_on_chr22"],
                "v2_floor1_share": h2_v2["floor1_share"],
                "roulette_v5_2_insample_ref_common_site_dLL": h2_v2["roulette_v5_2_insample_reference"].get("delta_ll_roulette_minus_baymer_f0_on_common_sites"),
                "gate_b_check": h2_v2["gate_b_check"],
            },
            "habitat_3_harpe_dpr": {
                "GATE_B_PASS": h3_pass,
                "puffin_r2_cal": h3_pf["r2_cal"]["eta0"],
                "puffin_r2_dev": h3_pf["r2_dev"]["eta0"],
                "puffin_f3_n_flagged_of_171": h3_pf["floor3_order2_all_171_pairs"]["n_flagged_fwer_005"],
                "puffin_pure_f3_epistasis_booster_dR2": h3_pf["nested_cv_booster"]["above_floor2_f3_only_pure_epistasis"]["delta"],
                "puffin_f23_booster_dR2": h3_pf["nested_cv_booster"]["above_floor1a_f23_pool"]["delta"],
                "puffin_floor1_share": h3_pf["nested_cv_booster"]["floor1_share"],
                "procapnet_r2_cal": h3_pcn["r2_cal"]["eta0"],
                "procapnet_r2_dev": h3_pcn["r2_dev"]["eta0"],
                "procapnet_f3_n_flagged_of_171": h3_pcn["floor3_order2_all_171_pairs"]["n_flagged_fwer_005"],
                "procapnet_pure_f3_epistasis_booster_dR2": h3_pcn["nested_cv_booster"]["above_floor2_f3_only_pure_epistasis"]["delta"],
                "dd_loss_dR2_pcn_minus_puffin": h3_dd["dd_loss"]["delta_r2_pcn_minus_puffin"],
                "dd_resid_o1_n_flagged": h3_dd["dd_resid_order1"]["n_flagged_fwer_005"],
                "dd_resid_o2_n_flagged": h3_dd["dd_resid_order2"]["n_flagged_fwer_005"],
                "dd_booster_above_better_single_dR2": h3_dd["nested_cv_dd_booster_above_better_single_model"]["delta"],
                "gate_b_check": h3_p["gate_b_check"],
            },
        },
        "non_gating_secondary_and_controls": {
            "secondary_encode_k562_procap_chr8": {
                "puffin_r2_dev": h3_sec["puffin"]["r2_dev_eta0"],
                "procapnet_fold3_r2_dev": h3_sec["procapnet_fold3_heldout_chr8"]["r2_dev_eta0"],
                "dd_loss_dR2_pcn_minus_puffin": h3_sec["paired_dd_loss_ProCapNet_vs_Puffin"]["delta_r2_pcn_minus_puffin"],
                "dd_loss_p_val": h3_sec["paired_dd_loss_ProCapNet_vs_Puffin"]["p_val"],
            },
            "control_5b_basu_loopseq_assay_bias": {
                "DNAcycP_r2_dev_C0": c5b["models"]["DNAcycP_on_C0"]["r2_dev"]["eta0"],
                "DNAcycP2_r2_dev_C0": c5b["models"]["DNAcycP2_on_C0"]["r2_dev"]["eta0"],
                "dd_resid_p_min": c5b["paired_dd_DNAcycP2_vs_DNAcycP"]["dd_resid_order1"]["p_min"],
                "dd_resid_n_flagged": c5b["paired_dd_DNAcycP2_vs_DNAcycP"]["dd_resid_order1"]["n_flagged_fwer_005"],
                "dd_resid_dominant_period_bp": c5b["paired_dd_DNAcycP2_vs_DNAcycP"]["dd_resid_order1"]["helical_10bp_spectrum"]["dominant_period_bp"],
                "dd_resid_k5_10bp_power_frac": c5b["paired_dd_DNAcycP2_vs_DNAcycP"]["dd_resid_order1"]["helical_10bp_spectrum"]["k5_10bp_power_frac"],
                "corr_P2_minus_P1_with_C26_minus_C31": c5b["paired_dd_DNAcycP2_vs_DNAcycP"]["dd_resid_order1"]["corr_pred_diff_with_C26_minus_C31"],
                "DNAcycP2_vs_C26_f2_n_flagged": c5b["models"]["DNAcycP2_on_raw_C26_tether_arm"]["floor2_order1"]["n_flagged_fwer_005"],
                "DNAcycP2_vs_C26_corr_resid0_tether": c5b["models"]["DNAcycP2_on_raw_C26_tether_arm"]["biotin_tether_residual_corr"]["corr_resid0_with_C26_minus_C31"],
            },
        },
        "n_primary_habitats_passed": n_passed,
        "TIER1_GATE_B_VERDICT": verdict,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
