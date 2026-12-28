#!/usr/bin/env python3
"""Verify derived official LHAPDF6 collaboration grid summary (CT18FC & NNPDF4.0)."""
import argparse
import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
SUMMARY_PATH = ROOT / "data" / "lhapdf_summary.json"
MODEL_PATH = ROOT / "data" / "charm_model_results.json"


def verify_summary(d: dict, cm: dict):
    assert d["schema"] == "pc3010-lhapdf-summary/1"
    xg = d["x_grid"]
    assert len(xg) == 20 and xg == sorted(xg) and 0 < xg[0] < xg[-1] < 1

    # 1. CT18FC checks (12 members)
    ct = d["CT18FC"]
    mems = ct["members"]
    assert len(mems) == 12
    for name, m in mems.items():
        s0 = m["scales"]["Q1p265_3FNS"]
        assert abs(s0["cm_m0"]) < 5e-3, f"CT18FC {name} sum-rule residual too large: {s0['cm_m0']}"
        assert s0["cp_m1"] >= 0.0
        assert len(s0["xcm"]) == 20
        assert len(s0["ratio_cm_cp"]) == 20
        if "BHPS3" in name:
            # Symmetric IC at Q0=1.265 GeV: c^- should be tiny/zero
            assert abs(s0["cm_m1"]) < 1e-5, f"{name} should be symmetric at Q0"
            assert abs(s0["cm_m2"]) < 1e-5, f"{name} should be symmetric at Q0"
        if "MBMC" in name or "MBME" in name:
            assert s0["cm_m1"] < 0.0, f"{name} must have negative <x>_{{c-}}"
            assert s0["cm_m2"] < 0.0, f"{name} must have negative <x^2>_{{c-}}"
            assert len(s0["zero_crossings"]) >= 1
            # High-x ratio should be negative at Q0
            assert s0["ratio_cm_cp"][-1] < -0.5

    # Compare CT18FC <x>_{c+}(Q0=1.265) against 2211.01387 SD Eq. (1) printed central values
    sd_eq1 = {
        "BHPS3_dchi0": 0.0048,
        "CT18X_BHPS3_dchi0": 0.0041,
        "MBMC_dchi0": 0.0057,
        "MBME_dchi0": 0.0061,
    }
    for k, target in sd_eq1.items():
        got = mems[k]["scales"]["Q1p265_3FNS"]["cp_m1"]
        assert abs(got - target) < 0.0005, f"CT18FC {k} cp_m1={got} vs SD Eq. (1) {target}"

    # Interpolation sanity check
    ic = ct["interpolation_check_MBMC_Q1p265"]
    assert ic["rel_diff"] < 5e-3, f"CT18FC bicubic vs bilinear diff too large: {ic['rel_diff']}"

    # Real-valence perturbative baseline matches negative sign & tiny magnitude
    pb = ct["pert_baseline_real_valence"]
    assert pb["m1_1p65"] < 0 and pb["m2_1p65"] < 0
    assert pb["m1_100"] < 0 and pb["m2_100"] < 0
    assert abs(pb["m1_1p65"]) < 1e-4 and abs(pb["m2_1p65"]) < 1e-4
    assert abs(pb["m1_100"]) < 5e-4 and abs(pb["m2_100"]) < 1e-4

    # 2. NNPDF4.0 checks (6 sets)
    nn = d["NNPDF40"]["sets"]
    assert len(nn) == 6
    expected_reps = {
        "NNPDF40_nnlo_as_01180_charmasy": 100,
        "NNPDF40_nnlo_as_01180_charmasy_EMC": 100,
        "NNPDF40_nnlo_as_01180_charmasy_LHCbZD": 84,
        "NNPDF40_nnlo_as_01180_charmasy_mc_1p38": 100,
        "NNPDF40_nnlo_as_01180_charmasy_mc_1p64": 100,
        "NNPDF40_nnlo_as_01180": 100,
    }
    for sname, nrep in expected_reps.items():
        s = nn[sname]
        assert s["n_replicas"] == nrep
        for qlabel, qd in s["scales"].items():
            for mk in ("cp_m1", "cp_m2", "cm_m0", "cm_m1", "cm_m2"):
                st = qd[mk]
                assert st["lo68"] <= st["median"] <= st["hi68"], f"Quantile order broken in {sname}/{qlabel}/{mk}"
                assert st["std"] >= 0.0
                assert 0.0 <= st["p_pos"] <= 1.0
                half = 0.5 * (st["hi68"] - st["lo68"])
                if half > 1e-18:
                    assert abs(st["pull_med_68"] - st["median"] / half) < 1e-4
            # Check grid pulls consistent
            for xi in range(20):
                assert qd["xcm_lo68"][xi] <= qd["xcm_med"][xi] <= qd["xcm_hi68"][xi]

    # Symmetric baseline c^- at Q=1.65 must be essentially zero
    sym_165 = nn["NNPDF40_nnlo_as_01180"]["scales"]["Q1p65"]
    assert abs(sym_165["cm_m1"]["median"]) < 1e-6
    assert abs(sym_165["cm_m2"]["median"]) < 1e-6

    # Default charmasy has positive median <x>_{c-} and <x^2>_{c-} at Q=1.65 GeV
    def_165 = nn["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q1p65"]
    assert def_165["cm_m1"]["median"] > 0.0
    assert def_165["cm_m2"]["median"] > 0.0
    assert abs(def_165["cm_m0"]["median"]) < 5e-3

    # 3. Cross-determination z-scores internally exact
    cdt = d["cross_determination_tension"]

    def zc(a, sa, b, sb):
        return (a - b) / math.sqrt(sa * sa + sb * sb)

    assert abs(cdt["z_NNPDF1p65_vs_MBMC_d10_m1"] - zc(
        cdt["nn_charmasy_Q1p65_m1_med"], cdt["nn_charmasy_Q1p65_m1_sig68"],
        cdt["ct_mbmc_Q1p265_m1_best"], cdt["ct_mbmc_m1_d10_span"])) < 1e-4
    assert abs(cdt["z_NNPDF1p65_vs_MBMC_d30_m2"] - zc(
        cdt["nn_charmasy_Q1p65_m2_med"], cdt["nn_charmasy_Q1p65_m2_sig68"],
        cdt["ct_mbmc_Q1p265_m2_best"], cdt["ct_mbmc_m2_d30_span"])) < 1e-4

    # Cross-check perturbative baseline order-of-magnitude and negative Pns2S sign against standalone C++17 model
    assert cm["pns2s_tilde_mellin"]["N2"] < 0.0 and cm["pns2s_tilde_mellin"]["N3"] < 0.0
    ct_model_100 = [s for s in cm["perturbative_charm_baseline"]["valence_models"]["CT18_proxy"]["scales"] if abs(s["Q_gev"] - 100.0) < 1e-6][0]
    ratio_m1 = pb["m1_100"] / ct_model_100["m1"]
    assert 0.3 < ratio_m1 < 3.0, f"Real-valence vs proxy perturbative baseline mismatch: {ratio_m1}"

    return {
        "n_ct_members": len(mems),
        "n_nn_sets": len(nn),
        "ct_mbmc_m1": cdt["ct_mbmc_Q1p265_m1_best"],
        "ct_mbmc_m2": cdt["ct_mbmc_Q1p265_m2_best"],
        "nn_165_m1": cdt["nn_charmasy_Q1p65_m1_med"],
        "nn_165_m2": cdt["nn_charmasy_Q1p65_m2_med"],
        "z_m1_d10": cdt["z_NNPDF1p65_vs_MBMC_d10_m1"],
        "z_m2_d30": cdt["z_NNPDF1p65_vs_MBMC_d30_m2"],
        "pert_100_m1": pb["m1_100"],
        "pert_100_m2": pb["m2_100"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    assert SUMMARY_PATH.is_file(), f"Missing {SUMMARY_PATH}"
    assert MODEL_PATH.is_file(), f"Missing {MODEL_PATH}"
    d = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    cm = json.loads(MODEL_PATH.read_text(encoding="utf-8"))
    res = verify_summary(d, cm)
    mode = "live_dir_present" if os.environ.get("PC3010_LHAPDF_DIR") else "summary_verified"
    print(
        f"LHAPDF_AUDIT_OK mode={mode} ct_members={res['n_ct_members']} nn_sets={res['n_nn_sets']} "
        f"mbmc_m2={res['ct_mbmc_m2']:.3e} nn165_m2={res['nn_165_m2']:.3e} "
        f"z_m1_d10={res['z_m1_d10']:.2f} z_m2_d30={res['z_m2_d30']:.2f} "
        f"pert100_m2={res['pert_100_m2']:.3e}"
    )


if __name__ == "__main__":
    main()
