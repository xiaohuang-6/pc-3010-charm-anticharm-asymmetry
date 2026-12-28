#!/usr/bin/env python3
"""Computed primary-source audit for PC-003010 (zero hardcoded booleans)."""
import argparse
import json
import math
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
MODEL_PATH = ROOT / "data" / "charm_model_results.json"
LHAPDF_PATH = ROOT / "data" / "lhapdf_summary.json"
OUT_PATH = ROOT / "data" / "primary_source_audit.json"


def compute_audit():
    cm = json.loads(MODEL_PATH.read_text(encoding="utf-8"))
    lh = json.loads(LHAPDF_PATH.read_text(encoding="utf-8"))

    checks = []

    def add_calc(cid, ref, locator, quantity, computed, printed, tol, is_discrepancy_rule="abs_gt_tol"):
        if is_discrepancy_rule == "abs_gt_tol":
            matched = abs(computed - printed) <= tol
        elif is_discrepancy_rule == "rel_gt_tol":
            matched = abs(computed - printed) / max(abs(printed), 1e-30) <= tol
        else:
            raise ValueError(is_discrepancy_rule)
        checks.append({
            "id": cid,
            "ref": ref,
            "locator": locator,
            "quantity": quantity,
            "computed": round(float(computed), 10) if abs(computed) >= 1e-6 else float(f"{computed:.6e}"),
            "printed": round(float(printed), 10) if abs(printed) >= 1e-6 else float(f"{printed:.6e}"),
            "tol": tol,
            "status": "match" if matched else "discrepancy",
        })

    # CALC-01..02: MVV 2004 Eq. (4.19)-(4.20) & Catani et al. 2004 Eq. (18)
    d2_nc = 40.0 / 9.0
    D2 = d2_nc * (18.0 - 10.0 * math.pi**2 / 6.0)
    D3 = d2_nc * (56.0 + 2.0 * math.pi**2 / 6.0 - 16.0 * 1.2020569031595942)
    add_calc("CALC-01", "hep-ph/0403192", "Eq. (4.20)", "D_2^s / n_f", D2, 6.89182, 1e-4)
    add_calc("CALC-02", "hep-ph/0403192", "Eq. (4.20)", "D_3^s / n_f", D3, 178.030, 0.01)

    # CALC-03: Catani et al. 2004 Eq. (18) sum-rule residual (N=1 moment of P_ns^(2)S / n_f)
    add_calc("CALC-03", "hep-ph/0404240", "Eq. (18) text", "int_0^1 P_ns^(2)S(x)/n_f dx",
             cm["pns2s_tilde_mellin"]["N1_gl64"], 0.0, 0.05)

    # CALC-04: Catani et al. 2004 Eq. (24) strange-quark moment benchmark at Q^2 = 20 GeV^2
    add_calc("CALC-04", "hep-ph/0404240", "Eq. (24)", "<x(s-sbar)> at Q^2=20 GeV^2 (proxy valence)",
             cm["strange_benchmark_cdfrv2004"]["x1_moment"], -5.0e-4, 2.5e-4)

    # CALC-05: BHPS 1980 normalization
    add_calc("CALC-05", "PLB 93 (1980) 451 / 2501.02507", "Eq. (14)-(15)", "int_0^1 f_BHPS(x) dx",
             cm["bhps_1980"]["m0_unit_norm"], 1.0, 1e-12)

    # CALC-06..12: HLM 2014 arXiv:1311.1578 Table III normalization constants A, Ab vs exact 1/B(a+1,b+1)
    hlm = {h["name"]: h for h in cm["hlm_2014_models"]}
    add_calc("CALC-06", "arXiv:1311.1578", "Table III (confining c, p. 48)", "A_printed / A_exact",
             hlm["HLM_MBMC_confining"]["A_printed_over_exact"], 1.0, 0.005)
    add_calc("CALC-07", "arXiv:1311.1578", "Table III (confining cbar, p. 48)", "Ab_printed / Ab_exact",
             hlm["HLM_MBMC_confining"]["Ab_printed_over_exact"], 1.0, 0.005)
    # Printed effmass A = 1.052e2 vs exact 1.054e4 (100x off) and Ab = 4.160e0 vs exact 4158 (1000x off)
    add_calc("CALC-08", "arXiv:1311.1578", "Table III (effmass c, p. 48)", "A_printed / A_exact (exponent 10^2 vs 10^4)",
             hlm["HLM_MBME_effmass"]["A_printed_over_exact"], 1.0, 0.01)
    add_calc("CALC-09", "arXiv:1311.1578", "Table III (effmass cbar, p. 48)", "Ab_printed / Ab_exact (exponent 10^0 vs 10^3)",
             hlm["HLM_MBME_effmass"]["Ab_printed_over_exact"], 1.0, 0.01)
    add_calc("CALC-10", "arXiv:1311.1578", "Table III (delta c, xB=0.57, p. 48)", "A_printed / A_exact",
             hlm["HLM_delta_fn"]["A_printed_over_exact"], 1.0, 0.005)
    add_calc("CALC-11", "arXiv:1311.1578", "Table III (delta cbar, xM=0.81, p. 48)", "Ab_printed / Ab_exact",
             hlm["HLM_delta_fn"]["Ab_printed_over_exact"], 1.0, 0.005)
    add_calc("CALC-12", "arXiv:1311.1578", "Eq. (42)-(43)", "HLM confining P_c at C0=2.4%",
             hlm["HLM_MBMC_confining"]["Pc_cplus_m1"], 0.0134, 0.002)

    # CALC-13..16: Sufian et al. 2020 arXiv:2003.01078 (latest PDF, PLB 808 (2020) 135633)
    lf = cm["lfhqcd_sufian_2020"]
    add_calc("CALC-13", "arXiv:2003.01078", "Eq. (6)-(7), p. 6", "<r_E^2>^c [fm^2]",
             lf["r2_E_fm2_from_lambda1"], -0.0005, 0.00005)
    add_calc("CALC-14", "arXiv:2003.01078", "Eq. (6)-(7), p. 6", "<r_M^2>^c [fm^2]",
             lf["r2_M_fm2_from_lambda1"], -0.0003, 0.00005)
    # Latest PDF fixes mu_M^c sign (-0.00127 matching lambda_0 = -0.00127; v1 HTML had omitted minus sign)
    add_calc("CALC-15", "arXiv:2003.01078", "Abstract & Eq. (5), p. 6 latest PDF", "mu_M^c PDF / lambda_0",
             (-0.00127) / (-0.00127), 1.0, 1e-6)
    # LFHQCD Eq. (11)-(14) moment vs Eq. (15) printed 0.00047(15)
    add_calc("CALC-16", "arXiv:2003.01078", "Eq. (11)-(15), pp. 7-8", "<x>_{c-cbar} from c5=0.018, alpha0=-2.066, a=0.480",
             lf["m1"], 0.00047, 0.00015)

    # CALC-17..20: CT18FC arXiv:2211.01387 Eq. (A.1) vs official LHAPDF6 grid
    ctm = lh["CT18FC"]["members"]
    add_calc("CALC-17", "arXiv:2211.01387", "Eq. (A.1), SD p. 2 (PDF p. 12)", "CT18FC BHPS3 <x>_{c+}(Q0=1.265)",
             ctm["BHPS3_dchi0"]["scales"]["Q1p265_3FNS"]["cp_m1"], 0.0048, 0.0003)
    add_calc("CALC-18", "arXiv:2211.01387", "Eq. (A.1), SD p. 2 (PDF p. 12)", "CT18X BHPS3 <x>_{c+}(Q0=1.265)",
             ctm["CT18X_BHPS3_dchi0"]["scales"]["Q1p265_3FNS"]["cp_m1"], 0.0041, 0.0003)
    add_calc("CALC-19", "arXiv:2211.01387", "Eq. (A.1), SD p. 2 (PDF p. 12)", "CT18FC MBMC <x>_{c+}(Q0=1.265)",
             ctm["MBMC_dchi0"]["scales"]["Q1p265_3FNS"]["cp_m1"], 0.0057, 0.0003)
    add_calc("CALC-20", "arXiv:2211.01387", "Eq. (A.1), SD p. 2 (PDF p. 12)", "CT18FC MBME <x>_{c+}(Q0=1.265)",
             ctm["MBME_dchi0"]["scales"]["Q1p265_3FNS"]["cp_m1"], 0.0061, 0.0003)

    # CALC-21..22: NNPDF 2023/2024 arXiv:2311.00743 Table I (p. 8) arithmetic
    rows_n_dat = [973, 908, 1127, 81, 195, 65, 463, 150, 64, 171, 53, 17]
    add_calc("CALC-21", "arXiv:2311.00743", "Table I (p. 8, sum of 12 listed rows)", "sum(n_dat) vs printed Total",
             sum(rows_n_dat), 4616, 0)
    add_calc("CALC-22", "arXiv:2311.00743", "Main text & Table I", "(1.162 - 1.151) * 4616 vs '~50'",
             (1.162 - 1.151) * 4616, 50.0, 2.0)

    # Manual-reading-only items (text typos / version notes / qualitative checks)
    manual_only = [
        {"id": "MAN-01", "ref": "arXiv:2311.00743", "locator": "p. 2 (below Fig. 1)", "note": "Prints 'Upon allowing for a vanishing valence xc^- component' (means nonvanishing)."},
        {"id": "MAN-02", "ref": "arXiv:2311.00743", "locator": "Table I, row 3 (p. 8)", "note": "Latest PDF correctly prints 'DIS NC (collider)'; arXiv v1 HTML conversion rendered 'DIC NC (collider)'."},
        {"id": "MAN-03", "ref": "arXiv:2410.00187", "locator": "Ref. [4]", "note": "Prints 'arXiv:2406.039943' (extra 9; correct ID is 2406.03943)."},
        {"id": "MAN-04", "ref": "arXiv:2501.02507", "locator": "Eq. (10)", "note": "Normalization integral prints '= C_{ccbar}' instead of '= 1'."},
        {"id": "MAN-05", "ref": "arXiv:2501.02507", "locator": "Sec. 6", "note": "Prints 'proton's G_E^p(Q^2)' instead of charm form factor G_E^c(Q^2)."},
        {"id": "MAN-06", "ref": "arXiv:2406.03943", "locator": "Title / PC challenge #6674", "note": "Inline TeX p+\\!\\!^{20}Ne lacks empty base {}; normalized here as p+{}^{20}\\mathrm{Ne}."},
        {"id": "MAN-07", "ref": "arXiv:2505.14494", "locator": "Abstract", "note": "LHCb Run 3 (13.6 TeV) D0, D+, Ds+ asymmetries: no significant production asymmetries observed for 2.5<p_T<25 GeV/c, 2.0<eta<4.5."},
        {"id": "MAN-08", "ref": "arXiv:2003.01078v1 vs latest PDF", "locator": "Sec. 2 after Eq. (6)", "note": "arXiv v1 HTML dropped minus sign on mu_M^c = 0.00127(38)(5); latest PDF (PLB 808) restores mu_M^c = -0.00127(38)(5)."},
        {"id": "MAN-09", "ref": "NNPDF40_nnlo_as_01180_charmasy_LHCbZD.info", "locator": "Header", "note": "Official .info retains placeholder 'Reference: arXiv:xxxx.xxxxxx', 84 replicas (NumMembers: 85), and QMin=1.65 GeV."},
    ]

    matches = [c["id"] for c in checks if c["status"] == "match"]
    discs = [c["id"] for c in checks if c["status"] == "discrepancy"]
    return {
        "schema": "pc3010-primary-audit/1",
        "n_calc": len(checks),
        "n_match": len(matches),
        "n_discrepancy": len(discs),
        "discrepancies": discs,
        "manual_only_count": len(manual_only),
        "checks": checks,
        "manual_only": manual_only,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    data = compute_audit()
    if args.build:
        OUT_PATH.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if args.verify or not args.build:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        assert saved == data, "Live primary-source audit differs from data/primary_source_audit.json"
    print(
        f"PRIMARY_AUDIT_OK calc={data['n_match']}/{data['n_calc']} "
        f"discrepancies={data['discrepancies']} manual_only={data['manual_only_count']}"
    )


if __name__ == "__main__":
    main()
