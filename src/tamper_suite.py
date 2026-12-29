#!/usr/bin/env python3
"""30/30 real physics/math + manifest tamper rejection tests for PC-003010."""
import argparse
import copy
import json
import shutil
import sys
import tempfile
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import build_manifest
import audit_lhapdf
import audit_legacy
import audit_primary_sources
import audit_behring_2025
import exact_symbolic_proofs
import arb_certify


def expect_reject(name, fn):
    try:
        fn()
    except Exception:
        return True
    raise AssertionError(f"TAMPER_NOT_REJECTED: {name}")


def run_suite():
    cm = json.loads((ROOT / "data" / "charm_model_results.json").read_text(encoding="utf-8"))
    lh = json.loads((ROOT / "data" / "lhapdf_summary.json").read_text(encoding="utf-8"))
    leg = json.loads((ROOT / "data" / "legacy_archive_summary.json").read_text(encoding="utf-8"))
    sym = json.loads((ROOT / "data" / "symbolic_proofs.json").read_text(encoding="utf-8"))
    arb_d = json.loads((ROOT / "data" / "arb_cert_results.json").read_text(encoding="utf-8"))
    pa = json.loads((ROOT / "data" / "primary_source_audit.json").read_text(encoding="utf-8"))
    beh = json.loads((ROOT / "data" / "behring_2025_ome_audit.json").read_text(encoding="utf-8"))

    tests = []

    def add(label, fn):
        tests.append((label, fn))

    # --- Manifest tamper tests (1-3) ---
    def t_manifest_byte():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "charm_asym_solver", "lhapdf_extract"))
            p = dst / "README.md"
            p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
            build_manifest.verify_manifest(dst, dst / "manifest.json")

    def t_manifest_extra():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "charm_asym_solver", "lhapdf_extract"))
            (dst / "injected.txt").write_text("x", encoding="utf-8")
            build_manifest.verify_manifest(dst, dst / "manifest.json")

    def t_manifest_missing():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "charm_asym_solver", "lhapdf_extract"))
            (dst / "data" / "symbolic_proofs.json").unlink()
            build_manifest.verify_manifest(dst, dst / "manifest.json")

    add("T01_manifest_byte_flip", t_manifest_byte)
    add("T02_manifest_extra_file", t_manifest_extra)
    add("T03_manifest_missing_file", t_manifest_missing)

    # --- LHAPDF summary physics & statistical tamper tests (4-15) ---
    def bad_lh(mutator):
        def fn():
            c = copy.deepcopy(lh)
            mutator(c)
            audit_lhapdf.verify_summary(c, cm)
        return fn

    add("T04_lhapdf_schema_corrupt", bad_lh(lambda c: c.__setitem__("schema", "bad")))
    add("T05_ct18_bhps_nonzero_asym", bad_lh(lambda c: c["CT18FC"]["members"]["BHPS3_dchi0"]["scales"]["Q1p265_3FNS"].__setitem__("cm_m1", 0.002)))
    add("T06_ct18_mbmc_sign_flip_m1", bad_lh(lambda c: c["CT18FC"]["members"]["MBMC_dchi0"]["scales"]["Q1p265_3FNS"].__setitem__("cm_m1", +0.001)))
    add("T07_ct18_mbmc_sign_flip_m2", bad_lh(lambda c: c["CT18FC"]["members"]["MBMC_dchi0"]["scales"]["Q1p265_3FNS"].__setitem__("cm_m2", +0.001)))
    add("T08_ct18_sum_rule_broken", bad_lh(lambda c: c["CT18FC"]["members"]["MBME_dchi0"]["scales"]["Q1p265_3FNS"].__setitem__("cm_m0", 0.05)))
    add("T09_ct18_sd_eq1_mismatch", bad_lh(lambda c: c["CT18FC"]["members"]["MBMC_dchi0"]["scales"]["Q1p265_3FNS"].__setitem__("cp_m1", 0.02)))
    add("T10_ct18_pert_wrong_sign", bad_lh(lambda c: c["CT18FC"]["pert_baseline_real_valence"].__setitem__("m2_100", +1e-5)))
    add("T11_nnpdf_quantile_inversion", bad_lh(lambda c: c["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q1p65"]["cm_m1"].__setitem__("lo68", 0.99)))
    add("T12_nnpdf_pull_tamper", bad_lh(lambda c: c["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q1p65"]["cm_m2"].__setitem__("pull_med_68", 9.99)))
    add("T13_nnpdf_sym_baseline_nonzero", bad_lh(lambda c: c["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180"]["scales"]["Q1p65"]["cm_m1"].__setitem__("median", 0.001)))
    add("T14_nnpdf_default_negative_flip", bad_lh(lambda c: c["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q1p65"]["cm_m2"].__setitem__("median", -0.001)))
    add("T15_zscore_tension_tamper", bad_lh(lambda c: c["cross_determination_tension"].__setitem__("z_NNPDF1p65_vs_MBMC_d30_m2", 0.0)))

    # --- Legacy archive summary tamper tests (16-19) ---
    def bad_leg(mutator):
        def fn():
            c = copy.deepcopy(leg)
            mutator(c)
            audit_legacy.verify_summary(c)
        return fn

    add("T16_legacy_row_count", bad_leg(lambda c: c.__setitem__("total_rows", 1000)))
    add("T17_legacy_pos_m1_claim", bad_leg(lambda c: c.__setitem__("n_negative_full_first_moment", 30000)))
    add("T18_legacy_probe_err_spike", bad_leg(lambda c: c.__setitem__("max_rel_probe_vs_analytic_err", 1e-2)))
    add("T19_legacy_m1_range_positive", bad_leg(lambda c: c.__setitem__("full_first_moment_range", [-0.1, 0.01])))

    # --- Symbolic & Arb & Primary-source tamper tests (20-28) ---
    def t_sym_residual():
        c = copy.deepcopy(sym)
        c["checks"][0]["residual"] = "1"
        live = exact_symbolic_proofs.build_proofs()
        assert c == live

    def t_sym_dropped():
        c = copy.deepcopy(sym)
        c["checks"].pop()
        live = exact_symbolic_proofs.build_proofs()
        assert c == live

    def t_arb_color_factor():
        c = copy.deepcopy(arb_d)
        c["arb_constants"]["dabc_dabc_over_nc"]["mid"] = "0.277777777777777778"
        live = arb_certify.compute_cert()
        assert c == live

    def t_arb_bhps_m1():
        c = copy.deepcopy(arb_d)
        c["bhps_arb"]["m1"]["mid"] = "0.500000000000000000"
        live = arb_certify.compute_cert()
        assert c == live

    def t_arb_lfhqcd_m1():
        c = copy.deepcopy(arb_d)
        c["lfhqcd_mpmath"]["m1"] = "0.00047"
        live = arb_certify.compute_cert()
        assert c == live

    def t_pa_effmass_discrepancy_hidden():
        c = copy.deepcopy(pa)
        for ch in c["checks"]:
            if ch["id"] == "CALC-08":
                ch["status"] = "match"
        live = audit_primary_sources.compute_audit()
        assert c == live

    def t_pa_muM_sign_hidden():
        c = copy.deepcopy(pa)
        for ch in c["checks"]:
            if ch["id"] == "CALC-15":
                ch["status"] = "discrepancy"
        live = audit_primary_sources.compute_audit()
        assert c == live

    def t_pa_table1_sum_hidden():
        c = copy.deepcopy(pa)
        for ch in c["checks"]:
            if ch["id"] == "CALC-21":
                ch["status"] = "match"
        live = audit_primary_sources.compute_audit()
        assert c == live

    def t_cm_pns_sign_flip():
        c = copy.deepcopy(cm)
        c["pns2s_tilde_mellin"]["N2"] = abs(c["pns2s_tilde_mellin"]["N2"])
        audit_lhapdf.verify_summary(lh, c)

    add("T20_sym_nonzero_residual", t_sym_residual)
    add("T21_sym_dropped_check", t_sym_dropped)
    add("T22_arb_wrong_color_factor", t_arb_color_factor)
    add("T23_arb_wrong_bhps_m1", t_arb_bhps_m1)
    add("T24_arb_wrong_lfhqcd_m1", t_arb_lfhqcd_m1)
    add("T25_primary_hide_effmass_100x", t_pa_effmass_discrepancy_hidden)
    add("T26_primary_hide_muM_sign", t_pa_muM_sign_hidden)
    add("T27_primary_hide_table1_sum", t_pa_table1_sum_hidden)
    add("T28_model_pns_sign_flip", t_cm_pns_sign_flip)

    def t_behring_a0_sign():
        c = copy.deepcopy(beh)
        c["exact_odd_N_eq16_eq17"]["N3"]["a0_over_nf"] = "-2.8216"
        audit_behring_2025.verify_audit(c)

    def t_behring_q2_4_sign():
        c = copy.deepcopy(beh)
        c["matching_q2_summary"]["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["x0p02_tot"] = -1.504e-4
        audit_behring_2025.verify_audit(c)

    add("T29_behring_a0_sign_flip", t_behring_a0_sign)
    add("T30_behring_q2_4_sign_flip", t_behring_q2_4_sign)

    rejected = 0
    for label, fn in tests:
        if expect_reject(label, fn):
            rejected += 1
    assert rejected == len(tests) == 30
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    run_suite()


if __name__ == "__main__":
    main()
