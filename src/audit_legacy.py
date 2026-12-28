#!/usr/bin/env python3
"""Read-only forensic audit of legacy PC-3010 synthetic archive (zero raw rows redistributed)."""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "legacy_archive_summary.json"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def beta_fn(a: float, b: float) -> float:
    return math.exp(math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))


def audit_live(jdir: Path):
    solve_cpp = jdir / "solve.cpp"
    assert solve_cpp.is_file(), f"Missing {solve_cpp}"
    total_rows = 0
    n_a_neg = 0
    n_a_pos = 0
    n_neg_m1 = 0
    n_neg_m1_meas = 0
    n_neg_P = 0
    max_abs_fn = 0.0
    max_probe_err = 0.0
    max_m1_err = 0.0
    max_abs_fn_a = None
    probe_min, probe_max = 1e9, -1e9
    m1_min, m1_max = 1e9, -1e9
    col_names = None
    task_stats = {}

    for t in range(4):
        p = jdir / f"results_{t}.json"
        d = json.loads(p.read_text(encoding="utf-8"))
        assert d["pc"] == 3010 and d["task"] == t
        col_names = d["columns"]
        rows = d["rows"]
        total_rows += len(rows)
        t_max_fn = 0.0
        t_worst = None
        cmin, cmax = 1e9, -1e9
        for r in rows:
            a, b, cut, probe, fn, P, T, M = r
            cmin = min(cmin, cut)
            cmax = max(cmax, cut)
            if a < 0:
                n_a_neg += 1
            else:
                n_a_pos += 1
            z = beta_fn(a + 1.0, b + 1.0)
            rr = beta_fn(a + 1.5, b + 1.0)
            q = beta_fn(a + 2.0, b + 1.0)
            rr2 = beta_fn(a + 2.5, b + 1.0)
            x0_ex = (rr / z) ** 2
            m1_ex = q / z - rr2 / rr
            max_probe_err = max(max_probe_err, abs(probe - x0_ex) / max(x0_ex, 1e-30))
            max_m1_err = max(max_m1_err, abs(M - m1_ex) / max(abs(m1_ex), 1e-30))
            if M < 0:
                n_neg_m1 += 1
            if T < 0:
                n_neg_m1_meas += 1
            if P < 0:
                n_neg_P += 1
            probe_min = min(probe_min, probe)
            probe_max = max(probe_max, probe)
            m1_min = min(m1_min, M)
            m1_max = max(m1_max, M)
            if abs(fn) > t_max_fn:
                t_max_fn = abs(fn)
                t_worst = {"a": round(a, 6), "b": round(b, 6), "full_number": fn}
            if abs(fn) > max_abs_fn:
                max_abs_fn = abs(fn)
                max_abs_fn_a = round(a, 6)
        task_stats[f"task_{t}"] = {
            "n_rows": len(rows),
            "cutoff_min": float(f"{cmin:.6e}"),
            "cutoff_max": float(f"{cmax:.6e}"),
            "max_abs_full_number": float(f"{t_max_fn:.6e}"),
            "worst_row_summary": t_worst,
        }

    return {
        "schema": "pc3010-legacy-audit/1",
        "solve_cpp_sha256": sha256_file(solve_cpp),
        "total_rows": total_rows,
        "columns": col_names,
        "n_a_negative": n_a_neg,
        "n_a_nonnegative": n_a_pos,
        "n_negative_full_first_moment": n_neg_m1,
        "n_negative_measured_first_moment": n_neg_m1_meas,
        "n_negative_residual_number_above_cut": n_neg_P,
        "max_abs_full_number_err": float(f"{max_abs_fn:.6e}"),
        "worst_full_number_a": max_abs_fn_a,
        "max_rel_probe_vs_analytic_err": float(f"{max_probe_err:.6e}"),
        "max_rel_full_first_vs_analytic_err": float(f"{max_m1_err:.6e}"),
        "crossing_x0_range": [float(f"{probe_min:.6e}"), float(f"{probe_max:.6e}")],
        "full_first_moment_range": [float(f"{m1_min:.6e}"), float(f"{m1_max:.6e}")],
        "structural_defects": [
            "forced_negative_all_positive_moments_cannot_represent_NNPDF40_or_LFHQCD",
            "synthetic_beta_shape_no_data_no_PDF_grids_no_3loop_matching_no_DGLAP",
            "midpoint_rule_x_eq_u6_degrades_near_a_eq_minus_0p85_giving_err_gt_1e-7",
            "non_ISO_cpp17_bits_stdcpp_and_M_PI_macro",
            "schema_columns_leaked_PC1500_sharp_tapered_labels",
        ],
        "tasks": task_stats,
    }


def verify_summary(data: dict):
    assert data["schema"] == "pc3010-legacy-audit/1"
    assert data["total_rows"] == 32768
    assert data["n_negative_full_first_moment"] == 32768
    assert data["n_negative_measured_first_moment"] == 32768
    assert data["n_negative_residual_number_above_cut"] == 32768
    assert data["n_a_negative"] + data["n_a_nonnegative"] == 32768
    assert data["max_abs_full_number_err"] > 1e-8
    assert data["max_rel_probe_vs_analytic_err"] < 1e-9
    assert data["full_first_moment_range"][1] < 0.0
    assert 0.0 < data["crossing_x0_range"][0] < data["crossing_x0_range"][1] < 1.0
    assert len(data["tasks"]) == 4
    assert len(data["structural_defects"]) == 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    jdir_env = os.environ.get("PC3010_JOBS_DIR")
    if args.build:
        assert jdir_env, "PC3010_JOBS_DIR must be set for --build"
        data = audit_live(Path(jdir_env))
        verify_summary(data)
        OUT_PATH.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        mode = "live_built"
    else:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        verify_summary(saved)
        if jdir_env and Path(jdir_env).is_dir():
            live = audit_live(Path(jdir_env))
            assert live == saved, "Live legacy audit differs from data/legacy_archive_summary.json"
            mode = "live_reverified"
        else:
            mode = "summary_verified"
        data = saved
    print(
        f"LEGACY_AUDIT_OK mode={mode} rows={data['total_rows']} "
        f"neg_m1={data['n_negative_full_first_moment']}/{data['total_rows']} "
        f"max_fn_err={data['max_abs_full_number_err']:.3e} "
        f"max_probe_err={data['max_rel_probe_vs_analytic_err']:.3e}"
    )


if __name__ == "__main__":
    main()
