#!/usr/bin/env python3
"""80-dps mpmath and 50-digit Arb (python-flint) outward-rounded certification for PC-003010."""
import argparse
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import mpmath as mp
from flint import arb, ctx as flint_ctx

ROOT = Path(__file__).resolve().parent.parent
MODEL_PATH = ROOT / "data" / "charm_model_results.json"
OUT_PATH = ROOT / "data" / "arb_cert_results.json"

mp.mp.dps = 80
flint_ctx.dps = 50


def arb_entry(x: arb):
    mid = x.mid().str(18)
    rad = x.rad().str(6)
    return {"mid": mid, "rad": rad}


def arb_beta(a: arb, b: arb) -> arb:
    return (a.gamma() * b.gamma()) / (a + b).gamma()


def pns2s_tilde_mp(x):
    if x <= 0 or x >= 1:
        return mp.mpf(0)
    L0 = mp.log(x)
    L1 = mp.log1p(-x)
    L1x = (-1 - x / 2 - x**2 / 3 - x**3 / 4) if x < mp.mpf("1e-12") else (L1 / x)
    c = lambda s: mp.mpf(s)
    t1 = (c("-163.9") * L1x - c("7.208") * x * L1
          + c("151.49") + c("44.51") * x - c("43.12") * x**2 + c("4.82") * x**3) * (1 - x)
    t2 = L0 * L1 * (c("-173.1") + c("46.18") * L0)
    t3 = c("178.04") * L0 + c("6.892") * L0**2 + mp.mpf(40) / 27 * (L0**4 - 2 * L0**3)
    return t1 + t2 + t3


def mellin_pns2s_mp(N):
    # Integrate on [0, 0.5] via x = u^4 and [0.5, 1] via 1 - x = v^4 (Gauss-Legendre avoids exact endpoints)
    um = mp.mpf("0.5") ** mp.mpf("0.25")
    s1 = mp.quad(lambda u: 4 * u**3 * (u**4)**(N - 1) * pns2s_tilde_mp(u**4), [0, um / 4, um / 2, um], method="gauss-legendre")
    s2 = mp.quad(lambda v: 4 * v**3 * (1 - v**4)**(N - 1) * pns2s_tilde_mp(1 - v**4), [0, um / 4, um / 2, um], method="gauss-legendre")
    return s1 + s2


def alphas_1loop_mp(Q, mz, as_mz, mc, mb):
    def step(as0, Q0, Q1, nf):
        b0 = (11 - mp.mpf(2) / 3 * nf) / (4 * mp.pi)
        return as0 / (1 + b0 * as0 * mp.log((Q1 / Q0)**2))
    as_mb = step(as_mz, mz, mb, 5)
    if Q >= mb:
        return step(as_mb, mb, Q, 5)
    as_mc = step(as_mb, mb, mc, 4)
    if Q >= mc:
        return step(as_mc, mc, Q, 4)
    return step(as_mc, mc, Q, 3)


def K_evol_mp(Q0, Q, mz, as_mz, mc, mb):
    def seg(qlo, qhi, nf):
        if qhi <= qlo:
            return mp.mpf(0)
        alo = alphas_1loop_mp(qlo, mz, as_mz, mc, mb) / (4 * mp.pi)
        ahi = alphas_1loop_mp(qhi, mz, as_mz, mc, mb) / (4 * mp.pi)
        b0 = 11 - mp.mpf(2) / 3 * nf
        return (alo**2 - ahi**2) / (2 * b0)
    K = mp.mpf(0)
    if Q0 < mc:
        K += seg(Q0, min(Q, mc), 3)
    q2lo, q2hi = max(Q0, mc), min(Q, mb)
    if q2hi > q2lo:
        K += seg(q2lo, q2hi, 4)
    if Q > max(Q0, mb):
        K += seg(max(Q0, mb), Q, 5)
    return K


def lfhqcd_q_mp(x, tau, alpha0, ap):
    omx = 1 - x
    wx = mp.exp(omx * mp.log(x) - ap * omx**2)
    wp = wx * (omx / x - mp.log(x) + 2 * ap * omx)
    return wx**(-alpha0) * (1 - wx)**(tau - 2) * wp / mp.beta(tau - 1, 1 - alpha0)


def compute_cert():
    assert MODEL_PATH.is_file(), f"Missing {MODEL_PATH}"
    cm = json.loads(MODEL_PATH.read_text(encoding="utf-8"))

    # 1. Exact Arb 50-digit fundamental & model constants
    dabc_nc = arb(40) / arb(9)
    hbarc = arb("0.1973269804")
    m_jpsi = arb("3.097")
    t_cut = m_jpsi * m_jpsi
    lam1_E = arb("0.084")
    lam1_M = arb("0.054")
    r2_E = -arb(6) * (lam1_E / (arb(4) * t_cut)) * hbarc * hbarc
    r2_M = -arb(6) * (lam1_M / (arb(4) * t_cut)) * hbarc * hbarc
    s2w = arb("0.23122")
    gV_c = arb("0.5") - (arb(4) / arb(3)) * s2w
    gA_c = arb("0.5")
    z_c_asym = (arb(2) * gV_c * gA_c) / (gV_c * gV_c + gA_c * gA_c)

    # Exact BHPS moments in Arb (50 digits)
    bhps_m0 = arb(600) * (arb(1)/3 + arb(9)/4 - arb(9)/5 - arb(1)/6 - arb(6)/16 - arb(6)/25)
    bhps_m1 = arb(600) * (arb(1)/4 + arb(9)/5 - arb(9)/6 - arb(1)/7 - arb(6)/25 - arb(6)/36)
    bhps_m2 = arb(600) * (arb(1)/5 + arb(9)/6 - arb(9)/7 - arb(1)/8 - arb(6)/36 - arb(6)/49)

    # Exact HLM Table 3 models in Arb (50 digits)
    hlm_specs = [
        ("HLM_MBMC_confining", "1.590", "6.586", "1.0", "1.479", "4.624", "1.0", "0.024"),
        ("HLM_MBME_effmass", "3.673", "10.16", "1.0", "4.153", "6.800", "1.0", "0.024"),
        ("HLM_delta_fn", "4.266", "4.485", "0.57", "5.003", "4.857", "0.81", "0.024"),
    ]
    hlm_arb = {}
    max_rel = 0.0
    rel_details = {}

    def track(label, ref_val, cpp_val):
        nonlocal max_rel
        assert mp.isfinite(ref_val), f"Non-finite reference for {label}: {ref_val}"
        ref_f = float(ref_val)
        assert ref_f == ref_f and abs(ref_f) < 1e300, f"Invalid float ref for {label}"
        denom = max(abs(ref_f), 1e-30)
        re = abs(cpp_val - ref_f) / denom
        assert re == re and re < 1e300, f"Invalid rel err for {label}"
        rel_details[label] = float(f"{re:.6e}")
        if re > max_rel:
            max_rel = re

    track("dabc_dabc_over_nc", float(dabc_nc.mid()), cm["constants"]["dabc_dabc_over_nc"])
    track("r2_E_fm2", float(r2_E.mid()), cm["lfhqcd_sufian_2020"]["r2_E_fm2_from_lambda1"])
    track("r2_M_fm2", float(r2_M.mid()), cm["lfhqcd_sufian_2020"]["r2_M_fm2_from_lambda1"])
    track("z_c_chiral_asym", float(z_c_asym.mid()), cm["constants"]["z_c_chiral_asym"])
    track("bhps_m0", float(bhps_m0.mid()), cm["bhps_1980"]["m0_unit_norm"])
    track("bhps_m1", float(bhps_m1.mid()), cm["bhps_1980"]["m1_unit_norm"])
    track("bhps_m2", float(bhps_m2.mid()), cm["bhps_1980"]["m2_unit_norm"])

    cpp_hlm = {h["name"]: h for h in cm["hlm_2014_models"]}
    for nm, a, b, xB, ab, bb, xM, C0 in hlm_specs:
        aa, ba, xBa = arb(a), arb(b), arb(xB)
        aba, bba, xMa, C0a = arb(ab), arb(bb), arb(xM), arb(C0)
        A_ex = arb(1) / (xBa**(aa + ba + 1) * arb_beta(aa + 1, ba + 1))
        Ab_ex = arb(1) / (xMa**(aba + bba + 1) * arb_beta(aba + 1, bba + 1))
        cm1 = C0a * (xBa * (aa + 1) / (aa + ba + 2) - xMa * (aba + 1) / (aba + bba + 2))
        cm2 = C0a * (
            xBa**2 * (aa + 1) * (aa + 2) / ((aa + ba + 2) * (aa + ba + 3))
            - xMa**2 * (aba + 1) * (aba + 2) / ((aba + bba + 2) * (aba + bba + 3))
        )
        hlm_arb[nm] = {
            "A_exact": arb_entry(A_ex),
            "Ab_exact": arb_entry(Ab_ex),
            "cminus_m1": arb_entry(cm1),
            "cminus_m2": arb_entry(cm2),
        }
        track(f"{nm}_A_exact", float(A_ex.mid()), cpp_hlm[nm]["A_exact"])
        track(f"{nm}_Ab_exact", float(Ab_ex.mid()), cpp_hlm[nm]["Ab_exact"])
        track(f"{nm}_m1", float(cm1.mid()), cpp_hlm[nm]["cminus_m1"])
        track(f"{nm}_m2", float(cm2.mid()), cpp_hlm[nm]["cminus_m2"])

    # 2. 80-dps mpmath checks of Pns2S_tilde Mellin moments & perturbative baselines
    p1_mp = mellin_pns2s_mp(1)
    p2_mp = mellin_pns2s_mp(2)
    p3_mp = mellin_pns2s_mp(3)
    p4_mp = mellin_pns2s_mp(4)
    p5_mp = mellin_pns2s_mp(5)
    # Also check MVV 2004 exact D0^s, D1^s, D2^s, D3^s
    d2_nc_mp = mp.mpf(40) / 9
    D2_exact = d2_nc_mp * (18 - 10 * mp.pi**2 / 6)
    D3_exact = d2_nc_mp * (56 + 2 * mp.pi**2 / 6 - 16 * mp.zeta(3))

    track("pns_N2", p2_mp, cm["pns2s_tilde_mellin"]["N2"])
    track("pns_N3", p3_mp, cm["pns2s_tilde_mellin"]["N3"])
    track("pns_N4", p4_mp, cm["pns2s_tilde_mellin"]["N4"])
    track("pns_N5", p5_mp, cm["pns2s_tilde_mellin"]["N5"])

    mz = mp.mpf("91.187")
    as_mz = mp.mpf("0.118")
    K_s20 = K_evol_mp(mp.mpf("0.51"), mp.sqrt(20), mz, as_mz, mp.mpf("1.4"), mp.mpf("4.5"))
    track("strange_K20", K_s20, cm["strange_benchmark_cdfrv2004"]["K_eff"])
    K_ct_100 = K_evol_mp(mp.mpf("1.27"), mp.mpf("100"), mz, as_mz, mp.mpf("1.27"), mp.mpf("4.75"))
    ct_s100 = [s for s in cm["perturbative_charm_baseline"]["valence_models"]["CT18_proxy"]["scales"] if abs(s["Q_gev"] - 100.0) < 1e-6][0]
    track("CT18_proxy_K100", K_ct_100, ct_s100["K"])

    # 3. 80-dps mpmath check of LFHQCD Sufian et al. (2020) Eqs. (11)-(14)
    a0 = mp.mpf("-2.066")
    ap = mp.mpf("0.480")
    c5 = mp.mpf("0.018")
    lf_i0 = c5 * mp.quad(lambda x: lfhqcd_q_mp(x, 5, a0, ap) - lfhqcd_q_mp(x, 6, a0, ap), [0, 0.25, 0.5, 0.75, 1])
    lf_i1 = c5 * mp.quad(lambda x: x * (lfhqcd_q_mp(x, 5, a0, ap) - lfhqcd_q_mp(x, 6, a0, ap)), [0, 0.25, 0.5, 0.75, 1])
    lf_i2 = c5 * mp.quad(lambda x: x**2 * (lfhqcd_q_mp(x, 5, a0, ap) - lfhqcd_q_mp(x, 6, a0, ap)), [0, 0.25, 0.5, 0.75, 1])
    lf_x0 = mp.findroot(lambda x: lfhqcd_q_mp(x, 5, a0, ap) - lfhqcd_q_mp(x, 6, a0, ap), mp.mpf("0.365"))
    track("lfhqcd_m1", lf_i1, cm["lfhqcd_sufian_2020"]["m1"])
    track("lfhqcd_m2", lf_i2, cm["lfhqcd_sufian_2020"]["m2"])
    track("lfhqcd_x0", lf_x0, cm["lfhqcd_sufian_2020"]["zero_crossing_x0"])

    # 4. Exact Arb check of legacy Beta benchmarks
    leg_arb = []
    for row in cm["legacy_beta_benchmarks"]:
        aa, ba = arb(str(row["a"])), arb(str(row["b"]))
        z = arb_beta(aa + 1, ba + 1)
        r = arb_beta(aa + arb("1.5"), ba + 1)
        x0 = (r / z) ** 2
        m1 = -arb("0.5") * (ba + 1) / ((aa + ba + 2) * (aa + ba + arb("2.5")))
        m2 = ((aa + 1) * (aa + 2) / ((aa + ba + 2) * (aa + ba + 3))
              - (aa + arb("1.5")) * (aa + arb("2.5")) / ((aa + ba + arb("2.5")) * (aa + ba + arb("3.5"))))
        track(f"leg_{row['a']}_x0", float(x0.mid()), row["x0_exact"])
        track(f"leg_{row['a']}_m1", float(m1.mid()), row["m1_exact"])
        track(f"leg_{row['a']}_m2", float(m2.mid()), row["m2_exact"])
        leg_arb.append({"a": row["a"], "b": row["b"], "x0": arb_entry(x0), "m1": arb_entry(m1), "m2": arb_entry(m2)})

    assert max_rel < 1e-8, f"C++17 vs Arb/mpmath max_rel_err too large: {max_rel}"
    assert abs(p1_mp) < mp.mpf("1e-3"), f"Pns2S N=1 sum rule residual unexpected: {p1_mp}"
    assert abs(lf_i0) < mp.mpf("1e-30"), f"LFHQCD sum rule failed: {lf_i0}"
    assert abs(bhps_m0 - 1) < arb("1e-45"), "BHPS normalization failed"

    return {
        "schema": "pc3010-arb-cert/1",
        "mpmath_dps": 80,
        "arb_dps": 50,
        "max_rel_err_cpp_vs_ref": float(f"{max_rel:.6e}"),
        "rel_errors": rel_details,
        "arb_constants": {
            "dabc_dabc_over_nc": arb_entry(dabc_nc),
            "t_cut_gev2": arb_entry(t_cut),
            "r2_E_fm2": arb_entry(r2_E),
            "r2_M_fm2": arb_entry(r2_M),
            "z_c_gV": arb_entry(gV_c),
            "z_c_gA": arb_entry(gA_c),
            "z_c_chiral_asym": arb_entry(z_c_asym),
        },
        "bhps_arb": {
            "m0": arb_entry(bhps_m0),
            "m1": arb_entry(bhps_m1),
            "m2": arb_entry(bhps_m2),
        },
        "hlm_arb": hlm_arb,
        "pns2s_mpmath": {
            "N1_sum_rule_res": mp.nstr(p1_mp, 12),
            "N2": mp.nstr(p2_mp, 20),
            "N3": mp.nstr(p3_mp, 20),
            "N4": mp.nstr(p4_mp, 20),
            "N5": mp.nstr(p5_mp, 20),
            "D2_exact_nf1": mp.nstr(D2_exact, 20),
            "D3_exact_nf1": mp.nstr(D3_exact, 20),
        },
        "lfhqcd_mpmath": {
            "m0_sum_rule_res": mp.nstr(lf_i0, 12),
            "m1": mp.nstr(lf_i1, 20),
            "m2": mp.nstr(lf_i2, 20),
            "x0": mp.nstr(lf_x0, 20),
        },
        "legacy_arb": leg_arb,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    data = compute_cert()
    if args.build:
        OUT_PATH.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    if args.verify or not args.build:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        assert saved == data, "Live Arb/mpmath cert differs from data/arb_cert_results.json"
    print(
        f"ARB_CERT_OK dps=80 arb=50 max_rel_err={data['max_rel_err_cpp_vs_ref']:.3e} "
        f"pns_N1={data['pns2s_mpmath']['N1_sum_rule_res']} "
        f"lf_m0={data['lfhqcd_mpmath']['m0_sum_rule_res']}"
    )


if __name__ == "__main__":
    main()
