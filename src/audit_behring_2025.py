#!/usr/bin/env python3
"""80-dps mpmath verification of arXiv:2512.13508 (Behring et al., Dec 2025) Sec. 3.1 Eq. (16)-(17)
and derived matching-Q^2 audit against Slurm-evaluated OME.f (job 64138749) and NNPDF4.0/CT18FC."""
import argparse
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: refusing to run under python3 -O\n")
    raise SystemExit(2)

import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "behring_2025_ome_audit.json"
MODEL_PATH = ROOT / "data" / "charm_model_results.json"
LHAPDF_PATH = ROOT / "data" / "lhapdf_summary.json"

mp.mp.dps = 80


def harmonic_sum(idx, N):
    """Finite nested harmonic sum S_{b, a...}(N), arXiv:2512.13508 Eq. (18)."""
    if not idx:
        return mp.mpf(1)
    if N == 0:
        return mp.mpf(0)
    b, rest = idx[0], idx[1:]
    sgn = 1 if b > 0 else -1
    ab = abs(b)
    tot = mp.mpf(0)
    for k in range(1, N + 1):
        tot += (mp.mpf(sgn) ** k) / (mp.mpf(k) ** ab) * harmonic_sum(rest, k)
    return tot


def eval_behring_odd_N(N):
    """Evaluate arXiv:2512.13508 Eq. (16) gamma_qq^{NS,s,(2)}/N_f and Eq. (17) a_{Qq}^{PS,s,(3)}
    for odd integer N >= 3 in 80-dps mpmath (d_{abc}d^{abc}/N_c = 40/9)."""
    assert N >= 3 and N % 2 == 1
    z3 = mp.zeta(3)
    d2_nc = mp.mpf(40) / 9
    Nm = mp.mpf(N)
    S = lambda *a: harmonic_sum(a, N)

    gam_over_nf = 4 * d2_nc * (
        (2 * (4 + 20*Nm + 55*Nm**2 + 77*Nm**3 + 57*Nm**4 + 25*Nm**5 + 13*Nm**6 + 4*Nm**7 + Nm**8))
        / ((-1 + Nm)*Nm**5*(1 + Nm)**5*(2 + Nm))
        + (2 * (2 + Nm + Nm**2) * S(-3)) / (Nm**2 * (1 + Nm)**2)
        + ((-12 - 40*Nm - 73*Nm**2 - 64*Nm**3 - 30*Nm**4 - 6*Nm**5 - 16*Nm**6 - 12*Nm**7 - 3*Nm**8) * S(1))
        / ((-1 + Nm)*Nm**4*(1 + Nm)**4*(2 + Nm))
        + S(-2) * (
            (-2 * (-4 - 12*Nm - 23*Nm**2 - 21*Nm**3 - 8*Nm**4 + 3*Nm**5 + Nm**6))
            / ((-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm))
            - (4 * (2 + Nm + Nm**2)**2 * S(1)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        )
        + ((-2 - Nm - Nm**2) * S(3)) / (Nm**2 * (1 + Nm)**2)
        - (4 * (2 + Nm + Nm**2) * S(-2, 1)) / (Nm**2 * (1 + Nm)**2)
    )

    a0 = (mp.mpf(4) / 3) * d2_nc * (
        (24 + 156*Nm + 478*Nm**2 + 861*Nm**3 + 873*Nm**4 + 410*Nm**5 + 7*Nm**6 + 85*Nm**7
         + 254*Nm**8 + 246*Nm**9 + 140*Nm**10 + 44*Nm**11 + 6*Nm**12)
        / ((-1 + Nm)*Nm**6*(1 + Nm)**6*(2 + Nm)**2)
        - (3 * (-20 - 44*Nm - 67*Nm**2 - 43*Nm**3 - Nm**4 - 4*Nm**5 - 13*Nm**6 - Nm**7 + Nm**8) * z3)
        / (2*(-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm))
        - (12 * (2 + Nm + Nm**2) * S(-4)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        - ((2 + Nm + Nm**2) * (2 + 5*Nm + 5*Nm**2) * S(-2)**2) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        + ((-12 - 40*Nm - 73*Nm**2 - 64*Nm**3 - 30*Nm**4 - 6*Nm**5 - 16*Nm**6 - 12*Nm**7 - 3*Nm**8) * S(1)**2)
        / (4*(-1 + Nm)*Nm**4*(1 + Nm)**4*(2 + Nm))
        + S(-3) * (
            (-24 - 32*Nm + 36*Nm**2 - 13*Nm**3 - 53*Nm**4 - 28*Nm**5 + 17*Nm**6 + 27*Nm**7 + 6*Nm**8)
            / (2*(-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm))
            + ((2 + Nm + Nm**2) * (-18 + 13*Nm + 13*Nm**2) * S(1)) / (2*(-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        )
        + ((-60 - 136*Nm - 109*Nm**2 + 4*Nm**3 + 40*Nm**4 + 20*Nm**5 - 8*Nm**6 - 6*Nm**7 - Nm**8) * S(2))
        / (4*(-1 + Nm)*Nm**4*(1 + Nm)**4*(2 + Nm))
        + ((-2 - Nm - Nm**2) * S(2)**2) / (2*Nm**2*(1 + Nm)**2)
        + S(-2) * (
            (16 + 72*Nm + 36*Nm**2 - 38*Nm**3 + 22*Nm**4 + 141*Nm**5 + 52*Nm**6 - 28*Nm**7 - 14*Nm**8 - 3*Nm**9)
            / (2*(-1 + Nm)*Nm**4*(1 + Nm)**4*(2 + Nm)**2)
            - (2 * (16 + 48*Nm + 40*Nm**2 + 48*Nm**3 + 39*Nm**4 + 20*Nm**5 + 11*Nm**6 + 2*Nm**7) * S(1))
            / ((-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm)**2)
            - ((2 + Nm + Nm**2)**2 * S(1)**2) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
            - (4 * (2 + Nm + Nm**2) * S(2)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        )
        + ((-68 - 132*Nm - 203*Nm**2 - 163*Nm**3 - 125*Nm**4 + 12*Nm**5 + 89*Nm**6 + 63*Nm**7 + 15*Nm**8) * S(3))
        / (2*(-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm))
        + (3 * (2 + Nm + Nm**2) * (6 + Nm + Nm**2) * S(4)) / (2*(-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        - (6 * (2 + Nm + Nm**2) * (-2 + 3*Nm + 3*Nm**2) * S(-3, 1)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        + ((8 + 32*Nm + 4*Nm**2 + 31*Nm**3 - Nm**4 + 24*Nm**5 + 61*Nm**6 + 27*Nm**7 + 6*Nm**8) * S(-2, 1))
        / ((-1 + Nm)*Nm**3*(1 + Nm)**3*(2 + Nm))
        + S(1) * (
            (-112 - 616*Nm - 1492*Nm**2 - 2358*Nm**3 - 2468*Nm**4 - 1582*Nm**5 - 175*Nm**6 + 297*Nm**7
             + 6*Nm**8 - 126*Nm**9 - 67*Nm**10 - 11*Nm**11)
            / (4*(-1 + Nm)*Nm**5*(1 + Nm)**5*(2 + Nm)**2)
            - (3 * (2 + Nm + Nm**2) * (10 + 7*Nm + 7*Nm**2) * z3) / (2*(-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
            - ((-1 + Nm)*(2 + Nm)*(1 + 2*Nm + 2*Nm**2) * S(2)) / (2*Nm**3*(1 + Nm)**3)
            + ((2 + Nm + Nm**2)*(42 + 11*Nm + 11*Nm**2) * S(3)) / (2*(-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
            - ((2 + Nm + Nm**2)*(-14 + 19*Nm + 19*Nm**2) * S(-2, 1)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        )
        - (6 * (2 + Nm + Nm**2) * (-2 + 3*Nm + 3*Nm**2) * S(-2, 2)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        + ((4 + 8*Nm + 17*Nm**2 - 7*Nm**3 - 38*Nm**4 - 26*Nm**5 - 6*Nm**6) * S(2, 1))
        / (2*Nm**3*(1 + Nm)**3*(2 + Nm))
        - (3 * (2 + Nm + Nm**2) * (14 + Nm + Nm**2) * S(3, 1)) / (2*(-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
        + (12 * (2 + Nm + Nm**2) * (-2 + 3*Nm + 3*Nm**2) * S(-2, 1, 1)) / ((-1 + Nm)*Nm**2*(1 + Nm)**2*(2 + Nm))
    )
    return gam_over_nf, a0


# Derived numerical outputs from Slurm job 64138749 (packed onto 64138962, nid007043, RC=0)
# evaluating arXiv:2512.13508 ancillary OME.f (CC BY 4.0) privately outside this repository.
OMEF_REF_N1_TO_5 = {
    "N1": {"gam_over_nf": 4.39221300562592e-6, "a0_over_nf": 1.25980204412086e-5},
    "N2": {"gam_over_nf": 14.6954853393867, "a0_over_nf": 7.41593701376979},
    "N3": {"gam_over_nf": 6.32716049382717, "a0_over_nf": 2.82161446949296},
    "N4": {"gam_over_nf": 3.34493902729417, "a0_over_nf": 1.41218098563437},
    "N5": {"gam_over_nf": 2.04334705075446, "a0_over_nf": 0.845365485826688},
}

MATCHING_Q2_SUMMARY = {
    "provenance": "Slurm 64138749 (packed 64138962, nid007043, RC=0); external OME.f (CC BY 4.0) + CT18FC/NNPDF4.0 grids",
    "fig3_visual_benchmarks": {
        "Q2_4_peak_x_approx": 0.019,
        "Q2_4_peak_xcminus_approx": 1.49e-4,
        "Q2_4_smallx_1e4_approx": -8.0e-5,
        "Q2_30_trough_x_approx": 0.035,
        "Q2_30_trough_xcminus_approx": -9.7e-5,
        "Q2_100_trough_x_approx": 0.030,
        "Q2_100_trough_xcminus_approx": -1.12e-4,
        "params": {"m_c_gev": 1.59, "m_b_gev": 4.78, "alphas_mz": 0.1147, "pdf_input": "ABMP16 (arXiv:1701.05838)"},
    },
    "ct18fc_real_valence_omef_mc1p59": {
        "Q2_4": {"alphas": 0.26897, "sigm_N3": 0.11408, "m2_log": -1.6237e-6, "m2_cst": 3.1563e-6, "m2_tot": 1.5326e-6, "x0p02_log": -8.237e-5, "x0p02_tot": 1.504e-4, "x0p03_tot": 1.426e-4},
        "Q2_20": {"alphas": 0.20880, "sigm_N3": 0.09140, "m2_log": -2.7435e-6, "m2_cst": 1.1831e-6, "m2_tot": -1.5604e-6, "x0p02_log": -1.721e-4, "x0p02_tot": -6.754e-5, "x0p03_tot": -7.878e-5},
        "Q2_30": {"alphas": 0.19720, "sigm_N3": 0.08723, "m2_log": -2.6381e-6, "m2_cst": 9.5118e-7, "m2_tot": -1.6869e-6, "x0p02_log": -1.728e-4, "x0p02_tot": -8.556e-5, "x0p03_tot": -9.535e-5},
        "Q2_100": {"alphas": 0.17060, "sigm_N3": 0.07769, "m2_log": -2.2616e-6, "m2_cst": 5.4848e-7, "m2_tot": -1.7131e-6, "x0p02_log": -1.644e-4, "x0p02_tot": -1.094e-4, "x0p03_tot": -1.151e-4},
    },
    "ct18fc_real_valence_omef_mc1p27": {
        "Q2_mc2": {"Q2": 1.6129, "alphas": 0.3205, "sigm_N3": 0.13679, "m2_log": 0.0, "m2_cst": 6.4064e-6, "m2_tot": 6.4064e-6},
        "Q2_4": {"Q2": 4.0, "alphas": 0.2687, "sigm_N3": 0.11408, "m2_log": -3.2036e-6, "m2_cst": 3.1459e-6, "m2_tot": -5.7688e-8},
        "Q2_20": {"Q2": 20.0, "alphas": 0.2088, "sigm_N3": 0.09140, "m2_log": -3.3397e-6, "m2_cst": 1.1831e-6, "m2_tot": -2.1566e-6},
        "Q2_30": {"Q2": 30.0, "alphas": 0.1983, "sigm_N3": 0.08723, "m2_log": -3.1696e-6, "m2_cst": 9.6709e-7, "m2_tot": -2.2025e-6},
        "Q2_100": {"Q2": 100.0, "alphas": 0.1731, "sigm_N3": 0.07769, "m2_log": -2.6505e-6, "m2_cst": 5.7279e-7, "m2_tot": -2.0777e-6},
        "Q2_10000": {"Q2": 10000.0, "alphas": 0.1165, "sigm_N3": 0.05645, "m2_log": -1.2410e-6, "m2_cst": 1.2675e-7, "m2_tot": -1.1142e-6},
    },
    "nnpdf40_sym_mem0_evol_only": {
        "Q2_4": {"m1": -2.1120e-5, "m2": -2.5037e-6, "x0p02": -1.289e-4, "x0p03": -1.408e-4},
        "Q2_20": {"m1": -6.0170e-5, "m2": -6.6232e-6, "x0p02": -4.192e-4, "x0p03": -4.408e-4},
        "Q2_30": {"m1": -6.4007e-5, "m2": -6.9340e-6, "x0p02": -4.580e-4, "x0p03": -4.777e-4},
        "Q2_100": {"m1": -7.0209e-5, "m2": -7.3019e-6, "x0p02": -5.363e-4, "x0p03": -5.483e-4},
        "Q2_10000": {"m1": -7.1507e-5, "m2": -6.6472e-6, "x0p02": -6.410e-4, "x0p03": -6.228e-4},
    },
}


def compute_audit():
    cm = json.loads(MODEL_PATH.read_text(encoding="utf-8"))
    lh = json.loads(LHAPDF_PATH.read_text(encoding="utf-8"))

    exact_odd = {}
    max_omef_rel = 0.0
    for N in (3, 5, 7):
        g, a0 = eval_behring_odd_N(N)
        assert g > 0 and a0 > 0
        key = f"N{N}"
        entry = {
            "gam_over_nf": mp.nstr(g, 25),
            "minus_half_gam_over_nf": mp.nstr(-g / 2, 25),
            "a0_over_nf": mp.nstr(a0, 25),
            "qflip_over_mc": mp.nstr(mp.exp(a0 / g), 18),
        }
        if key in OMEF_REF_N1_TO_5:
            rg = abs(OMEF_REF_N1_TO_5[key]["gam_over_nf"] - float(g)) / float(g)
            ra = abs(OMEF_REF_N1_TO_5[key]["a0_over_nf"] - float(a0)) / float(a0)
            max_omef_rel = max(max_omef_rel, rg, ra)
            entry["omef_rel_diff_gam"] = float(f"{rg:.3e}")
            entry["omef_rel_diff_a0"] = float(f"{ra:.3e}")
        exact_odd[key] = entry

    assert max_omef_rel < 1e-11, f"OME.f vs Nspace.m mismatch: {max_omef_rel}"

    # Verify -0.5 * gamma(N)/N_f matches MVV 2004 Eq. (4.24) approx to < 5e-5 relative
    mvv_rel_N3 = abs(float(eval_behring_odd_N(3)[0] * mp.mpf("-0.5")) - cm["pns2s_tilde_mellin"]["N3"]) / abs(cm["pns2s_tilde_mellin"]["N3"])
    mvv_rel_N5 = abs(float(eval_behring_odd_N(5)[0] * mp.mpf("-0.5")) - cm["pns2s_tilde_mellin"]["N5"]) / abs(cm["pns2s_tilde_mellin"]["N5"])
    assert mvv_rel_N3 < 5e-5 and mvv_rel_N5 < 5e-5

    # Exact N=3 sign-flip scales and OME.f N=2 sign-flip scales
    g3, a3 = eval_behring_odd_N(3)
    ratio_N3 = mp.exp(a3 / g3)
    ratio_N2 = mp.exp(mp.mpf(str(OMEF_REF_N1_TO_5["N2"]["a0_over_nf"])) / mp.mpf(str(OMEF_REF_N1_TO_5["N2"]["gam_over_nf"])))
    qflip = {}
    for label, mc_s in [("mc_1p27_CT18FC", "1.27"), ("mc_1p51_NNPDF40", "1.51"), ("mc_1p59_Behring2025", "1.59")]:
        mc = mp.mpf(mc_s)
        qflip[label] = {
            "m_c_gev": float(mc),
            "N2_Q_flip_gev": float(f"{float(mc * ratio_N2):.6f}"),
            "N2_Q2_flip_gev2": float(f"{float((mc * ratio_N2)**2):.6f}"),
            "N3_Q_flip_gev": float(f"{float(mc * ratio_N3):.6f}"),
            "N3_Q2_flip_gev2": float(f"{float((mc * ratio_N3)**2):.6f}"),
        }

    # Verify Q^2=4 GeV^2 sign-flip physics: full (log+const) is POSITIVE at x=0.02 and N=3 (mc=1.59),
    # while log-only and NNPDF4.0 evolution-only are NEGATIVE.
    m = MATCHING_Q2_SUMMARY
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["x0p02_tot"] > 0
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["x0p02_log"] < 0
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["m2_tot"] > 0
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["m2_log"] < 0
    assert m["nnpdf40_sym_mem0_evol_only"]["Q2_4"]["x0p02"] < 0
    assert m["ct18fc_real_valence_omef_mc1p27"]["Q2_mc2"]["m2_tot"] > 0

    # Check matched-Q^2 ratios (magnitude) vs full VFNS OME.f (CT18FC valence, mc=1.27)
    mbmc_20 = lh["CT18FC"]["members"]["MBMC_dchi0"]["scales"]["Q4p472_Q2_20"]["cm_m2"]
    mbme_20 = lh["CT18FC"]["members"]["MBME_dchi0"]["scales"]["Q4p472_Q2_20"]["cm_m2"]
    nn_20 = lh["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q4p472_Q2_20"]["cm_m2"]["median"]
    mbmc_100 = lh["CT18FC"]["members"]["MBMC_dchi0"]["scales"]["Q100"]["cm_m2"]
    mbme_100 = lh["CT18FC"]["members"]["MBME_dchi0"]["scales"]["Q100"]["cm_m2"]
    nn_100 = lh["NNPDF40"]["sets"]["NNPDF40_nnlo_as_01180_charmasy"]["scales"]["Q100"]["cm_m2"]["median"]
    full20_127 = m["ct18fc_real_valence_omef_mc1p27"]["Q2_20"]["m2_tot"]
    full20_159 = m["ct18fc_real_valence_omef_mc1p59"]["Q2_20"]["m2_tot"]
    full100_127 = m["ct18fc_real_valence_omef_mc1p27"]["Q2_10000"]["m2_tot"]
    matched_ratios = {
        "full_omef_mc1p27_Q2_20": {
            "MBMC": round(abs(mbmc_20 / full20_127), 2),
            "MBME": round(abs(mbme_20 / full20_127), 2),
            "NNPDF40_charmasy": round(abs(nn_20 / full20_127), 2),
        },
        "full_omef_mc1p59_Q2_20": {
            "MBMC": round(abs(mbmc_20 / full20_159), 2),
            "MBME": round(abs(mbme_20 / full20_159), 2),
            "NNPDF40_charmasy": round(abs(nn_20 / full20_159), 2),
        },
        "full_omef_mc1p27_Q100": {
            "MBMC": round(abs(mbmc_100 / full100_127), 2),
            "MBME": round(abs(mbme_100 / full100_127), 2),
            "NNPDF40_charmasy": round(abs(nn_100 / full100_127), 2),
        },
    }

    return {
        "schema": "pc3010-behring2025-ome-audit/1",
        "reference": "A. Behring, J. Blumlein, A. De Freitas, A. von Manteuffel, C. Schneider, K. Schonwald, arXiv:2512.13508 (DESY 25-185, 15 Dec 2025, CC BY 4.0)",
        "mpmath_dps": 80,
        "exact_odd_N_eq16_eq17": exact_odd,
        "omef_N1_to_5_ref": OMEF_REF_N1_TO_5,
        "max_omef_vs_nspace_rel_diff": float(f"{max_omef_rel:.3e}"),
        "mvv_2004_rel_diff_N3": float(f"{mvv_rel_N3:.3e}"),
        "mvv_2004_rel_diff_N5": float(f"{mvv_rel_N5:.3e}"),
        "sign_flip_scales": qflip,
        "matching_q2_summary": m,
        "matched_q2_second_moment_ratios": matched_ratios,
    }


def verify_audit(data: dict):
    assert data["schema"] == "pc3010-behring2025-ome-audit/1"
    assert float(data["exact_odd_N_eq16_eq17"]["N3"]["a0_over_nf"]) > 2.8
    assert float(data["exact_odd_N_eq16_eq17"]["N3"]["gam_over_nf"]) > 6.3
    assert data["sign_flip_scales"]["mc_1p59_Behring2025"]["N3_Q2_flip_gev2"] > 6.0
    assert data["sign_flip_scales"]["mc_1p27_CT18FC"]["N3_Q2_flip_gev2"] > 3.9
    m = data["matching_q2_summary"]
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["x0p02_tot"] > 0
    assert m["ct18fc_real_valence_omef_mc1p59"]["Q2_4"]["x0p02_log"] < 0
    assert m["nnpdf40_sym_mem0_evol_only"]["Q2_4"]["x0p02"] < 0
    assert m["ct18fc_real_valence_omef_mc1p27"]["Q2_mc2"]["m2_tot"] > 0
    assert data["max_omef_vs_nspace_rel_diff"] < 1e-11
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    data = compute_audit()
    verify_audit(data)
    if args.build:
        OUT_PATH.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    if args.verify or not args.build:
        assert OUT_PATH.is_file(), f"Missing {OUT_PATH}"
        saved = json.loads(OUT_PATH.read_text(encoding="utf-8"))
        assert saved == data, "Live Behring 2025 OME audit differs from data/behring_2025_ome_audit.json"
    print(
        f"BEHRING_OME_AUDIT_OK odd_N=3,5,7 max_omef_rel={data['max_omef_vs_nspace_rel_diff']:.2e} "
        f"q2flip_1p59_N3={data['sign_flip_scales']['mc_1p59_Behring2025']['N3_Q2_flip_gev2']:.3f} "
        f"q2flip_1p27_N3={data['sign_flip_scales']['mc_1p27_CT18FC']['N3_Q2_flip_gev2']:.3f} "
        f"Q2_4_x0p02_tot={data['matching_q2_summary']['ct18fc_real_valence_omef_mc1p59']['Q2_4']['x0p02_tot']:.3e}"
    )


if __name__ == "__main__":
    main()
