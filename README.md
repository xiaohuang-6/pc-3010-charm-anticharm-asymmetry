# PC-003010: Sign, Bjorken-x profile, and magnitude of the nonperturbative charm-anticharm asymmetry in the nucleon

**Claim:** `partial result` (re-analysis of 7 official LHAPDF6 collaboration PDF ensembles from `arXiv:2211.01387` and `arXiv:2311.00743`, plus cross-verification and threshold sign-flip analysis of the full 3-loop massive OME from `arXiv:2512.13508` [Behring et al., Dec 2025], quantitative cross-determination tension, evolution-only vs. full-VFNS baseline separation at matched $Q^2$, analytic MBM/BHPS/LFHQCD certification, legacy synthetic archive audit, and PNG-verified primary-source audit). Does **not** claim as new the negative MBM asymmetry/moments already reported in `arXiv:2211.01387`, the positive $x\sim 0.3$ valence peak already reported in `arXiv:2311.00743`, or the 3-loop massive OME $A_{Qq}^{\rm PS, s, (3)}$ already computed in `arXiv:2512.13508`; a $\ge 3\sigma$ determination of nonperturbative $c^-(x,\mu)$ and a physical-point continuum-extrapolated lattice QCD calculation of $\langle x^2 \rangle_{c^-}$ remain open.

## Key Findings

1. **3-loop radiative baselines — evolution-only (logarithmic) vs. full VFNS massive OME (`arXiv:2512.13508`):**
   - In standard NNLO 4FNS matching ($c^-(x, m_c)=0$ at $\mu=m_c$), `NNPDF40_nnlo_as_01180` and `MVV 2004` + 1-loop RG give **evolution-only (logarithmic)** baselines governed by $P_{\rm ns}^{(2){\rm s}}(x) = N_f \tilde P_{\rm ns}^{(2){\rm s}}(x)$ (`hep-ph/0403192` Eq. `(4.24)`; `hep-ph/0404240` Eqs. `(15)`, `(18)–(23)`), which are negative above $x_0 \approx 0.0017\text{–}0.0036$ when the constant massive OME is omitted.
   - Including the constant 3-loop massive OME $a_{Qq}^{\rm PS, s, (3)}$ already computed by Behring et al. (`arXiv:2512.13508`, Sec. 3.1 Eqs. `(15)–(17)`, Sec. 4 Fig. 3, CC BY 4.0) **changes the sign at low $Q^2$**:
     - Exact 80-dps `mpmath` odd-$N$ verification (`src/audit_behring_2025.py`, `data/behring_2025_ome_audit.json`) matches external Slurm `gfortran` `OME.f` (`64138749`) to `1.274e-14` (`N=3`: $\hat\gamma/N_f = +6.327160$, $a_0 = +2.821614$; `N=2` `OME.f`: $+14.695485$, $+7.415937$) and confirms $\hat\gamma_{qq}^{\rm NS, s, (2)}/N_f = -2 \tilde P_{\rm ns}^{(2){\rm s}}$.
     - Exact moment sign-flip scales: $Q_{\rm flip}^{(N=2)} = 1.656\,m_c$ (`6.936 / 6.256 / 4.425 GeV²` for $m_c=1.59/1.51/1.27\text{ GeV}$) and $Q_{\rm flip}^{(N=3)} = 1.562\,m_c$ (`6.168 / 5.563 / 3.935 GeV²`).
     - At matching $Q^2 = 4\text{ GeV}^2$, $x = 0.02$: `arXiv:2512.13508` Fig. 3 (dotted red, $m_c=1.59$, `ABMP16`) is **positive** (`~ +1.49e-4`); our `OME.f` + real `CT18FC` $\Sigma^-$ evaluation gives **`+1.504e-4`** full (log-only `-8.237e-5`, const `+2.328e-4`), whereas evolution-only `NNPDF40_nnlo_as_01180` mem0 ($m_c=1.51$, $c^-=0$ at $1.65\text{ GeV}$) gives **`-1.289e-4`**.
     - **What this submission adds beyond `arXiv:2512.13508`:** independent cross-verification against `MVV 2004` Eq. `(4.24)` and production `NNPDF40_nnlo_as_01180`, 80-dps `mpmath` odd-$N$ moment verification + explicit $Q_{\rm flip}^{(N=2,3)}$ threshold inversion, evaluation with `CT18FC` valence PDFs at $m_c=1.27, 1.59\text{ GeV}$, and matched-$Q^2$ comparison of both full-VFNS and evolution-only baselines against `CT18FC MBMC/MBME` and `NNPDF4.0 charmasy`.
   - **Matched-$Q^2$ second-moment magnitude ratios** (prior low-scale evolution-only ratios withdrawn; full table in `proof.md` Sec. 1.2):
     - Full fixed-scale `OME.f` (`CT18FC` $\Sigma^-$, $m_c=1.27$): at $Q^2=20\text{ GeV}^2$ (`-2.157e-6`): `MBMC` **`114.9×`**, `MBME` **`211.9×`**, `charmasy` **`268.3×`** (at $m_c=1.59$, `-1.560e-6`: `158.8×`, `292.8×`, `370.9×`); at $Q=100\text{ GeV}$ (`-1.114e-6`): `139.5×`, `255.4×`, `318.8×`. At $Q^2=m_c^2=1.61\text{ GeV}^2$, `m2_tot = +6.406e-6` is **positive**; at $Q^2=4\text{ GeV}^2$, log and constant cancel nearly to zero (`-5.77e-8` for $m_c=1.27$; `+1.533e-6` for $m_c=1.59$).
     - Evolution-only `NNPDF40_nnlo_as_01180` (RG-integrated, $c^-(1.65)=0$): matched $Q^2=20\text{ GeV}^2$ (`-6.630e-6`): `MBMC` **`37.4×`**, `MBME` **`68.9×`**, `charmasy` **`87.3×`**; matched $Q=100\text{ GeV}$ (`-6.649e-6`): **`23.4×`**, **`42.8×`**, **`53.4×`**.
     - Evolution-only `CT18FC MVV 2004` + 1-loop RG ($c^-(1.27)=0$): matched $Q^2=20\text{ GeV}^2$ (`-1.080e-5`): `MBMC` **`23.0×`**, `MBME` **`42.3×`**, `charmasy` **`53.6×`**; matched $Q=100\text{ GeV}$ (`-9.238e-6`): **`16.8×`**, **`30.8×`**, **`38.4×`**.

2. **Re-analysis of 7 official LHAPDF6 collaboration ensembles (`data/lhapdf_summary.json`, zero raw grids redistributed):**
   - Underlying qualitative results (negative MBM $c^-$ and moments in `arXiv:2211.01387`; positive $x\sim 0.3$ peak below $2\sigma$ and tiny perturbative component in `arXiv:2311.00743`) belong to those works; numbers below are extracted as a re-analysis of their released LHAPDF6 sets.
   - `CT18FC` (`arXiv:2211.01387`, 12 members): `BHPS3` & `CT18X BHPS3` are strictly symmetric at $Q_0=1.265\text{ GeV}$ ($c^- = 0$); `MBMC` yields $\langle x \rangle_{c^-} = -5.200\times 10^{-4}$ ($\Delta\chi^2=10$: $-9.328\times 10^{-4}$, $\Delta\chi^2=30$: $-1.288\times 10^{-3}$), $\langle x^2 \rangle_{c^-} = -3.554\times 10^{-4}$ (`-6.375e-4`, `-8.799e-4`), crossing $x_0 = 0.3039$; `MBME` yields $\langle x \rangle_{c^-} = -9.046\times 10^{-4}$, $\langle x^2 \rangle_{c^-} = -6.669\times 10^{-4}$, crossing $x_0 = 0.3476$; both approach $c^-/c^+ \to -1$ as $x \to 1$. All four central $\langle x \rangle_{c^+}$ values match `Eq. (A.1)` to $\le 5.2\times 10^{-5}$.
   - `NNPDF40_nnlo_as_01180_charmasy` (`arXiv:2311.00743`, 100 replicas): **not** uniformly positive — positive peak at $x \in [0.15, 0.45]$ (`+0.0171 [+0.0067, +0.0268]` at $x=0.30$, max local pull `+1.78σ` at $x=0.25$; `+2.31σ` with LHCb $Z+D$, `+2.72σ` with EMC), crossing zero at $x_0 = 0.476$ and turning **negative** at $x \in [0.50, 0.80]$ (`-0.00286` at $x=0.60$, $c^-/c^+ = -0.436$, matching `MBMC`'s `-0.467` sign at $x=0.60$). Global moments: $\langle x \rangle_{c^-} = +3.079\times 10^{-3}\;[-0.161, +6.070]\times 10^{-3}$ (`pull=+0.99σ`, 4FNS $Q=1.65\text{ GeV}$), $\langle x^2 \rangle_{c^-} = +7.819\times 10^{-4}\;[-3.019, +17.02]\times 10^{-4}$ (`pull=+0.78σ`); in 3FNS ($Q=1.51\text{ GeV}$), $\langle x^2 \rangle_{c^-} = +8.396\times 10^{-4}\;[-13.66, +30.87]\times 10^{-4}$ (`pull=+0.38σ`).
   - **Cross-determination tension** on $\langle x \rangle_{c^-}$ and $\langle x^2 \rangle_{c^-}$ between `NNPDF4.0` and `CT18FC MBMC/MBME` is only **$z = 0.65\text{–}1.15\sigma$**, reflecting partial cancellation across $x_0 = 0.476$ and enlarged $\Delta\chi^2 = 10\text{–}30$ tolerance (`arXiv:2407.07944`).

3. **36/36 zero-residual SymPy proofs (`data/symbolic_proofs.json`), 80-dps `mpmath` / 50-digit Arb certification (`data/arb_cert_results.json`), legacy archive audit (`data/legacy_archive_summary.json`), and PNG-verified primary-source audit (`data/primary_source_audit.json`):**
   - Exact `BHPS` (1980) closed forms: $\langle x^0 \rangle = 1$, $\langle x \rangle = 2/7$, $\langle x^2 \rangle = 5/49$.
   - Exact proof that the legacy `solve.cpp` Beta family (`32,768/32,768` rows) has strictly negative $\langle x^1 \rangle = -(b+1)/[2(a+b+2)(a+b+5/2)] < 0$ for all $a>-1, b>-1$, and that its $x=u^6$ midpoint rule degrades to $2.50\times 10^{-6}$ sum-rule error at $a \approx -0.85$.
   - Primary-source audit (`18/22` calc matches, `4` PNG-verified discrepancies, `9` manual notes):
     - `CALC-08` & `CALC-09` (`arXiv:1311.1578`, Table III, p. 48): printed `effective mass model` normalization constants $A = 1.052\times 10^2$ and $\bar A = 4.160\times 10^0$ are off by **`100×`** (exact $1.0539\times 10^4$) and **`1,000×`** (exact $4.1581\times 10^3$).
     - `CALC-16` (`arXiv:2003.01078`, Eqs. `(11)–(15)` & Fig. 3, pp. 7–8): verbatim evaluation at printed $\tau=5$, $c_5=0.018(3)$, $\alpha(0)=-2.066$, $a=0.480$ yields $\langle x \rangle_{c-\bar c} = +7.010\times 10^{-4}\pm 1.168\times 10^{-4}$ (`1.49×` printed `0.00047(15)`) and peak $+0.00534$ at $x=0.515$ (`>2×` Fig. 3's $\sim +0.0024$ near $x\sim 0.41$).
     - `CALC-21` (`arXiv:2311.00743`, Table I, p. 8): the 12 listed dataset rows sum to `4267` vs printed `Total = 4616` (`349` data points omitted from the breakdown).
     - Version note (`MAN-08`): `arXiv:2003.01078v1` HTML dropped the minus sign on $\mu_M^c$; the latest PDF (PLB 808) restores $\mu_M^c = -0.00127(38)_{\rm stat}(5)_{\rm sys}$.

## Repository Structure

- `src/charm_asym_solver.cpp` — Zero-warning ISO C++17 deterministic solver (3-loop `MVV 2004` baseline, BHPS, HLM, LFHQCD, legacy Beta benchmark, LO $Z+c$ EW factor).
- `src/lhapdf_extract.cpp` — Zero-warning ISO C++17 multi-subgrid `lhagrid1` reader with log-bicubic interpolation (used externally against `CT18FC` and 6 `NNPDF4.0` sets; zero raw grids stored here).
- `src/exact_symbolic_proofs.py` — 36/36 zero-residual SymPy proofs.
- `src/arb_certify.py` — 80-dps `mpmath` / 50-digit Arb (`python-flint`) outward-rounded certification & C++17 cross-check.
- `src/audit_lhapdf.py` — Verifies derived `data/lhapdf_summary.json` invariants, `Eq. (A.1)` matches, replica quantile ordering, pulls, and cross-model z-scores.
- `src/audit_legacy.py` — Read-only forensic audit of the legacy `32,768`-row synthetic archive (zero raw rows redistributed).
- `src/audit_primary_sources.py` — Computed primary-source audit (zero hardcoded booleans).
- `src/audit_behring_2025.py` — Live 80-dps `mpmath` verification of `arXiv:2512.13508` Sec. 3.1 Eqs. `(16)–(17)` odd-$N$ moments, sign-flip scales $Q_{\rm flip}$, and derived matching-$Q^2$ audit vs. Slurm-evaluated `OME.f` (zero third-party source redistributed).
- `src/tamper_suite.py` — 30/30 real physics/math + manifest tamper rejection tests.
- `src/build_manifest.py` — Deterministic SHA-256 manifest builder & verifier.
- `data/*.json` — Deterministic solver & audit outputs (original derived summaries only).
- `proof.md` — Full mathematical derivations, tables, primary-source audit, and scope boundaries.
- `log.md` — Chronological engineering log including caught bugs and failed initial Slurm runs.
- `trace/events.jsonl` — Redacted `pc-trace/1` session tool trace.
- `verify.sh` — Fully offline, self-contained verification runner (`python3 -O` & `PYTHONOPTIMIZE=1` refusal, zero-warning C++17 build + byte-identical replay, all checks including `arXiv:2512.13508` Eq. `(16)–(17)` audit, `30/30` tamper rejections, secret/forbidden-file leak scan, `PYC_COUNT=0`).

## Reproduce

```bash
bash verify.sh
```

Requires `g++` (ISO C++17), `python3` with `sympy`, `mpmath`, and `python-flint`. Zero network access and zero external files are needed.
