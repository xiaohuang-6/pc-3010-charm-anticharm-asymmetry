# PC-003010: Sign, Bjorken-x profile, and magnitude of the nonperturbative charm-anticharm asymmetry in the nucleon

**Claim:** `partial result` (re-analysis of 7 official LHAPDF6 collaboration PDF ensembles from `arXiv:2211.01387` and `arXiv:2311.00743`, plus new quantitative cross-determination tension, scale-labeled 3-loop radiative baseline separation, analytic MBM/BHPS/LFHQCD certification, legacy synthetic archive audit, and PNG-verified primary-source audit). Does **not** claim as new the negative MBM asymmetry/moments already reported in `arXiv:2211.01387`, the positive $x\sim 0.3$ valence peak already reported in `arXiv:2311.00743`, a $\ge 3\sigma$ determination of the sign or magnitude of $c^-(x,\mu) \equiv c(x,\mu)-\bar c(x,\mu)$, or a physical-point continuum-extrapolated lattice QCD calculation of $\langle x^2 \rangle_{c^-}$ (the latter two remain open).

## Key Findings

1. **Exact 3-loop perturbative radiative baseline separated and cross-validated:**
   - Charge-odd $c^-(x,\mu)$ vanishes identically at $\mu = m_c$ through NNLO ($\mathcal{O}(\alpha_s^2)$) and is first generated at 3-loop ($\mathcal{O}(\alpha_s^3)$) via the $d^{abc}d_{abc}/N_c = 40/9$ non-singlet splitting kernel $P_{\rm ns}^{(2){\rm s}}(x)$ (`MVV 2004` Eq. `(4.24)`; `Catani et al. 2004` Eqs. `(18)–(23)`).
   - Above the small-$x$ node ($x_0 \approx 0.0017\text{–}0.0036$), the radiative baseline is **strictly negative**:
     - Production `NNPDF40_nnlo_as_01180` ($c=\bar c$ at $Q_0=1.65\text{ GeV}$, 100 replicas, `p_pos = 0.00`, `pull = -81.4`): $\langle x \rangle_{c^-}^{\rm pert} = -6.026\times 10^{-5}$ ($Q^2=20\text{ GeV}^2$), $-7.157\times 10^{-5}$ ($Q=100\text{ GeV}$); $\langle x^2 \rangle_{c^-}^{\rm pert} = -6.630\times 10^{-6}$ ($Q^2=20\text{ GeV}^2$), $-6.649\times 10^{-6}$ ($Q=100\text{ GeV}$); single crossing $x_0 = 0.00264$ ($Q^2=20$), $0.00165$ ($Q=100$).
     - Independent C++17 `MVV 2004` + 1-loop RG baseline (real `CT18FC` valence, $Q_0=1.27\text{ GeV}$): $\langle x \rangle_{c^-}^{\rm pert} = -9.70\times 10^{-5}$ ($Q^2=20$), $-9.83\times 10^{-5}$ ($Q=100$); $\langle x^2 \rangle_{c^-}^{\rm pert} = -1.08\times 10^{-5}$ ($Q^2=20$), $-9.24\times 10^{-6}$ ($Q=100$).
   - Per-baseline, scale-labeled $|\langle x^2 \rangle_{c^-}|$ ratios (full table in `proof.md` Sec. 1.1):
     - Against `NNPDF40_nnlo_as_01180`: low-scale/model candidates (`CT18FC MBMC` $1.265\text{ GeV}$ through `HLM MBMC` $C^{(0)}=2.4\%$) are **`53.5×–127.3×`** larger (matched high-scale `MBMC`/`MBME`/`charmasy`: **`37.4×–87.3×`** at $Q^2=20\text{ GeV}^2$, **`23.4×–53.4×`** at $Q=100\text{ GeV}$).
     - Against `CT18FC` real-valence `MVV 2004`: low-scale/model candidates are **`32.9×–91.4×`** larger (specifically, `MBMC` $1.265\text{ GeV}$ vs. `MVV` $Q^2=20\text{ GeV}^2$ is **`32.9×`**, vs. $Q=100\text{ GeV}$ is **`38.5×`**; matched high-scale: **`23.0×–53.6×`** at $Q^2=20\text{ GeV}^2$, **`16.8×–38.4×`** at $Q=100\text{ GeV}$).
     - Peak $|xc^-(x)|$ at $x=0.25\text{–}0.30$: `NNPDF4.0 charmasy` ($1.65\text{ GeV}$) is `282×–515×` (`Q^2=20`) / `326×–634×` (`Q=100`) above `NNPDF40_nnlo_as_01180`, and `321×–553×` (`Q=1.65`) / `231×–440×` (`Q=100`) above `CT18FC MVV` (matched $Q^2=20$: `238×–370×` vs. `NNPDF40_nnlo_as_01180`; matched $Q=100$: `178×–234×` vs. `NNPDF40_nnlo_as_01180`, `126×–162×` vs. `CT18FC MVV`).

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
- `src/tamper_suite.py` — 28/28 real physics/math + manifest tamper rejection tests.
- `src/build_manifest.py` — Deterministic SHA-256 manifest builder & verifier.
- `data/*.json` — Deterministic solver & audit outputs (original derived summaries only).
- `proof.md` — Full mathematical derivations, tables, primary-source audit, and scope boundaries.
- `log.md` — Chronological engineering log including caught bugs and failed initial Slurm runs.
- `trace/events.jsonl` — Redacted `pc-trace/1` session tool trace.
- `verify.sh` — Fully offline, self-contained verification runner (`python3 -O` & `PYTHONOPTIMIZE=1` refusal, zero-warning C++17 build + byte-identical replay, all checks, `28/28` tamper rejections, secret/forbidden-file leak scan, `PYC_COUNT=0`).

## Reproduce

```bash
bash verify.sh
```

Requires `g++` (ISO C++17), `python3` with `sympy`, `mpmath`, and `python-flint`. Zero network access and zero external files are needed.
