# PC-003010 Proof, Methodology, and Primary-Source Audit

**Problem:** Sign, Bjorken-$x$ profile, and magnitude of the nonperturbative charm–anticharm asymmetry $c^-(x,\mu) \equiv c(x,\mu) - \bar c(x,\mu)$ in the proton (https://openrsi.foundation/openrsi-physics/#commons/p/PC-003010).

**Classification:** `partial result`.

**Novelty vs. re-analysis scope:** This submission builds on, and does **not** claim as new, results already established in `arXiv:2211.01387` (`CT18FC`, which already reports negative high-$x$ $c^-(x, Q_0)$ with $c^-/c^+ \to -1$, negative asymmetric moments $\langle x^{1,2} \rangle_{c^-}$ for the meson-baryon models in Fig. 2, and the $\langle x \rangle_{c^+}$ values in Eq. `(A.1)`) or `arXiv:2311.00743` (`NNPDF4.0`, which already reports a positive valence charm peak near $x \sim 0.3$ at slightly below $2\sigma$, the zero-integral sum rule, stability across 3FNS/4FNS and $m_c$ variants, and the qualitative statement that the 3-loop perturbative valence component is tiny). All numerical moments, $xc^-(x,Q)$ profiles, zero crossings, pulls, and replica bands extracted from the public `CT18FC` (12 members) and `NNPDF4.0` (6 sets) LHAPDF6 ensembles are presented strictly as a **re-analysis of those public PDF sets**. The **new contributions** beyond those works are:
1. Quantitative **cross-determination tension** on common integrated moments ($z = 0.65\text{–}1.15\sigma$ between `NNPDF4.0` and `CT18FC MBMC/MBME`) together with the explicit pointwise comparison showing that `NNPDF4.0` turns negative on $x \in [0.50, 0.80]$ (`c^-/c^+ = -0.436` at $x=0.60$, matching `MBMC`'s `-0.467` sign), reconciling the mild moment tension with opposite-sign $D^0/\bar D^0$ predictions in the $x \sim 0.15\text{–}0.45$ window (`arXiv:2406.03943`).
2. Quantitative **3-loop radiative baseline separation** replacing qualitative statements: exact `NNPDF40_nnlo_as_01180` moments, crossing, and replica pulls, cross-checked against an independent ISO C++17 `MVV 2004` Eq. `(4.24)` + 1-loop RG calculation on real `CT18FC` valence PDFs (with 80-dps `mpmath` Mellin moments), plus per-baseline, scale-labeled ratios to candidate nonperturbative moments and peak amplitudes.
3. Machine-checked **symbolic and interval-arithmetic certification** (`36/36` zero-residual SymPy proofs, including the exact theorem that the legacy `solve.cpp` Beta family forces $\langle x^1 \rangle < 0$ for all $a, b > -1$, and 80-dps `mpmath` / 50-digit Arb bounds cross-checked against ISO C++17 to `3.068e-13`).
4. Read-only **forensic audit of the legacy `32,768`-row synthetic archive** (`32,768/32,768` forced-negative rows and $2.499 \times 10^{-6}$ midpoint-rule degradation near $a = -0.85$).
5. Computed, **PNG-verified primary-source discrepancy audit** (`18/22` matches, `4` discrepancies: `CALC-08`, `CALC-09`, `CALC-16`, `CALC-21`; plus LaTeXML HTML vs. latest-PDF version differences `MAN-02`, `MAN-08`).

---

## 1. Non-Singlet QCD Structure and 3-Loop Radiative Baseline

Under charge-conjugation invariance and flavor symmetry of QCD (`hep-ph/0404240`, Eqs. `(9)–(12)`), the quark-quark and quark-antiquark splitting kernels decompose as
$$P_{q_i q_k} = P_{\bar q_i \bar q_k} = \delta_{ik} P_{qq}^V + P_{qq}^S, \qquad P_{q_i \bar q_k} = P_{\bar q_i q_k} = \delta_{ik} P_{q\bar q}^V + P_{q\bar q}^S.$$
The three non-singlet eigenstates $f^{(V)} = \sum_{i=1}^{N_f} (q_i - \bar q_i)$ and $f_{q_i}^{(\pm)} = q_i \pm \bar q_i - \frac{1}{N_f}\sum_j(q_j \pm \bar q_j)$ evolve diagonally with
$$P^{(V)} - P^{(-)} = N_f(P_{qq}^S - P_{q\bar q}^S) = \left(\frac{\alpha_s}{4\pi}\right)^3 P_{\rm ns}^{(2){\rm s}} + \mathcal{O}(\alpha_s^4),$$
which carries the new 3-loop color factor (`hep-ph/0403192`, Sec. 3, $\mathrm{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$, $d^{abc} = 2\,\mathrm{Tr}(\{T^a,T^b\}T^c)$):
$$\frac{d^{abc}d_{abc}}{N_c} = \frac{(N_c^2-1)(N_c^2-4)}{N_c^2}\Big|_{N_c=3} = \frac{40}{9}.$$
All identities above are symbolically certified with zero residual in `SYM-01`–`SYM-14` (`data/symbolic_proofs.json`).

**Exact sign theorem (`SYM-08`–`SYM-10`):** Define $\beta_0(N_f) = 11 - \frac{2}{3}N_f$ (for $C_A = 3$) and $b_0 = \frac{11 C_A - 2 N_f}{12\pi} = \frac{\beta_0(N_f)}{4\pi} > 0$, so that 1-loop running $\frac{d\alpha_s}{d\ln q^2} = -b_0 \alpha_s^2$ is equivalently $\frac{d(\alpha_s/4\pi)}{d\ln q^2} = -\beta_0(N_f)\left(\frac{\alpha_s}{4\pi}\right)^2$. (In `SYM-08`, the symbol `b0` denotes $\beta_0(N_f)$ in $a_s = \alpha_s/(4\pi)$ variables; `SYM-09`–`SYM-10` verify $4\pi b_0 = \beta_0(N_f)$ and $8\pi b_0 = 2\beta_0(N_f)$.) Integrating directly gives
$$K(Q, Q_0; N_f) \equiv \int_{Q_0^2}^{Q^2} \frac{dq^2}{q^2}\left(\frac{\alpha_s(q^2)}{4\pi}\right)^3 = \frac{1}{8\pi b_0}\left[\left(\frac{\alpha_s(Q_0^2)}{4\pi}\right)^2 - \left(\frac{\alpha_s(Q^2)}{4\pi}\right)^2\right] = \frac{1}{2\beta_0(N_f)}\left[\left(\frac{\alpha_s(Q_0^2)}{4\pi}\right)^2 - \left(\frac{\alpha_s(Q^2)}{4\pi}\right)^2\right] > 0 \quad (Q > Q_0),$$
which has **no** $1/N_f$ prefactor and matches `evolution_kernel_K`, `K_from_alphas_table`, and `K_evol_mp` verbatim. Using `hep-ph/0404240` Eqs. `(15)` and `(19)–(23)`, the factor of $1/N_f$ enters the formula for $c^-$ and cancels against the overall $N_f$ in $P_{\rm ns}^{(2){\rm s}}(x) = N_f \tilde P_{\rm ns}^{(2){\rm s}}(x)$ (where $\tilde P_{\rm ns}^{(2){\rm s}} \equiv P_{\rm ns}^{(2){\rm s}}/N_f$ is `hep-ph/0404240` Eq. `(18)` divided by $N_f$). Starting from $c^-(x, m_c) = 0$ (exact through NNLO matching in standard 4FNS schemes), the leading radiative asymmetry is
$$c^-_N(Q^2) = \frac{1}{N_f}\left(\frac{U_N^{(V)}(Q; Q_0)}{U_N^{(-)}(Q; Q_0)} - 1\right)(u^{(V)} + d^{(V)})_N(Q^2) = \frac{1}{N_f}\,K(Q, Q_0; N_f)\,P_{{\rm ns}, N}^{(2){\rm s}}\,(u^{(V)} + d^{(V)})_N(Q^2) = K(Q, Q_0; N_f)\,\tilde P_{{\rm ns}, N}^{(2){\rm s}}\,(u^{(V)} + d^{(V)})_N(Q^2).$$
Across multiple flavor thresholds ($N_f = 3, 4, 5$), the code sums the threshold-matched segment integrals into $K_{\rm eff}(Q, Q_0) = \sum_{N_f} K(Q_{\rm hi}^{(N_f)}, Q_{\rm lo}^{(N_f)}; N_f)$ (without $1/N_f$) and multiplies by $\tilde P_{{\rm ns}, N}^{(2){\rm s}}$. Because $u^{(V)} + d^{(V)} > 0$ at $N=2, 3$ and $\tilde P_{{\rm ns}, N}^{(2){\rm s}} < 0$ for all $N \ge 2$ (`data/charm_model_results.json`), the 3-loop radiative baseline yields strictly **negative** $\langle x \rangle_{c^-}^{\rm pert}$ and $\langle x^2 \rangle_{c^-}^{\rm pert}$ (positive only at very small $x \lesssim 0.002\text{–}0.004$).

**Validation against `hep-ph/0404240` Eq. `(24)` and production `NNPDF4.0` NNLO:**
- Strange-quark benchmark ($Q_0=0.51\text{ GeV} \to Q^2=20\text{ GeV}^2$, `GRV98_proxy` valence): $K_{\rm eff} = 9.373\times 10^{-5}$, $\langle x(s-\bar s) \rangle = -2.730\times 10^{-4}$ (same sign and order of magnitude as printed $\approx -5\times 10^{-4}$).
- `MVV 2004` Eq. `(4.24)` $\tilde P_{\rm ns}^{(2){\rm s}}$ Mellin sum rule: $N=1$ residual $= +3.110\times 10^{-4}$ (matching MVV's stated sub-permille approximation accuracy), $N=2$: $-7.347830011739$, $N=3$: $-3.163560414593$, $N=4$: $-1.672430246698$, $N=5$: $-1.021634580411$ (`80`-dps `mpmath` values recorded in `data/arb_cert_results.json`).
- **Independent production NNLO check (`NNPDF40_nnlo_as_01180`, 100 replicas, $c^-(Q_0=1.65\text{ GeV}) = 0$):**
  - $Q = 1.65\text{ GeV}$: $\langle x \rangle_{c^-} = +6.8\times 10^{-11}$, $\langle x^2 \rangle_{c^-} = +1.4\times 10^{-11}$.
  - $Q^2 = 20\text{ GeV}^2$: $\langle x \rangle_{c^-} = -6.026\times 10^{-5}\;[-6.100,-5.952]\times 10^{-5}$ (`p_pos=0.00`, `pull=-81.44`), $\langle x^2 \rangle_{c^-} = -6.630\times 10^{-6}\;[-6.711,-6.546]\times 10^{-6}$ (`pull=-80.35`), unique zero crossing $x_0 = 0.002642$.
  - $Q = 100\text{ GeV}$: $\langle x \rangle_{c^-} = -7.157\times 10^{-5}\;[-7.244,-7.069]\times 10^{-5}$, $\langle x^2 \rangle_{c^-} = -6.649\times 10^{-6}\;[-6.730,-6.565]\times 10^{-6}$, unique zero crossing $x_0 = 0.001654$.
  - Real `CT18FC` valence + `MVV 2004` Eq. `(4.24)` ($Q_0=1.27\text{ GeV}$, $m_b=4.75\text{ GeV}$): $Q^2=20\text{ GeV}^2$ gives $\langle x \rangle_{c^-}=-9.70\times 10^{-5}$, $\langle x^2 \rangle_{c^-}=-1.08\times 10^{-5}$; $Q=100\text{ GeV}$ gives $-9.83\times 10^{-5}$, $-9.24\times 10^{-6}$.
- **Scope note on 3-loop matching:** Standard 4FNS boundary matching at $\mu=m_c$ gives $c^-(x,m_c)=0$ through NNLO ($\mathcal{O}(\alpha_s^2)$). The non-logarithmic constant 3-loop massive operator matrix element $A_{Qq}^{(3),{\rm odd}}$ is a separate $\mathcal{O}(\alpha_s^3(m_c))$ boundary term not computed separately here; the evolution baseline above represents the leading logarithmic $\mathcal{O}(\alpha_s^3 \ln(Q^2/m_c^2))$ radiative contribution (and is directly matched by `NNPDF4.0`'s production NNLO grid above $Q_0=1.65\text{ GeV}$).

### 1.1 Scale-Labeled Comparison of Radiative Baselines vs. Nonperturbative Candidates

Because the two radiative baselines differ in input scale and valence PDFs (`NNPDF40_nnlo_as_01180`: $\langle x^2 \rangle_{c^-}^{\rm pert} = -6.630\times 10^{-6}$ at $Q^2=20\text{ GeV}^2$, $-6.649\times 10^{-6}$ at $Q=100\text{ GeV}$; real-`CT18FC`-valence `MVV 2004` + 1-loop RG: $-5.452\times 10^{-6}$ at $Q=1.65\text{ GeV}$, $-1.080\times 10^{-5}$ at $Q^2=20\text{ GeV}^2$, $-9.238\times 10^{-6}$ at $Q=100\text{ GeV}$), ratios $|\langle x^2 \rangle_{c^-}^{\rm cand}| / |\langle x^2 \rangle_{c^-}^{\rm pert}|$ must be quoted separately for each baseline with explicit scales:

| Candidate $\langle x^2 \rangle_{c^-}$ (scale) | Value | vs. `NNPDF40` sym ($Q^2=20\text{ GeV}^2$) | vs. `NNPDF40` sym ($Q=100\text{ GeV}$) | vs. `CT18FC MVV` ($Q^2=20\text{ GeV}^2$) | vs. `CT18FC MVV` ($Q=100\text{ GeV}$) |
|---|---:|---:|---:|---:|---:|
| `CT18FC MBMC` ($Q=1.265\text{ GeV}$, 3FNS) | `-3.554e-4` | `53.6×` | `53.5×` | `32.9×` | `38.5×` |
| `Sufian LFHQCD` (verbatim model) | `+5.281e-4` | `79.7×` | `79.4×` | `48.9×` | `57.2×` |
| `CT18FC MBME` ($Q=1.265\text{ GeV}$, 3FNS) | `-6.669e-4` | `100.6×` | `100.3×` | `61.8×` | `72.2×` |
| `NNPDF40 charmasy` ($Q=1.65\text{ GeV}$, 4FNS) | `+7.819e-4` | `117.9×` | `117.6×` | `72.4×` | `84.6×` |
| `NNPDF40 charmasy` ($Q=1.51\text{ GeV}$, 3FNS) | `+8.396e-4` | `126.6×` | `126.3×` | `77.8×` | `90.9×` |
| `HLM MBMC` ($C^{(0)}=2.4\%$ model) | `-8.440e-4` | `127.3×` | `126.9×` | `78.2×` | `91.4×` |
| **Matched high-scale:** `CT18FC MBMC` ($Q^2=20\text{ GeV}^2$) | `-2.478e-4` | `37.4×` | — | `23.0×` | — |
| **Matched high-scale:** `CT18FC MBMC` ($Q=100\text{ GeV}$) | `-1.555e-4` | — | `23.4×` | — | `16.8×` |
| **Matched high-scale:** `CT18FC MBME` ($Q^2=20\text{ GeV}^2$) | `-4.569e-4` | `68.9×` | — | `42.3×` | — |
| **Matched high-scale:** `CT18FC MBME` ($Q=100\text{ GeV}$) | `-2.846e-4` | — | `42.8×` | — | `30.8×` |
| **Matched high-scale:** `NNPDF40 charmasy` ($Q^2=20\text{ GeV}^2$) | `+5.787e-4` | `87.3×` | — | `53.6×` | — |
| **Matched high-scale:** `NNPDF40 charmasy` ($Q=100\text{ GeV}$) | `+3.552e-4` | — | `53.4×` | — | `38.4×` |

(Note: the earlier shorthand `$53\times\text{–}126\times$` referred only to low-scale/model candidates divided by the `NNPDF40_nnlo_as_01180` baseline; dividing those same low-scale/model candidates by the `CT18FC MVV` baseline yields `$32.9\times\text{–}91.4\times$`, and comparing at matched $Q^2=20\text{ GeV}^2$ or $Q=100\text{ GeV}$ reduces the ratios further because DGLAP evolution damps high-$x$ moments. At $Q=1.65\text{ GeV}$ vs. `CT18FC MVV` at $Q=1.65\text{ GeV}$, `MBMC` ($1.265\text{ GeV}$) is `65.2×` and `NNPDF40 charmasy` ($1.65\text{ GeV}$) is `143.4×`. Larger `HLM MBME` / `δ`-function values at $C^{(0)}=2.4\%$ reach `169×–347×`.)

Similarly, for the `NNPDF40 charmasy` peak $|xc^-(x)|$ at $x = 0.25$ and $x = 0.30$:
- Low-scale peak (`Q=1.65 GeV`: `+0.01621`, `+0.01712`) vs. `NNPDF40_nnlo_as_01180`: `282×` ($x=0.25$) and `515×` ($x=0.30$) at $Q^2=20\text{ GeV}^2$; `326×` and `634×` at $Q=100\text{ GeV}$.
- Low-scale peak (`Q=1.65 GeV`) vs. `CT18FC MVV`: `321×` ($x=0.25$) and `553×` ($x=0.30$) at $Q=1.65\text{ GeV}$; `231×` and `440×` at $Q=100\text{ GeV}$.
- Matched high-scale comparisons: at $Q^2=20\text{ GeV}^2$ (`+0.01368`, `+0.01229`) vs. `NNPDF40_nnlo_as_01180` gives `238×` ($x=0.25$) and `370×` ($x=0.30$); at $Q=100\text{ GeV}$ (`+0.00884`, `+0.00631`) gives `178×` and `234×` vs. `NNPDF40_nnlo_as_01180`, and `126×` and `162×` vs. `CT18FC MVV`.

---

## 2. Re-analysis of 7 Official LHAPDF6 Ensembles (`CT18FC` & `NNPDF4.0`)

The underlying negative MBM asymmetry/moments (`CT18FC`) and positive valence peak near $x \sim 0.3$ (`NNPDF4.0`) were established by `arXiv:2211.01387` and `arXiv:2311.00743`, respectively. The tables below present our independent **re-analysis** of their released LHAPDF6 grids using a zero-warning ISO C++17 multi-subgrid `lhagrid1` reader (`src/lhapdf_extract.cpp`) with log-bicubic interpolation (verified against bilinear interpolation on `CT18FC MBMC`: rel. diff $1.01\times 10^{-3}$) across **7 official ensembles** (all 601 `.dat` member files; zero raw grid files redistributed in this repository). Second full extraction run was byte-identical.

### 2.1 Integrated Moments (reference scales near $m_c$)

| Ensemble / Model | Scale $Q$ [GeV] | $\langle x \rangle_{c^+}$ | $\langle x \rangle_{c^-}$ | $\langle x^2 \rangle_{c^-}$ | Crossing(s) $x_0$ |
|---|---:|---:|---:|---:|---|
| `CT18FC BHPS3` ($\Delta\chi^2=0$) | `1.265` (3FNS) | `0.00475` | `0.000` | `0.000` | none |
| `CT18X BHPS3` ($\Delta\chi^2=0$) | `1.265` (3FNS) | `0.00408` | `0.000` | `0.000` | none |
| `CT18FC MBMC` ($\Delta\chi^2=0,10,30$) | `1.265` (3FNS) | `0.00566` (`0.01015, 0.01401`) | `-5.200e-4` (`-9.328e-4, -1.288e-3`) | `-3.554e-4` (`-6.375e-4, -8.799e-4`) | `0.3039` |
| `CT18FC MBME` ($\Delta\chi^2=0,10,30$) | `1.265` (3FNS) | `0.00606` (`0.01020, 0.01242`) | `-9.046e-4` (`-1.522e-3, -1.854e-3`) | `-6.669e-4` (`-1.122e-3, -1.366e-3`) | `0.3476` |
| `NNPDF40 charmasy` (100 rep, 3FNS) | `1.51` | `0.0027 [-0.0001, 0.0072]` | `+3.311e-3 [-8.75e-4, +8.84e-3]` (`+0.68σ`) | `+8.396e-4 [-1.37e-3, +3.09e-3]` (`+0.38σ`) | `0.0055, 0.044, 0.132, 0.576` |
| `NNPDF40 charmasy` (100 rep, 4FNS) | `1.65` | `0.0059 [0.0034, 0.0087]` | `+3.079e-3 [-1.61e-4, +6.07e-3]` (`+0.99σ`) | `+7.819e-4 [-3.02e-4, +1.70e-3]` (`+0.78σ`) | `0.0047, 0.036, 0.110, 0.476, 0.847` |
| `NNPDF40 charmasy+EMC` (100 rep) | `1.65` | `0.0089 [0.0068, 0.0107]` | `+4.894e-3 [+1.80e-3, +8.43e-3]` (`+1.48σ`) | `+1.157e-3 [+5.84e-5, +2.21e-3]` (`+1.08σ`) | `0.0033, 0.503, 0.886` |
| `NNPDF40 charmasy+LHCbZD` (84 rep) | `1.65` | `0.0050 [0.0026, 0.0078]` | `+2.761e-3 [-3.72e-5, +5.96e-3]` (`+0.92σ`) | `+6.796e-4 [-1.82e-4, +1.67e-3]` (`+0.73σ`) | `0.0036, 0.044, 0.110, 0.486, 0.886` |
| `NNPDF40 charmasy` $m_c=1.38$ | `1.65` | `0.0060 [0.0032, 0.0089]` | `+3.445e-3 [+4.32e-4, +6.56e-3]` (`+1.12σ`) | `+7.758e-4 [-1.48e-4, +1.98e-3]` (`+0.73σ`) | `0.0028, 0.029, 0.098, 0.487, 0.873` |
| `NNPDF40 charmasy` $m_c=1.64$ | `1.65` | `0.0064 [0.0036, 0.0093]` | `+2.876e-3 [-4.66e-4, +6.17e-3]` (`+0.87σ`) | `+7.279e-4 [-3.27e-4, +1.73e-3]` (`+0.71σ`) | `0.089, 0.487, 0.855` |
| `HLM MBMC` (`C^(0)=2.4%`, exact $A$) | $\sim m_c$ | `0.01345` | `-1.234e-3` | `-8.440e-4` | `0.3040` |
| `HLM MBME` (`C^(0)=2.4%`, exact $A$) | $\sim m_c$ | `0.01663` | `-2.464e-3` | `-1.823e-3` | `0.3479` |
| `HLM δ-fn` (`C^(0)=2.4%`, exact $A$) | $\sim m_c$ | `0.01654` | `-3.139e-3` | `-2.304e-3` | `0.3603` |
| `Sufian LFHQCD` (Eqs. `(11)–(14)`, exact) | model | n/a | `+7.010e-4 ± 1.168e-4` | `+5.281e-4 ± 0.880e-4` | `0.3646` |
| `NNPDF40` ($c=\bar c$ baseline, 100 rep) | `100.0` | `0.0402 [0.0389, 0.0417]` | `-7.157e-5 [-7.24e-5, -7.07e-5]` (`-81.4σ`) | `-6.649e-6 [-6.73e-6, -6.57e-6]` (`-80.3σ`) | `0.00165` |

### 2.2 Bjorken-$x$ Profile $x c^-(x, Q)$ and Ratio $c^-/c^+$

| $x$ | `NNPDF4.0` ($1.65\text{ GeV}$) | 68% CL | pull | `MBMC` ($1.265$) | `MBME` ($1.265$) | `LFHQCD` (verbatim) | `NNPDF4.0` sym ($100$) | `MVV 2004` ($100$) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `0.001` | `-2.787e-3` | `[-8.27e-3, +2.53e-3]` | `-0.52` | `+2.094e-9` | `+8.587e-13` | `-1.318e-10` | `+1.232e-4` | `+1.385e-4` |
| `0.010` | `+1.190e-4` | `[-1.28e-2, +2.05e-2]` | `+0.01` | `+2.878e-6` | `+3.576e-8` | `-1.787e-7` | `-5.524e-4` | `-7.688e-4` |
| `0.100` | `-2.712e-4` | `[-1.12e-2, +9.52e-3]` | `-0.03` | `+7.060e-4` | `+5.450e-4` | `-3.481e-4` | `-2.969e-4` | `-4.020e-4` |
| `0.200` | `+1.143e-2` | `[+3.33e-3, +1.90e-2]` | `+1.46` | `+1.253e-3` | `+3.169e-3` | `-2.279e-3` | `-9.076e-5` | `-1.255e-4` |
| `0.250` | `+1.621e-2` | `[+6.46e-3, +2.47e-2]` | **`+1.78`** | `+8.438e-4` | `+3.541e-3` | `-2.983e-3` | `-4.981e-5` | `-7.017e-5` |
| `0.300` | `+1.712e-2` | `[+6.69e-3, +2.68e-2]` | `+1.70` | `+6.894e-5` | `+2.340e-3` | `-2.529e-3` | `-2.698e-5` | `-3.891e-5` |
| `0.400` | `+9.233e-3` | `[+4.51e-4, +1.75e-2]` | `+1.08` | `-1.670e-3` | `-2.959e-3` | `+1.863e-3` | `-7.404e-6` | `-1.137e-5` |
| `0.500` | `-2.409e-3` | `[-7.34e-3, +3.75e-3]` | `-0.43` | `-2.436e-3` | `-6.027e-3` | `+5.285e-3` | `-1.758e-6` | `-2.951e-6` |
| `0.600` | `-2.861e-3` | `[-6.37e-3, +3.39e-4]` | `-0.85` | `-1.938e-3` | `-4.385e-3` | `+3.796e-3` | `-3.329e-7` | `-6.260e-7` |
| `0.700` | `-6.995e-4` | `[-2.45e-3, +6.00e-4]` | `-0.46` | `-9.317e-4` | `-1.527e-3` | `+1.114e-3` | `-4.143e-8` | `-9.404e-8` |

Key physical structure:
- **`NNPDF4.0` vs `CT18FC MBM`:** Opposite signs on $x \in [0.30, 0.45]$ (where `NNPDF4.0` peaks at $c^-/c^+ = +1.042$ at $x=0.30$, meaning median $\bar c$ turns slightly negative while `MBMC` crosses zero at $0.304$ and `MBME` at $0.348$), yet **identical negative sign** on $x \in [0.50, 0.80]$ (`c^-/c^+ = -0.436` vs `-0.467` at $x=0.60$).
- **`NNPDF4.0` vs `LFHQCD`:** Exact opposite sign across the entire valence window ($x \in [0.15, 0.45]$ and $x \in [0.50, 0.80]$).
- **Cross-determination z-scores (`data/lhapdf_summary.json`):** `NNPDF4.0 (1.65)` vs `MBMC (1.265)`: $z_{\langle x \rangle} = +1.15$ ($\Delta\chi^2=10$), $+1.12$ ($\Delta\chi^2=30$); $z_{\langle x^2 \rangle} = +1.09$ ($\Delta\chi^2=10$), $+1.01$ ($\Delta\chi^2=30$). `NNPDF4.0 (1.51 3FNS)` vs `MBME` ($\Delta\chi^2=30$): $z_{\langle x \rangle} = +0.85$, $z_{\langle x^2 \rangle} = +0.65$.
- **Why LHCb $p+{}^{20}\mathrm{Ne}$ (`2406.03943`) sees opposite-sign $D^0/\bar D^0$ predictions:** Backward-rapidity $g^* c \to g c$ probes $x \sim 0.15\text{–}0.45$, where $c^-/c^+$ is strongly positive in `NNPDF4.0` (`+0.52` to `+1.04`) and negative/small in `CT18FC MBM` (`+0.19` to `-0.17`).

---

## 3. Exact Symbolic Theorems (`SYM-01`–`SYM-36`) and Legacy Synthetic Archive Audit

All 36 SymPy proofs evaluate to exact residual `0` (`data/symbolic_proofs.json`):
- **BHPS (1980) closed forms (`SYM-15`–`SYM-17`):** For $f_{\rm BHPS}(x) = 600 x^2[(1-x)(x^2+10x+1)+6x(x+1)\ln x]$, $\langle x^0 \rangle = 1$, $\langle x \rangle = 2/7$, $\langle x^2 \rangle = 5/49$. Thus at $P_{\rm IC} = 1\%$, $P_c = 2 \times 0.01 \times \frac{2}{7} = 0.5714\%$, matching `arXiv:1311.1578` Sec. VI.1.
- **Legacy `solve.cpp` theorem (`SYM-23`–`SYM-26`):** For $f_{a,b}(x) = x^a(1-x)^b[B(a+1,b+1)^{-1} - \sqrt{x}\,B(a+3/2,b+1)^{-1}]$:
  1. Unique zero crossing $x_0 = (r/z)^2 \in (0,1)$,
  2. $\langle x^0 \rangle = 0$,
  3. $\langle x^1 \rangle = -\frac{b+1}{2(a+b+2)(a+b+5/2)} < 0$ **identically for all** $a>-1, b>-1$.
- **Single-crossing sign theorem (`SYM-32`–`SYM-34`):** Any continuous zero-integral $c^-(x)$ with unique crossing $x_0$ satisfies $\langle x^n \rangle_{c^-} = \int_0^1 (x^n - x_0^n)c^-(x)\,dx$, strictly sharing the sign of $c^-(x)$ for $x > x_0$.
- **Legacy archive forensic audit (`data/legacy_archive_summary.json`, `32,768` rows, `solve.cpp` SHA-256 `a57e09be...afa8`):** `32,768/32,768` rows have negative $\langle x^1 \rangle$, measured $\langle x^1 \rangle$, and residual number above $x_{\rm cut}$ (structurally incapable of representing `NNPDF4.0` or `LFHQCD`); worst sum-rule residual is $2.499\times 10^{-6}$ at $a = -0.84963$ because the $x = u^6$ midpoint rule with $l=65{,}536$ converges only as $\mathcal{O}(l^{-6(a+1)}) \approx \mathcal{O}(l^{-0.90})$ near $a = -0.85$. All `probe` values match exact $(r/z)^2$ to $\le 9.85\times 10^{-11}$ (11-digit formatting).

---

## 4. Computed Primary-Source Audit (`18/22` match, `4` PNG-verified discrepancies, `9` manual notes)

Every printed equation number and table entry below was checked on Ghostscript-rendered PNGs of the actual arXiv PDFs (`data/primary_source_audit.json`):

1. **`CALC-08` & `CALC-09` (`arXiv:1311.1578`, Table III, p. 48 — PNG verified):** In the `effective mass model` column, printed normalization constants are $A = 1.052\times 10^2$ and $\bar A = 4.160\times 10^0$, whereas exact $1/B(\alpha+1,\beta+1)$ gives **$1.0539\times 10^4$** (`100×` larger) and **$4.1581\times 10^3$** (`1,000×` larger). The `confining` (`172.0, 74.04`) and `δ function` (`2.638e5, 2.463e4` at $x_B=0.57, x_M=0.81$) columns match exact values to $\le 0.03\%$.
2. **`CALC-16` (`arXiv:2003.01078`, Eqs. `(11)–(15)` & Fig. 3, pp. 7–8 — PNG verified):** Evaluating Eqs. `(11)–(13)` verbatim at printed $\tau=5$, $c_{\tau=5}=0.018(3)$, $\alpha(0)=-2.066$, $a=0.480$ yields $\langle x \rangle_{c-\bar c} = +7.010\times 10^{-4}\pm 1.168\times 10^{-4}$ (`1.49×` printed Eq. `(15)` `0.00047(15)`), trough $-0.00300$ at $x=0.259$, crossing $x_0=0.365$, and peak $+0.00534$ at $x=0.515$ (`>2×` Fig. 3's plotted peak $\sim +0.0024$ near $x \sim 0.41$ and crossing $\sim 0.25$). The `mpmath` 80-dps sum rule gives $\langle x^0 \rangle = 2.37\times 10^{-89}$. Sensitivity scan shows $\alpha(0) \approx -0.5\text{ to }0.0$ lowers the peak to $+0.0020\text{–}+0.0029$ and $\langle x \rangle_{c-\bar c}$ to $4.69\times 10^{-4}\text{–}5.68\times 10^{-4}$, suggesting the authors' plotting routine may have used a different effective intercept/normalization than printed Eq. `(14)` (cause unverified; reported neutrally as a parameter-to-output discrepancy). Note also that `arXiv:2003.01078v1` HTML omitted the minus sign on $\mu_M^c$, whereas the latest PDF (PLB 808, p. 6) restores $\mu_M^c = -0.00127(38)_{\rm stat}(5)_{\rm sys}$ (`CALC-15` match, `MAN-08`).
3. **`CALC-21` (`arXiv:2311.00743`, Table I, p. 8 — PNG verified):** The 12 listed dataset rows sum to `4267`, whereas printed `Total = 4616` (`349` data points omitted from the row breakdown). The latest PDF correctly prints `DIS NC (collider)` (arXiv v1 HTML rendered `DIC NC`; `MAN-02`), and p. 2 literally prints `"Upon allowing for a vanishing valence xc^- component"` (`MAN-01`).
4. **Additional verified matches:** `MVV 2004` Eq. `(4.20)` $D_2^s/n_f = 6.89182$ (`CALC-01`), $D_3^s/n_f = 178.031$ (`CALC-02`); `Catani et al. 2004` Eq. `(18)` integral $= +3.11\times 10^{-4}$ (`CALC-03`) and Eq. `(24)` strange benchmark (`CALC-04`); `CT18FC` Eq. `(A.1)` all 4 central $\langle x \rangle_{c^+}$ values (`CALC-17`–`CALC-20`); `NNPDF4.0` $\Delta\chi^2 = (1.162-1.151)\times 4616 = 50.78 \approx 50$ (`CALC-22`).
5. **Other notable manual items (`MAN-03`–`MAN-09`):** `arXiv:2410.00187` Ref. `[4]` prints `2406.039943` (extra `9`); `arXiv:2501.02507` Eq. `(10)` prints `= C_{ccbar}` instead of `= 1` and Sec. 6 writes `$G_E^p(Q^2)$` instead of `$G_E^c(Q^2)$`; `arXiv:2406.03943` inline isotope notation normalized here as `$p+{}^{20}\mathrm{Ne}$` (per PC-3010 challenge `#6674`); `NNPDF40_nnlo_as_01180_charmasy_LHCbZD.info` retains placeholder `Reference: arXiv:xxxx.xxxxxx` and `84` replicas (`QMin = 1.65 GeV`); LHCb Run 3 (`arXiv:2505.14494`, $\sqrt{s}=13.6\text{ TeV}$) sees no significant $D^0, D^+, D_s^+$ production asymmetries for $2.5 < p_T < 25\text{ GeV}/c$, $2.0 < \eta < 4.5$.

---

## 5. Honest Open Gaps

Closing `PC-003010` beyond `partial result` requires:
1. A direct physical-point, continuum-extrapolated lattice QCD calculation of $\langle x^2 \rangle_{c^-}$ (twist-2 odd $N=3$ local operator) and/or $x c^-(x,\mu)$ via LaMET/pseudo-PDFs (moving beyond the indirect electromagnetic form-factor + LFHQCD mapping of `arXiv:2003.01078`).
2. Dedicated charge-tagged experimental observables: LHCb Run 3/4/HL-LHC $Z+c$-jet asymmetry $\mathcal{A}_c(y_Z)$ (`arXiv:2311.00743` Eq. `(1)`) and EIC charm-tagged DIS asymmetry $\mathcal{A}_{\sigma^{c\bar c}}(x,Q^2)$ (`arXiv:2311.00743` Eq. `(2)`), together with consistent NNLO $Z+c$ + fragmentation + flavored jet definitions and representative tolerance sampling (`arXiv:2407.07944`).
3. Full N$^3$LO inclusion of the constant charge-odd massive operator matrix element $A_{Qq}^{(3),{\rm odd}}$ alongside 3-loop DGLAP evolution.
