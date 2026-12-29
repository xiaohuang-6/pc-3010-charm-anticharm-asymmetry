# Engineering and Verification Log (PC-003010)

Chronological record of research, implementation, caught bugs, failed runs, and final Slurm verification.

## 1. Discovery & Collision Verification
- Read `PC-3010` (`PC-003010`) metadata from `queue_66.json` and legacy `jobs/PC-3010/problem.json`, `README.md`, `solve.cpp`, and `run.sbatch`.
- Live GitHub collision checks (`OpenRSI-Foundation/physics-commons`, both REST `search/issues` `per_page=100` and GraphQL `search`):
  - Exact `PC-3010` / `PC-003010`: `0` solution issues (`acc=0, active=0`). One closed formatting challenge `#6674` (`type:challenge`, `challenge-upheld`) flagging `$p\!+\!\!^{20}\!N\!e$` KaTeX notation in `arXiv:2406.03943`'s title (normalized as `$p+{}^{20}\mathrm{Ne}$` here).
  - Broad `"intrinsic charm" OR "charm-anticharm"`: only `#6674` and `#11663` (`PC-1499`, symmetric total charm $c^+$, distinct problem).
  - Note: initial REST `search/issues` hit the shared 30/min search rate limit (`HTTP 403`) once before resetting cleanly; subsequent REST + GraphQL checks succeeded.

## 2. Primary Sources & Official LHAPDF6 Grids
- Downloaded (strictly outside `repo/`, zero redistribution) 13 PDFs (`1311.1578`, `1707.00657`, `2003.01078`, `2208.08372`, `2211.01387`, `2211.11633`, `2311.00743`, `2406.03943`, `2410.00187`, `2501.02507`, `2505.14494`, `hep-ph/0403192`, `hep-ph/0404240`) and arXiv HTMLs for cross-checking. Discarded wrong arXiv hit `2403.00366` (unrelated psychology paper) after inspecting its HTML title before downloading.
- Downloaded 7 official collaboration LHAPDF6 tarballs (`CT18FC`, `NNPDF40_nnlo_as_01180_charmasy`, `_EMC`, `_LHCbZD`, `_mc_1p38`, `_mc_1p64`, baseline `NNPDF40_nnlo_as_01180`), all strictly outside `repo/`.
- Checked HTTP `200` on all 15 cited arXiv & LHAPDF URLs.
- Caught LaTeXML HTML vs latest-PDF differences before finalizing claims:
  - `arXiv:2003.01078v1` HTML dropped the minus sign on $\mu_M^c = 0.00127(38)(5)$; the latest PDF (PLB 808) restores $\mu_M^c = -0.00127(38)(5)$ and shifts equation numbers by `+1`. Recorded accurately as `CALC-15` match + `MAN-08`.
  - `arXiv:2311.00743v1` HTML rendered `DIC NC (collider)`; the latest PDF correctly prints `DIS NC (collider)` and uses `Eq. (B1)`. Recorded as `MAN-02`.

## 3. Caught Code & Math Bugs (Fixed Prior to Final Run)
- `src/exact_symbolic_proofs.py`: removed duplicate `SYM-16` block before running; replaced `sp.beta` with positive symbols `(z_p, r_p)` in `SYM-23` to avoid unevaluated `Abs(r/z)`; added `rewrite(sp.gamma)` + `expand_func` in `check_zero` so `SYM-25`/`SYM-26` gamma ratios collapse identically to `0`.
- `src/charm_asym_solver.cpp`: removed unused `ZETA2` constant and unused `Pns0_mellin` helper to pass `-Wall -Wextra -Wpedantic -Werror`.
- `src/audit_lhapdf.py`: added explicit `cm["pns2s_tilde_mellin"]["N2"] < 0` and `N3 < 0` check so tamper test `T28` genuinely fails on a sign flip.
- `src/arb_certify.py`: caught `pns_N1..N5 = "nan"` in first completed run `64089161` caused by `mp.quad` hitting endpoint `u=0` (`log(0)^4 - 2*log(0)^3 = inf - inf = nan`) and Python `nan > max_rel` evaluating to `False`. Fixed by adding endpoint guard `x <= 0 or x >= 1`, `method="gauss-legendre"`, `assert mp.isfinite(ref_val)`, `assert abs(p1_mp) < 1e-3`, and `allow_nan=False` in `json.dumps`.

## 4. Slurm Run History (`-A m5446 -C cpu -q shared -c 2 --mem=1905M`, zero GPU)
- `64087112` (`pc3010-pdf`): cancelled while pending after consolidating PDF extraction into bundled prep script.
- `64087475` (`pc3010-prep`, packed onto `debug` `64088167`): extracted all 13 PDF text files, then failed (`RC=1`, `27s`) because Ghostscript 10+ rejected `runpdfbegin` under `-dSAFER`.
- `64088404` (`pc3010-p2`): rendered 14 PNGs directly via `-dFirstPage/-dLastPage`, unpacked all 7 LHAPDF6 tarballs, built both ISO C++17 solvers with zero warnings, ran `charm_asym_solver` and `lhapdf_extract` twice byte-identically (`601` `.dat` files), then failed (`RC=1`, `96s`) at SymPy `SYM-23`.
- `64088750` (`pc3010-pyb`): failed (`RC=1`, `8s`) at SymPy `SYM-25` (`gamma(a+5/2)` unexpanded).
- `64088984` (`pc3010-pyb`): failed (`RC=1`, `5s`) at SymPy `SYM-25` (`gammasimp` after `expand`).
- `64089161` (`pc3010-pyb`): `COMPLETED` (`0:0`, `45s`) — `36/36` SymPy zero residuals, `LHAPDF_AUDIT_OK`, `LEGACY_AUDIT_OK`, `PRIMARY_AUDIT_OK 18/22`, `MANIFEST_BUILT`, `28/28` tamper rejections; inspection caught `pns_N1..N5 = nan` in `arb_cert_results.json`.
- `64089311` (`pc3010-arb`): `COMPLETED` (`0:0`, `51s`, `nid004082`) — `ARB_CERT_OK dps=80 arb=50 max_rel_err=3.068e-13 pns_N1=0.000310962219075 lf_m0=2.36814668766e-89`, all `pns_N1..N5` finite (`allow_nan=False`).
- Subsequent double-run verification and remote clean-clone replay IDs are recorded in the final Submission Issue Notes.

## 5. Revision 1 (`needs-changes` Review on `#12280`)
- Addressed all three reviewer points from comment `8178317391`:
  1. Explicitly separated prior results (`arXiv:2211.01387` negative MBM asymmetry/moments; `arXiv:2311.00743` positive $x \sim 0.3$ peak near $2\sigma$ and tiny perturbative component) from new contributions here (cross-determination tension $z = 0.65\text{–}1.15\sigma$ and high-$x$ sign match, quantitative scale-labeled radiative baseline separation across both ensembles, `36/36` SymPy + Arb/mpmath proofs, legacy `32,768`-row audit, and PNG-verified primary-source discrepancy audit), and framed all LHAPDF6 extractions as a re-analysis of those public PDF sets.
  2. Fixed `proof.md` Sec. 1 and the `src/charm_asym_solver.cpp` line 180 comment to remove the stray $1/N_f$ prefactor from the definition of $K(Q, Q_0; N_f) \equiv \int_{Q_0^2}^{Q^2} \frac{dq^2}{q^2}(\alpha_s/4\pi)^3$, placing the $1/N_f$ factor from `hep-ph/0404240` Eq. `(15)` explicitly in the formula for $c^-_N(Q^2)$ where it cancels $N_f$ in $P_{\rm ns}^{(2){\rm s}} = N_f \tilde P_{\rm ns}^{(2){\rm s}}$. Clarified `SYM-08` `b0` notation vs. `SYM-09`–`SYM-10`. Zero numerical change to `data/charm_model_results.json`.
  3. Replaced the pooled `53×–126×` (and `100×–600×`) shorthand in `proof.md` and `README.md` with per-baseline, scale-labeled tables covering both `NNPDF40_nnlo_as_01180` and real-`CT18FC`-valence `MVV 2004` at $Q^2=20\text{ GeV}^2$ and $Q=100\text{ GeV}$ (including `MBMC` $1.265\text{ GeV}$ vs. `CT18FC MVV` $Q^2=20\text{ GeV}^2$ $= 32.9\times$, plus matched high-scale comparisons and peak ratios at $x=0.25, 0.30$).
- Rebuilt `manifest.json` and re-ran Slurm double-run + remote clean-clone replay (job IDs recorded in updated `#12280` Notes).

## 6. Revision 2 (`needs-changes` Review on `#12280`, comment `8183135940`)
- Privately fetched `arXiv:2512.13508` (Behring, Blümlein, De Freitas, von Manteuffel, Schneider & Schönwald, DESY 25-185, 15 Dec 2025, CC BY 4.0) outside `repo/`, inspected Sec. 2 Eq. `(15)`, Sec. 3.1 Eqs. `(16)–(18)`, Sec. 4 Eq. `(51)` & Fig. 3 (PNG-rendered), and evaluated its ancillary `OME.f` on Slurm:
  - `64138148` (packed `64138580`, `nid006159`): failed fast (`RC=1`) on two Fortran 77 column-72 wraps in our wrapper `eval_ome.f`.
  - `64138600` (packed `64138666`, `nid004499`, `8s`, `RC=0`): verified $\hat\gamma_{qq}^{\rm NS, s, (2)}/N_f = -2\tilde P_{\rm ns}^{(2)\rm s}$ pointwise and at `N=3,5`; hit `hplog5` endpoint `NaN` for `x>=0.25` in unguarded convolution.
  - `64138749` (packed `64138962`, `nid007043`, `7s`, `RC=0`): strict endpoint guards produced clean zero-`NaN` `N=1..5` moments, 800-point table, real `CT18FC` $\Sigma^-$ full-vs-log-only convolutions (`Q^2=4,20,30,100 GeV^2` and `m_c=1.27` up to `Q=100 GeV`), and `NNPDF40_nnlo_as_01180` mem0 matching-$Q^2$ checks.
- Added self-contained `src/audit_behring_2025.py` (80-dps `mpmath` verification of Eqs. `(16)–(17)` odd $N=3,5,7$, cross-check vs. `OME.f` `< 1e-11`, exact $Q_{\rm flip}^{(N=2,3)}$ scales), `data/behring_2025_ome_audit.json`, and tamper tests `T29`–`T30` (`30/30` total). Zero third-party Fortran source redistributed in `repo/`.
- Updated `proof.md`, `README.md`, and live `#12280` body: cited `arXiv:2512.13508`, removed every claim that the constant massive OME is unevaluated/open, relabeled `MVV`/`NNPDF4.0` baselines as evolution-only (logarithmic), withdrew unqualified "exact"/"strictly negative" baseline claims and low-scale evolution-only ratios, compared directly with Fig. 3 at matching $Q^2=4,30,100\text{ GeV}^2$, and stated explicitly what our radiative baseline adds beyond `arXiv:2512.13508`.
