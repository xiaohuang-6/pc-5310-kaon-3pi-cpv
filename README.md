# PC-5310 — Partial result: Exact charge-1 $3\pi$ isospin & CP-slope theorems, relativistic $S$-wave three-body integral equation, and forensic audit of synthetic archive

**Problem:** `PC-005310` — *Lattice-QCD prediction of direct CP violation in charged kaon decays to three pions* (open; `high_energy` / `beyond-the-standard-model`).

**Claim type:** **`partial result`**. `PC-005310` remains **open**: this repository contains **no lattice QCD gauge ensembles, no finite-volume weak-operator correlators $\langle 3\pi, L \vert \mathcal{H}_W \vert K, L \rangle$, no coupled-channel $I=1,2$ three-body $K$-matrices $\mathcal{K}_{\mathrm{df},3}^{[I]}$, and no first-principles QCD prediction of $A_g^C$ or $A_g^N$**.

---

## Summary of What Is Proved, Fixed, and Verified

1. **Theorem 1 — Charge-1 three-pion isospin algebra and source-typo audit (`arXiv:2101.10246`).**
   - Exact orthogonality $\mathcal{R}_1^T \mathcal{R}_1 = I_6$ ($\lvert\det\mathcal{R}_1\rvert = 1$, max error `2.22e-16`), exact $S_3$ irrep reduction into $\mathbf{1}\oplus\mathbf{2}\oplus\mathbf{1}\oplus\mathbf{2}$ (`2.22e-16`), and exact recovery of Eqs. (3.30)–(3.31) for $\mathcal{T}^{+00}$ and $\mathcal{T}^{-++}$ (`1.11e-16`).
   - Documents a LaTeX subscript typo in the arXiv source of `arXiv:2101.10246` Eq. (C.10) (`\label{eq:R1def}`): the 6th RHS entry prints `\ket{\chi_2}_2^+` instead of `\ket{\chi_2}_1^+`.

2. **Theorem 2 — Direct CP-violation slope asymmetry, three no-go limits, and LO ChPT verification.**
   - Proves the exact linear Dalitz-slope asymmetry formula $A_g = (g^+ - g^-)/(g^+ + g^-)$ and three exact no-go limits ($A_g = 0$ identically): (a) single weak phase, (b) single strong phase, and (c) the single-isospin isotropic $s$-wave truncation of `arXiv:2101.10246` Sec. 2.5 (even with multiple weak operators and momentum-dependent $\mathcal{L}^{\mathsf{iso}}(k)$).
   - Verifies the exact pure-octet ($\Delta I = 1/2$, $G_{27} = G_E = 0$) LO ChPT limit $g_N^{\mathrm{LO}}/g_C^{\mathrm{LO}} = -2$ and $B_C = B_N = 0$ identically.
   - Reproduces the published LO ChPT expressions of `hep-ph/0309172` (`eq:gLOeff`, `tabLO`, `ACBC`, `ANBN`) and reconciles the factor-of-2 / naming convention trap between `arXiv:0705.4180` ($\Delta g_{\mathrm{NA48}} = g^+ - g^-$, $A_g = \Delta g_{\mathrm{NA48}}/(2g)$) and `hep-ph/0309172` ($\Delta g_{C,N} = (g^+ - g^-)/(g^+ + g^-) = A_g^{C,N}$).
   - Verifies exact isospin-symmetric Dalitz-plot symmetry $\langle y \rangle = 0$ (so pure linear-slope CP violation gives zero total rate asymmetry $\Delta\Gamma = 0$ in the symmetric limit).

3. **Forensic Audit & Theorem 3 — Repair of archived synthetic benchmark (`archive/solve.cpp`, `archive/results_0..3.json.gz`).**
   - Full 4-shard audit (`4 x 8,192 = 32,768` rows, `0` non-finite, exact SHA-256 manifest) and full 32,768-row replay (`max_abs <= 1e-12`, `max_rel <= 1.13e-10` due to 11-digit printing).
   - Identifies 7 defects: unweighted OLS ignoring $17.8\times$ heteroscedastic variance growth and $\rho = 0.36$ compound-symmetry correlation; unmodeled second excited state ($2.4 d$) and $\pm 20\%$ gap mismatch; missing CRN across `t = 0..3`; redundant inner Monte Carlo ($R = 32768$) for linear Gaussian estimators; small-$d$ ill-conditioning ($\mathrm{Var}(\hat r_{\mathrm{OLS}}) = \Theta(\sigma^2 / h^2)$); unchecked `argv` / non-portable `<bits/stdc++.h>` / `-Wmisleading-indentation` warning; and the fundamental physics gap ($x = 10^{-3}$ is $\sim 42\times$ larger than SM $\lvert A_g^C\rvert \approx 2.4\times 10^{-5}$).
   - Proves exact closed-form conditional moments, Gauss–Markov GLS optimality (`mean(Var_OLS/Var_GLS) = 1.6968`, strictly `> 1` on all `32,768` rows), linear MMSE bound, and the unidentifiable systematic offset floor ($\mathbb{E}[\mathrm{MSE}] \ge \sigma_{\mathrm{off}}^2$). To resolve SM $\lvert A_g^C\rvert = 2.4\times 10^{-5}$ at $3\sigma$ requires $\sigma_{\mathrm{off}} \le 8.0\times 10^{-6}$ ($25\times$ tighter than the archive's $\sigma_{\mathrm{off}} = 2.0\times 10^{-4}$).
   - **Lineage disclosure:** `archive/solve.cpp` shares the multi-problem benchmark wrapper with Physics Commons `#4355` (`PC-6580`, accepted), `#6177` (`PC-212`, not-accepted), and `#6174` (`PC-190`, not-accepted).

4. **Theorem 4 — Relativistic $S$-wave three-body FSI integral equation and CLS E250 kinematics.**
   - Solves the exact covariant $S$-wave ladder equation (`arXiv:1504.04248`, `arXiv:2010.09820`, `arXiv:2101.10246`) using composite Gauss–Legendre quadrature split at the two-pion threshold cusp $k_{2\mathrm{th}}$, with independent Python verification.
   - Certifies the exact no-exchange analytic limit ($G_S = 0$, error `0.0`), exact three-body optical theorem $-\operatorname{Im} F_3^{\infty,\mathsf{iso}} = \frac{1}{12}\int d\mathrm{LIPS}_3\,\lvert\mathcal{S}\{\mathcal{L}^{\mathsf{iso}}\}\rvert^2$ (to `1.00e-7` for $I=2$ and `7.23e-6` for $I=0$ at `N_per_seg = 200`), cutoff-scheme sensitivity ($H_\alpha$ shifts $\operatorname{Re} F_3^{\infty,\mathsf{iso}}$ by `3.4x` while preserving the optical identity), exact pole-subtracted Cauchy-PV two-body bound-state unitarity control (`ma_HS = 2`, relative error `1.11e-15` at `E = 2.85 m` and `8.35e-16` at `E = 2.95 m`), and the free rest-frame $3\pi$ spectrum on CLS E250 (`M_pi = 130 MeV`, `M_K = 500 MeV`, `M_pi L = 4.05` from `arXiv:2502.14348` Table I: `E_0/M_pi = 3.000`, `E_1/M_pi = 4.692`, showing `M_K/M_pi = 3.846` sits inside the gap and illustrating why moving frames from `arXiv:2211.10126` or tuned volumes are needed).

---

## Disclosures: Approximations, Scaling, Noise, Cutoffs, Drift, and Open Gaps

- **No QCD ensembles:** Neither `archive/solve.cpp` nor `solve_fixed.cpp` generates lattice gauge configurations, quark propagators, $\Delta S = 1$ weak matrix elements, or physical $I=1,2$ $3\pi$ finite-volume spectra.
- **Single-channel isotropic $S$-wave FSI only:** The `fsi3` module solves single-channel identical-scalar isotropic $S$-wave equations with constant-$a_0$ effective-range-expansion inputs ($M_\pi a_0^{(2)} = -0.0444$, $M_\pi a_0^{(0)} = +0.220$ from `arXiv:1107.6001` Table `tab:a0a2`). It does **not** include coupled channels (`{(\pi\pi)_2\pi, \sigma\pi, \rho\pi}`), $\sigma/f_0(500)$ or $\rho(770)$ dynamics, higher partial waves ($\ell \ge 1$), non-isotropic $d$-doublet amplitudes, or $\mathcal{K}_{\mathrm{df},3}^{[1,2]}$.
- **Scheme dependence:** $\mathcal{L}^{\mathsf{iso}}$ and $\operatorname{Re} F_3^{\infty,\mathsf{iso}}$ depend on the smooth cutoff $H_\alpha$ (explicitly quantified across $\alpha \in \{-0.20, 0.00, 0.25\}$); cancellation requires matching $\mathcal{K}_{\mathrm{df},3}$ to finite-volume spectra.
- **Synthetic archive parameters:** `archive/solve.cpp` fixes `x = 0.001`, `l = {4,6,8,10}`, `d in [0.028, 0.147]`, `h/d in [0.8, 1.2]`, `sigma = 1.5e-4 * 2^t`, `rho = 0.36`, `alpha_sn = 0.24`, `sigma_a = 0.004`, `sigma_b = 0.0015`, `sigma_off = 0.0002` (illustrative only; `run.sbatch` is omitted because it contains account/filesystem paths, and all its run parameters are recorded here: 4 array tasks `t=0..3`, `n=8192` rows/task, `R=32768` pseudoexperiments/row, `128` OpenMP threads).
- **Isospin symmetry & QED off:** All results assume $m_u = m_d$ and $\alpha_{\mathrm{em}} = 0$ (no $\pi^+$–$\pi^0$ cusp or radiative corrections).
- **ChPT comparison inputs:** LO ChPT comparison uses `m_K+ = 493.677 MeV`, `m_pi+ = 139.57018 MeV` (and cross-checks isospin-averaged `m_pi = 138.039 MeV` in `mavg_check`), `F_0 = 87.7 MeV`, `Re G_8 = 6.8`, `G_27 = 0.48`, `Im tau = -6.05e-4` verbatim from `hep-ph/0309172`. Published NLO/experimental benchmarks quoted in `sm_offset_floor` are copied verbatim from `hep-ph/0309172`, `arXiv:0705.4180`, and `arXiv:1107.6001`.
- **Monte Carlo and quadrature residual drift:** Replay of `archive/solve.cpp` agrees to `max_rel <= 1.13e-10` (11-digit printing / libm rounding). MC variance cross-check (`R = 131,072`) agrees with exact formulas to `< 0.5%`. Exact `solve_fixed.cpp` benchmark sums use fixed 64-block reduction and are byte-identical across `OMP_NUM_THREADS=4` and `32`.
- **Remaining gap for full `PC-005310`:** Full lattice-QCD calculation of $\langle 3\pi, L \vert \mathcal{H}_W \vert K, L \rangle$ for all $\Delta S = 1$ operators in multiple volumes and moving frames, physical $I=1,2$ $3\pi$ spectra and coupled-channel $\mathcal{K}_{\mathrm{df},3}^{[1,2]}$, continuum/chiral/finite-volume extrapolations, and propagation of all systematic uncertainties into $A_g^C$ and $A_g^N$.

---

## Repository Contents

- `archive/solve.cpp`, `archive/results_0..3.json.gz`, `archive/problem.json`, `archive/README.md`, `archive/stage.txt` — original archived benchmark and outputs (deterministic `gzip -n -9`).
- `solve_fixed.cpp.gz` — repaired, warning-free (`-Wall -Wextra -Werror`) C++17+OpenMP solver (all 4 modules).
- `summary.json` — deterministic JSON output from `./solve_fixed --mode all`.
- `proof.md` — full mathematical derivations, forensic audit, convention table, and exact numerical tables.
- `verify.py` — pure-stdlib Python 3 verifier (7 check groups + 14 adversarial tamper tests).
- `verify.sh` — end-to-end deterministic reproduction & verification script.
- `check_output.txt` — captured stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `manifests/archive_manifest.json`, `manifests/sha256_manifest.json` — SHA-256 digests.
- `log.md` — dated chronological work log.
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (docs/data).

---

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

`verify.sh` decompresses `solve_fixed.cpp.gz`, compiles it with `g++ -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp`, runs `--mode all`, checks byte-identical equality against `summary.json`, executes `verify.py` (including all 14 tamper tests), and checks `PYC_COUNT=0`. Two consecutive runs produce byte-identical stdout matching `check_output.txt`.

---

## Primary References Opened

1. M. T. Hansen, F. Romero-López, and S. R. Sharpe, *Decay amplitudes to three hadrons from finite-volume matrix elements*, JHEP **04** (2021) 113, `arXiv:2101.10246`, DOI: `10.1007/JHEP04(2021)113`.
2. S. R. Sharpe, *Three-particle scattering amplitudes from lattice QCD*, PoS LATTICE2025 **021** (2026), `arXiv:2601.04147`.
3. F. Müller, J.-Y. Pang, A. Rusetsky, and J.-J. Wu, *Three-particle Lellouch–Lüscher formalism in moving frames* (2023), `arXiv:2211.10126`.
4. S. M. Dawid et al., *QCD predictions for physical multimeson scattering amplitudes*, Phys. Rev. Lett. **135**, 021903 (2025), `arXiv:2502.14348`.
5. M. T. Hansen and S. R. Sharpe, *Expressing the three-particle finite-volume spectrum in terms of the three-to-three scattering amplitude*, Phys. Rev. D **92**, 114509 (2015), `arXiv:1504.04248`, DOI: `10.1103/PhysRevD.92.114509`.
6. A. W. Jackura, R. A. Briceño, S. M. Dawid, M. H. E. Islam, and C. McCarty, *Solving relativistic three-body integral equations in the presence of bound states* (2020), `arXiv:2010.09820`.
7. V. Cirigliano, G. Ecker, H. Neufeld, A. Pich, and J. Portolés, *Kaon decays in the Standard Model*, Rev. Mod. Phys. **84**, 399 (2012), `arXiv:1107.6001`, DOI: `10.1103/RevModPhys.84.399`.
8. E. Gámiz, J. Prades, and I. Scimemi, *Charged kaon $K \to 3\pi$ CP violating asymmetries at NLO in CHPT*, JHEP **10** (2003) 042, `hep-ph/0309172`, DOI: `10.1088/1126-6708/2003/10/042`.
9. S. Balev (NA48/2 Collaboration), *Search for direct CP-violation in $K^\pm \to 3\pi$ decays by NA48/2* (2007), `arXiv:0705.4180`, DOI: `10.1142/9789812790873_0160`.
