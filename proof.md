# Mathematical Proofs, Forensic Audit, and Exact Checks for PC-005310

**Scope notice.** `PC-005310` asks for a first-principles lattice-QCD prediction of direct CP violation in $K^\pm \to \pi^\pm\pi^+\pi^-$ and $K^\pm \to \pi^\pm\pi^0\pi^0$ using $\Delta S = 1$ weak matrix elements, $I = 1, 2$ three-pion scattering inputs, a three-body finite-volume decay relation, and infinite-volume rescattering equations. **This submission is a `partial result`.** No lattice QCD gauge ensembles, weak-operator correlators $\langle 3\pi, L \vert \mathcal{H}_W \vert K, L \rangle$, or coupled-channel $I = 1, 2$ three-body $K$-matrices $\mathcal{K}_{\mathrm{df},3}^{[I]}$ are produced here; `PC-005310` remains **open**.

What *is* proved and verified rigorously here consists of four theorems and a complete forensic audit:

1. **Theorem 1** (Exact charge-1 three-pion isospin orthogonality, $S_3$ decomposition, and audit of `arXiv:2101.10246` Eq. (C.10)).
2. **Theorem 2** (Exact direct CP-violation linear-slope interference formula, three no-go limits including the isotropic $s$-wave truncation, pure-octet $-2$ ratio, and LO ChPT verification against `hep-ph/0309172`, `arXiv:1107.6001`, and `arXiv:0705.4180`).
3. **Theorem 3** (Exact closed-form moments, Gauss–Markov GLS optimality, small-gap ill-conditioning, unidentifiable offset floor, and SM target-scaling bound for the archived synthetic benchmark `archive/solve.cpp`).
4. **Theorem 4** (Relativistic $S$-wave three-body integral equation: $G = 0$ analytic limit, three-body optical-theorem unitarity identity, two-body bound-state control from `arXiv:2010.09820`, cutoff-scheme sensitivity, and CLS E250 finite-volume spectrum from `arXiv:2502.14348`).

Numerical outputs quoted below are verified verbatim against `summary.json` and `check_output.txt`; no phenomenological fit is claimed as a theorem.

---

## 1. Conventions and Exact Relation Between Literature Definitions

Inconsistent factors of $2$ and signs are a primary source of error across $K \to 3\pi$ and three-body finite-volume papers. We fix conventions explicitly:

| Quantity | Source | Exact definition | Relation to ours |
| --- | --- | --- | --- |
| Dalitz variables | `arXiv:1107.6001` Eqs. (5.42)–(5.43) | $s_i = (k - p_i)^2$, $3s_0 = M_K^2 + \sum_i M_{\pi_i}^2$, $x = (s_2 - s_1)/M_{\pi^+}^2$, $y = (s_3 - s_0)/M_{\pi^+}^2$ | Identical ($p_3$ is the odd pion; $s_3 = (p_1+p_2)^2$ is the identical-pion pair mass squared) |
| Dalitz density | `arXiv:1107.6001` Eq. (5.45) | $\lvert A(s_1,s_2,s_3)/A(s_0,s_0,s_0)\rvert^2 = 1 + g y + h y^2 + k x^2$ | Identical |
| Slope asymmetry | `arXiv:0705.4180` Eq. (1); `arXiv:1107.6001` Eq. (5.52) | $A_g^{C,N} = (g_{C,N}^+ - g_{C,N}^-) / (g_{C,N}^+ + g_{C,N}^-) = \Delta g_{\mathrm{NA48}} / (2 g)$ where $\Delta g_{\mathrm{NA48}} = g^+ - g^-$ | **Trap:** `hep-ph/0309172` Eq. (2.5) writes $\Delta g_{C,N} = (g^+ - g^-)/(g^+ + g^-)$, equal to $A_g^{C,N}$ (NOT $g^+ - g^-$) |
| Rate asymmetry | `hep-ph/0309172` Eq. (2.6) | $\Delta \Gamma_{C,N} = (\Gamma^+ - \Gamma^-) / (\Gamma^+ + \Gamma^-)$ | Identical |
| Weak-angle input | `hep-ph/0309172` Eq. (3.5) | $\operatorname{Im}\tau \equiv -\operatorname{Im}(V_{td}V_{ts}^* / (V_{ud}V_{us}^*)) \approx -(6.05 \pm 0.50)\times 10^{-4}$ | Identical |
| $S$-wave $\pi\pi$ length | `arXiv:1107.6001` Table `tab:a0a2` vs `arXiv:2010.09820` Eq. (3.1) | ChPT/Roy: $q\cot\delta_0 = +1/a_{\mathrm{ChPT}} + \dots$ ($M_\pi a_0^{(0)} = 0.220(5)$, $M_\pi a_0^{(2)} = -0.0444(10)$); HS/Jackura: $q\cot\delta_0 = -1/a_{\mathrm{HS}}$ | **Sign flip:** $a_{\mathrm{HS}} = -a_{\mathrm{ChPT}}$ ($M_\pi a_{\mathrm{HS}}^{(2)} = +0.0444$, $M_\pi a_{\mathrm{HS}}^{(0)} = -0.220$) |
| Two-body amplitude | `arXiv:2010.09820` Eq. (3.1) | $\mathcal{M}_2(k) = 16\pi E_{2,k}^* / (-1/a_{\mathrm{HS}} - i q_{2,k}^*)$ | Identical-particle symmetry factor $1/2$ absorbed in $\rho_2 = q^*/(16\pi E_2^*)$ |
| PV phase space | `arXiv:1504.04248` Eq. (B.6) | $\tilde\rho(P_2) = \frac{1}{16\pi E_2^*}\times (-i q^*)$ for $P_2^2 > 4m^2$; $+\lvert q^*\rvert$ for $0 < P_2^2 \le 4m^2$ | $\rho(k) = H(k)\tilde\rho(P_2(k))$ |
| Exchange kernel | `arXiv:2010.09820` Eqs. (2.4), (2.11) | $G_S(p,k) = -\frac{H(p,k)}{4pk}\log\!\frac{\alpha(p,k)-2pk+i\epsilon}{\alpha(p,k)+2pk+i\epsilon}$, $\alpha = (E-\omega_p-\omega_k)^2 - p^2 - k^2 - m^2$ | Covariant exchange propagator; same on-shell residue as `arXiv:1504.04248` Eq. (81) |

---

## 2. Theorem 1 — Charge-1 Three-Pion Isospin Matrix and `arXiv:2101.10246` Eq. (C.10) Audit

**Statement.** Let $\mathcal{R}_1 \in \mathbb{R}^{6\times 6}$ be the matrix printed in `arXiv:2101.10246` Eq. (C.11) mapping the charge-1 ($I_3 = +1$) three-pion isospin/$S_3$ basis
$$\bigl(\lvert\chi_s\rangle_3^+,\;\lvert\chi_1\rangle_2^+,\;\lvert\chi_2\rangle_2^+,\;\lvert\chi_s\rangle_1^+,\;\lvert\chi_1\rangle_1^+,\;\lvert\chi_2\rangle_1^+\bigr)^T$$
to the definite-charge basis $\bigl(\lvert +00\rangle,\lvert 0+0\rangle,\lvert 00+\rangle,\lvert -++\rangle,\lvert +-+\rangle,\lvert ++-\rangle\bigr)^T$. Then:

1. **Orthogonality.** $\mathcal{R}_1^T \mathcal{R}_1 = \mathcal{R}_1 \mathcal{R}_1^T = I_6$ exactly, with $\lvert\det\mathcal{R}_1\rvert = 1$.
2. **$S_3$ irrep reduction.** Under the Coxeter generators $(12)$ and $(23)$ acting on pion slots $(1,2,3)$,
   $$\mathcal{R}_1^T P_{(12)} \mathcal{R}_1 = \mathrm{diag}(1, D_{(12)}, 1, D_{(12)}), \qquad \mathcal{R}_1^T P_{(23)} \mathcal{R}_1 = \mathrm{diag}(1, D_{(23)}, 1, D_{(23)}),$$
   where $D_{(12)} = \begin{pmatrix}1 & 0\\ 0 & -1\end{pmatrix}$ and $D_{(23)} = \begin{pmatrix}-1/2 & \sqrt{3}/2\\ \sqrt{3}/2 & 1/2\end{pmatrix}$ generate the irreducible 2D standard representation of $S_3$.
3. **Physical amplitude decomposition.** Setting the $\Delta I \ge 5/2$ ($I=3$) amplitude to zero and applying the doublet redundancy relation $\mathcal{T}_{{\sf d},2}^{[I]}(p_1,p_2,p_3) = \frac{1}{\sqrt{3}}\bigl[\mathcal{T}_{{\sf d},1}^{[I]}(p_1,p_2,p_3) + 2\mathcal{T}_{{\sf d},1}^{[I]}(p_1,p_3,p_2)\bigr]$ recovers Eqs. (3.30)–(3.31) of `arXiv:2101.10246` identically:
   $$\mathcal{T}^{+00}(p_1,p_2,p_3) = -\frac{1}{\sqrt{15}}\mathcal{T}_{\sf s}^{[1]}(p_1,p_2,p_3) + \frac{1}{\sqrt{3}}\bigl[\mathcal{T}_{{\sf d},1}^{[1]}(p_1,p_2,p_3)+\mathcal{T}_{{\sf d},1}^{[2]}(p_1,p_2,p_3) + (p_2 \leftrightarrow p_3)\bigr],$$
   $$\mathcal{T}^{-++}(p_1,p_2,p_3) = +\frac{2}{\sqrt{15}}\mathcal{T}_{\sf s}^{[1]}(p_1,p_2,p_3) + \frac{1}{\sqrt{3}}\bigl[\mathcal{T}_{{\sf d},1}^{[1]}(p_1,p_2,p_3)-\mathcal{T}_{{\sf d},1}^{[2]}(p_1,p_2,p_3) + (p_2 \leftrightarrow p_3)\bigr].$$

**Proof.** Direct exact inner products of the columns of Eq. (C.11) (writing $c_1 = 1/\sqrt{15}$, $c_2 = 1/\sqrt{12}$, $c_3 = 1/2$):
- Column norms squared: $(3\cdot 4 + 3\cdot 1)c_1^2 = 15/15 = 1$; $(1+1+4+1+1+4)c_2^2 = 12/12 = 1$; $4 c_3^2 = 1$; $(3\cdot 1 + 3\cdot 4)c_1^2 = 1$; $12 c_2^2 = 1$; $4 c_3^2 = 1$.
- All 15 distinct off-diagonal inner products vanish identically (e.g., $\mathrm{col}_0\cdot\mathrm{col}_3 = (3(-2)+3(2))c_1^2 = 0$; $\mathrm{col}_1\cdot\mathrm{col}_4 = (1+1+4-1-1-4)c_2^2 = 0$; $\mathrm{col}_2\cdot\mathrm{col}_5 = (1+1-1-1)c_3^2 = 0$; the remaining pairs vanish by symmetry of $(1,1,-2)$ and $(1,-1,0)$ against $(1,1,1)$). Hence $\mathcal{R}_1 \in O(6)$ and $\lvert\det\mathcal{R}_1\rvert = 1$.
- $P_{(12)}$ swaps rows $(0,1)$ and $(3,4)$, preserving rows $2,5$; this leaves columns $0,1,3,4$ invariant and negates columns $2,5$. $P_{(23)}$ swaps rows $(1,2)$ and $(4,5)$, preserving rows $0,3$. For any doublet pair $(\mathrm{col}_a, \mathrm{col}_b)$, checking the upper block $(1,1,-2)/\sqrt{12}$ and $(1,-1,0)/2$ gives $P_{(23)}\mathrm{col}_a = (1,-2,1)/\sqrt{12} = -\frac{1}{2}\mathrm{col}_a + \frac{\sqrt{3}}{2}\mathrm{col}_b$ and $P_{(23)}\mathrm{col}_b = (1,0,-1)/2 = \frac{\sqrt{3}}{2}\mathrm{col}_a + \frac{1}{2}\mathrm{col}_b$; the lower block has opposite overall sign on both columns, so the same $D_{(23)}$ acts on it.
- Since $\mathcal{T}_{\sf d}(p_1,p_2,p_3)$ satisfies $\mathcal{T}_{{\sf d},1}(p_1,p_3,p_2) = -\frac{1}{2}\mathcal{T}_{{\sf d},1}(p_1,p_2,p_3) + \frac{\sqrt{3}}{2}\mathcal{T}_{{\sf d},2}(p_1,p_2,p_3)$ (from $D_{(23)}$), solving for $\mathcal{T}_{{\sf d},2}(p_1,p_2,p_3)$ yields $\frac{1}{\sqrt{3}}[\mathcal{T}_{{\sf d},1}(p_1,p_2,p_3) + 2\mathcal{T}_{{\sf d},1}(p_1,p_3,p_2)]$. Substituting into row 0 ($\langle +00\rvert$) gives
  $$\frac{1}{\sqrt{12}}\mathcal{T}_{{\sf d},1} + \frac{1}{2}\cdot\frac{1}{\sqrt{3}}(\mathcal{T}_{{\sf d},1} + 2\mathcal{T}_{{\sf d},1}^{(23)}) = \frac{1}{\sqrt{3}}\bigl[\mathcal{T}_{{\sf d},1}(p_1,p_2,p_3) + \mathcal{T}_{{\sf d},1}(p_1,p_3,p_2)\bigr],$$
  and identically for the $I=2$ piece with $+\frac{1}{\sqrt{3}}$ in row 0 and $-\frac{1}{\sqrt{3}}$ in row 3 ($\langle -++\rvert$). The $I=1$ symmetric term has coefficients $-1/\sqrt{15}$ in row 0 and $+2/\sqrt{15}$ in row 3. $\square$

**Source typo identified (`arXiv:2101.10246` Eq. (C.10)).** In the arXiv LaTeX source of `arXiv:2101.10246` (`3pidecays.tex`, Eq. `\label{eq:R1def}`), the 6th entry of the RHS column vector is printed as `\ket{\chi_2}_2^+`, duplicating the 3rd entry; by Eq. (C.1) and the preceding definitions, it should read `\ket{\chi_2}_1^+`.

---

## 3. Theorem 2 — Direct CP-Violation Slope Asymmetry, No-Go Limits, and LO ChPT Check

**Statement.** Consider charged-kaon decay amplitudes expanded to linear order in the Dalitz variable $y = (s_3 - s_0)/M_{\pi^+}^2$ (with $s_3$ the invariant mass squared of the identical-pion pair):
$$T_\pm(x,y) = a_0^\pm + a_1^\pm y + \mathcal{O}(y^2, x^2), \qquad a_k^\pm = \sum_{\alpha} r_{k\alpha}\,e^{i(\delta_{k\alpha} \pm \phi_{k\alpha})},$$
where $r_{k\alpha} \in \mathbb{R}$, $\delta_{k\alpha}$ are CP-even strong rescattering phases, and $\phi_{k\alpha}$ are CP-odd weak phases. Then:

1. **Exact linear-slope asymmetry formula.** Assuming $a_0^\pm \ne 0$, the exact linear slope is $g^\pm = 2\operatorname{Re}\bigl((a_0^\pm)^* a_1^\pm\bigr)/\lvert a_0^\pm\rvert^2$, and
   $$g^+ - g^- = \frac{2}{\lvert a_0^+\rvert^2 \lvert a_0^-\rvert^2}\Bigl[\lvert a_0^-\rvert^2 \operatorname{Re}\bigl((a_0^+)^* a_1^+\bigr) - \lvert a_0^+\rvert^2 \operatorname{Re}\bigl((a_0^-)^* a_1^-\bigr)\Bigr].$$
   For a two-component decomposition $a_0^\pm = c_0 e^{i\delta_0} + d_0 e^{i(\delta_0' \pm \phi_0)}$, $a_1^\pm = c_1 e^{i\delta_1} + d_1 e^{i(\delta_1' \pm \phi_1)}$ with $\lvert d_k\rvert \ll \lvert c_k\rvert$ ($c_0, c_1 \ne 0$, and assuming $\cos(\delta_1 - \delta_0) \ne 0$):
   $$A_g = \frac{g^+ - g^-}{g^+ + g^-} = \frac{1}{\cos(\delta_1-\delta_0)}\left[-\frac{d_1}{c_1}\sin(\delta_1'-\delta_0)\sin\phi_1 + \frac{d_0}{c_0}\sin(\delta_1+\delta_0'-2\delta_0)\sin\phi_0\right] + \mathcal{O}(d^2).$$
   (Equivalently, by $\sin(\delta_1-\delta_0') + 2\cos(\delta_1-\delta_0)\sin(\delta_0'-\delta_0) = \sin(\delta_1+\delta_0'-2\delta_0)$, the $d_0$ term equals $+\frac{d_0}{c_0}\sin(\delta_1-\delta_0')\sin\phi_0 + \frac{2d_0}{c_0}\cos(\delta_1-\delta_0)\sin(\delta_0'-\delta_0)\sin\phi_0$. As a consistency check, when $\delta_0' = \delta_0$, $\delta_1' = \delta_1$, $d_0/c_0 = d_1/c_1 = r$, and $\phi_0 = \phi_1 = \phi$, the common factor $1 + r e^{\pm i\phi}$ cancels in $a_1^\pm / a_0^\pm$ and the bracket vanishes identically.)
   In particular, when $d_0 = 0$ and $\delta_1 = \delta_0$, $A_g = -(d_1/c_1)\sin(\delta_1'-\delta_0)\sin\phi_1 + \mathcal{O}(d_1^2)$, strictly proportional to $\sin(\Delta\delta)$.
2. **Three exact no-go limits.** $g^+ - g^- = 0$ identically whenever:
   - *(a) Single weak phase:* $\phi_{k\alpha} = \phi$ is independent of $(k,\alpha)$ (overall phase $e^{\pm i\phi}$ cancels in $(a_0^\pm)^* a_1^\pm$ and $\lvert a_0^\pm\rvert^2$).
   - *(b) Single strong phase:* $\delta_{k\alpha} = \delta$ is independent of $(k,\alpha)$ (then $a_k^- = e^{2i\delta}(a_k^+)^*$, so $(a_0^-)^* a_1^- = ((a_0^+)^* a_1^+)^*$ and $\operatorname{Re}$ and $\lvert\cdot\rvert^2$ are strictly invariant).
   - *(c) Isotropic $s$-wave truncation (`arXiv:2101.10246` Sec. 2.5):* if only the constant PV amplitude $A^{\mathsf{iso},[1]}_{\sf s}$ is kept with momentum-independent $\mathcal{L}^{\mathsf{iso}}$, then $a_1^\pm = 0$, giving $g^+ = g^- = 0$ and $\Delta g_C = \Delta g_N = 0$ even in the presence of multiple weak and strong phases. (More generally, with $s_3$-dependent $\mathcal{L}^{\mathsf{iso}}(k_3)$ in a single isospin channel, $a_1^\pm / a_0^\pm = \mathcal{L}'/\mathcal{L}$ still factors out the weak phases of $A^{\mathsf{iso}}$, so the single-channel isotropic approximation still obeys *(a)* for every weak operator ratio and gives $A_g = 0$!)
3. **Pure $\Delta I = 1/2$ octet limit (LO ChPT verification).** Setting $\mathcal{T}^{[2]} = 0$ in Theorem 1 gives $T^{+00} = -S + D$ and $T^{-++} = +2S + D$ with $S = \mathcal{T}^{[1]}_{\sf s}/\sqrt{15}$ and $D = [\mathcal{T}^{[1]}_{{\sf d},1}(123)+\mathcal{T}^{[1]}_{{\sf d},1}(132)]/\sqrt{3}$. At LO ChPT (`hep-ph/0309172` Eq. `gLOCN`) with $G_{27} = G_E = 0$:
   $$g_C^{\mathrm{LO}} = -\frac{3 m_\pi^2}{m_K^2}, \qquad g_N^{\mathrm{LO}} = +\frac{6 m_\pi^2}{m_K^2}, \qquad \frac{g_N^{\mathrm{LO}}}{g_C^{\mathrm{LO}}} = -2 \quad\text{exactly},$$
   and both octet CP-asymmetry coefficients $B_C, B_N$ in `hep-ph/0309172` Eqs. (`ACBC`, `ANBN`) vanish identically at $G_{27} = 0$ because the pure octet sector carries only a single weak structure at LO (an exact instance of no-go *(a)*!). Nonzero direct CP violation in $A_g^{C,N}$ at LO requires interference between $\operatorname{Im} G_8$ (or $\operatorname{Im}(e^2 G_E)$) and $G_{27}$ ($\Delta I = 3/2$).

**Proof.** Expanding $\lvert a_0^\pm + a_1^\pm y\rvert^2 / \lvert a_0^\pm\rvert^2 = 1 + 2\frac{\operatorname{Re}((a_0^\pm)^* a_1^\pm)}{\lvert a_0^\pm\rvert^2} y + \mathcal{O}(y^2)$ yields $g^\pm$ directly. For *(a)*, factoring $e^{\pm i\phi}$ leaves both $\lvert a_0^\pm\rvert^2$ and $(a_0^\pm)^* a_1^\pm$ unchanged. For *(b)*, writing $a_k^\pm = e^{i\delta}\sum_\alpha r_{k\alpha} e^{\pm i\phi_{k\alpha}}$ implies $a_k^- = e^{2i\delta}(a_k^+)^*$, hence $\operatorname{Re}((a_0^-)^* a_1^-) = \operatorname{Re}(a_0^+(a_1^+)^*) = \operatorname{Re}((a_0^+)^* a_1^+)$ and $\lvert a_0^-\rvert^2 = \lvert a_0^+\rvert^2$. For *(c)*, the single-isospin isotropic formula $T^{(u),\mathsf{iso}}(k) = \mathcal{L}^{(u),\mathsf{iso}}(k) \frac{A^{\mathsf{iso}}}{1 + \mathcal{K}_{\mathrm{df},3}^{\mathsf{iso}} F_3^{\infty,\mathsf{iso}}}$ factorizes the weak coupling $A^{\mathsf{iso}}$ independently of $k$, so $\lvert T^+(x,y)\rvert^2 / \lvert T^+(s_0)\rvert^2 = \lvert T^-(x,y)\rvert^2 / \lvert T^-(s_0)\rvert^2$ identically across the entire Dalitz plot! Part 1 linear expansion follows cleanly from $g^\pm = 2\operatorname{Re}(a_1^\pm / a_0^\pm)$:
$$\frac{a_1^\pm}{a_0^\pm} = \frac{c_1}{c_0} e^{i(\delta_1-\delta_0)}\left[1 + \frac{d_1}{c_1}e^{i(\delta_1'-\delta_1\pm\phi_1)} - \frac{d_0}{c_0}e^{i(\delta_0'-\delta_0\pm\phi_0)} + \mathcal{O}(d^2)\right],$$
taking $2\operatorname{Re}(\cdot)$ gives $g^\pm = 2\frac{c_1}{c_0}\bigl[\cos(\delta_1-\delta_0) + \frac{d_1}{c_1}\cos(\delta_1'-\delta_0\pm\phi_1) - \frac{d_0}{c_0}\cos(\delta_1+\delta_0'-2\delta_0\pm\phi_0) + \mathcal{O}(d^2)\bigr]$. Using $\cos(\theta+\phi)-\cos(\theta-\phi) = -2\sin\theta\sin\phi$ in $g^+ - g^-$ and $g^+ + g^- = 4\frac{c_1}{c_0}\cos(\delta_1-\delta_0) + \mathcal{O}(d)$ yields the stated $A_g$ formula directly. (In the equivalent numerator-denominator expansion, $\operatorname{Re}((a_0^\pm)^* a_1^\pm)$ carries $d_0 c_1 \cos(\delta_1 - \delta_0' \mp \phi_0)$, whose $(+)-(-)$ difference is $+2 d_0 c_1 \sin(\delta_1-\delta_0')\sin\phi_0$, combining with the $+4 d_0 c_1 \cos(\delta_1-\delta_0)\sin(\delta_0'-\delta_0)\sin\phi_0$ term from $1/\lvert a_0^\pm\rvert^2$ via $\sin(\delta_1-\delta_0') + 2\cos(\delta_1-\delta_0)\sin(\delta_0'-\delta_0) = \sin(\delta_1+\delta_0'-2\delta_0)$.) Part 3 follows by direct substitution of $G_{27} = G_E = 0$ into `hep-ph/0309172` Eqs. (`gLOCN`, `ACBC`, `ANBN`). $\square$

---

## 4. Forensic Audit of `archive/solve.cpp` and Theorem 3 (Closed-Form Statistics, Gauss–Markov BLUE, Ill-Conditioning, and Offset Floor)

### 4.1 Line-by-line audit of `archive/solve.cpp`

`archive/solve.cpp` is a multi-problem synthetic benchmark driver (`id` selects `4010`, `6580`, `212`, `2359`, `190`, `4629`, `13916`, `5310`). For `id = 5310`, lines 18 and 24–25 set:
- $d = 0.35\,(0.08 + 0.34\,U) \in [0.028, 0.147]$, $h = d\,(0.8 + 0.4\,U') \in [0.8d, 1.2d]$,
- $x = 10^{-3}$, $\mathrm{scale} = 1$, $a \sim \mathcal{N}(0, 0.004^2)$, $b \sim \mathcal{N}(0, 0.0015^2)$, $\mathrm{off} \sim \mathcal{N}(0, 0.0002^2)$,
- $\sigma = 1.5\times 10^{-4}\cdot 2^t$ ($t \in \{0,1,2,3\}$), four time separations $\ell_j = 4 + 2j$ ($j = 0,1,2,3$, i.e. $\{4,6,8,10\}$),
- $v_j = x + \mathrm{off} + a e^{-d\ell_j} + b e^{-2.4 d\ell_j}$, $w_j = \sigma e^{0.24(\ell_j - 4)}$,
- $R = 32768$ correlated Gaussian draws $\varepsilon_j = w_j(0.6 z + 0.8 g_j)$ with $z, g_j \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0,1)$.

**Identified defects:**
1. **Unweighted OLS ignores heteroscedastic S/N and correlation (statistical bug).** Line 30 uses $c_j^{\mathrm{OLS}} = (s_2 - s_1 u_j)/(4 s_2 - s_1^2)$ ($s_1 = \sum u_j$, $s_2 = \sum u_j^2$, $u_j = e^{-h\ell_j}$), ignoring both $w_j = \sigma e^{0.24(\ell_j-4)}$ (a $4.22\times$ std / $17.8\times$ variance ratio from $\ell=4$ to $\ell=10$) and the compound-symmetry correlation $\rho = 0.6^2 = 0.36$.
2. **Unmodeled second excited state and mismatched gap (model bias).** Only $u_j = e^{-h\ell_j}$ is projected out, leaving leakage from both $a e^{-d\ell_j}$ (because $h \ne d$) and $b e^{-2.4 d\ell_j}$.
3. **No common random numbers (CRN) across noise levels $t=0..3$.** Line 12 seeds with `(id<<32)+(t<<24)+i`, so the 4 tasks draw independent nuisance ensembles rather than paired comparisons.
4. **Redundant inner Monte Carlo loop.** Because $\hat p$ and $\hat r$ are *linear* in Gaussian noise, their conditional expectations and variances have exact closed forms; $R = 32768$ draws per row adds sampling noise $\mathrm{SD}(s^2/\sigma^2) = \sqrt{2/(R-1)} \approx 0.78\%$ needlessly.
5. **Small-$d$ ill-conditioning.** Scaling $d$ by $0.35$ makes $e^{-h\ell_j}$ nearly collinear with $1$ on $\ell \in \{4,6,8,10\}$, inflating $\mathrm{Var}(\hat r)$ as $\Theta(\sigma^2 / h^2)$.
6. **Code hygiene defects.** Unchecked `argv[1..3]` access (segfault if `< 4` args), non-portable `#include<bits/stdc++.h>`, undocumented magic `test = argc > 4` flag, shadowing/overwriting loop variable `y` (line 30) so plateau uses $j=3$ implicitly, and GCC `-Wmisleading-indentation` warning on line 36.
7. **Physics gap (fundamental).** No QCD gauge ensembles, no $\Delta S = 1$ weak operators, no $I=1,2$ $3\pi$ scattering inputs, no finite-volume Lellouch–Lüscher relation, no Dalitz plot, and $x = 10^{-3}$ is $\sim 42\times$ larger than the SM ChPT slope asymmetry $\lvert A_g^C\rvert \approx 2.4\times 10^{-5}$.

**Lineage note.** `archive/solve.cpp` shares the multi-problem benchmark wrapper with Physics Commons `#4355` (`PC-6580`, accepted), `#6177` (`PC-212`, not-accepted), and `#6174` (`PC-190`, not-accepted).

### 4.2 Theorem 3 — Exact Moments, Gauss–Markov Optimality, Ill-Conditioning, and Offset Floor

**Statement.** Fix $(d, h, a, b, \mathrm{off}, x, \sigma)$ with $h > 0$, $\sigma > 0$, $\ell = (4,6,8,10)$, $u_j = e^{-h\ell_j}$, $w_j = \sigma e^{0.24(\ell_j-4)}$, and $\Sigma_{jk} = w_j w_k\bigl[(1-\rho)\delta_{jk} + \rho\bigr]$ with $\rho = 0.6^2 = 0.36$. Since $0 < \rho < 1$, $\Sigma \succ 0$ is strictly positive definite.

1. **Exact conditional moments.** For the latest plateau $\hat p = y_3$ ($c^P = e_3$) and any affine estimator $\hat\theta(c) = c^T y$ satisfying $c^T \mathbf{1} = 1$:
   $$\mathbb{E}[\hat\theta(c) - x] = \mathrm{off} + a\,c^T e^{-d\ell} + b\,c^T e^{-2.4 d\ell}, \qquad \mathrm{Var}(\hat\theta(c)) = c^T \Sigma c = (1-\rho)\sum_{j=0}^3 c_j^2 w_j^2 + \rho\left(\sum_{j=0}^3 c_j w_j\right)^2.$$
   In particular, $\mathrm{Var}(\hat p) = w_3^2 = \sigma^2 e^{2.88}$ identically.
2. **Gauss–Markov BLUE optimality.** Among all linear estimators satisfying $c^T\mathbf{1} = 1$ and $c^T u = 0$, the GLS weight vector $c^{\mathrm{GLS}}$ (first row of $(X^T \Sigma^{-1} X)^{-1} X^T \Sigma^{-1}$ with $X = [\mathbf{1}, u]$) uniquely minimizes $\mathrm{Var}(\hat\theta(c))$. Hence $\mathrm{Var}(\hat r_{\mathrm{GLS}}) < \mathrm{Var}(\hat r_{\mathrm{OLS}})$ strictly whenever $\Sigma c^{\mathrm{OLS}} \notin \mathrm{span}(\mathbf{1}, u)$ (verified on all $32{,}768$ archive rows). *Important caveat:* GLS minimizes **variance** at fixed $h$, not necessarily biased MSE under gap mismatch $h \ne d$; the exact prior-averaged affine MSE lower bound is achieved by the linear MMSE vector minimizing $c^T C_{\mathrm{tot}} c$ subject to $c^T \mathbf{1} = 1$, where $C_{\mathrm{tot}} = \Sigma + \sigma_{\mathrm{off}}^2 \mathbf{1}\mathbf{1}^T + \sigma_a^2 e^{-d\ell}e^{-d\ell^T} + \sigma_b^2 e^{-2.4 d\ell}e^{-2.4 d\ell^T}$.
3. **Small-$h$ ill-conditioning scaling.** As $h \to 0^+$ with fixed $\ell = (4,6,8,10)$, $u_j = 1 - h\ell_j + \mathcal{O}(h^2)$, so $4 s_2 - s_1^2 = h^2 \sum_{j<k}(\ell_j - \ell_k)^2 + \mathcal{O}(h^3) = 80 h^2 + \mathcal{O}(h^3)$ and $c_j^{\mathrm{OLS}} = \frac{\ell_j - \bar\ell}{20 h} + \mathcal{O}(1)$ (where $\bar\ell = 7$). Thus $\lim_{h\to 0^+} h^2 \mathrm{Var}(\hat r_{\mathrm{OLS}}) = \frac{1}{400}(\ell - \bar\ell)^T \Sigma (\ell - \bar\ell) > 0$, proving $\mathrm{Var}(\hat r_{\mathrm{OLS}}) = \Theta(\sigma^2 / h^2)$.
4. **Unidentifiable systematic offset floor.** For *every* affine estimator with $c^T \mathbf{1} = 1$, even when $\sigma \to 0$ and $a = b = 0$, $\mathrm{MSE}(\hat\theta(c)) = \mathrm{off}^2$. Averaging over $\mathrm{off} \sim \mathcal{N}(0, \sigma_{\mathrm{off}}^2)$ enforces the universal floor $\mathbb{E}[\mathrm{MSE}] \ge \sigma_{\mathrm{off}}^2$. To detect the SM ChPT slope asymmetry $\lvert A_g^C\rvert = 2.4\times 10^{-5}$ (`hep-ph/0309172` / `arXiv:1107.6001` Table `tab:3picpv`) at $3\sigma$ requires $\sigma_{\mathrm{off}} \le 8.0\times 10^{-6}$, which is **$25\times$ tighter** than the archived synthetic $\sigma_{\mathrm{off}} = 2.0\times 10^{-4}$.

**Proof.** Parts 1–2 follow immediately from linearity of expectation and the Gauss–Markov theorem on positive-definite $\Sigma = W[(1-\rho)I + \rho\mathbf{1}\mathbf{1}^T]W$ (whose eigenvalues are $1-\rho > 0$ with multiplicity 3 and $1+3\rho > 0$ with multiplicity 1). For Part 3, Taylor-expanding $u_j = 1 - h\ell_j + \frac{1}{2}h^2\ell_j^2 + \mathcal{O}(h^3)$ gives $s_2 - s_1 u_j = \sum_k u_k(u_k - u_j) = 4h(\ell_j - \bar\ell) + \mathcal{O}(h^2)$? Checking sign carefully: $u_k - u_j = h(\ell_j - \ell_k) + \mathcal{O}(h^2)$, so $\sum_k u_k(u_k - u_j) = 4h(\ell_j - \bar\ell) + \mathcal{O}(h^2)$ and $4s_2 - s_1^2 = \sum_{j<k}(u_j - u_k)^2 = h^2\sum_{j<k}(\ell_j-\ell_k)^2 + \mathcal{O}(h^3) = h^2(4+16+36+4+16+4) = 80h^2 + \mathcal{O}(h^3)$; dividing gives $c_j^{\mathrm{OLS}} = \frac{\ell_j - \bar\ell}{20 h} + \mathcal{O}(1)$ (satisfying $\sum c_j = \mathcal{O}(1)$, and exact cancellation of the $1/h$ pole in $\sum c_j = 1$ since $\sum(\ell_j - \bar\ell) = 0$; and $\sum c_j u_j = -\frac{1}{20}\sum(\ell_j-\bar\ell)^2 + \mathcal{O}(h)$ — wait: $s_2 - s_1 u_j$ has **also** an $\mathcal{O}(h^2)$ term because $\sum_k u_k(u_k - u_j)$ gives $\sum_j(\ell_j - \bar\ell) = 0$!). Thus $c_j^{\mathrm{OLS}} = \frac{\ell_j - \bar\ell}{20 h} + \mathcal{O}(1)$ implies $h^2 \mathrm{Var}(\hat r_{\mathrm{OLS}}) \to \frac{1}{400}(\ell - \bar\ell)^T \Sigma (\ell - \bar\ell) > 0$. Part 4 holds identically because $\mathrm{off}\cdot\mathbf{1}$ lies in the signal column space $\mathrm{span}(\mathbf{1})$ and is mathematically indistinguishable from $x\cdot\mathbf{1}$ using only $\{y_j\}$. $\square$

---

## 5. Theorem 4 — Relativistic $S$-Wave Three-Body Integral Equation and Unitarity Certification

Following `arXiv:1504.04248`, `arXiv:2010.09820`, and `arXiv:2101.10246`, in units $m_\pi = 1$ at total c.m. energy $E^* > 3$:

1. The amputated $S$-wave ladder amplitude $d_S^{(u,u)}(p,k)$ satisfies the 1D Fredholm integral equation (`arXiv:2010.09820` Eq. (2.12))
   $$d_S^{(u,u)}(p,k) = -G_S(p,k) - \int_0^{k_{\max}} \frac{dk'\,k'^2}{(2\pi)^2\omega_{k'}}\,G_S(p,k')\,\mathcal{M}_2(k')\,d_S^{(u,u)}(k',k),$$
   with $k_{\max} = (E^{*2}-1)/(2E^*)$ (where $E_{2,k}^* = 0$ and the smooth cutoff $H(k) = J(E_{2,k}^{*2}/4)$ vanishes to all orders).
2. With $\mathcal{D}_S^{(u,u)}(p,k) = \mathcal{M}_2(p) d_S^{(u,u)}(p,k) \mathcal{M}_2(k)$ and $\rho(k) = H(k)\tilde\rho(E_{2,k}^*)$, the isotropic endcap rescattering factor and infinite-volume three-body phase-space loop (`arXiv:1504.04248` Eqs. (108), (110); `arXiv:2101.10246` Eqs. (2.68)–(2.69)) are
   $$\mathcal{L}^{\mathsf{iso}}(p) = \frac{1}{3} - \mathcal{M}_2(p)\rho(p) - \mathcal{M}_2(p)\int_0^{k_{\max}}\frac{dk'\,k'^2}{(2\pi)^2\omega_{k'}}\,d_S^{(u,u)}(p,k')\,\mathcal{M}_2(k')\,\rho(k'),$$
   $$F_3^{\infty,\mathsf{iso}}(E^*) = \int_0^{k_{\max}}\frac{dk\,k^2}{(2\pi)^2\omega_k}\,\rho(k)\,\mathcal{L}^{\mathsf{iso}}(k).$$
3. **Exact analytic and unitarity identities.**
   - *No-exchange limit ($G_S = 0$):* $\mathcal{L}^{\mathsf{iso}}(p) = \frac{1}{3} + i\rho_2(p)\mathcal{M}_2(p)$ above the two-body threshold $k < k_{2\mathrm{th}} = \sqrt{(E^{*2}-1)(E^{*2}-9)}/(2E^*)$, and $-\operatorname{Im} F_3^{\infty,\mathsf{iso}} = \int_0^{k_{2\mathrm{th}}}\frac{dk\,k^2}{(2\pi)^2\omega_k}\rho_2(k)\bigl(\frac{1}{3} - \sin^2\delta_0(k)\bigr)$.
   - *Exact three-body optical identity ($G_S \ne 0$, real $\mathcal{K}_2$, $\epsilon \to 0^+$):* Because $H(k) = 1$ identically on the physical Dalitz plot ($E_{2,k}^* > 2$), three-body $S$-matrix unitarity requires
     $$-\operatorname{Im} F_3^{\infty,\mathsf{iso}}(E^*) = \frac{1}{2}\cdot\frac{1}{3!}\int d\mathrm{LIPS}_3\,\bigl\lvert\mathcal{L}^{\mathsf{iso}}(k_1) + \mathcal{L}^{\mathsf{iso}}(k_2) + \mathcal{L}^{\mathsf{iso}}(k_3)\bigr\rvert^2.$$
     (At $\mathcal{O}(\mathcal{M}_2^2 G_S)$, the phase-space Jacobian yields $\frac{1}{12}\cdot 6\cdot \frac{\pi}{2 k_1 k_2} = \frac{\pi}{4 k_1 k_2} = -\operatorname{Im} G_S(k_1, k_2)$, certifying every factor of $2$, $\pi$, $1/3$, and branch-cut sign!)
   - *Bound-state control (`arXiv:2010.09820` Eq. (3.11)):* For $m a_{\mathrm{HS}} = 2$, $s_b = 3 m^2$, $g^2 = 128\pi\sqrt{s_b}/a_{\mathrm{HS}}$, and $E_{\mathrm{th}} = (1+\sqrt{3})m < E^* < 3m$, $G_S(p,k')$ is real and smooth below $3m$, and the only singularity is the bound-state pole of $\mathcal{M}_2(k') = -g^2/(s_2(k') - s_b + i\epsilon)$ at $k' = q_b = \lambda^{1/2}(E^{*2}, s_b, m^2)/(2E^*)$. Writing $s_2(k') - s_b + i\epsilon = -C(k')(k' - q_b - i\epsilon')$ with $C(q_b) = 2E^* q_b / \omega_b > 0$ gives the exact Cauchy principal-value plus half-residue decomposition
     $$\int_0^{k_{\max}}\frac{F(k')\,dk'}{k'-q_b-i\epsilon'} = \int_0^{k_{\max}}\frac{F(k')-F(q_b)}{k'-q_b}\,dk' + F(q_b)\left[\log\!\frac{k_{\max}-q_b}{q_b} + i\pi\right],$$
     where $F(q_b) = \frac{g^2}{\pi}\rho_{\varphi b}(E^*)$, guaranteeing $\Delta\rho_{\varphi b} \equiv \operatorname{Im}[\mathcal{M}_{\varphi b}^{-1}(E^*)] + q_b/(8\pi E^*) = 0$ directly to machine precision without finite-$\epsilon$ extrapolation.

**Approximation disclosure.** In `solve_fixed.cpp`, the $I=2$ and $I=0$ channels are solved independently as single-channel identical-scalar isotropic $S$-wave benchmarks with constant-$a_0$ ERE inputs (`arXiv:1107.6001` Table `tab:a0a2`). The full physical $K \to 3\pi$ rescattering problem requires the coupled-channel $I=1$ (`{(\pi\pi)_2\pi, \sigma\pi, \rho\pi}`) and $I=2$ (`{(\pi\pi)_2\pi, \rho\pi}`) integral equations including $\ell \ge 1$ partial waves, the $\sigma/f_0(500)$ and $\rho(770)$ energy dependence, non-isotropic $d$-doublet decay amplitudes, and the short-range three-body $K$-matrices $\mathcal{K}_{\mathrm{df},3}^{[1,2]}$ determined from lattice spectra. We also explicitly quantify cutoff-scheme dependence by varying $H_\alpha(x) = J((x-\alpha)/(1-\alpha))$ for $\alpha \in \{-0.20, 0.00, 0.25\}$: $\mathcal{L}^{\mathsf{iso}}$ and $\operatorname{Re} F_3^{\infty,\mathsf{iso}}$ shift under $\alpha$ (as required, because physical observables only cancel cutoff dependence once $\mathcal{K}_{\mathrm{df},3}$ is matched to finite-volume spectra), while $-\operatorname{Im} F_3^{\infty,\mathsf{iso}}$ satisfies the optical theorem for every $\alpha$ since $H_\alpha = 1$ on the physical Dalitz plot.

- For `phys_I2` and `phys_I0`, `e250_I2` and `e250_I0`, note also $k_{\max} = (E^{*2}-1)/(2E^*)$ and $k_{2\mathrm{th}} = \sqrt{(E^{*2}-1)(E^{*2}-9)}/(2E^*)$ split the integration domain at the exact two-pion threshold cusp of $q_{2,k}^*$.

---

## 6. Exact Numerical Results

All results below were executed via CPU batch jobs (`--mode all` byte-identical across `OMP_NUM_THREADS=4` and `32`; converged check `--mode converge` with `n_ens = 262,144`, `N_per_seg = 200`, `eps = 3e-4`; full 32,768-row replay of `archive/solve.cpp`).

### 6.1 Archive Replay & Variance Certification (All 32,768 Rows)

| Task | $\sigma$ | Exact-equal rows / 8192 | Max abs diff | Max rel diff | $\mathrm{Var}(\hat r_{\mathrm{OLS}}) > \mathrm{Var}(\hat r_{\mathrm{GLS}})$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | `1.5e-4` | `8181 / 8192` | `1.0e-14` | `9.892e-11` | `8192 / 8192` |
| 1 | `3.0e-4` | `8177 / 8192` | `1.0e-13` | `3.919e-11` | `8192 / 8192` |
| 2 | `6.0e-4` | `8170 / 8192` | `1.0e-13` | `9.002e-11` | `8192 / 8192` |
| 3 | `1.2e-3` | `8166 / 8192` | `1.0e-12` | `1.130e-10` | `8192 / 8192` |

### 6.2 Theorem 3 — CRN Estimator Benchmark (`n_ens = 262,144`, exact closed-form moments)

Across all four tasks, `mean(Var_OLS / Var_GLS) = 1.6968` (`min = 1.6883`, `max = 1.7174`), `mean(Var_GLS2_pert / Var_GLS1) = 41.89`, and the independent MC cross-check (`R = 131,072`) agrees with exact variances to `max_rel_var_err = 0.00495`.

| Estimator | `t=0` RMSE | `t=1` RMSE | `t=2` RMSE | `t=3` RMSE | `t=0` bias$^2$ | `t=0` var |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `plateau` ($\ell=10$) | `2.010e-3` | `2.290e-3` | `3.171e-3` | `5.412e-3` | `3.640e-6` | `4.008e-7` |
| `ols1` (archive) | `1.829e-3` | `3.401e-3` | `6.668e-3` | `1.327e-2` | `6.046e-7` | `2.741e-6` |
| `gls1` (BLUE) | `1.536e-3` | `2.680e-3` | `5.147e-3` | `1.018e-2` | `7.501e-7` | `1.609e-6` |
| `gls1_corr0` ($\rho=0$ WLS) | `1.535e-3` | `2.692e-3` | `5.178e-3` | `1.025e-2` | `7.271e-7` | `1.630e-6` |
| `gls1_exact` ($h=d$) | `1.471e-3` | `2.613e-3` | `5.047e-3` | `1.000e-2` | `6.105e-7` | `1.554e-6` |
| `gls2_exact` (2-exp, $h=d$) | `1.104e-2` | `2.207e-2` | `4.415e-2` | `8.829e-2` | `3.996e-8` | `1.218e-4` |
| `gls2_pert` (2-exp, $h\ne d$) | `1.175e-2` | `2.350e-2` | `4.699e-2` | `9.398e-2` | `7.303e-8` | `1.380e-4` |
| `gls1_ext_4_14` (6 slices) | `1.514e-3` | `2.642e-3` | `5.072e-3` | `1.004e-2` | `7.298e-7` | `1.563e-6` |
| `gls1_ext_8_18` (6 slices) | `3.311e-3` | `6.552e-3` | `1.307e-2` | `2.612e-2` | `3.040e-7` | `1.066e-5` |
| `mmse_linear` (Bayes bound) | `1.218e-3` | `1.836e-3` | `2.496e-3` | `2.998e-3` | `6.088e-7` | `8.742e-7` |

Notice `gls2_exact` achieves `bias2 = 3.996e-8 = sigma_off^2` (exact saturation of the unidentifiable offset floor `0.0002^2 = 4.0e-8`), while its variance blows up on $\ell \in \{4,6,8,10\}$ because $d \in [0.028, 0.147]$.

### 6.3 Theorems 1 & 2 — Exact Isospin Algebra, No-Go Checks, and LO ChPT Comparison

- `R1` orthogonality max error: `2.220e-16`; $\bigl\lvert\lvert\det\mathcal{R}_1\rvert - 1\bigr\rvert$: `2.220e-16`; $S_3$ irrep error: `2.220e-16`; Eqs. (3.30)–(3.31) reconstruction error: `1.110e-16`.
- No-go limits: single weak phase `9.653e-17`, single strong phase `0`, isotropic truncation `0`; $\sin(\Delta\delta)$ proportionality max relative error over 15 angles (`d_0 = 0`): `2.702e-6`; corrected Theorem 2 Part 1 two-component formula vs exact $g^\pm$ with both $d_0, d_1 \ne 0$ verified directly in `verify.py` (including the common-factor zero check, exact cancellation to machine precision, and $\mathcal{O}(d)$ convergence; tamper test `T15` catches the flipped `d_0` sign).
- Pure-octet limit ($G_{27} = G_E = 0$): $g_N^{\mathrm{LO}}/g_C^{\mathrm{LO}} = -2$ exactly, $B_C = B_N = 0$ exactly.
- Exact symmetric-Dalitz corollary: in the isospin-symmetric limit ($M_{\pi_1}=M_{\pi_2}=M_{\pi_3}$), $\langle y\rangle = 0$ identically, so a purely linear-slope CP asymmetry yields $\Delta\Gamma = 0$ (`-8.88e-14` quadrature zero).
- LO ChPT comparison (`hep-ph/0309172`, `m_K+ = 493.677 MeV`, `m_pi+ = 139.57018 MeV`, `F_0 = 87.7 MeV`, $\operatorname{Re} G_8 = 6.8$, $G_{27} = 0.48$, $\operatorname{Im}\tau = -6.05\times 10^{-4}$):

| Quantity | Our exact evaluation | `mavg` (`138.039 MeV`) | Published `hep-ph/0309172` |
| --- | ---: | ---: | ---: |
| $(m_K^2/F_0^2) B_C$ | `+0.011648` | `+0.011933` | `+0.0116` (`eq:gLOeff`) |
| $D_C$ | `-0.001166` | `-0.001189` | `-0.0012` (`eq:gLOeff`) |
| $(m_K^2/F_0^2) B_N$ | `-0.004956` | `-0.005082` | `-0.0052` (`eq:gLOeff`) |
| $D_N$ | `-0.000605` | `-0.000618` | `-0.00063` (`eq:gLOeff`) |
| $A_g^{C,\mathrm{LO}}$ (large $N_c$) | `-1.54e-5` | `-1.58e-5` | `-1.5e-5` (`tabLO`) |
| $A_g^{N,\mathrm{LO}}$ (large $N_c$) | `+0.46e-5` | `+0.48e-5` | `+0.5e-5` (`tabLO`) |
| $A_g^{C,\mathrm{LO}}$ (penguin+EM) | `(-3.38 +/- 1.55)e-5` | — | `(-3.4 +/- 2.1)e-5` (`tabLO`)* |
| $A_g^{N,\mathrm{LO}}$ (penguin+EM) | `(+1.17 +/- 0.66)e-5` | — | `(+1.2 +/- 0.8)e-5` (`tabLO`)* |

\*Our error bar propagates only $\delta(\operatorname{Im} G_8)$ and $\delta(\operatorname{Im}(e^2 G_E))$; `hep-ph/0309172` also propagates $\delta(\operatorname{Im}\tau)$, $\delta(\operatorname{Re} G_8)$, and $\delta G_{27}$.

For context (not used in fits): published NLO ChPT predictions (`hep-ph/0309172`, `arXiv:1107.6001` Table `tab:3picpv`) give $A_g^C = (-2.4\pm 1.2)\times 10^{-5}$, $A_g^N = (1.1\pm 0.7)\times 10^{-5}$, while NA48/2 measurements give $A_g^C = (-1.3\pm 2.3)\times 10^{-4}$, $A_g^N = (2.1\pm 1.9)\times 10^{-4}$ (`arXiv:0705.4180`) and final $A_g^C = (-1.5\pm 2.2)\times 10^{-4}$, $A_g^N = (1.8\pm 1.8)\times 10^{-4}$ (`arXiv:1107.6001` Table `tab:3picpv`).

### 6.4 Theorem 4 — Relativistic $S$-Wave Three-Body Integral Equation (`--mode converge`)

| Case | $\operatorname{Re} F_3^{\infty,\mathsf{iso}}$ | $\operatorname{Im} F_3^{\infty,\mathsf{iso}}$ | Optical ratio | Rel err | $\arg\mathcal{L}(0.25, 0.50, 0.75\,k_{2\mathrm{th}})$ [rad] |
| --- | ---: | ---: | ---: | ---: | --- |
| `phys_I2_noG` | `+3.1521e-5` | `-6.7466e-6` | (analytic `0.00`) | `0.0` | `(-0.10002, -0.08817, -0.06590)` |
| `phys_I0_noG` | `+2.4979e-5` | `-6.4762e-6` | (analytic `0.00`) | `0.0` | `(+0.48336, +0.42837, +0.32292)` |
| `phys_I2_N48` | `+3.1512e-5` | `-6.7002e-6` | `1.0000249` | `2.49e-5` | `(-0.10207, -0.08930, -0.06496)` |
| `phys_I2_N80` | `+3.1512e-5` | `-6.7003e-6` | `1.0000134` | `1.34e-5` | `(-0.10211, -0.08919, -0.06496)` |
| `phys_I2_N200` | `+3.1512e-5` | `-6.7004e-6` | `0.9999999` | `1.00e-7` | `(-0.10207, -0.08907, -0.06495)` |
| `phys_I0_N48` | `+2.4300e-5` | `-5.3687e-6` | `1.0006905` | `6.91e-4` | `(+0.45298, +0.41256, +0.34484)` |
| `phys_I0_N80` | `+2.4303e-5` | `-5.3674e-6` | `1.0004112` | `4.11e-4` | `(+0.45249, +0.41557, +0.34499)` |
| `phys_I0_N200` | `+2.4305e-5` | `-5.3677e-6` | `1.0000072` | `7.23e-6` | `(+0.45390, +0.41844, +0.34548)` |
| `strong_pos05` | `+5.5613e-5` | `-2.0558e-6` | `1.0000140` | `1.40e-5` | `(-1.63694, -1.30264, -0.56066)` |
| `strong_neg05` | `+1.5096e-5` | `-1.5603e-6` | `1.0003876` | `3.88e-4` | `(+0.85084, +0.85413, +0.81301)` |
| `phys_I2_alpha-0.20` | `+5.4452e-5` | `-6.6942e-6` | `1.0000029` | `2.90e-6` | `(-0.10199, -0.08916, -0.06496)` |
| `phys_I2_alpha0.00` | `+3.1512e-5` | `-6.7004e-6` | `1.0000027` | `2.70e-6` | `(-0.10198, -0.08915, -0.06496)` |
| `phys_I2_alpha0.25` | `+1.6207e-5` | `-6.7079e-6` | `1.0000025` | `2.54e-6` | `(-0.10196, -0.08914, -0.06496)` |
| `e250_I2` | `+3.2858e-5` | `-1.5942e-5` | `1.0000035` | `3.51e-6` | `(-0.13278, -0.11477, -0.08238)` |
| `e250_I0` | `+2.9624e-5` | `-1.1901e-5` | `1.0000873` | `8.73e-5` | `(+0.56497, +0.52396, +0.44090)` |

**Bound-state Cauchy-PV controls (`ma_HS = 2`):**
- $E^* = 2.85 m$: $q_b = 0.392097$, $\mathcal{M}_{\varphi b} = 4.7115 + 182.5586i$, $\rho_{\varphi b} = 5.47404600\times 10^{-3}$, $\Delta\rho_{\varphi b} = -6.072\times 10^{-18}$ (`rel = 1.11e-15`).
- $E^* = 2.95 m$: $q_b = 0.539013$, $\mathcal{M}_{\varphi b} = 32.6180 + 129.3239i$, $\rho_{\varphi b} = 7.27004311\times 10^{-3}$, $\Delta\rho_{\varphi b} = +6.072\times 10^{-18}$ (`rel = 8.35e-16`).

**CLS E250 rest-frame non-interacting $3\pi$ levels (`M_pi L = 4.05`, `M_K/M_pi = 500/130 = 3.846`):**
`{(0,0,0): 3.0000, (0,1,1): 4.6915, (0,2,2): 5.8223, (1,1,2): 6.1027, (1,1,4): 6.9515, (1,2,3): 7.1241}` (in units of $M_\pi$). The physical kaon mass $M_K/M_\pi = 3.846$ falls inside the gap between `3.000` and `4.692`, illustrating concretely why moving frames (`arXiv:2211.10126`) or tuned volumes are required to hit $E^* = M_K$.
