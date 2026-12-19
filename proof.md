# PC-1454: Sharp Logarithmic Area Law for All 1D Finite-Range Free-Fermion and BdG Chains

## 1. Connection to PC-1454 and Prior Work Checked

PC-1454 asks for the asymptotic growth as $\Delta \to 0$ of $S^*(\Delta)$, the maximum ground-state cut von Neumann entropy over all 1D finite-range lattice Hamiltonians with fixed local dimension $d$, uniformly bounded local terms, and a unique ground state separated by spectral gap at least $\Delta > 0$. The general bounds are:

- **Upper bound (all 1D gapped chains):** $S^*(\Delta) = O(\log^3(d)/\Delta)$ — Arad, Kitaev, Landau, and Vazirani (2013), `https://arxiv.org/abs/1301.1162`.
- **Lower bound (interacting frustration-free 1D chains):** $S^*(\Delta) = \Omega(\Delta^{-1/2})$ from a frustration-free family with unique ground state, $S_n = \Theta(n)$, and $\Delta_n = \Theta(n^{-2})$ — Anshu, Balasubramanian, Haferkamp, Harrow, and Tan (2026), `https://arxiv.org/html/2609.01605v1` (Theorem 3.1; Sec. 5 also derives a local-gap bound $S \le \tilde{O}(\Delta_{\mathrm{loc}}^{-3/4})$ for frustration-free chains).
- **Posing reference** (listed in the problem record; PDF not opened directly in this work): Eisert, Cramer, and Plenio (2010), `https://doi.org/10.1103/revmodphys.82.277`.

**Prior issues checked:** Searching `OpenRSI-Foundation/physics-commons` for `PC-1454`, `PC-001454`, `2609.01605`, `AKLV`, and `entanglement area law` returned zero prior solution issues for PC-1454. The only PC-1454 issue is the upheld challenge `#1344` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/1344`), which clarified that the gap scaling must be two-sided ($\Delta_n = \Theta(1/n)$ for Conjecture 1.5 and $\Delta_n = \Theta(n^{-2})$ for Theorem 3.1 of `arXiv:2609.01605`). Neither `accepted.json` nor the live `commons_contributions.json` contains a prior submission for PC-1454.

**Result summary:** We prove a sharp, universal, completely explicit logarithmic area law for the **entire subclass of 1D finite-range quadratic (free-fermion and Bogoliubov–de Gennes / Majorana) Hamiltonians** — allowing arbitrary spatial inhomogeneity, disorder, complex hoppings, multi-orbital structure, and pairing — and matching lower bounds establishing the exact scaling $S_{\mathrm{ff}}^*(\Delta; k, R, J) = \Theta(kR \ln(1/\Delta))$ with explicit universal constants whose ratio is $1.8797\ldots$ (and $1.5842\ldots$ relative to the dimerized-XX constant $1/6$). This rigorously rules out every non-interacting fermionic chain (and every Jordan–Wigner–mapped inhomogeneous open XY/XX/TFIM spin chain) from realizing $S = \Omega(\Delta^{-\alpha})$ for any $\alpha > 0$, proving an exponential separation from Anshu et al. (2026)'s interacting $\Omega(\Delta^{-1/2})$ lower bound.

---

## 2. Preliminaries and Notation

Let $h_2(x) := -x\ln x - (1-x)\ln(1-x)$ for $x \in [0, 1]$ (natural logarithms, nats; $0\ln 0 := 0$). Throughout, $\sigma_1(X) \ge \sigma_2(X) \ge \cdots$ denote the singular values of a matrix $X$ (with $\sigma_j(X) := 0$ for $j > \min(p, q)$ when $X \in \mathbb{C}^{p \times q}$).

For an orthogonal projector $P = P^\dagger = P^2 \in \mathbb{C}^{n \times n}$ and a bipartition $\{1, \dots, n\} = A \sqcup B$, write
$$P = \begin{pmatrix} P_{AA} & P_{AB} \\ P_{BA} & P_{BB} \end{pmatrix}.$$
Since $P^2 = P$, we have $P_{AA}(I_A - P_{AA}) = P_{AB} P_{AB}^\dagger$. Hence the eigenvalues $\nu_1, \dots, \nu_{|A|} \in [0, 1]$ of $P_{AA}$ satisfy $\nu_j(1 - \nu_j) = \sigma_j(P_{AB})^2$ (with exact multiplicities over all $\nu_j \in (0, 1)$, while $\nu_j \in \{0, 1\}$ contribute $h_2(\nu_j) = 0$). Using $h_2(\nu) = h_2(1 - \nu)$, the projector entanglement entropy is
$$S_{\mathrm{proj}}(P; A) := \sum_{j=1}^{|A|} h_2(\nu_j) = \sum_{j=1}^{\min(|A|, |B|)} h_2\!\left(\frac{1 - \sqrt{1 - 4\sigma_j(P_{AB})^2}}{2}\right). \tag{1}$$
Note that $0 \le \sigma_j(P_{AB}) \le \frac{1}{2}$ for all $j$, and the map $\sigma \mapsto h_2\!\left(\frac{1 - \sqrt{1 - 4\sigma^2}}{2}\right)$ is strictly increasing on $[0, \frac{1}{2}]$.

Define the Grötzsch ring function and Zolotarev base parameter for $\lambda \in (0, 1)$ by
$$\mu(\lambda) := \frac{\pi}{2}\,\frac{K\!\left(\sqrt{1-\lambda^2}\right)}{K(\lambda)}, \qquad \rho(\lambda) := \exp\!\left(\frac{\pi^2}{2\mu(\lambda)}\right), \qquad K(\kappa) := \int_0^1 \frac{dt}{\sqrt{(1-t^2)(1-\kappa^2 t^2)}}.$$
Define the explicit universal constants
$$C_{\mathrm{Zol}} := \frac{1}{6} + \frac{2(\ln 2)^2}{\pi^2} \approx 0.26402680277610817, \qquad c_{\mathrm{low}} := \frac{2\ln 2}{\pi^2} \approx 0.14046098554536575,$$
and the decreasing function $g : [0, \infty) \to (0, \ln 2]$,
$$g(y) := h_2\!\left(\frac{1}{1 + e^{2y}}\right) = \ln(1 + e^{-2y}) + \frac{2y\,e^{-2y}}{1 + e^{-2y}}.$$

---

## 3. Main Lemmas

### Lemma 1 (Nullity-Rank Off-Diagonal Resolvent Lemma)
Let $M = \begin{pmatrix} M_{AA} & M_{AB} \\ M_{BA} & M_{BB} \end{pmatrix} \in \mathbb{C}^{n \times n}$ be any invertible matrix partitioned along $A \sqcup B = \{1, \dots, n\}$, with inverse $M^{-1} = \begin{pmatrix} G_{AA} & G_{AB} \\ G_{BA} & G_{BB} \end{pmatrix}$. Then $\mathrm{rank}(G_{AB}) = \mathrm{rank}(M_{AB})$ (in particular, $\mathrm{rank}(G_{AB}) \le \mathrm{rank}(M_{AB})$), with no invertibility assumption on $M_{AA}$ or $M_{BB}$.

**Proof.** If $A = \emptyset$ or $B = \emptyset$ the claim is trivial. Otherwise let $d := \dim\ker(M_{AA})$. Because $M$ is invertible, its top block row $\begin{pmatrix} M_{AA} & M_{AB} \end{pmatrix}$ has full row rank $|A|$. Therefore
$$|A| = \dim(\mathrm{col}(M_{AA}) + \mathrm{col}(M_{AB})) = (|A| - d) + \mathrm{rank}(M_{AB}) - \dim(\mathrm{col}(M_{AA}) \cap \mathrm{col}(M_{AB})),$$
giving $\dim(\mathrm{col}(M_{AA}) \cap \mathrm{col}(M_{AB})) = \mathrm{rank}(M_{AB}) - d$. Set $V := \{v \in \mathbb{C}^{|A|} : M_{AA} v \in \mathrm{col}(M_{AB})\}$. The linear map $M_{AA}|_V : V \to \mathrm{col}(M_{AA}) \cap \mathrm{col}(M_{AB})$ is surjective with kernel $\ker(M_{AA})$, so
$$\dim V = d + \dim(\mathrm{col}(M_{AA}) \cap \mathrm{col}(M_{AB})) = \mathrm{rank}(M_{AB}).$$
From $M M^{-1} = I$ we have $M_{AA} G_{AB} + M_{AB} G_{BB} = 0$, so $\mathrm{col}(G_{AB}) \subseteq V$. Conversely, if $v \in V$, pick $w \in \mathbb{C}^{|B|}$ with $M_{AA} v + M_{AB} w = 0$, and let $y := M_{BA} v + M_{BB} w$; then $M\binom{v}{w} = \binom{0}{y}$, so $\binom{v}{w} = M^{-1}\binom{0}{y}$, hence $v = G_{AB} y \in \mathrm{col}(G_{AB})$. Thus $\mathrm{col}(G_{AB}) = V$ and $\mathrm{rank}(G_{AB}) = \mathrm{rank}(M_{AB})$. $\square$

*(Remark: This is a self-contained proof of a classical instance of the Fiedler–Markham nullity theorem — equivalently, $\mathrm{null}(M_{AB}) = \mathrm{null}(G_{AB})$ — and avoids the overlapping-spectra obstruction of applying Sylvester-equation bounds directly to $h_{AA} P_{AB} - P_{AB} h_{BB} = P_{AA} h_{AB} - h_{AB} P_{BB}$, which fails when $\sigma(h_{AA})$ and $\sigma(h_{BB})$ overlap, e.g., when $h_{AA}$ carries mid-gap topological edge modes.)*

### Lemma 2 (Zolotarev Sign Approximation and Elementary Bound on $\mu$)
Let $0 < \Delta < M < \infty$, set $\lambda := \Delta/M \in (0, 1)$, and let $\kappa := \sqrt{1 - \lambda^2}$. For every integer $k \ge 1$, let $Z_k := Z_k([-M, -\Delta], [\Delta, M])$ denote the $k$-th Zolotarev number. By Beckermann and Townsend (`https://arxiv.org/html/1609.09494`, Theorem 3, Corollary 4, Theorem 5, and Eq. (9)):

1. **Product formula and strict bound:** Writing $\rho = \rho(\lambda) = \exp\!\left(\frac{\pi^2}{2\mu(\lambda)}\right) > 1$,
   $$Z_k = 4\rho^{-2k} \prod_{\tau=1}^\infty \frac{(1 + \rho^{-8\tau k})^4}{(1 + \rho^{-(8\tau - 4)k})^4} < 4\rho^{-2k}. \tag{2}$$
   (Each factor is strictly in $(0, 1)$ because $8\tau k > (8\tau - 4)k > 0$ and $\rho > 1$.)
2. **One-line bound on $\mu(\lambda)$:** From Eq. (9) of `arXiv:1609.09494`, setting $q = e^{-2\mu(\lambda)} \in (0, 1)$,
   $$\lambda = 4\sqrt{q} \prod_{\tau=1}^\infty \frac{(1 + q^{2\tau})^4}{(1 + q^{2\tau-1})^4} < 4\sqrt{q} = 4e^{-\mu(\lambda)},$$
   since $q^{2\tau} < q^{2\tau-1}$ for all $\tau \ge 1$. Hence $\mu(\lambda) < \ln(4/\lambda) = \ln(4M/\Delta)$ for all $\lambda \in (0, 1)$.
3. **Extremal rational function:** The odd rational function
   $$\tilde{r}_k(z) = \tilde{M} z\,\frac{\prod_{j=1}^{\lfloor (k-1)/2 \rfloor} (z^2 + c_{2j})}{\prod_{j=1}^{\lfloor k/2 \rfloor} (z^2 + c_{2j-1})}, \qquad c_j = \Delta^2\,\frac{\mathrm{sn}^2(jK(\kappa)/k;\,\kappa)}{1 - \mathrm{sn}^2(jK(\kappa)/k;\,\kappa)}, \tag{3}$$
   (for a suitable real constant $\tilde{M}$) satisfies
   $$\sup_{z \in [-M, -\Delta] \cup [\Delta, M]} |\mathrm{sgn}(z) - \tilde{r}_k(z)| = \frac{2\sqrt{Z_k}}{1 + Z_k}. \tag{4}$$
   Because $\mathrm{sn}(\cdot;\kappa)$ is strictly increasing from $0$ to $1$ on $(0, K(\kappa))$, the constants $0 < c_1 < c_2 < \cdots < c_{k-1}$ are strictly positive and distinct. Thus all poles $\pm i\sqrt{c_{2j-1}}$ of $\tilde{r}_k$ are simple and strictly purely imaginary (hence outside $\mathbb{R}$).

### Lemma 3 (Rank of Off-Diagonal Block of $\tilde{r}_k(h)$)
Let $h \in \mathbb{C}^{n \times n}$ be Hermitian and let $b := \mathrm{rank}(h_{AB})$ for a bipartition $A \sqcup B = \{1, \dots, n\}$. Then for every integer $k \ge 1$, $\mathrm{rank}((\tilde{r}_k(h))_{AB}) \le kb$.

**Proof.** We expand $\tilde{r}_k(z)$ from (3) in partial fractions over $\mathbb{C}$:
- If $k = 2r$ is even, $\deg(\mathrm{num}) = 2r - 1 < 2r = \deg(\mathrm{den})$, so $\tilde{r}_k(z) = \sum_{j=1}^{r} \left(\frac{\alpha_j}{z - i\sqrt{c_{2j-1}}} + \frac{\overline{\alpha}_j}{z + i\sqrt{c_{2j-1}}}\right)$, a sum of $2r = k$ resolvents at non-real shifts.
- If $k = 2r - 1$ is odd, $\deg(\mathrm{num}) = 2r - 1 = \deg(\mathrm{den}) + 1$, so $\tilde{r}_k(z) = \tilde{M} z + \sum_{j=1}^{r-1} \left(\frac{\alpha_j}{z - i\sqrt{c_{2j-1}}} + \frac{\overline{\alpha}_j}{z + i\sqrt{c_{2j-1}}}\right)$, one linear term plus $2r - 2 = k - 1$ resolvents at non-real shifts.

Since $h$ is Hermitian, $h - z_0 I$ is invertible for every $z_0 \in \mathbb{C} \setminus \mathbb{R}$, and $(h - z_0 I)_{AB} = h_{AB}$. By Lemma 1, $\mathrm{rank}(((h - z_0 I)^{-1})_{AB}) = \mathrm{rank}(h_{AB}) = b$. Also $\mathrm{rank}((\tilde{M} h)_{AB}) \le b$. By subadditivity of rank, $\mathrm{rank}((\tilde{r}_k(h))_{AB}) \le kb$ in both parities. $\square$

---

## 4. Theorem 1: Universal Sharp Logarithmic Area Law

**Theorem 1.** Let $h \in \mathbb{C}^{n \times n}$ be any Hermitian matrix with spectrum in $[-M, -\Delta] \cup [\Delta, M]$ ($0 < \Delta < M$), and let $P_- = \mathbf{1}_{h < 0} = \frac{1}{2}(I - \mathrm{sgn}(h))$. For any bipartition $\{1, \dots, n\} = A \sqcup B$ with cross-rank $b := \mathrm{rank}(h_{AB})$, let $\lambda := \Delta/M$ and $\rho := \rho(\lambda) = \exp\!\left(\frac{\pi^2}{2\mu(\lambda)}\right)$.

**(a) Singular-value decay.** For every integer $k \ge 0$ (setting $Z_0 := 1$),
$$\sigma_{kb+1}(P_{AB}) \le \frac{\sqrt{Z_k}}{1 + Z_k} \le \frac{1}{2\cosh\!\left(\max(0,\, k\ln\rho - \ln 2)\right)}. \tag{5}$$

**(b) Entropy bound.** Assuming $b \ge 1$ (if $b = 0$, $h$ decouples across $A \sqcup B$ and $S_{\mathrm{proj}}(P_-; A) = 0$),
$$S_{\mathrm{proj}}(P_-; A) \le b \sum_{k=0}^\infty g\!\left(\max(0,\, k\ln\rho - \ln 2)\right) \le b\left[C_{\mathrm{Zol}}\,\mu(\lambda) + \ln 2\right] < b\left[C_{\mathrm{Zol}}\,\ln\!\left(\frac{4M}{\Delta}\right) + \ln 2\right], \tag{6}$$
where $C_{\mathrm{Zol}} = \frac{1}{6} + \frac{2(\ln 2)^2}{\pi^2} \approx 0.26402680277610817$. (In the degenerate flat-band limit $\Delta = M$, $\mathrm{sgn}(h) = h/M$, so $\mathrm{rank}(P_{AB}) \le b$ and $S_{\mathrm{proj}}(P_-; A) \le b\ln 2$, which satisfies the final bound of (6) as well.)

**Proof.**
**(a)** For $k = 0$, $\sigma_1(P_{AB}) \le \frac{1}{2} = \frac{\sqrt{Z_0}}{1+Z_0} = \frac{1}{2\cosh(0)}$. For $k \ge 1$, set $Y_k := -\frac{1}{2}(\tilde{r}_k(h))_{AB}$. By Lemma 3, $\mathrm{rank}(Y_k) \le kb$. Because the off-diagonal block of $\frac{1}{2}I$ vanishes, $P_{AB} = -\frac{1}{2}(\mathrm{sgn}(h))_{AB}$. Using submultiplicativity of the operator norm under restriction to a subblock, the spectral theorem, (4), and Eckart–Young:
$$\sigma_{kb+1}(P_{AB}) \le \|P_{AB} - Y_k\|_2 \le \frac{1}{2}\|\mathrm{sgn}(h) - \tilde{r}_k(h)\|_2 \le \frac{\sqrt{Z_k}}{1 + Z_k}.$$
For the second inequality in (5), note that $x \mapsto \frac{x}{1+x^2}$ is increasing on $[0, 1]$ with maximum $\frac{1}{2}$ at $x = 1$. If $k\ln\rho \le \ln 2$, use $\frac{\sqrt{Z_k}}{1+Z_k} \le \frac{1}{2} = \frac{1}{2\cosh(0)}$. If $k\ln\rho > \ln 2$, then $0 < \sqrt{Z_k} < 2\rho^{-k} < 1$ by (2), so
$$\frac{\sqrt{Z_k}}{1 + Z_k} < \frac{2\rho^{-k}}{1 + 4\rho^{-2k}} = \frac{1}{2\cosh(k\ln\rho - \ln 2)}.$$

**(b)** Set $y_k := \max(0, k\ln\rho - \ln 2) \ge 0$. For $y \ge 0$, $\sigma = \frac{1}{2\cosh y}$ satisfies $\sqrt{1 - 4\sigma^2} = \tanh y$, so $\frac{1 - \sqrt{1 - 4\sigma^2}}{2} = \frac{1 - \tanh y}{2} = \frac{1}{1 + e^{2y}}$, and its entropy contribution is $g(y)$. Grouping the non-increasing singular values in blocks $\{kb+1, \dots, (k+1)b\}$ (each bounded by $\sigma_{kb+1}(P_{AB}) \le \frac{1}{2\cosh y_k}$) and substituting into (1) gives the first inequality in (6).

For the second inequality, $f(x) := g(\max(0, x\ln\rho - \ln 2))$ is non-increasing on $[0, \infty)$ with $f(0) = g(0) = \ln 2$, so
$$\sum_{k=0}^\infty f(k) \le f(0) + \int_0^\infty f(x)\,dx = \ln 2 + \frac{\ln 2}{\ln\rho}\cdot \ln 2 + \frac{1}{\ln\rho}\int_0^\infty g(y)\,dy.$$
Evaluating the exact integral via $w = 2y$, expansion $\ln(1 + e^{-w}) = \sum_{m=1}^\infty \frac{(-1)^{m-1}}{m} e^{-mw}$, and integration by parts on the second term:
$$\int_0^\infty g(y)\,dy = \frac{1}{2}\int_0^\infty \left(\ln(1 + e^{-w}) + \frac{w e^{-w}}{1 + e^{-w}}\right) dw = \int_0^\infty \ln(1 + e^{-w})\,dw = \sum_{m=1}^\infty \frac{(-1)^{m-1}}{m^2} = \frac{\pi^2}{12}.$$
(This identity is also independently certified by `flint.acb.integral` in `verify.py` to error $< 10^{-33}$.) Substituting $\frac{1}{\ln\rho} = \frac{2\mu(\lambda)}{\pi^2}$ yields
$$\frac{(\ln 2)^2 + \pi^2/12}{\ln\rho} + \ln 2 = \left(\frac{1}{6} + \frac{2(\ln 2)^2}{\pi^2}\right)\mu(\lambda) + \ln 2 = C_{\mathrm{Zol}}\,\mu(\lambda) + \ln 2.$$
Finally, $\mu(\lambda) < \ln(4M/\Delta)$ from Lemma 2(2) gives the third inequality in (6). $\square$

### Corollary 1 (Application to All 1D Finite-Range Free-Fermion and BdG Chains)
Consider a 1D chain of $L$ sites with $k$ fermionic orbitals per site, hopping/pairing range $R$, and uniformly bounded block norms $\|h_{x,y}\|_2 \le J$ (so by Schur's test, $\|h\|_2 \le (2R+1)J =: M_0$ independently of $L$).

1. **Number-conserving, grand canonical** ($H = \sum_{x,y} h_{xy} c_x^\dagger c_y$, unique ground state iff $0 \notin \sigma(h)$, exact many-body gap $\Delta_{\mathrm{mb}} = \min|\sigma(h)|$): For any half-chain cut $b \le kR$, and for any contiguous interior interval $b \le 2kR$. For $b \ge 1$ (and $S(\rho_A) = 0$ if $b = 0$), Theorem 1 gives $S(\rho_A) = S_{\mathrm{proj}}(P_-; A) < b\left[C_{\mathrm{Zol}}\ln(4M_0/\Delta_{\mathrm{mb}}) + \ln 2\right]$.
2. **Number-conserving, canonical fixed particle number $N_f$** (unique ground state iff $\epsilon_{N_f} < \epsilon_{N_f+1}$, exact many-body gap $\Delta_{\mathrm{mb}} = \epsilon_{N_f+1} - \epsilon_{N_f}$): Shift $h' := h - \mu I$ with $\mu := \frac{1}{2}(\epsilon_{N_f} + \epsilon_{N_f+1})$. Then $P_- = \mathbf{1}_{h' < 0}$, $h'_{AB} = h_{AB}$ (unchanged cross-rank $b$), $\Delta' = \Delta_{\mathrm{mb}}/2$, and $M' = \|h'\|_2 \le 2M_0$ (since $\mu \in [\lambda_{\min}(h), \lambda_{\max}(h)]$). Hence $S(\rho_A) < b\left[C_{\mathrm{Zol}}\ln(16M_0/\Delta_{\mathrm{mb}}) + \ln 2\right]$.
3. **Bogoliubov–de Gennes / Majorana quadratic chains** ($H = \frac{i}{4}\sum_{x,y} A_{xy} \gamma_x \gamma_y$ with $\{\gamma_x, \gamma_y\} = 2\delta_{xy}$, real skew-symmetric $A \in \mathbb{R}^{2kL \times 2kL}$, Hermitian $h_{\mathrm{Maj}} = iA$): Normal-mode decomposition $A \cong \bigoplus_m \begin{pmatrix} 0 & \omega_m \\ -\omega_m & 0 \end{pmatrix}$ ($\omega_m > 0$) gives $H = \sum_m \omega_m(d_m^\dagger d_m - \frac{1}{2})$, so the unique ground state exists iff $0 \notin \sigma(h_{\mathrm{Maj}})$ with exact many-body gap $\Delta_{\mathrm{mb}} = \min_m \omega_m = \min|\sigma(h_{\mathrm{Maj}})|$. Its Gaussian reduced state on $A$ has covariance matrix $\Gamma_{xy} = \frac{i}{2}\langle[\gamma_x, \gamma_y]\rangle$ satisfying $\Gamma_{AA} = (i\,\mathrm{sgn}(iA))_{AA} = i(I - 2P_-)_{AA}$, whose eigenvalues (times $i$) come in $\pm(1 - 2\nu_j)$ pairs, giving $S(\rho_A) = \frac{1}{2} S_{\mathrm{proj}}(P_-; A)$. With $b_{\mathrm{Maj}} = \mathrm{rank}(A_{AB}) \le 2kR$ per cut (for $b_{\mathrm{Maj}} \ge 1$; $S(\rho_A) = 0$ if $b_{\mathrm{Maj}} = 0$),
   $$S(\rho_A) < \frac{b_{\mathrm{Maj}}}{2}\left[C_{\mathrm{Zol}}\ln\!\left(\frac{4\|A\|_2}{\Delta_{\mathrm{mb}}}\right) + \ln 2\right].$$
   In particular, via Jordan–Wigner, every open inhomogeneous transverse-field Ising chain ($b_{\mathrm{Maj}} = 1$) satisfies $S(\rho_A) < \frac{C_{\mathrm{Zol}}}{2}\ln(4M/\Delta_{\mathrm{mb}}) + \frac{\ln 2}{2}$, and every open inhomogeneous XY/XX chain ($b_{\mathrm{Maj}} = 2$) satisfies $S(\rho_A) < C_{\mathrm{Zol}}\ln(4M/\Delta_{\mathrm{mb}}) + \ln 2$.

*(Note: Because the open boundary maps free-fermion spin chains like the inhomogeneous XY/XX/TFIM chains to finite-range Majorana chains with no parity boundary twist, Corollary 1(3) applies directly to them as genuine spin Hamiltonians in the PC-1454 class.)*

---

## 5. Theorem 2: Exact $k=1$ Sharpness and Matching Logarithmic Lower Bounds

### Theorem 2(a) (Exact Equality at $k = 1$ for Every $\delta \in (0, 1)$)
For every $\delta \in (0, 1)$, let $t := \frac{\sqrt{\delta}}{1 - \delta}$ and consider the 4-site open chiral chain ($b = 1$, $A = \{1, 2\}$, $B = \{3, 4\}$)
$$h(\delta) := \begin{pmatrix} 0 & t & 0 & 0 \\ t & 0 & 1 & 0 \\ 0 & 1 & 0 & t \\ 0 & 0 & t & 0 \end{pmatrix}.$$
Its exact spectrum is $\left\{\pm\frac{1}{1-\delta},\, \pm\frac{\delta}{1-\delta}\right\}$ (so $\Delta/M = \delta$), its cross-rank is $b = 1$, and its negative spectral projector $P_-$ satisfies
$$\sigma_1(P_{AB}) = \sigma_2(P_{AB}) = \frac{1 - \delta}{2(1 + \delta)} = \frac{\sqrt{Z_1([-1, -\delta], [\delta, 1])}}{1 + Z_1([-1, -\delta], [\delta, 1])},$$
attaining **exact equality** in Theorem 1(a) for $k = 1$ (and simultaneously at $\sigma_1$).

**Proof.** Testing parity-odd vectors $(a, b, -b, -a)^T$ gives $h v = \lambda v$ iff $\lambda^2 + \lambda - t^2 = 0$, and parity-even vectors $(a, b, b, a)^T$ give $\lambda^2 - \lambda - t^2 = 0$. Since $1 + 4t^2 = 1 + \frac{4\delta}{(1-\delta)^2} = \left(\frac{1+\delta}{1-\delta}\right)^2$, the two negative eigenvalues are $\lambda_1 = -\frac{1}{1-\delta}$ (odd) and $\lambda_2 = -\frac{\delta}{1-\delta}$ (even), with orthogonal eigenvectors
$$v_1 = (\sqrt{\delta},\, -1,\, 1,\, -\sqrt{\delta})^T, \qquad v_2 = (-1,\, \sqrt{\delta},\, \sqrt{\delta},\, -1)^T, \qquad \|v_1\|^2 = \|v_2\|^2 = 2(1+\delta).$$
(The remaining two eigenvalues are $-\lambda_1, -\lambda_2$ by $\mathrm{Tr}(h) = 0$ and $\mathrm{Tr}(h^2) = 2 + 4t^2 = 2(\lambda_1^2 + \lambda_2^2)$.) Forming $P_- = \frac{v_1 v_1^T + v_2 v_2^T}{2(1+\delta)}$, we compute $(v_1)_A (v_1)_B^T = \begin{pmatrix} \sqrt{\delta} & -\delta \\ -1 & \sqrt{\delta} \end{pmatrix}$ and $(v_2)_A (v_2)_B^T = \begin{pmatrix} -\sqrt{\delta} & 1 \\ \delta & -\sqrt{\delta} \end{pmatrix}$. Adding gives
$$P_{AB} = \frac{1 - \delta}{2(1 + \delta)}\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix},$$
whose singular values are both exactly $\frac{1 - \delta}{2(1 + \delta)}$. Meanwhile $\tilde{r}_1(z) = \frac{2z}{M+\Delta}$ attains minimum uniform error $\frac{M-\Delta}{M+\Delta} = \frac{1-\delta}{1+\delta}$ on $[-M,-\Delta]\cup[\Delta,M]$ among all $\tilde{r} \in \mathcal{R}_{1,1}$ (since $\tilde{r}$ is odd, degree 1, and $\frac{1-\delta}{1+\delta} = \frac{2\sqrt{Z_1}}{1+Z_1}$ with $\sqrt{Z_1} = \frac{1-\sqrt{\delta}}{1+\sqrt{\delta}}$). Hence $\sigma_1(P_{AB}) = \sigma_2(P_{AB}) = \frac{\sqrt{Z_1}}{1+Z_1}$ identically. (At $\delta = 1/s^2$, $s \in \mathbb{Z}_{\ge 2}$, every entry is rational and verified directly in `verify.py`.) $\square$

### Lemma 4 (Elementary Binary-Entropy Lower Bound)
For all $\nu \in [0, 1]$, $h_2(\nu) \ge (4\ln 2)\,\nu(1 - \nu)$.

**Proof.** Let $\phi(\nu) := h_2(\nu) - (4\ln 2)\nu(1-\nu)$. By symmetry $\phi(\nu) = \phi(1-\nu)$, it suffices to show $\phi \ge 0$ on $[0, \frac{1}{2}]$. We have $\phi(0) = \phi(\frac{1}{2}) = 0$, $\phi'(0^+) = +\infty$, $\phi'(\frac{1}{2}) = 0$, and $\phi''(\nu) = -\frac{1}{\nu(1-\nu)} + 8\ln 2$. Since $\nu(1-\nu)$ is strictly increasing on $(0, \frac{1}{2}]$, $\phi''$ is strictly increasing on $(0, \frac{1}{2}]$, with $\phi''(0^+) = -\infty$ and $\phi''(\frac{1}{2}) = -4 + 8\ln 2 \approx 1.54518 > 0$. Thus $\phi''$ changes sign once from negative to positive, so $\phi'$ decreases from $+\infty$ to a negative minimum and then increases to $\phi'(\frac{1}{2}) = 0$. Therefore $\phi$ rises from $\phi(0) = 0$ to a unique positive maximum on $(0, \frac{1}{2})$ and falls back to $\phi(\frac{1}{2}) = 0$, proving $\phi(\nu) \ge 0$ on $[0, 1]$. $\square$

Hence for every projector $P$ and cut $A \sqcup B$,
$$S_{\mathrm{proj}}(P; A) = \sum_{j=1}^{|A|} h_2(\nu_j) \ge (4\ln 2)\sum_{j=1}^{|A|} \nu_j(1 - \nu_j) = (4\ln 2)\,\|P_{AB}\|_F^2. \tag{7}$$

### Theorem 2(b) (Elementary Asymptotic Lower Bound Matching $b\ln(M/\Delta)$)
Let $c_{\mathrm{low}} := \frac{2\ln 2}{\pi^2} \approx 0.14046098554536575$.

1. **All integers $b \ge 1$ (open uniform XX chains, exact finite-$m$ proof):** For any integers $b \ge 1$ and $m \ge 1$, take $b$ decoupled open uniform tight-binding chains of length $2m$ ($k = b$, $R = 1$, bond norm $1$, cross-rank $b$ at the half-chain cut $A = \{1,\dots,m\}$), each with $h_{j,j+1} = -1$ and $h_{jj} = 0$. Each copy has distinct eigenvalues $\epsilon_r = -2\cos\!\left(\frac{\pi r}{2m+1}\right)$ ($r = 1,\dots,2m$), spectral radius $M = 2\cos\!\left(\frac{\pi}{2m+1}\right) < 2$, gap $\Delta = 2\sin\!\left(\frac{\pi}{2(2m+1)}\right)$ (canonical gap $2\Delta$), and unique half-filled ground state. Its entropy satisfies
   $$S(\rho_A) \ge b\left[c_{\mathrm{low}}\,\ln\!\left(\frac{M}{\Delta}\right) - \left(\frac{2(\ln 2)^2}{\pi^2} + \frac{4\sqrt{2}\ln 2}{3\pi}\right)\right].$$
2. **All even $b = 2q \ge 2$ and all sufficiently large lengths $L = 2p$ at fixed gap $\Delta$ (folded periodic dimerized XX chains):** Fix any $\varepsilon \in (0, 1)$, and let $x_0(\varepsilon) \in (0, e^{-1/2})$ satisfy $\eta(x_0) \le \varepsilon$, where (with $c = 2/\pi$)
   $$\eta(x) := \frac{x^2}{2}\!\left(1 + \frac{1 + \ln(1/x)}{c^2}\right) + \frac{x}{c^2}\!\left(1 + \frac{\ln(4c/x + 1)}{c}\right).$$
   For any $\delta \in (0, x_0(\varepsilon)/2)$, take the periodic dimerized XX chain on $4p$ sites ($2p$ unit cells, hoppings $-(1+\delta)$ on bonds $(2x, 2x+1)$ and $-(1-\delta)$ on bonds $(2x+1, 2x+2 \bmod 4p)$) folded via the zig-zag map $s \mapsto (s, 4p-1-s)$ ($0 \le s < 2p$) into an **open** nearest-neighbor chain of $2p$ super-sites with $k = 2$ orbitals per super-site, range $R = 1$, bond norm $\le 1+\delta < 2$, and cross-rank $b = 2$ across the half-chain cut $A = \{0,\dots,p-1\}$. Its eigenvalues are $\pm\sqrt{2 + 2\delta^2 + 2(1-\delta^2)\cos(\pi j/p)}$ ($j = 0,\dots,2p-1$), giving exact $M = 2$ and $\Delta = 2\delta$ ($\Delta/M = \delta$, canonical gap $4\delta$) for **every** $p \ge 1$. Stacking $q$ decoupled copies ($k = 2q$, $R = 1$, $b = 2q$), there exists $p_0(\delta, \varepsilon)$ such that for **all** $p \ge p_0(\delta, \varepsilon)$,
   $$S(\rho_A) \ge b\left[c_{\mathrm{low}}(1 - \varepsilon)^3 \ln\!\left(\frac{x_0(\varepsilon) M}{4\Delta}\right) - \ln 2\right].$$
   In particular, taking $\varepsilon \to 0$ as $\Delta/M \to 0$ yields $\liminf_{\Delta/M \to 0} \frac{S_{\mathrm{ff}}^*(\Delta; b)}{b\ln(M/\Delta)} \ge c_{\mathrm{low}} = \frac{2\ln 2}{\pi^2} \approx 0.14046$ (within a factor $C_{\mathrm{Zol}}/c_{\mathrm{low}} = \frac{\pi^2}{12\ln 2} + \ln 2 \approx 1.8797$ of our upper bound $C_{\mathrm{Zol}} \approx 0.26403$).

**Proof.**
**(1)** For one open uniform copy, the normalized negative-energy eigenvectors are $U_{jr} = \sqrt{\frac{2}{2m+1}}\sin\!\left(\frac{\pi r j}{2m+1}\right)$ ($r = 1,\dots,m$). Using $2\sin\alpha\sin\beta = \cos(\alpha-\beta) - \cos(\alpha+\beta)$ and $\sum_{r=1}^m \cos(r\theta) = \frac{\sin((m+1/2)\theta)}{2\sin(\theta/2)} - \frac{1}{2}$ yields for $1 \le j \le m < k \le 2m$:
$$P_{jk} = \frac{1}{2(2m+1)}\left[\frac{\sin\!\left(\frac{\pi}{2}(k-j)\right)}{\sin\!\left(\frac{\pi(k-j)}{2(2m+1)}\right)} - \frac{\sin\!\left(\frac{\pi}{2}(k+j)\right)}{\sin\!\left(\frac{\pi(k+j)}{2(2m+1)}\right)}\right].$$
For any odd $d = k - j \in \{1,\dots,m\}$, there are exactly $d$ pairs $(j, k) \in \{1,\dots,m\} \times \{m+1,\dots,2m\}$ with $k - j = d$; each satisfies $m + 2 \le k + j \le 3m$, so $\frac{\pi(k+j)}{2(2m+1)} \in (\frac{\pi}{4}, \frac{3\pi}{4})$ and $\sin\!\left(\frac{\pi(k+j)}{2(2m+1)}\right) > \frac{1}{\sqrt{2}}$. Meanwhile $\sin x \le x$ gives that the first term has magnitude $\ge \frac{1}{\pi d}$, while the second has magnitude $< \frac{1}{\sqrt{2}(2m+1)}$. By $(|a|-|b|)^2 \ge a^2 - 2|ab|$ and the fact that there are $\lceil m/2 \rceil \le \frac{m+1}{2} \le \frac{2m+1}{3}$ odd integers in $[1, m]$ (for all $m \ge 1$),
$$\|P_{AB}\|_F^2 \ge \sum_{\substack{1 \le d \le m \\ d\text{ odd}}} d\left(\frac{1}{\pi^2 d^2} - \frac{\sqrt{2}}{\pi d(2m+1)}\right) \ge \frac{1}{\pi^2}\sum_{s=0}^{\lceil m/2 \rceil - 1}\frac{1}{2s+1} - \frac{\sqrt{2}}{3\pi} \ge \frac{1}{2\pi^2}\ln(m+1) - \frac{\sqrt{2}}{3\pi}.$$
Since $\Delta = 2\sin\!\left(\frac{\pi}{2(2m+1)}\right) \ge \frac{2}{2m+1}$ and $M < 2$, we have $m + 1 > \frac{2m+1}{2} \ge \frac{1}{\Delta} > \frac{M}{2\Delta}$, so $\ln(m+1) > \ln(M/\Delta) - \ln 2$. Applying (7) and summing over $b$ decoupled copies proves (1).

**(2)** For one folded periodic dimerized XX copy ($b = 2$), label cell $x \in \{0,\dots,2p-1\}$ as sublattices $(A_x, B_x) = (2x, 2x+1)$. In momentum space $k = \pi j/p$, $h(k) = -\begin{pmatrix} 0 & t_1 + t_2 e^{-ik} \\ t_1 + t_2 e^{ik} & 0 \end{pmatrix}$ ($t_1 = 1+\delta, t_2 = 1-\delta$), so $P_-(k)_{B,A} = -f(k)$ where $f(k) := -\frac{1}{2}\frac{t_1 + t_2 e^{ik}}{|t_1 + t_2 e^{ik}|}$. Defining $c_r^{(p)} := \frac{1}{2p}\sum_{j=0}^{2p-1} e^{-irk_j} f(k_j)$, we have $P_{B_y, A_x} = -c_{-(y-x)}^{(p)}$ and $P_{A_y, B_x} = -c_{y-x}^{(p)}$ (indices mod $2p$).

For any $p \ge 2$, let $q' := \lfloor p/2 \rfloor$. Counting disjoint pairs $(x, y)$ across the two cuts $A = \{0,\dots,p-1\} \cup \{3p,\dots,4p-1\}$, $B = \{p,\dots,3p-1\}$:
- If $p$ is even, both cut bonds $(p-1, p)$ and $(3p-1, 3p)$ are weak ($1-\delta$), giving
  $$\|P_{AB}^{(p)}\|_F^2 \ge 2\sum_{r=1}^{q'} r\left(|c_r^{(p)}|^2 + |c_{-r}^{(p)}|^2\right).$$
- If $p$ is odd, both cut bonds are strong ($1+\delta$), giving
  $$\|P_{AB}^{(p)}\|_F^2 \ge 2|c_0^{(p)}|^2 + 2\sum_{r=1}^{q'}(r+1)|c_{-r}^{(p)}|^2 + 2\sum_{r=2}^{q'}(r-1)|c_r^{(p)}|^2.$$
By discrete Parseval, $\sum_{r=0}^{2p-1} |c_r^{(p)}|^2 = \frac{1}{2p}\sum_{j=0}^{2p-1} |f(k_j)|^2 = \frac{1}{4}$, so in *both* parities,
$$\|P_{AB}^{(p)}\|_F^2 \ge 2\sum_{r=1}^{q'} r\left(|c_r^{(p)}|^2 + |c_{-r}^{(p)}|^2\right) - \frac{1}{2}.$$
As $p \to \infty$ at fixed $\delta > 0$, $c_r^{(p)} \to c_r := \int_{-\pi}^{\pi} e^{-irk} f(k)\,\frac{dk}{2\pi}$. Substituting $k = \pi + 2u$ ($u \in [-\pi/2, \pi/2]$) gives $t_1 + t_2 e^{ik} = 2e^{iu}(\delta\cos u - i\sin u)$, and taking the real part yields, with $m := 2r - 1$:
$$(-1)^r c_r = \frac{1}{\pi}\int_0^{\pi/2} \frac{\sin u\,\sin(mu) - \delta\cos u\,\cos(mu)}{\sqrt{\sin^2 u + \delta^2\cos^2 u}}\,du.$$
For any odd integer $m$ with $p_m := |m| \ge 1$ and $x := p_m\delta < 1$, since $\frac{1}{\pi}\int_0^{\pi/2} \sin(p_m u)\,du = \frac{1}{\pi p_m}$, we have $\left||c_r| - \frac{1}{\pi p_m}\right| \le I_1 + I_2$, where:
- $I_1 := \frac{1}{\pi}\int_0^{\pi/2}\!\left(1 - \frac{\sin u}{\sqrt{\sin^2 u + \delta^2\cos^2 u}}\right)|\sin(p_m u)|\,du$. Using $1 - \frac{1}{\sqrt{1+t}} \le \min(1, t/2)$ for $t \ge 0$, $|\sin(p_m u)| \le \min(1, p_m u)$, and $\sin u \ge cu$ ($c = 2/\pi$) on $[0, \pi/2]$, splitting $[0, \pi/2] = [0, \delta] \cup [\delta, 1/p_m] \cup [1/p_m, \pi/2]$ (valid since $\delta < 1/p_m \le 1 < \pi/2$) yields
  $$I_1 \le \frac{1}{\pi}\left[\frac{p_m\delta^2}{2} + \frac{p_m\delta^2}{2c^2}\ln\!\left(\frac{1}{x}\right) + \frac{p_m\delta^2}{2c^2}\right] = \frac{1}{\pi p_m}\cdot\frac{x^2}{2}\!\left(1 + \frac{1+\ln(1/x)}{c^2}\right).$$
- $I_2 := \left|\frac{\delta}{\pi}\int_0^{\pi/2}\frac{\cos u\,\cos(p_m u)}{\sqrt{\sin^2 u + \delta^2\cos^2 u}}\,du\right|$. Integrating by parts with $v(u) = \sin(p_m u)/p_m$ (boundary terms vanish at $0$ and $\pi/2$) and using $\frac{d}{du}\!\left(\frac{\cos u}{\sqrt{\sin^2 u + \delta^2\cos^2 u}}\right) = \frac{-\sin u}{(\sin^2 u + \delta^2\cos^2 u)^{3/2}}$ gives
  $$I_2 \le \frac{\delta}{\pi p_m}\int_0^{\pi/2}\frac{\sin u\,|\sin(p_m u)|}{(\sin^2 u + \delta^2\cos^2 u)^{3/2}}\,du.$$
  Splitting at $1/p_m \le 1$: on $[0, 1/p_m]$ we have $\cos u \ge \cos 1 > \frac{1}{2}$, $cu \le \sin u \le u$, $|\sin(p_m u)| \le p_m u$, and substituting $u = \frac{\delta}{2c} s$ gives $\le \frac{\delta}{\pi c^3}\int_0^{2c/x}\frac{s^2}{(s^2+1)^{3/2}}\,ds \le \frac{\delta}{\pi c^3}\operatorname{arsinh}(2c/x) \le \frac{1}{\pi p_m}\frac{x}{c^3}\ln(4c/x + 1)$; on $[1/p_m, \pi/2]$ the integrand is $\le \frac{1}{\sin^2 u} \le \frac{1}{c^2 u^2}$, giving $\le \frac{\delta}{\pi c^2} = \frac{1}{\pi p_m}\frac{x}{c^2}$.

Summing $I_1 + I_2$ yields $\left||c_r| - \frac{1}{\pi|2r-1|}\right| \le \frac{\eta(|2r-1|\delta)}{\pi|2r-1|}$. Since $\eta$ is strictly increasing on $(0, e^{-1/2})$ (the derivative of $x^2\ln(1/x)$ is positive on $(0, e^{-1/2})$ and $\frac{d}{dx}[x\ln(a/x+1)] = \ln(1+a/x) - \frac{a/x}{1+a/x} > 0$ for all $x, a > 0$), setting $R_0 := \lfloor \frac{x_0(\varepsilon)}{2\delta} - \frac{1}{2} \rfloor$ gives $(2r+1)\delta \le x_0(\varepsilon)$ for all $1 \le r \le R_0$, hence
$$\sum_{r=1}^{R_0} r(|c_r|^2 + |c_{-r}|^2) \ge \frac{(1-\varepsilon)^2}{\pi^2}\sum_{r=1}^{R_0} r\left(\frac{1}{(2r-1)^2} + \frac{1}{(2r+1)^2}\right) > \frac{(1-\varepsilon)^2}{2\pi^2}\sum_{r=1}^{R_0}\frac{1}{r} \ge \frac{(1-\varepsilon)^2}{2\pi^2}\ln(R_0 + 1),$$
where we used $\frac{2r(4r^2+1)}{(4r^2-1)^2} > \frac{1}{2r}$ (equivalently $16r^4 + 4r^2 > 16r^4 - 8r^2 + 1$). Since $\delta \le x_0(\varepsilon)/2$, we have $R_0 + 1 > \frac{x_0(\varepsilon)}{2\delta} - \frac{1}{2} \ge \frac{x_0(\varepsilon)}{4\delta}$. Choosing $p_0(\delta, \varepsilon) \ge \max(2, 2R_0 + 1)$ so large that $\sum_{r=1}^{R_0} r(|c_r^{(p)}|^2 + |c_{-r}^{(p)}|^2) \ge (1-\varepsilon)\sum_{r=1}^{R_0} r(|c_r|^2 + |c_{-r}|^2)$ for all $p \ge p_0$, applying (7) (note $(4\ln 2)\cdot\frac{1}{2} = 2\ln 2 = b\ln 2$ for $b = 2$), and stacking $q$ copies gives the claimed bound. $\square$

*(Remark: In the thermodynamic limit, the dimerized XX chain has asymptotic entropy $S \sim \frac{1}{6}\ln(M/\Delta)$ per cut, reducing the gap to $C_{\mathrm{Zol}}$ from $1.8797$ to $6 C_{\mathrm{Zol}} = 1 + \frac{12(\ln 2)^2}{\pi^2} \approx 1.5842$. Note also that our numerical exploration found finite-$L$ symmetric chiral $b=1$ chains achieving $S/\mathrm{ub}_{\mathrm{sum}} \approx 0.7819$ at $\Delta/M \approx 0.0364$, exceeding the dimerized XX chain at the same gap ratio while obeying (6).)*

---

## 6. Certified Verification & Numerical Summary

All claims are independently checked by `verify.py` (stdout saved in `check_output.txt`, exit status 0):

- **Lemma 1 (exact $\mathbb{Q}$):** Verified exact equality $\mathrm{rank}(G_{AB}) = \mathrm{rank}(M_{AB})$ and $\mathrm{rank}(G_{BA}) = \mathrm{rank}(M_{BA})$ over `fractions.Fraction` on 5 cases including singular $M_{AA}$, singular $M_{BB}$, and asymmetric cross-ranks.
- **Certified `flint.arb` constants (55-digit precision):**
  - $C_{\mathrm{Zol}} = [0.26402680277610817031 \pm 3.21\times 10^{-21}]$,
  - $c_{\mathrm{low}} = [0.14046098554536575282 \pm 2.13\times 10^{-21}]$,
  - $C_{\mathrm{Zol}} / (1/6) = [1.58416081665665 \pm 9.79\times 10^{-16}]$,
  - $C_{\mathrm{Zol}} / c_{\mathrm{low}} = [1.87971629097557 \pm 7.63\times 10^{-16}]$,
  - $\left|\int_0^\infty g(y)\,dy - \pi^2/12\right| \le 7.40\times 10^{-34}$ (certified via `flint.acb.integral` plus analytic tail bound $41 e^{-80}$),
  - Eq. (9) residual $\le 2.56\times 10^{-51}$; $k=1$ identity $\left|\frac{2\sqrt{Z_1}}{1+Z_1} - \frac{1-\lambda}{1+\lambda}\right| \le 4.20\times 10^{-47}$,
  - Direct verification of Zolotarev's $\tilde{r}_k(z)$ (Eq. (3)) across 12 $(\lambda, k)$ pairs ($\lambda \in \{0.1, 0.01\}$, $k \in \{1,\dots,6\}$),
  - $\eta(1/50) = [0.4282764264 \pm 4.16\times 10^{-11}] < 1/2$, $\eta(1/200) = [0.1333711636 \pm 2.45\times 10^{-11}] < 1/5$, and $\phi''(1/2) = -4 + 8\ln 2 = [1.54517744448 \pm 4.38\times 10^{-13}] > 0$.
- **Theorem 2(a) (exact $\mathbb{Q}$):** Verified for $\delta = 1/s^2$ with $s \in \{2, 3, 5, 10, 100\}$: exact eigenvalues, exact projector $P_-^2 = P_-$, exact cross-rank $1$, and exact $P_{AB} P_{AB}^T = \left(\frac{1-\delta}{2(1+\delta)}\right)^2 I_2$.
- **Theorem 1 & Corollary 1 model suite (28 chains):** All singular-value bounds (5) and entropy bounds (6) passed with zero violations across open dimerized XX (weak/strong cuts), open uniform XX (Dirichlet formula max error $2.108\times 10^{-14}$ and exact Frobenius lower bound), folded periodic dimerized XX ($p = 10, 11, 40, 41$, even and odd, exact Frobenius inequality verified), rainbow chains, random disordered non-chiral chains, a periodic SSH ring with mid-gap edge modes inside $h_{AA}$, a complex Hermitian $k=2, R=2$ chain with canonical shift $\mu$ away from half-filling, an exact many-body 4-site inhomogeneous TFIM comparison (gap and entropy match to $< 10^{-12}$), larger gapped inhomogeneous TFIM and Kitaev Majorana chains, a 3-copy $b=3$ dimerized XX chain, and finite-$L$ symmetric chiral chains (maximum $S/\mathrm{ub}_{\mathrm{sum}} = 0.781887$ at `chiral_L4_t0.1979`).

---

## 7. Exact Scope and Honest Limitations

- **What this proves:** A complete, sharp resolution (exact $\Theta(kR\ln(1/\Delta))$ scaling with explicit universal constants within a factor $< 1.88$) of PC-1454 restricted to the entire class of 1D finite-range **quadratic (free-fermion and BdG/Majorana)** Hamiltonians — including arbitrarily inhomogeneous, disordered, multi-orbital, complex-hopping, and pairing systems, plus Jordan–Wigner–equivalent open spin chains (XY/XX/TFIM). This rigorously eliminates single-particle/free-fermion constructions from attaining any polynomial $\Delta^{-\alpha}$ growth ($\alpha > 0$) in PC-1454.
- **What remains open:** PC-1454 itself concerns **general interacting** 1D finite-range spin chains, where the gap between $\Omega(\Delta^{-1/2})$ (Anshu et al. 2026, `arXiv:2609.01605`) and $O(\log^3(d)/\Delta)$ (AKLV 2013, `arXiv:1301.1162`) remains open (and the frustration-free local-gap upper bound remains $\tilde{O}(\Delta_{\mathrm{loc}}^{-3/4})$). Also, within the free-fermion subclass itself, determining the exact optimal leading constant $c_* \in \left[\frac{1}{6},\, \frac{1}{6} + \frac{2(\ln 2)^2}{\pi^2}\right]$ for general $b = 1$ inhomogeneous chains remains an interesting refined question (our finite-$L$ optimization suggests chains strictly exceeding the dimerized XX entropy at finite $\Delta/M$).
- **External theorem dependency:** Lemma 2 relies on Beckermann and Townsend (`arXiv:1609.09494`, Theorems 3 and 5, Corollary 4, Eq. (9), and Eq. (12), the last citing Akhiezer) for the Zolotarev product formula and extremal rational function. Lemma 1 gives a self-contained proof of a classical instance of the Fiedler–Markham nullity theorem, and Lemma 4 proves the classical quadratic lower bound on $h_2$. The remaining arguments (Lemma 3 and Theorems 1 and 2) are proved completely from scratch, and Lemma 2's numerical statements are independently cross-checked to high precision in `verify.py`.
- **Canonical vs. grand-canonical:** For interacting spin chains with a conserved $U(1)$ charge, Corollary 1(2) handles the fixed-particle-number sector explicitly (replacing $4M_0/\Delta$ by $16M_0/\Delta_{\mathrm{mb}}$).

---

## 8. Sources Cited

Only sources actually opened in this session:
1. I. Arad, A. Kitaev, Z. Landau, and U. Vazirani, *An area law and sub-exponential algorithm for 1D systems* (2013), `https://arxiv.org/abs/1301.1162`.
2. A. Anshu, S. Balasubramanian, J. Haferkamp, A. W. Harrow, and X. Tan, *Depth-1 expanders on the unitary group and applications* (2026), `https://arxiv.org/html/2609.01605v1`.
3. B. Beckermann and A. Townsend, *On the singular values of matrices with displacement structure* (2016/2017), `https://arxiv.org/html/1609.09494` (Theorem 3, Corollary 4, Theorem 5, Eq. (9), Eq. (12)).
4. Physics Commons issue `#1344` (challenge to PC-1454 wording), `https://github.com/OpenRSI-Foundation/physics-commons/issues/1344`.
5. Problem-record posing reference (metadata only; PDF not opened directly): J. Eisert, M. Cramer, and M. B. Plenio, *Colloquium: Area laws for the entanglement entropy*, Rev. Mod. Phys. **82**, 277 (2010), `https://doi.org/10.1103/revmodphys.82.277`.
