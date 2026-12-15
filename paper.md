# A discrepancy bound for the Flavius Josephus sieve

**Rudy Alvarez** · 15 December 2026

*AI-assisted research preprint · [Code and verification](README.md) · [Citation](CITATION.cff) · [CC BY 4.0](LICENSE-CC-BY-4.0)*

## Abstract

At step $k$ of the Flavius Josephus sieve, every $(k+1)$-st entry of the remaining list is deleted. We estimate the count $F(N)$ of permanent survivors in $[1,N]$. The cumulative rounding error admits an exact centered recurrence in terms of the fractional parts of interpolated quotient crossings, including skipped quotient levels and integer crossings. On short dyadic blocks, freezing a single numerator reduces the subinterval arc discrepancy of these feedback-coupled crossings to that of an explicit smooth phase, via a contraction factor of $2$. This yields a general transfer theorem: any exponent pair $(\kappa, 1/2+\kappa)$ (possibly with an arbitrarily small $\varepsilon$-loss) implies $F(N) = 2\sqrt{N/\pi} + O_{\kappa,\varepsilon}(N^{\kappa/(2+2\kappa)+\varepsilon})$. A self-contained elementary differencing proof in Appendix A supplies $\kappa = 1/6$ and gives $O_\varepsilon(N^{1/14+\varepsilon})$; applying Bourgain's exponent pair $(\varepsilon+13/84, \varepsilon+55/84)$ sharpens the error to $O_\varepsilon(N^{13/194+\varepsilon})$.

## Introduction

Start with the increasing list of positive integers. At stage $k \ge 1$, count positions afresh from $1$ and delete every $(k+1)$-st entry simultaneously. Thus stage $1$ removes the even integers, stage $2$ removes entries in positions $3,6,9,\ldots$ of the odd integers, and so on. Write $F(N)$ for the number of integers in $[1,N]$ that survive every stage, and $a(n)$ for the $n$-th permanent survivor ([OEIS A000960](https://oeis.org/A000960)).

Improving an earlier $O(N^{3/8})$ error term of Brun, Andersson [And98, p. 301 & Satz 7] proved

```math
F(N) = 2\sqrt{N/\pi} + O(N^{1/6}), \qquad a(n) = \frac{\pi}{4} n^2 + O(n^{4/3}).
```

The sequence $a(n)$ also forms the zeroth column of the Tchoukaillon array $`(\text{Ч}_{i,j})_{i,j\ge 0}`$, whose zeroth row consists of the Tchoukaillon numbers ([OEIS A002491](https://oeis.org/A002491)). Along the zeroth row, Erdős and Jabotinsky [EJ58] proved $`\text{Ч}_{0,j} = (j+1)^2/\pi + O((j+1)^{4/3})`$. Broline and Loeb [BL95, Theorem 9] state the linear error $O(j+1)$, but Knuth [Knu26, answer to exercise 11] reports that this sharper bound was not actually proved. Recently, Li [Li26, Theorem 1] proved the uniform asymptotic

```math
\text{Ч}_{i,j} = \frac{(\pi i + 2j + 2)^2}{4\pi} + O\!\left((i+j+1)^{4/3}\right)
```

over the entire array, settling a conjecture of Beluhov and recovering Andersson's $O(n^{4/3})$ bound on the zeroth column. Independently, Leonov [Leo26a] obtained $O(n^{(c+1)^2/(c(2c+1))})$ for linear-modulus queue sieves $m_x = cx + O(1)$ (which specializes at $c=1$ to $O(n^{4/3})$ for the Flavius column), and proved partition dualities for Josephus-type sieves in [Leo26b].

In this paper we restrict attention to the Flavius column ($j=0$) and improve the $O(N^{1/6})$ counting error (equivalently, the $O(n^{4/3})$ survivor error). The main analytic obstacle is feedback: each floor-function rounding error shifts the arguments of all later stages. Section 1 expresses this dependence by an exact centered recurrence. Section 2 isolates a local discrepancy contraction lemma that decouples the feedback on short blocks without assuming pointwise Lipschitz continuity of the fractional part. Sections 3 and 4 combine this contraction with smooth exponential-sum bounds and Erdős–Turán truncation to prove the following transfer theorem.

**Theorem 1 (Exponent-pair transfer).** *Let $\kappa \in [0, 1/2)$ be such that $(\kappa+\eta, 1/2+\kappa+\eta)$ is an exponent pair for every sufficiently small $\eta > 0$ (in the sense of Definition 3.1 below). Then for all positive integers $N$ and every $\varepsilon > 0$,*

```math
F(N) = 2\sqrt{N/\pi} + O_{\kappa,\varepsilon}\!\left(N^{\kappa/(2+2\kappa)+\varepsilon}\right). \qquad (1)
```

**Corollary 2 (Self-contained elementary bound).** *For all positive integers $N$ and every $\varepsilon > 0$,*

```math
F(N) = 2\sqrt{N/\pi} + O_\varepsilon\!\left(N^{1/14+\varepsilon}\right), \qquad a(n) = \frac{\pi}{4} n^2 + O_\varepsilon\!\left(n^{8/7+\varepsilon}\right).
```

*This follows from Theorem 1 with $\kappa = 1/6$ and is proved without invoking Bourgain's theorem or the Exponent Database via Proposition A.1 in Appendix A.*

**Corollary 3 (Bourgain bound).** *For all positive integers $N$ and every $\varepsilon > 0$,*

```math
F(N) = 2\sqrt{N/\pi} + O_\varepsilon\!\left(N^{13/194+\varepsilon}\right), \qquad a(n) = \frac{\pi}{4} n^2 + O_\varepsilon\!\left(n^{1+13/97+\varepsilon}\right). \qquad (2)
```

*This follows from Theorem 1 with $\kappa = 13/84$, using Bourgain's exponent pair $(\varepsilon+13/84, \varepsilon+55/84)$ [Bou17, Theorem 6].*

**Remark 4 (General exponent pairs and the $\beta(1/2)$ barrier).** *Applying the same truncation in Section 4 with a general exponent pair $(k,\ell)$ and cutoff $H = \lfloor \sqrt{J}/s^\rho \rfloor$ gives an error $O_\varepsilon(N^{\rho/2+\varepsilon})$, where $\rho = (\ell-1/2)/(1+k)$ when $\ell - k \ge 1/2$ (worst scale $J \asymp s$) and $\rho = k/(2+3k-2\ell)$ when $\ell - k \le 1/2$ (worst scale at the $H=1$ crossover $J \asymp s^{2\rho}$). Even if different exponent pairs are used at different dyadic scales $J$, at the single scale $J \asymp s^{(1-\alpha)/2}$ with $H = \sqrt{J}/s^\alpha$ one has $T \asymp Hs/\sqrt{J} = s^{1-\alpha} \asymp J^2$, i.e. $J \asymp T^{1/2}$. Improving $\alpha = 13/97$ within this framework therefore requires improving the critical-line exponential-sum exponent $\beta(1/2) \le 1/4 + 13/84$ [Bou17], so off-symmetry hull vertices cannot improve $13/194$. Conversely, under the Exponent Pair Hypothesis ($\kappa = 0$), Theorem 1 yields $F(N) = 2\sqrt{N/\pi} + O_\varepsilon(N^\varepsilon)$: neither the endpoint estimate $O(1)$ nor the small-frequency bound $O(\log N)$ creates a secondary barrier.*

---

## 1. Crossings, centered identity, and endpoint estimate

Let $X_k$ denote the number of integers in $[1,N]$ remaining after stage $k$. They form an initial segment of the surviving list, so

```math
X_0 = N, \qquad X_k = X_{k-1} - \left\lfloor \frac{X_{k-1}}{k+1} \right\rfloor \qquad (k \ge 1). \qquad (3)
```

Write $q_k = \lfloor X_{k-1}/(k+1) \rfloor$ for the $k$-th quotient. Since $X_k \le X_{k-1}$ and $k+1$ increases, the sequence $`(q_k)_{k\ge 1}`$ is nonincreasing. Once $q_k = 0$, every subsequent quotient vanishes and $`X_m = X_{k-1} = F(N)`$ for all $m \ge k-1$.

For every integer $j \ge 1$, define the crossing index

```math
v_j = \max\{k \ge 1 : X_{k-1} \ge j(k+1)\}
```

with the convention $v_j = 0$ if the set is empty, and set

```math
\theta_j = \frac{X_{v_j} - j v_j}{2j}, \qquad w_j = v_j + \theta_j.
```

Define also

```math
P_0 = 1, \qquad P_n = \prod_{i=1}^n \left(1 + \frac{1}{2i}\right) \quad (n \ge 1),
```

and for $j \ge 1$ and $j \ge 2$ respectively,

```math
W_j = P_{j-1}\!\left(w_j + \tfrac{1}{2}\right), \qquad b_j = \frac{P_{j-2}}{2(j-1)}.
```

**Lemma 5 (Centered crossing identity).** *For every positive integer $N$:*
1. *For every $j \ge 1$, $0 \le \theta_j < 1$, so $\lfloor w_j \rfloor = v_j$ and $`\{w_j\} = \theta_j`$.*
2. *For every $j \ge 2$,*

   ```math
   w_{j-1} = w_j + \frac{w_j + \{w_j\}}{2(j-1)}, \qquad W_{j-1} - W_j = b_j\!\left(\{w_j\} - \tfrac{1}{2}\right). \qquad (4)
   ```

3. *The weights $b_j$ are positive and strictly decreasing, with $b_{j+1}/b_j = (2j-1)/(2j)$ for $j \ge 2$, and $b_j \asymp j^{-1/2}$.*
4. *$`W_1 - F(N) \in \{0, 1/2\}`$.*

*Proof.* (1) If $v_j = 0$, then $X_{v_j} = N \ge 0 = j v_j$. If $v_j = k \ge 1$, then $q_k \ge j$ and $X_{k-1} = (k+1)q_k + r_k$ with $r_k \in [0, k]$, so the update (3) yields $X_k = k q_k + r_k \ge j k = j v_j$ (even when $q_k > j$). In either case, maximality of $v_j$ means stage $k = v_j+1$ fails the threshold, so $X_{v_j} < j(v_j+2)$. Thus $0 \le X_{v_j} - j v_j < 2j$, giving $0 \le \theta_j < 1$ (including exact integer crossings $\theta_j = 0$ and the case $v_j = 0$).

(2) Fix $j \ge 2$. Monotonicity of $(q_k)$ gives $v_j \le v_{j-1}$, and every stage $k$ with $v_j < k \le v_{j-1}$ satisfies $q_k < j$ and $q_k \ge q_{v_{j-1}} \ge j-1$, hence $q_k = j-1$. Whether this interval is empty (a skipped quotient level) or nonempty,

```math
X_{v_{j-1}} = X_{v_j} - (j-1)(v_{j-1} - v_j).
```

From $2j w_j = j v_j + X_{v_j}$ we have $X_{v_j} = j(2w_j - v_j)$, and likewise $X_{v_{j-1}} = (j-1)(2w_{j-1} - v_{j-1})$. Substituting into $X_{v_{j-1}} + (j-1)v_{j-1} = X_{v_j} + (j-1)v_j$ gives

```math
2(j-1)w_{j-1} = 2j w_j - v_j = 2(j-1)w_j + w_j + \theta_j,
```

which is the first identity in (4). Adding $1/2$ to both sides yields

```math
w_{j-1} + \tfrac{1}{2} = \left(1 + \frac{1}{2(j-1)}\right)\!\left(w_j + \tfrac{1}{2}\right) + \frac{\{w_j\} - 1/2}{2(j-1)}.
```

Multiplying by $P_{j-2}$ and using $P_{j-2}(1 + \frac{1}{2(j-1)}) = P_{j-1}$ gives the centered identity $`W_{j-1} - W_j = b_j(\{w_j\} - 1/2)`$.

(3) Direct computation gives $b_{j+1}/b_j = \frac{P_{j-1}/(2j)}{P_{j-2}/(2(j-1))} = \frac{2j-1}{2j} < 1$. By Stirling's formula,

```math
P_n = \frac{(2n+1)!}{2^{2n}(n!)^2} = (2n+2)\binom{2n+2}{n+1}2^{-(2n+2)} = 2\sqrt{\frac{n+1}{\pi}}\!\left(1 + O\!\left(\frac{1}{n+1}\right)\right), \qquad (5)
```

so $b_j = P_{j-2}/(2(j-1)) \asymp j^{-1/2}$.

(4) After stage $v_1$, every quotient is zero, so $F(N) = X_{v_1}$. Since $0 \le X_{v_1} - v_1 < 2$ and $X_{v_1}, v_1 \in \mathbb{Z}$, we have $`X_{v_1} - v_1 \in \{0, 1\}`$, hence $`\theta_1 \in \{0, 1/2\}`$ and $`W_1 - F(N) = (v_1 + \theta_1 + 1/2) - (v_1 + 2\theta_1) = 1/2 - \theta_1 \in \{0, 1/2\}`$. $\square$

---

Write $s = \sqrt{N}$ and $M = \lfloor s \rfloor$. We assume $N \ge 4$ so $M \ge 2$.

**Lemma 6 (Endpoint estimate and uniform frozen numerator).** *With $s = \sqrt{N}$ and $M = \lfloor s \rfloor$:*
1. *$W_M = 2s/\sqrt{\pi} + O(1)$.*
2. *Uniformly for all integers $1 \le b \le M$,*

   ```math
   W_b = \frac{2s}{\sqrt{\pi}} + O(N^{1/4}),
   ```

   *and in particular $W_b \asymp s$ uniformly for $1 \le b \le M$ once $N$ is sufficiently large.*

*Proof.* Writing $X_{k-1} = (k+1)q_k + r_k$ and $X_k = k q_k + r_k$ with $r_k \in [0, k]$, we have $(k+1)X_k - k X_{k-1} = r_k \in [0, k]$. Telescoping from $k = 1$ to $m$ gives

```math
N \le (m+1)X_m \le N + \frac{m(m+1)}{2} \qquad (m \ge 0). \qquad (6)
```

We first bracket $v_M$:

```math
\frac{s}{\sqrt{M}} - 2 \le v_M \le \frac{s}{\sqrt{M - 1/2}}.
```

For the lower bound, let $k = \lfloor s/\sqrt{M} \rfloor - 1$. If $k \le 0$ then $v_M \ge 0 \ge s/\sqrt{M} - 2$ is immediate. If $k \ge 1$, then $k+1 \le s/\sqrt{M}$ implies $k(k+1)M < s^2 = N \le k X_{k-1}$ by (6), so $X_{k-1} > M(k+1)$ and thus $v_M \ge k > s/\sqrt{M} - 2$. For the upper bound, if $k = v_M \ge 1$, combining $X_{k-1} \ge M(k+1)$ with $k X_{k-1} \le s^2 + k(k-1)/2$ from (6) gives $(M - 1/2)k^2 + (M + 1/2)k \le s^2$, hence $k < s/\sqrt{M - 1/2}$.

Since $s/\sqrt{M - 1/2} - s/\sqrt{M} \ll s M^{-3/2} \ll M^{-1/2}$, setting $z = v_M + 1$ gives $z = s/\sqrt{M} + O(1)$ and $z \asymp \sqrt{M}$. By (6) at $m = v_M$, $X_{v_M} = s^2/z + O(z)$, so

```math
w_M + \tfrac{1}{2} = \tfrac{1}{2}\!\left(z + \frac{X_{v_M}}{M}\right) = \tfrac{1}{2}\!\left(z + \frac{s^2}{Mz}\right) + O\!\left(\frac{z}{M}\right) = \frac{s}{\sqrt{M}} + \frac{(z - s/\sqrt{M})^2}{2z} + O\!\left(\frac{z}{M}\right) = \frac{s}{\sqrt{M}} + O(M^{-1/2}).
```

Multiplying by $P_{M-1} = 2\sqrt{M/\pi}(1 + O(1/M))$ from (5) and using $s/M = O(1)$ yields $W_M = 2s/\sqrt{\pi} + O(1)$.

Finally, summing the centered identity (4) from $j = b+1$ to $M$ and using $b_j \ll j^{-1/2}$ and $`|\{w_j\} - 1/2| \le 1/2`$ gives

```math
|W_b - W_M| \le \frac{1}{2}\sum_{j=b+1}^M b_j \ll \sum_{j=2}^M j^{-1/2} \ll \sqrt{M} \le N^{1/4},
```

which proves part (2). $\square$

---

## 2. Local discrepancy transfer

For a finite sequence of real numbers $`(z_i)_{i \in I}`$ indexed by a nonempty block of consecutive integers $I$, define its unnormalized **subinterval circular discrepancy** by

```math
\mathcal{D}_I(z) = \sup_{I' \subseteq I} \sup_{E} \left| \#\{i \in I' : \{z_i\} \in E\} - |I'|\cdot |E| \right|,
```

where $I'$ runs over all contiguous integer subintervals of $I$ and $E$ runs over all half-open circular arcs on $\mathbb{R}/\mathbb{Z}$ (with $|E| \in [0, 1]$ denoting arc length). Passing to one-sided limits gives the same supremum for open or closed arcs.

**Lemma 7 (Local discrepancy transfer).** *Let $J \ge 2$ be an integer and let $I = [a, b] \cap \mathbb{Z} \subseteq [J, 2J) \cap [2, M]$ be a block of length $|I| \le J/2$. Define the frozen smooth approximation on $I$ by*

```math
f(i) = \frac{W_b}{P_{i-1}} - \frac{1}{2}.
```

*Then:*
1. *For every $i \in I$,*

   ```math
   |w_i - f(i)| \le \frac{b_{i+1}}{P_{i-1}}\,\mathcal{D}_I(w) = \frac{\mathcal{D}_I(w)}{2i} \le \frac{\mathcal{D}_I(w)}{2J}.
   ```

2. *The discrepancies on $I$ satisfy*

   ```math
   \mathcal{D}_I(w) \le \mathcal{D}_I(f) + \frac{|I|}{J}\,\mathcal{D}_I(w), \qquad \text{and hence} \qquad \mathcal{D}_I(w) \le 2\mathcal{D}_I(f). \qquad (7)
   ```

*Proof.* First observe that for any sequence $(z_i)$ and any subinterval $I' \subseteq I$, letting $`N(u) = \#\{i \in I' : \{z_i\} \in [0, u)\}`$ for $u \in [0, 1]$, we have $`\int_0^1 \mathbf{1}_{x < u}\thinspace du = 1 - x`$ for $x \in [0, 1)$, and therefore

```math
\left|\sum_{i \in I'}\!\left(\{z_i\} - \tfrac{1}{2}\right)\right| = \left|\int_0^1 \left(N(u) - |I'|u\right) du\right| \le \sup_{u \in [0,1]} |N(u) - |I'|u| \le \mathcal{D}_I(z). \qquad (8)
```

(1) Fix $i \in I$. By definition of $W_i$ and $f(i)$,

```math
w_i - f(i) = \frac{W_i - W_b}{P_{i-1}} = \frac{1}{P_{i-1}} \sum_{k=i+1}^b b_k\!\left(\{w_k\} - \tfrac{1}{2}\right),
```

with the empty sum equal to $0$ when $i = b$. Write $`S(r) = \sum_{k=i+1}^r (\{w_k\} - 1/2)`$ for $i+1 \le r \le b$. Each interval $[i+1, r]$ is a subinterval of $I$, so $`|S(r)| \le \mathcal{D}_I(w)`$ by (8). Since $b_k$ is positive and decreasing (Lemma 5(3)), summation by parts gives

```math
\left|\sum_{k=i+1}^b b_k\!\left(\{w_k\} - \tfrac{1}{2}\right)\right| = \left|b_b S(b) + \sum_{k=i+1}^{b-1} (b_k - b_{k+1})S(k)\right| \le b_{i+1}\,\mathcal{D}_I(w).
```

Since $b_{i+1} = P_{i-1}/(2i)$ and $i \ge J$, dividing by $P_{i-1}$ proves (1).

(2) Put $`\delta = \mathcal{D}_I(w)/(2J)`$, so $|w_i - f(i)| \le \delta$ for every $i \in I$. Fix any subinterval $I' \subseteq I$ and any half-open circular arc $E \subset \mathbb{R}/\mathbb{Z}$. We claim that

```math
\#\{i \in I' : \{w_i\} \in E\} - |I'|\cdot |E| \le \mathcal{D}_I(f) + 2\delta |I'|. \qquad (9)
```

If $|E| + 2\delta \ge 1$, then $`|I'|(|E| + 2\delta) \ge |I'| \ge \#\{i \in I' : \{w_i\} \in E\}`$, so (9) holds trivially since $`\mathcal{D}_I(f) \ge 0`$. Suppose now that $|E| + 2\delta < 1$, and write $E = [u, v) \pmod 1$ with length $|E| \in [0, 1)$. For any $\varepsilon' \in (0, 1 - |E| - 2\delta)$, let $`E^+_{\varepsilon'} = [u - \delta, v + \delta + \varepsilon') \pmod 1`$. Because $|w_i - f(i)| \le \delta$ implies $`\{f(i)\} \in E^+_{\varepsilon'}`$ whenever $`\{w_i\} \in E`$ (even at jump discontinuities of $`\{\cdot\}`$ or when equality $|w_i - f(i)| = \delta$ is attained on an endpoint), we obtain

```math
\#\{i \in I' : \{w_i\} \in E\} \le \#\{i \in I' : \{f(i)\} \in E^+_{\varepsilon'}\} \le |I'|(|E| + 2\delta + \varepsilon') + \mathcal{D}_I(f).
```

Letting $\varepsilon' \to 0^+$ establishes (9).

For the reverse inequality, note that the complement $E^c = (\mathbb{R}/\mathbb{Z}) \setminus E$ is again a half-open circular arc of length $1 - |E|$, and

```math
|I'|\cdot |E| - \#\{i \in I' : \{w_i\} \in E\} = \#\{i \in I' : \{w_i\} \in E^c\} - |I'|\cdot |E^c|.
```

Applying (9) to $E^c$ yields $`\left|\#\{i \in I' : \{w_i\} \in E\} - |I'|\cdot |E|\right| \le \mathcal{D}_I(f) + 2\delta |I'| \le \mathcal{D}_I(f) + (|I|/J)\mathcal{D}_I(w)`$. Taking the supremum over $I' \subseteq I$ and $E$ proves the first inequality in (7), and $|I| \le J/2$ gives $`\mathcal{D}_I(w) \le 2\mathcal{D}_I(f)`$. $\square$

---

## 3. Smooth phase and exponential sum estimates

### 3.1. Smooth interpolation of $1/P_{j-1}$

For real $v > 0$, define

```math
B(v) = \int_0^1 (1 - u^2)^{v-1}\,du = \frac{1}{2}\int_0^\infty e^{-vz}(1 - e^{-z})^{-1/2}\,dz,
```

where the second form follows from the substitution $1 - u^2 = e^{-z}$.

**Lemma 8 (Smooth phase derivatives).**
1. *For every integer $j \ge 1$, $B(j) = 1/P_{j-1}$.*
2. *For every fixed integer $r \ge 0$ and all real $v \ge 1$,*

   ```math
   B^{(r)}(v) = \frac{(-1)^r}{2}\Gamma\!\left(r + \tfrac{1}{2}\right) v^{-r-1/2} + O_r\!\left(v^{-r-3/2}\right). \qquad (10)
   ```

3. *For $J \ge 1$, define the $J$-dependent phase $G : [1, 2] \to \mathbb{R}$ by*

   ```math
   G(u) = -\frac{4\sqrt{J}}{\sqrt{\pi}}\, B(Ju). \qquad (11)
   ```

   *Then $G$ is independent of $W_b$, $b$, and $m$, and for every fixed integer $p \ge 0$, uniformly for $u \in [1, 2]$,*

   ```math
   G^{(p+1)}(u) = \frac{d^p}{du^p}\!\left(u^{-3/2}\right) + O_p(J^{-1}). \qquad (12)
   ```

*Proof.* (1) Directly $B(1) = 1 = 1/P_0$. Integration by parts (or the Beta-function identity $B(v) = \frac{1}{2}\mathrm{B}(1/2, v) = \frac{\sqrt{\pi}\Gamma(v)}{2\Gamma(v+1/2)}$) gives $B(v+1) = \frac{2v}{2v+1}B(v)$, matching $1/P_j = \frac{2j}{2j+1}(1/P_{j-1})$.

(2) For $v \ge 1$, exponential decay justifies differentiating under the Laplace integral to obtain

```math
B^{(r)}(v) = \frac{(-1)^r}{2}\int_0^\infty z^r e^{-vz}(1 - e^{-z})^{-1/2}\,dz.
```

We claim that $(1 - e^{-z})^{-1/2} - z^{-1/2} = O(z^{1/2})$ for all $z > 0$. For $0 < z \le 1$, Taylor expansion gives $1 - e^{-z} = z(1 - z/2 + O(z^2))$, hence $(1 - e^{-z})^{-1/2} = z^{-1/2} + O(z^{1/2})$. For $z \ge 1$, both $(1 - e^{-z})^{-1/2} \le (1 - e^{-1})^{-1/2}$ and $z^{-1/2} \le 1$ are $O(1) = O(z^{1/2})$. Substituting into the integral yields

```math
B^{(r)}(v) = \frac{(-1)^r}{2}\int_0^\infty z^{r-1/2} e^{-vz}\,dz + O\!\left(\int_0^\infty z^{r+1/2} e^{-vz}\,dz\right),
```

which evaluates to (10).

(3) For $p \ge 0$ and $r = p+1$, differentiating (11) and inserting (10) at $v = Ju$ gives

```math
G^{(p+1)}(u) = -\frac{4\sqrt{J}}{\sqrt{\pi}} J^{p+1} B^{(p+1)}(Ju) = (-1)^p \frac{2\Gamma(p+3/2)}{\sqrt{\pi}}\, u^{-p-3/2} + O_p(J^{-1})
```

uniformly on $[1, 2]$. Since $\frac{2\Gamma(3/2)}{\sqrt{\pi}} = 1$ and $\Gamma(p+3/2) = (p+1/2)\Gamma(p+1/2)$, induction gives $(-1)^p \frac{2\Gamma(p+3/2)}{\sqrt{\pi}} u^{-p-3/2} = \frac{d^p}{du^p}(u^{-3/2})$. $\square$

---

For a block $I = [a, b] \cap \mathbb{Z} \subseteq [J, 2J) \cap [2, M]$ with frozen numerator $C = W_b \asymp s$ and any frequency $m \ge 1$, set

```math
T = \frac{m C \sqrt{\pi}}{4\sqrt{J}}. \qquad (13)
```

Then $T G(j/J) = -m C B(j) = -m W_b/P_{j-1}$, so $m f(j) = -T G(j/J) - m/2$. Writing $\mathrm{e}(v) = e^{2\pi i v}$, conjugation and the constant phase $\mathrm{e}(-m/2)$ give

```math
\left|\sum_{j \in I'} \mathrm{e}(m f(j))\right| = \left|\sum_{j \in I'} \mathrm{e}\!\left(T G(j/J)\right)\right| \qquad (14)
```

for every subinterval $I' \subseteq I$.

### 3.2. Exponent-pair estimates for large parameters

**Definition 3.1 (Exponent pair).** Following Graham–Kolesnik [GK91, Chapter 3], Huxley [Hux96, Chapter 5], and the non-asymptotic formulation of the Analytic Number Theory Exponent Database [ANTEDB, Definition 4.1, Definition 5.1, and Lemma 5.2], a pair $(k, \ell)$ with $0 \le k \le 1/2 \le \ell \le 1$ is an **exponent pair** if for every fixed $\sigma > 0$ ($\sigma \notin \mathbb{N}$ in [GK91]) and every $\eta > 0$, there exist $P = P(k,\ell,\sigma,\eta) \ge 1$, $\delta = \delta(k,\ell,\sigma,\eta) > 0$, and $K = K(k,\ell,\sigma,\eta) > 0$ such that

```math
\left|\sum_{j \in I'} \mathrm{e}\!\left(T F(j/J)\right)\right| \le K \left(\frac{T}{J}\right)^{k+\eta} J^{\ell+\eta}
```

whenever $T \ge J \ge 1$, $I' \subseteq [J, 2J]$ is an interval of integers, and $F \in C^{P+1}([1, 2])$ satisfies

```math
\left|F^{(p+1)}(u) - \frac{d^p}{du^p}(u^{-\sigma})\right| \le \delta \qquad (u \in [1, 2],\; 0 \le p \le P).
```

**Proposition 9 (Large-parameter estimate).** *Let $\kappa \in [0, 1/2)$ and suppose $(\kappa+\eta, 1/2+\kappa+\eta)$ is an exponent pair for every sufficiently small $\eta > 0$. Then for every $\eta > 0$, there exists $J_0 = J_0(\kappa, \eta) \ge 2$ such that for all $J \ge J_0$, all $T \ge J$, and all integer intervals $I' \subseteq [J, 2J]$,*

```math
\left|\sum_{j \in I'} \mathrm{e}\!\left(T G(j/J)\right)\right| \ll_{\kappa,\eta} T^{\kappa+\eta} \sqrt{J}. \qquad (15)
```

*Proof.* Since $T \ge 1$, the bound (15) for one value of $\eta$ implies it for every larger value with the same $J_0$ and implied constant, so it suffices to treat $\eta$ small enough that $(\kappa+\eta/2, 1/2+\kappa+\eta/2)$ is an exponent pair. Apply Definition 3.1 with $\sigma = 3/2 \notin \mathbb{N}$ and $\eta/2$ in place of $\eta$ to the exponent pair $(k, \ell) = (\kappa + \eta/2, 1/2 + \kappa + \eta/2)$ (equivalently, $(k, \ell) = (\kappa, 1/2+\kappa)$ when the set of exponent pairs is closed, as in [ANTEDB, Theorem 5.12]). Let $P$ and $\delta$ be the resulting parameters. By Lemma 8(3), $G$ depends only on $J$ and satisfies $\max_{0\le p\le P}\sup_{u\in[1,2]} |G^{(p+1)}(u) - \frac{d^p}{du^p}(u^{-3/2})| \le C_P J^{-1}$. Choosing $J_0 \ge C_P/\delta$ guarantees the hypothesis for all $J \ge J_0$. Since $(T/J)^{\kappa+\eta} J^{1/2+\kappa+\eta} = T^{\kappa+\eta}\sqrt{J}$, we obtain (15). $\square$

The two concrete inputs used in Corollaries 2 and 3 are:
- **Classical pair $(\kappa = 1/6)$:** $(1/6, 2/3)$ ([GK91, Chapter 3]; [ANTEDB, Proposition 5.10]; also proved directly for our specific $G$ with an explicit $\sqrt{\log(2J)}$ factor in Appendix A).
- **Bourgain's pair $(\kappa = 13/84)$:** $(\varepsilon + 13/84, \varepsilon + 55/84)$ for every $\varepsilon > 0$ ([Bou17, Theorem 6, pp. 20–21 of arXiv:1408.5794]; [ANTEDB, Theorem 5.12]).

### 3.3. Elementary bound for small parameters

**Lemma 10 (Small-parameter estimate).** *There exists an absolute constant $J_1 \ge 2$ such that for all $J \ge J_1$, all $0 < T < J$, and all integer intervals $I' \subseteq [J, 2J)$,*

```math
\left|\sum_{j \in I'} \mathrm{e}\!\left(T G(j/J)\right)\right| \ll \sqrt{J} + \frac{J}{T}. \qquad (16)
```

*Proof.* By Lemma 8(3), on $[1, 2]$ we have $G'(u) = u^{-3/2} + O(J^{-1})$ and $G''(u) = -\frac{3}{2}u^{-5/2} + O(J^{-1})$. Since $2^{-3/2} > 0.35$ and $\frac{3}{2}\cdot 2^{-5/2} > 0.26$, there exists an absolute constant $J_1 \ge 2$ such that for all $J \ge J_1$ and $u \in [1, 2]$,

```math
\frac{1}{4} \le G'(u) \le \frac{3}{2}, \qquad \frac{1}{4} \le -G''(u) \le 2. \qquad (17)
```

Write $\phi(j) = T G(j/J)$ and $\Delta_j = \phi(j+1) - \phi(j)$ for $j, j+1 \in I'$. By the mean value theorem and (17),

```math
\frac{T}{4J} \le \Delta_j \le \frac{3T}{2J}, \qquad \frac{T}{4J^2} \le \Delta_j - \Delta_{j+1} \le \frac{2T}{J^2}.
```

In particular, the increments $\Delta_j$ are strictly decreasing, so reversing the order of summation (or conjugating and shifting by $+1$) produces strictly increasing increments $1 - \Delta_j$ suitable for the Kusmin–Landau inequality [MV, Theorem 16.5]: if $\alpha_1, \ldots, \alpha_L$ have increasing first differences in $[\Delta, 1-\Delta]$ with $0 < \Delta \le 1/2$, then $|\sum_{n=1}^L \mathrm{e}(\alpha_n)| \le \cot(\pi\Delta/2) \ll \Delta^{-1}$.

*Case 1: $T \le J/4$.* Then $\frac{T}{4J} \le \Delta_j \le \frac{3}{8} < \frac{1}{2}$, so $1 - \Delta_j \in [\frac{5}{8}, 1 - \frac{T}{4J}] \subset [\frac{T}{4J}, 1 - \frac{T}{4J}]$ is strictly increasing. (Any fixed threshold $T \le c J$ with $c < 2/3$ works identically.) Applying [MV, Theorem 16.5] to $-\phi(j) + j$ gives $|\sum_{j \in I'} \mathrm{e}(\phi(j))| \ll J/T$.

*Case 2: $J/4 < T < J$.* Then $0 < \Delta_j \le 3/2$ and $\Delta_j - \Delta_{j+1} \ge T/(4J^2) > 1/(16J)$. Thus $\Delta_j$ can pass within $J^{-1/2}$ of at most two integers ($0$ and $1$). Around each such integer $k$, the strictly decreasing increments satisfying $|\Delta_j - k| \le J^{-1/2}$ form a contiguous block of length at most $2 J^{-1/2} / (1/(16J)) + 1 = O(\sqrt{J})$. Deleting those indices splits $I'$ into at most $3$ contiguous runs on each of which $k + J^{-1/2} < \Delta_j < k + 1 - J^{-1/2}$ for a fixed integer $`k \in \{0, 1\}`$. On each run, subtracting $kj$ leaves $\mathrm{e}(\phi(j))$ unchanged and places $1 - (\Delta_j - k) \in (J^{-1/2}, 1 - J^{-1/2})$, so [MV, Theorem 16.5] contributes $O(\sqrt{J})$ per run; the deleted indices and $O(1)$ run endpoints contribute $O(\sqrt{J})$ trivially.

Combining both cases yields (16). $\square$

---

## 4. Truncation, block summation, and proof of Theorem 1

*Proof of Theorem 1.* Fix $\kappa \in [0, 1/2)$ satisfying the hypothesis of Theorem 1, and let $\eta > 0$ be small. Set

```math
\alpha = \frac{\kappa}{1 + \kappa}, \qquad \text{so } \kappa(1 - \alpha) = \alpha.
```

Choose a power of two $`J_* = 2^{r_0} \ge \max(J_0(\kappa, \eta), J_1, 4)`$, where $J_0(\kappa, \eta)$ is from Proposition 9 and $J_1$ is from Lemma 10. Take $N$ sufficiently large that $`M = \lfloor s \rfloor \ge J_*`$ and $W_b \asymp s$ uniformly for $1 \le b \le M$ by Lemma 6(2).

Consider any dyadic $J = 2^r$ with $`J_* \le J \le M`$ and any block $I = [a, b] \cap \mathbb{Z} \subseteq [J, 2J) \cap [2, M]$ of length $|I| \le J/2$. Let $f(i) = W_b/P_{i-1} - 1/2$ be the frozen phase from Lemma 7. We claim that

```math
\mathcal{D}_I(f) \ll_{\kappa,\eta} \sqrt{J}\, s^{\alpha + \eta}. \qquad (18)
```

Put $H = \lfloor \sqrt{J}/s^\alpha \rfloor$. If $H = 0$, then $\sqrt{J} < s^\alpha$, so the trivial bound gives $`\mathcal{D}_I(f) \le |I| \le J < \sqrt{J}\thinspace  s^\alpha`$, establishing (18).

Suppose now that $H \ge 1$. Then $\frac{1}{2}\sqrt{J}/s^\alpha < H \le \sqrt{J}/s^\alpha \le \sqrt{s}$. Fix any subinterval $I' \subseteq I$ of length $L = |I'| \le J$. Applying the Erdős–Turán inequality [MV, Theorem F.3] to the $L$ points $`(\{f(j)\})_{j \in I'}`$ with parameter $H$ gives

```math
\sup_E \left|\#\{j \in I' : \{f(j)\} \in E\} - L |E|\right| \le \frac{L}{H+1} + 3 \sum_{m=1}^H \frac{1}{m} \left|\sum_{j \in I'} \mathrm{e}(m f(j))\right|.
```

Taking the supremum over $I' \subseteq I$ and using $L \le J$, we obtain

```math
\mathcal{D}_I(f) \ll \frac{J}{H} + \sum_{m=1}^H \frac{1}{m} \sup_{I' \subseteq I} \left|\sum_{j \in I'} \mathrm{e}(m f(j))\right|. \qquad (19)
```

For each $1 \le m \le H$, recall $T = m W_b \sqrt{\pi}/(4\sqrt{J}) \asymp m s/\sqrt{J}$ from (13) and the identity (14). Since $m \le H \le \sqrt{J}/s^\alpha$, we have $T \ll s^{1-\alpha} \le s$ uniformly. Splitting the sum in (19) according to $T \ge J$ (Proposition 9) and $T < J$ (Lemma 10) gives

```math
\begin{aligned}
\mathcal{D}_I(f) &\ll_{\kappa,\eta} \frac{J}{H} + \sum_{m=1}^H \frac{1}{m} \sqrt{J}\, s^{\eta/2} \left(\frac{ms}{\sqrt{J}}\right)^\kappa + \sum_{m=1}^H \frac{1}{m}\!\left(\sqrt{J} + \frac{J^{3/2}}{ms}\right) \\
&\ll_{\kappa,\eta} \frac{J}{H} + \sqrt{J}\, s^{\eta/2}\!\left(\frac{s}{\sqrt{J}}\right)^\kappa H^\kappa \log(2H) + \sqrt{J}\log(2H) + \frac{J^{3/2}}{s},
\end{aligned}
```

where we used $\sum_{m=1}^H m^{\kappa-1} \le H^\kappa \sum_{m=1}^H m^{-1} \ll H^\kappa \log(2H)$ (valid for all $\kappa \ge 0$) and $\sum_{m=1}^H m^{-2} < \pi^2/6$. Now check each term:
- $J/H \le 2\sqrt{J}\thinspace  s^\alpha \le 2\sqrt{J}\thinspace  s^{\alpha+\eta}$;
- $(s/\sqrt{J})^\kappa H^\kappa \le (s/\sqrt{J})^\kappa (\sqrt{J}/s^\alpha)^\kappa = s^{\kappa(1-\alpha)} = s^\alpha$, and $\log(2H) \ll \log(2s) \ll_\eta s^{\eta/2}$;
- $\sqrt{J}\log(2H) \ll_\eta \sqrt{J}\thinspace  s^\eta \le \sqrt{J}\thinspace  s^{\alpha+\eta}$ (when $\kappa > 0$, even $\log(2H) \ll_\kappa s^\alpha$ with no $\eta$ needed);
- $J^{3/2}/s = \sqrt{J}\thinspace (J/s) \le \sqrt{J} \le \sqrt{J}\thinspace  s^{\alpha+\eta}$ since $J \le M \le s$.

This proves (18).

By Lemma 7(2), $`\mathcal{D}_I(w) \le 2\mathcal{D}_I(f) \ll_{\kappa,\eta} \sqrt{J}\thinspace  s^{\alpha+\eta}`$. Applying summation by parts once more to the centered identity (4) with positive decreasing weights $b_j$ (Lemma 5(3)) and partial-sum bound (8) yields the block estimate

```math
\left|\sum_{j=a}^b b_j\!\left(\{w_j\} - \tfrac{1}{2}\right)\right| \le b_a\,\mathcal{D}_I(w) \ll J^{-1/2} \cdot \sqrt{J}\, s^{\alpha+\eta} = s^{\alpha+\eta}, \qquad (20)
```

in which the $J^{-1/2}$ weight cancels $\sqrt{J}$ completely.

Finally, partition $[2, M] \cap \mathbb{Z}$ disjointly into the bounded initial set $`[2, J_*) \cap \mathbb{Z}`$ and the half-open dyadic ranges $[J, 2J) \cap [2, M]$ for $J = 2^r$ with $`J_* \le J \le M`$. Each dyadic range has at most $J$ integers and splits into at most two disjoint blocks $I = [a, b] \cap \mathbb{Z}$ of length $|I| \le J/2$ (since $J \ge 4$ is even). There are at most $2(\lfloor \log_2 M \rfloor + 1) = O(\log s)$ such blocks. Telescoping (4) from $j = 2$ to $M$ gives

```math
|W_1 - W_M| \le \sum_{j=2}^{J_*-1} \frac{b_j}{2} + \sum_{I} \left|\sum_{j \in I} b_j\!\left(\{w_j\} - \tfrac{1}{2}\right)\right| \ll_{\kappa,\eta} 1 + s^{\alpha+\eta}\log s \ll_{\kappa,\eta} s^{\alpha + 2\eta}.
```

Combining this with $F(N) = W_1 + O(1)$ (Lemma 5(4)), $W_M = 2s/\sqrt{\pi} + O(1)$ (Lemma 6(1)), and $s = N^{1/2}$, and choosing $\eta = \varepsilon$, completes the proof of (1). $\square$

*Proof of Corollaries 2 and 3.* Corollary 2 follows by substituting Proposition A.1 (with $\kappa = 1/6$, where the extra $\sqrt{\log(2J)}$ factor is absorbed into $s^{\eta/2}$) in place of Proposition 9 in the proof above, giving $\alpha/2 = \frac{1/6}{2(7/6)} = 1/14$. Corollary 3 follows from Theorem 1 with $\kappa = 13/84$ via [Bou17, Theorem 6], giving $\alpha/2 = \frac{13/84}{2(97/84)} = 13/194$.

To invert $F(N) = 2\sqrt{N/\pi} + O_\varepsilon(N^{\alpha/2+\varepsilon})$ to the $n$-th survivor $a(n)$, evaluate at $N = a(n)$ (where $F(a(n)) = n$). Then $a(n) \asymp n^2$, so

```math
\sqrt{a(n)} = \frac{\sqrt{\pi}}{2} n + O_\varepsilon\!\left(a(n)^{\alpha/2+\varepsilon}\right) = \frac{\sqrt{\pi}}{2} n + O_\varepsilon\!\left(n^{\alpha + 2\varepsilon}\right).
```

Squaring both sides yields $a(n) = \frac{\pi}{4}n^2 + O_\varepsilon(n^{1+\alpha+2\varepsilon})$, giving $1 + \alpha = 8/7$ for $\kappa = 1/6$ and $1 + \alpha = 1 + 13/97$ for $\kappa = 13/84$. $\square$

---

## 5. Scope and comparison with the Tchoukaillon array

This paper estimates the counting function $F(N)$ and, by inversion, the asymptotic position of the $n$-th survivor $a(n)$ along the **zeroth column** ($j=0$) of the Tchoukaillon array. It does **not**:
- bound individual survivor gaps $a(n+1) - a(n)$ beyond what follows trivially from the global error term;
- prove a linear error $O(n)$ for the Flavius column (the analogous $O(j+1)$ error stated in [BL95] for the opposite edge, the zeroth row $`\text{Ч}_{0,j}`$, is itself unproved according to [Knu26]); or
- improve Li's uniform interior estimate $O((i+j+1)^{4/3})$ for $`\text{Ч}_{i,j}`$ [Li26].

The supplied Python checks (`checks/flavius.py`, `checks/scale.py`, `checks/sums.py`), C program (`checks/error.c`) and Lean file (`lean/Crossings.lean`) check finite crossing identities and block discrepancy inequalities, and tabulate sizes of the exponential sums and of the error $F(N) - 2\sqrt{N/\pi}$; none certifies the analytic exponential-sum bounds or asymptotic exponents.

---

## Appendix A. Elementary differencing

To make Corollary 2 completely self-contained (independent of Bourgain's theorem and the Exponent Database), we prove the required $\kappa = 1/6$ bound directly for our phase $G(u) = -4\sqrt{J/\pi}\thinspace B(Ju)$.

**Proposition A.1.** *For all integers $J \ge 2$, all $T \ge J$, and all integer intervals $I' \subseteq [J, 2J]$,*

```math
\left|\sum_{n \in I'} \mathrm{e}\!\left(T G(n/J)\right)\right| \ll \sqrt{J}\, T^{1/6}\sqrt{\log(2J)}. \qquad (A.1)
```

*Proof.* If $2J \in I'$, remove that endpoint. Its summand has absolute value one, which the bound in (A.1) absorbs. We can therefore assume $I' \subseteq [J,2J)$ and $|I'| \le J$. Write $S$ for the sum over this interval.

By Lemma 8(3), on $[1, 2]$ we have $G''(u) = -\frac{3}{2}u^{-5/2} + O(J^{-1})$ and $G'''(u) = \frac{15}{4}u^{-7/2} + O(J^{-1})$, so there exists an absolute constant $J_2 \ge 2$ such that $-G''(u)$ and $G'''(u)$ are bounded above and below by positive absolute constants on $[1, 2]$ for all $J \ge J_2$. For $J < J_2$ the trivial bound $|S| \le J < J_2$ already implies (A.1), so assume $J \ge J_2$.

Write $S = \sum_{n \in I'} \mathrm{e}(T G(n/J))$. If $T \ge J^3$, then $|S| \le J \le \sqrt{J}\thinspace  T^{1/6}$ trivially. Assume therefore that $J \le T < J^3$, and set $D = \lfloor J/T^{1/3} \rfloor$. Since $J/T^{1/3} > 1$, we have $1 \le D \le J^{2/3} \le J$ and $D \asymp J/T^{1/3}$.

Extending $`a_n = \mathrm{e}(T G(n/J))\mathbf{1}_{n \in I'}`$ by zero off $I'$, we apply van der Corput's averaged differencing inequality [MV, Lemma 16.8]: writing $`D S = \sum_m \sum_{h=0}^{D-1} a_{m+h}`$, the outer sum has at most $|I'| + D - 1 \le J + D$ nonzero terms, so Cauchy–Schwarz and expanding the square yield

```math
|S|^2 \le \frac{J + D}{D^2}\!\left(D |I'| + 2 \sum_{1 \le d < D} (D - d)|C_d|\right) \ll \frac{J^2}{D} + \frac{J}{D}\sum_{1 \le d < D} |C_d|, \qquad (A.2)
```

where $C_d = \sum_{n \in I' \cap (I' - d)} \mathrm{e}(\psi_d(n))$ and $\psi_d(x) = T(G((x+d)/J) - G(x/J))$.

On the overlap $I' \cap (I' - d)$, both $x/J$ and $(x+d)/J$ lie in $[1, 2]$. By the fundamental theorem of calculus and the constant-sign bounds on $G''$ and $G'''$,

```math
-\psi_d'(x) = -\frac{T}{J}\int_0^{d/J} G''\!\left(\frac{x}{J} + u\right)du \asymp \frac{Td}{J^2}, \qquad \psi_d''(x) = \frac{T}{J^2}\int_0^{d/J} G'''\!\left(\frac{x}{J} + u\right)du \asymp \frac{Td}{J^3} =: \lambda.
```

Thus the successive increments $\Delta_n = \psi_d(n+1) - \psi_d(n)$ are strictly increasing with $-\Delta_n \asymp Td/J^2$ and $\Delta_{n+1} - \Delta_n \asymp \lambda$. Choose a small absolute constant $c_0 > 0$ such that $Td/J^2 < c_0$ implies $|\Delta_n| \le 1/2$.

- *Small-slope branch ($Td/J^2 < c_0$):* Here $1 + \Delta_n \in [1/2, 1 - c_1 Td/J^2] \subset [c_1 Td/J^2, 1 - c_1 Td/J^2]$ is strictly increasing, so Kusmin–Landau [MV, Theorem 16.5] gives $|C_d| \ll J^2/(Td)$.
- *Large-slope branch ($Td/J^2 \ge c_0$):* Here $\lambda = Td/J^3 \ge c_0/J$, so $1/\sqrt{\lambda} \ll \sqrt{J} \ll J\sqrt{\lambda}$. We claim $|C_d| \ll J\sqrt{\lambda} + 1/\sqrt{\lambda}$ (cf. [MV, Theorem 16.7]), which therefore reduces to $|C_d| \ll J\sqrt{\lambda}$. Indeed, if $\lambda \ge 1/16$ then $|C_d| \le J \le 4J\sqrt{\lambda}$ trivially. If $\lambda < 1/16$, then the $\Delta_n$ cover a total range $O(J\lambda)$ and hence approach at most $O(1 + J\lambda)$ integers within $\sqrt{\lambda} < 1/4$. Since $\Delta_{n+1} - \Delta_n \gg \lambda$, at most $O(1/\sqrt{\lambda})$ increments fall within $\sqrt{\lambda}$ of each integer, totaling $O((1+J\lambda)/\sqrt{\lambda})$ removed indices. On each of the $O(1 + J\lambda)$ remaining runs, subtracting an integer linear phase and applying Kusmin–Landau costs $O(1/\sqrt{\lambda})$, while the $O(1 + J\lambda)$ run-endpoint terms are also $O((1 + J\lambda)/\sqrt{\lambda})$ because $\lambda < 1/16$ implies $1 < 1/\sqrt{\lambda}$. This proves $|C_d| \ll J\sqrt{\lambda} + 1/\sqrt{\lambda} \ll J\sqrt{\lambda}$.

Summing over $1 \le d < D$ and using $T \ge J$ and $D \le J/T^{1/3}$ gives

```math
\sum_{1 \le d < D} |C_d| \ll \frac{J^2}{T}\sum_{d=1}^{D-1} \frac{1}{d} + \sqrt{\frac{T}{J}}\sum_{d=1}^{D-1} d^{1/2} \ll \frac{J^2}{T}\log(2J) + \sqrt{\frac{T}{J}}\, D^{3/2} \ll J\log(2J).
```

Substituting this into (A.2) and using $D \asymp J/T^{1/3}$ yields $|S|^2 \ll (J^2/D)\log(2J) \ll J T^{1/3}\log(2J)$, proving (A.1). $\square$

---

## Verification and provenance

This AI-assisted preprint grew out of work on describing sets through their exclusions. AI systems contributed to the mathematical arguments, drafting, code and internal review. The manuscript is open for independent peer review. Corrections and pointers to earlier results are welcome.

[Reproduction instructions](README.md#reproduction) cover the numerical checks and the [finite Lean proofs](lean/Crossings.lean). The discrepancy transfer and asymptotic estimates are arguments in this manuscript.

## References

- **[And98]** M. E. Andersson, *Das Flaviussche Sieb*, Acta Arith. **85** (1998), no. 4, 301–307. [DOI:10.4064/aa-85-4-301-307](https://doi.org/10.4064/aa-85-4-301-307) · [PDF](https://matwbn.icm.edu.pl/ksiazki/aa/aa85/aa8542.pdf)
- **[ANTEDB]** T. Tao, T. Trudgian, and A. Yang, *Analytic Number Theory Exponent Database (ANTEDB)*, Blueprint (accessed 2026-12-15): [Chapter 4 (Phase functions, Def. 4.1)](https://teorth.github.io/expdb/blueprint/beta-chapter.html) and [Chapter 5 (Exponent pairs, Def. 5.1, Lem. 5.2, Prop. 5.10, Thm. 5.12)](https://teorth.github.io/expdb/blueprint/exponent-pairs-chapter.html).
- **[BL95]** D. M. Broline and D. E. Loeb, *The combinatorics of Mancala-type games: Ayo, Tchoukaillon, and $1/\pi$*, UMAP J. **16** (1995), no. 1, 21–36. [arXiv:math/9502225](https://arxiv.org/abs/math/9502225)
- **[Bou17]** J. Bourgain, *Decoupling, exponential sums and the Riemann zeta function*, J. Amer. Math. Soc. **30** (2017), no. 1, 205–224 (Theorem 6; pp. 20–21 in [arXiv:1408.5794](https://arxiv.org/abs/1408.5794)).
- **[EJ58]** P. Erdős and E. Jabotinsky, *On sequences of integers generated by a sieving process*, Nederl. Akad. Wetensch. Proc. Ser. A **61** = Indag. Math. **20** (1958), 115–128.
- **[GK91]** S. W. Graham and G. Kolesnik, *Van der Corput's Method of Exponential Sums*, London Math. Soc. Lecture Note Ser., vol. 126, Cambridge University Press, 1991.
- **[Hux96]** M. N. Huxley, *Area, Lattice Points, and Exponential Sums*, London Math. Soc. Monographs (N.S.), vol. 13, Clarendon Press, Oxford University Press, 1996.
- **[Knu26]** D. E. Knuth, *The Art of Computer Programming*, Volume 4, Pre-Fascicle 14A: *Bipartite Matching*, draft of 18 September 2026 (accessed 2026-12-15), Section 7.5.1, exercise 11 and its answer. [PS](https://cs.stanford.edu/~knuth/fasc14a.ps.gz)
- **[Leo26a]** A. Leonov, *Queue sieves: the Seidov rearrangement, Tchoukaillon solitaire, and Gamma-function constants for Josephus-type sieves*, Zenodo (2026). [DOI:10.5281/zenodo.23915662](https://doi.org/10.5281/zenodo.23915662) · [Record 23915663](https://zenodo.org/records/23915663)
- **[Leo26b]** A. Leonov, *Conjugate partitions and a duality for Josephus-type sieves, with a note on signed sums of primes*, Zenodo (2026). [DOI:10.5281/zenodo.23222515](https://doi.org/10.5281/zenodo.23222515) · [Record 23222515](https://zenodo.org/records/23222515)
- **[Li26]** S. Li, *Asymptotics of the Tchoukaillon array and a conjecture of Beluhov*, preprint (Aug. 2026). [arXiv:2608.17517](https://arxiv.org/abs/2608.17517)
- **[MV]** H. L. Montgomery and R. C. Vaughan, *Multiplicative Number Theory II: Primes and Sieves*, author-hosted PDF (accessed 2026-12-15), Theorem 16.5 (Kusmin–Landau), Theorem 16.7 (second-derivative estimate), Lemma 16.8 (van der Corput differencing), and Theorem F.3 (Erdős–Turán inequality). [PDF](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf)
- **[OEIS]** OEIS Foundation Inc., *The On-Line Encyclopedia of Integer Sequences*: [A000960](https://oeis.org/A000960) (Flavius Josephus's sieve) and [A002491](https://oeis.org/A002491) (Tchoukaillon numbers).
