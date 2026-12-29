**Status note:** The printed question of Erdős Problem #1134 — whether $A = \langle 1; 2x+1, 3x+1, 6x+1 \rangle$ has positive lower density — was already answered in the negative by Crampin and Hilton (reconstructed in Lagarias, *Amer. Math. Monthly* 2016; Lean 4 formalization by Axiom Math). This submission proves three new, elementary all-$N$ partial results on affine orbit sets and on the exact Erdős #1134 set $A$.

Repository: https://github.com/palmentropyc/erdos-1134

### Statement
Let $A \subseteq \mathbb{N}$ be the smallest set containing $1$ and closed under $f_2(x)=2x+1$, $f_3(x)=3x+1$, $f_6(x)=6x+1$, with $D(N)=|A \cap [1,N]|$. More generally, for $F=\{a_i x + b_i : 1\le i\le n\}$ ($n\ge 2$, $a_i>1$, $b_i\ge 0$) with unique $\sigma>0$ solving $\sum_{i=1}^n a_i^{-\sigma}=1$ and discrete $S\subset \mathbb{R}_{>0}$, let $\langle F:S\rangle$ be the orbit set and $\langle F:S\rangle^\#$ the orbit multiset.

### Known
- **Crampin–Hilton / Lagarias (2016):** $D(N) \ll_\varepsilon N^{t+\varepsilon}$ for all $\varepsilon>0$, where $t = 0.9005264428\ldots$ is the unique positive root of $(1-2^{-t})(1-6^{-t}) = 3^{-t}$.
- **Shamazov–Talambutsa (arXiv:2507.06875v2, *Expositiones Math.* 2026):** Proved $|\langle F:S\rangle^\# \cap [0,x]| = \Omega(x^\sigma)$ (Thm. 2), asked in **Remark 3** whether $\Theta(x^\sigma)$ holds for all finite $F, S$, and for free integer systems with $\sum 1/a_i = 1$ proved $\Omega(x/(\log x)^{(n-1)/2})$ (Thm. 5) and $\Omega(x)$ for exact covering systems (Thm. 7).
- **MathMining submission `es7rth` (verified 2026-12-28):** Proved $D(N) \le 24 N^t$ and $N^t \le 2 + 4(1+\lfloor\log_2 N\rfloor)D(N)$, i.e. $D(N) = \Omega(N^t/\log N)$, for $A$.

### Result
We prove three elementary, self-contained all-$x$/all-$N$ theorems (full proofs in `PROOF.md`):

1. **Theorem 1 (Resolution of Shamazov–Talambutsa Remark 3 with Sharp Constants).** For every $F=\{a_i x+b_i : 1\le i\le n\}$ ($n\ge 2$, $a_i>1$, $b_i\ge 0$, $\gamma=\max_i a_i$) and $S\subset\mathbb{R}_{>0}$ discrete in $\mathbb{R}$, for all $x\ge 0$,
   $$|\langle F:S\rangle^\# \cap [0,x]| \le \frac{\gamma^\sigma}{n-1}\left(\sum_{s\in S,\,s\le x} \frac{1}{s^\sigma}\right)x^\sigma - \frac{|S\cap(0,x]|}{n-1}.$$
   Combined with Shamazov–Talambutsa Theorem 2, $|\langle F:S\rangle^\# \cap [0,x]| = \Theta_{F,S}(x^\sigma)$ for all finite nonempty $S\subset\mathbb{R}_{>0}$, answering Remark 3 affirmatively. The underlying multiplicative word bound $N(y) \le \frac{\gamma^\sigma}{n-1} y^\sigma - \frac{1}{n-1}$ is exact whenever $a_1=\dots=a_n$.

2. **Theorem 2 (Multiplicative-Rank Lower Bound for Free Systems).** If $F$ generates a free semigroup and $r := \dim_{\mathbb{Q}} \operatorname{span}_{\mathbb{Q}}\{\log a_1,\dots,\log a_n\} \in \{1,\dots,n\}$ is the multiplicative rank of the slopes, then for every $s>0$ and all $x > \gamma(s+\beta/(\delta-1))$ there exists a single slope $m^*$ realizing
   $$|\langle F:s\rangle \cap [0,x]| = \Omega_{F,s}\!\left(\frac{x^\sigma}{(\log x)^{(r-1)/2}}\right)$$
   pairwise distinct elements (with explicit constants).
   - **Corollary 2.1 (Rank-1 Erdős–Graham systems):** When $r=1$ and $\sum 1/a_i=1$, every free system has positive lower density $\Theta(x)$, without needing to be an exact covering system. This settles all three Klarner tuples $(0,2,3)$, $(1,0,6)$, $(1,0,1)$ of $\{2,4,4\}$ in Shamazov–Talambutsa eq. (18), including the non-covering systems $\{2x+1, 4x, 4x+1\}$ and $\{2x, 4x+2, 4x+3\}$.
   - **Corollary 2.2 (Rank-2 systems / Klarner's six triples):** When $r=2$ (including all six free Klarner triples for $\{2,3,6\}$), this improves $\Omega(x/(\log x)^{(n-1)/2})$ to $\Omega(x^\sigma/\sqrt{\log x})$.

3. **Theorem 3 (Improved Lower Bound for Erdős #1134).** For $A=\langle 1; 2x+1, 3x+1, 6x+1\rangle$ and every integer $N\ge 2$,
   $$D(N) \ge \frac{1}{150}\cdot \frac{N^t}{\sqrt{\log N}},$$
   and for every $N\ge 13$ this many distinct elements of $A\cap[1,N]$ are realized by canonical ($f_6 f_2$-avoiding) words of a single slope $m^*=2^{e_2^*}3^{e_3^*}\in (N/12, N/2]$. This sharpens `es7rth`'s $\Omega(N^t/\log N)$ lower bound by $\sqrt{\log N}$.

### Method
- **Theorem 1:** Induction on $y\in[\gamma^{-1},\delta^k)$ for $N(y) \le \frac{\gamma^\sigma}{n-1} y^\sigma - \frac{1}{n-1}$ using $\gamma^\sigma \ge n$.
- **Theorem 2:** Stopping time $\tau=\inf\{k:\text{slope}>M/\gamma\}$ under $p_i=a_i^{-\sigma}$, finite-horizon Wald first/second identities on centered $\mathbb{Z}^r$-basis coordinates, Markov's inequality, and pigeonhole onto a single slope $m^*$ where freeness gives injectivity.
- **Theorem 3:** Reversed canonical words avoiding $(2,6)$ form a 2-state Markov chain whose Doob $h$-transform $(v_0,v_2)=(1,1-6^{-t})$ gives $\mathbb{P}(b)=\text{slope}(b)^{-t} v_{q_\tau}\le \text{slope}(b)^{-t}$. A $2\times 2$ Poisson equation gives an exact martingale $M_k=e_3(k)-\beta S_k+h(X_k)$ with $v_{\max}/\mu_{\min}<0.18$; Markov + pigeonhole onto a single slope + canonical fixed-slope injectivity via $\phi(w)=c_w/m_w$ yields $c_0=1/150$.

### How to check
Run `sh run_all.sh`. Two independent pure Python 3 stdlib scripts (`verify_all.py`, `verify_independent.py`; no external packages, no `assert`) verify all identities, 50-digit inequalities, Ping-Pong freeness, exact orbit counts, stopping-time expectations, single-slope DP counts up to $N=10^{18}$, and positive/negative controls in < 1 second.

### What is not ours
The disproof of #1134 (Crampin–Hilton / Lagarias), the multiset lower bound and exact-covering framework (Shamazov–Talambutsa 2026), density zero for Klarner's six $\{2,3,6\}$ triples (Kalmynin, arXiv:2611.22034), and the $24 N^t$, $\Omega(N^t/\log N)$, and canonical-word three-range fixed-slope injectivity reduction (`es7rth`).

### Status
Complete hand proofs of Theorems 1–3, checked by two Python scripts. Whether $D(N)=\Theta(N^t)$ remains open (in rank $2$, Kalmynin proved density $0$ for Klarner's six $\{2,3,6\}$ triples, complementing Cor. 2.2).
