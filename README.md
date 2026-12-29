# Erdős Problem #1134: Sharp Multiset Bounds, Multiplicative-Rank Lower Bounds, and an $\Omega(N^t/\sqrt{\log N})$ Lower Bound

The printed question of Erdős Problem #1134 (whether $A = \langle 1; 2x+1, 3x+1, 6x+1 \rangle$ has positive lower density) was already answered in the negative by Crampin and Hilton (reconstructed in Lagarias 2016). This repository presents three elementary, self-contained all-$N$ partial results proved by hand:

1. **Theorem 1:** Resolves Remark 3 of Shamazov and Talambutsa (arXiv:2507.06875v2, *Expositiones Mathematicae* 2026) affirmatively by proving the sharp explicit upper bound $|\langle F:S \rangle^\# \cap [0, x]| \le \frac{\gamma^\sigma}{n-1}(\sum_{s\in S,\, s\le x} s^{-\sigma}) x^\sigma - \frac{|S\cap(0,x]|}{n-1}$, establishing $|\langle F:S \rangle^\# \cap [0, x]| = \Theta_{F,S}(x^\sigma)$ for all finite $F, S$.
2. **Theorem 2:** Replaces the exponent $(n-1)/2$ in Shamazov–Talambutsa Theorem 5 by $(r-1)/2$, where $r = \dim_{\mathbb{Q}}\operatorname{span}_{\mathbb{Q}}\{\log a_1,\dots,\log a_n\}$ is the multiplicative rank of the slopes. This proves positive lower density $\Theta(x)$ for every rank-$1$ free Erdős–Graham system (including non-covering Klarner tuples such as $\{2x+1, 4x, 4x+1\}$ and $\{2x, 4x+2, 4x+3\}$) and sharpens Klarner's six $\{2,3,6\}$ triples to $\Omega(x/\sqrt{\log x})$.
3. **Theorem 3:** Improves the lower bound for the exact Erdős #1134 set $A$ from $\Omega(N^t/\log N)$ (MathMining submission `es7rth`) to $D(N) \ge \frac{1}{150} N^t/\sqrt{\log N}$ for all $N \ge 2$, witnessed by a single slope $m^* = 2^{e_2^*}3^{e_3^*}$ for all $N \ge 13$.

## Files
- `PROOF.md` — full self-contained proofs of Theorems 1–3.
- `body.md` — concise submission summary.
- `NOTES.md` — prior-art search logs, candidate screening, and failed attempts.
- `verify_all.py` and `verify_independent.py` — two independent pure Python 3 stdlib verification scripts (zero external packages, zero `assert` statements, positive and negative controls).
- `run_all.sh` — runs all verifications cleanly and saves logs to `logs/`.

## Reproduction
```sh
sh run_all.sh
```

## Use of AI
The mathematical arguments, proofs, verification code, and self-checks in this repository were drafted by Google Gemini in Antigravity at Daniel Seijo's request and verified computationally with two independent pure-Python scripts. No human mathematician has reviewed the proofs or code.
