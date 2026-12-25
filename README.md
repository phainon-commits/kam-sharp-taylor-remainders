# Sharp Taylor Remainders for Invariant Circles of the Generalized Standard Map

English preprint ([PDF](paper/response.pdf) · [LaTeX source](paper/response.tex)) and Chinese proof guide ([PDF](paper/guide-zh.pdf) · [LaTeX source](paper/guide-zh.tex)) for Paper I of the quantitative KAM / Wiener-ball response project (version `v1.0.0`, 25 December 2026).

## Main Results

Fix an irrational rotation number $\omega \in \mathbb{R}\setminus\mathbb{Q}$ and consider the invariant-circle equation $\Delta_\omega u = F \circ (\mathrm{Id} + u)$, $\langle u \rangle = 0$, for real mean-zero kicks $F$ in the weighted Wiener space $X^r$ with output measured in $X^s$ ($A = r - s$, $d_q = |e^{2\pi i q \omega} - 1|$, $K_q = q^{-A} d_q^{-2}$, $H_{n,q} = q^{n-1} K_q$):

- **Theorem 1.1 (Coefficients)**: The homogeneous Lindstedt coefficient $P_n : X^r \to X^s$ extends boundedly if and only if $\sup_{q \ge 1} H_{n,q} < \infty$, with both input and output truncation tails comparable to $\sup_{q > N} H_{n,q}$ (so compactness holds iff $H_{n,q} \to 0$) and sharp uniform exponent $\gamma^{-2n}$.
- **Theorem 1.2 (Taylor error at each radius)**: At every bounded order $n \ge 1$ (with existence assumption (1.5) for $n = 1$), the worst error of the degree-$n$ Taylor polynomial on the real ball $\|F\|_r \le t$ satisfies
  $$R_n(t) \asymp t^n \sup_{q \ge 1} H_{n,q} \min\{1, tq\}.$$
  Along any compact set of directions the remainder is $o(t^n)$, whereas a uniform Peano expansion on the unit ball holds iff $H_{n,q} \to 0$.
- **Theorem 1.3 (Best polynomial error)**: For any fixed integer $m \ge 1$ under (1.5) and $\sup_q K_q < \infty$, the error of best approximation by continuous real polynomials of degree at most $m$ (whose coefficients may depend on $t$) satisfies
  $$E_m(t) \asymp t \sup_{q \ge 1} K_q \min\{1, (tq)^m\},$$
  attained by $F \mapsto T_m(\Pi_L F)$ with dyadic $L \asymp 1/t$. Section 6.4 constructs a rotation number where $E_3(t) \asymp t^{17/5}$ along a sequence on which $R_3(t) \asymp t^3$.

## Repository Layout

- `paper/response.pdf`, `paper/response.tex` — standalone 16-page English preprint (AMS-LaTeX, builds with `pdflatex` or `xelatex`).
- `paper/guide-zh.pdf`, `paper/guide-zh.tex` — Chinese proof guide (XeLaTeX).
- `paper/modular/` — modular LaTeX source files.
- `scripts/` — four standalone Python 3 standard-library diagnostic scripts (`check_coefficients.py`, `check_inverse_step.py`, `check_response.py`, `check_radius.py`).
- `review/` — internal mathematical audit notes, replay log, and literature comparisons.
- `.github/workflows/verify.yml` — automated GitHub Actions check running all four Python diagnostics and rebuilding `paper/response.tex` from source.

## Reproducing the Finite Checks

Requires Python 3.11+ (standard library only):

```bash
python3 -I -B scripts/check_coefficients.py
python3 -I -B scripts/check_inverse_step.py
python3 -I -B scripts/check_response.py
python3 -I -B scripts/check_radius.py
```

## AI Assistance, Scope, and Status

AI systems assisted with mathematical development, audit passes, numerical diagnostics, and manuscript drafting; the human maintainer (`phainon-commits`) directed the project, curated the release, and takes responsibility for this archive. The finite Python diagnostics check representative low-order algebraic identities, single Newton steps, Fibonacci frequencies, and arithmetic moduli; they do **not** constitute a formal Lean 4 proof of the infinite-dimensional analytic theorems. This manuscript has not yet undergone external peer review.

See [README.zh.md](README.zh.md) for the Chinese overview and [CITATION.cff](CITATION.cff) for citation metadata.
