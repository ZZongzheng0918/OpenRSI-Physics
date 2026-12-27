# PC-90963 · Proof supplement and reproduction guide

Zongzheng Zhang, Tsinghua University · 27 December 2026

[Submission #9308](https://github.com/OpenRSI-Foundation/physics-commons/issues/9308) · [Original materials](https://github.com/ZZongzheng0918/pc-90963-floating-strip/tree/974903321ea4d577928e0f7ba40a4701c50ebf27) · [Public verification report](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/4548.json)

The public report records six of eight claims verified, without naming the remaining claims. The following is my own grouping of the entire submitted result for review. It does not identify the checker’s internal items or change the official assessment. This supplement was prepared with OpenAI Codex, including separate AI review passes. The original materials and research trace are unchanged.

## What to check

Read [the original proof](../submission/proof.md) alongside [the finite-strip calculation](crossing.md) and [the threshold and limit estimates](late.md). The first item alone answers the question. The two alternatives for the finite-width obstruction in items 1 and 4 do not depend on the disputed step in [Qian’s earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207).

| Item | Argument and independent checks |
|---|---|
| 1. No loss of an odd mode | Theorem 1, §§1–5. A strictly negative normalized minimum gives guidance. Formula (A1) in [crossing.md](crossing.md) keeps both ends of the finite interval. At every zero, (A3) gives $-m_a>0.197(\kappa/\sinh(\kappa a))^2$. A zero after a strictly negative value cannot be the first such zero. The original small-width exclusion makes the onset positive. |
| 2. Simplicity and monotonicity | Theorem 2, §6. The odd subspace with zero edge displacement is positive, so the negative or null space has dimension at most one. At a guided zero the envelope identity gives $m_t=-M/(2p)<0$. Together with (A3) this gives the strict derivative, including its sign for physical frequency. |
| 3. Onset | Theorem 3, §7. [late.md](late.md) §1 separates the Robin pole before integration. Analytic continuation in $\rho=\sqrt{1-t}$ and a nonzero trace projection yield the same quadratic coefficient in (20), with an $O((a-a_*)^3)$ remainder on the guided side. |
| 4. Critical detuning | Theorem 4, §8. A cut-off trial and a coercive norm comparison yield (22). Strict monotonicity in detuning gives a unique transition. A small increase of detuning excludes a finite guided mode at that transition. The finite-width test (A2) and the half-line identity (24) both yield the necessary strict ceiling. |
| 5. Large width at fixed material | Theorem 5, §9, path $\theta=t$. In [late.md](late.md) §2 the pole contribution to $-m_a$ is $D'(\ell_a)b_a^2$. The derivative in the other variable tends to the negative single-edge mass divided by $p$. |
| 6. Large width at cutoff | Theorem 5, path $\theta=\eta$. Here the denominator tends to the positive plate integral. Integrating the same pole estimate after controlling the moving exponent gives the coefficient in (25), with approach from below. |
| 7. Soft plate | Theorem 6, §10. Bounds (A) and (B) in [late.md](late.md) §3 give explicit, mesh-uniform errors for the two scales. The Gram comparison proves (27) and (28). At limiting ratio one the conclusion about onset is conditional on existence. |
| 8. Finite checks | §11 and [review guide](../review.md). The original rational and ODE enclosures give $8.183<a_*<8.207$ at $p=10,\nu=1/2,\eta=1/50$. A second, extreme example below uses only explicit bounds and rationals. |

For the additional example $p=10^{-8}$, $\nu=1/2$, $\eta=1/(8\cdot10^{12})$, the comparison scores at $a=1.5\cdot10^{10}$ and $a=2\cdot10^{10}$ bound the actual score above by $0.998$ and below by $1.032$, respectively. The inequalities are strict. By the sign test following (28) and item 1 this proves

$$
 1.5\cdot10^{10}<a_*<2\cdot10^{10}.
$$

The new [crossing script](crossing_check.py) checks the polynomial identity and rational bounds in (A1)–(A3). The [limit script](late_check.py) checks the two finite comparison signs, using integer square roots and exponential series with explicit remainders.

## Reproduction

From the root of this revision with CPython 3.12.14 and a fresh virtual environment, run

~~~sh
python -m pip install -r requirements.txt
python -I -B audit-dec27/run.py
~~~

The driver checks the supplement manifest, runs the original `replay.py` (including its original hash checks) and compares all three transcripts with the files in this directory. Keep assertions enabled. For separate runs use

~~~sh
python -I -B replay.py
python -I -B audit-dec27/crossing_check.py
python -I -B audit-dec27/late_check.py
~~~

[Original output](original-output.txt) · [crossing checks](crossing-output.txt) · [late checks](late-output.txt) · [Supplement hashes](SHA256SUMS)

The two new scripts require only the standard library. The full original replay also includes numerical diagnostics using NumPy and SciPy. Successful replay verifies the specified numerical or algebraic steps. The written arguments about operators, limiting processes and infinite-dimensional admissibility still require mathematical review. No proof assistant was used.

Text and results are under CC BY 4.0. Code is under Apache-2.0.
