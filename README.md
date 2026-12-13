# When does a rolling sphere stop being time-optimal?

A proposed full solution to [Physics Commons PC-90033](https://github.com/OpenRSI-Foundation/physics-commons/issues/691). The requested object is a **proved rule**. The [proof](proof.md) covers arbitrary admissible measurable competitors, with both planar position and orientation prescribed. The [implementation appendix](solver-notes.md) derives the interval tests used by the code.

## Statement

For the problem's pendulum parameters, the cut time $C$ is infinite exactly if $c_0=0$ and $r\sin\theta_0=0$. Otherwise, for any positive rational tolerance the rule gives rational $l\le C<h$ of smaller width. At the cut itself the trajectory still minimizes time. Every longer prefix can be shortened. For example, $r=0$ and $|c_0|=1/\sqrt3$ give exactly $C=\pi\sqrt3$ for every initial heading.

The first branch uses an exact equilibrium test or an equivalent promise. The finite branch uses certified approximations. Section 8 proves a discontinuity at an equilibrium that prevents a single approximation-only algorithm on all reals. Rounding small nonzero inputs to zero can change a bounded answer into infinity.

## How the rule works

1. A steering construction with eight blocks shows that the time cost of any orientation adjustment tends uniformly to zero over a sufficiently long translation. Any nonstraight prefix incurs positive translation loss, so it eventually admits a shortcut.
2. At a strictly pre-cut time the target differs from straight rolling to its planar endpoint. This bounds all relevant normal multipliers on an explicit compact set. The minimizing root is unique and its shooting derivative is nonsingular. Local injectivity plus a finite cover excludes every faster minimum.
3. At a strictly post-cut time, a short regular path can be approximated by a step control and corrected to the **exact** terminal pose with strict cost slack. Interleaving both searches brackets the cut without deciding equality at it.
4. Two auxiliary tests make some cases much faster. They compare both possible quaternion lifts of a competitor and certify exact endpoint correction by contraction. Numerical shooting only proposes witnesses.

## An example with nonconstant curvature

For $(r,\alpha,\theta_0,c_0)=(0.008,0.3,0.1,0.55)$, using the decimals as exact rationals, [tight.json](certificates/tight.json) gives

$$
5.5299445481863812041484520922\ \le C <\ 5.5299445481863818708151187589.
$$

The width is $6.666666666667\times10^{-16}$. The lower certificate applies to all competitors. The upper certificate proves the existence of an exact shortcut. A second verifier using only Python integers and fractions independently checks the inequalities for this pair and the wider pair in [pendulum.json](certificates/pendulum.json). It shares the mathematical lemmas but no solver imports.

## Offline reproduction

Run from this directory. Tested with CPython 3.12.14 and python-flint 0.9.0. With Python alone, the following verifies the tight pair.

```sh
python -I -B solver/integer_check.py certificates/tight.json
```

For all eight certificates, ten regression and rejection tests, and supporting diagnostics, install python-flint in the active environment and run

```sh
python -m pip install python-flint==0.9.0
python -I -B replay.py
```

See [recorded output](replay-output.txt). The last line should be `REPLAY PASS 8 certificates`. Floating diagnostic errors and test times can vary. The project has no official checking program for this problem. These are local checks for expert review.

## Run a new search

Install the [pinned packages](requirements.txt) to enable the optional SciPy proposal stage. Example commands follow.

```sh
python -m pip install -r requirements.txt
python -I -B solver/search.py --r 0.008 --alpha 0.3 --theta0 0.1 --c0 0.55 --tol 1e-15 --out result.json
python -I -B solver/certify.py result.json
python -I -B solver/search.py --r 0 --c0 0.75 --tol 22 --no-scout --complete
```

The last example exercises the polygon search using a preliminary closed-circle hint and a deliberately coarse tolerance. Each omitted physical parameter defaults to zero. Use integer, decimal or rational strings. The angle arguments also accept e.g. `pi*1/2`. For the exact semicircle family pass `--c0=1/sqrt3` or `--c0=-1/sqrt3`.

- Default mode tries sufficient tests and an optional numerical proposal. Supply `--start` repeatedly for additional time guesses. `--trials N` adds a limited number of scheduled trials. Inconclusive runs say `UNRESOLVED` and exit with code 2.
- `--no-scout --complete` selects the fair search without SciPy. The termination proof uses unbounded time, memory and precision. Straight enumeration and interval subdivision can be prohibitively expensive. Ordinary Python and library resource limits still apply.
- All eight archived witnesses can be replayed. The general five-dimensional cover has been tested on subdomains and budget exhaustion. A full traversal of a large global box has not been completed. The tight pair uses the analytic lower bound for both lifts instead. The universal proof requires mathematical review.

## Files and sources

- [Proof](proof.md) and [solver notes](solver-notes.md) include derivations and references. Background includes [Sachkov](https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=10063&wshow=paper), [Mashtakov and Popov](https://arxiv.org/abs/1208.3328) and [Boscain and Rossi](https://arxiv.org/abs/0709.3997). The argument makes no assumption that symmetry crossings exhaust the cut locus.
- [Search](solver/search.py), [global cover](solver/cover.py), [certificate reader](solver/certify.py), [ball arithmetic](solver/rigor.py), [Arb documentation](https://python-flint.readthedocs.io/en/latest/arb.html), [integer check](solver/integer_check.py) and [tests](solver/test_solver.py).
- [Work log](log.md), [redacted research events](trace/codex-tools.json), [redacted solver events](trace/solver-tools.json), [reproduction transcript](replay-output.txt) and [checksums](SHA256SUMS). Text and data are offered under CC BY 4.0 and code under Apache-2.0.
