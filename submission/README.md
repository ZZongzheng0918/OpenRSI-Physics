# PC-90962 | The disk maximizes oscillatory flow among convex sections

[CONSOLIDATED.md](CONSOLIDATED.md) · [CERTIFICATES.md](CERTIFICATES.md) · [README](../README.md)

Zongzheng Zhang, Tsinghua University · 27 December 2026  
Computer-assisted proof for expert review

For any bounded open convex planar section of area $\pi$, let $u$ solve $(-\Delta+i\omega)u=1$ with zero Dirichlet trace. At every finite $\omega\ge0$ the proposed theorem is
$$
 \left|\int_\Omega u_\Omega\right|\le\left|\int_B u_B\right|,
 \qquad \text{equality iff }\Omega=B+x.
$$
Here $B$ is the unit disk. Take the modulus **after** integration. Neither strict convexity nor any symmetry is required.

[中文导读](zh.md) · [Reproduction record](reproduction.txt)

## Reading order

Start with [the main proof](contact4.md) or its [seven-page print version](PC-90962-contact4.pdf). Both require the supporting notes and finite checks below. Write $k=\sqrt{\omega}$ and $d=P/(2\pi)-1$.

| Range | Argument | What to check |
|---|---|---|
| $0\le\omega\le26$ | [conformal](conformal.md), [coupling](coupling.md), [inverse](inverse.md), [mixedband](mixedband.md), [mixed2](mixed2.md), [mixed3](mixed3.md) | Successive endpoints $29/4,10,14,17,22,26$. |
| $26<\omega<256$ | [outer4](outer4.md) and [contact4](contact4.md) | At contact, restrict perimeter and phase. Bound the conformal mass by (2), keep the signed correction in (3), and handle every resonance by (4) and (5). |
| $16\le k\le22$ | [outer4](outer4.md), [inner4](inner4.md) | A competitor needs $d<0.00210$. Only the fourth row of the curvature-measure test is needed. |
| $22\le k\le33.5$ | [outer4](outer4.md), [triples](triples.md) | A competitor needs $d<0.001$. The cubic estimate excludes this. |
| $\omega\ge1100$ | [triples](triples.md) | $33.5^2>1100$, so there is overlap. |

A larger modulus for any nondisk implies a first equal modulus by continuity from zero. At equality the projection of the difference onto the mean phase vanishes. The two enclosing directions in §1 of the main proof instead force strict positivity. The auxiliary pair gap need not bound the physical deficit.

Supporting notes preserve their historical scope. Open ranges in older notes are the starting points for later ones. The heat and real-shift estimates use [global](global.md), [curvature](curvature.md), [heat_extra](heat_extra.md), [angles](angles.md), [tail](tail.md), [contact](contact.md), [innerband](innerband.md), [outer2](outer2.md) and [outer3](outer3.md). High frequencies use [proof](proof.md), [explicitwindow](explicitwindow.md), the [cylinder proof](shear-source.md) and [bands](bands.md). Ancillary search scripts and checks for special subclasses are omitted. The verifiers evaluate the supplied witnesses directly. The older local shape variations at straight edges are unnecessary for this argument.

## Offline reproduction

Extract the archive into a directory. With CPython 3.12 in a virtual environment, run the following there, keeping assertions enabled.

~~~sh
python -m pip install -r requirements.txt
python -I -B replay.py
python -I -B coverage4.py
python -I -B kernel_audit4.py
~~~

Tested with CPython 3.12.14, python-flint 0.9.0 and NumPy 2.3.5. Once dependencies are installed, replay uses only local files. It checks SHA256SUMS, copies inputs into a temporary directory, regenerates the inner profiles and compares all 27 outputs to the saved records after newline normalization. The last test defaults to six workers. Set PC_WORKERS to a positive integer to change this. The run takes several minutes and ends with `PASS all 27 replays including profile regeneration`.

After replay, `coverage4.py` uses only the standard library to cross-check the outer bounds against each signed pair in the record, the transfer of the profile tables, and the interval endpoints between proofs.

The [kernel audit](kernel_audit4.py) clears common denominators before multiplication. It checks every entry used in the finite integral tables against the formulas in §3, including the signs of the rounding errors of the quartic entries. See the [audit record](kernel_audit4-output.txt). This is independent arithmetic for those tables only.

To check the main calculation alone, run `python -I -B verify_contact4.py`. The [record](verify_contact4-output.txt) gives the endpoints in thousandths of $k$, $1000D$, direction and a lower bound on the pair gap in units of $10^{-10}$. It covers 215 closed cells, two directions per cell and a total of 16,016 mass intervals counted across the directions. Analytic bounds cover every pair and output beyond the finite tables. Replaying a record checks finite inequalities and reproducibility. The analytic reductions, truncation and interpolation errors, and the correspondence with the programs require mathematical review.

## Origin and status

Xinglang Zhang and Zhiqing Cui posed [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/8605). We use their formulation, disk series and distance identity in the [fixed manuscript](https://github.com/DelicateNorman/oscillatory-pipe-flow/blob/27eb01a073e0cf630e768f8ab5d37ce10a250b32/proof.tex). Their [earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9437) already gives qualitative near-disk and high-frequency theorems. We claim no priority for that overlap. Our [partial submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9471) includes global comparison through 14 and perimeter bounds. This work extends it and was developed with OpenAI Codex, including AI cross-checks. It has not been formally verified in Lean or externally reviewed as a full solution.
