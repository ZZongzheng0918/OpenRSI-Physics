# PC-4750 · Quadrupole closure for translated plasma cells

[Problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4750) · [Research manuscript](output/pdf/PC-4750.pdf) · [中文导读](ProofGuide.md) · [Source](src/main.tex)

Zongzheng Zhang, Tsinghua University. AI-assisted research manuscript, 27 December 2026. [OpenRSI #9464](https://github.com/OpenRSI-Foundation/physics-commons/issues/9464) is listed as AI-checked. The [submitted version](https://github.com/ZZongzheng0918/pc-4750-quadrupole-closure/tree/9779ce8d28032ff01fdce37f85dc638f27cef7b5) remains available. This revision spells out the scope of Theorem 2.

## Result

**What drives the field?** In the resolved kinetic closure, the self-consistent fields are exactly those of the monopole equations with the same initial fields, history and charge profile and with

$$
f=\mathcal R_0 m=m_0-\partial_a m_a+\tfrac12\partial_a\partial_b m_{ab}.
$$

Only this reconstructed distribution enters the Maxwell sources. The other nine reconstructed components per species are transported passively along the same characteristics. Holding the raw density $m_0$ fixed does not fix $f$. The contribution of the quadrupole closure is to recover the cell moments and their fluxes through second order while conserving charge. Equations (13)–(16) separate the exact statement about the truncated system from the weak error estimate for microscopic averages.

A triangular change of moment variables sends truncated Taylor multiplication to ordinary multiplication. For every prescribed regular common-field evolution the construction matches the translated averages through spatial degree two. It preserves continuity for reconstructed Maxwell sources. The kinetic part accommodates resolved momentum, a nonzero fixed ball or box in momentum, or jointly small cells. The fluid part supplies a finite-stream closure and a moving-frame pressure correction. A bounded-multiplicity reconstruction is an additional nonlocal option for discrete particles.

Read [the adversarial review](REVIEW.md) for the exact assumptions, counterexamples and repairs. Read Sections 2–7 for the primary solution. Section 9 treats raw-data stability with a fixed smooth form factor. Section 12 gives an exact pressure-bearing nonlinear wave. Sections 13–15 give exact self-exclusion for uniformly separated retarded point charges and specify the different time intervals for matched and raw point data. Sections 16–17 derive a 20-field planar electromagnetic waterbag closure with longitudinal spread independent of the averaging width. Section 18 shows why allowing arbitrary momentum distributions while retaining only finitely many linear fluid moments fails. The reference and negative controls in Section 19 use particle minus center as the sign convention.

This assumes specified self-consistent fields, smooth applied forces and the stated velocity structure for each fluid closure. It does not derive a uniform point-charge self-field limit. A fixed momentum ball uses the continuum of overlapping centers and loses derivatives. A strong-norm discretization error estimate would require further hypotheses.

## Reproduce

Use Python 3.10 or newer with NumPy. No network or external dataset is needed after installing NumPy. From the unmodified extracted directory run

```sh
python -I -B reproduce.py
```

The runner verifies SHA-256 checksums, then launches all six programs independently. The numerical tests use tolerances and the last digits may vary across platforms. The recorded outputs are in [records](records/). Individual commands are

```sh
python -I -B checks/algebra.py
python -I -B checks/source_test.py
python -I -B checks/warm_wave.py
python -I -B checks/adversarial.py
python -I -B checks/delay.py
python -I -B checks/waterbag.py
```

* The standard-library algebra program expands arbitrary formal derivatives with rational coefficients, checks the moving-frame cutoff and verifies the ball inversion near Fourier zeros. It also tests the two finite-moment obstructions.
* The Fourier test uses independently integrated halves and a whole box. Deliberately reversing the source sign, changing the quadrupole factor, and treating charge and current unequally give different error orders.
* The nonlinear warm-wave test integrates relativistic momentum moments and a local segment of the wave profile. It tests Maxwell current and longitudinal momentum balance, including all three longitudinal weights. It does not time-step a general plasma.

* The assumption stress tests exhibit an incorrect mixed flux from independent averaging, velocity-moment ambiguity, a negative raw reconstruction, a close-pair error, and an order-one self term.
* The delay test solves for emission times on moving test trajectories and differentiates the retarded potentials independently. It probes the sampling rule only.
* The waterbag test checks 48 moving-boundary configurations, all 20 raw rows, fluxes and Maxwell sources on smooth sections.

The optional flag `--record` on an individual script overwrites its log and can invalidate the release checksums. Use it only on a working copy. The scripts are diagnostic checks. The proof is in the paper. PC-4750 is marked for expert verification and has no official automatic verdict.

To rebuild the English paper separately, compile `src/main.tex` with Tectonic from inside `src`. The distributed PDF was built that way. A clean Tectonic installation may need to obtain its LaTeX packages.

## Sources

1. Physics Commons, [problem PC-4750](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4750). The permanent dataset identifier is PC-004750.
2. P. A. Andreev, [hydrodynamic and kinetic representation of microscopic dynamics](https://arxiv.org/abs/2204.11141), particularly the two-point approximation and equations (99)–(105).
3. P. A. Andreev, [extended relativistic kinetic model](https://arxiv.org/abs/2212.12525), particularly equations (61)–(65) and Appendix A.

4. N. Besse, [Global weak solutions for the relativistic waterbag continuum](https://www.oca.eu/images/LAGRANGE/pages_perso/nbesse/pub/NBesse_m3as12.pdf), Section 2. The underlying waterbag ansatz is established. The finite-cell construction and comparison are given here.

[Research and test record](log.md) gives the scope of the checks. It is a technical record, not an exported session trace.
