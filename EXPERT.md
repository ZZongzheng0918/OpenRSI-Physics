# PC-90962 · Short proof for expert review

Zongzheng Zhang · Tsinghua University

This version of [#10613](https://github.com/OpenRSI-Foundation/physics-commons/issues/10613) states the inputs used in the proof and derives the conclusion from them. Each linked lemma is part of the proof. Its local equation numbers refer to that file. All links to supporting files use the same tree as this note. The [original submission](https://github.com/ZZongzheng0918/OpenRSI-Physics/tree/2cf0dff3a0abe467d38eb1baba5072f6338c6313) fixes the underlying calculations. The scope, attribution and software are unchanged.

## 1. The comparison to prove

Let $\Omega$ be a bounded open convex plane domain of area $\pi$, and $B$ the unit disk. For $U=\Omega,B$ solve $(-\Delta+i\omega)u_U=1$ weakly in $H^1_0(U)$ and set $q_U=\pi^{-1}\int_U u_U$. For every finite $\omega\ge0$,
$$
 |q_\Omega|\le |q_B|,\qquad |q_\Omega|=|q_B|\ \Longleftrightarrow\ \Omega=B+x .
$$

Fix a nondisk. Write $k=\sqrt\omega$, $r=P(\Omega)/(2\pi)=1+d$ and $\theta_U=-\arg q_U$. With the Dirichlet spectral probability weights $|\int_U\varphi_j|^2/\pi$ one has $q_U=\mathbb E(\lambda_j+i\omega)^{-1}$. This ensures continuity and positive real part. At zero the strict inequality follows from [conformal (C6)](submission/conformal.md). Thus a failure would yield a first contact of the two moduli. At contact, for $\theta_c=(\theta_B+\theta_\Omega)/2$,
$$
 D_{\theta_c}=\operatorname{Re}(e^{i\theta_c}(q_B-q_\Omega))=0 .
$$
Two positive projections at angles bracketing $\theta_c$ with separation less than $\pi$ contradict this identity, by positive linear combination. This is the only use of a first crossing.

## 2. Lemmas cutting down the possible contact

Read the rows in order. A bound on a contact applies only in the indicated range. A bound through a frequency includes its endpoint. Use the centered Riemann map $F(z)=a_0+az+\sum_{n\ge3}a_nz^n$ with $a>0$ and $\mu=1-a^2$. Centering at a maximum of conformal radius kills the quadratic coefficient. The area formula gives $\mu=\sum_{n\ge3}n|a_n|^2>0$.

| Input used | Consequence and connection |
|---|---|
| [Conformal (C7)–(C10)](submission/conformal.md) | The shifted tests give $\mu<.267$ at first contact through $\omega=29/4$. The two directions exclude this interval without a perimeter assumption. |
| [Real and heat tests (18)–(21)](submission/global.md), [curvature](submission/curvature.md), [translated hull](submission/heat_extra.md) | At contact $r<1.17$ and $kd<2.45$. Put $x=k/r$. On $1.12\le r\le1.17$ use curvature for $2.25\le x\le17$, then (21) with $k\ge x+2$ through $36$ and the large-$x$ test in §11 above it. On $1.06\le r\le1.12$ use the hull for $2.4\le x\le40$, then $kd\ge40(1.06)(.06)>2.45$. The two lower ends have $\omega<29/4$. Hence $r<1.06$. |
| [Coupling (D1)–(D9)](submission/coupling.md), [inverse (I1)–(I10)](submission/inverse.md), [variational inequality](submission/phase.md) | Through 10 split at $q_\Omega(0)=.1064$, using the spectral test below or at the cutoff and the triangular test above. On $[10,14]$ use the five projections for $r\ge1.038$, otherwise (I4) gives $\mu<.154$ for the two tests based on (I5). Thus $\omega>14$. |
| [Tail](submission/tail.md), [angles](submission/angles.md), [contact](submission/contact.md) | Now $r<1.04$, with $kd<.182$ if $k\le7.5$. In particular $a>.91543$ and $\mu<.162$ by [the coefficient bound](submission/mixedband.md). |
| [14 to 17](submission/mixedband.md), [17 to 22](submission/mixed2.md), [22 to 26](submission/mixed3.md) | Shifted projections restrict the phase before the enclosing pair is used. In the last band the two restrictions are successively $\theta_\Omega>\theta_B-.14$ and $\theta_\Omega>\theta_B-.045$. Thus $\omega>26$. |

For the upper end the order matters. First establish the large-frequency input to the cubic estimate.

1. [Inner parallels (IB1)](submission/innerband.md) and the $K=64$ column of [the two-point test](submission/outer2.md) exclude $k^2d\ge2$ for $k\ge64$. For $d\le1/4000$ and $k\ge64$ use only the second graph bound in [bands](submission/bands.md), with the [disk recurrence](submission/proof.md), [profile bounds](submission/explicitwindow.md), [numerator bound §1](submission/bridge.md) and [cylinder (Cyl3)](submission/shear-source.md). This excludes $\omega\ge8000$ since $8000/4000=2$.
2. [Two-time tests (OT1)–(OT2)](submission/outer3.md) apply next. Above $k=90$ step 1 suffices. On $[\sqrt{4500},90]$ either the second graph bound applies or the last two lists in §5 exclude contact. This excludes $\omega\ge4500$. Use (OT2) on $[7.5,67.5]$, joined at $7.5$ by $7.5(.182)=1.365$.
3. [Cubic bound (T6)–(T13)](submission/triples.md) uses its second row of (T6), §6 and the joint bounds up to $67.5$, with step 2 above. It excludes $k\ge22$ with $d\le.001$. If $\omega\ge1100$ remained, $d>.001$ would force $\omega d>1.1$ up to $k=40$ and $\omega d>1.6$ above it, contradicting (OT2) in the remaining range.
4. Use the [six outer lists](submission/outer4.md) in their stated order. Since $\sqrt{1100}<33.5$, the following rows cover every remaining $k\ge16$.

| $k$ | Upper bound for $d$ at contact | Exclusion |
|---|---|---|
| $[25.5,33.5]$ | $.575/25.5^2<.001$ | Step 3 |
| $[22,25.5]$ | $.465/22^2<.001$ | Step 3 |
| $[16,22]$ | $.51/16^2<.00210$ | [Curvature measure (R4), row four only](submission/inner4.md), 39 cells with upper bound $.94769$ |

## 3. Closing the interval $26<\omega<256$

At contact the same outer lists give $|\theta_B-\theta_\Omega|<.034$ and $k^2d<D$ with the [13 bounds for $D$](submission/contact4.md#L24-L40). On a closed cell $[A,B_1]$ in $\omega$ let
$$
 \theta_\pm=\theta_B((A+B_1)/2)\pm\left(.018+\frac{B_1-A}{2A}\right).
$$
The spectral representation gives $|q_B'|\le-\operatorname{Im}q_B/\omega$, hence $|\theta_B'|\le1/\omega$. Since $.034/2<.018$, these angles bracket $\theta_c$. The cells have separation of angles less than $\pi$.

Here are the three estimates needed for **each** sign. Put $p_n=n|a_n|^2$, $n\ge3$. In particular $\sum p_n=\mu$.

* [Mass bound (2)](submission/contact4.md#L56-L82). With $d_0=D/A$ one has $\mu<4.08d_0<.15$. Parseval for $\sqrt{F'}$ and weighted Cauchy–Schwarz on its convolution give $\sum n p_n/(4a+(n-4)_+z_*)\le (r-a)+(r-a)^2/z_*$. On a positive mass cell this yields $\sum f_n^*p_n\le0$. On a cell touching zero take $f_n^*=0$.
* [Projected resolvent (3)](submission/contact4.md#L83-L176). For ordered $m,n\ge3$, $l=m+n-1$, the real trial and signed recursion give
$$
 D_\theta\ge \sum_j h_jp_j-\sum_{m,n}q_{mn}p_mp_n
 -\sqrt{1-\mu}\sum_{m,n}g_{mn}\sqrt{\frac{p_mp_np_l}{mnl}} .
$$
The subtraction inside $g_{mn}$ precedes the absolute value. This permits arbitrary mode phases. The linked derivation also gives the limiting argument for the variational test.
* [Reserve inequalities (4)–(5)](submission/contact4.md#L178-L231). With $\epsilon=.001/A^{3/2}$ choose $\lambda,\beta\ge0$, $\widehat h_j=h_j+\lambda f_j^*$, $w_j=1+\beta f_j^*>0$ and reserves $b'_j\ge0$. Put $a_j^*=\widehat h_j-b'_j>0$. The certificate gives
$$
 \Delta_{mn}=(a_m^*w_n+a_n^*w_m)/2-\mu q_{mn}-\epsilon>0,\qquad
 b'_l\ge\frac{\mu(1-\mu)}4\sum_{m+n=l+1}\frac{g_{mn}^2}{mnl\Delta_{mn}}.
$$

To see sufficiency, apply $2xy\le x^2+y^2$ to each cubic term with $x^2=\Delta_{mn}p_mp_n/\mu$. The sum of the $y^2$ terms costs at most $\sum b'_lp_l$. Replacing $h$ by $\widehat h$ only weakens the lower bound. After adding the quadratic costs the remaining inequality is
$$
 D_\theta\ge
 \left(1-\frac{\sum w_np_n}{\mu}\right)\sum_j a_j^*p_j+\epsilon\mu
 \ \ge\ \epsilon\mu>0 .
$$
The first factor is nonnegative by the mass bound. This contradicts §1 for the two signs. Translations preserve the problem, proving the equality statement. No variation of a straight side or of a junction is required.

## 4. What the finite checks have to certify

The [certificate map](submission/CERTIFICATES.md) lists programs for the input lemmas. For the last step, [the enclosure proof](submission/contact4.md#L233) and [verifier](submission/verify_contact4.py) cover both directions on 215 adjacent cells from $k=5.099$ to $16$ with $5.099^2<26$. There are 16,016 mass tests. Frequency interpolation includes a uniform error bound. The recorded minimum $122856\cdot10^{-10}$ bounds the pair margin after the allowance.

The pair table covers $3\le m\le n\le44$. The bounds in §5 of the [central lemma](submission/contact4.md#L196-L231) cover all other inputs. Reserves through $l=140$ use smaller indices only. Above 140 the larger input is at least 71. The uniform diagonal estimate (5) and
$$
 \sum_{m+n=l+1}(mnl)^{-1}=\frac{2(H_{l-2}-3/2)}{l(l+1)}
 \le\frac{10}{141\cdot142}
$$
give the single tail test, where $H_j$ is the harmonic number. Thus the finite arithmetic covers the infinite sum. The proof does not discretize the domain class.

Use [the reproduction instructions](README.md) for the 27 program records and four cross-checks. The latter check [coverage](submission/coverage4.py), [scalar errors](submission/scalars.py), [kernel arithmetic](submission/kernel_audit4.py) and [reserve recomputation](submission/reserves.py). The checks rely on the analytic implications above. The [trace](trace/manifest.json) is a selected record and omits separate worker sessions. The [attributions](README.md) include the formulation and prior qualitative results of Xinglang Zhang and Zhiqing Cui. Prepared with OpenAI Codex assistance.
