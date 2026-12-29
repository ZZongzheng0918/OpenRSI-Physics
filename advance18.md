# A weighted four-cut argument down to 30,000 ions

**Theorem.** For the [trapped-chain problem](problem.json), at every integer $N\ge30\,000$ the straight equilibrium is the unique global minimizer at the linear softening stiffness $b_N$, up to relabeling. Thus the global threshold is $b_N$. The theorem allows arbitrary transverse dimension, unrestricted axial relaxation and coincident axial projections. We make no claim about $N<30000$ in this submission.

Use the notation and lemmas of [the weighted sine and Fourier proof](proof.md). For the new part it suffices to consider $30\,000\le N\le38\,000$. The pressure estimates are unchanged except for the allowable spread of the reference gaps. The two new estimates below are a symmetric weighting of four consecutive equilibrium cuts and a sharper charge from longer edges to each constituent gap. These permit a wider relative spread and smaller active intervals. All decimal constants in inequalities are rational. The [supplementary checks](advance18_check.py) verify the new comparisons.

## 1. Trial and gap profile

Set $H=d^{-3/4}$, $n=Nd^3$ with $d$ the shortest gap of the reference equilibrium. The [central force bound](geometry.md) gives
$$
 n\le 8N(\log N+.63)/(N^2-1)<.00292,\qquad
 H>H_0=56.5,\qquad\sum_{k=1}^N 1/k<11.2 .
$$
Here $\log(30\,000)<10.31$ and $\log(38\,000)<10.55$. The adjacent inverse-cube variation is at most $\eta=.00219$, including the exterior gaps. The crude layer estimate $v_j=1-L_j^{-3}\le.75 d^3j(j+1)$ of [the nested cuts](geometry.md) shows existence and $L_j<1.009$ for $j\le10H$.

Use the trial in [§1 of the weighted proof](proof.md) with $B=\lfloor1.95H\rfloor+1/2$, $1.941H\le B\le1.959H$. Use $b=1.009$, $b^4/4<.26$ in the initial nearest-pair bounds. Keep separations $1\le a\le23$ in the convexly weighted cut sum. The needed length bound holds since $1.959H+7H+23<10H$. Thus the weighted profile (1) of that proof is valid with $A=.26/h_{23}$, $C=A(23)(22)/2$ and $h_{23}=\sum_{a=1}^{23}1/a$. Use the same sine variance and mean-absolute-value estimates. For odd ranks up to $7H$ the cost after multiplication by $H^2$ is at most
$$
 12\left[A\left(.132(1.959)^2 Z_3+
  .728(1.959)Z_2/H+(11.2+14H/(3B))/H^2\right)
  +C(Z_3+2 Z_2/B)/H^2\right]
$$
with $Z_3=1.053,Z_2=1.234$. The corresponding even cost at $t=(\pi/(2B))^2$, $L=1.959+1/H$ is at most
$$
 3(.26)t[5.6L^2+7L+(7+2/H)^2/4].
$$
These use the same expansion of $(B+k+1)^2$ on even ranks and the odd inverse-square and inverse-cube sums already checked there. Add the uniform cost $H^2[.694t+(1.46/16)(t^2+2t/B)]$ and the disjoint-support tail $1/(6.9)^2$. Taking $B\ge1.941H$ in denominators and $H\ge H_0$ gives less than $1.033$. Therefore
$$
 0\le\delta=M-b_Nd^3<1.033/H^2<.000324,\quad
 \delta\sqrt{1.17H^2}<.0198,\qquad
 \delta\sqrt{2.79H^2}<.0306.                                    \tag{1}
$$

Use the first-failure argument of [the inverse-cube profile](geometry.md) with $J_0=2$, $m=120$ and
$$
 f_*(x)=.154\left[(x+121/H_0^2)^2+120(121)/(2H_0^4)\right].
$$
It yields $v_j\le f_*(j/H^2)$ for $j\le2H^2$. Indeed through a first failure and the next 120 layers the increment times $H^2$ is bounded by $B_0=1.5(2+121/H_0^2)$, and
$$
 f_*(2)+121B_0/H_0^2<1-B_0/12.7.
$$
This guarantees existence and the cubed length ratio lower bound $1-12.7k/H^2$ for separations $k\le120$. After division by the boundary lengths, the coefficient of the quadratic profile is at most
$$
 \frac{.75}{\sum_{k=1}^{120}1/k-12.7(120)/H_0^2}<.154 .
$$

## 2. Localizing short gaps

In the following table a reference gap $l_i<1+10^{-6}u$ has $|i-N/2|\le RH^2$. The inner tent radius is $tH^2$. The last column gives the later upper bound $1+10^{-3}l$ on nearby layers.

| $u$ | $R$ | $t$ | $l$ |
|---:|---:|---:|---:|
| 34 | 0.58 | 0.15 | 4 |
| 85 | 0.69 | 0.2 | 5 |
| 125 | 0.76 | 0.23 | 5 |
| 165 | 0.81 | 0.25 | 5 |
| 200 | 0.85 | 0.27 | 6 |
| 220 | 0.88 | 0.28 | 6 |
| 250 | 0.91 | 0.29 | 6 |
| 280 | 0.94 | 0.305 | 6 |
| 310 | 0.96 | 0.315 | 6 |
| 350 | 1 | 0.33 | 7 |
| 430 | 1.06 | 0.35 | 7 |
| 550 | 1.14 | 0.385 | 8 |
| 740 | 1.26 | 0.425 | 9 |
| 1000 | 1.39 | 0.475 | 10 |
| 2000 | 1.77 | 0.61 | 13 |
| 5600 | 2.21 | 0.87 | 19 |

Use the [tent test](geometry.md) with $Z=\max(R,2)$. At a putative violation an upper bound on the normalized right side of the tested gap equation is
$$
 \frac{4(11.2)10^{-6}u}{t(t-H_0^{-2})}
 +(Z-t)^{-2}+(Z+t)^{-2}
 +2(.005+H_0^{-2})\sum_{(a,b]} E_b[(a-t)^{-3}+(a+t)^{-3}],
$$
where the intervals of width $.005$ partition $(R,2]$, empty if $R>2$. The positive excess bound $E_b$ is $(1-f_*(b))^{-1/3}-1$ rounded up to a multiple of $.00001$. For $R>2$ telescope directly beyond $R$. At a point with signed coordinate $xH^2$ the two side bounds $1/(Z-x)^2$ and $1/(Z+x)^2$ have sum maximal at $|x|=t$. Thus the formula applies in either case. The rational bound is below $.997$ in all sixteen cases, contradicting the normalized left side of at least one. The windows containing a reference gap shorter than $1.000034$ therefore number at most $1.17H^2$. The sites with a right gap shorter than $1.001$ number at most $2.79H^2$. The slack $.01H^2$ exceeds twenty sites.

## 3. Two sharpenings for pressure transfer

Let $\ell$ be the shortest of the five reference gaps. Group windows in consecutive ranges of $\ell$ with the sixteen strict upper cutoffs in the table, then $1.03$, $1.42$, and infinity. Equality at a cutoff belongs to the next group. For the first sixteen, let $a$ be the layer of the shortest gap. Put
$$
 n_1=(2R+8/H_0^2)/H_0^2,\quad n_2=(2R+74/H_0^2)/H_0^2,
 \qquad L=1+10^{-3}l .
$$
For the next group through $1.03$ take $n_1=n_2=.00292,\ L=1.07$. As in the previous argument, $d^3(c+2a+6)\le n_1$ and $d^3(c+2r)\le n_2$ up to $r=a+35$ for present layers, where $c$ counts central gaps. The upper endpoint $\ell_{\max}$ of each group satisfies
$$
 \ell_{\max}^{-3}-.75(36)n_2>L^{-3}.
$$
Thus the layers through $a+36$ are present and have lengths at most $L$ by nearest increments. In the group through $1.03$, using $n$ to bound the increments only requires existence of the current layer, so the same argument excludes a first missing layer.

**Weighted four cuts.** For $a\ge32$ give the four central cuts through layers $a+i$, $i=0,1,2,3$, the respective weights
$$
                   (\lambda_0,\lambda_1,\lambda_2,\lambda_3)
                   =(1.11,.89,.89,1.11).
$$
Their sum is four, leaving the upper bound $4 n_1 L$ unchanged. In expanding the positive terms of the cuts at same-side separations $1\le k\le32$, an increment $L_{a+j+1}-L_{a+j}$ is counted on one side at cut $a+i$ exactly $(k-|i-j|)_+$ times, with all constituent reference gaps bounded by $L$. This follows by taking the inner endpoint at most $a+\min(i,j)$ and the outer endpoint at least $a+1+\max(i,j)$. Each gap-equation coefficient is at least $2/(kL)^3$. For every $0\le j\le3$,
$$
 \sum_{k=1}^{32}\frac{2}{k^3}\sum_{i=0}^3
                  \lambda_i(k-|i-j|)_+>4.99 .
$$
Including both sides, $2(4.99)(L_{a+4}-L_a)/L^3\le4 n_1 L$. Hence the ratio of largest to smallest reference gap is at most $1+e$ with $e=2n_1L^4/4.99$, using $\ell\ge1$. For $a<32$ the ordinary four steps with $80d^3$ in place of $n$ suffice for $e_0=.00018$. One can always use $\max(e,e_0)$ in these groups.

For $1.03\le\ell<1.42$ use $e=.0086$ by $(1-3n\ell^3)^{-1/3}\le1+e$. This also excludes missing gaps. The distant range $\ell\ge1.42$ again allows truncated windows.

**Charging longer edges.** In the clipped interpolation of [the transport proof](transport.md), reference gaps in reduced coordinates are between $1$ and $1+e$. A longer edge $(a,b)$ containing gap $i$ has rank $k=b-a$ and reference distance at least $l_i+k-1$. Thus
$$
 \frac{l_i}{D_{ab}}\le \frac{1+e}{k+e}.
$$
This retains the constituent gap in the denominator. At the largest tolerance $.0086$ the five comparisons are
$$
 .35\sum_{a\le i<b,\ b-a>1}p_{ab}
                 \left(\frac{1.0086}{b-a+.0086}\right)^2
        <.5 p_{i,i+1}.
$$
Consequently the longer-edge correction to the derivative remains paid by the nearest edges. This is the only relative-tolerance requirement in that clipped derivative argument.

Use the same initial segment $e_0=.00018$ as in [§2 of the weighted proof](proof.md). The resulting three pairs $(A,B')$ for $\min(AU^2,B'U)$ are
$$
  (.108,.048),\qquad (.079,.053),\qquad
       (.189,.048)\quad\text{when }\max_i |Y_i|^2\le.06
$$
where the restriction applies only to the last pair. The first group has $e\le e_0$. In the remaining groups below $1.42$ the lower endpoint $\ell_{\min}$ obeys
$$
 1.76(1-\ell_{\min}^{-3})
   -4.025(4.2+.054)(e-e_0)_+>.000324/2 .
$$
Restoring lengths therefore refunds $\delta U/2$ on every window whose minimum gap is at least $1.000034$, including the distant range by $1.85-(32/27)4.2/1.42^3>.054+.000324/2$.

## 4. Peak and final comparison

The [Fourier integral](proof.md) and its estimate by 170 are independent of the reference geometry. The peak tests of §§3–4 there apply with the same three pressure pairs, active count $K_0=1.17H^2$, $\delta<.000324$ and $\delta\sqrt{K_0}<.0198$. The checker repeats the large-site tests at $.25,.5,50/7$ and the two Green estimates at $.06,.03$. They prove $p=\max |Y_i|^2<.03$ for any competing energy at most $E_0$.

Use the [four-rank stress](stress.md) with the even-rank transfer in [§5](proof.md). In its notation $\sum a_k-.214-3\eta A>.0343$, where $\eta=.00219$ and $A=\sum b_k/k$. The coefficient of $W$ is at least $16(.0343-.75 b_3/27-.26(.037-1/32))>.315$. The loss coefficient is at most $15.6$ including the rank-two transfer. Hence
$$
 d(V_{b_N}-E_0)\ge \tfrac12\Gamma+.315W-15.6p\,\mathcal D .
$$
Use the right-gap split at $1.001$ and (1), with $C_0=15.6/(1-.000324/(2\cdot.00299))$. The final bound is
$$
 d(V_{b_N}-E_0)
 \ge (.5-.03 C_0)\Gamma+
       [.315-C_0(.000324+.0306/2)]W .
$$
Both coefficients are positive. Therefore $W=0$ and strict axial convexity leaves the reference chain up to relabeling. A top transverse mode gives a negative second variation at any smaller stiffness. This completes the extension.

Run the earlier checks for [the main proof](proof.md), then run the supplementary check with standard Python 3.12.

~~~text
python -I -B advance18_check.py
~~~

The [output](check_output.txt) records the finite inequalities in this extension. The analytic reductions use the preceding proofs.
