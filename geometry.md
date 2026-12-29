# Reference gaps and the sine trial

Let $n=Nd^3$ and $H=d^{-3/4}$. Sum the equilibrium force on the right of a central cut, with $m=\lfloor N/2\rfloor$ sites on the left. Since $\sum q_i=0$,
$$
 d\,m(N-m)/2\le\sum_{j>m}q_j
 =\sum_{i\le m<j}(q_j-q_i)^{-2}
 \le d^{-2}\sum_{k=1}^{N-1}1/k.
$$
The first bound sums $q_j-q_i\ge d(j-i)$ over the cut then divides by $N$. The harmonic sum is at most $\log N+.63$ by using its first ten terms and integrating, since $\log 10>2.3$. Thus $n\le8N(\log N+.63)/(N^2-1)$. The bound decreases for $N\ge30000$. In the sequel $H_N$ denotes the harmonic sum through $N$.

## 1. Shape of the reference gaps

The ordered equilibrium is symmetric. Its gaps strictly increase towards either end from the central gap (the two central gaps if $N$ is odd).

To see this, use the negative gradient flow of the ordered one-dimensional energy, starting at an equally spaced centered configuration. The trajectory is symmetric, stays in a compact sublevel inside the ordered chamber by coercivity and the collision singularities, and converges to the unique minimizer by the Hessian lower bound $I$ (differentiate the squared distance to the minimizer). At a point with weakly outward increasing gaps consider a site $i>(N+1)/2$ whose adjacent gaps are equal to $a$. The derivative of the right gap minus the left gap is the second difference of velocities at $i$. The confinement and interactions within the three sites give zero. A farther site at distance $s>a$ to the left contributes
$$
 h(s)=(s-a)^{-2}-2s^{-2}+(s+a)^{-2},
$$
and a site to the right contributes its negative. This function is strictly positive and decreasing, by the triangular integral for the second difference of $s^{-2}$ since its second derivative is positive and decreasing. At each matched rank the left distance is no larger, by comparing the constituent gaps using symmetry and weak outward increase. There is at least one extra left site of rank at least two. Thus the derivative is strictly positive. This inward derivative at every equality proves invariance by first contact and excludes equalities at equilibrium. Reflection gives the other half.

Write $Q_i=q_i/d$, $l_i=Q_{i+1}-Q_i$, and give gap $i$ index coordinate $u_i=i-N/2$. The central layer has $c=1$ or $2$ gaps and layer $r=0,1,\ldots$ has coordinate modulus $r+(c-1)/2$. Write $L_r$ for its length. Missing gaps have infinite length. We use the gap equations obtained by subtracting adjacent axial force balances (pair the first $N-1$ sites with their shifts by one)
$$
 d^3 l_i=(Q_{i+1}-Q_1)^{-2}+(Q_N-Q_i)^{-2}
             +\sum_{j\ne i} c_{ij}(l_j-l_i),
\quad
 c_{ij}=2\int_0^1|(1-t)(Q_i-Q_j)+t(Q_{i+1}-Q_{j+1})|^{-3}\,dt .
$$
Summing through layer $r$ cancels internal terms. The resulting right side is a sum of nonnegative terms, bounded by $d^3(c+2r)L_r$. In particular, the reflected nearest pair estimate gives
$$
  L_r^{-3}-L_{r+1}^{-3}\le .75 d^3(c+2r)\le .75n .
$$

Indeed the two nearest crossing pairs contribute $2(L_r^{-2}-L_{r+1}^{-2})$, with the endpoint forces in their place at the last layer. Apply the mean value bound for the power $3/2$ on $[0,L_r^{-2}]$. In sums use $L^{-1}=0$ at absent gaps.

### Five consecutive gaps

Let $\ell$ be the minimum length among any five consecutive gaps. If $\ell<1.42$, all gaps there are present and the maximum to minimum ratio is at most $(1-3n\ell^3)^{-1/3}$ by the nearest pair estimate.

Let $a$ be the shortest layer in this window. At $a<32$ replace $n$ by $80d^3$ over the four steps. Otherwise, suppose $d^3(c+2a+6)\le n_1$ and all lengths through layer $a+36$ are at most $L$. Sum the four central cuts $r=a,\ldots,a+3$. Retain same-side pairs of ranks $k\le32$ on both sides. Each increment $L_m-L_{m-1}$ with $a+1\le m\le a+4$ is counted on one side at cut $r$ in $(k-|r+1-m|)_+$ pairs at rank $k$. Indeed their inner layer is at most $\min(r,m-1)$ and outer layer at least $\max(r+1,m)$. Over the four cuts this multiplicity is smallest for an end increment. Consequently for
$$
 C=\sum_{k=1}^{32}\frac{2}{k^3}\sum_{t=0}^3(k-t)_+>4.74
$$
we have $2C(L_{a+4}-L_a)/L^3\le4n_1L$. This bounds the excess ratio by $2n_1L^4/4.74$.

## 2. Central region

Suppose some gap shorter than $1+\varepsilon$ lies outside $|u_i|\le RH^2$. By monotonicity all gaps in this interval are present and at most $1+\varepsilon$. Test the gap equations against $\psi_i=(1-|u_i|/s_0)_+$, where $s_0=tH^2$, $0<t<R$ and $\sum_i\psi_i\ge s_0-1$ by counting layers of the tent. The left side is at least $d^3\sum_i\psi_i$.

On the right, the pairs within the interval contribute at most $4\varepsilon\sum_{k=1}^N(1/k)/s_0$. Indeed $c_{ij}\le2/k^3$, $|\psi_i-\psi_j|\le k/s_0$ at rank $k$, and the sum of $|l_{i+k}-l_i|$ over these pairs is at most $2k\varepsilon$ by the total variation bound. For fixed $i$ with $\psi_i>0$ the exterior terms, including both endpoint forces, cost at most $H^{-4}[(R-z)^{-2}+(R+z)^{-2}]$ for $z=u_i/H^2$. To see this on the right, the exact term for $j>i$ is
$$
  c_{ij}(l_j-l_i)=(Q_j-Q_i)^{-2}-(Q_{j+1}-Q_{i+1})^{-2}
             \le (Q_j-Q_i)^{-2}-(Q_{j+1}-Q_i)^{-2}.
$$

Summing from the first exterior gap telescopes, and the last negative term cancels the corresponding endpoint force. Reflection proves the other bound. If a side has no exterior gap the endpoint force itself obeys this bound on that side since the hypothesized short gap and its reflection are present. The bracket is largest at $|z|=t$. After dividing by the tent sum and multiplying by $H^4$ the resulting necessary inequality is
$$
 1\le 4\varepsilon H_N/[t(t-H^{-2})]+(R-t)^{-2}+(R+t)^{-2} .
$$
Use $t>H^{-2}$. For the refined bound in [the proof, §2](proof.md) when $R\le J_0$ the length estimate below ensures existence through layer $\lfloor J_0H^2\rfloor$. In the telescoping formula the next missing gap has coordinate modulus greater than $J_0 H^2$. Telescope only outside this larger interval.

In between, divide $(R,J_0]$ into intervals $(a,b]$ of width $h=.005$. Each sign of $u$ contributes at most $hH^2+1$ gaps in the interval $a<|u|/H^2\le b$. For each such gap, the bound on $v$ below bounds its excess over one by $E_b$, the smallest nonnegative multiple of $.00001$ satisfying
$$
                        (1+E_b)^3(1-f_*(b))\ge1 .
$$
In fact its layer index is at most $|u|$. Since the pair coefficient in the gap equation is at most twice the inverse cube of the rank, using symmetry and convexity once more gives the total normalized bound
$$
 \frac{52\varepsilon}{t(t-63^{-2})}+
 (J_0-t)^{-2}+(J_0+t)^{-2}
 +2(h+63^{-2})\sum_{(a,b]} E_b [(a-t)^{-3}+(a+t)^{-3}].
$$

### Summed inverse-cube cuts for the refined bound

Use the constants of [§2](proof.md) with $m=160$, $v_j=1-L_j^{-3}$. At a first failure $j$ of the proposed $f_*$ bound, the elementary successive increment bound in that section gives $1-v_a>B_0/7.6$ through $j+m$. Hence for $0\le a<b\le j+m$ at distance $k\le m$, $x^3=L_a^3/L_b^3=1-(v_b-v_a)/(1-v_a)\ge1-7.6k/H^2$.

Divide each central cut equation at layer $r$ by $L_r$, then sum for $r=0,\ldots,j+m-1$. The left side is at most $d^3(j+m)(j+m+1)$. For a same-side pair at layers $a\le r<b$, rank $k=b-a$, the divided coefficient times the gap difference is at least
$$
 \frac{2(L_b-L_a)}{k^3 L_b^4}
 =\frac{2x^3}{k^3(1+x+x^2)}(v_b-v_a)
 \ \ge\ \frac{2}{3k^3}(1-7.6k/H^2)(v_b-v_a).
$$
Indeed all constituent lengths in the interpolated distances of the gap equation are at most $L_b$ and $L_r\le L_b$. On each side every increment indexed $k\le s\le j$ is crossed by $k$ pairs at rank $k$, each counted in $k$ cuts. For $k>j$ the corresponding difference $v_j-v_{k-1}$ is nonpositive, so it can still be included in a lower bound. Thus
$$
 \frac43\sum_{k=1}^m(1/k-7.6/H^2)(v_j-v_{k-1})
                   \le d^3(j+m+1)^2 .
$$
The crude estimate $v_{k-1}\le .75d^3 k^2$ now gives
$$
 v_j\le
 \frac{.75\,d^3[(j+m+1)^2+m(m+1)/2]}
      {\sum_{k=1}^m1/k-7.6m/H^2}
 \le f_*(j/H^2).
$$
This contradicts first failure.

## 3. Trial identities

Use the alternating sine trial centered on either minimum gap, with $m=\lfloor1.9H\rfloor$, $B=m+1/2$, so $1.892H\le B\le1.908H$. Its absolute values $y_x=B^{-1/2}\cos(\pi x/(2B))$ on half-integers $|x|<B$, zero elsewhere, satisfy $\sum y_x^2=1$ and
$$
 \sum x^2 y_x^2=B^2/3+1/6-\frac1{2\sin^2(\pi/(2B))}<.132 B^2.
$$
For the identity put $T=2B$, $j=x+B$, use $Ty_x^2=1-\cos(2\pi j/T)$ and expand the square. In particular $\sum_{j=1}^{T-1}(j-T/2)^2\cos(2\pi j/T)=T/(2\sin^2(\pi/T))-T^2/4$ by twice differentiating the finite geometric series before evaluating it at $\exp(2\pi i/T)$.

First consider the uniform infinite lattice. The Fourier loss at frequency shifted by $\pi$ has positive power series $F(u)$ as in [the energy estimate](energy.md), $u=(1-\cos\theta)/2$ in the shifted frequency. By $F(1)=M$ and the first coefficient $4\log2$,
$$
       F(u)\le4(.694)u+1.46u^2 .
$$
The nearest-neighbor Dirichlet Laplacian eigenvalue for the sine with signs removed is $\lambda=2-2\cos(\pi/(2B))\le t=(\pi/(2B))^2$. Its zero extension under the full lattice Laplacian has squared norm $\lambda^2+2\sin^2(\pi/(2B))/B$, the two extra terms being at the adjacent exterior sites. Since the Laplacian multiplier is $4u$, Parseval gives loss at most
$$
                         .694t+(1.46/16)(t^2+2t/B).
$$

At rank $k$ the unsigned profile satisfies $\sum_x(y_{x+k}-y_x)^2\le k^2 t$ by telescoping and Cauchy.
