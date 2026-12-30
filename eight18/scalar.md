# Scalar reduction at side eight

Local research for [PC-91370](../problem.json). This note fixes the comparison point of [the earlier proof](../proof.md) at $D=12I$, possible because the reference twists make both opposite straight transports cancel at this side. The cubic-contact idea follows [Qiwei Zhang's spectral comparison](https://github.com/wildfew/square-lattice-flux/blob/49819e9a358c808b685ae2ab2a181737b80f5c7f/research/global-sos.md). Here all coefficients for the scalar check are exact in $\mathbb Q(\sqrt3)$.

Set $t=2\sqrt3$, $s=1+\sqrt3$, $a=\sqrt3$, $c=1/(16ts)$, $b=-c/6$ and $l=2tc-36b$. Put
$$
 P(x)=\frac{s-a}4+c(x^2-12)+b x^3+l x,
 \qquad f_p(x)=P(x)+10^{-6}(x^2-12)^2p((x-4)/8).
$$
Then $f_p(x)\ge(\sqrt{4+x}-a)_+/2$ for $-4\le x\le12$ for either of the following test polynomials, in ascending order of coefficients.

| $p$ | constant | linear | quadratic | cubic |
|---|---:|---:|---:|---:|
| 2 | 46.43 | 52.36 | −47.71 | 0 |
| 3 | 44.30 | 94.04 | −183.45 | 101.22 |

The check uses two exact double roots. Divide $f_p(x)$ by $(x+t)^2$ and check the quotient on $[-4,-1]$. Divide $f_p(y^2-4)-(y-a)/2$ by $(y-s)^2$ and check the quotient on $[1.7,4]$, which includes $[a,4]$. Both divisions have zero remainder, as is verified directly. For any resulting polynomial $\sum_j d_j z^j$ of degree at most $n$, pull back an interval to $[0,1]$. If the pulled back ordinary coefficients are $e_j$, its Bernstein coefficients are $\sum_{j\le k}\binom{k}j e_j/\binom nj$ for $0\le k\le n$. Their positivity proves positivity throughout the closed interval by the binomial theorem. Bisect when needed. Each sign test $A+B\sqrt3>0$ uses exact rational comparisons including $A^2$ versus $3B^2$ if the terms have opposite signs. [scalar.py](scalar.py) computes these checks. Run `python -I -B scalar.py` or provide any list of ascending rational coefficients as space-separated arguments.

Write $\tau$ for normalized trace, $K=H^2-4I$, $C$ for the mean cosine of a face phase, and $h$ for the mean of $1+\cos(\Phi_f+\Phi_g)$ over adjacent faces. The [short-walk identities](../walks.py) give $\tau K=0$, $\tau K^2=12+8C$ and $\tau K^3=48C+24h$ since no path of length at most six can wind at side eight. Thus $\tau P(K)=1/4-4ch$. It suffices to establish the following single Laurent-polynomial inequality for one valid $p$,
$$
 \tau\left[(K^2-12I)^2 p((K-4I)/8)\right]\le26415 h.
$$
Indeed $26415<4\cdot10^6 c$, $h\ge0$, and the spectrum of $K$ lies in $[-4,12]$ by the row-sum bound on $H$. Bipartite spectral symmetry then gives $\tau(-H-aI)_+\le \tau f_p(K)\le1/4$. The sum of the lowest sixteen eigenvalues divided by 64 is at least $-a/4-\tau(-H-aI)_+\ge-s/4$, attained for the [uniform reference](../local.md).

The [finite Laurent certificate](../sos18/proof.md) proves the required trace inequality for the cubic. The polynomials were obtained by linear programming on sampled spectra. The verification uses exact scalar comparisons.

**Choice of polynomial.** An exploratory continuous search found a numerical obstruction to the stronger Laurent inequality for the displayed quadratic. Only the cubic enters the proof.
