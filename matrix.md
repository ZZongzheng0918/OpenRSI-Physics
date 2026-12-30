# Endpoint estimates and the normalized odd block

Consider [PC-91294](https://openrsi.foundation/openrsi-physics/commons/p/PC-091294/). Use the exact scan reduction $P=D_1D_2$ of [Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11318). Assume the reference pair has finite positive support sum as in [the theorem](proof.md). Each spectrum is an even probability law on $[-1,1]$. In this note $b$ is a positive frequency, and $p_b$ is the mass of the single signed point $b$, the same as at $-b$.

We retain equation labels for comparison with the algebra checks. Sections 1–2 supply facts used to choose lengths and control the tail. Section 3 supplies local determinant identities. For the dependence of the tail on length, the bounds in [the main proof](proof.md) apply.

## 1. Conventions and endpoint bounds

The [growth argument](reduction.md) gives summable positive supports in every decomposition. The [row theorem](rows.md) gives the common multiset

$$
   (b,h_b),\qquad
   h_b=\frac{1}{2b}\prod_{a>b}\left(\frac{a-b}{a+b}\right)^2         \tag{3}
$$
over both channels, using the positive support in the channel containing $b$ for the product.

A single-channel Gram operator $G_z$ has kernel $2\sin((x-y)z/2)/(x-y)$, with diagonal $z$. For $z$ real and positive it is the integral of $e_s e_s^*$ over $[-z/2,z/2]$, where $e_s(x)=\exp(isx)$. The determinant of $I+G_z$ is the one-channel time determinant by the Gram identity and continuation. Write $A=(I+G_R)^{-1}$, $X$ for multiplication by frequency and $e_\pm=e_{\pm R/2}$. These symbols are also used on any restricted part of the measure, with the inverse taken **after** restriction. Inner products with $*$ are Hermitian. Pairings denoted by $T$ as a superscript are bilinear, integrating against the same real spectral measure. Thus $e_+^T=e_-^*$ at real length. The underlying Hilbert space is $L^2$ of the restricted measure.

### Uniform endpoint bounds

The two endpoints have the same squared inverse norm
$$
 a(R)=\|A^{1/2} e_+\|^2=\|A^{1/2} e_-\|^2=(\log\det(I+G_R))'.
$$
The equality is by reality, and translation to an interval starting at zero shows that $a(R)$ decreases as the length increases, by positive operator order.

For a finite group of $m\ge1$ signed points an additional bound independent of the positions and masses is
$$
                              a(R)\le C m^2/R .                  \tag{5}
$$
To prove it, put $d=R/(2m)$. For any exponential sum $q$ on these points, the $2m$ consecutive values $u_j=q(t+jd)$, $0\le j<2m$, obey the recurrence with characteristic roots $\exp(i d x)$, counting all the points even in a resonance. The sum of absolute coefficients of $\prod_x(1-z\exp(i d x))$ is at most $2^m$. Multiplying the generating function of $u_j$ by that polynomial leaves a numerator of degree less than $m$, with coefficients bounded by $2^m\max_{j<m}|u_j|$. The inverse polynomial has coefficients through degree $2m$ bounded by $\binom{3m}{m}\le 2^{3m}$ by expansion into geometric series. Thus $\sum_{j<2m}|u_j|^2\le e^{C m}\sum_{j<m}|u_j|^2$. Integrate $0\le t<d$ to get the operator inequality $I+G_{[0,R]}\le e^{Cm}(I+G_{[0,R/2]})$. Consequently the log determinant increment is at most $Cm^2$ by finite dimensionality. The increment is at least $(R/2)a(R)$, as required.

## 2. A similarity estimate

For a restriction supported on $[\ell-r,\ell+r]$, let $T=A^{1/2} X A^{-1/2}$. Then
$$
                 \|T-\ell I\|\le r+2a(R).                       \tag{6}
$$
Indeed the commutator of $X$ and $G_R$ gives
$$
 T-T^*= -i A^{1/2}(e_+e_+^*-e_-e_-^*)A^{1/2},
$$
up to the immaterial sign determined by the endpoint order. Its Hilbert–Schmidt norm is at most $2a(R)$. In finite dimensions triangularize $T$ unitarily. Its diagonal is the real list of frequencies, and the norm of its strictly upper part is at most the Hilbert–Schmidt norm just bounded. For infinite atomic restrictions truncate to increasing finite sets of full limiting mass. The compressed $G_R$ converge in operator norm to $G_R$ at each fixed $R$ by compactness. Extend the inverses by identity on the omitted coordinates and keep $X$ there. The square roots and inverse square roots converge in norm, the truncated endpoint pairings converge and the omitted diagonal already satisfies the bound. This proves (6).

## 3. The odd scalar equation at a fixed radius

Fix a particular row $(b,h)$ from (3) and use its even-index centers
$$
 X_k=(\pi/2+2\pi k)/b,\qquad
 z_k^0=X_k+i\log(X_k/h)/b .
$$
In this section $X_k$ is a real number, whereas $X$ alone is the frequency multiplier. Use all centers within $O(\log R)$ of the common real center $s_0$ of order $R$ in real part. Each channel with this row has exactly one nearby simple zero $z_k=z_k^0+o(1)$, and it belongs to the reflection-odd block, by the limit below. Both decompositions therefore have the same *unordered* list of actual zeros there. Neither a different offset nor absence of $b$ can supply such a zero by [the row theorem](rows.md).

Choose a fixed sufficiently small cut $0<\tau<b$ as in the main proof. On the finitely many positive frequencies $a,c>\tau$, take the odd matrix of the Schur complement (after removing the outer mass factors), multiplying row $a$ and column $c$ by $\exp(iaz/2)$ and $\exp(icz/2)$, respectively. Divide each row by $i=\sqrt{-1}$ and put
$$
         E_a=e^{iaz},\qquad t=z E_b/i,\qquad m_a=1/p_a .
$$
In particular $t\to h$ at the actual zeros. The resulting entries are
$$
 \frac{z E_a}{i}(1+m_a/z)\mathbf1_{a=c}
 -\frac{1-E_a E_c}{a+c}
 +\mathbf1_{a\ne c}\frac{E_c-E_a}{a-c}+\frac{L_{ac}(z)}i ,          \tag{9}
$$
where the third term is omitted on the diagonal. To spell out the correction, let $e_\pm(x)=e^{\pm i z x/2}$ now, and $A_z=(I+G_z)^{-1}$ on the tail. Then
$$
 L_{ac}(z)=
 \left(\frac{e_+-E_a e_-}{a-X}\right)^T A_z
 \left(\frac{e_+-E_c e_-}{c-X}
                 -\frac{e_--E_c e_+}{c+X}\right).
$$
These quotients act on the respective endpoint vectors. Indeed a scaled cross kernel is $i(e_+-E_a e_-)/(a-X)$, with the reflected version $i(e_--E_a e_+)/(a+X)$. Subtracting the reflected column gives (9). In particular $L_{ac}$ is a polynomial in the two formal phases with holomorphic coefficients controlled by the estimates leading to (E) of the main proof. Write $L^0_{ac}$ for its constant coefficient.

Multiply each row $a<b$ further by $i/(zE_a)=\exp(i(b-a)z)/t$. Denote $H=\{a:a>b\}$ within this channel, $J=H\cup\{b\}$, $C_{ac}=1/(a+c)$ on $J$, and normalize the determinant of the resulting matrix by dividing by $\det(-C_{HH})$, using the empty determinant one. This is nonzero by the Cauchy Gram formula. On the row disks all the exponential variables
$$
               u_a=e^{i|a-b|z}\quad(a\ne b)
$$
have size $O(R^{-|a-b|/b})$. The large diagonals before mass corrections are $t u_a$ for $a>b$ and $t$ at $b$. The small diagonals after row scaling are one before corrections. The determinant with all $u_a=0$, all explicit phases in the last three terms of (9) dropped, all $L$ and masses omitted is exactly $t-h$ by the Schur complement. This also verifies the simple odd zero on the specified disks by the limit $t\to h e^{ib(z-z_k^0)}$ uniformly for bounded displacements, with the even sector nonsingular there.

The following expansion separates all terms that decay more slowly than $1/R$. Let $P_\tau(t,u)$ be the normalized determinant retaining $-C_{ac}=-1/(a+c)$ for all outer entries, retaining the just-described diagonals without masses, and using the small-row multiplier $u_a/t$ on the nondiagonal part and the $-1/(2a)$ diagonal part of every small row. In other words remove all $L$, all explicit $E$ terms except the bare $z E_a/i$ diagonal, and all masses from (9), then perform the same row scaling. It has real coefficients as a Laurent polynomial in $t$ and a polynomial in the $u_a$. Put $\eta=\min(1,\min_{a\ne b}|a-b|/b)>0$ across all four supports, using 1 if the inner list is empty.

On a bounded row disk the following bookkeeping applies to a **full permutation term**. Each explicit $E_a$ from an entry of (9) costs $O(1/R)$ if $a\ge b$. If $a<b$ it must be accompanied in that permutation term by the small-row multiplier $u_a/t$, so its combined cost is again $O(1/R)$. This is because a nonidentity use of column $a$ prevents the unit diagonal from being chosen in row $a$. If both phases occur, one such penalty suffices. A mass factor costs $O(1/R)$ as well.

### The support implication for the uncorrected series

For each channel solve $P_\tau(t,u)=0$ near $u=0$ for $t$ by the implicit function theorem. The derivative there is one. Substituting the $u_a$ gives a convergent series $h+\sum_d c_d e^{idz}$ where $d$ runs through positive sums of $|a-b|$ with repetitions. For any $D<b$ the finitely many coefficients at $d\le D$ are independent of all sufficiently small cuts. Indeed only finitely many generators are at most $D$, and setting all lower-frequency inactive $u_a$ to zero leaves unit rows deleting their slots. The higher set $H$ is fixed. Truncating at $D$ gives an error $o(R^{-D/b})$ by a Taylor expansion to total degree greater than $D/(\eta b)$ and the positive gap to the next exponent at fixed cut.

Suppose two channels have the same row $(b,h)$ and their uncorrected series agree at every exponent $d<b$.

Suppose at least one of the compared supports is infinite. For a sufficiently small positive radius $c$ of either support, the exponent $b-c$ can be formed only by that single generator. In fact a sum with at least two terms and total $<b$ uses only generators at most $b-\eta b$, a finite set, and there are finitely many possible sums. The higher radii $>b$ are also finite. The coefficient of $u_c$ alone is
$$
  \frac{1}{h}\left(\frac1{b+c}
         \prod_{a\in H}\frac{a-b}{a+b}\frac{a-c}{a+c}\right)^2.     \tag{12}
$$
Indeed with all other small rows inactive and all higher diagonal perturbations zero, eliminate $H$ by the Cauchy Schur complement. The reduced upper-left entry is $t-h$, the two cross terms have product $u_c/t$ times the squared off-diagonal Schur entry, and the small diagonal is $1+O(u_c)$. The off-diagonal formula follows by rational interpolation as in [the row proof, §3](rows.md). The coefficient is nonzero. Thus the two supports agree at all sufficiently small radii. Comparing (12) on their infinite common tail, and using (3) to cancel the first product, identifies the rational functions $\prod_{a\in H}((a-c)/(a+c))^2$ identically. Their positive zeros identify $H$. If any lower support discrepancy remains, take the largest differing $c<b$. At exponent $b-c$ all other monomials now agree since they use earlier lower radii or common higher ones, and the extra term (12) is nonzero. This is again impossible.

### Mass comparison notation

Let $v$ be the real vector indexed by $J$ with $v_b=1$, $v_H=-C_{HH}^{-1} C_{Hb}$. Define the holomorphic function on the logarithmic disk of the main proof
$$
             B_\mu(z)=h m_b+\frac{z}{i}\, v^T L^0_{JJ}(z)v          \tag{13}
$$
for each channel $\mu$ containing $b$, with its own $H_\mu=\{a\in\operatorname{supp}\mu:a>b\}$, $J_\mu=H_\mu\cup\{b\}$, $h_\mu$ from (3), and $v_\mu$ as above. In particular $m_b=1/p_{\mu,b}$ in this formula.

**When can we use the same vector?** In a comparison with $H_\mu=H_\nu$, index both sets in the same order. The Cauchy matrix depends only on these radii and $b$. Its invertible $HH$ block therefore gives $v_\mu=v_\nu$, and (3) also gives $h_\mu=h_\nu$. For $H=\varnothing$ we simply have $v_b=1$. Equality of the row $(b,h)$ alone does not imply equality of the higher sets. In [the main proof, §3](proof.md), the mass comparison (H) uses channels with the same positive support. The different-support test (I) compares their uncorrected series separately and never needs a common vector in (13).
