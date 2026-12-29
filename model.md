# Resistance and curvature in the two shape bases

Run `python -I -B model_check.py` in this directory. The [script](model_check.py)
uses exact coefficient comparisons, with [recorded output](model_check.txt).
It connects the quantities used in [localization](proof.md), the
[endpoint lemma](endpoint.md) and the [multiplier bound](ratio96.md).

Set $a=\alpha_-=s+d$, $b=\alpha_+=s-d$, $p=\tan(a/2)$, $q=\tan(b/2)$
and $t=(1+p^2)^2(1+q^2)^2$. Rebuild $T=12tR$ directly from the two outer
rod rows in [the resistance formula](proof.md). Use rigid coordinates $r$
followed by $z=(s,d)$. With $g$ the common denominator in the cost proof,
write $\widehat A=gA$ for the body connection numerator in $(s,d)$ and
$\widehat D=gD$ for the cost matrix numerator. The exact identities are
$$
 \det T_{rr}=192t^2g,\qquad
 T\binom{\widehat A}{gI_2}=\binom{0_{3\times2}}{24t\widehat D}.
$$
The rigid resistance is positive definite, so $g>0$. The upper block
fixes $A=-R_{rr}^{-1}R_{rz}$ and the lower block gives
$2D=R_{zz}+R_{zr}A$. This checks the interpolated $D$ at the polynomial level.

In joint coordinates let $A_a=P/h$, $A_b=Q/h$ as in the endpoint lemma.
The code verifies $2g=3h$ and $2\widehat A=3(P+Q,P-Q)$.
For the body convention $g_{\rm pose}^{-1}\dot g_{\rm pose}=A\dot z$, take
$F_{ab}=\partial_a A_b-\partial_b A_a+[A_a,A_b]$ with the same bracket
as in the endpoint lemma. Put $E_p=(1+p^2)\partial_p=2\partial_a$ and
$E_q=(1+q^2)\partial_q=2\partial_b$. Then
$$
 N=2h^2 F_{ab}
   =h(E_p Q-E_q P)-(E_p h)Q+(E_q h)P+2[P,Q].
$$
Since $\det(\partial(a,b)/\partial(s,d))=-2$, we have $F_{sd}=-2F_{ab}$.
The script compares $N$ to the numerator $\widehat F=g^2 F_{sd}$ computed
directly in $(s,d)$ by [the multiplier script](ratio96_check.py).
It verifies $4\widehat F+9N=0$ in all three components and
$F_{sd}(0,0)=(10/81,0,0)$.
