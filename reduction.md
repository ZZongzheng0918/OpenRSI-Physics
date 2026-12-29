# Reduction, growth and the sum of two measures

Use the data and assumptions of [PC-91294](problem.json). All results concern exact ensemble data. For one even spectral probability $\mu$, let $k_\mu(t)=\int e^{itx}\,d\mu(x)$. The determinant $D_\mu(h)$ is the Fredholm determinant of identity plus the convolution kernel $k_\mu(t-s)$ on $[0,h]$. For complex $h$ rescale to $[0,1]$ with kernel $h k_\mu(h(t-s))$. Equivalently take the frequency Gram kernel
$$
 S_h(x,y)=\frac{2\sin((x-y)h/2)}{x-y},\qquad S_h(x,x)=h
$$
in $L^2(\mu)$. For real lengths interchange the Gram factors on a centered interval. For complex lengths continue analytically. In fact $G_h$ with this kernel is the integral of rank-one kernels $h e^{ihux}e^{-ihuy}$ for $|u|\le1/2$, entire in trace norm by the exponential series and bounded band.

## 1. From the data to an entire product

This is the reduction of [Xinglang Zhang and Zhiqing Cui, §§2–3](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md). The void probability of an interval of length $h$ is $1/P(h)$ where $P=D_{\mu_1}D_{\mu_2}$. Indeed, conditional on the fields it is the exponential of minus the integrated intensity. For each independent proper complex Gaussian field, the squared $L^2$ norm has the law of a sum of independent unit-mean exponential variables scaled by the covariance eigenvalues. This follows by diagonalization, with convergence in $L^1$ since the trace is $h$. Its Laplace transform at one is the reciprocal determinant. Differentiating the void probability at the right endpoint gives minus the supplied rate by stationarity (integrated intensity has $L^1$ derivative by mean-square continuity of the fields and finite intensity moments). Hence the scan and the value one at zero give $P$ on an interval, and therefore as an entire function.

The [original proposal](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md) already proves identification when both reference spectra have finite support, including coinciding lines. In particular the polynomial-variable lift of finite determinants is due to Zhang and Cui. Here we need no such lift in the infinite case. For each channel let $S$ be the supremum of sums of **distinct positive points** in the support over finite subsets. We show that $\lim_{y\to\infty} y^{-1}\log |D(iy)|=2S$, with infinity allowed.

## 2. Imaginary-axis growth from any number of separated frequency windows

Use $\rho$, the law of absolute frequency, and separate parity at $h=iy$, $y>0$. In frequency space $L^2(\rho)$ the parity determinants are
$$
 D_e(iy)=\det(I+iA_y),\qquad D_o(iy)=\det(I-iC_y),
$$
where $A_y,C_y$ are the integrals from $-y/2$ to $y/2$ of outer products of the real functions $\cosh(tb)$ and $\sinh(tb)$, respectively. This follows by expanding the difference kernel and interchanging the two factors of the Gram operator. Both are positive trace class. In particular the modulus of either determinant is at least one.

Fix any finite family of distinct positive support points. Choose disjoint closed neighborhoods $I_j\subset(0,1]$ in the band, each of positive mass, having these points in their relative interiors. Write $b_j$ for the supremum of the support of the restricted measure. The numbers $b_j$ are distinct and at least the selected points. Compress $A_y$ to the normalized indicators of these neighborhoods. Its matrix is the Gram matrix on $[-y/2,y/2]$ of
$$
 f_j(t)=\rho(I_j)^{-1/2}\int_{I_j}\cosh(tb)\,d\rho(b).
$$
The modulus of $D_e(iy)$ dominates the determinant of this compression by the min-max principle and $|1+i\lambda|\ge\lambda$ for $\lambda\ge0$. Restricting the Gram integral to $[y/2-1,y/2]$ for $y\ge1$ can only decrease the determinant.

As $Y\to\infty$, $\log f_j(Y)/Y\to b_j$ and
$f_j(Y-u)/f_j(Y)\to e^{-u b_j}$ for $0\le u\le1$. For the first limit use positive mass arbitrarily close to $b_j$ and the exponential upper bound. For the second, weighting by $e^{Yb}$ concentrates at $b_j$ by the same bounds and the negative exponential in $\cosh$ is negligible. The ratios are bounded by one for $Y\ge1$. Thus the restricted Gram determinant divided by $\prod_j f_j(y/2)^2$ tends to the positive Gram determinant of the linearly independent exponentials $e^{-u b_j}$ on $[0,1]$. It follows that
$$
 \liminf_{y\to\infty} y^{-1}\log|D_e(iy)|\ge\sum_j b_j .
$$
The same lower bound applies separately to $D_o$ upon replacing $\cosh$ by $\sinh$ throughout the compression: all windows are bounded away from zero so the limiting ratios are unchanged. Using both parity bounds gives $\liminf y^{-1}\log|D(iy)|\ge 2 S$. For $S=\infty$ this liminf is infinite.

## 3. The converse for summable nodes

If $S<\infty$, the spectrum is countably atomic, possibly accumulating at zero. In the finite signed-frequency Gram formula entry $(b,c)$ has modulus at most $|h|\sqrt{p_b p_c}\exp(|\Im h|(|b|+|c|)/2)$ for point masses $p_b,p_c$. A convenient determinant bound avoids summing permutation counts. Represent the frequency Gram operator as the integral over $u\in[-1/2,1/2]$ of the two vectors with entries $\sqrt{p_b}e^{\pm ihbu}$ times $h$. For each principal minor on a node set $J$ of size $k$, the Gram integral of two alternating determinants divided by $k!$ and Hadamard's inequality yield
$$
 |\det G_J(h)|\le |h|^k\prod_{b\in J}p_b\,e^{|\Im h|\sum_{b\in J}|b|}\, k^k/k! .
$$
The same bound applies directly to the parity matrices in absolute frequency with cosine or sine entries and the masses of $\rho$, since both trigonometric functions obey the same exponential bound. Summing over subsets uses $\sum_{|J|=k}\prod_{b\in J}p_b\le1/k!$ and $k^k/k!\le e^k$. This gives an exponential-type bound for each parity determinant independent of the number of lines. Truncation and local trace-norm convergence give the result for countable support.

To sharpen the upper bound, sum the signed-frequency minor estimates with $k^k/k!\le e^k$ before replacing the elementary symmetric functions by their universal bounds. This yields
$$
 |D(iy)|\le e^{2 y S}\prod_b(1+e y p_b),\qquad y>0 .
$$
Dividing the logarithm of the product by $y$ gives a sum tending to zero by dominated convergence with majorant $e p_b$. Section 2 supplies the matching lower bound.

## 4. A known sum determines the pair

For clarity this last step works for arbitrary even spectra. Let their kernel pair be $K\pm f$ and the competing pair $K\pm g$. The mean $K$ is fixed by the sum and both half-differences are even entire and vanish at zero. Suppose neither $f-g$ nor $f+g$ vanishes identically, and let their first terms be $d h^r$ and $e h^s$, respectively. Near zero expand $\log P$ by traces of the rescaled kernel on $[0,1]$. A length-$m$ cycle gives factor $(-1)^{m+1}h^m/m$ times the integral of the cyclic product. Both signs are added, so only even numbers of half-difference entries occur. The difference of those products contains at least one $f-g$ factor and one $f+g$ factor in every surviving monomial, by writing $f,g$ as the half-sum and half-difference of these two inputs. Hence all lengths $m\ge3$ have order at least $r+s+3$. This is a valid Taylor calculation since the series converges normally for small $h$ by the uniform bound on kernel entries there.

Length one cancels. The difference at length two is
$$
 -h^2\int_{[0,1]^2}(f-g)(h(x-y))(f+g)(h(x-y))\,dx\,dy .
$$
Its leading coefficient is $-2de/[(r+s+1)(r+s+2)]\ne0$, a contradiction. Thus $g=\pm f$, and the laws agree up to exchange by the moment uniqueness of even probabilities on a compact interval (polynomials in squared frequency are dense in continuous even functions).
