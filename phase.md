# Regularity and a condition at every return of the heading

Use [localization](proof.md) and the [half-period obstruction](endpoint.md). At the finite target a putative common minimizer must have first-half motion $h=((\pm0.005,0),I)$. We strengthen this conclusion as follows.

**Theorem.** On the first half, the lifted heading stays within $0.68$ radians of zero and returns to zero with no winding. The full forward displacement and lifted final angle have linearly independent differentials, even on variations supported inside the first half. At every time when the middle link is parallel to its initial direction, its midpoint must lie on the original horizontal line. The stroke is real analytic on the time circle.

## Heading estimate

Write $r$ for the angular row of the physical connection on $z=(s,d)$. Take $H,L,\kappa$ from [the cost proof](proof.md), put $G=L^TD-H$, and set $c=3/500$. The exact calculation gives
$$
 D^2-G^TG/\kappa-c\kappa r^Tr\succ0 . \tag{1}
$$
On integrating over a half, the mixed term $2z^TH\dot z/\kappa$ vanishes by periodicity. Completing a square in $z$ proves $J/2\ge c\int_0^\tau \dot\theta^2$. Cauchy–Schwarz gives $\int_0^\tau |\dot\theta|\le\sqrt{\tau J/(2c)}<1.36$. The return rotation is the identity, so the lifted turn is zero. Reaching any value and returning to zero costs twice its magnitude in total variation, whence $|\theta(t)|<0.68$. These bounds repeat on the second half.

## A rotated curvature test

Keep the original angle convention for $F$ in [the endpoint proof](endpoint.md), and write
$$
 W_i^j=F_j(D_i F)_\theta-F_\theta(D_i F)_j,\quad i=s,d,\quad j=x,y.
$$
On the accessible region a second exact calculation gives
$$
 6W_s^x+5W_s^y>0,\qquad 6W_s^x-5W_s^y>0. \tag{2}
$$
Thus $\widetilde W_s=\cos\theta\,W_s^x-\sin\theta\,W_s^y>0$ since $\tan(0.68)<5/6$. Define $\widetilde W_d$ in the same way.

Suppose a linear combination of $D x(T)$ and $D\theta(T)$ vanishes on all interior first-half variations. Since $y(T)=0$, the first variation formula gives a fixed relation $aK_x+bK_\theta=0$ for $K=\operatorname{Ad}_{g(t)}F$ on the whole half, with $(a,b)\ne(0,0)$. Hence $K_x\dot K_\theta-K_\theta\dot K_x=0$ almost everywhere. Now $\dot K=\operatorname{Ad}_g(D_sF\dot s+D_dF\dot d)$. The translation term in the adjoint cancels in this wedge, so
$$
 \widetilde W_s\dot s+\widetilde W_d\dot d=0.
$$
This time the ratio depends on heading. Put $f=-\widetilde W_d/\widetilde W_s$. The pair $(s,\theta)$ must solve
$$
 \frac{d}{d\xi}(S,\vartheta)
 = (f,\, r_s f+r_d)(S,\xi,\vartheta)
$$
along the scalar parameter $\xi=d(t)$, where $r_s,r_d$ are the angular connection coefficients. More explicitly, extend the right side smoothly with compact support near the trajectory and compose its solution with $d(t)$. Uniqueness with coefficient bounded by a constant times $|\dot d|$ gives the actual $(s(t),\theta(t))$. Integrating the translation equations then makes the whole pose a function of $d(t)$. The closed shape would have identity half-motion, a contradiction. This proves the independence and puts the minimizer in the regular case of the analytic Euler–Lagrange argument. Repetition extends analyticity across the ends of the time interval.

## Rephasing

For any nearby closed shape let $g(t)$ start at the identity and let $G_*=g(T)$. Starting the same shape at phase $t$ yields $g(t)^{-1}G_*g(t)$. A fixed phase shift is an isometric linear isomorphism of the closed $H^1$ space. The endpoint translation after a shift is $R_{-\theta(t)}[X(T)+(R_{\theta(T)}-I)X(t)]$. At a common minimizer $G_*$ is a pure horizontal translation. If $\theta(t)=0$, rephasing preserves displacement and cost, so the rephased stroke is an unrestricted minimizer too. Differentiating the horizontal displacement of the conjugate pose on the original closed-shape space gives
$$
 D x_t(T)=D x(T)-y(t)D\theta(T).
$$
Indeed terms involving the starting translation are multiplied by $R_{\theta(T)}-I=0$, except the displayed variation of the final rotation. Differentiating the initial rotation contributes zero horizontally since the translation is horizontal. The two differentials $D x_t(T)$ and $D x(T)$ are each nonzero by independence. They are proportional because both are proportional to the same nonzero cost derivative by stationarity and phase invariance. Independence therefore forces $y(t)=0$.

In particular, if the shape changes sign after a quarter of the full horizon, reflection relates the two quarter motions as $(w,R_\gamma)$ and $(\operatorname{diag}(1,-1)w,R_{-\gamma})$. Their product has translation parallel to angle $\gamma/2$, by summing the two vectors. Nonzero horizontal displacement and the heading bound force $\gamma=0$. The rephasing condition gives $w_y=0$ too. Hence in this subclass even the first **quarter** would have to be a pure horizontal translation by $\pm0.0025$.


## Order of a heading return

In fact $|y(t)|=O(|\theta(t)|)$ locally around every heading return. To see this, choose smooth closed directions $w,v$ with $D x(T)[w]=0$, $D\theta(T)[w]=1$, $D x(T)[v]=1$. Such directions exist by the interior variation proof. Write $X_t$ here for the horizontal displacement at phase $t$, as a function of the entire shape. In a neighborhood of a return, impose the exact signed target on $z+aw+bv$ after rephasing by solving for $b=b(t,a)$. This is smooth near $(t_0,0)$ by the implicit function theorem since $D X_{t_0}[v]=1$. Smooth dependence in these finite-dimensional variables follows by integrating smooth periodic paths. At $a=0$ the defect of $X_t$ is $x(T)(\cos\theta(t)-1)$, hence $b(t,0)=O(\theta(t)^2)$.

For $G(t,a)=J[z+aw+b(t,a)v]-J[z]$, unrestricted minimality and shift invariance give $G\ge0$ and $G(t,0)=O(\theta(t)^2)$. Its second $a$ derivative is bounded nearby. Taylor's upper bound, tested with a small step of size $|\theta(t)|$ against the sign of the first derivative, gives $|G_a(t,0)|=O(|\theta(t)|)$, also at zeros by minimality. Now $DJ[w]=0$, $DJ[v]\ne0$. It follows that $b_a(t,0)=O(|\theta(t)|)$ and thus $D X_t[w]=O(|\theta(t)|)$. The conjugation formula expanded in this direction gives $D X_t[w]=-y(t)+O(|\theta(t)|)$, proving the claim.

On the entire angle box the two rows for the lateral and angular body velocities form an invertible matrix. The script checks positivity of the determinant numerator $P_y Q_\theta-P_\theta Q_y$ in the original joint coordinates. Consequently $\theta$ cannot vanish identically, as this would give $y\equiv0$ and zero shape velocity everywhere. Analyticity gives finitely many heading returns on the circle. If a return has order at least three, then both $\theta,y$ have first and second derivatives zero there. Invertibility first gives zero shape velocity and then zero shape acceleration (all quadratic velocity terms disappear). The regular Euler–Lagrange equation at zero velocity and acceleration gives $2z=0$ since the endpoint term is linear in velocity and the zero-speed effort is $|z|^2$. The stationary zero shape solves the same analytic equations with these initial data, contradicting nonzero displacement. Thus every return is a crossing of order one or a contact of order two. A contact of order two requires the shape to come to rest.

## Certificate details

Run `python -I -B angle_check.py`. It imports both previous polynomial implementations by relative location. In (1) it clears the squares of the two positive denominators for $D$ and the connection and tests the two leading principal minors on $|p|,|q|\le31/100$ for $p=\tan(\alpha_-/2)$ and $q=\tan(\alpha_+/2)$. In (2) the same positive factor is removed from both wedges. A larger square containing some unreachable shapes would not suffice. The localization ellipse gives $|d|<0.5$ and $|s|<0.27$, so the tangent addition formulas imply
$$
 100|p-q|\le55(1+pq),\qquad 100|p+q|\le28(1-pq).
$$
A box is discarded only if **one fixed** signed inequality fails strictly at all four corners. Bilinearity then makes it fail throughout that box. All other boxes require positive Bernstein coefficients, with exact bisection until certified. Each of the two tests of bidegree $(20,20)$ uses nine positive and five excluded rectangles. See [output](angle_results.txt). All scalar tangent bounds use upper sine and lower cosine Taylor polynomials.

The conditions exclude many repeated strokes as possible unrestricted minimizers. We have not excluded every analytic, purely translating half-stroke satisfying the conditions above.
