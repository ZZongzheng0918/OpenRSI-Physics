# Certificate map and arithmetic audit

## What the programs establish

Read [the consolidated proof](CONSOLIDATED.md) for the analytic implications. All tests in this submission are author-supplied. In the following table a stem `x` denotes `verify_x.py` and its complete stdout `verify_x-output.txt`. The 27 programs run locally under [replay.py](replay.py). Every closed interval includes its endpoints. The integer frequencies in the logs usually give thousandths of $k=\sqrt{\omega}$, while the mixed low-frequency checks use $\omega$ directly.

| Program stems | Inputs and outputs used |
|---|---|
| conformal | (C6)–(C10), two phase directions, modes 3–95, remaining tail starting at 96, through $\omega=29/4$. |
| stronger, curvature, heat_extra | The lists with the same names certify (18)–(21), §12 and (E1). They give the preliminary perimeter reduction in step 2. |
| coupling, inverse | (D1)–(D9), (I1)–(I10) and inverse.json. Through 10 and 14 respectively. The positivity of the test energy and its conformal change of variables are analytic. |
| tail, angles, contact | (T1)–(T2), heat_extra.json and contact.json. The wall-distance measure can have a terminal atom. No sample of boundary shapes is used. |
| mixedband, mixed2, mixed3 | (B1)–(B19) and the successive trial modifications, bounding the nonlinear and tail costs from 14 to 26. The shifted projections restrict phase, the unshifted projections exclude equality. |
| innerband, outer2 | innerband.json and the real kernel moments. Use (IB1) and the two-point row starting at 64. The crude modulus bound used to constrain $v$ comes directly from the distance identity. |
| hessian, cylinder, bands, extension | Disk recurrence with an enclosing disk at the initial index, the projected coefficient (Cyl3), profile and residual bounds of (E2)–(E6). For the high-frequency closure use the row $d\le0.00025,\ k\ge64$. |
| outer3 | Three lists outer3, outer3_high and outer3_join in JSON. The first supplies the perimeter input of the second. The $K=64$ row of the two-point estimate supplies that of the third. |
| triples, profiles, joint | (T9), (T11)–(T13). The first and third programs use matching bands. The second supplies the four groups of profile ceilings for TABLE in the third. The high row uses analytic mode bounds. |
| outer4 | Six JSON lists. Step 6 of the proof explains the order. The verifier checks the Riccati starting value and barrier, then the spectral and parameter polynomials. |
| inner4_profiles, inner4_g, inner4 | Regenerated JSON of mode ceilings, weighted version of (T9), then graph and finite-rank criterion (R4). The driver compares the regenerated table with the supplied one before the last program reads it. |
| contact4 | (1)–(5) in the main comparison. The implementation details are below. |

## Reading the last program against the formulas

* **Angles and partition.** `cells` stores $1000k$ and $1000D$. `trials` squares the endpoints to obtain $A,B_1$ in $\omega$, uses the complex disk response at their midpoint and fixes each angle on the entire cell. `disk` evaluates $H_2/(8H_0)=q_B$ with the normalizations of §6. The choices in `default` and the binary approximations in `build_trial` select test functions. The tests are re-enclosed after selection and the endpoint constants are reset. Optimality of the search is irrelevant.
* **Mass.** The two endpoints in `trials` test the concavity argument in §2. Its array `f` is $f_n^*$, using the lower mass endpoint in $4\sqrt{1-u}$ and the upper one in $r_0-\sqrt{1-v}$. The fallback parameters implement $\lambda,\beta$ of §4. For a box meeting zero, neither a mass division nor a nontrivial multiplier is used.
* **Radial integrals.** For monomials $t^i,t^j$, the Poisson entry is $1/(4(m+i)(n+j)(L+i+j))$. In `kernels`, XX, ZY and ZZ contribute $A_n,2C_n$ and the kernel part of $B_0$. G adds both ordered Poisson pairings. Q weights the symmetrized diagonal kernels before contraction, with the off-diagonal polynomial products doubled only once. `L0` has rows for the differences $nt^{n-1}-1$ and a last row for the negative unit moment.
* **Signs.** In `contract`, DV minus its last row restores the full $nt^{n-1}dV$ moment. The CV difference already carries $-2\mu\int cV$ from $-\mu B_0$. The last row includes $\sin(\theta)/\omega$ because $V_0(1)=1$. In `prices` the parameters `sig=1, mode=1` implement the descending doubling recursion. `gm, et, qc, corr` are $\Gamma_n,E_n$, the quartic addition before division by $(1-\mu)^2$, and $4mnl I_l$. The signed subtraction from $G$ uses both mass endpoints before taking absolute values.
* **Enclosures.** `interp` takes frequency extrema after the tensor transforms, not at six sample frequencies. `subdivide` gives the nonnegative degree-three subdivision rows before division by the cube of the number of subintervals. `bot` rounds down and `top` rounds up. The integer matrix scale for these rows is $S=10^{10}$. The separate monomial integration scale is $P=10^{23}$. The direct error check uses at most 166 weight roundings before aggregation, not merely the number of final diagonal kernel indices.
* **All outputs.** `budget` uses the already reduced input diagonals at $m,n<l$. It subtracts the reserve for $l$ only after summing every unordered pair with multiplicity one or two. For $n>44$ it uses the three common bounds. Entry 141 is a uniform lower diagonal for $n>140$ with the common reserve already deducted. At $l>140$ an input is at least 71, which is why the last minimum starts there. The tail test is (4) with $\sum1/(mnl)\le10/(141\cdot142)$. The lower bound 122856 in units of $10^{-10}$ applies to the pair margin after subtracting the strict allowance. It is not a lower bound on the physical difference of amplitudes.

## Four additional checks

1. [coverage4.py](coverage4.py) cross-references the saved records, the perimeter JSON files and the actual profile constants in the joint code. It checks both signs, all 215 adjacent cells, the two uses of the perimeter threshold at 22 and 25.5 and the overlap with the analytic range. Run after replay to bind records to computations.
2. [scalars.py](scalars.py) uses fractions to recompute the inverse Bernstein row norms, 17/3 and 503/15, and the conformal mass and interpolation budgets from the rows. The upper bound on interpolation error including nodal error is below $4.934\cdot10^{-8}$.
3. [kernel_audit4.py](kernel_audit4.py) compares all 2,029,019 finite integration entries with exact rational formulas, using common denominators before multiplying the quartic matrices. The largest ceiling of the scaled quartic error is 85,238, below 544,100.
4. [reserves.py](reserves.py) reuses the enclosures and successful parameter choices of the main verifier. It recomputes, from the input arrays, the entire recurrence without taking the original pair margins or reserve values as inputs. With integer entries denoted by upper-case letters, $A_i$ is the current reduced diagonal and $U$ the upper mass bound, all scaled by $S$. The numerator
$$
 D_{ij}=A_iW_j+A_jW_i-2(UY_{ij}+S E)
$$
equals $2S^2$ times the unrounded gap for these bounds. Here $E$ is the rounded strict allowance and $Y,Z$ are the bounds on $q,g$. Each unordered pair consumes the ceiling of
$$
 \frac{(2-{\bf1}_{i=j})U(S-U)Z_{ij}^2}{2SijlD_{ij}}
$$
in integer units at output $l$. The tail uses a minimum over individual smaller inputs. All 16,016 boxes pass this alternative calculation. This cross-check is independent of the reserve arithmetic only.

## Corrections from the working drafts

In [triples §2](triples.md) the Fourier identity for the separated sum uses $\mathrm i$, since each output integrates $e^{-nt}$ to $1/n$. The factor $1/(2j)$ belongs to the integrated squared norm. Both signs combined give a cost at most $\rho_g\sum R^*_{|m|}\beta_m$. The older, looser bound with $2\rho_g$ in (T10) and the allowance (R2) remain sufficient. In [contact4 §6](contact4.md) the pre-aggregation roundings and the two normalized moments have been counted separately. Neither change requires a smaller error budget or an altered numerical witness.

The analytic identities, approximation of nonsmooth convex sections, limiting arguments, continuous interpolation error, and infinite tails remain part of the mathematical proof. Replaying the programs alone does not establish those implications.
