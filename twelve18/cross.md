# Independent matrix and path checks at sides 8 and 12

Run **python -I -B cross.py** with NumPy and python-flint. The [test](cross.py) reads the two proof files [side8.json](../sos18/side8.json) and [side12.json](../sos18/side12.json). It uses the closed formulas of [scalar.py](scalar.py) for the interpolation at side 12. It imports no orbit, moment, rounding, or Gram functions from the main verifier. The [record](cross.txt) covers ten fields. This is a diagnostic independent of the all-field proof.

## Two evaluations

One evaluation uses the magnetic hopping matrix and the four straight shifts, accumulated entry by entry. The shifts at side eight add even when the two opposite displacements reach the same vertex. Direct matrix powers give $\tau(K^iT^j)$, and the test subtracts the same moment at the uniform reference. At side twelve it forms the rounded central polynomial by substituting $z=12+w$ in the interpolants in [the majorant](lemma.md). It expands the residual by two multiplications. The test separately compares each of the twelve rational correction directions.

The other evaluation enumerates all $4^7$ or $4^8$ nearest-neighbor words at the relevant size, collects identical edge currents at each endpoint, and appends the additional currents from the data file. It rebuilds each difference of path monomials by comparing the phases at the uniform reference. For each field, the program evaluates these differences on every translation and each of the eight signed coordinate permutations. It averages the resulting quadratic forms directly over all $8L^2$ transformations. There is no sorting into orbits in this calculation.

## Real fields and exact modular comparisons

The reference field uses upward hopping $i^x$ and no horizontal phase, with both seams negated at side eight. The other cases are a change by cycle angles $\pi,\ 2\pi/3$, the zero field, and two independently drawn nonuniform fields. All bond values are roots of unity of order dividing $N=65520$.

Each computation runs with ordinary complex matrices and again modulo the prime $p=65521$. In the latter evaluation, the primitive root $\exp(2\pi i/N)$ maps to an element of multiplicative order $N$ modulo $p$, verified using all prime factors of $N$. Inversion replaces complex conjugation. The denominators of all coefficients have inverses modulo $p$. Thus a disagreement after reduction would disprove the claimed identity. Agreement is specific to these evaluations.

In the modular calculation, the dense products use binary64 on integers. All summands and partial sums are exactly representable. Matrix products at most $144$ across, group averages at most $1152$ across and traces over at most $144^2$ entries use factors bounded by $2p$. The bound accounts for sums as well as differences of two representatives. Products with a reduced Gram matrix sum at most $311^2$ terms of size less than $p^2$. Both $4\cdot144^2 p^2$ and $311^2 p^2$ are below $2^{53}$. Reductions take place between products. Larger scalar integers use Python integer arithmetic.
