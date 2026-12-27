# Independent checks for PC-014985

The manuscript proves the criterion analytically for the stated class of autonomous oscillators. The formal checks distinguish the mathematical claims from the implications verified by Lean.

## Reproduction

Use Python 3.8 or newer. Run the following from the release directory.

```
python checks/check_parameters.py
```

The script uses exact rational arithmetic. It constructs the damping polynomials in expanded form and isolates their distinct roots by Sturm variations on open energy intervals. At endpoints, signs come from the first nonzero derivative on the relevant side. The script independently evaluates the signs and compares the branches with the claimed parameter windows. The hypotheses on the physical flow and the branch theorem are analytic inputs. These finite tests do not establish results between parameters.

For the Lean checks, use Lean 4.35.0 with the matching Mathlib build. From a Mathlib-enabled environment, with its library search path active, run

```
lean formal/Hidden.lean
lean formal/CompactBand.lean
```

Each file prints its theorem dependencies with `#print axioms`. The standard foundations reported are `propext`, `Classical.choice` and `Quot.sound`.

## Verification boundaries

- `Hidden.dissipation` and `Hidden.equilibria` check the polynomial identity from the vector field and the force equation. `Hidden.signs` gives the quadratic sign table for all real energies and positive root half-width.
- `Hidden.local_bound` and `Hidden.hidden_iff` check the neighborhood condition in squared Euclidean distance for an arbitrary basin predicate meeting the two inclusions of equation (5). The reverse direction uses points on the vertical line through the saddle, including equality at the saddle barrier.
- `Hidden.window` checks the two-distinct-root comparison for arbitrary real parameter, including the two boundary cases. `Hidden.hidden_range` gives the parameter equivalence for the upper cycle from equation (5) when the two roots are distinct.
- `Hidden.compact_band` proves uniform eventual entry into each open neighborhood of the zero set of a continuous energy gap on a compact band. It takes a continuous one-step map, trajectories staying in the band, nonincreasing gap and strict one-step decrease at positive gap. In Lemma 2 take the band from the initial oval to its destination and use the forward or reversed motion as appropriate. On this compact band the gap is the signed difference of energies in the direction giving a nonnegative value. The analytic proof supplies the hypotheses.

The formal files do not prove ODE existence, compactness of the particular subannuli, the global reduction from arbitrary attracting sets, the return-map formula or the full classification for the quartic example.

## Boundary challenges

A sign change at the upper root alone does not decide hiddenness. The lower root must produce an oval on the same branch. The figure-eight level is invariant at equality but accumulates at the saddle. At the fold the one-sided basin has positive area while points on the other side fail to approach. Counting only transitive attracting sets would leave disconnected unions untreated, so the proof propagates membership of the basin across whole bands by the backward dynamics. The separate repeated-root test checks that a regular zero of even multiplicity can block access without repelling from both sides.

## Provenance

The problem is PC-014985 in the OpenRSI Physics Commons founding catalog. The cited literature concerns localization, folds and the canonical-dissipative energy law. Codex assisted with the mathematical arguments, exposition and code. The checks are reproducible computational evidence and do not constitute independent human review.
