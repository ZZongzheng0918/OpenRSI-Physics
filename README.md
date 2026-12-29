# PC-006841 · Can elastic zone energies predict grain-boundary sliding?

**Research draft for review** · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006841/) · [Catalog entry](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/342.json)

A two-face calculation gives the elastic self-energy and pair interaction for prescribed spheroidal rearrangements in a bonded layer between anisotropic grains. For the specified aluminium example a purely elastic activation barrier predicts sliding much faster than a published atomistic fit. A variational bound proves the mismatch independently of the numerical integration. The conclusion tests the chosen closure and its independent inputs. It is not a general statement about all models of boundary sliding.

## Results

- Equations (2)–(9) of the [derivation](proof.md) split the energy into an infinite-medium integral and an interface correction with a six-dimensional solve per planar wavevector. The bulk shear and volume coefficients are 0.445599435 and 8/9.
- For a 25.24° tilt geometry, the central barrier is about 0.257 eV. The joint barrier for two aligned events separated by three radii perpendicular to shear is about 0.510 eV.
- At 750 K and 130 MPa the predicted speeds for individual and paired events are about 6.97 × 10¹⁰ and 4.16 × 10⁹ Å/s. The [published atomistic fit, Eq. (4)](https://sharma.me.uh.edu/wp-content/uploads/2015/09/afif-grainboundary-sliding.pdf#page=5) gives 181 Å/s. The fit is compared directly. No rates were fitted in this work.
- With all nominal film and kinetic inputs fixed, the upper bound on the elastic barrier excludes matching the fit across the entire interval of positive stresses up to 200 MPa. Even allowing arbitrary radii and mixtures of group sizes 1 to 13, the assumed population rule and activation law fail a joint shape and amplitude test.

## Reproduction

Run from this directory in Python with NumPy and SciPy installed. The [recorded run](check_output.txt) used Python 3.7.3, NumPy 1.16.2 and SciPy 1.2.1. The calculations are offline.

~~~sh
python -I -B verify.py
~~~

[verify.py](verify.py) checks exact inequalities using rational arithmetic, solves independent boundary-value tests, reproduces the two bulk coefficients, refines both angular and radial quadratures, and prints the interaction and rate comparisons. The terminal line is PASS. Roundoff-level differences depend on the linear algebra libraries. Sections 5–8 of [proof.md](proof.md) explain assumptions, model inputs and limitations. See the [research log](log.md) for the selection and development record.

The catalog specifies expert review. No official automated verdict, external verification, new atomistic simulation or rate measurement is claimed.
