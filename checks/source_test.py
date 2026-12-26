"""Fourier checks for PC-4750. Requires Python 3 and NumPy only.

Run with python -I -B checks/source_test.py. With --record, also save
records/source_test.txt relative to this script's parent directory.

Fourier modes have the convention exp(i(k.x-omega*t)). We use the
displacement xi = particle position minus cell center. For a uniformly
moving point charge, the moments at k therefore carry the factors
E[xi^alpha exp(i k.xi)]. The exact space-time source is analytic, and
the retarded propagator has no pole on any tested mode. A uniform box
and its two normalized halves are integrated independently. The halves
diagnose the cubic term that cancels in the centered average.

These are fixed-mode consistency tests, not a trajectory solver or
evidence for a uniform estimate at arbitrarily high frequencies.
"""

from pathlib import Path
import argparse
import numpy as np


K = np.array([2., -3., 1.])
L = np.array([1., 2., -2.])
RADII = np.array([1., .75, 1.25])
CHARGE = np.array([1., -.7, .45])
START = np.array([[.2, -.1, .34], [-.3, .8, .1], [.5, .25, -.2]])
VELOCITY = np.array([[.3, .17, -.15], [-.14, .23, .21], [.17, -.04, .32]])
TIME = .71


def check(cond, label):
    if not cond:
        raise ArithmeticError(label)


def length(x):
    return np.linalg.norm(np.asarray(x).ravel())


def quadrature(h, side, order=14):
    """Normalized cubature on a rectangle, with optional first-axis split."""
    z, w = np.polynomial.legendre.leggauss(order)
    x = z if side == 0 else (z + side) / 2
    pts = np.stack(np.meshgrid(x, z, z, indexing="ij"), -1).reshape(-1, 3)
    weights = np.einsum("a,b,c->abc", w, w, w).ravel() / 8
    return h * RADII * pts, weights


def moments(xi, weight, k):
    a = weight * np.exp(1j * (xi @ k))
    return a.sum(), a @ xi, xi.T @ (a[:, None] * xi)


def exact_box(h, side, k):
    """Analytic zeroth moment, independent of the quadrature."""
    b = h * RADII * k
    if side:
        b[0] *= .5
    return np.exp(1j * side * b[0]) * np.sinc(b / np.pi).prod()


def transfer(k, moments_k, sign=-1, second=.5):
    m0, m1, m2 = moments_k
    return m0 + sign * 1j * (k @ m1) - second * (k @ m2 @ k)


def retarded(k, omega, rho, current):
    """Lorenz gauge, c = epsilon_0 = 1. Check every mode separately."""
    den = k @ k - omega**2
    check(np.min(den) > 0, "on-shell frequency")
    phi, A = rho / den, current / den[:, None]
    E = 1j * (omega[:, None] * A - phi[:, None] * k)
    B = 1j * np.cross(k, A)
    residual = max(
        length(current @ k - omega * rho),
        length(A @ k - omega * phi),
        length(1j * (E @ k) - rho),
        length(B @ k),
        length(np.cross(k, E) - omega[:, None] * B),
        length(1j * (np.cross(k, B) + omega[:, None] * E) - current),
    )
    check(residual < 2e-12, "Maxwell or continuity identity")
    return E, B, residual


def measure(h, side):
    xi, weight = quadrature(h, side)
    m = moments(xi, weight, K)
    check(abs(m[0] - exact_box(h, side, K)) < 2e-13, "top-hat transform")
    factor = transfer(K, m)
    s = xi @ K
    bound = weight @ (abs(s)**3) / 6
    check(abs(factor - 1) <= bound + 1e-13, "third-order remainder")
    check(length(m[1]) > 1e-10, "dipole is identically zero")

    # Point-source Fourier data at a common time. The frequency of each
    # trajectory is kept distinct when applying the retarded multiplier.
    x = START + TIME * VELOCITY
    rho = CHARGE * np.exp(-1j * (x @ K))
    j = rho[:, None] * VELOCITY
    omega = VELOCITY @ K
    E, B, e0 = retarded(K, omega, rho, j)
    # Reconstruct charge and all current components separately, retaining
    # the full tensor contraction and its off-diagonal entries.
    def reconstruct(src):
        z0, z1, z2 = [np.multiply.outer(src, a) for a in m]
        return (z0 - 1j * np.einsum("...a,a->...", z1, K)
                - .5 * np.einsum("...ab,a,b->...", z2, K, K))

    rq, jq = reconstruct(rho), reconstruct(j)
    E2, B2, e1 = retarded(K, omega, rq, jq)
    check(length(jq - factor * j) < 1e-13, "current tensor contraction")
    check(length(rq - factor * rho) < 1e-13, "charge tensor contraction")
    mismatch = length(jq @ K - omega * (m[0] * rho))

    # An independent test charge receives fields at wavevector K.
    # Taking its force density at L shifts its source argument to L-K.
    v = np.array([-.31, .11, .19])
    y = np.array([.33, -.21, -.09]) + TIME * v
    phase = np.exp(-1j * (L - K) @ y)
    exact = phase * (E + np.cross(v, B)).sum(axis=0) * exact_box(h, side, L)
    mk = moments(xi, weight, L - K)
    pickup = transfer(K, mk, sign=1)
    check(abs(pickup - exact_box(h, side, L)) <= bound + 1e-13, "field Taylor")
    # On the same half-box even the nonzero cubic source error cancels the
    # opposite cubic error in the force pickup. Testing pickup separately
    # diagnoses this cancellation. It is not assumed for arbitrary filters.
    approx = phase * (E2 + np.cross(v, B2)).sum(axis=0) * pickup
    field = np.concatenate([E.sum(axis=0), B.sum(axis=0)])
    field2 = np.concatenate([E2.sum(axis=0), B2.sum(axis=0)])
    check(length(exact) > .01 and length(field) > .01, "accidental zero data")
    errors = [
        abs((rq-rho).sum()) / abs(rho.sum()),
        length((jq-j).sum(axis=0)) / length(j.sum(axis=0)),
        length(field2-field) / length(field),
        abs(pickup - exact_box(h, side, L)) / abs(exact_box(h, side, L)),
        length(approx-exact) / length(exact),
        abs(transfer(K, m, sign=1) - 1),
        abs(transfer(K, m, second=1) - 1),
        mismatch,
    ]
    return factor, np.array(errors), length(m[1]), max(e0, e1)


def run():
    check(np.max(np.linalg.norm(VELOCITY, axis=1)) < 1, "superluminal speed")
    lines = [
        "PC-4750 | centered box and positive first-coordinate half-box",
        "rho, j, EB, pickup and force are relative errors of Fourier data.",
        "sign and fullQQ are absolute errors of two intentionally wrong transfers.",
        "mixed is the continuity defect when only j uses source reconstruction.",
    ]
    steps = 2. ** -np.arange(3, 9)
    rows = []
    defects, symmetry = [], []
    for h in steps:
        full, plus, minus = (measure(h, a) for a in (0, 1, -1))
        defects.extend([b[3] for b in (full, plus, minus)])
        symmetry.append(abs(full[0] - (plus[0]+minus[0])/2))
        rows.append((full, plus))
    for index, label, order in [(0, "centered", 4.), (1, "half", 3.)]:
        lines.append(label + " | h rho j EB pickup force sign fullQQ mixed |dipole|")
        errors = []
        for h, data in zip(steps, rows):
            _, e, dipole, _ = data[index]
            lines.append(" ".join(f"{v:.7e}" for v in [h, *e, dipole]))
            errors.append(e)
        rates = np.log2(errors[-2]/errors[-1])
        lines.append("last rates " + " ".join(f"{v:.5f}" for v in rates))
        check(np.max(abs(rates[:4] - order)) < .05, label + " observed orders " + str(rates))
        check(abs(rates[4] - 4) < .05, label + " force order " + str(rates))
        # The wrong sign and unequal current/charge orders expose first
        # moments on a half-box. The missing factorial always alters order two.
        expected = np.array([order-2, 2., order-2])
        check(np.max(abs(rates[5:] - expected)) < .06, label + " negative controls " + str(rates))
    check(max(symmetry) < 1e-12, "independent half-box assembly")
    lines += [
        f"maximum centered-minus-assembled transfer {max(symmetry):.3e}",
        f"maximum Maxwell/continuity defect {max(defects):.3e}",
        "PASS",
    ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = run()
    print(result, end="")
    if args.record:
        target = Path(__file__).resolve().parents[1] / "records" / "source_test.txt"
        target.parent.mkdir(exist_ok=True)
        target.write_text(result, encoding="utf-8", newline="\n")
