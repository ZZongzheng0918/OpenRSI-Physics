"""Independent tests of the 8- and 12-torus proof data.

Run python -I -B cross.py with NumPy and python-flint, from any directory.
No path, orbit, Laurent-expansion or Gram functions of the verifier are used.
Each test field is checked numerically and exactly modulo 65521.
"""

import os
from pathlib import Path
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from math import comb
import json
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import scalar

if not __debug__:
    raise RuntimeError("Assertions required")

# The test fields use N-th roots of unity. Reduce a primitive root to g.
P = 65521
N = P - 1
assert all(P % n for n in range(2, 257))
g = next(h for h in range(2, P)
         if all(pow(h, N//f, P) != 1 for f in (2, 3, 5, 7, 13)))
ZM = np.array([pow(g, j, P) for j in range(N)], dtype=float)
ZF = np.exp(2j*np.pi*np.arange(N)/N)
assert 4*8*144*P**2 < 2**53 and 311**2*P**2 < 2**53


def scaled(x, modular):
    if not modular:
        return float(x)
    x = F(x)
    return (x.numerator * pow(x.denominator, -1, P)) % P


def reduce(x, modular):
    if modular and isinstance(x, np.ndarray):
        return (x.astype(np.int64) % P).astype(float)
    return x % P if modular else x


def target(L):
    """Rebuild nonconstant coefficients in units of 1e-6 from the lemmas."""
    out = Counter()
    if L == 8:
        out[3, 0] = F(26415, 24)
        out[2, 0] = -6*out[3, 0]
        rows = [["44.30", "94.04", "-183.45", "101.22"]]
    else:
        # Apply the scalar checker's closed-form interpolation directly
        # to the polynomial z=12+w. No Hermite linear system is solved.
        z = scalar.arb_poly([12, 1])
        H, C, B = scalar.make(z)
        for i, f in [(0, C*z-H), (2, -C), (3, -B)]:
            for j, a in enumerate(f.coeffs()):
                if (i, j) == (0, 0):
                    continue
                x = a * 10**28
                n = int((x + scalar.R(".5")).floor().unique_fmpz())
                assert abs(x-n) < 1
                out[i, j] = F(n, 10**22)
        rows = [["32.845", "86.92", "-125.49", "72.73", "-18.13"],
                ["-45.41", "-30.78", "31.34"], ["34.68"]]
    keys = sorted(out) if L == 12 else []
    # Expand square by two independent passes of q^2-12[-w].
    residual = {(2, 0): 1, (0, 0): -12}
    if L == 12:
        residual[0, 1] = -1
    for j, row in enumerate(rows):
        for i, z in enumerate(row):
            for k in range(i+1):
                h = F(z)*comb(i, k)*(-4)**(i-k)/(8**i*4**j)
                for (x, y), v in residual.items():
                    for (r, s), w in residual.items():
                        out[k+x+r, j+y+s] -= h*v*w
    out.pop((0, 0), None)
    return out, keys


def matrices(a, L, modular):
    """H and T formed directly from the bond phases, without paths."""
    field = ZM if modular else ZF
    V = L**2
    mats = []
    for steps in (1, 4):
        H = np.zeros((V, V), dtype=field.dtype)
        for y, x, d in product(range(L), range(L), range(2)):
            start = x + L*y
            angle = 0
            for _ in range(steps):
                angle += a[2*(x + L*y) + d]
                x, y = (x+1-d) % L, (y+d) % L
            end = x + L*y
            H[start, end] += field[angle % N]
            H[end, start] += field[-angle % N]
        mats.append(reduce(H, modular))
    return mats


def moments(a, L, modular, keys):
    field = ZM if modular else ZF
    H, T = matrices(a, L, modular)
    I = np.eye(L*L, dtype=field.dtype)
    K = reduce(H@H - 4*I, modular)

    def powers(A, n):
        v = [I]
        for _ in range(n):
            v.append(reduce(A @ v[-1], modular))
        return v

    U, V = powers(K, 8), powers(T, 4)
    norm = scaled(F(1, L*L), modular)
    out = {}
    for i, j in keys:
        x = np.sum(U[i] * V[j].T)
        out[i, j] = (int(x)*norm) % P if modular else x.real*norm
    return out


def legs(m):
    """Signed one-based edges with repetitions, decoded by balanced division."""
    k, out = 1, []
    while m:
        r = (m+32) % 64 - 32
        out.extend([k if r > 0 else -k]*abs(r))
        m = (m-r)//64
        k += 1
    return out


def paths(L, extra):
    """Enumerate every one of the 4^m walks and compress equal currents."""
    edges = defaultdict(list)
    for x, y, d in product(range(L), range(L), range(2)):
        u = x + L*y
        v = (x+1-d) % L + L*((y+d) % L)
        k = 64**(2*u+d)
        edges[u].append((v, k))
        edges[v].append((u, -k))
    labels = defaultdict(set)
    for word in product(range(4), repeat=7 if L == 8 else 8):
        u, m = 0, 0
        for k in word:
            u, j = edges[u][k]
            m += j
        if u//L <= u % L <= L//2:
            labels[u].add(m)
    assert all(len(row) > 2 for row in labels.values())
    blocks = [sorted(labels[u]) for u in sorted(labels)]
    blocks.extend([int(x) for x in row] for row in extra)
    return [[legs(a) for a in row] for row in blocks]


def transforms(a, L):
    """All 8 L^2 pullbacks as signed edge exponents, with inverse indexing."""
    X, Y = np.arange(L*L) % L, np.arange(L*L)//L
    fields = []
    for swap, u, v in product((0, 1), (-1, 1), (-1, 1)):
        i, j = (Y, X) if swap else (X, Y)
        x, y = (X[:, None] + i*u) % L, (Y[:, None] + j*v) % L
        h = u*a[2*((x - (u < 0)) % L + L*y)]
        k = v*a[2*(x + L*((y - (v < 0)) % L)) + 1]
        fields.append(np.stack((k, h) if swap else (h, k), axis=-1)
                      .reshape(L*L, 2*L*L))
    A = np.concatenate(fields).T
    return np.vstack([np.zeros(8*L*L, dtype=int), A, -A[::-1]])


def reference(L):
    x, y = np.arange(L*L) % L, np.arange(L*L)//L
    h, k = 0*x, x * (N//4)
    if L == 8:
        h += (x == L-1) * (N//2)
        k += (y == L-1) * (N//2)
    return np.stack((h, k), axis=1).ravel() % N


def assemble(L, data):
    ref = reference(L)
    a = np.r_[0, ref, -ref[::-1]]
    blocks = []
    raw = paths(L, data["extra"])
    for paths0, lower in zip(raw, data["blocks"], strict=True):
        refs, left, right, sign = {}, [], [], []
        for i, row in enumerate(paths0):
            angle = sum(a[j] for j in row) % N
            assert angle % (N//4) == 0
            p = angle % (N//2)
            if p not in refs:
                refs[p] = (i, angle)
            else:
                j, base = refs[p]
                left.append(i)
                right.append(j)
                sign.append(-1 if angle == base else 1)
        n = len(left)
        assert len(lower) == n and n <= 311
        cur = np.zeros((len(paths0), 9), dtype=np.int32)
        for j, row in enumerate(paths0):
            cur[j, :len(row)] = row
        grams = []
        for mod in (False, True):
            M = np.zeros((n, n))
            for j, row in enumerate(lower):
                M[j, :j+1] = [v % P for v in row] if mod else row
            grams.append(M+np.tril(M, -1).T)
        blocks.append((cur, left, right, np.array(sign)[:, None], grams))
    return blocks


def evaluate(a, L, data, blocks):
    A = transforms(a, L)
    values, matrices = [0., 0], [[], []]
    for cur, left, right, sign, grams in blocks:
        ex = sum(A[z] for z in cur.T) % N
        for m, group in enumerate([ZF, ZM]):
            x = group[ex[left]] + sign*group[ex[right]]
            if m:
                dual = group[-ex[left]] + sign*group[-ex[right]]
            else:
                dual = x.conj()
            G = reduce((x @ dual.T).real, m)
            matrices[m].append(G)
            h = np.sum(grams[m]*G)
            values[m] += int(h) % P if m else h
    out = []
    for m in (0, 1):
        val = values[m]
        if m:
            val = int(val) % P
        val *= scaled(F(1, 8*L*L*data["denominator"]), m)
        checks = {}
        for key, den, terms in data["directions"]:
            x = 0
            for k, i, j, num in terms:
                G = matrices[m][k]
                t = G[i, j] if i == j else G[i, j]+G[j, i]
                x += num*(int(t) if m else t)
            checks[tuple(key)] = reduce(x*scaled(F(1, 8*L*L*den), m), m)
        out.append((reduce(val, m), checks))
    return out


def check(L):
    data = json.loads((HERE.parent / "sos18" / f"side{L}.json").read_text())
    blocks = assemble(L, data)
    coeff, keys = target(L)
    assert keys == [tuple(x[0]) for x in data["directions"]]
    ref = reference(L)
    base = [moments(ref, L, m, coeff) for m in (0, 1)]
    rng = np.random.default_rng(91370+L)
    twist = ref.copy()
    twist[0::2] += N//(2*L)
    twist[1::2] += N//(3*L)
    trials = [("reference", ref), ("twists", twist), ("zero", ref*0)]
    for j in range(2):
        trials.append((f"random{j+1}", rng.integers(0, N, size=ref.shape)))
    for name, a in trials:
        sums = evaluate(a, L, data, blocks)
        for m in (0, 1):
            actual, checks = sums[m]
            M = moments(a, L, m, coeff)
            delta = {p: reduce(M[p]-base[m][p], m) for p in coeff}
            expected = reduce(sum(scaled(c, m)*delta[p] for p, c in coeff.items()), m)
            direction = max((abs(delta[p]-checks[p]) for p in keys), default=0)
            if m:
                assert actual == expected and direction == 0
                print("modular", actual, "directions", len(keys), "PASS", flush=True)
            else:
                error = abs(actual-expected)
                assert error < 1e-6 and direction < 1e-7
                print(f"L={L} {name} direct {expected:.8f} Gram {actual:.8f} "
                      f"errors {error:.2e} {direction:.2e}", end=" ", flush=True)


if __name__ == "__main__":
    for side in (8, 12):
        check(side)
