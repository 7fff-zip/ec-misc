# /// script
# requires-python = ">=3.10"
# dependencies = ["gmpy2>=2.2"]
# ///
"""Rebuild the rank-21 surface of j-degree 792 from the regular-subset parametrization 792.

Run uv run rank21_degree792.py or python3 rank21_degree792.py with gmpy2 installed.
Use --output DIR for the destination or --check for an in-memory run.

1. Construct the sextuple and its symmetric cubic.
2. Recover the integral Weierstrass coefficients and original sections.
3. Check all polynomial identities and certify independence on a smooth fibre.

The construction uses exact integer arithmetic. A large evaluation encodes
polynomial coefficients as balanced digits. The identity test uses a separate
radix with a proven bound. No external data or project modules are needed.
The separate upper-bound and saturation proofs are in the research package.
"""

import argparse
import hashlib
import json
import os
import time
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path

from gmpy2 import invert, isqrt, mpq, mpz, pack, unpack


# Scale = constant times f(T)^2 / (T^2+1)^power, with f in ascending order.
# Normalization gives (degree, leading coefficient) of each projective Z.
# Signed indices start at one. Repeated indices mean repeated addition.
# Residual rows select the original sections from the direct formulas.
RECIPE = {
    "model": '792',
    "rank": 21,
    "stem": 'rank21_degree792',
    "indices": None,
    "scale": (96, 3, (
        0, -15, 0, 351, 0, 1064, 0, 21112, 0, 35436, 0, -596492, 0, 2440696, 0, -5826520, 0,
        7898486, 0, -7898486, 0, 5826520, 0, -2440696, 0, 596492, 0, -35436, 0, -21112, 0,
        -1064, 0, -351, 0, 15,
    )),
    "residual": [
        (17, 17, 1, 11), (18, 18, -1, -7), (19, 19, 1, 2), (20, 20, 1), (21, 21, -1),
    ],
    "normalization": [
        (6, 1), (6, 4), (8, 1), (14, 4), (8, 1),
        (6, 4), (14, 12), (8, 3), (13, 8), (24, 9),
        (6, 4), (24, 3), (14, 12), (5, 8), (8, 3),
        (13, 16), (98, 729), (98, 729), (98, 729), (106, 729),
        (106, 66339),
    ],
    "commentary": (
        'Rank at least 21 over Q(T). The j-map has degree 792. See scripts/variants.py for '
         'the sextuple and scripts/construct.py for the section formulas. Specialize at T = 4 '
         'and use auxiliary prime 5. The first prime excludes rational 5-torsion. Subsequent '
         'primes certify independence.'
    ),
    "digest": 'e414217de60044cae647c18df6967d1bcce3ed0263175f41dcf155315d147c5d',
}


# Rational functions and symmetric cubic

def root(x):
    """Use the positive square root at a large positive parameter."""
    x = mpq(x)
    y = mpq(isqrt(x.numerator), isqrt(x.denominator))
    if y * y != x:
        raise ArithmeticError("expected a rational square")
    return y


def rank21_tuple(t):
    v = (t * t + 1) ** 2 / (t**4 - 6 * t * t + 1)
    k = v * (2 * v * v - 1)
    u = (1 + k) / (1 - k)
    s = (v * v - 1) * (u * u - 1) / u
    a, b = root(1 + u / (s - 1)), root(1 - 1 / (u * (s + 1)))
    w = root(s * s + 2 + (s - 1) * u - (s + 1) / u)
    r = (b / a + a / b - a * b) / 2
    S = s * a * b + b / a - a / b
    x, y = (1 + s) * b / a, (s - 1) * a / b
    return [
        x,
        2 * S + (4 * r * r - 2) * x - y,
        2 * S + (4 * r * r - 2) * y - x,
        y,
        (S + w) / 2,
        (S - w) / 2,
    ]


def symmetric_cubic(D):
    # The e_i are the coefficients of the product of (1 + d_i Z).
    e = [mpq(1)]
    for d in D:
        e = [v + d * w for v, w in zip(e + [0], [0] + e)]
    _, e1, e2, e3, e4, e5, e6 = e
    S = e1 / 2
    z = (e2 - S * S) / 2
    J, V = e3 - 2 * S * z, e4 - z * z
    W, k = e5 + J, S * S - 4 * (1 + z)
    # C(x)=(S*x+l)^2+(x-k)*(x^2+m*x+n).
    l = S * V - 2 * (1 + z) * J - 2 * W
    m, n = 2 * V + 4 * e6, V * V - 4 * J * W
    a, b, c = S * S + m - k, 2 * S * l + n - k * m, l * l - k * n
    return (S, z, J, V, W, e6, k), (a, b, c)


def regular_x(params, D, omitted, R=None):
    S, z, J, V, W, e6, k = params
    a = D[omitted[0]]
    if len(omitted) == 1:
        p, R, w = a, mpq(1), a + e6 / a
    else:
        b = D[omitted[1]]
        p = a + b
        if R is None:
            R = root(1 + a * b)
        w = p + (p + R * (a - b)) * (p * p - 2 * S * p + 4 * (1 + z)) / (p * p - 4 * R * R)
    m, b = 2 * R - p, 2 * (S * R - 1 - z - R * R)
    return (R * R * J + W - w * b / 2 + m * (w * w / 4 - e6)) / R - V


def x_value(index, state):
    D, params, extra, L, shift = state
    S, z, J, V, W, e6, k = params
    if index == 0:
        x = k
    elif index <= 15:
        a, b = list(combinations(D, 2))[index - 1]
        x = ((a + b) ** 2 - S * (a + b) - a * b + z) ** 2 / (1 + a * b)
    else:
        x = regular_x(params, D, [(2, 3), (1, 2), (0, 1), (5,), (4,)][index - 16])
    return L * L * (x + shift)


def setup(t, recipe):
    t = mpq(t)
    extra = None
    D = rank21_tuple(t)
    if len(set(D)) != 6 or not all(D):
        raise ArithmeticError("degenerate sextuple")
    params, (a, b, c) = symmetric_cubic(D)
    # L is the scale taking the monic cubic to the chosen integral short model.
    factor, power, coeffs = recipe["scale"]
    f = mpz(0)
    for v in reversed(coeffs):
        f = f * t.numerator + v
    L = factor * f * f / (t * t + 1) ** power
    shift = a / 3
    A = L**4 * (b - 3 * shift * shift)
    B = L**6 * (c - b * shift + 2 * shift**3)
    if A.denominator != 1 or B.denominator != 1:
        raise ArithmeticError("nonintegral coefficients")
    return A.numerator, B.numerator, (D, params, extra, L, shift)


# Exact polynomial recovery

def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def width(model):
    return {
        "288": 256,
        "312": 256,
        "504": 256,
        "504b": 256,
        "792": 512,
        "1344": 1024,
        "2048": 1024,
        "2496": 1280,
        "3072": 1536,
    }[model]


def split(x, bits):
    """Balanced radix 2**bits, coefficients in increasing order."""
    sign = -1 if x < 0 else 1
    half = 1 << (bits - 1)
    carry = 0
    values = []
    for z in unpack(abs(mpz(x)), bits):
        y = int(z) + carry
        carry = int(y >= half)
        values.append(sign * (y - carry * 2 * half))
    if carry:
        values.append(sign)
    return values or [0]


def pack_signed(a, bits):
    return pack([v if v > 0 else 0 for v in a], bits) - pack([-v if v < 0 else 0 for v in a], bits)


def poly(f):
    terms = [str(c) + (f"*T^{i}" if i else "") for i, c in enumerate(f) if c]
    return "+".join(terms).replace("+-", "-") or "0"


def coordinates(point):
    x, y, z = point
    if z == [1]:
        return [poly(x), poly(y)]
    return [f"({poly(f)})/({poly(z)})^{j}" for j, f in ((2, x), (3, y))]


def identity(A, B, X, Y, Z):
    """Check Y²=X³+A X Z⁴+B Z⁶ over Z[T] by one injective evaluation.

    The l1 norm bounds every coefficient, including that of the difference.
    The chosen radix exceeds twice that bound, so cancellation across digits
    cannot turn a nonzero polynomial into zero.
    """
    a, b, x, y, z = (sum(map(abs, f)) for f in (A, B, X, Y, Z))
    bits = 1 + (y * y + x**3 + a * x * z**4 + b * z**6).bit_length()
    a, b, x, y, z = (pack_signed(f, bits) for f in (A, B, X, Y, Z))
    require(y * y == x**3 + a * x * z**4 + b * z**6, "false section equation")


def ordinate(A, B, x):
    z = isqrt(x.denominator)
    u = x.numerator
    require(z * z == x.denominator, "x denominator is not a square")
    rhs = u**3 + A * u * z**4 + B * z**6
    v = isqrt(rhs)
    require(v * v == rhs, "y is not rational")
    return mpq(v, z**3)


def add_exact(A, U, V):
    x, y = U
    u, v = V
    slope = (y - v) / (x - u) if x != u else (3 * x * x + A) / (2 * y)
    z = slope * slope - x - u
    return z, slope * (x - z) - y


def original(job):
    """Recover one section. The stored sign convention is positive at +infinity."""
    i, A, B, state, word, normal, bits = job

    def direct(j):
        x = x_value(abs(j) - 1, state)
        y = ordinate(A, B, x)
        return x, y if j > 0 else -y

    if not word:
        x = x_value(i, state)
    else:
        point = direct(word[0])
        for j in word[1:]:
            point = add_exact(A, point, direct(j))
        x = point[0]
    # Specializing can create new common integer factors. Restore the
    # primitive polynomial denominator Z from its degree and leading term.
    degree, leading = normal
    z = isqrt(x.denominator)
    require(z * z == x.denominator, "invalid denominator")
    factor = ((mpz(leading) << (bits * degree)) + z // 2) // z
    require(factor > 0, "failed to normalize Z")
    Z = z * factor
    X = x.numerator * factor**2
    rhs = X**3 + A * X * Z**4 + B * Z**6
    Y = isqrt(rhs)
    require(Y * Y == rhs, "invalid y-coordinate")
    xyz = tuple(split(c, bits) for c in (X, Y, Z))
    require((len(xyz[2]) - 1, xyz[2][-1]) == normal, "denominator degree or leading term")
    identity(split(A, bits), split(B, bits), *xyz)
    return xyz


def original_points(recipe, pool):
    bits = width(recipe["model"])
    A, B, state = setup(mpz(1) << bits, recipe)
    jobs = [
        (
            i,
            A,
            B,
            state,
            recipe["residual"][i - 16] if recipe["residual"] and i >= 16 else (),
            normal,
            bits,
        )
        for i, normal in enumerate(recipe["normalization"])
    ]
    pts = pool.map(original, jobs, chunksize=1)
    return split(A, bits), split(B, bits), pts


# Group operations

def eval_at(f, t, mod=0):
    a = 0
    for v in reversed(f):
        a = a * t + v
        if mod:
            a %= mod
    return a


def prime(n):
    return n >= 2 and all(n % d for d in range(2, int(isqrt(n)) + 1))


def count(a, b, p):
    return 1 + sum(
        1 if not y else 2 if pow(y, (p - 1) // 2, p) == 1 else 0
        for x in range(p)
        for y in [(x**3 + a * x + b) % p]
    )


def add_mod(A, P, Q, m):
    """Affine group law, used only with invertible slope denominators."""
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % m == 0:
        return None
    if P == Q:
        lam = ((3 * x * x + A) % m) * invert(2 * y, m) % m
    else:
        lam = (y - v) * invert(x - u, m) % m
    z = (lam * lam - x - u) % m
    return z, (lam * (x - z) - y) % m


def times_mod(A, k, P, p):
    ans = None
    while k:
        if k % 2:
            ans = add_mod(A, ans, P, p)
        k //= 2
        if k:
            P = add_mod(A, P, P, p)
    return ans


def specialize_xyz(P, t):
    return [tuple(eval_at(f, t) for f in pt) for pt in P]


# Independence certificates and output

def certify(a, b, pts):
    require(4 * a**3 + 27 * b * b != 0, "singular specialization")
    for x, y, z in pts:
        require(z and y * y == x**3 + a * x * z**4 + b * z**6, "bad specialized point")
    witness = None
    rows = {}
    primes = []
    for p in range(7, 3000):
        if not prime(p) or (4 * (a % p) ** 3 + 27 * (b % p) ** 2) % p == 0:
            continue
        m, r = divmod(count(a % p, b % p, p), 5)
        if r and witness is None:
            witness = p
        if r or m % 5 == 0 or any(z % p == 0 for x, y, z in pts):
            continue
        V = []
        for x, y, z in pts:
            w = pow(z, -1, p)
            V.append(times_mod(a % p, m, (x * w * w % p, y * w**3 % p), p))
        G = next((v for v in V if v is not None), None)
        if G is None:
            continue
        lookup = {times_mod(a % p, j, G, p): j for j in range(5)}
        require(len(lookup) == 5 and times_mod(a % p, 5, G, p) is None, "invalid projection")
        row = [lookup[v] for v in V]
        for j in sorted(rows):
            if row[j]:
                row = [(x - row[j] * y) % 5 for x, y in zip(row, rows[j])]
        if any(row):
            pivot = next(k for k, v in enumerate(row) if v)
            rows[pivot] = [v * pow(row[pivot], -1, 5) % 5 for v in row]
            primes.append(p)
        if len(rows) == len(pts) and witness is not None:
            return [str(v) for v in [witness] + primes]
    raise ArithmeticError("inconclusive independence test")


def model(A, B, pts, t, commentary):
    primes = certify(eval_at(A, t), eval_at(B, t), specialize_xyz(pts, t))
    return dict(
        ainvs=["0", "0", "0", poly(A), poly(B)],
        points=list(map(coordinates, pts)),
        primes=primes,
        commentary=commentary,
    )


# Entry point

def validated(obj, digest):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    got = hashlib.sha256(raw).hexdigest()
    require(got == digest, "result differs from the published data, digest " + got)
    return json.dumps(obj, indent=2, ensure_ascii=False) + "\n"


def reproduce(recipe, jobs=1, original_only=False):
    """Return {filename: file text}. Read no precomputed equation or point file."""
    degree, rank, stem = recipe["model"], recipe["rank"], recipe["stem"]
    t = 2 if rank == 22 else (5 if degree == "288" else 4)
    output = {}
    # A worker receives only data. There is no assumption of shared memory.
    with get_context("spawn").Pool(jobs) as pool:
        A, B, P = original_points(recipe, pool)
        raw = model(A, B, P, t, recipe["commentary"])
        output[stem + ".json"] = validated(raw, recipe["digest"])
        print(f"{stem}   {rank} exact identities. Reduction rank {rank} at T={t}.", flush=True)
    return output


def main(recipe):
    ap = argparse.ArgumentParser(
        description="Rebuild " + recipe["stem"] + " from its rational functions."
    )
    ap.add_argument(
        "--output", type=Path, default=Path("rebuilt"), help="output folder (default rebuilt)"
    )
    ap.add_argument(
        "--jobs", type=int, default=min(22, os.cpu_count() or 1), help="worker processes"
    )
    ap.add_argument(
        "--original-only", action="store_true", help="only construct the original sections"
    )
    ap.add_argument("--check", action="store_true", help="compare in memory without writing")
    args = ap.parse_args()
    if args.jobs < 1:
        ap.error("--jobs must be positive")
    start = time.monotonic()
    files = reproduce(recipe, args.jobs, args.original_only)
    if not args.check:
        args.output.mkdir(parents=True, exist_ok=True)
        for name, text in files.items():
            dest = args.output / name
            if dest.exists() and dest.read_text(encoding="utf-8") != text:
                raise FileExistsError(
                    f"{dest} contains different data. Choose another --output folder."
                )
        for name, text in files.items():
            dest = args.output / name
            if not dest.exists():
                with dest.open("x", encoding="utf-8", newline="\n") as out:
                    out.write(text)
            print(dest)
    print(f"Matched the published JSON data in {time.monotonic() - start:.1f} s.")


if __name__ == "__main__":
    main(RECIPE)
