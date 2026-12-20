# /// script
# requires-python = ">=3.10"
# dependencies = ["gmpy2>=2.2"]
# ///
"""Rebuild the rank-22 surface of j-degree 3072 from the pair (2M, 6M).

Run uv run rank22_degree3072.py or python3 rank22_degree3072.py with gmpy2 installed.
Use --output DIR for the destination or --check for an in-memory run.

1. Construct the sextuple and its symmetric cubic.
2. Recover the integral Weierstrass coefficients and original sections.
3. Check all polynomial identities and certify independence on a smooth fibre.
4. Recover the polynomial basis and check its relations on that fibre.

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
from fractions import Fraction
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path

from gmpy2 import invert, isqrt, mpq, mpz, pack, unpack


# Scale = constant times f(T)^2 / (T^2+1)^power, with f in ascending order.
# Normalization gives (degree, leading coefficient) of each projective Z.
# Signed indices start at one. Repeated indices mean repeated addition.
# Residual rows select the original sections from the direct formulas.
# Each (d, word) gives d times one generator as a sum of original points.
RECIPE = {
    "model": '3072',
    "rank": 22,
    "stem": 'rank22_degree3072',
    "indices": (1, 3),
    "scale": (1536, 0, (
        0, -7, -280, -2835, 35664, 1720965, 34460728, 411165793, 2286530464, -9578399167,
        -285899953272, -2407425923131, -9803835800336, -3316456402931, 221867758785496,
        1959853598464505, 14237570801714496, 89575147956160145, 361500140751323496,
        221492218291436101, -6690452866718187760, -37216631583025390083, -51613845013548673224,
        311098946921926543065, 1489967330012106501600, 195954613329182885113,
        -14998462964940893913592, -29954664026788721309379, 92451773707907931119536,
        437312519310961600835621, -46761429177221557556008, -3531062706206436781934575,
        -5287612826862778843166592, 15289249376674085228315405, 53912247355438930295081352,
        -12073312768694085597817263, -291841819997801845561928176, -289966238913570159891349623,
        963934790282117661299252504, 2183111324769067567219855317,
        -1587792859717605247497013088, -9141851035717427506311828939,
        -2151287060012055757004413784, 26429874074194949444914820681,
        23901959539532640695692258352, -55046054523079083286317807119,
        -88730445507470840751457928392, 79508380574223704421929699981,
        219883300189094755925527834304, -61961211731656981209341596235,
        -406211180467362353588912456312, -36063098819577805093732448647,
        573151996397875947129570337744, 203647121660412197507382815953,
        -598354077491780957399929089384, -347324783288490658376161400995,
        384435632255074927161463646688, 333274071138537205051931195645,
        59550862996956986111147857576, -99343397084449108065269865071,
        -598795923681089681865019282704, -258646041507205640007711702567,
        1034878342303175930247917223096, 526477341721246619830048168629,
        -1201384272686022263995809200384, -526477341721246619830048168629,
        1034878342303175930247917223096, 258646041507205640007711702567,
        -598795923681089681865019282704, 99343397084449108065269865071,
        59550862996956986111147857576, -333274071138537205051931195645,
        384435632255074927161463646688, 347324783288490658376161400995,
        -598354077491780957399929089384, -203647121660412197507382815953,
        573151996397875947129570337744, 36063098819577805093732448647,
        -406211180467362353588912456312, 61961211731656981209341596235,
        219883300189094755925527834304, -79508380574223704421929699981,
        -88730445507470840751457928392, 55046054523079083286317807119,
        23901959539532640695692258352, -26429874074194949444914820681,
        -2151287060012055757004413784, 9141851035717427506311828939,
        -1587792859717605247497013088, -2183111324769067567219855317,
        963934790282117661299252504, 289966238913570159891349623, -291841819997801845561928176,
        12073312768694085597817263, 53912247355438930295081352, -15289249376674085228315405,
        -5287612826862778843166592, 3531062706206436781934575, -46761429177221557556008,
        -437312519310961600835621, 92451773707907931119536, 29954664026788721309379,
        -14998462964940893913592, -195954613329182885113, 1489967330012106501600,
        -311098946921926543065, -51613845013548673224, 37216631583025390083,
        -6690452866718187760, -221492218291436101, 361500140751323496, -89575147956160145,
        14237570801714496, -1959853598464505, 221867758785496, 3316456402931, -9803835800336,
        2407425923131, -285899953272, 9578399167, 2286530464, -411165793, 34460728, -1720965,
        35664, 2835, -280, 7,
    )),
    "residual": [],
    "normalization": [
        (0, 1), (112, 8), (56, 4), (64, 17), (56, 8),
        (64, 1), (56, 1), (66, 1), (56, 1), (66, 1),
        (2, 1), (16, 1), (50, 1), (50, 1), (16, 1),
        (2, 1), (64, 3), (64, 1), (0, 1), (0, 1),
        (2, 1), (2, 1),
    ],
    "commentary": (
        'Rank 22 over Q(T). Direct sections with indices (1,3). The j-map has degree 3072. '
         'See notes/more22.md. Specialize at T = 2 and use 5 for the lower bound.'
    ),
    "digest": '66f5fbde87fccefbc09fd92b3f070aa2c842d3a1a727002a3775f72160997fd1',
    "words": [
        (2, (2, -11, -16)),
        (2, (2, -11, 16)),
        (2, (-2, -11, 16)),
        (2, (-1, 2, -19, -20, 21, -22)),
        (2, (-1, 2, -19, -20, -21, 22)),
        (4, (3, -4, 5, 6, 7, 8, -9, 10, -21, -21, 22, 22)),
        (4, (3, 4, 5, -6, 7, -8, -9, -10, -21, -21, 22, 22)),
        (4, (-1, -1, 3, 4, 5, -6, -7, 8, 9, 10, -19, -19, -20, -20)),
        (4, (-1, -1, 3, -4, 5, 6, -7, -8, 9, -10, -19, -19, -20, -20)),
        (2, (-6, 9, 11)),
        (2, (6, 9, -11)),
        (2, (5, -10, -11)),
        (2, (5, 10, -11)),
        (1, (20,)),
        (2, (5, -7, -15)),
        (4, (-3, 4, 5, -6, -7, -8, -9, -10, 19, 19, -20, -20)),
        (2, (2, -12, -15)),
        (2, (-6, 7, 14)),
        (4, (2, 5, -6, -7, 8, -12, -13, -14, -15, -21, -21)),
        (4, (-2, 3, 3, -5, 6, -9, -10, -11, 16, 17, 17)),
        (4, (-2, 3, -4, -7, -8, 9, 9, 11, -16, 18, 18)),
        (4, (7, -8, -9, -10, -11, 12, -13, 14, -15, 16, 19, 19)),
    ],
    "basis_commentary": (
        'Mordell-Weil basis over Q(T) of the surface of rank 22 with j-map of degree 3072. '
         'Coordinates lie in Z[T]. See notes/more22.md and scripts/basis3072.py. Specialize at '
         'T = 2 and use 5 for the independence test.'
    ),
    "basis_digest": '1a8420b811ffbbce55c8337dcf58854c8d2cc7692b435d4c735338529cd42169',
    "index": 131072,
    "fiber_digest": 'b8346ddaa655dc3029ba3d01c4df7690a9bae67c9fae745f3a71c366158cc4bc',
}


# Rational functions and symmetric cubic

def rank22_tuple(t, indices):
    """Use the points 2mM and 2nM on v² = u(u-1)(u-2pq)."""
    p = (t * t - 1) / (2 * t) - 1
    q = p / (p + 1)
    lam = 2 * p * q
    M = (q * q, q * q * (2 * p + 1) / (p + 1))

    def plus(U, V):
        x, y = U
        u, v = V
        slope = (y - v) / (x - u) if x != u else (3 * x * x - 2 * (1 + lam) * x + lam) / (2 * y)
        z = slope * slope + 1 + lam - x - u
        return z, slope * (x - z) - y

    def entry(m):
        R = M
        for _ in range(1, abs(m)):
            R = plus(R, M)
        x, y = R
        if m < 0:
            y = -y
        u, v = plus((x, y), (x, y))
        i = q + (v + M[1]) / (u - M[0])
        h = 2 * (p - i) / (i * i - 1)
        a = (x * x - lam) / (2 * y)
        b = q * (i + 1) / a
        return h, 1 + i * h, (a * a - b * b) / (i * i - 1)

    m, n = indices
    h, I, C = entry(m)
    k, J, F = entry(n)
    w = k - h
    s, r = (1 + h * k) / w, (h + k) / w
    u, v = s + r * p, s + r * q
    c, e = I * J / w, C * F / w
    if (m, n) == (1, 2):
        c, e = abs(c), abs(e)
    D = [2 * h * k / w, 2 / w, u + c, u - c, v + e, v - e]
    return D, (p, q, s, r, (h * k - 1) / w)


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
            raise ArithmeticError("missing pair root")
        w = p + (p + R * (a - b)) * (p * p - 2 * S * p + 4 * (1 + z)) / (p * p - 4 * R * R)
    m, b = 2 * R - p, 2 * (S * R - 1 - z - R * R)
    return (R * R * J + W - w * b / 2 + m * (w * w / 4 - e6)) / R - V


def extra_x(extra, V, sign):
    # Both points become rational since 1+(p+1)^2=((t^2+1)/(2t))^2.
    p, q, s, r, t = extra
    d, u = p * q, p + q
    G = s * s - (d + 1) ** 2 * r * r
    U = (d**4 + 2 * d**3 - 12 * d * d - 18 * d + 11) / 2
    U += (d**3 + 2 * d * d - 4 * d - 7) * s * s - (d**4 + 2 * d**3 - 4 * d * d - 6 * d + 5) * r * r
    U -= (d**3 + 2 * d * d + 3 * d + 4) * u * s * r
    U -= G * ((2 * d + 1) * s * s + 2 * d * u * s * r + (d * d - 1) * r * r) / 2
    Z = u * s * (G - d * d - 2 * d + 1) + d * r * ((d + 3) * G + d**3 + 5 * d * d + 5 * d - 1)
    return (U + sign * t * Z) / (d + 2) - V


def x_value(index, state):
    D, params, extra, L, shift = state
    S, z, J, V, W, e6, k = params
    if index == 0:
        x = k
    elif index <= 15:
        a, b = list(combinations(D, 2))[index - 1]
        x = ((a + b) ** 2 - S * (a + b) - a * b + z) ** 2 / (1 + a * b)
    elif index < 20:
        R = [-extra[0], extra[1], None, None][index - 16]
        x = regular_x(params, D, [(2, 3), (4, 5), (0,), (1,)][index - 16], R)
    else:
        x = extra_x(extra, V, 1 if index == 20 else -1)
    return L * L * (x + shift)


def setup(t, recipe):
    t = mpq(t)
    D, extra = rank22_tuple(t, recipe["indices"])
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


# Group operations and division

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


def word_sum(A, pts, word, m, screen=False):
    ans = None
    last = None
    for j in word:
        x, y = pts[abs(j) - 1]
        point = (x, y if j > 0 else -y % m)
        if screen and ans is not None and x == ans[0] and last != j:
            return None
        ans = add_mod(A, ans, point, m)
        if ans is None:
            return None
        last = j
    return ans


def choose_prime(A, B, P, words):
    # Odd group order makes halving unique over this residue field.
    for p in range(251, 5000):
        if (
            not prime(p)
            or (4 * (A % p) ** 3 + 27 * (B % p) ** 2) % p == 0
            or any(z % p == 0 for x, y, z in P)
        ):
            continue
        a, b = int(A % p), int(B % p)
        n = count(a, b, p)
        if n % 2 == 0:
            continue
        pts = [(x * invert(z, p) ** 2 % p, y * invert(z, p) ** 3 % p) for x, y, z in P]
        if all(word_sum(a, pts, w, p, True) is not None for d, w in words):
            return p, n
    raise ArithmeticError("no suitable prime for halving")


def lift(A, B, X, h, p, N):
    """Lift a simple root of (h²-A)²-8Bh-4X(h³+Ah+B) by Newton iteration."""
    m = mpz(p)
    while m < N:
        m = min(m * m, N)
        a, b, x = A % m, B % m, X % m
        h2 = h * h % m
        f = (h2 - a) ** 2 - 8 * b * h - 4 * x * ((h2 + a) * h + b)
        derivative = 4 * h * (h2 - a) - 8 * b - 4 * x * (3 * h2 + a)
        h = (h - f % m * invert(derivative, m)) % m
    return h


def reduce_point(job):
    (x, y, z), m = job
    u = invert(z, m)
    u2 = u * u % m
    return x * u2 % m, y * u2 % m * u % m


def one_generator(job):
    d, word, pts, A, B, bits, p, order, N = job
    Q = word_sum(A % N, pts, word, N)
    require(Q is not None, "degenerate sum in lift")
    x, y = Q
    V = (x % p, y % p)
    while d > 1:
        require(d % 2 == 0, "unexpected generator denominator")
        V = times_mod(A % p, (order + 1) // 2, V, p)
        x = lift(A, B, x, V[0], p, N)
        d //= 2
    if x > N // 2:
        x -= N
    rhs = x**3 + A * x + B
    y = isqrt(rhs)
    require(y * y == rhs and y % p == V[1], "division or sign failed")
    X, Y = split(x, bits), split(y, bits)
    identity(split(A, bits), split(B, bits), X, Y, [1])
    return X, Y, [1]


def specialize_xyz(P, t):
    return [tuple(eval_at(f, t) for f in pt) for pt in P]


def check_words(A, raw, gens, words, t):
    """Test the signed generator identities on the independent fibre."""
    a = eval_at(A, t)

    def affine(q):
        x, y, z = q
        return mpq(x, z * z), mpq(y, z**3)

    S = list(map(affine, specialize_xyz(raw, t)))
    G = list(map(affine, specialize_xyz(gens, t)))
    for gen, (d, word) in zip(G, words, strict=True):
        total = None
        for j in word:
            x, y = S[abs(j) - 1]
            pt = (x, y if j > 0 else -y)
            total = pt if total is None else add_exact(a, total, pt)
        while d > 1:
            gen = add_exact(a, gen, gen)
            d //= 2
        require(gen == total, "transition relation failed")


def basis_points(recipe, A, B, pts, pool):
    words = recipe["words"]
    bits = width(recipe["model"])
    a, b = pack_signed(A, bits), pack_signed(B, bits)
    packed = [tuple(pack_signed(f, bits) for f in pt) for pt in pts]
    p, order = choose_prime(a, b, packed, words)
    degree = (len(A) - 1) // 2
    # An integral x of degree at most degree must fit inside the centred
    # interval of this modulus. All decoded points are checked symbolically.
    N = mpz(p) ** (1 + (bits * (degree + 1) + 2) // (p.bit_length() - 1))
    residues = pool.map(reduce_point, [(q, N) for q in packed], chunksize=1)
    jobs = [(d, w, residues, a, b, bits, p, order, N) for d, w in words]
    generators = pool.map(one_generator, jobs, chunksize=1)
    require(
        all(len(x) <= degree + 1 and len(y) <= 3 * degree // 2 + 1 for x, y, z in generators),
        "degree bounds",
    )
    check_words(A, pts, generators, words, 4 if len(pts) == 21 else 2)
    return generators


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


def special_fiber(A, B, pts, t, degree, primes):
    a, b = eval_at(A, t), eval_at(B, t)
    points = [
        [str(Fraction(x, z * z)), str(Fraction(y, z**3))] for x, y, z in specialize_xyz(pts, t)
    ]
    text = (
        f"Rank at least {len(pts)} over Q at T = {t} on the degree-{degree} "
        "surface. Test with auxiliary prime 5. The first reduction excludes rational points of "
        "order 5. The other primes certify independence. See notes/specialization.md."
    )
    return dict(
        ainvs=["0", "0", "0", str(a), str(b)], points=points, primes=primes, commentary=text
    )


def transition(words, index):
    """Invert the signed relations. Rows express the original points in the basis."""
    n = len(words)
    M = []
    for i, (d, terms) in enumerate(words):
        row = [Fraction(0)] * n
        for j in terms:
            row[abs(j) - 1] += Fraction(1 if j > 0 else -1, d)
        M.append(row + [Fraction(int(i == j)) for j in range(n)])
    det = Fraction(1)
    for i in range(n):
        k = next(k for k in range(i, n) if M[k][i])
        M[k], M[i] = M[i], M[k]
        factor = M[i][i]
        det *= factor
        M[i] = [x / factor for x in M[i]]
        for k in range(n):
            if k != i and M[k][i]:
                M[k] = [x - M[k][i] * y for x, y in zip(M[k], M[i])]
    require(
        abs(det) * index == 1 and all(x.denominator == 1 for row in M for x in row[n:]),
        "transition matrix or index",
    )
    return "\n".join(" ".join(map(str, row[n:])) for row in M) + "\n"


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
        if original_only or "words" not in recipe:
            return output
        G = basis_points(recipe, A, B, P, pool)
        basis = model(A, B, G, t, recipe["basis_commentary"])
        output[stem + "_basis.json"] = validated(basis, recipe["basis_digest"])
        output[stem + "_basis.txt"] = transition(recipe["words"], recipe["index"])
        print(
            f"Polynomial generators and all relations verified. Index {recipe['index']}.",
            flush=True,
        )
        # Match the convention of the example files even when a basis was found later.
        use_basis = degree in ("312", "1344")
        fiber = special_fiber(
            A, B, G if use_basis else P, t, degree, (basis if use_basis else raw)["primes"]
        )
        output[f"rank{rank}_degree{degree}_T{t}.json"] = validated(fiber, recipe["fiber_digest"])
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
