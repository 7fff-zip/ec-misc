"""Verify the additional polynomial bases with the Python standard library.

Run after verify_more.py for the corresponding rank upper bounds.
The height calculation uses polynomial gcds, without factoring over finite fields.
See notes/reproduction.md and notes/basis3072.md.
"""

import argparse
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations
from multiprocessing import get_context

import sections
import verify_basis as vb
import verify_model as vm
import verify_more as ranks
import verify_upper as vu
from fibers22 import pullback
from verify_model import require as check


# Prime of good reduction, minimum squared height, number of disjoint sections,
# and the prime factorization of det(24 G). G is the unscaled height pairing.
CASES = {
    3072: (
        229,
        442,
        1096,
        {
            2: 131,
            3: 23,
            5: 1,
            7: 3,
            17: 1,
            31: 1,
            37: 1,
            43: 1,
            67: 1,
            79: 1,
            193: 1,
            223: 1,
            257: 1,
            2606780837: 1,
        },
    ),
    2496: (
        181,
        356,
        1034,
        {
            2: 108,
            3: 23,
            5: 1,
            7: 3,
            11: 1,
            13: 1,
            31: 1,
            61: 1,
            163: 1,
            211: 1,
            239: 1,
            619: 1,
            647: 1,
            1613: 1,
            72307: 1,
            101603: 1,
        },
    ),
    2048: (
        179,
        296,
        1146,
        {
            2: 99,
            3: 21,
            7: 1,
            11: 1,
            19: 1,
            103: 1,
            179: 1,
            317: 1,
            523: 1,
            45049174969: 1,
            5985988585487: 1,
        },
    ),
}


def mul(a, b, p):
    """Polynomial product in F_p[T], using 64-bit slots with no carries."""
    if not a or not b:
        return []
    check(min(len(a), len(b)) * p**2 < 2**64, "polynomial packing")
    w = vu.packed(a) * vu.packed(b)
    data = w.to_bytes(8 * (len(a) + len(b) - 1), "little")
    return [int(c % p) for c in memoryview(data).cast("Q")]


def gcd(a, b, p):
    while b:
        a, b = b, vu.divmod_poly(a, b, p)[1]
    return vu.reduce(vu.scale(a, pow(a[-1], -1, p)), p)


def divide(a, b, p):
    q, rem = vu.divmod_poly(a, b, p)
    check(not rem, "inexact division in the finite field")
    return q


def places(d, A, B, p):
    """Group finite reducible places by component group order."""
    # The poles of z are 0, +/-1 and infinity. All four have type I_2.
    by_order = {2: [0, -1, 0, 1]}
    branch = {(-2, 1): [-1, -2, 1], (2, 1): [-1, 2, 1], (0, 1): [1, 0, 1]}
    for f, m in ranks.multiple(d):
        v = pullback(f)
        if tuple(f) in branch:
            w = branch[tuple(f)]
            check(v == vm.mul(w, w), "branch multiplicity")
            v, m = w, 2 * m
        if f == ranks.IV:
            m = 3  # Order of the component group for type IV.
        by_order[m] = vm.mul(by_order.get(m, [1]), v)
    total = [1]
    disc = vu.reduce(vu.add(vu.scale(mul(mul(A, A, p), A, p), 4), vu.scale(mul(B, B, p), 27)), p)
    check(len(disc) - 1 == 3 * (len(A) - 1) - 2, "I_2 at infinity")
    for m, f in by_order.items():
        v = vu.reduce(f, p)
        check(len(v) == len(f), "degree preservation")
        v = gcd(v, [], p)
        by_order[m] = v
        total = mul(total, v, p)
        for _ in range(4 if m == 3 else m):
            disc = divide(disc, v, p)
    check(len(disc) - 1 == 4 * ranks.DATA[d][2], "remaining simple fibers")
    check(vu.coprime(total, disc, p), "disjoint places")
    for f in (total, disc):
        check(vu.coprime(f, [j * x for j, x in enumerate(f)][1:], p), "distinct roots")
    return total, by_order


def difference(P, Q, p):
    """Reduced projective coordinates of P-Q for two polynomial sections."""
    x, y, _ = P
    u, v, _ = Q
    h = vu.reduce(vu.add(y, v), p)
    z = vu.reduce(vu.add(x, vu.scale(u, -1)), p)
    check(z, "distinct abscissae")
    g = gcd(h, z, p)
    h, z = divide(h, g, p), divide(z, g, p)
    # lambda=h/z, X=lambda^2-x-u, Y=lambda(x-X)-y.
    zz = mul(z, z, p)
    a = vu.reduce(vu.add(mul(h, h, p), vu.scale(mul(vu.reduce(vu.add(x, u), p), zz, p), -1)), p)
    w = vu.reduce(vu.add(mul(x, zz, p), vu.scale(a, -1)), p)
    b = vu.reduce(vu.add(mul(h, w, p), vu.scale(mul(y, mul(z, zz, p), p), -1)), p)
    return a, b, z


def distances(args):
    """Return n, distance at infinity, and the supports of distance >= k, k=1..4."""
    i, j, A, P, Q, p, places = args
    x, y, z = P if i == j else difference(P, Q, p)
    n = max((len(A) - 1) // 2 + 2 * (len(z) - 1), len(x) - 1)
    z2 = mul(z, z, p)
    f = vu.reduce(vu.add(vu.scale(mul(x, x, p), 3), mul(A, mul(z2, z2, p), p)), p)
    check(n % 2 == 0 and f and y, "height input")
    inf = min(2 * n - len(f) + 1, 3 * n // 2 - len(y) + 1)
    check(inf in (0, 1), "component at infinity")
    # At a node the distance is min(ord(f),ord(y)). At a type IV cusp
    # y vanishes to order one, so the same test gives 1 exactly there.
    chain = []
    v = places
    for _ in range(4):
        v = gcd(gcd(v, f, p), y, p)
        if len(v) == 1:
            break
        chain.append(v)
        f = divide(f, v, p)
        y = divide(y, v, p)
    return i, j, n, inf, chain


def components(rows, by_order, p):
    """Partition places until every distance in the calculation is constant on a part."""
    parts = [(f, m) for m, f in by_order.items()]
    for v in sorted({tuple(v) for *_, chain in rows for v in chain}):
        refined = []
        for f, m in parts:
            g = gcd(f, list(v), p)
            if 1 < len(g) < len(f):
                refined.extend([(g, m), (divide(f, g, p), m)])
            else:
                refined.append((f, m))
        parts = refined
    return [(None, 2)] + parts


def gram(rows, by_order, p):
    bad = components(rows, by_order, p)
    H = [[0] * 22 for _ in range(22)]
    I = {}
    for i, j, n, inf, chain in rows:
        indices = [inf]
        for f, m in bad[1:]:
            k = sum(not vu.divmod_poly(v, f, p)[1] for v in chain)
            check(2 * k <= m, "local distance")
            indices.append(k)
        I[i, j] = I[j, i] = indices
        correction = sum(
            (1 if f is None else len(f) - 1) * k * (m - k) * (24 // m)
            for k, (f, m) in zip(indices, bad, strict=True)
        )
        h = 24 * n - correction
        if i != j:
            h, rem = divmod(H[i][i] + H[j][j] - h, 2)
            check(not rem, "integral scaled pairing")
        H[i][j] = H[j][i] = h
    return H, sections.component_map(I, 22, bad)


def enumerate_short(H, C, height):
    count = 0
    shortest = 24 * height
    for h, v in sections.short(H, 24 * height):
        check(
            h == sum(x * y * t for x, row in zip(v, H) if x for y, t in zip(v, row) if y),
            "short vector",
        )
        corr = 0
        for col, m, deg in C:
            k = sum(x * y for x, y in zip(col, v)) % m
            corr += deg * k * (m - k) * (24 // m)
        intersection, r = divmod(h + corr - 24 * height, 48)
        check(intersection >= 0 and r == 0, "intersection with zero")
        if intersection == 0:
            count += 2
        shortest = min(shortest, h)
    return Fraction(shortest, 24), count


def plus(a, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and y == -v:
        return None
    s = (y - v) / (x - u) if x != u else (3 * x * x + a) / (2 * y)
    z = s * s - x - u
    return z, s * (x - z) - y


def transition(M, A, basis, original):
    """Prove S=V B on the independent fibre. Determine the Smith invariants."""
    a = vm.evaluate(A, 2)

    def affine(P):
        x, y, z = [vm.evaluate(f, 2) for f in P]
        return Fraction(x, z * z), Fraction(y, z**3)

    B = list(map(affine, basis))
    check(len(M) == 22 and all(len(row) == 22 for row in M), "matrix shape")
    for row, q in zip(M, original, strict=True):
        R = None
        for c, (x, y) in zip(row, B, strict=True):
            for _ in range(abs(c)):
                R = plus(a, R, (x, y if c > 0 else -y))
        check(R == affine(q), "transition identity")
    # |det|=2^17 and rank modulo 2 is 8. The inverse has denominator
    # dividing 4. Thus there are eleven 2s and three 4s in the Smith form.
    check(vm.rank([[n % 2 for n in row] for row in M], 2) == 8, "binary rank")
    V = [[Fraction(x) for x in row + [int(i == j) for j in range(22)]] for i, row in enumerate(M)]
    delta = Fraction(1)
    for i in range(22):
        j = next(j for j in range(i, 22) if V[j][i])
        V[i], V[j] = V[j], V[i]
        t = V[i][i]
        delta *= t
        V[i] = [x / t for x in V[i]]
        for k in range(22):
            if k != i:
                V[k] = [x - V[k][i] * y for x, y in zip(V[k], V[i])]
    check(
        abs(delta) == 2**17 and all(4 % x.denominator == 0 for row in V for x in row[22:]),
        "Smith form",
    )


def run(d, jobs, verbose=False):
    p, lowest, count, factors = CASES[d]
    path = vu.MODEL.with_name(f"rank22_degree{d}_basis.json")
    data = json.loads(path.read_text())
    original = json.loads(path.with_name(f"rank22_degree{d}.json").read_text())
    check(data["ainvs"] == original["ainvs"], "same curve")
    A, B = ranks.model(d)
    P = [vm.point(q) for q in data["points"]]
    S = [vm.point(q) for q in original["points"]]
    height = (len(A) - 1) // 2
    check(
        len(P) == len(S) == 22
        and all(
            z == [1] and len(x) <= height + 1 and len(y) <= 3 * height // 2 + 1 for x, y, z in P
        ),
        "polynomial coordinates",
    )
    ranks.geometry(d, *ranks.quotient(d), [p])
    a, b = vu.reduce(A, p), vu.reduce(B, p)
    check(len(a) == len(A) and len(b) == len(B), "height preservation")
    total, by_order = places(d, a, b, p)
    # The maximum possible sum of local corrections is strictly below 2 chi.
    cap = sum((len(f) - 1) * (m // 2) * (m - m // 2) * (24 // m) for m, f in by_order.items()) + 12
    check(cap < 24 * height, "torsion exclusion")
    points = [tuple(vu.reduce(f, p) for f in q) for q in P]
    pairs = [(i, i) for i in range(22)] + list(combinations(range(22), 2))
    tasks = [(i, j, a, points[i], points[j], p, total) for i, j in pairs]
    with ProcessPoolExecutor(max_workers=jobs, mp_context=get_context("spawn")) as pool:
        identities = [pool.submit(vm.check_curve, A, B, q) for q in P + S]
        rows = list(pool.map(distances, tasks, chunksize=1))
        for task in identities:
            task.result()
    H, C = gram(rows, by_order, p)
    det = vb.determinant(H)
    check(all(vm.prime(q) for q in factors), "factor primality")
    check(math.prod(q**e for q, e in factors.items()) == det, "Gram determinant")
    print(f"Degree {d}. Verified 44 identities and det(24 G) = {det}.", flush=True)
    if verbose:
        print("24 G")
        for row in H:
            print(*row)
    vb.saturation(A, B, P, [q for q, e in factors.items() if e >= 2], verbose, t=2)
    # The full-rank mod-2 test already implies independence here, since
    # the function-field group is torsion-free. Also check the stored 5-test.
    spec = (vm.evaluate(A, 2), vm.evaluate(B, 2), [tuple(vm.evaluate(f, 2) for f in q) for q in P])
    r, *primes = map(int, data["primes"])
    check(r != 5 and vm.order(*spec[:2], r) % 5, "torsion witness")
    check(vm.rank([vm.row(spec, q, 5) for q in primes], 5) == 22, "independence")
    M = [list(map(int, l.split())) for l in path.with_suffix(".txt").read_text().splitlines()]
    transition(M, A, P, S)
    check(enumerate_short(H, C, height) == (lowest, count), "section enumeration")
    print(f"Degree {d}. Saturation and 22 transitions verified. Index {2**17}.")
    print(f"Minimum squared height {lowest}. Disjoint nonzero sections {count}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", type=int, nargs="*")
    parser.add_argument("--jobs", type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or any(d not in CASES for d in args.degrees):
        parser.error("Use a positive job count and degrees 2048, 2496 or 3072.")
    for d in dict.fromkeys(args.degrees or CASES):
        run(d, args.jobs, args.verbose)
