"""Independent rank upper bounds for the three additional rank-22 surfaces and degree 1656.

Use python3 scripts/verify_more.py 3072 for a single surface. The verifier
requires only the standard library. If gmpy2 is available, its large-integer
products speed up the recurrence. See notes/more22.md and notes/deformation.md.
It reads the integral equations directly, avoiding the auxiliary point formulas.
"""

import argparse
from array import array
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import verify_model as vm
import verify_upper as vu
import verify_upper22 as main22
from verify_basis import exact_div, trim
from verify_geometric22 import cyclotomic
from verify_upper import add, check, coprime, mul, power, scale


try:
    from gmpy2 import mpz as integer
except ImportError:
    integer = int


def pack_column(a):
    check(sys.byteorder == "little" and array("Q").itemsize == 8, "packing architecture")
    return integer.from_bytes(array("Q", a), "little")


# Height of the quotient, degree of its L-polynomial, number of simple
# finite roots of its discriminant, and one prime for each of the four characters.
DATA = {
    3072: (64, 727, 698, (193, 229, 229, 349)),
    2496: (52, 587, 562, (181, 173, 197, 173)),
    2048: (44, 485, 464, (179, 269, 179, 251)),
    1656: (35, 390, 374, (197, 227, 167, 227)),
}
IV = [64, 0, 0, -8, 1]
PAIR = [
    [262144, -262144, -65536, 163840, -28672, -57344, 39936, -7168, -1984, 960, -96, -8, 1],
    [-262144, 786432, -1114112, 622592, -4096, -98304, 17408, -3072, 6592, -2752, 448, -56, 7],
]


def multiple(d):
    """Primitive factors, constant coefficient first, and discriminant orders."""
    if d == 1656:
        return [
            ([-2, 1], 2),
            ([2, 1], 4),
            ([-26, 5], 2),
            ([80432, -864, -4152, 424, 3], 2),
            (
                [
                    -9554222614528,
                    -4144910570496,
                    -114377657856,
                    52361442560,
                    6340160256,
                    5896162176,
                    3719744,
                    4310688,
                    -2145960,
                    234396,
                    -3510,
                    81,
                ],
                2,
            ),
        ]
    e = 3 if d == 2048 else 2
    factors = [([-2, 1], e), ([2, 1], e), ([-4, 1], 4), ([0, 1], 4)]
    if d == 2048:
        factors += [
            ([8, -8, 3], 4),
            ([-8, 0, 1], 4),
            (IV, 4),
            ([64, -96, 32, -4, 1], 2),
            ([64, 32, -32, 4, 1], 2),
        ]
    else:
        factors.extend((f, 2) for f in PAIR)
        if d == 3072:
            factors.append(([-64, 32, -8, 0, 1], 2))
    return factors


def descend(P, n, pencil):
    """Invert P = D^n F(N/D) by successively subtracting lc(F)*N^n and dividing by D."""
    D = [0, 0, 1] if pencil else [0, -2, 0, 2]
    check(len(P) == 4 * n + 1 and P[-1], "model degree")
    result = []
    for k in range(n, -1, -1):
        a = P[0] if P else 0
        result.append(a)
        # N is (1+T^4) or (1+T^2)^2.
        s = 4 if pencil else 2
        q = 4 * k // s
        P += [0] * (4 * k + 1 - len(P))
        for i in range(q + 1):
            P[s * i] -= a * math.comb(q, i)
        P = exact_div(P, D)
    check(not any(P) and result[0], "quotient identity")
    return result[::-1]


def model(d):
    rank = 20 if d == 1656 else 22
    path = vu.MODEL.with_name(f"rank{rank}_degree{d}.json")
    data = json.loads(path.read_text())
    check(data["ainvs"][:3] == ["0"] * 3 and len(data["ainvs"]) == 5, "short form")
    return tuple(map(vm.poly, data["ainvs"][3:]))


def quotient(d):
    h = DATA[d][0]
    degrees = (138, 207) if d == 1656 else (4 * h, 6 * h)
    return tuple(descend(P, n, d == 1656) for P, n in zip(model(d), degrees, strict=True))


def geometry(d, F, G, primes):
    h, degree, simple, _ = DATA[d]
    disc = trim(add(scale(power(F, 3), 4), scale(power(G, 2), 27)))
    check(len(disc) - 1 == 12 * h - (8 if d == 1656 else 2), "order at infinity")
    support = [1]
    for f, m in multiple(d):
        support = mul(support, f)
        disc = exact_div(disc, power(f, m))
    check(len(disc) == simple + 1, "simple discriminant factor")
    if d == 2048:
        U = exact_div(F, power(IV, 2))
        V = exact_div(G, power(IV, 2))
    else:
        U, V = F, G
    # Infinity contributes 2 to the conductor at the additive place of
    # the rank-20 quotient, and 1 for the multiplicative rank-22 cases.
    extra = {1656: 2, 2048: 5}.get(d, 1)
    check(simple + len(support) - 1 + extra - 4 == degree, "conductor")
    for p in set(primes):
        check(vm.prime(p) and p > 3 and F[-1] * G[-1] * support[-1] * disc[-1] % p, "degrees")
        check(coprime(U, V, p) and (d != 2048 or coprime(V, IV, p)), "coefficient gcd")
        check(coprime(support, disc, p), "disjoint places")
        for f in (support, disc):
            check(coprime(f, [j * x for j, x in enumerate(f)][1:], p), "squarefree support")
    print(
        f"Degree {d}. Quotient, discriminant multiplicities and good reductions verified.",
        flush=True,
    )


def twist(d, F, G, i):
    if d != 1656:
        return main22.twist(F, G, i)
    f = [[1], [-2, 1], [2, 1], [-4, 0, 1]][i]
    return mul(F, power(f, 2)), mul(G, power(f, 3))


def certificate(job):
    d, F, G, i, verbose = job
    h, n, _, primes = DATA[d]
    p = primes[i]
    inc = int(i == 3 if d == 1656 else i > 0)
    h += inc
    n += 2 * inc
    bound = ((2, 9, 4, 5) if d == 1656 else (11, 1, 1, 9))[i]
    a, b = [vu.reduce(f, p) for f in twist(d, F, G, i)]
    check(len(a) <= 4 * h + 1 and len(b) <= 6 * h + 1, "twisted degrees")
    print(f"Degree {d}, character {i}, p = {p}, computing coefficients.", flush=True)
    C = {
        (I, J): vu.coefficients((a, b, p, (p - 1) // 2 - J + I * p), pack_column)
        for I in (1, 0)
        for J in (0, 1)
    }
    print(f"Degree {d}, character {i}, computing the determinant.", flush=True)
    L = vu.reduce(vu.compute(a, b, p, h, n, C, batch=True), p)
    check(len(L) == n - h + 2 and not any(L[: h - 1]), "normalization")
    V = L[h - 1 :]
    check(V[0] and (V == V[::-1] or V == [(-c) % p for c in V[::-1]]), "reciprocity")
    R = L
    for _ in range(bound):
        R, rem = vu.divmod_poly(R, [1, -1], p)
        check(not rem, "expected order at one")
    check(sum(R) % p, "additional root at one")
    if d != 1656:
        cyclotomic(L, p, n, bound)
    if verbose:
        print(d, i, p, L, flush=True)
    print(f"Degree {d}, character {i}, p = {p}, rank at most {bound}.", flush=True)
    return d, bound


def run(degrees, jobs, verbose=False):
    tasks = []
    for d in degrees:
        F, G = quotient(d)
        geometry(d, F, G, DATA[d][-1])
        tasks.extend((d, F, G, i, verbose) for i in range(4))
    # Start the largest coefficient calculations first.
    tasks.sort(key=lambda t: DATA[t[0]][0] * DATA[t[0]][3][t[3]], reverse=True)
    sums = dict.fromkeys(degrees, 0)
    with ProcessPoolExecutor(
        max_workers=min(len(tasks), jobs), mp_context=get_context("spawn")
    ) as pool:
        for d, bound in pool.map(certificate, tasks, chunksize=1):
            sums[d] += bound
    for d, r in sums.items():
        check(r == (20 if d == 1656 else 22), "rank sum")
        field = "arithmetic" if d == 1656 else "geometric"
        print(f"Degree {d}, {field} rank at most {r}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degrees", type=int, nargs="*")
    parser.add_argument("--jobs", type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or any(d not in DATA for d in args.degrees):
        parser.error("Use a positive job count and degrees 1656, 2048, 2496 or 3072.")
    run(list(dict.fromkeys(args.degrees)) or list(DATA), args.jobs, args.verbose)
