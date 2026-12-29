"""Continue the bounded search, using the formulas in reproduce.py.

Example: sage -python extend.py --height 440 --odd-through 17 --jobs 4 > run.tsv
"""

import argparse
import csv
import json
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import isqrt
from multiprocessing import get_context
from pathlib import Path

from sage.all import QQ, matrix

import reproduce as base


def enumerate_rows(limit):
    """Enumerate the same signed coset with a variable height bound."""
    def even_range(n):
        bound = 2*(isqrt(n)//2)
        return range(-bound, bound+1, 2)

    axes = (range(1, isqrt(9*limit//56)+1, 2), even_range(limit//7),
            even_range(3*limit//20), even_range(7*limit//80))
    rows = []
    for i, j, m, n in product(*axes):
        if (m, n) < (0, 0):
            continue
        h = 8*i*i+8*i*j+9*j*j+7*m*m+4*m*n+12*n*n
        if 8 < h <= limit:
            rows.append((h, i, j, m, n))
    rows.sort()
    assert rows[:63] == base.substitutions()
    return rows


@lru_cache(maxsize=1)
def basis():
    return base.auxiliary_points()


def certify(job):
    """Verify an individual row. Only the signs at x=2 affect this matrix."""
    idx, row, limit = job
    T, f, g, scale = base.scaled_roots(row, basis())
    # check_construction() proves the identities in K(t), and scaled_roots()
    # verifies all three nonzero square conditions in K. Hence it suffices to
    # compute the nine ordinates for the lower bound after specialization.
    F, G, t, l = f(2), g(2), T(2), scale(2)
    assert F*G*(F-G)*l
    assert all(t != h(2) for h in (base.r, -base.r, base.s, -base.s))
    points = []
    for X0 in base.nine(t):
        X = l*X0(2)
        rhs = X*(X-F)*(X-G)
        assert rhs > 0 and rhs.is_square()
        Y = abs(rhs.sqrt())
        assert Y*Y == rhs
        points.append((base.K(X), base.K(Y)))
    A, det, orders = base.lower_bound(f, g, points)
    rank = int(A.rank())
    factors, size, num, last = base.upper_bound(f, g, rank, prime_limit=limit)
    degree, poles = base.pole_profile(f, g, factors)
    return [idx, *row, rank, degree, det, size, num, last, 4,
            ",".join(str(p) for p, _ in orders),
            ",".join(f"{d}x{m}" for d, m in poles)]


def rational_poles(f, g):
    d = max(f.degree(), g.degree())
    poles = {}
    for h in (f, g, f-g):
        if h.degree() < d:
            poles[(QQ(1), QQ(0))] = 2*(d-h.degree())
        for q, e in h.roots(QQ):
            poles[(q, QQ(1))] = 2*e
    return poles


def move(triple):
    """Map infinity, zero, one to a given ordered triple of points."""
    A, B, C = triple
    u = C[0]*B[1]-C[1]*B[0]
    v = A[0]*C[1]-A[1]*C[0]
    return matrix(QQ, [[u*A[i], v*B[i]] for i in range(2)])


def image(M, pt):
    x, y = (M[i, 0]*pt[0]+M[i, 1]*pt[1] for i in range(2))
    return (x/y, QQ(1)) if y else (QQ(1), QQ(0))


def separate(first, second):
    def jvalue(pair, t):
        u, v = (h(t) for h in pair)
        return 256*(u*u-u*v+v*v)**3/(u*v*(u-v))**2

    A, B = rational_poles(*first), rational_poles(*second)
    assert len(A) == len(B) >= 3
    start = move(sorted(A)[:3]).adjugate()
    count = 0
    for target in permutations(sorted(B), 3):
        M = move(target)*start
        if any(B.get(image(M, p)) != e for p, e in A.items()):
            continue
        count += 1
        for t in map(QQ, range(2, 20)):
            if (t, 1) in A:
                continue
            v, w = image(M, (t, 1))
            if w and jvalue(first, t) != jvalue(second, v):
                break
        else:
            raise ArithmeticError("These j-maps were not separated by the test values.")
    return count


def export_row(path, result, row):
    idx = result[0]
    T, f, g, pts = base.model(row, basis())
    # Orient all signs as in certify(), for a directly comparable determinant.
    pts = [(X, Y if Y(2) > 0 else -Y) for X, Y in pts]
    A, det, orders = base.lower_bound(f, g, pts)
    assert A.rank() == result[6] and det == result[8]
    assert ",".join(str(p) for p, _ in orders) == result[13]
    data = dict(index=idx, height=row[0], coefficients=row[1:], T=str(T),
                ainvs=[str(h) for h in (0, -f-g, 0, f*g, 0)],
                points=[[str(X), str(Y)] for X, Y in pts],
                independent_columns=[int(j)+1 for j in A.pivots()],
                primes=[int(p) for p, _ in orders], det_mod_3=det,
                rank=result[6], j_degree=result[7], variables=result[9],
                constraints=result[10], last_prime=result[11], torsion_order=4)
    with path.open("x", encoding="utf-8") as out:
        json.dump(data, out, indent=2)
        out.write("\n")


def main():
    if not __debug__:
        raise SystemExit("Use SageMath with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=440, help="upper height, at least 220")
    parser.add_argument("--odd-through", type=int, default=0, metavar="N",
                        help="add odd iP with i <= N above the height cutoff")
    parser.add_argument("--jobs", type=int, default=1, help="number of worker processes")
    parser.add_argument("--index", type=int, help="compute one row only, numbered from 0")
    parser.add_argument("--export", type=Path, help="create a new JSON file with --index")
    parser.add_argument("--prime-limit", type=int, default=1009, help="last descent prime allowed")
    args = parser.parse_args()
    if args.jobs < 1 or args.height < 220 or args.prime_limit < 5 or args.odd_through < 0:
        parser.error("use jobs >= 1, height >= 220, prime limit >= 5 and odd-through >= 0")
    rows = enumerate_rows(max(args.height, 8*args.odd_through**2))
    indices = [idx for idx, (h, i, j, m, n) in enumerate(rows)
               if h <= args.height or (i <= args.odd_through and j == m == n == 0)]
    if args.index is None and args.export:
        parser.error("--export needs a single --index")
    if args.index is not None:
        if args.index not in indices:
            parser.error("index is outside the selected search; raise --height if needed")
        indices = [args.index]
    base.check_construction()
    jobs = [(i, rows[i], args.prime_limit) for i in indices]
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["id", "height", "i", "j", "m", "n", "rank", "j_degree",
                     "det_mod_3", "variables", "constraints", "last_prime",
                     "torsion", "reduction_primes", "poles_degree_x_order"])
    # Start the large outlying multiples first when parallelizing. The
    # exported table always retains the global numbering and sorted order.
    pool = get_context("spawn").Pool(min(args.jobs, len(jobs))) if args.jobs > 1 else None
    profiles = defaultdict(list)
    degrees = set()
    try:
        results = (sorted(pool.imap_unordered(certify, reversed(jobs)))
                   if pool else map(certify, jobs))
        for result in results:
            writer.writerow(result)
            sys.stdout.flush()
            if result[6] == 9:
                profiles[result[-1]].append(result[0])
                degrees.add(result[7])
            if args.export:
                export_row(args.export, result, rows[args.index])
    finally:
        if pool:
            pool.terminate()
            pool.join()
    if args.index is not None:
        return
    # A pole profile is invariant under rational fractional-linear changes.
    for ids in profiles.values():
        if len(ids) < 2:
            continue
        pairs = {idx: base.scaled_roots(rows[idx], basis())[1:3] for idx in ids}
        for i in ids:
            for j in ids:
                if j > i:
                    n = separate(pairs[i], pairs[j])
                    print(f"IDs {i}, {j}: excluded {n} maps preserving rational poles.",
                          file=sys.stderr)
    total = sum(map(len, profiles.values()))
    print(f"Certified {len(jobs)} rows, {total} inequivalent rank-nine families "
          f"({total-61} beyond the original 61), {len(degrees)} distinct j-degrees "
          f"and {len(profiles)} pole profiles.", file=sys.stderr)


if __name__ == "__main__":
    main()
