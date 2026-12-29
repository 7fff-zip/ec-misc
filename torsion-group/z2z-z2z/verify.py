"""Check the full-2-torsion families with sage -python verify.py [FILE ...]."""

import json
import re
import sys
from pathlib import Path

from sage.all import EllipticCurve, GF, QQ, ZZ, gcd, matrix, prime_range


Zt = ZZ["t"]
Qt = QQ["t"]
MAX_DESCENT_PRIME = 113


def require(condition, message):
    if not condition:
        raise ValueError(message)


def polynomial(text, ring):
    require(re.fullmatch(r"[0-9t +*/^-]+", text), "invalid polynomial syntax")
    return ring(text)


def coordinate(text):
    """Read a polynomial or a quotient (numerator)/(denominator) in Q[t]."""
    if not text.startswith("("):
        return polynomial(text, Qt), Qt.one()
    numerator, denominator = text[1:].split(")/")
    if denominator.startswith("(") and denominator.endswith(")"):
        denominator = denominator[1:-1]
    return polynomial(numerator, Qt), polynomial(denominator, Qt)


def specialize(pair, f, g):
    (x, dx), (y, dy) = map(coordinate, pair)
    dx2, dy2 = dx(2), dy(2)
    require(dx2 and dy2, "pole at t=2")
    # Clear denominators before multiplying the large polynomials.
    require(dx**3 == dy**2, "incompatible coordinate denominators")
    require(y**2 == x * (x - f * dx) * (x - g * dx), "section off curve")
    return x(2) / dx2, y(2) / dy2


def reductions(f, g, points, primes):
    """Prove independence on the smooth fibre at t=2 and bound its torsion."""
    a, b = f(2), g(2)
    require(a * b * (a - b), "singular fibre at t=2")
    fibre = EllipticCurve(QQ, [0, -a - b, 0, a * b, 0])
    orders, rows = [], []
    for p in primes:
        require(
            p > 2 and p.is_prime() and fibre.discriminant() % p,
            f"invalid reduction prime {p}",
        )
        curve = fibre.change_ring(GF(p))
        order = curve.cardinality()
        orders.append(order)
        if order % 3 or order % 9 == 0:
            continue
        # A nonintegral abscissa reduces to the identity.
        zero = curve(0)
        images = [
            (order // 3) * curve(x, y) if x.denominator() % p else zero
            for x, y in points
        ]
        generator = next((q for q in images if q != zero), None)
        if generator is None:
            continue
        labels = [zero, generator, -generator]
        row = [labels.index(q) for q in images]
        if matrix(GF(3), rows + [row]).rank() > len(rows):
            rows.append(row)

    require(gcd(orders) == 4, "torsion bound failed")
    require(len(rows) == 9, "independence test failed")
    return matrix(GF(3), rows).determinant(), fibre.j_invariant()


def descent(roots):
    """Bound dim E(Q(t))/2E(Q(t)) using the local conditions in README.md."""
    # A column (k, q, m) multiplies the two square classes other than k
    # by q. Include two independent signs and all integer prime factors.
    pairs = [(1, 2), (0, 2), (0, 1)]
    columns = [(0, Zt(-1), 0), (1, Zt(-1), 0)]
    for k, (i, j) in enumerate(pairs):
        difference = roots[i] - roots[j]
        factors = difference.factor()
        require(factors.value() == difference, "incomplete factorization")
        columns.extend((k, q, m) for q, m in factors)

    rows = []
    for p in prime_range(3, MAX_DESCENT_PRIME + 1):
        field = GF(p)
        ring = field["t"]
        reduced = [ring(q) for _, q, _ in columns]
        offsets = [ring(roots[i] - roots[k]) for k, (i, _) in enumerate(pairs)]
        for col, (k, q, m) in enumerate(columns):
            if m != 1 or q.degree() == 0:
                continue
            for r, multiplicity in reduced[col].roots():
                if multiplicity != 1:
                    continue
                # b_k * (e_i - e_k)^epsilon_q must be a square modulo q.
                values = [
                    field.one() if missing == k else h(r)
                    for (missing, _, _), h in zip(columns, reduced)
                ]
                values[col] = offsets[k](r)
                if all(values):
                    rows.append([int(not v.is_square()) for v in values])
    return len(columns) - matrix(GF(2), rows).rank()


def verify(path):
    data = json.loads(path.read_text())
    a1, a2, a3, a4, a6 = (polynomial(s, Zt) for s in data["ainvs"])
    require(a1 == a3 == a6 == 0, "unexpected equation")
    f = Zt(((a2**2 - 4 * a4).sqrt() - a2) // 2)
    g = -a2 - f
    require(f * g == a4 and f.gcd(g) == 1, "expected coprime integral roots")
    degree = 6 * max(f.degree(), g.degree())
    require(degree > 0, "constant j-map")

    require(len(data["points"]) == 9, "expected nine sections")
    points = [specialize(pair, f, g) for pair in data["points"]]
    det, j2 = reductions(f, g, points, list(map(ZZ, data["primes"])))
    dimension = descent([Zt.zero(), f, g])
    require(dimension == 11, f"descent dimension {dimension}, expected 11")
    note = data["commentary"]
    require(
        f"degree {degree}." in note and f"determinant {det} modulo 3." in note,
        "degree or determinant disagrees with commentary",
    )
    print(
        f"{path.name}  deg(j)={degree}  det mod 3={det}  "
        f"rank={dimension - 2}  torsion=(Z/2Z)^2",
        flush=True,
    )
    return j2


def main():
    paths = [Path(name) for name in sys.argv[1:]]
    if not paths:
        directory = Path(__file__).resolve().parent
        paths = sorted(directory.glob("full2-rank9-*.json"))
        expected = [f"full2-rank9-{n:04d}.json" for n in range(1, 62)]
        require([p.name for p in paths] == expected, "expected files 0001 to 0061")
    seen = {}
    for path in paths:
        try:
            j2 = verify(path)
            if j2 in seen:
                raise ValueError(f"same j(2) as {seen[j2]}")
            seen[j2] = path
        except Exception as exc:
            raise SystemExit(f"{path}: {exc}") from exc
    noun = "family" if len(paths) == 1 else "families"
    print(f"Verified {len(paths)} {noun} and {9 * len(paths)} sections.")


if __name__ == "__main__":
    main()
