"""Check the cyclic-5-torsion family with sage -python verify.py [FILE ...]."""

import json
import re
import sys
from pathlib import Path

from sage.all import EllipticCurve, GF, QQ, ZZ, gcd, matrix


Zt = ZZ["t"]
Qt = QQ["t"]
K = Qt.fraction_field()
T0 = 4
DESCENT_PRIMES = (211, 251)
SATURATION_PRIMES = {
    2: (7, 29, 43, 67, 223),
    11: (47, 193, 197, 347, 367),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational_function(text):
    require(re.fullmatch(r"[0-9t ()+*/^-]+", text), "invalid rational function syntax")
    return K(text)


def section(curve, pair, index):
    x, y = map(rational_function, pair)
    require(curve.is_on_curve(x, y), f"point {index} is off the curve")
    return curve(x, y)


def reductions(fibre, points, primes, ell):
    """Check independence modulo ell on the smooth fibre at t=4."""
    specialized = []
    for i, (x, y, _) in enumerate(points, 1):
        require(x.denominator()(T0) and y.denominator()(T0), f"pole at point {i}")
        specialized.append((x(T0), y(T0)))
    orders, rows = [], []
    for p in primes:
        p = ZZ(p)
        require(
            p > 2
            and p.is_prime()
            and fibre.a2().denominator() % p
            and fibre.discriminant().numerator() % p,
            f"invalid reduction prime {p}",
        )
        curve = fibre.change_ring(GF(p))
        order = curve.cardinality()
        orders.append(order)
        if order.valuation(ell) != 1:
            continue
        zero = curve(0)
        images = [
            (order // ell) * curve(x, y) if x.denominator() % p else zero
            for x, y in specialized
        ]
        generator = next((q for q in images if q != zero), None)
        if generator is None:
            continue
        labels = [i * generator for i in range(ell)]
        row = [labels.index(q) for q in images]
        if matrix(GF(ell), rows + [row]).rank() > len(rows):
            rows.append(row)

    require(len(rows) == len(points), f"independence test failed modulo {ell}")
    return gcd(orders), matrix(GF(ell), rows).determinant()


def descent(A, B):
    """Bound the two 5-isogeny quotients as described in README.md."""
    C = A**2 - 11 * A * B - B**2
    factors = (A * B).factor()
    require(factors.value() == A * B, "incomplete factorization")
    columns = [q for q, _ in factors]

    # Real roots exclude ramification at the bad fibres. The simple zero
    # of b at t=0 rules out a nontrivial constant extension.
    require(Qt(C).is_irreducible(), "expected irreducible C")
    require(
        all(q.degree() == 0 or q.number_of_real_roots() for q in columns + [C]),
        "expected a real root for each bad factor",
    )
    require(A(0) == 0 and A.derivative()(0) and B(0), "expected a simple zero at t=0")

    # A representative supported on AB must be a fifth power modulo C.
    rows = []
    for p in DESCENT_PRIMES:
        field = GF(p)
        ring = field["t"]
        zeta = field.zeta(5)
        labels = [zeta**i for i in range(5)]
        for r, multiplicity in ring(C).roots():
            if multiplicity != 1:
                continue
            values = [ring(q)(r) for q in columns]
            if all(values):
                rows.append([labels.index(v ** ((p - 1) // 5)) for v in values])
    return len(columns), matrix(GF(5), rows).rank()


def free_basis(points):
    """Return a basis modulo torsion given the five sections in file order."""

    def divide(P, n):
        lifts = P.division_points(n)
        require(len(lifts) == 1 and n * lifts[0] == P, f"division by {n} failed")
        return lifts[0]

    p1, p2, p3, p4, p5 = points
    return [
        divide(p1 + p3, 2),
        divide(p2 + p4, 2),
        p3,
        p4,
        divide(p3 - p4 + p5, 3),
    ]


def height(P, B):
    """Cancel the identical fibre corrections of P and 4P."""

    def naive(Q):
        x = B**2 * Q[0]
        return max(x.numerator().degree(), 24 + x.denominator().degree())

    return (naive(4 * P) - naive(P)) / QQ(15)


def check_basis(points, fibre, A, B):
    # All reducible geometric fibres are I_5, including the one at infinity.
    require(A.degree() == 11 and B.degree() == 12, "unexpected parameter degrees")
    require(Qt(A * B).is_squarefree(), "expected simple zeros and poles")
    basis = free_basis(points)
    gram = matrix(QQ, 5, 5)
    for i, P in enumerate(basis):
        gram[i, i] = height(P, B)
        for j in range(i):
            total = height(P + basis[j], B)
            gram[i, j] = gram[j, i] = (total - gram[i, i] - gram[j, j]) / 2
    require((5 * gram).determinant() == 2**6 * 3 * 5**2 * 11**3, "height check failed")

    # Only 2, 5 and 11 have squares dividing the integral determinant.
    for ell, primes in SATURATION_PRIMES.items():
        reductions(fibre, basis, primes, ell)
    classes = [K(B) / A] + [(x + 1) * y - x**2 for x, y, _ in basis]
    factors = [q for q, _ in A.factor() if q.degree() > 0]
    valuations = matrix(GF(5), [[v.valuation(q) for q in factors] for v in classes])
    require(valuations.rank() == 6, "independence test failed modulo 5")


def verify(path):
    data = json.loads(path.read_text())
    a1, a2, a3, a4, a6 = map(rational_function, data["ainvs"])
    b = -a2
    require(a1 == 1 - b and a3 == -b and a4 == a6 == 0, "unexpected equation")
    curve = EllipticCurve(K, [a1, a2, a3, a4, a6])
    require(5 * curve(0, 0) == curve(0), "expected (0,0) of order 5")
    j = curve.j_invariant()
    degree = max(j.numerator().degree(), j.denominator().degree())
    require(degree > 0, "constant j-map")

    require(b.denominator()(T0) and curve.discriminant()(T0), f"bad fibre at t={T0}")
    fibre = EllipticCurve(QQ, [a(T0) for a in curve.a_invariants()])
    require(len(data["points"]) == 5, "expected five sections")
    points = [section(curve, pair, i) for i, pair in enumerate(data["points"], 1)]
    bound, det = reductions(fibre, points, data["primes"], 7)
    require(bound == 5, "torsion bound failed")

    # Clear rational coefficients together so integer primes are included.
    fraction = Zt.fraction_field()(b)
    A, B = fraction.numerator(), fraction.denominator()
    require(A.gcd(B) == 1, "expected coprime numerator and denominator")
    columns, matrix_rank = descent(A, B)
    # E'(K) = phi E(K), and rational 5-torsion takes one dimension.
    upper = columns - matrix_rank - 1
    require(upper == 5, f"rank upper bound {upper}, expected 5")
    check_basis(points, fibre, A, B)
    note = data["commentary"]
    require(
        "Rank 5 over Q(t) with torsion subgroup Z/5Z generated by (0,0)." in note
        and f"degree {degree}." in note
        and f"At t={T0}, the reduction orders have gcd 5" in note
        and f"determinant {det} modulo 7." in note
        and f"{columns} columns and rank {matrix_rank}." in note
        and "index 12 in the free part." in note,
        "commentary disagrees with the checks",
    )
    print(
        f"{path.name}  deg(j)={degree}  det mod 7={det}  "
        f"rank={upper}  torsion=Z/5Z  index=12",
        flush=True,
    )
    return fibre.j_invariant()


def main():
    paths = [Path(name) for name in sys.argv[1:]]
    if not paths:
        directory = Path(__file__).resolve().parent
        paths = sorted(directory.glob("cyclic5-rank5-*.json"))
        if [p.name for p in paths] != ["cyclic5-rank5-0001.json"]:
            raise SystemExit("expected file cyclic5-rank5-0001.json")
    seen = {}
    for path in paths:
        try:
            j4 = verify(path)
            if j4 in seen:
                raise ValueError(f"same j(4) as {seen[j4]}")
            seen[j4] = path
        except Exception as exc:
            raise SystemExit(f"{path}: {exc}") from exc
    noun = "family" if len(paths) == 1 else "families"
    print(f"Verified {len(paths)} {noun} and {5 * len(paths)} sections.")


if __name__ == "__main__":
    main()
