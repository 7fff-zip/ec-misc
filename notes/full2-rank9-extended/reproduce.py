"""Reproduce the 63 substitutions in the article with SageMath.

Run with 'sage -python reproduce.py' for 3P, or add '--all' for every row.
All computations start from the formulas below. No project data are loaded.
"""

import argparse
import csv
import json
import sys
from collections import Counter
from itertools import permutations, product
from pathlib import Path

from sage.all import (
    EllipticCurve, GF, PolynomialRing, QQ, ZZ, gcd, lcm, matrix,
    prime_divisors, prime_range, prod,
)


# The rational functions in the article. The variable x stays free throughout.
polys = PolynomialRing(QQ, "x")
K = polys.fraction_field()
x = K.gen()
w = x + 3/x
v = w**5 - 24*w**3 + 256*w
a = (w+4)*(w+2)/((w-4)*(w-2))
b = ((x**3-3*x**2-9*x-9)*(x**3+3*x**2+7*x+9)
     / ((x**3-3*x**2+7*x-9)*(x**3+3*x**2-9*x+9)))
c = (-(3*x**3+7*x**2+9*x+9)*(x**3+3*x**2+3*x-3)
     / ((x**3-3*x**2+3*x+3)*(3*x**3-7*x**2+9*x-9)))
r = -(v+384)/(v-384)
s = -(w**2+2*w-4)*(w**2+4*w+8)/((w**2-4*w+8)*(w**2-2*w-4))
d = ((x+3)/(x-3))**4
e0 = x**8 - 10*x**6 - 112*x**4 - 54*x**2 - 81
e = (e0 - 48*x**5 - 144*x**3)/(e0 + 48*x**5 + 144*x**3)
k = (a-r)*(a-s)
Ds = -(s**2-a**2)*(s**2-b**2)*(s**2-c**2)
z = (r+s)/2
gamma = (r-s)/(r+s)
delta = gamma**2


def F(t):
    return (c**2-b**2)*(t**2-a**2)


def G(t):
    return (c**2-a**2)*(t**2-b**2)


def H(t):
    return ((t-b)*(t**2-a**2)/(t-r),
            (t-b)*(t+d)**2/(t-r),
            (t-b)*(t-a)*(t+e)**2/((t-r)*(t-s)))


def three(t):
    return [F(-c)*num/den for num, den in zip(H(t), H(-c))]


def nine(t):
    M = (c**2-a**2)*(t**2-a**2)
    return [M, (b/a)**2*M] + three(t) + three(-t) + [F(t)*G(s)/F(s)]


def twists(t):
    return k*(t-r)*(t-s), k*(t+r)*(t+s), Ds*(t**2-s**2)


def check_construction():
    """Check the projection and all square classes *before* substituting T."""
    t = PolynomialRing(K, "t").fraction_field().gen()
    p, q = w/4, (x-3/x)/2
    V = 1/(2*p**2-1)
    m, n = p*V, 1/(q*V)
    assert (2*m**2+1/n**2)**2 == 3*(4*m**2-1/n**2)
    alpha, beta = m**2*(n**2-1), 1-n**2
    lam, mu = (m**2+1)*(n**2+1), 4*m*n
    rho, tau = 1-16/w**2, (w**4-128)/(w**2-16)**2

    def conic4(I, J):
        return I*J-1+tau*(J-I)

    def conic3(I, J):
        return I**2-1+(J+1)*(rho*I+(1+rho**2)/2)

    assert conic4(-1, -1) == conic4(1, 1) == 0
    assert conic3(-1, -1) == conic3(1, -1) == 0
    assert conic3(t, K(1)) == (t+rho)**2
    for conic in (conic4, conic3):
        for sign in (-1, 1):
            equation = conic(t, -(alpha*t+lam+sign*mu)/beta).numerator()
            assert equation.degree() == 2 and equation.discriminant() == 0

    slope = (a-r)*(t-s)/((a-s)*(t-r))
    y4 = 1-tau+(1+tau)/slope
    y3 = (2-slope*(1-rho)**2/2)/(1+rho*slope)
    A = alpha+beta*slope
    b1, b2 = 2, 2/slope
    b3, b4 = ((alpha+beta-lam-u)/A for u in (mu, -mu))
    for y, conic in ((y4, conic4), (y3, conic3)):
        assert conic(y-1, slope*y-1) == 0
        val = (slope*A)**2 * prod(y-root for root in (b1, b2, b3, b4))
        assert val and val.is_square()
    Xinf = F(t)*(b3-b1)/(b3-b4)

    def X(y):
        return Xinf*(y-b4)/(y-b1)

    assert X(b2) == G(t) and X(b3) == F(t) and X(b4) == 0
    assert [Xinf, X(y4), X(y3)] == three(t)
    plus, minus, extra = twists(t)
    classes = [1, 1] + [plus]*3 + [minus]*3 + [extra]
    Xs = nine(t)
    M, difference = Xs[0], b**2-a**2
    for idx, (X0, twist) in enumerate(zip(Xs, classes)):
        value = X0*(X0-F(t))*(X0-G(t))
        assert value and (value/twist).is_square()
        if idx == 0:
            assert value == (M*difference)**2
        if idx == 1:
            assert value == (b*c*t*M*difference/a**3)**2
        if idx == 8:
            assert value == (M*difference/(s**2-a**2)**2)**2*extra


def negative_root_at_two(value):
    """Fix the auxiliary signs without depending on Sage's choice of root."""
    u = value.sqrt()
    assert u*u == value and u(2)
    return u if u(2) < 0 else -u


def auxiliary_points():
    Dcurve = EllipticCurve(K, [0, 1+delta, 0, delta, 0])
    ell = (a/z)**2-1-delta
    xp = (ell+negative_root_at_two(ell**2-4*delta))/2
    P = Dcurve(xp, a*xp/z)
    assert (k*(xp+1)).is_square() and (Ds*xp).is_square()
    U = w**2
    L, B = U**2-12*U+64, U**3-16*U**2+64*U-256
    D = U*L**2*(U**2-128)**2
    assert delta == 36*(U-8)**2*B**2/D
    numerators = [
        -L*(U**2-128)**2*B,
        3*(U-8)**2*L**2*B,
        3*(U-12)*(U-8)**2*L*(U**2-24*U+64)**2,
    ]
    out = [P]
    for num in numerators:
        xi = num/D
        eta = negative_root_at_two(xi*(xi+1)*(xi+delta))
        out.append(Dcurve(xi, eta))
    return out


def substitutions():
    # Completing squares and using parity gives i <= 5 and |j|, |m|, |n| <= 4.
    rows = []
    for i, j, m, n in product((1, 3, 5), *([range(-4, 5, 2)]*3)):
        height = 8*i*i+8*i*j+9*j*j+7*m*m+4*m*n+12*n*n
        if 8 < height <= 220 and (m, n) >= (0, 0):
            rows.append((height, i, j, m, n))
    rows.sort()
    assert len(rows) == 63 and rows[7] == (72, 3, 0, 0, 0)
    return rows


def triple_formula():
    u, A, B = a*a, -r*r-s*s, r*r*s*s
    return a*(u**4-6*B*u*u-4*A*B*u-3*B*B)/(3*u**4+4*A*u**3+6*B*u*u-B*B)


def scaled_roots(row, basis):
    """Compute T and a square scaling to coprime integral roots."""
    _, i, j, m, n = row
    P, Q, R, S = basis
    Z = i*P+j*Q+m*R+n*S
    assert Z and Z[0] and Z[0]+1
    assert (k*(Z[0]+1)).is_square() and (Ds*Z[0]).is_square()
    T = z*Z[1]/Z[0]
    if (i, j, m, n) == (3, 0, 0, 0):
        assert T == triple_formula()
    assert all(h and h.is_square() for h in twists(T))
    FT, GT = F(T), G(T)
    assert FT*GT*(FT-GT)
    # Reduce FT/GT, clear rational denominators and choose the common sign
    # that makes the change of Weierstrass coordinates a square scaling.
    ratio = FT/GT
    f, g = ratio.numerator(), ratio.denominator()
    scale = lcm(f.denominator(), g.denominator())
    f, g = scale*f, scale*g
    content = gcd(f.list()+g.list())
    f, g = f/content, g/content
    if not (f/FT).is_square():
        f, g = -f, -g
    L = f/FT
    assert L == g/GT and L.is_square()
    assert gcd(f, g) == 1 and gcd(f.list()+g.list()) == 1
    return T, f, g, L


def model(row, basis):
    """Return T, the two integral roots and all nine points, including signs."""
    T, f, g, L = scaled_roots(row, basis)
    points = []
    for X0 in nine(T):
        X = L*X0
        rhs = X*(X-f)*(X-g)
        Y = rhs.sqrt()
        if Y.numerator().leading_coefficient()*Y.denominator().leading_coefficient() < 0:
            Y = -Y
        assert Y and Y**2 == rhs
        points.append((X, Y))
    return T, f, g, points


def lower_bound(f, g, points):
    """Project the x=2 specialization to groups of order three."""
    a0, b0 = f(2), g(2)
    assert a0*b0*(a0-b0)
    pts = [(X(2), Y(2)) for X, Y in points]
    rows, used, divisor = [], [], ZZ(0)
    for p in prime_range(5, 851):
        if (a0*b0*(a0-b0)) % p == 0:
            continue
        if any(u.denominator() % p == 0 for pt in pts for u in pt):
            continue
        field = GF(p)
        curve = EllipticCurve(field, [0, -a0-b0, 0, a0*b0, 0])
        N = curve.cardinality()
        new_divisor = gcd(divisor, N)
        record = new_divisor != divisor
        divisor = new_divisor
        if N % 3 == 0 and N % 9:
            images = [(N//3)*curve(field(X), field(Y)) for X, Y in pts]
            generator = next((t for t in images if t), None)
            if generator is not None:
                group = [curve(0), generator, -generator]
                line = [group.index(t) for t in images]
                if matrix(GF(3), rows+[line]).rank() > len(rows):
                    rows.append(line)
                    record = True
        if record:
            used.append((p, N))
        if len(rows) == len(points) and divisor == 4:
            break
    assert divisor == 4
    A = matrix(GF(3), rows)
    det = A.matrix_from_columns(A.pivots()).det()
    assert det
    return A, int(det), used


def upper_bound(f, g, lower, prime_limit=149):
    """Use necessary residue conditions at simple polynomial factors only."""
    # Pair 0 is (X,X-f), pair 1 is (X,X-g), pair 2 is (X-f,X-g).
    factors, constants = [], [(0, polys(-1)), (1, polys(-1))]
    for pair, h in enumerate((f, g, f-g)):
        assert h.denominator() == 1
        for q, multiplicity in h.factor():
            primitive = q*q.denominator()
            assert abs(gcd(primitive.list())) == 1
            factors.append((pair, primitive, multiplicity))
        constants.extend((pair, polys(p)) for p in prime_divisors(abs(gcd(h.list()))))
    bits = [(pair, q) for pair, q, _ in factors]+constants
    # A dictionary of pivot columns stores independent binary rows as integers.
    pivots = {}
    for p in prime_range(5, prime_limit+1):
        field = GF(p)
        reduced = [q.change_ring(field) for _, q in bits]
        fp, gp = f.change_ring(field), g.change_ring(field)
        for idx, (pair, _, multiplicity) in enumerate(factors):
            if multiplicity != 1:
                continue
            for t, order in reduced[idx].roots():
                if order != 1:
                    continue
                values = [q(t) for q in reduced]
                values[idx] = (-gp(t), -fp(t), fp(t))[pair]
                if not all(values):
                    continue
                row = sum(1 << j for j, ((other, _), value) in enumerate(zip(bits, values))
                          if (j == idx or pair != other) and not value.is_square())
                while row:
                    col = row.bit_length()-1
                    if col not in pivots:
                        pivots[col] = row
                        break
                    row ^= pivots[col]
        upper = len(bits)-len(pivots)-2
        assert upper >= lower
        if upper == lower:
            return factors, len(bits), len(pivots), int(p)
    raise ArithmeticError(f"Bounds did not meet: {lower} <= rank <= {upper}")


def pole_profile(f, g, factors):
    degree = max(f.degree(), g.degree())
    poles = [(q.degree(), 2*mult) for _, q, mult in factors]
    poles += [(1, 2*(degree-h.degree())) for h in (f, g, f-g) if h.degree() < degree]
    assert sum(d*m for d, m in poles) == 6*degree > 0
    return int(6*degree), tuple(sorted(poles))


def distinguish(first, second):
    """Resolve the shared pole profile by exact evaluation and a small witness."""
    infinity = (QQ(1), QQ(0))
    poles = {(QQ(t), QQ(1)) for t in (0, 1, -1, 3, -3)} | {infinity}
    for f, g in (first, second):
        deg = max(f.degree(), g.degree())
        places = {(t, QQ(1)): 2*m for h in (f, g, f-g) for t, m in h.roots(QQ)}
        for h in (f, g, f-g):
            if h.degree() < deg:
                places[infinity] = 2*(deg-h.degree())
        assert places == {p: 4 for p in poles}

    # For each triple of images of infinity, 0, 1, build the unique Mobius map.
    def cross(u, v):
        return u[0]*v[1]-u[1]*v[0]

    def maps():
        for A, B, C in permutations(sorted(poles), 3):
            left, right = cross(C, B), cross(A, C)

            def transform(t):
                u, v = (left*t[0]*A[i]+right*t[1]*B[i] for i in range(2))
                return (u/v, QQ(1)) if v else infinity

            if {transform(p) for p in poles} == poles:
                yield transform((QQ(2), QQ(1)))[0]

    def jvalue(pair, t):
        u, v = (h(t) for h in pair)
        return 256*(u*u-u*v+v*v)**3/(u*v*(u-v))**2

    images = list(maps())
    assert len(images) == len(set(images)) == 12
    expected = [QQ(9), QQ(5), QQ(2), QQ(3)/2, QQ(3)/5, QQ(1)/3]
    assert set(images) == {s*t for s in (1, -1) for t in expected}
    left = jvalue(first, QQ(2))
    right = [jvalue(second, t) for t in images]
    assert left not in right
    assert GF(31)(left) == 17 and {int(GF(31)(v)) for v in right} == {11, 28}


def main():
    if not __debug__:
        raise SystemExit("Use SageMath with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--all", action="store_true", help="print every row as TSV")
    selection.add_argument("--index", type=int, default=7, metavar="N",
                           help="one index in 0..62 (default 7, the tripling example)")
    parser.add_argument("--export", type=Path, metavar="FILE",
                        help="create a new JSON file for one index, with all nine points")
    args = parser.parse_args()
    if not 0 <= args.index <= 62 or (args.all and args.export):
        parser.error("choose one index in 0..62 to export, or use --all by itself")
    check_construction()
    basis = auxiliary_points()
    rows = substitutions()
    ranks, degrees, profiles, tied = [], set(), {}, {}
    if args.all:
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "height", "i", "j", "m", "n", "rank", "j_degree",
                         "det_mod_3", "variables", "constraints", "last_prime", "torsion"])
    for idx in (range(len(rows)) if args.all else [args.index]):
        T, f, g, points = model(rows[idx], basis)
        A, det, orders = lower_bound(f, g, points)
        rank = int(A.rank())
        factors, size, num, last = upper_bound(f, g, rank)
        degree, profile = pole_profile(f, g, factors)
        assert degree == 12*(rows[idx][0]-8)  # observed on this finite list
        ranks.append(rank)
        if rank == 9:
            degrees.add(degree)
            profiles.setdefault(profile, []).append(idx)
            if idx in (16, 20):
                tied[idx] = f, g
        if args.all:
            writer.writerow([idx, *rows[idx], rank, degree, det, size, num, last, 4])
            sys.stdout.flush()
        else:
            print("Index", idx, "with (H,i,j,m,n) =", rows[idx])
            print("T(2) =", T(2))
            print("Root degrees =", (f.degree(), g.degree()), " and j-degree =", degree)
            print("Good primes and orders:", orders)
            print("Rows modulo 3 (independent columns numbered from 1):")
            print(A)
            print([i+1 for i in A.pivots()], " minor determinant =", det)
            print(f"Descent through p = {last}: {size} - {num} - 2 = {rank}.")
            print(f"Exact generic rank {rank}, torsion Z/2 x Z/2.")
            if args.export:
                data = dict(index=idx, coefficients=rows[idx][1:], T=str(T),
                            ainvs=[str(q) for q in (0, -f-g, 0, f*g, 0)],
                            points=[[str(X), str(Y)] for X, Y in points],
                            independent_columns=[int(i)+1 for i in A.pivots()],
                            primes=[int(p) for p, _ in orders], rank=rank)
                with args.export.open("x", encoding="utf-8") as out:
                    json.dump(data, out, indent=2)
                    out.write("\n")
    if args.all:
        assert Counter(ranks) == {7: 1, 8: 1, 9: 61} and ranks[:2] == [7, 8]
        assert len(degrees) == 27 and len(profiles) == 60
        assert [v for v in profiles.values() if len(v) > 1] == [[16, 20]]
        distinguish(tied[16], tied[20])
        print("63 verified: 1 of rank 7, 1 of rank 8, 61 of rank 9.", file=sys.stderr)
        print("27 j-degrees, 60 pole profiles. All 12 maps ruled out for 16 and 20.",
              file=sys.stderr)


if __name__ == "__main__":
    main()
