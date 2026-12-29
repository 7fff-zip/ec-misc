"""Finite witnesses for the infinite rank-at-least-nine progression.

Run with sage -python progression.py. The argument extending these finite
checks to all positive n congruent to 3 or 7 modulo 10 is in the supplement.
"""

from math import gcd as integer_gcd
from sage.all import EllipticCurve, GF, QQ, ZZ, gcd, lcm, matrix, PolynomialRing
import reproduce as base


# (prime, value of x). All have good reduction and P of order exactly five.
PLACES = [(79, 40), (79, 6), (101, 38), (227, 221), (373, 340),
          (373, 339), (397, 332), (461, 334), (577, 575), (757, 297)]


def residue_function(p, a):
    """Reduce only fractions that are regular at the indicated closed point."""
    field = GF(p)

    def value(u):
        u = base.K(u)
        top, bottom = u.numerator(), u.denominator()
        mult = lcm(top.denominator(), bottom.denominator())
        top, bottom = mult*top, mult*bottom
        content = gcd(top.list()+bottom.list())
        top, bottom = top/content, bottom/content
        assert top.denominator() == bottom.denominator() == 1
        assert field(bottom(a)) != 0
        return field(top(a))/field(bottom(a))

    return value


def unscaled_points(t):
    F, G = base.F(t), base.G(t)
    points = []
    for X in base.nine(t):
        square = X*(X-F)*(X-G)
        Y = square.sqrt()
        if Y.numerator().leading_coefficient()*Y.denominator().leading_coefficient() < 0:
            Y = -Y
        assert Y and Y**2 == square
        points.append((X, Y))
    return F, G, points


def check_reductions(P):
    Q = 3*P
    T = base.z*Q[1]/Q[0]
    assert T == base.triple_formula()
    F, G, points = unscaled_points(T)
    orders, rows = [], []
    print("p\tx\tP_xi\tP_eta\torder_E\trow_mod_3")
    for p, a in PLACES:
        assert ZZ(p).is_prime()
        red = residue_function(p, a)
        field = GF(p)
        # Integral coefficients and unit denominators for the two cubics,
        # the slope T and all the abscissae at the original point 3P.
        assert all(red(h) for h in (base.a, base.b, base.c, base.d, base.e,
                                     base.r, base.s, base.z, base.delta, 1-base.delta))
        delta = red(base.delta)
        D = EllipticCurve(field, [0, 1+delta, 0, delta, 0])
        U = D(red(P[0]), red(P[1]))
        assert U and 5*U == D(0)
        V = 3*U
        assert V and V[0] and V == D(red(Q[0]), red(Q[1]))
        t = red(base.z)*V[1]/V[0]
        assert t == red(T)
        r, s, c = red(base.r), red(base.s), red(base.c)
        assert -c not in (r, s) and t not in (r, -r, s, -s)
        assert all(red(h) for h in (*base.H(-base.c), base.F(base.s)))
        f, g = red(F), red(G)
        assert f*g*(f-g)
        E = EllipticCurve(field, [0, -f-g, 0, f*g, 0])
        images = [E(red(X), red(Y)) for X, Y in points]
        N = int(E.cardinality())
        orders.append(N)
        line = "-"
        if N % 3 == 0 and N % 9 != 0:
            projected = [(N//3)*B for B in images]
            generator = next(B for B in projected if B)
            assert 3*generator == E(0)
            row = [(E(0), generator, -generator).index(B) for B in projected]
            rows.append(row)
            line = "".join(map(str, row))
        print(p, a, U[0], U[1], N, line, sep="\t")
    A = matrix(GF(3), rows)
    assert A.nrows() == A.ncols() == 9 and A.det()
    assert integer_gcd(*orders) == 4
    print("Determinant modulo 3 =", A.det(), "and gcd of orders = 4.")


def degree(u):
    return max(u.numerator().degree(), u.denominator().degree())


def check_degrees(P):
    # The duplication map and the map from xi to the Legendre ratio.
    xi = PolynomialRing(base.K, "u").fraction_field().gen()
    d = base.delta
    dup = (xi**2-d)**2/(4*xi*(xi+1)*(xi+d))
    assert degree(d) == 36 and degree(dup) == 4
    assert dup(P[0]) == (2*P)[0]
    assert dup((8*P)[0]) == (16*P)[0]
    assert degree((16*P)[0]) == 2048

    A, B = base.c**2-base.b**2, base.c**2-base.a**2
    z2 = base.z**2
    coeffs = [A*z2, A*(z2*(1+d)-base.a**2), A*z2*d,
              B*z2, B*(z2*(1+d)-base.b**2), B*z2*d]
    common = lcm([u.denominator() for u in coeffs])
    forms = [base.polys(common*u) for u in coeffs]
    factor = gcd(forms)
    degrees = [int((h//factor).degree()) for h in forms]
    assert degrees == [48, 47, 46, 48, 47, 46]
    a, b, c, e, f, g = coeffs
    ratio = (a*xi**2+b*xi+c)/(e*xi**2+f*xi+g)
    assert degree(ratio) == 2
    T = base.triple_formula()
    assert ratio((3*P)[0]) == base.F(T)/base.G(T)
    assert degree(ratio((3*P)[0]))*6 == 768

    # The height inequalities in the supplement give the following constants.
    loss = (2*4-1)*72//3
    gain = 72//3
    lower = QQ(2048-loss)/256
    separation = 2*lower*(7**2-3**2)-2*(loss+gain)-4*max(degrees)
    assert lower == QQ(235)/32 and separation == QQ(23)/2
    print("Degree of delta = 36, height of xi(16P) = 2048.")
    print("Coefficient degrees =", degrees)
    print("Normalized height at least", lower, "and degree gap at least", separation)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use SageMath with Python assertions enabled.")
    base.check_construction()
    P = base.auxiliary_points()[0]
    check_reductions(P)
    check_degrees(P)
