# Rank 5 over $\mathbb Q(t)$ with cyclic rational 5-torsion

The curve has
$E(\mathbb Q(t)) \cong \mathbb Z^5 \oplus \mathbb Z/5\mathbb Z$.
The five listed sections generate a subgroup of index 12 modulo torsion.
The checker computes a [basis for the free part](#a-basis-for-the-free-part)
from them. The $j$-map has degree 144.

## Files

[cyclic5-rank5-0001.json](cyclic5-rank5-0001.json) was originally
`0001.json`. The coefficients, coordinates, point order and prime list
are unchanged.

`ainvs` gives $[1-b,-b,-b,0,0]$ for the equation

$$
E:\quad Y^2+(1-b)XY-bY=X^3-bX^2.
$$

`points` holds the five $[X,Y]$ pairs. The coefficients and coordinates
are rational functions of $t$ with `^` for powers. `primes` lists good
reduction primes for the fibre at $t=4$. `commentary` records the torsion
generator, degree and verification results.

## Reproduce the checks

Run [verify.py](verify.py) with SageMath (tested with 10.9). The first
command checks the complete directory. The second checks the named file.

```sh
sage -python verify.py
sage -python verify.py cyclic5-rank5-0001.json
```

To load the curve and its sections in SageMath, use

```python
import json
from pathlib import Path
from sage.all import EllipticCurve, QQ

data = json.loads(Path("cyclic5-rank5-0001.json").read_text())
K = QQ["t"].fraction_field()
E = EllipticCurve(K, [K(a) for a in data["ainvs"]])
points = [E(K(x), K(y)) for x, y in data["points"]]
T = E(0, 0)
```

To obtain a basis for the free part from the five sections, run

```python
from verify import free_basis

basis = free_basis(points)
```

## Lower bound and torsion

The checker substitutes all five sections into the equation over
$K=\mathbb Q(t)$ and verifies that $T=(0,0)$ has order 5.
The discriminant is $b^5(b^2-11b-1)$. At $t=4$ we have
$b=-82225/2952$, so the fibre is smooth.
[Specialization there](https://arxiv.org/pdf/1409.7189#page=5) and
[reduction at each listed odd prime](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf#page=82)
are injective on torsion. The reduction orders have gcd 5, so $T$
generates the torsion subgroup.

For each reduction of order $7m$ with $7\nmid m$, multiply the reduced
points by $m$. Their images lie in a cyclic group of order 7. Label the
first nonzero image $1$ and its multiples accordingly.

| Prime | Reduction order | Row modulo 7 |
| ---: | ---: | --- |
| 17 | 25 | — |
| 19 | 20 | — |
| 67 | 70 | `1 2 1 4 2` |
| 307 | 315 | `1 5 2 1 6` |
| 367 | 385 | `1 0 5 5 5` |
| 401 | 385 | `1 3 5 2 1` |
| 599 | 630 | `0 1 1 5 2` |

The determinant of these five rows is 3 modulo 7. Every relation therefore
has all coefficients divisible by 7. Since there is no 7-torsion, dividing
by 7 gives another relation. This proves independence by descent.

## Upper bound over the function field

The $j$-map is nonconstant, so $E(K)$ is
[finitely generated](https://arxiv.org/pdf/0907.0298#page=22).
Let $\phi:E\to E'$ be the quotient by $T$ and $\psi:E'\to E$ its dual.
We show that $E(K)/\psi E'(K)$ has dimension at most 6 over $\mathbb F_5$
and that $E'(K)=\phi E(K)$. Since $\psi\phi=[5]$, this gives

$$
\operatorname{rank} E(K)+1
=\dim_{\mathbb F_5} E(K)/5E(K)\leq 6,
$$

where the extra dimension comes from $T$.

### Fifth-power classes on $E$

The [5-isogeny descent map](https://www.dpmms.cam.ac.uk/~taf1000/papers/jemspaper.pdf#page=6)
(Fisher, Lemma 1.4 and equation (9)) embeds $E(K)/\psi E'(K)$ in
$K^\times/K^{\times 5}$ by taking the class of

$$
f(P)=(X+1)Y-X^2,\qquad P=(X,Y).
$$

The curve equation gives $f(P)f(-P)=-X^5$. Thus $f$ has its only
zero at $T$ and its only pole at $O$, of order 5. Its leading coefficient
in the parameter $X/Y$ at $O$ is 1. These divisor and normalization
conditions give the same descent map over any extension of $K$.
The identity maps to $1$ and $T$ to $1/b$ since $f(-T)=b$.

Write $b=A/B$ with coprime $A,B\in\mathbb Z[t]$ and put
$C=A^2-11AB-B^2$. For $P$ other than $O,T$, the valuation of $f(P)$
at any prime of $\mathbb Z[t]$ away from $AB$ is a multiple of 5.
At a pole, $X,Y$ have valuations $-2h,-3h$, so $f$ has valuation $-5h$.
For integral coordinates, if $f(P)$ vanishes modulo the prime, then
$X$ and $Y$ both vanish, making $f(-P)$ a unit. The product identity
gives the claim.

Thus each class has a representative $\prod_{q\mid AB}q^{e_q}$.
There are 19 distinct primes $q$, including the constants 2 and 3.
Each exponent lies in $\mathbb F_5$ and the sign is a fifth power.

The checker proves $C$ irreducible over $\mathbb Q$. In the residue
field $\mathbb Q[t]/(C)$ put $u=(b-3)/5$. Then $u^2=u+1$ and $b=u^5$.
On the reduced curve, substitution gives

$$
f(X,Y)=\left(\frac{Y-u^3 X}{X+u^4}\right)^5
\qquad (X\ne -u^4).
$$

At $X=-u^4$ the only ordinate is $-u^7$ and $f=u^{10}$. For a section
reducing to $T$, the representative $1/f(-P)$ reduces to $1/b=u^{-5}$.
At a pole, $f(P)(X/Y)^5$ reduces to 1. Hence the representative
supported on $AB$ must reduce to a fifth power modulo $C$.

For $p=211,251$, each simple root $s$ of $C$ modulo $p$ lifts by
Hensel's lemma to an embedding of the residue field into $\mathbb Q_p$.
When every $q(s)$ is nonzero, fix a primitive fifth root $\zeta$ in
$\mathbb F_p$ and write $q(s)^{(p-1)/5}=\zeta^{d_q}$. This gives the
necessary equation $\sum_q d_q e_q=0$ over $\mathbb F_5$. Each prime
gives 12 rows. The resulting $24\times19$ matrix has rank 13, leaving
at most six dimensions.

### Lifting points of $E'$ through $\phi$

Given $Q\in E'(K)$, choose $P$ with $\phi(P)=Q$. The map
$\sigma\mapsto\sigma P-P$ is a homomorphism into $\langle T\rangle$
because $T$ is rational. If $P$ is not rational over $K$, then
$K(P)/K$ is cyclic of degree 5. It stays so after adjoining a primitive
fifth root of unity $\zeta$ since $L=\mathbb Q(\zeta)$ has degree 4.
Choose the generator $\sigma$ sending $P$ to $P+T$.

By [Kummer theory](https://stacks.math.columbia.edu/tag/09I6),
$L(t)(P)=L(t)(w)$ with $\sigma w=\zeta w$ and $w^5=d\in L(t)$.
Extend complex conjugation on $L$ to fix $K(P)$. It commutes with
$\sigma$, so $w\bar w\in L(t)$ and $d\bar d$ is a fifth power.

At finite places away from $ABC$, the curve has good reduction.
Inertia fixes the reduction of $P$, and the five translates by $T$
have distinct reductions. Thus there is no ramification and the
valuation of $d$ is a multiple of 5.

Every nonconstant irreducible factor of $ABC$ over $\mathbb Q$ has
a real root, as the checker verifies. Over $L$ the monic factor
containing that root is fixed by complex conjugation. All its conjugates
are fixed too because $\operatorname{Gal}(L/\mathbb Q)$ is abelian.
At each such factor $v(d\bar d)=2v(d)$, so again $5\mid v(d)$.

Consequently $d$ is constant up to a fifth power in $L(t)$, and the
extension only enlarges the constant field. Then $\sigma$ preserves
the valuation at $t=0$. But the descent class of $\sigma P=P+T$ differs
from that of $P$ by $1/b$, whose valuation is $-1$ because $b$ has a
simple zero there. This contradicts equality of the valuations modulo 5.
Thus every $Q$ lifts over $K$, completing the rank bound.

## A basis for the free part

Write $P_1,\ldots,P_5$ for the sections in file order. The function
`free_basis` finds sections $Q_i$ over $K$ and checks the divisions in

$$
2Q_1=P_1+P_3,\quad 2Q_2=P_2+P_4,\quad
Q_3=P_3,\quad Q_4=P_4,\quad 3Q_5=P_3-P_4+P_5.
$$

These divisions are unique because there is no 2- or 3-torsion.
The change of generators has determinant 12. It remains to show that
the $Q_i$ generate the full free part.

In coordinates $U=B^2X$, $V=B^3Y$, the discriminant is $A^5B^5C$.
The checker verifies that $A,B$ have degrees 11 and 12 and that $AB$
is squarefree over $\mathbb Q$. The simple roots of $C$ give fibres
of type $I_1$. At the roots of $AB$ the cubic has a node and the
discriminant has order 5, giving type $I_5$. The same holds at infinity
in coordinates $t^{-24}U,t^{-36}V$. Thus the only reducible geometric
fibres are of type $I_5$.

Use the [height pairing of Schütt and Shioda, §11.8](https://arxiv.org/pdf/0907.0298#page=51).
For a nonzero section $P$ with $U(P)=N/D$ in lowest terms, put

$$
H(P)=\max(\deg N,24+\deg D)=24+2(P\cdot O).
$$

Indeed, each local pole order of the minimal abscissa is twice the
intersection multiplicity with $O$. The minimal discriminant has degree
144, so $\chi=12$. The height $h(P)=\langle P,P\rangle$ is $H(P)$
minus the fibre corrections. On an $I_5$ fibre the correction for
component $i$ is $i(5-i)/5$. Since $4P$ meets component $-i$ modulo 5,
its correction is the same. Hence

$$
h(P)=\frac{H(4P)-H(P)}{15}.
$$

The checker recovers the Gram matrix $G$ of the $Q_i$ by polarization.
Five times the pairing is integral on the whole free part, so the
square of the remaining index divides
$\det(5G)=2^6\cdot3\cdot5^2\cdot11^3$. Only 2, 5 and 11 can divide
the index.

For $\ell=2,11$, repeat the projection test at $t=4$ with reductions
of order $\ell m$ where $\ell\nmid m$. The determinants show that the
$Q_i$ are independent modulo $\ell$ in the free part, so $\ell$ cannot
divide the remaining index.

| $\ell$ | Auxiliary primes | Determinant modulo $\ell$ |
| ---: | --- | ---: |
| 2 | 7, 29, 43, 67, 223 | 1 |
| 11 | 47, 193, 197, 347, 367 | 10 |

For 5, take the valuations of $1/b,f(Q_1),\ldots,f(Q_5)$ at the
nonconstant irreducible factors of $A$. The matrix has rank 6 modulo 5,
so the five sections together with $T$ are independent modulo $5E(K)$.
This excludes the last possible prime and proves the index claim.
