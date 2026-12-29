# Rank 9 over $\mathbb Q(t)$ with full rational 2-torsion

All 61 curves have
$E(\mathbb Q(t)) \cong \mathbb Z^9 \oplus (\mathbb Z/2\mathbb Z)^2$.
Each file gives nine independent sections. The checks leave their index
in the free part open. The 61 values of $j(2)$ are pairwise distinct, so
the $j$-functions are distinct with the given parameter.

## Files

The files are numbered by increasing degree of the $j$-map, breaking ties
by original filename. The change of parameter is $x \mapsto t$ throughout
the coefficients and coordinates. The point order and prime lists are unchanged.

| Current files | Original files, in order |
| --- | --- |
| `full2-rank9-0001.json` to `full2-rank9-0005.json` | `full2_rank9_aux02.json` to `full2_rank9_aux06.json` |
| `full2-rank9-0006.json` | `full2_rank9_rational3.json` |
| `full2-rank9-0007.json` to `full2-rank9-0061.json` | `full2_rank9_aux08.json` to `full2_rank9_aux62.json` |

`ainvs` gives $[0,a_2,0,a_4,0]$ for $Y^2=X^3+a_2X^2+a_4X$.
`points` holds the nine $[X,Y]$ pairs. Expressions use `^` for powers.
`primes` lists the good reduction primes used at $t=2$.
`commentary` records the construction, degree and reduction results.

## Reproduce the checks

Run [verify.py](verify.py) with SageMath (tested with 10.9). The first command
checks the complete directory. The second checks one file.

```sh
sage -python verify.py
sage -python verify.py full2-rank9-0001.json
```

To work with a family directly in SageMath, load the curve and points as follows.

```python
import json
from pathlib import Path
from sage.all import EllipticCurve, QQ

data = json.loads(Path("full2-rank9-0001.json").read_text())
K = QQ["t"].fraction_field()
E = EllipticCurve(K, [K(a) for a in data["ainvs"]])
points = [E(K(x), K(y)) for x, y in data["points"]]
```

## Lower bound and torsion

The checker splits the cubic as $X(X-f)(X-g)$ with coprime $f,g\in\mathbb Z[t]$.
It checks each point by clearing denominators in the equation over $\mathbb Q[t]$.
The three distinct roots give the three nonzero 2-torsion points.
The fibre at $t=2$ is smooth. [Specialization there](https://arxiv.org/pdf/1409.7189#page=5)
is injective on torsion,
as is [reduction at each listed odd prime](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf#page=82).
The gcd of the reduction orders is 4, proving the torsion assertion.

For each reduction of order $3m$ with $3\nmid m$, multiply the nine reduced
points by $m$. Their images belong to a cyclic group of order 3. Label the
first nonzero image $1$, its negative $-1$ and the identity $0$. Keep rows
in prime-list order whenever they increase the rank. The resulting $9\times9$
matrix has nonzero determinant modulo 3 in every file. A relation would
therefore have all coefficients divisible by 3. Since there is no 3-torsion,
division by 3 would give another relation, proving independence by descent.

## Upper bound over the function field

Write $K=\mathbb Q(t)$ and $(e_0,e_1,e_2)=(0,f,g)$. The $j$-map is the
degree-six Legendre map composed with $f/g$, so its degree is
$6\max(\deg f,\deg g)>0$. Thus $E(K)$ is
[finitely generated](https://arxiv.org/pdf/0907.0298#page=22).

The [split 2-descent map](https://arxiv.org/pdf/1409.7189#page=4) embeds
$E(K)/2E(K)$ into triples of square classes $b_i=[X-e_i]$ with square
product. At $X=e_i$ replace the zero entry by the product of the other two.
The identity maps to $(1,1,1)$. Take squarefree representatives in
$\mathbb Z[t]$. A prime factor can occur only in a pair $b_i,b_j$, and
then it divides $e_i-e_j$. The three differences are pairwise coprime.
This gives one binary variable $\epsilon_q$ for each distinct prime factor
$q$ of the differences, including constant primes, plus two independent signs.

Suppose a nonconstant $q$ divides $e_i-e_j$ with multiplicity one, and let
$k$ be the remaining index. In the residue field $\mathbb Q[t]/(q)$,

$$
b_k (e_i-e_k)^{\epsilon_q} \quad\text{is a square.}
$$

For a point outside $E[2]$, if $X$ reduces to the double root, at least
one of $X-e_i,X-e_j$ has valuation one. Both valuations are odd by the curve equation, so
$\epsilon_q=1$ and $X-e_k$ reduces to $e_i-e_k$. Otherwise
$\epsilon_q=0$ and $(X-e_i)/(X-e_j)$ reduces to 1, including at poles.
The square product then makes $b_k$ a square in the residue field.
The identity and the three 2-torsion points satisfy the condition directly.

For each odd prime $p\le113$, a simple root of $q$ modulo $p$ lifts by
Hensel's lemma to an embedding of the residue field into $\mathbb Q_p$.
When all factors in the displayed condition are units there, taking their
quadratic characters modulo $p$ gives a necessary linear equation over
$\mathbb F_2$. The checker skips all other cases. For every family the
matrix of these equations has nullity 11. Since the rational 2-torsion
contributes two dimensions, the rank is at most $11-2=9$. The independent
sections attain this bound.
