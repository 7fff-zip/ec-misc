# Rank 9 over $\mathbb Q(t)$ with cyclic rational 3-torsion

Both curves have
$E(\mathbb Q(t)) \cong \mathbb Z^9 \oplus \mathbb Z/3\mathbb Z$.
Each file gives nine independent sections. Their index in the free part
remains open. Both $j$-maps have degree 240 and their values at $t=7$
differ, so the two $j$-functions are distinct with this parameter.

## Files

Both files retain their original numbers because the $j$-maps have equal degree.
The coefficients, coordinates, point order and prime lists are unchanged.

| Current file | Original file |
| --- | --- |
| [cyclic3-rank9-0001.json](cyclic3-rank9-0001.json) | `0001.json` |
| [cyclic3-rank9-0002.json](cyclic3-rank9-0002.json) | `0002.json` |

The key `aints` is now `ainvs`. It gives $[a,0,b,0,0]$ for the equation

$$
E:\quad Y(Y+aX+b)=X^3.
$$

`points` holds the nine $[X,Y]$ pairs. Expressions use `^` for powers.
`primes` lists good reduction primes for the fibre at $t=7$.
`commentary` records the torsion generator, degree and verification results.

## Reproduce the checks

Run [verify.py](verify.py) with SageMath (tested with 10.9). The first
command checks the complete directory. The second checks one file.

```sh
sage -python verify.py
sage -python verify.py cyclic3-rank9-0001.json
```

To load a family and its sections in SageMath, use

```python
import json
from pathlib import Path
from sage.all import EllipticCurve, QQ

data = json.loads(Path("cyclic3-rank9-0001.json").read_text())
K = QQ["t"].fraction_field()
E = EllipticCurve(K, [K(a) for a in data["ainvs"]])
points = [E(K(x), K(y)) for x, y in data["points"]]
T = E(0, 0)
```

## Lower bound and torsion

The checker verifies that $a,b$ are coprime in $\mathbb Z[t]$ and
substitutes each section into the equation over $\mathbb Q[t]$.
Put $c=a^3-27b$. The discriminant is $b^3c$, and the tangent $Y=0$
meets the curve three times at $T=(0,0)$, so $T$ has order 3.
[Specialization](https://arxiv.org/pdf/1409.7189#page=5) at the smooth
fibre $t=7$ and [reduction at each listed odd prime](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf#page=82)
are injective on torsion. The gcd of the reduction orders is 3 in both
files, so $T$ generates the torsion subgroup.

For each reduction of order $5m$ with $5\nmid m$, multiply the nine
reduced points by $m$. In the resulting cyclic group of order 5, label
the first nonzero image $1$ and its multiples accordingly. Keep rows in
prime-list order whenever they increase the rank. Both $9\times9$ matrices
have determinant 2 modulo 5. Thus every relation has all coefficients
divisible by 5. Since there is no 5-torsion, dividing by 5 gives another
relation. This proves independence by descent.

## Upper bound over the function field

Write $K=\mathbb Q(t)$. The function
$j=a^3(a^3-24b)^3/(b^3c)$ is nonconstant, so $E(K)$ is
[finitely generated](https://arxiv.org/pdf/0907.0298#page=22).
Let $\phi:E\to E'$ be the quotient by $T$ and $\psi$ its dual.
Since $\psi\phi=[3]$, the map $\psi$ sends $E'(K)/\phi E(K)$ onto
$\psi E'(K)/3E(K)$. With one dimension from torsion, the rank $r$ satisfies

$$
r+1=\dim_{\mathbb F_3} E(K)/3E(K)
\leq \dim_{\mathbb F_3} E(K)/\psi E'(K)
   + \dim_{\mathbb F_3} E'(K)/\phi E(K).
$$

We bound the two terms by 9 and 1 using
[3-isogeny descent](https://arxiv.org/pdf/0903.4963#page=4).

### Cube classes on $E$

The first quotient on the right embeds in $K^\times/K^{\times 3}$ by taking the
class of $Y$, with $O$ mapping to $1$ and $T$ to $1/b$.
Indeed, the product of the three ordinates cut out by a line
$Y=mX+n$ with $n\ne0$ is $n^3$. The exceptional values give the same
group law for lines through $T$ or $O$. The kernel consists of points
lifting to the cubic

$$
E':\quad v^3=u^3+auv+b,\qquad \psi(u,v)=(uv,u^3).
$$

For $Y\ne0$ a lift is given by $u^3=Y$ and $v=X/u$. A lift of $T$
requires $v^3=b$. With origin $[1:1:0]$ on the cubic, $\psi$ is a
degree-three isogeny. Its dual kills $T$ since $\psi^*((T)-(O))$ is
the divisor of $u$.

At any prime of $\mathbb Z[t]$ away from $b$, the valuation of $Y$ is
a multiple of 3. At a pole the valuations of $X,Y$ are $-2h,-3h$.
For integral coordinates, if $Y$ vanishes modulo the prime then so does
$X$, making $Y+aX+b$ a unit. Thus a class is represented by
$\prod_{q\mid b}q^{e_q}$ with one exponent in $\mathbb F_3$ per distinct
prime factor, including constant primes. The sign is a cube.

The checker proves $c$ irreducible over $\mathbb Q$. In the residue
field $\mathbb Q[t]/(c)$ this representative must be a cube. Write
$k=a/3$, so $b=k^3$ there. The node is $(-k^2,k^3)$, and a line of
slope $s$ through the node has third intersection with $Y=(s+k)^3$.
At a zero of $Y$, use $1/(Y+aX+b)$ for the class. At a pole, use
$Y/(Y/X)^3$, which reduces to 1.

For each prime $p\equiv1\bmod 3$ up to 421, a simple root $s$ of $c$
modulo $p$ lifts by Hensel's lemma to an embedding of $\mathbb Q[t]/(c)$
into $\mathbb Q_p$. When all $q(s)$ are nonzero modulo $p$, writing
$q(s)^{(p-1)/3}=\zeta^{d_q}$ for a fixed primitive cube root $\zeta$
in $\mathbb F_p$ gives the necessary equation $\sum_q d_q e_q=0$
over $\mathbb F_3$. The checker skips all other cases.

| File | Rows | Columns | Matrix rank | Nullity |
| --- | ---: | ---: | ---: | ---: |
| `0001` | 40 | 18 | 9 | 9 |
| `0002` | 24 | 19 | 10 | 9 |

### Cube classes on $E'$

Over $L=K(\omega)$ with $\omega$ a primitive cube root of unity, put
$\ell_i=v-\omega^i u-\omega^{2i}a/3$. The change of coordinates

$$
X'=\frac{c}{3\ell_0},\qquad Y'=\frac{c\omega\ell_1}{\ell_0}
$$

gives $Y'(Y'+3aX'+c)=X'^3$. The three points at infinity on the
cubic become $O,(0,0),(0,-c)$, the kernel of $\psi$. Thus the same
descent embeds $E'(L)/\phi E(L)$ into cube classes via $Y'$.
Restriction from $K$ is injective on this quotient since taking the
trace back multiplies by 2 and the quotient is killed by 3.

For points over $K$, conjugation sends $Y'$ to $-Y'-3aX'-c$,
so its norm is $-X'^3$. Only factors of $c$ in $\mathbb Q(\omega)[t]$
can contribute nonconstant classes. Since $c$ is irreducible over
$\mathbb Q$, there are at most two such factors. The norm
condition forces their exponents to be opposite, or zero for a single
factor. This leaves at most one dimension.

Finally, $b(1)=0$ and $c(1)\ne0$. At $t=1$ the new model has
$(3a)^3-27c=729b=0$, so the same nodal calculation forces any constant
class to be a cube in $\mathbb Q(\omega)$. This proves the second bound.
Hence $r+1\leq9+1$, and the nine independent sections attain rank 9.
