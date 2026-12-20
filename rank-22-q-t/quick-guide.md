# How the two surfaces reach ranks 21 and 22 over $\mathbf Q(T)$

A **section** is a point whose coordinates are rational functions of $T$. Rank counts independent sections. The two constructions use **different sextuples**. Moving to the second gives up one regular quadruple and makes room for two new sections.

| Surface | Distinguished | Pairs | Regular quadruples | Regular quintuples | Extra pair | Total |
|---|---:|---:|---:|---:|---:|---:|
| $E_{21}$ | 1 | 15 | 3 | 2 | 0 | **21** |
| $E_{22}$ | 1 | 15 | 2 | 2 | 2 | **22** |

## Construction in five steps

### 1. Use symmetry to obtain the first 16 points

Start with six distinct nonzero rational functions $d_0,\ldots,d_5$ for which every $1+d_i d_j$ with $i<j$ is a nonzero square. From their elementary symmetric functions $e_i$, set

$$
S=\frac{e_1}2,\quad z=\frac{e_2-S^2}2,\quad J=e_3-2Sz,\quad V=e_4-z^2,\quad W=e_5+J.
$$

Put $\kappa=S^2-4(1+z)$ and form the [symmetric cubic](direct.md#1-common-formulas) $y^2=C(x)$ with

$$
C(x)=\big(S(x+V)-2(1+z)J-2W\big)^2+(x-\kappa)\big((x+V)^2+4e_6x-4JW\big).
$$

At $x=\kappa$ only the square remains. For every unordered pair $a,b$ of entries, take

$$
x_{ab}=\frac{\big((a+b)^2-S(a+b)-ab+z\big)^2}{1+ab}.
$$

Since $(1+ab)C(x_{ab})$ is a square, the same identity gives all 15 pair points.

### 2. For rank 21, use the Piezas sextuple

A subset is regular here when its elementary symmetric functions satisfy $(e_1-e_5)^2=4(1+e_2+e_4)$, with $e_5=0$ for four entries. This identity gives [one further point per subset](direct.md#2-one-abscissa-for-each-regular-subset). [Tito Piezas III’s sextuple](construction.md) supplies three regular quadruples and two regular quintuples, giving **$16+3+2=21$**.

### 3. For rank 22, build a more flexible sextuple

Set $q=p/(p+1)$. On the auxiliary curve

$$
v^2=u(u-1)(u-2pq),\qquad M=\left(q^2,\frac{q^2(2p+1)}{p+1}\right),
$$

double $M$ twice. Use $2M$ and $4M$ to [form three pairs of entries](rank22.md#1-form-the-sextuple). This retains two regular quadruples and two regular quintuples, giving **$16+2+2=20$**.

### 4. Make two more points rational at once

A [search modulo 7 followed by exact lifting](surfaces.pdf#page=8) recovered two distinct $x$-coordinates $x_+,x_-$ interchanged by swapping the first two entries. Both $C(x_\pm)/D$ are squares for the same $D=(p+1)^2+1$. Parametrize the conic $w^2=D$ by

$$
p=\frac{T^2-1}{2T}-1,\qquad w=\frac{T^2+1}{2T}.
$$

Both $y$-coordinates are now rational in $T$, giving **$20+2=22$**. Translate and scale each cubic to $Y^2=X^3+A(T)X+B(T)$.

### 5. Prove independence and then exact rank

Check every point by substitution. Specialize at $T=4$ for $E_{21}$ and $T=2$ for $E_{22}$. A torsion check and full-rank reduction matrices modulo 5 prove independence. Separately, symmetries of the parameter split each rank calculation into quadratic twists. Finite-field upper bounds sum to [$3+4+3+1+5+5=21$](upper.md) and [$11+1+1+9=22$](rank22.md). The matching bounds prove exact rank.

## Limitations

**Why the conic matters.** To stay over $\mathbf Q(T)$, all required square roots must be rational in the same parameter. Step 4 works because both points use one square root and its equation is a conic with a rational point, for instance $(p,w)=(-1/4,5/4)$.

- **Symmetry gives candidates.** Changing the inputs can create duplicates or dependencies. For example, [replacing $2M$ by $-2M$](more22.md) while keeping $4M$ repeats an entry and gives rank at most 18. Check denominators, the discriminant and independence anew.
- **Independent sections can miss generators.** The direct formulas give subgroups of index $2^{16}$ and $2^{17}$ respectively. Use the separately verified [rank-21 basis](../results/rank21_basis.json) and [rank-22 basis](../results/rank22_basis.json) for the full groups.
- **A rational fibre can have a different rank.** Both surfaces are singular at the rational parameters $0,1,-1,\infty$ and smooth at all other rational parameters. By [Silverman’s specialization theorem](specialization.md), all but finitely many rational values preserve independence. Infinitely many fibres therefore have rank **at least** 21 or 22, respectively. Their rank can be higher. The theorem leaves open finitely many smooth exceptions to injectivity.
- **The present family has a limit.** The [family with both auxiliary points free](generic22.md) has generic rank exactly 22. A 23rd independent section would require a special choice where the rank jumps, a change of base, or another construction.
- **The known route to 23 changes the field.** The rank-21 example gains two independent sections over [the genus-three curve](extension.md)
  $$U^2=2(T^8+20T^6-26T^4+20T^2+1).$$
  By Riemann–Hurwitz, every map from the projective line to this curve is constant. No rational substitution can therefore reproduce step 4 for this cover. **Rank 23 over $\mathbf Q(T)$ remains unresolved in this project.**

## Reproduce the calculation

Francesco Naccarato’s rank-20 example inspired the discovery. The [standalone construction](../scripts/simple.py) uses no coefficients or points from it. From the project root, run the first command for the construction and lower bounds, then the second for the arithmetic rank and basis checks.

```sh
sage -python scripts/simple.py
bash scripts/check.sh
```

[Two-page PDF](quick-guide.pdf) · [Full formulas](direct.md) · [Derivation from symmetry and complete proofs](surfaces.pdf#page=7)

