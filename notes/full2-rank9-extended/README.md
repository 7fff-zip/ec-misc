# 245 rank-nine families with full rational 2-torsion

[Open the article](full2-rank9-extended.pdf) · [LaTeX source](full2-rank9-extended.tex) · [All 247 computations](extended.tsv)

All ranks are generic ranks over Q(x). The comparison allows rational
fractional-linear changes of the base parameter.

| Pages | Contents |
| --- | --- |
| 1–8 | Original construction, rank bounds, torsion and separation |
| 9–12 | Reproduction, rational functions and original 63 substitutions |
| 13–14 | Extended search and the new example 5P + 2R |
| 15–17 | Infinite sequence of pairwise inequivalent families of rank at least nine |
| 18–22 | Certificates for the 184 additional rank-nine families |

The first 63 choices have ranks 7, 8 and then 61 instances of rank 9.
Raising the height cutoff to 440 adds 179 rank-nine families. Five further
individual checks for 9P, 11P, 13P, 15P and 17P give 245 altogether.
The proof for positive multipliers congruent to 3 or 7 modulo 10 gives
a lower bound of nine. It leaves open whether infinitely many have exact
rank nine.

## Run the calculations

Keep all three scripts together. Use SageMath with Python assertions enabled.
The calculations were tested with SageMath 10.9. No archived input data or
other project files are required.

```sh
sage -python reproduce.py
sage -python reproduce.py --all > original-run.tsv
diff -u checks.tsv original-run.tsv
sage -python extend.py --height 440 --odd-through 17 --jobs 4 > extended-run.tsv
diff -u extended.tsv extended-run.tsv
sage -python progression.py
```

Expect no output from either comparison. The long command checks the two
bounds for every row and excludes all 76 possible changes of parameter
for the 11 pairs sharing a pole multiset. It reports the totals on standard
error. Omit `--jobs 4` to run serially. The final command independently
verifies the finite inputs to Appendices E–G, including the order-five
reductions of P, determinant 1 modulo 3, gcd 4 and the degree estimates.

## Recover one family

```sh
sage -python extend.py --index 63 --export fresh63.json
diff -u example63.json fresh63.json
```

The included [example](example63.json) contains T, the five Weierstrass
coefficients, all nine points, column numbers, primes and rank data.
A caret denotes exponentiation. The program writes only to new export
filenames. Family IDs start at zero and point columns start at one.

To select a larger multiple, include it in the search range. For instance,
`sage -python extend.py --odd-through 17 --index 2157` certifies 13P.
For a larger bounded search change `--height`. The program stops if a
required check fails or the bounds do not meet. Each new row requires
its own upper bound.

## How to read the data

- [checks.tsv](checks.tsv) uses the original ordinate signs from Appendix B.
- [extended.tsv](extended.tsv) chooses positive scaled ordinates at x = 2.
  This can change the determinant sign. The ranks, primes used for the
  upper bound and counts of constraints agree on the common 63 indices.
- IDs are positions in the sorted list of admissible tuples. The extended
  table contains 0 through 241 and five isolated higher IDs.
- The column `reduction_primes` records the primes used for the lower
  bound and torsion test. In `poles_degree_x_order`, each entry such as
  `16x2` means a closed pole of degree 16 and order 2. Repetitions matter.
- The columns `variables`, `constraints` and `last_prime` describe the
  descent. Subtract the constraint count and two from the variable count
  to obtain the rank upper bound.

## Rebuild the PDF

The LaTeX source includes all figures and tables. With pdfLaTeX and
the packages in the preamble installed, run the following commands.

```sh
pdflatex -halt-on-error full2-rank9-extended.tex
pdflatex -halt-on-error full2-rank9-extended.tex
```
