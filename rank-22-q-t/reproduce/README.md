# Rebuild the elliptic surfaces over $\mathbf Q(T)$

Each surface has a self-contained Python file. Keep just the file for the example you want, or keep all ten files with [reproduce_all.py](reproduce_all.py) for a complete run.

## 1. Run one file

From this directory, use Python 3.10 or newer with `gmpy2` 2.2 or newer. The dependency is declared inside each script. With `uv`, run

```sh
uv run rank22_degree3072.py
```

With `gmpy2` already installed, the equivalent command is

```sh
python3 rank22_degree3072.py
```

The scripts run offline once the dependency is available. To reproduce all ten surfaces, run `uv run reproduce_all.py` or `python3 reproduce_all.py`. Output goes into `rebuilt/`. Use `--output DIR` for another location, `--check` to verify in memory, `--original-only` to omit bases and fibres, or `--jobs 4` to use four workers. A rerun preserves existing files and stops if their contents differ.

## 2. Pick the surface

The degree is the degree of the $j$-map. The two degree-504 parametrizations have separate programs. The rank-22 rows use multiples of the same auxiliary point $M$.

| Rank | Degree | Python file | Input | Full basis included |
|---:|---:|---|---|:---:|
| 22 | 1344 | [rank22_degree1344.py](rank22_degree1344.py) | $2M,4M$ | Yes |
| 22 | 2048 | [rank22_degree2048.py](rank22_degree2048.py) | $2M,-4M$ | Yes |
| 22 | 2496 | [rank22_degree2496.py](rank22_degree2496.py) | $-2M,-4M$ | Yes |
| 22 | 3072 | [rank22_degree3072.py](rank22_degree3072.py) | $2M,6M$ | Yes |
| 21 | 312 | [rank21_degree312.py](rank21_degree312.py) | Piezas sextuple | Yes |
| 21 | 288 | [rank21_degree288.py](rank21_degree288.py) | Regular subsets | — |
| 21 | 504 | [rank21_degree504.py](rank21_degree504.py) | First parametrization | — |
| 21 | 504 | [rank21_degree504b.py](rank21_degree504b.py) | Second parametrization | — |
| 21 | 792 | [rank21_degree792.py](rank21_degree792.py) | Regular subsets | — |
| 20 | 1656 | [rank20_degree1656.py](rank20_degree1656.py) | Second sign of the recovered quartic | — |

The nine rank-21 and rank-22 scripts start with rational functions. The historical rank-20 example starts with the quartic recovered from Francesco Naccarato’s input and 20 modular solutions. These data are inside its file. The original degree-1608 input is a separate curve.

## 3. Read the output

For the degree-3072 surface, the program writes four files.

| File | Meaning |
|---|---|
| `rank22_degree3072.json` | The Weierstrass equation and 22 original independent sections over $\mathbf Q(T)$ |
| `rank22_degree3072_basis.json` | The same equation with a full polynomial Mordell–Weil basis |
| `rank22_degree3072_basis.txt` | Integer matrix $V$. Row $i$ writes the $i$th original section as $\sum_j V_{ij} B_j$ in the basis. |
| `rank22_degree3072_T2.json` | The original sections evaluated at $T=2$, giving a rational curve of rank at least 22 |

The degree-312 and degree-1344 models use the shorter names `rank21.json` and `rank22.json` and corresponding `_basis` files. Their rational examples use the basis at $T=4$ and $T=2$ respectively. The other three rank-22 rational examples use the original sections at $T=2$. The full run produces 20 JSON files and five transition matrices.

All JSON data use the same four fields. In `ainvs` the entries are $0,0,0,A,B$ for $Y^2=X^3+AX+B$. The `points` field contains coordinate pairs. The `primes` field records a torsion test followed by independent reduction rows. The `commentary` field describes the model. Numeric entries are strings, and `^` denotes a power.

## 4. Know what the checks prove

Each program verifies exact polynomial identities, proves independence by good reductions of a smooth rational fibre and compares the rebuilt JSON data with stored SHA-256 digests. The five programs with bases also verify the signed relations on the indicated fibre and compute the index of the original sections.

## 5. Verify the exact rank and generation

The small ZIP includes a separate `checks/` directory. Keep this directory intact to verify the generated files. The checkers need only the Python standard library. They can also use `gmpy2` to speed up large integer products. Run the desired command after generating the corresponding files in `rebuilt/`.

```sh
python3 checks/verify_all.py 3072
python3 checks/verify_all.py
```

The first command verifies the degree-3072 surface. The second runs the rank checks for all ten and saturation checks for the five bases. Use `--input DIR` for another data directory. You can pass several degrees, including `504b`, or use `--list` to show the planned checks. In the full research package the corresponding command from the project root is `python3 scripts/verify_all.py --input rebuilt`. Omitting `--input` in the full package checks the supplied `results/` directory.

The `--check` option in a construction program checks its own output. The commands above also compute upper bounds, and for each basis they test possible prime divisors of its index. These proof calculations take substantially longer than reconstruction and use multiple processes. Run them on a little-endian machine with Python 3.10 or later. They were tested on Linux. For the mathematical arguments behind the checks see the full report in the research package.

A specialized curve can have higher rank, and a basis over $\mathbf Q(T)$ need not generate the entire group on a rational fibre. Changing the auxiliary multiples requires fresh checks and can produce dependent points.

