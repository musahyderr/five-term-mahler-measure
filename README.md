# The Mahler measure of integer polynomials with at most five terms

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25564683.svg)](https://doi.org/10.5281/zenodo.25564683)

### 📄 [Read the full paper (PDF)](paper/five-term.pdf)

**Musa Hyder** · Independent Researcher · ORCID [0009-0005-4038-0305](https://orcid.org/0009-0005-4038-0305) · version 1.0.0 · 23 December 2026

Correspondence: musahyder7@gmail.com

This repository contains a mathematical preprint and the programs that verify its finite computations. The preprint has **not been peer reviewed**.

## Results

Let `P` be a nonzero integer polynomial with at most five nonzero coefficients. Its degree, its coefficient sizes and whether it is reducible are all unrestricted.

* **Theorem 1.** If `M(P) > 1`, then `M(P) ≥ λ_L = 1.17628…` (Lehmer's number). Equality holds exactly for `±x^r F(±x^g)` with `F = LΦ₆` or `F = LΦ₁₀`.
* **Theorem 2.** There are exactly fifteen values of `M(P)` in `(1, 5/4]`.
  * Seven of them lie in `(1, 1.23]`.
  * Eight of them lie in `(1, 1.231]`.
  * None lies in `[1.2487, 5/4]`.
* **Corollary 3.** Both statements hold for integer Laurent polynomials in any number of variables, for every interval `(1, T]` with `T < 5/4`. This uses Lawton's specialisation theorem. In the notation of S. Chen, `b(5) = log λ_L`.

No lower bound on the house is assumed, and no Salem hypothesis. Nine of the fifteen values have two or three roots outside the unit circle.

## Contents

| Path | Contents |
|---|---|
| `paper/five-term.tex` | LaTeX source of the preprint |
| `paper/five-term.pdf` | compiled preprint |
| `paper/build.sh`, `paper/build.ps1` | build the PDF (`pdflatex`, two passes) |
| `verification/check.py` | exact finite proof at T = 1.23, Python standard library only |
| `verification/adverse.py` | corrupted copies of `check.py`, each of which must be rejected |
| `verification/direct.py` | dense FLINT cross-check at T = 1.23 |
| `verification/enumerate.py` | independent enumeration: factorisation over Z, Arb enclosures (T = 1.23, 1.231, 5/4) |
| `verification/screen.py`, `base.py` | root squaring with Arb enclosures at T = 5/4 |
| `verification/cutoffs.py` | interval-arithmetic certification of the degree cutoffs |
| `verification/proofcheck.py` | constants of the analytic and resultant sections; the torsion inventory computed two ways |
| `verification/fourterm_torsion.py` | four-term torsion check, d ≤ 80 |
| `verification/run_all.py` | runs everything and compares with `verification/expected/` |
| `SHA256SUMS` | checksums of every file |

## Reproducing the verification

You need Python 3.12 and python-flint 0.9.0. `proofcheck.py` also uses SciPy, for one numerical value that is printed for comparison only.

```
python -m pip install -r requirements.txt
cd verification
python run_all.py
```

The full run takes about 5–10 minutes on a laptop, and `python run_all.py --quick` skips the two slowest runs. Each run must print `OK`, and the last line must read `ALL OUTPUTS MATCH`.

`check.py` and `adverse.py` need only the standard library:

```
python -I -B check.py
python -I -B adverse.py
```

### What is verified

The numbers of finite cases are:

| T | four-term | five-term | signed rows in (1, T] | values |
|---|---|---|---|---|
| 1.23 | 552 | 5,112 | 18 | 7 |
| 5/4 | 680 | 12,200 | 34 | 15 |

The degree cutoffs come from the proved lower bound in Lemma 5, not from a numerical value. Their exact values are printed by `cutoffs.py`. Distinct values have disjoint certified enclosures. Rows are grouped exactly: two rows share a value when they have the same noncyclotomic part up to `x ↦ −x`.

## Building the PDF

```
cd paper
sh build.sh        # or:  powershell -File build.ps1
```

The PDF builds with any TeX Live or MiKTeX installation. It uses the `amsart` class and the `amssymb`, `amsmath`, `booktabs`, `geometry` and `hyperref` packages.

## Citation

Version 1.0.0 is archived on Zenodo with DOI [10.5281/zenodo.25564683](https://doi.org/10.5281/zenodo.25564683). To cite all versions, use the concept DOI [10.5281/zenodo.25564682](https://doi.org/10.5281/zenodo.25564682), which always resolves to the latest version. See also `CITATION.cff`.

```
M. Hyder, The Mahler measure of integer polynomials with at most five terms, preprint, version 1.0.0 (2026),
Zenodo, doi:10.5281/zenodo.25564683.
```

## Licence

The manuscript, LaTeX source and documentation are licensed under CC BY 4.0; the Python and shell scripts under the MIT licence. See `LICENSE`.

## Acknowledgements

I thank Shiwei Chen (Nanjing Tech University) for comments on an earlier proof outline, an independent check of the original finite cases through 1.23, and an observation about the multivariable extension via Boyd–Lawton specialization. That check did not cover the full proof or the extended list up to 5/4.

The author acknowledges the assistance of AI tools in mathematical exploration, verification and manuscript preparation, and takes responsibility for the final content. AI-assisted checks are not peer review.
Authors personal statement: one of the finest and most clean statements i have ever used please be sure to tell me more ideas on this! one step closer to the unsolved 90+ conj.
