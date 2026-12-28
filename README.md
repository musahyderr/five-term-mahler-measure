# The Mahler measure of integer polynomials with at most five terms


### 📄 [Read the full paper (PDF)](paper/five-term.pdf)

**Musa Hyder** · Independent Researcher · ORCID [0009-0005-4038-0305](https://orcid.org/0009-0005-4038-0305) · version 1.2.0 · 28 December 2026

Correspondence: musahyder7@gmail.com

This repository contains a mathematical preprint and the programs that verify its finite computations. The preprint has **not been peer reviewed**.

## Results

Let `P` be a nonzero integer polynomial with at most five nonzero coefficients. Its degree, its coefficient sizes and whether it is reducible are all unrestricted.

* **Theorem 1.** If `M(P) > 1`, then `M(P) ≥ λ_L = 1.17628…` (Lehmer's number). Equality holds exactly for `±x^r F(±x^g)` with `F = LΦ₆` or `F = LΦ₁₀`.
* **Theorem 2.** There are exactly fifteen values of `M(P)` in `(1, 5/4]`.
  * Seven of them lie in `(1, 1.23]`.
  * Eight of them lie in `(1, 1.231]`.
  * None lies in `[1.2487, 5/4]`.
* **Corollary 3.** The classification through 5/4 extends to integer Laurent polynomials in any number of variables. Proposition 11 determines the least positive logarithmic measure for noncollinear support. In Chen’s notation, `b(5) = log λ_L`.

No lower bound on the house is assumed, and no Salem hypothesis. Nine of the fifteen values have two or three roots outside the unit circle.

## Related work

Xuchen Zhang, [*A sharp Mahler measure bound for integer polynomials with at most five nonzero terms*](https://hexagonmath.org/pdf/2612.06293), Theorem 1, obtains the same minimum and equality cases. Here the classification continues through 5/4 and includes Laurent polynomials in several variables. Section 9 discusses the overlap and earlier results.

## Reproduce the revised paper

Download the [verification package](verification/Hyder-five-term-reproducibility.zip) and extract it into an empty folder. From that folder run

    python -I -S -B check.py

Python 3.10 or later is sufficient. The expected final line is

    PASS 12880 cases, 34 signed rows, 15 disjoint values

The package includes the matching PDF and source, exact checks, both tables, expected outputs and supplementary checks. Its README explains dependencies and proof scope. Use the check.py inside the ZIP for the complete classification. The separate scripts directly under verification/ reproduce version 1.0.0.

## Build and verify

Run pdfLaTeX three times on [five-term.tex](paper/five-term.tex) in the paper directory. From the repository root run `sha256sum -c SHA256SUMS` to check the distributed files before rebuilding.

## Citation

Musa Hyder, *The Mahler measure of integer polynomials with at most five terms*, revised preprint, version 1.2.0 (28 December 2026).

[Zenodo version 1.1.0](https://doi.org/10.5281/zenodo.25680311) contains the same verification programs, certificate data and expected outputs. [Zenodo version 1.0.0](https://doi.org/10.5281/zenodo.25564683) predates the revised certificate and multivariable argument.

## Licence

The manuscript, LaTeX source and documentation are licensed under CC BY 4.0; the Python and shell scripts under the MIT licence. See `LICENSE`.

## Acknowledgements

I thank Shiwei Chen (Nanjing Tech University) for comments on an earlier proof outline, an independent check of the original finite cases through 1.23, and an observation about the multivariable extension via Boyd–Lawton specialization. That check did not cover the full proof or the extended list up to 5/4.

The author used AI tools for mathematical exploration, proof development, programming, verification and manuscript preparation, and takes responsibility for the final content.

Comments and suggestions about the argument are welcome. The result concerns polynomials with at most five terms. Lehmer's problem in general remains open.
