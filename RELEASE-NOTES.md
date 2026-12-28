# Release notes

## v1.2.0 · 28 December 2026

This revision cites Xuchen Zhang's [Theorem 1](https://hexagonmath.org/pdf/2612.06293), which gives the same five-term minimum and equality cases. It explains how to obtain the full list through 5/4, why the finite root counts are exhaustive, and why the endpoint in several variables needs a separate argument.

The theorem statements, tables, verification code, certificate data and expected outputs are unchanged from [v1.1.0](https://doi.org/10.5281/zenodo.25680311). This is a preprint and has not been peer reviewed.

## v1.1.0 · 27 December 2026

The revised preprint corrects the Fourier root phase and the even-even torsion exception. It adds an integer disk certificate and a sharp noncollinear bound that covers the multivariable endpoint. The univariate minimum and fifteen values are unchanged. The new verification package includes all 12,880 cases and supplementary checks.

## v1.0.0

This is the first public version of the preprint *The Mahler measure of integer polynomials with at most five terms*.

* **Theorem 1.** A sharp lower bound: Lehmer's number, for integer polynomials with at most five terms and measure greater than 1, together with the equality cases.
* **Theorem 2.** The complete list of the fifteen measures in (1, 5/4].
* **Corollary 3.** The extension to several variables, including b(5) = log λ_L.
* **Verification.** Exact and interval-arithmetic programs, with expected outputs and a single runner (`verification/run_all.py`).

Status: preprint, not peer reviewed.
