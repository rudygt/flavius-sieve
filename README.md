# A discrepancy bound for the Flavius Josephus sieve

**Rudy Alvarez** · AI-assisted research preprint · 15 December 2026

[Read the paper](paper.md) · [Run the checks](#reproduction) · [Inspect the Lean proof](lean/Crossings.lean)

Start with the positive integers. Delete every second entry. Renumber what remains, delete every third entry, then every fourth, and continue. How many of the first $N$ integers survive forever?

| Step | Entries still present among the first 15 integers |
|---|---|
| Start | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 |
| Delete every second | 1, 3, 5, 7, 9, 11, 13, 15 |
| Delete every third | 1, 3, 7, 9, 13, 15 |
| Delete every fourth | 1, 3, 7, 13, 15 |
| Delete every fifth | 1, 3, 7, 13 |

All later deletions start beyond these four entries. So $F(15)=4$, where $F(N)$ counts permanent survivors through $N$. The survivor list begins $1,3,7,13,19,27,39,\ldots$ ([OEIS A000960](https://oeis.org/A000960)).

## Result

At each stage, integer division rounds down. Each rounding changes the input to the next stage. The paper studies how those errors accumulate and gives the following estimate for every $\varepsilon > 0$.

```math
F(N) = 2\sqrt{N/\pi} + O_\varepsilon\!\left(N^{13/194+\varepsilon}\right).
```

The [preprint](paper.md) starts from [Andersson’s earlier estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa85/aa8542.pdf#page=1) with error exponent $1/6$. Lemma 7 compares the rounding errors over short blocks with a smooth approximation. Theorem 1 turns estimates for that approximation into a bound for the sieve.

- **Corollary 2** gives the exponent $1/14+\varepsilon$ using the elementary differencing argument in Appendix A.
- **Corollary 3** gives $13/194+\varepsilon$ using [Bourgain’s exponent pair, Theorem 6](https://arxiv.org/pdf/1408.5794#page=20).

These estimates concern the zeroth column of the Tchoukaillon array. The analytic proofs are in the manuscript and await independent review.

## Numerical evidence

The count is an integer. The last two columns show the leading approximation and the signed difference rounded to three decimal places.

| $N$ | $F(N)$ | $2\sqrt{N/\pi}$ | Difference |
|---:|---:|---:|---:|
| $10^{3}$ | 35 | 35.682 | -0.682 |
| $10^{4}$ | 112 | 112.838 | -0.838 |
| $10^{5}$ | 357 | 356.825 | +0.175 |
| $10^{6}$ | 1,128 | 1,128.379 | -0.379 |
| $10^{9}$ | 35,682 | 35,682.482 | -0.482 |
| $10^{12}$ | 1,128,378 | 1,128,379.167 | -1.167 |
| $10^{15}$ | 35,682,482 | 35,682,482.323 | -0.323 |
| $10^{18}$ | 1,128,379,167 | 1,128,379,167.096 | -0.096 |

The [full table](checks/error.log) also summarizes 60,000 reproducible pseudorandom samples across 15 decades from $10^3$ up to $10^{18}$. The observed differences range from about $-3.141$ to $2.007$. Finite samples cannot establish the asymptotic error exponent.

## Reproduction

Run these commands from the repository root with Make and diff installed. The Python scripts use only the Python 3.12 standard library. The formal check uses [Lean via elan](https://lean-lang.org/install/) with the [pinned 4.36.0 toolchain](lean/lean-toolchain).

```sh
make numeric
make formal
```

Run `make check` for both. Run `make large` separately with a C compiler to reproduce the full table and the 60,000 samples. It builds in a temporary directory and takes a few minutes. The numerical targets compare their output with the saved logs. Floating-point results may vary across platforms.

| Check | What it covers |
|---|---|
| [Exact calculations](checks/flavius.py) · [log](checks/flavius.log) | Compare direct deletion and quotient crossings, including skipped levels, integer crossings and exact block discrepancies. |
| [Larger examples](checks/scale.py) · [log](checks/scale.log) | Check the survivor counts through 5,000 by literal deletion, crossing identities at selected values through $10^{12}$ and Lemma 7 on blocks of up to 128 indices. |
| [Exponential sums](checks/sums.py) · [log](checks/sums.log) | Evaluate derivatives in Lemma 8 and sample the sums in Lemma 10 and Proposition A.1. |
| [Large counts](checks/error.c) · [log](checks/error.log) | Batch consecutive stages with the same quotient in equation (3). Check this shortcut against individual updates before computing the table. |
| [Lean](lean/Crossings.lean) | Prove finite count and crossing identities with denominators cleared. The script prints five axiom reports. |

The Lean development allows general deletion phases. The paper uses the last position in each block, corresponding to $a_i=i+2$ with Lean’s zero-based index $i$. The centered identity (4), telescoping bounds (6), discrepancy transfer and analytic estimates remain paper proofs.

## Status and feedback

**AI-assisted research preprint, open for independent review.** AI systems contributed to the derivation, writing, software and internal checks. Corrections, counterexamples and pointers to earlier results are welcome. Please give the section or equation for mathematical comments, or the command, tool versions and observed output for computational issues.

## Citation and licenses

Rudy Alvarez (2026). *[A discrepancy bound for the Flavius Josephus sieve](paper.md).* Research preprint, 15 December 2026.

[CITATION.cff](CITATION.cff) identifies the preprint as the preferred citation and credits the verification software separately.

- The paper, this README and the numerical logs are licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0). Credit Rudy Alvarez, link to the [license](https://creativecommons.org/licenses/by/4.0/) and indicate any changes.
- The Python scripts, C program, Lean proof, toolchain file, Makefile and other repository configuration are licensed under the [MIT License](LICENSE-MIT). Retain the copyright and permission notices in copies or substantial portions of the software.
