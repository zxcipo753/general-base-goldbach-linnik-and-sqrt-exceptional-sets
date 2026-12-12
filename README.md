# Unconditional Square-Root Exceptional Sets and Sublinear General-Base Goldbach–Linnik Bounds

**Peiwei Wu and Qian Peng**  
December 12, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) | [Exact verifier](verify_general_base_goldbach_linnik.py) | [Repository](https://github.com/zxcipo753/general-base-goldbach-linnik-and-sqrt-exceptional-sets)

## Results

For any fixed integer base $b \ge 2$ and fixed $r \ge 1$, the paper gives weighted and unweighted asymptotic formulas for the ordered representations

$$
n=p+p'+b^{k_1}+\cdots+b^{k_r}.
$$

The exponents are positive. Both primes and exponents may repeat. Among the integers $X/2\le n\le X$ with $n\equiv rb\pmod 2$, at most $O_{b,r,\varepsilon}(X^{1/2+\varepsilon})$ are exceptional. The formulas hold for both the truncated and the full exponent range. In base two this improves the exceptional-set exponent in the [2007 result of Languasco, Pintz and Zaccagnini](https://doi.org/10.1112/blms/bdm062).

For every fixed $b$, each sufficiently large even integer is a sum of two primes and exactly $K_*(b)$ positive powers of $b$. Section 10 gives an explicit even choice with $K_*(b)\le (16+o(1))\sqrt b$ as $b$ grows. The following smaller choices follow from the certificates in Section 11.

| Base | Powers | Certified lower bound on the margin |
| ---: | ---: | ---: |
| 3 | 6 | 0.090691 |
| 4 | 8 | 0.117413 |
| 5 | 8 | 0.010795 |
| 6 | 8 | 0.003980 |
| 10 | 10 | 0.054912 |

A cutoff on a single normalized lacunary mean has threshold $b(1-r_b)\to\pi/e$ at the required measure exponent. The construction for large bases uses simultaneous means at frequencies $1,2,4,\ldots$, with repeated exponents realizing their costs.

The proofs are unconditional. The analytic inputs are the published results of Davenport, Heath-Brown, Iwaniec and Pintz cited in the manuscript. The related base-two paper is [*Two primes and five positive powers of two*](https://doi.org/10.5281/zenodo.25114466).

## Reproducing the finite calculations

Run the following command with Python 3.8 or later. Only the standard library is required.

```sh
python3 -B verify_general_base_goldbach_linnik.py
```

The program recomputes the exponent comparisons and subset identities, the numerical transfer bounds, the ternary polygon tests and the five rows of the margin table. All six numerical columns after the base and cost are scaled by one million. The last column uses the bounds before their conversion to that scale. It also checks the one-prime covering calculations for the two finite families in Appendix A. A successful run rejects all 20 negative controls and ends with `PASS`.

The contour, energy, sieve and limiting arguments are proved in the manuscript. The verifier checks the finite arithmetic used in those proofs.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## Citation and license

[Citation metadata](CITATION.cff) records the authors and the release. The manuscript source and verifier are distributed under the [MIT License](LICENSE).
