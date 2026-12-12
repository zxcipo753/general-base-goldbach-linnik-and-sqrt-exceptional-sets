# Unconditional Multi-Base and Shifted Goldbach–Linnik Theorems, Square-Root Exceptional Sets, and the Cost of Simultaneous Fourier Contraction

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)

December 12, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.tex) · [Exact verifier](verify_general_base_goldbach_linnik.py) · [Citation](CITATION.cff)

## Square-root exceptional sets

For fixed integer bases $b_i\ge 2$, $r\ge 1$ and positive exponents, we count ordered representations

$$
n=p_1+\epsilon p_2+\sum_{i=1}^r\sigma_i b_i^{k_i},\qquad p_1,p_2\le X.
$$

Bases, exponents and primes may repeat. Admissibility means $n\equiv\sum_i b_i\pmod 2$. Theorem 1 gives simultaneous asymptotics with logarithmic prime weights and without weights outside $O_{\mathbf b,\boldsymbol\sigma,\delta}(X^{1/2+\delta})$ admissible targets for every $\delta>0$.

- For sums, all shifts are positive and $X/2\le n\le X$.
- For differences, the shifts have arbitrary signs and $-X\le n\le X$. The error is relative on $|n|\le(1-\eta)X$ for fixed $0<\eta<1$.

Both the short exponent box ending at $\lfloor\log_b X-\sqrt{\log_b X}\rfloor$ and the full box ending at $\lfloor\log_b X\rfloor$ are covered. Differences also allow powers through $2X$. Opposite shifts of the same base can cancel for infinitely many exponent pairs, so the signed difference count needs a finite box.

Writing $h=n-\sum_i\sigma_i b_i^{k_i}$, the weighted main term sums the Goldbach singular series at $h$ times $\max(h,0)$ for sums or $\max(X-|h|,0)$ for differences. The ordinary main term divides this by $(\log X)^2$.

Accepting the external Dirichlet zero-line input and [Droll's two-sided estimate (Theorem 4.4(2), (2.2) and §11)](https://hexagonmath.org/2611.01394) gives $O_\varepsilon(X^{1/3+\varepsilon})$ exceptions for shifted sums by translation, but does not yield the sharp-cutoff prime-difference formula. [Droll's separate four-power result (Theorems 1.1 and 2.1)](https://doi.org/10.5281/zenodo.24658988) also uses that input. Our proofs use neither GRH nor an external zero-line theorem.

## Pointwise representations

Theorem 2 is unconditional for both prime orientations. For each sufficiently large admissible $n$, the primes are below $n$ for sums and below $(1+\eta)n$ for differences for any fixed $\eta>0$. One additional positive power suffices for the difference cutoff $p_i\le n$.

| Base | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All positive or all negative | 6 | 6 | 7 | 8 | 8 | 9 | 10 | 10 | 10 | 11 |
| Every split using both signs | 5 | 5 | 5 | 6 | 6 | 6 | 7 | 7 | 7 | 8 |

For positive shifts the following mixed prescriptions suffice.

| Bases | Multiplicities |
| --- | --- |
| $(2,3)$ | $(4,2)$ |
| $(2,5)$ | $(4,2)$ |
| $(3,5)$ | $(4,4)$ |
| $(2,3,5)$ | $(3,1,2)$ |

For twelve distinct bases start with $(2,3,5,6,7,10,11,12,13)$ and append $(14,17,23)$ for odd targets or $(15,17,23)$ for even targets. Use one power per base with any prescribed signs. The first 13, first 14 and all 40 non-perfect-powers in $[2,50]$ also work for odd, even and even targets, respectively. The positive forty-base sum proves [Kong's theorem](https://doi.org/10.3934/fcnt.2026013) without GRH.

For every fixed base $b$, Section 10 gives an explicit even count $K(b)\le(2.45+o(1))\sqrt b$ for every prescribed sign split as $b\to\infty$.

## Cost of simultaneous Fourier contraction

For $0<H<1$, Theorem 3 bounds the cost of contracting a convex combination of products of lacunary means to $H$ outside a set of measure $O_b(X^{-1/2-\kappa_b})$ for some $\kappa_b>0$. A frequency $j$ costs $|j|$. The necessary cost is at least $(2\log(1/H)-o(1))\sqrt b$. Real nonnegative exponents of the moduli attain the leading constant, which is $2\log 3$ at $H=1/3$. The bound concerns this Fourier estimate only.

## Reproducing the finite calculations

Use Python 3.8 or later with the standard library.

```sh
python3 -B verify_general_base_goldbach_linnik.py
```

A successful run reports `AST 0/0/0/0`, rejects 23 semantic negative controls and ends with `PASS`. It checks the density and subset arithmetic, the transfer bounds including all 113 binary supporting planes, and the large-base bound $2.443051$. It checks the common signed factors and the additional unit-frequency letter in each residual word, then compares all 13 trace ceilings, 6 radial rows and 29 rounded margins with the manuscript values.

The final tables report lower bounds for the rational contribution, upper bounds for the complementary integral and lower bounds for the gap, in millionths. The verifier tests the gap before rounding it down. The analytic estimates, limit arguments and optimality in the real relaxation are proved in the manuscript.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## License

The manuscript source and verification program are available under the [MIT License](LICENSE).
