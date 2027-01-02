# Verifying the finite certificates

The [main driver](run_checks.py) runs five programs. To inspect just one result, run its command below from the repository root. Python 3.9 or later is sufficient.

```sh
python3 -I -S -B verification/check_five.py
python3 -I -S -B verification/lower_bound.py
python3 -I -S -B verification/upper_bound.py
python3 -I -S -B verification/check_direction.py
python3 -I -S -B verification/algebra.py
```

Before running the checks, the driver compares the seven Python files and the three certificate files with [SHA256SUMS](SHA256SUMS). Keep the original line endings and leave Python assertions enabled. All sign tests use integer or rational arithmetic. Decimal values in the output are for inspection only.

## Five-cycle examples

The first test rebuilds the ten projection comparisons of Proposition 2.1 at each phase. It checks the largest required factor $191/96$, the multiplier update, and squared residual $236$. At $\gamma=1.99$ it checks the smooth realization with $\epsilon=10^{-4}$ and objective sum $0.0094$.

Changing the last entry of the scaled initial multiplier to $15/2$ gives the example after (3.7). At $232/117$ there is one active comparison per phase. The other nine have minimum $2/13$, and the squared residual is $431/2$.

For the growth example in Section 3.4 the test uses $\gamma=1.99$, $\chi=10001/10000$ and $\tau=1/100000$. It checks the scalar minimizers, strict margins, gradients, both block updates, the multiplier update and geometric growth through one complete period and the first step of the next. These checks use the piecewise quadratic functions in (3.32). Homogeneity extends the calculation to all iterations. For the $C^\infty$ construction, Lemma 3.12 proves that smoothing preserves the values and gradients at the origin and at the required points on each ray for $t\ge1$.

## Notation in the paper

The original ADMM multiplier is λᵏ. Section 3.2 uses the state $(u_{\mathsf{y},k},\bar\lambda_k)$ relative to a KKT triple, with $u_{\mathsf{y},k}=B(y_*-y^k)$ and $\bar\lambda_k=(\lambda^k-\lambda_*)/(\beta\gamma)$. In the consensus cycles with unit penalty the multiplier at phase i is γλ̄ᵢ, where λ̄ᵢ is the prescribed scaled multiplier. Each graph sample has input v, output u and difference ζ = v − u. The phase averages S in the periodic problem include a factor 1/N. The five tests in Lemma 3.10 use unnormalized sums.

## Unit-circle tests in Section 3.3

A positive lag j compares the current output with the output j steps later. The data labels X and Y refer to the first and second blocks. The labels F and J in `check_direction.py` denote the same blocks in that order. Each block has the symbol

$$
\omega+\sum_{0<|j|\le n}\alpha_{\ell,j}(1-z^j).
$$

Count the origin weight ω twice in the total mass. The common origin weight and equal signed first moments ensure that the quotients in (3.26) extend continuously at 1.

`bernstein.py` operates on Laurent polynomials stored as dictionaries indexed by signed powers of z. Reversing powers conjugates the value on the unit circle. It divides by $D=2-z-z^{-1}$ using two prefix sums and checks the product exactly. For $\gamma=P/Q$, `matrix` returns entries 11, 22, 12 of $2Q H_\gamma$ for the supplied X and Y, including any scaling in those symbols.

The common polynomial test uses $u=D/4$ in the closed interval $[0,1]$. For a real symmetric Laurent polynomial, combine each pair of opposite powers into $2p_j\Re z^j$. Build the degree-n expansion one harmonic at a time using the binomial identity. Use $\Re(z^j)=\sum_{i=0}^j(-1)^i\binom{2j}{2i}u^i(1-u)^{j-i}$ with $u=D/4$. Each degree increase multiplies the previous row by $u+(1-u)$. Clear positive denominators, divide by the binomial coefficients and scale by n! to keep the Bernstein coefficients integral. The routine also checks both endpoint values. A row with positive entries certifies the whole interval. Otherwise repeated averaging of adjacent coefficients gives the left and right rows at the midpoint, up to a common positive factor. The first elements in forward order and last elements in reverse order give the two rows. Every subdivision must finish with positive leaves.

### Lemma 3.9. The lower endpoint L

At $L=1.88688260529$, the data in `certificates/global_lower.json` give nonnegative weights through lag 512. Each row of `weights` contains a block, a signed lag and a rational value. The lag weights and one copy of the stored origin weight sum to one. Count the origin weight twice, once for each block, and divide every weight by this total mass (one plus the stored origin weight). In the paper, $\omega$ denotes the normalized origin weight. The fields `epsilon`, `kappa`, `gammas` and `source_gamma_upper` are historical search metadata. The verifier uses `omega`, `lag` and `weights`. It lifts the coefficients to integers using $10^{26}$, checks the mass, the common first moment and the five component bounds after normalization.

For these weights $L(H_L)_{11}+(H_L)_{22}=\Re X\ge\omega>0$. A positive determinant therefore implies positive definiteness. The unshifted determinant has degree 1023 in u. `lower_bound.py` checks the sign on 68 Bernstein subintervals with maximum depth 16. Lemma 3.9 proves convergence on $(0,5/3]$ analytically with lags of length at most two. Proposition 3.11 extends the certificate at $L$ to $(5/3,L)$ using the common direction in Lemma 3.10.

### Lemma 3.9. The upper endpoint U

`certificates/period4096_states.json` contains `n` = 4096, `gamma` = 18868826109139751/10000000000000000 and 4096 integer rows in `states`, in phase order starting at 0. A row $(c_1,c_2,c_3)$ specifies $u_{\mathsf{y},i}=(c_1,c_2)$ and $\bar\lambda_i=(c_3,0)$. These are the input states for the average-margin problem. Proposition 3.2 supplies the cyclic construction that turns strict average margins into an orbit.

`upper_bound.py` replaces each column entry by N times the entry minus the column sum. This centers the states using integers. For $U=P/Q$, it computes the points and Q times the normals in (3.4) and keeps the states fixed when taking slopes. The normal derivatives in the two blocks are $-\bar\lambda_{i-1}$ and $\bar\lambda_{i-1}$. For each lag from 1 through 4095, sum the inner products directly. For margins divide by Q times the sum of squared increments, and for slopes divide by the sum of squared increments alone. This gives the normalized values because the common scaling and both factors $1/N$ cancel. Each check compares integers after cross multiplication.

| Normalized quantity | Minimizing lag | Strict lower bound |
| --- | ---: | ---: |
| X margin | 96 | 2.8 × 10⁻¹⁷ |
| Y margin | 304 | 9.8 × 10⁻¹⁵ |
| X slope | 2 | 0.027 |
| Y slope | 4094 | 0.019 |

The script checks the average margins for the 4095 nonzero lags in each block. Since each margin is affine in $\gamma$ and has positive slope, strict positivity at $U$ implies strict positivity for every $\gamma\ge U$.

Centering alone need not make the margin at the origin positive at every phase. After applying the cyclic construction of Lemma 3.1 to the centered sequence $s$, the margin at the origin in block $\ell$ at each phase $i$ is

$$
\langle\widetilde\zeta_{\ell,i},\widetilde u_{\ell,i}\rangle
=\frac{1}{N}\sum_{j=1}^{N-1} S_{\ell,j}(s)>0.
$$

The term at lag zero vanishes, so the sum has $N-1$ terms and the divisor is $N$.

The search that produced the candidate grouped the original Fourier factors by frequency, preserving their order within each group. Assign the first and second factors to spatial coordinates 1 and 2, fill missing factors with zero and use conjugates at the negative frequencies. Each factor encodes the two complex entries using successive real and imaginary parts. Apply the unnormalized inverse Fourier sum with positive exponent, divide by $64\cdot10^{66}$, multiply by $10^{16}$ and round to the nearest integer. The second multiplier column is zero. Only the resulting integers enter the proof. No Fourier transform, trigonometric approximation or external numerical library is required for the verification.

## Common direction in Lemma 3.10

The five groups in `certificates/support28.json` contain 1, 1, 2, 2 and 2 rows. Read the first 28 integers as the second block outputs and the remaining 28 as the scaled multipliers, all divided by $10^8$. The rows within a group give independent spatial coordinates. Zero padding adds one possible nonzero sample. A length-58 correlation at lags ±1 through ±28 and 29 thus covers all nonzero lags for every N ≥ 66. The code uses unnormalized sums, equivalent to multiplying the states by $\sqrt N$ before centering.

| Component | (x,−2) | (x,2) | (x,3) | (y,1) | (y,−2) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 200 times the lower bound | 19 | 19 | 3 | 93 | 49 |
| Strict lower bound | 0.095 | 0.095 | 0.015 | 0.465 | 0.245 |

For each group, subtract μ times the energy from each margin, where μ = 2 × 10⁻⁷, and add one only at the designated component. All 5 × 2 × 2 × 57 comparisons at L and 2 exceed the indicated bounds by more than 0.00005. Affinity in b covers the full interval [L,2]. The fourth test has energy below 132. Lemma 3.10(i) uses this estimate to obtain $\alpha_{\mathsf{y},1}>0.465-132t$ for a nonnegative dual upper bound $t$.

In Lemma 4.2, fix $L\le\gamma<2$, take a multiple $N\ge66$ of the original period and set $t=T_N(\gamma)$. The repeated sequence has unit energy, nonnegative margins and a margin of at least $c>0$ at lag 1 in the second block. Thus $t\ge0$. With optimal dual weights, $t\ge c\alpha_{\mathsf{y},1}>c(0.465-132t)$. Passing to the limit through these multiples gives $\Phi(\gamma)\ge 0.465c/(1+132c)$.

The table in Lemma 3.10 is stored in `check_direction.py` as `f`, `g` and `omega` in units of 1/64. Both signed first moments are 3/64. The mass is 182/64 on the circle and (182−44/N)/64 after reduction. The five component bounds define the unnormalized vector $\underline\alpha$ of mass 183/200. The remaining mass is 17/200. In the matrix calculation, the scale 8/400 comes from the factor 8, the denominator 200 and the factor 1/2 in the derivative matrix.

For $b\in[L,U]$, the script checks the scalar estimates using $b>1.886$, $\sqrt b>1.37$ and $0.2\le R\le0.6$. For $a=3/2,1.887$, it forms the matrix

$$
 (4-D+8D^3)(H_a[\theta]-0.005 I_2)
 -8D^3\dot H[\underline\alpha]-(3/8+3D/4+D^2/2)I_2 .
$$

The product $D\dot H[\underline\alpha]$ is formed directly, so the code never divides the five lower bounds by D. The top-left entry and determinant have degrees 7 and 13 in $D/4$. Exact degree elevation to 128 gives the minima below. The direction test needs no subdivision.

| a | First principal minor | Determinant |
| --- | ---: | ---: |
| 3/2 | 21/200 | 341/40000 |
| 1.887 | 21/200 | 219359/64000000 |

Each minimum in the last two columns is over the Bernstein coefficients. The matrix is affine in a, so the two tests cover the full required range. In Proposition 3.11 the adjustment at $b=L$ supplies the strict bound on $[3/2,L]$. The factor $1/250$ in (3.30) uses the narrower range $L\le a<b\le U$.

## Endpoint and algebraic checks

Section 5.2 applies the bound $\lVert\dot H[\alpha]\rVert\le1$ from Lemma 3.10 at $\Gamma_{\ast}$. With these weights fixed, the matrix depends affinely on $\gamma$. For each of the four rows $w$, the checker verifies the coefficient of $rR_\ell$ in the shifted determinant by polynomial interpolation. The Laurent polynomial has degree at most two in z and degree at most three in γ. Clearing the two negative powers of z leaves degree at most four, so five distinct rational points on the unit circle and four distinct step factors suffice. For $\varepsilon=0.007$ the coefficient exceeds $0.007d$ and the constant term exceeds $-0.7$. With $r=1500$ the script verifies $rR_\ell d\ge112.5$ and checks that normalization preserves the margin $\rho/4000000$ for $0\le\gamma-\Gamma_{\ast}\le2\cdot10^{-6}\rho$. Section 5.1 defines $\rho$ in terms of the selected objective function, its constraint matrix and the penalty $\beta$.

`algebra.py` checks the square identities underlying the quadratic bounds in Lemma 3.6 and the relaxed update for each choice of perturbed block. It verifies the transformations of the gaps and inner products in Theorem 5.1 on both eigenspaces of the projection. Integer Laurent coefficients verify the matrix identities, including the determinant formula for a symbolic shift and penalty. For Theorem 4.1 the script checks the identities used to reconstruct the first polynomial, estimate coefficient differences and decompose $D(\zeta)-D(z)$. The paper proves the uniform estimates and the limiting statements analytically. After Theorem 4.5, Section 4.3 uses the matrix Fejér–Riesz theorem and coefficient matching to express $C_n^{\mathrm{lag}}(\gamma)$ as a finite semidefinite program for fixed $\gamma$ and $n$.
