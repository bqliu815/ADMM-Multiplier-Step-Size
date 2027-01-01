# Verification supplement

Supplement to *The multiplier step size in classical two-block ADMM: convergence and counterexamples* by Benqi Liu, Qiming Dai, Zaiwen Wen, and Michael Ulbrich.

## Running the checks

Open a terminal in the directory containing this README and `verify_counterexamples.py`. For the arXiv source, this directory is `anc/`. For the journal supplement, extract the ZIP archive and enter `ADMM-verification/`. The four verification commands below use only the Python 3.9 or later standard library and require assertions to be enabled.

```sh
python3 -I -S -B verify_counterexamples.py
python3 -I -S -B core/verify.py
python3 -I -S -B core/realizations.py
python3 -I -S -B endpoint/verify.py
```

| Command target | Verified quantities and manuscript location |
| --- | --- |
| `verify_counterexamples.py` | Three PASS lines cover the explicit five-cycle in Section 2, the 48-cycle and geometric growth in Section 4.3, and the 1024-cycle in Section 4.2. The five-cycle checks include the projection table, the squared residual 236, the gradients, and the objective value 0.0094. For the 1024-cycle the script verifies strictly positive support margins at γ′ = U − 10⁻¹⁷ and strictly positive slopes in γ for all 2048 comparisons. At 1.88689 it also checks each support directly and gives a positive lower bound for the squared residual. |
| `core/verify.py` | The JSON report gives PASS for the 224 positive pivots across four finite-memory intervals in Section 3.3 and Appendix A. For period 48 it checks positive definiteness of the common matrix 2K − I and the base-cycle support inequalities with the archived parameters. |
| `core/realizations.py` | The JSON report gives PASS for the strict support, smooth interpolation, and geometric growth checks for the archived period-48 construction. |
| `endpoint/verify.py` | The unit-circle tests in Sections 3.4–3.5 give Bernstein leaf counts (7, 9) at 1.885 and (7, 24) at L. The script also checks the 2048 strict cyclic support comparisons from Section 4.2 and the continuation arguments for both endpoint bounds. The coefficient sum for the derivative of the quotient is below 0.826, verifying convergence through L + 10⁻¹⁵ in Theorem 1.1. The final PASS line reports the strict bounds on the uniform convergence threshold. |

## Period-48 parameters and checks

Both constructions use the three integer rows in `core/cycle48.json`. These determine K. The Gram matrix is H = 2K − I + 3hhᵀ, where h = (−σv, γ₀v), vᵢ = (−1)ⁱ, and γ₀ = 1.887. The 96 positive leading principal minors of 2K − I verified by `core/verify.py` establish positive definiteness of H for either choice of σ.

| Construction | σ | Auxiliary weight ε | Smooth periodic orbit at χ = 1 | Growing orbit |
| --- | --- | --- | --- | --- |
| Section 4.3 and Appendix B, checked by `verify_counterexamples.py` | 1 | 1 | Squared hinges with t = 10⁻⁷ | χ = 1 + 10⁻⁷ |
| Archived construction, checked by `core/realizations.py` | 6887062879763/6697811464000 (the JSON field `sigma`) | 1/100 | Smooth interpolation inequalities with computed constants | χ = 1 + 10⁻¹² |

For Section 4.3 the checker first verifies the base-cycle supports and their slopes in γ. At γ = γ̂ the augmented supports exceed 2 in both blocks. Subtracting t times each vertex from its normal leaves all comparisons with other vertices and the origin greater than 2. This gives exactly one active squared hinge at each vertex. For the separate pair of objectives giving geometric growth, the supports exceed 1 at the stated χ and the residual is nonzero. Section 4.3 proves how these finite checks imply the claimed trajectories and the dimension bound of 96.

## From the numerical search to the certified data

For the lower bound, the search increased the maximum lag from 128 to 256. It adjusted coefficients of perturbation directions that preserve equality of the two signed first moments. The accepted perturbation used half of the proposed coefficients. Each coefficient was rounded on a grid of spacing 10⁻¹⁶ before combining the rational directions and normalizing all weights. The two block moments are equal. The zero in the signed-moment formula in `endpoint/README.txt` refers to their difference. The common origin coefficient ω enters each block’s supply and is counted once in the weight normalization. The final whole-circle test uses ε = κ = 10⁻¹⁴.

For the period-1024 example, the numerical semidefinite search used γ = 1.886882673405. The two eigenvectors of each of the 512 independent Fourier blocks supplied 1,024 candidate directions. Their real and imaginary components were rounded on a grid of spacing 10⁻¹² before forming the linear-program columns. Another 32 directions came from an earlier dual solve. At γ = 1.886882656125216 the linear program selected 75 directions at distinct frequencies. Multiplying each selected direction by the square root of its weight and then rounding each component on a grid of spacing 10⁻¹⁶ gave the factor coordinates in `endpoint/periodic.json`. The verification commands above start from the resulting rational data.

## Data and proofs

The paper's bounds are L = 1.886882470025 and U = 1.886882643762680. Section 3.6 concludes that the threshold exceeds L. Section 4.2 constructs a periodic counterexample at γ′ < U. Sections 2 and 4.1 explain how the projection tests imply an actual ADMM trajectory.

The JSON files in `core/` and `endpoint/` contain the integer and rational input data from the archived certificate release. The 1024-cycle verifier encloses the roots of unity using outward-rounded rational intervals. [Archived certificate release](https://github.com/bqliu815/ADMM-Multiplier-Step-Size/tree/dbc85ba3e257a389e95106c2b3c50431ce1ef9d1)

The Lean 4 proofs cover convergence through 1.885 and the archived period-48 construction. [Lean 4 formalization](https://optpku.github.io/ReasBook/versions/v4.32.0/papers/glowinski_admm_counterexample/)
