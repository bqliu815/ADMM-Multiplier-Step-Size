# The convergence threshold for the multiplier step size in classical two-block ADMM

Benqi Liu, Qiming Dai, Zaiwen Wen, and Michael Ulbrich

[Python code](verification/) · [Certificate data](certificates/) · [Verification guide](VERIFICATION.md)

Under standard solvability assumptions, classical two-block ADMM converges for multiplier step factors $\gamma$ in the interval $(0,(1+\sqrt{5})/2)$. Glowinski asked whether this interval could be extended to $(0,2)$ for general convex objective functions.

We answer this question in the negative by constructing an explicit five-cycle in $\mathbb{R}^5$ at $\gamma=1.99$, even for smooth strongly convex objective functions. More generally, we determine the sharp convergence threshold $\Gamma_{\ast}$ and establish the bounds

$$
1.88688260529 < \Gamma_{\ast} < 1.8868826109139751.
$$

We consider finite-dimensional problems with proper lower semicontinuous convex objective functions and a Karush–Kuhn–Tucker (KKT) point. For $0<\gamma<\Gamma_{\ast}$ and any fixed positive penalty, we prove that the constraint images, objective function values and multipliers converge along every well-defined exact ADMM trajectory.

For every $\gamma>\Gamma_{\ast}$, we construct a periodic orbit with constant positive residual norm and a trajectory with geometrically growing residuals. Both examples can be realized with $C^\infty$ strongly convex objective functions with globally Lipschitz gradients.

At $\gamma=\Gamma_{\ast}$, convergence holds along every well-defined exact trajectory if either objective function is strongly convex or has a globally Lipschitz gradient on its entire space. The general case at equality remains open.

Although an ADMM trajectory may diverge without ever repeating a state, periodic orbits on pairs of intersecting polytopes suffice to determine the universal convergence threshold.

This repository provides the Python code and exact certificates for the finite computations in the paper.

## Repository contents

| Paper | Python source | Verification |
| --- | --- | --- |
| Proposition 2.1 and Sections 3.1, 3.4 | [check_five.py](verification/check_five.py) | Five-cycles and geometric growth |
| Lemma 3.9 and Proposition 3.11 | [lower_bound.py](verification/lower_bound.py) | Unit-circle lower bound and five weight bounds |
| Lemma 3.9 | [upper_bound.py](verification/upper_bound.py) | Period-4096 upper bound |
| Lemma 3.10, Proposition 3.11, Lemma 4.2 and Section 5.2 | [check_direction.py](verification/check_direction.py) | Weight bounds, common direction and endpoint estimates |
| Sections 3–5 | [algebra.py](verification/algebra.py) | Algebraic identities used in the proofs |
| Lemmas 3.9 and 3.10 | [bernstein.py](verification/bernstein.py) | Exact Bernstein polynomial arithmetic |

## Reproducing the computational results

[Certificate data](certificates/) · [Verification guide](VERIFICATION.md) · [Expected output](expected-output.txt)

All verification checks use integer and rational arithmetic. The scripts require Python 3.9 or later and use only the standard library.

From the repository root, run

```bash
python3 run_checks.py
```

The computation requires no optimization solver or additional Python packages. A successful run ends with

```text
PASS all finite checks
```

## Computational certificates

The three data files contain the certificates used in Sections 3–5.

| Certificate | Data | Verified result |
| --- | --- | --- |
| Lower bound | [global_lower.json](certificates/global_lower.json) | $L=1.88688260529$ |
| Upper bound | [period4096_states.json](certificates/period4096_states.json) | $U=1.8868826109139751$ |
| Weight bounds | [support28.json](certificates/support28.json) | Five lower bounds in Lemma 3.10 |

The lower certificate uses weights with maximum lag 512. Exact Bernstein subdivision verifies that the determinant of the associated $2\times2$ Hermitian matrix is positive on the entire unit circle. Together with the bound on the diagonal entries in Lemma 3.9, this proves positive definiteness.

The upper certificate consists of 4096 integer state vectors. All 8190 average margins and their derivatives with respect to $\gamma$ are strictly positive at $U$.

The resulting gap between the two bounds is

$$
U-L=5.6239751\times10^{-9}.
$$

## Contact and license

For questions about the verification code and certificates, contact [Benqi Liu](mailto:bqliu815@gmail.com).

The Python code, certificate data and documentation are available under the [MIT License](LICENSE).
