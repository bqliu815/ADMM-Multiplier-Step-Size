# The convergence threshold for the multiplier step size in classical two-block ADMM

Verification code and exact certificates for the paper by Benqi Liu, Qiming Dai, Zaiwen Wen and Michael Ulbrich.

## Run the checks

From the repository root, run

```sh
python3 run_checks.py
```

The scripts require Python 3.9 or later and use only the standard library. No solver, additional packages or network access are needed. The final line of a successful run is `PASS all finite checks`.

## What the code verifies

For a fixed penalty $\beta>0$, the paper studies the multiplier update

$$
\lambda^{k+1}=\lambda^k+\gamma\beta(Ax^{k+1}+By^{k+1}-b).
$$

The certificates give the bounds

$$
1.88688260529 < \Gamma_* < 1.8868826109139751.
$$

The scripts verify the finite inequalities and algebraic identities using integer and rational arithmetic. The paper proves how these checks imply the convergence and counterexample results. Convergence at the threshold remains open for general convex objectives.

| Paper | Computation | Input |
|---|---|---|
| Proposition 2.1 and Sections 3.1, 3.4 | [Five-cycle, improved example and geometric growth](verification/check_five.py) | Exact constants in the script |
| Lemma 3.9, lower endpoint | [Weights, moments, five component bounds and determinant positivity](verification/lower_bound.py) | [Rational weights](certificates/global_lower.json) |
| Lemma 3.9, upper endpoint | [All 8190 margins and their slopes](verification/upper_bound.py) | [4096 integer state rows](certificates/period4096_states.json) |
| Lemma 3.10, Proposition 3.11, Lemma 4.2 and Section 5.2 | [Five tests, common direction and endpoint constants](verification/check_direction.py) | [Five sets of finite test vectors](certificates/support28.json) |
| Sections 3–5 | [Symbolic identities for the dual matrices, averages and perturbations](verification/algebra.py) | Integer Laurent polynomials |

The two unit-circle checks share [exact Bernstein arithmetic](verification/bernstein.py). The [verification guide](VERIFICATION.md) explains the normalization, why the finite tests suffice, and the numerical values reported by the checkers. The [reference log](expected-output.txt) records one successful run.

## License

The verification code, certificate data and documentation are covered by the [MIT license](LICENSE).
