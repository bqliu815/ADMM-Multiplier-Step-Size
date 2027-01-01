# Exact certificates for classical two-block ADMM

Verification code and data for *The convergence threshold for the multiplier step size in classical two-block ADMM*, by Benqi Liu, Qiming Dai, Zaiwen Wen and Michael Ulbrich.

The paper studies the multiplier update $\lambda^{k+1}=\lambda^k+\gamma\beta(Ax^{k+1}+By^{k+1}-b)$ with a fixed penalty $\beta>0$. The finite certificates in this release support the bounds

$$
1.88688260529 < \Gamma_* < 1.8868826109139751.
$$

The scripts check the finite inequalities used in the proofs. The passage from periodic inequalities to convergence, the characterization of the threshold and the endpoint theorems are proved in the paper. The general convex case at equality remains open.

## Reproduce the checks

Use Python 3.9 or later. From the root of the extracted [v2.0.0 release](https://github.com/bqliu815/ADMM-Multiplier-Step-Size/releases/tag/v2.0.0) or a checkout of that tag, run

```sh
python3 run_checks.py
```

No installation, optimization solver, external data or network access is needed. Leave assertions enabled. The driver verifies [SHA256SUMS](SHA256SUMS), then runs each check in a separate Python process using only the standard library. A failed test exits with a nonzero status. The last line of a successful run is `PASS all finite checks`.

All sign tests use integers or rational numbers. Decimal approximations printed in the log are for inspection only. The computation starts from the supplied witnesses, so reproducing the numerical search that found them is unnecessary.

## Which files verify each result?

| Paper | Computation | Input |
|---|---|---|
| Proposition 2.1 and Sections 3.1, 3.4 | [Five-cycle, improved example and geometric growth](verification/check_five.py) | Exact constants in the script |
| Lemma 3.9, lower endpoint | [Weights, moments, five component bounds and determinant positivity](verification/lower_bound.py) | [Rational weights](certificates/global_lower.json) |
| Lemma 3.9, upper endpoint | [All 8190 margins and their slopes](verification/upper_bound.py) | [4096 integer state rows](certificates/period4096_states.json) |
| Lemma 3.10, Proposition 3.11 and Section 5.2 | [Five tests, common direction and endpoint constants](verification/check_direction.py) | [Five sets of finite test vectors](certificates/support28.json) |
| Sections 3–5 | [Symbolic identities for the dual matrices, averages and perturbations](verification/algebra.py) | Integer Laurent polynomials |

The two unit-circle checks share [exact Bernstein arithmetic](verification/bernstein.py). The [verification guide](VERIFICATION.md) explains the normalization, why the finite tests suffice, and the numerical values reported by the checkers. The [reference log](expected-output.txt) records one successful run.

## Version and citation

The release version is independent of the manuscript version number. Cite [v2.0.0](https://github.com/bqliu815/ADMM-Multiplier-Step-Size/releases/tag/v2.0.0) using [CITATION.cff](CITATION.cff). The current paper uses 512 lags and a period of 4096. The [earlier verification package](https://github.com/bqliu815/ADMM-Multiplier-Step-Size/tree/3b3089de96a00007e5e9bf20c26c2284f803739c) covers different certificates, including periods 48 and 1024. It remains available in the Git history and under `archive/earlier_versions/` in a full clone. No archived file is used by the current driver.

## License

The [MIT license](LICENSE) covers the new verification software, certificate data and documentation in this release. The material in `archive/earlier_versions/` retains its original terms and is excluded from release archives. The paper itself is separate from this license.
