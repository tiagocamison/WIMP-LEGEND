# Independent recheck of nuisance profiling corrections

**Verdict — prior reproductions closed, new penalty-centering regression open.** The handoff in `docs/STATISTICS_NUISANCE.md` was checked at commit `38ac45204a4dc7f03dddf13decbbfe17f9a9270c`, tree `df17e463c5c2c71e7836134ea83423034a3336f4`. The production checkout was clean. The prior audit at `ec6acaccbf63705bc80ce001b63a63566a660009` supplied the unchanged replay tests.

| Check | Result |
|---|---|
| Repository statistics and nuisance suites | 80 passed |
| Both prior strict audit files | 24 passed, including all four former failures |
| New analytic regression on the previous candidate, `95ce5ae` | 2 passed |
| Same new regression on the remediation, `38ac452` | 2 failed |

The original cases cover a $10^{12}$ strength rescaling, a $10^{16}$ constant offset and two exact retained optima. The existing discontinuous-profile regression verifies explicit rejection of a jump across the threshold. The retained-seed probes remain a local check, with the documented limitations for correlated and narrow directions. The one-sided asymptotic threshold and sparse-count calibration caveat are unchanged.

## New regression in custom penalty centering

Use Asimov data with one bin of mean $2.5+\mu$ and a nuisance parameter $x$ with nominal value 1 and bounds $[-2,2]$. Set the penalty to $10^{16}x^2$. The count callback is independent of $x$, so both global and conditional fits minimize the penalty at zero. The independent reference is

$$
q_\mu = 2\big[\mu-2.5\log(1+\mu/2.5)\big].
$$

| Quantity | Independent reference | Previous candidate | Remediation |
|---|---:|---:|---:|
| $q_2$ | 1.0610666754894047 | 1.0610666754894047 | 2.0 |
| 90% Asimov upper limit | 2.60698187384761 | 2.60698187384761 | Raises on the likelihood-ratio residual check |

The callback returns a correctly resolved penalty around its minimum. The implementation subtracts the nominal penalty $10^{16}$ before adding the Poisson deviance, introducing a large negative offset near the fitted point. Rounding then corrupts the profile. The residual guard correctly prevents returning a false limit. The public profile remains wrong and the crossing is smooth and identifiable.

The correction needs to handle both a large common additive constant and a reference penalty far above the minima. Carry separate Poisson and penalty terms when forming the final likelihood ratio, and check that the internal objective scale preserves enough resolution for optimization. Rebase and refit if necessary, or explicitly reject unresolved profile evaluations. Keep the old constant-offset regression and the new stiff-penalty regression together.

## Reproduction

From the checked-out candidate root, install the project with the test extra. Run the commands with warnings treated as errors.

```sh
python -m pytest -q -W error tests/test_statistics.py tests/test_statistics_nuisance.py
python -m pytest -q -W error /path/to/test_nuisance_independent.py /path/to/test_nuisance_start_regression.py
python -m pytest -q -W error /path/to/test_penalty_origin.py
```

The first two independent test files are unchanged from the first verification delivery. The new test file derives the profile and its crossing directly from a one-bin Poisson model, with Python's NormalDist and SciPy's independent scalar root solve. Only the statistics suites and the external verification tests were run. Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pytest 8.4.2.
