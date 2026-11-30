# Independent nuisance profiling verification

**Verdict — FAIL for unrestricted use of the public upper-limit API.** The Asimov diagnostics and likelihood conventions agree with independent references on the ordinary-scale models tested. A valid rescaling can produce a finite, converged limit that fails its own likelihood-ratio equation. Resolve this before using the backend for unattended sensitivity scans.

Tested commit `95ce5aee55cfc082c9815eacf365afeabd37fd64`, tree `b8b3d070ea32c2b5f62628f951ff751b8168a68f`, on `feature/statistics-nuisance`. Both public Asimov methods are present. The production checkout was clean and this review did not edit it. Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pytest 8.4.2. All **74** existing statistics tests passed with warnings treated as errors. Independent suite result is **20 passed and four failed** across two files. The failures reproduce three distinct defects, with two cases for retained-seed convergence reporting.

| Finding | Reproduction | Required correction |
|---|---|---|
| Major — invalid reported limit under signal-strength rescaling | Fractional Asimov mean 2.5 with expectation $2.5+10^{12}\mu$. At nominal 90% the backend returns $1.865\times10^{-28}$ with public $q_\mu=0$. The analytic crossing is $2.606981874\times10^{-12}$. | Solve in scaled coordinates or otherwise enforce adequate resolution in strength. Require a profile residual consistent with the requested threshold before marking a finite result converged. Preserve the current statistical construction. |
| Moderate — constant custom penalty contaminates the profile | For expectation $2.5+\mu$, adding $10^{16}$ to the objective via a constant penalty changes $q(2)$ from 1.0610666755 to 2 and the 90% limit from 2.606981874 to 1.930624574. The returned $q$ is 2 rather than 1.642374415. | Center finite penalties before adding them to the Poisson deviance, or reject unresolved objective scales explicitly. A callback whose own floating-point arithmetic already erases variation may require reformulation. |
| Moderate — exact Asimov optimum rejected with contradictory status | For $2.5+10^9\mu$, the fit retains the exact boundary optimum $(\hat\mu,D)=(0,0)$ but reports `converged=False` with “Optimization terminated successfully.” The expected limit raises. | Distinguish optimizer termination from validation of the retained candidate. Support a scale-aware boundary or stationarity check, or otherwise return an actionable status. Preserve the existing rejection of genuinely unsuccessful fits. |

A diagnostic rerun using `RootPolicy(xtol=1e-25)` recovers the correct crossing in the $10^{12}$ test. The nuisance-free legacy backend also misses the analytic crossing at this extreme scale, returning $3.1623\times10^{-12}$ with its default policy. The shared root policy therefore warrants a separate compatibility check. The required correction here is to prevent the nuisance API from accepting a result that misses its threshold.

These failures concern numerical reliability. The extreme normalization probes change the units of the strength parameter while preserving the model, and the constant penalty changes only the additive likelihood origin. The reproducers remain strict.

The independent suite uses closed-form profiled normalizations for two Poisson bins, explicit saturated deviance, analytic one-bin roots, and score equations for a six-bin model with three background templates and three signal-free sidebands. For the representative model the counts are fractional at nominal background, signal enters the three search bins, and the correlated prior is supplied in a different parameter order from the fit. The sideband oracle solves the conditional score and an independent scalar threshold crossing. The correlated high-exposure prediction uses
$$
I=H^T\operatorname{diag}(1/n)H+\operatorname{diag}(0,P),
\qquad I_{\rm eff}=I_{\mu\mu}-I_{\mu\theta}I_{\theta\theta}^{-1}I_{\theta\mu},
$$
with $H=[s,B]$, $P$ the Gaussian precision, and templates and nominal counts scaled consistently with exposure. The Fisher limit is $z_{0.9}/\sqrt{I_{\rm eff}}$. It is tested as a local high-exposure approximation.

| Normalization model | Independent 90% Asimov upper crossing |
|---|---:|
| Unconstrained | 0.7979615540 |
| Independent Gaussian | 0.7942452888 |
| Correlated Gaussian | 0.7942365939 |
| Custom quartic | 0.7979582532 |

Two distant configured starts and corresponding extra starts agree with the reference profiles and crossings. At 2,000 times exposure, the correlated limit is 0.01704118843 versus the Fisher prediction 0.01702321978, a 0.106% difference. In a separate 0.999-correlated two-parameter fit, both distant starts recover the same score root, but take 125,250 and 156,526 evaluations in this environment. Check cost and inspect fit stability for each actual template configuration.

Lower, upper and fixed bounds behave as expected in the tested fits. The bounded smooth exact ridge stays at zero profile statistic throughout the bracket, which fails explicitly. Its individual coordinate probes miss the ridge, consistent with the documentation. The zero-signal legacy special case reports infinity with a no-sensitivity status, whereas a generic flat callback raises on failure to bracket. This documented distinction matters to callers expecting automated nuisance-free parity across insensitive points. Disconnected domains and multiple minima still require feasible starts and inspection. In one example an extra exact start changes the retained deviance from 2 to 0 but is incorrectly marked unsuccessful. This is the second reproducer of the retained-seed status issue above.

For a sparse independent calibration example, use known background $b=0.25$, unit signal template and true strength $\mu=1$. With the preserved constraint $\hat\mu=\max(0,n-b)$, the one-sided threshold $z_{0.9}^2=1.642374415$ excludes the true strength only when $n=0$. Exact coverage is $1-e^{-1.25}=71.35\%$. This follows from the discrete Poisson sampling distribution. The calculation does not change the likelihood or the threshold, and no CLs or coverage claim is attached to the expected Asimov limit.

## Reproduction

Place the evidence directory beside a checkout of the tested revision. From the checkout root, run:

```sh
python -m pip install -e '.[test]'
python -m pytest -q -W error tests/test_statistics.py tests/test_statistics_nuisance.py
python -m pytest -q -W error -o junit_family=xunit1 \
  --junitxml=cases.xml /path/to/evidence/test_nuisance_independent.py \
  /path/to/evidence/test_nuisance_start_regression.py
```

The first check passes. The strict second check retains the defects and exits nonzero. The initial run also exposed two problems in the audit harness, a JUnit format warning and overflow in our ridge callback. They were corrected by selecting xunit1 for recorded metrics and using a bounded smooth function with the same exact ridge. The initial log preserves that evidence. The second exploratory run also retained an incorrect test assumption about which custom-penalty basin Powell visits. The final check tests the returned objective and the effect of an explicit start. A separate reproducer then demonstrates the exact-start convergence defect without assuming a particular basin in ambiguous cases. Only the statistical modules and the independent fixtures were run.
