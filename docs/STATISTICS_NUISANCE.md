# Generic binned nuisance profiling

`ProfiledBinnedPoisson` is an opt-in statistics backend with a callback API.
It fits a nonnegative signal strength and any number of named nuisance
parameters. Existing `BinnedPoissonProfile` and `PoissonCLsCounting` calls
and conventions are unchanged. No physics or analysis-window selection is
performed: supply observations and expectations for exactly the bins to fit,
including sidebands or the whole configured window if desired.

```python
from wimp_legend.statistics import (
    GaussianPenalty, NuisanceParameter, ProfiledBinnedPoisson,
)

def expected_counts(mu, theta):
    scale = theta["scale"]
    return [2 * mu + 5 * scale, mu + 12 * scale]

model = ProfiledBinnedPoisson(
    expected_counts,
    [NuisanceParameter("scale", nominal=1, initial=.9, bounds=(0, None))],
    penalty=GaussianPenalty.independent({"scale": 1}, {"scale": .2}),
)
observed = [6, 11]
global_fit = model.fit(observed)
conditional_fit = model.fit(observed, mu=1)
observed_limit = model.observed_upper_limit(observed).mu_upper
median_asimov_limit = model.expected_upper_limit().mu_upper
```

Use `penalty=None` for an unconstrained fit, or provide a callable of the
read-only named nuisance mapping. The return value is in **−2 log likelihood
units**: an independent Gaussian adds `((theta-center)/sigma)**2`, with no
factor of one half. `GaussianPenalty(center, covariance)` accepts a symmetric
positive-definite covariance in the insertion order of the center mapping.
The Gaussian center and the nominal Asimov point are explicit, separate
inputs; normally use the same values. Expected limits use fractional
background-only counts evaluated at the nominal point. Observed fits
require integer counts.

Each fit returns the fitted values, penalized Poisson deviance (the requested
objective minus a data-only constant), evaluation count, optimizer status, and
a convergence flag. Equal lower and upper nuisance bounds fix a parameter.
The callbacks must be deterministic. Expected counts must be finite and
nonnegative; return `None` for points outside the model domain or use an
infinite penalty for excluded nuisance values. Put known domain constraints
in parameter bounds when possible. Supply a feasible configured start or
extra `starts=[(mu, {"name": value, ...}), ...]` for difficult fits.
The bounded Powell searches are local; repeat from physically plausible
seeds for multimodal models. `locally_flat` flags nearly constant coordinate
probes, not all correlated ridges or weak directions. A fitted nuisance
value on a ridge need not be unique. Failed fits are reported and unsuitable
for limits; a missing upper crossing is an error, not a finite exclusion.

Limits use the existing one-sided asymptotic convention:
`q_mu = 0` below the best-fit signal strength and
`q_mu = z_CL**2` at the upper crossing. This is **not CLs**.
The root finder assumes a single upper crossing, and the asymptotic
calibration is not validated for sparse counts, boundaries, or weak
identifiability. No coverage claim is made.

## Inspect the expected profile

Using the model above, scan signal strength and record the conditional nuisance
estimate and one-sided statistic at each point:

```python
best_asimov = model.fit_asimov()
assert best_asimov.converged, best_asimov.status
profile = []
for mu in (0., .5, 1., 1.5, 2., 3.):
    fit = model.fit_asimov(mu)
    assert fit.converged, fit.status
    profile.append((mu, fit.theta_hat["scale"], fit.deviance,
                    model.q_mu_asimov(mu)))
```

Both methods generate the same nominal, potentially fractional, background-only
counts as `expected_upper_limit()`. They accept the same optional `starts`.
The conditional deviance and one-sided statistic are different: the latter
subtracts the global deviance and is zero below the best-fit strength.

## Tester handoff

Run `python -m pytest -q -W error tests/test_statistics.py tests/test_statistics_nuisance.py`.
Check that the analytic two-bin fit recovers the conditional and unconditional
solutions, the correlated Gaussian gives the stated Mahalanobis penalty, zero
nuisances reproduce the legacy observed/Asimov limits, and a nuisance that
fully absorbs the signal cannot produce a finite limit. For future physical
callbacks, independently validate fit convergence from multiple starts and
the profile shape across the tested signal-strength range before using a
reported limit. Coverage and physical nuisance propagation are out of scope.

For the Asimov diagnostics, independently check the fitted nuisance and
deviance against the analytic two-bin example in the regression tests. Check
that the public profile reaches the existing threshold at the expected limit,
including with fractional nominal counts, and that observed-data methods
still reject those counts. When the best-fit signal strength is positive,
verify that the statistic is zero below it even if the conditional deviance
is higher.

## Numerical checks after the independent audit

The nuisance backend checks that the returned upper crossing satisfies the
likelihood-ratio equation to a relative residual of $10^{-8}$. Its root
solver uses relative resolution in signal strength rather than the shared
absolute `RootPolicy.xtol`; the other policy settings still apply. A jump
over the threshold or an unresolved crossing raises instead of returning a
converged limit. The legacy backends and statistical threshold are unchanged.

Optimization starts with the first finite custom penalty at a nominal, initial,
or extra start. If the centered penalty at the fitted point loses numerical
resolution, the fitter rebases at that point and refits. If resolution remains
insufficient after bounded retries, the fit reports failure. The profile
combines Poisson and penalty contributions separately, so it is independent
of the optimization reference, even when different fits use different
references. The public deviance retains its original definition; use the
profile methods instead of subtracting potentially large reported deviances.
A callback that has already rounded away variations by adding a large
constant must remove that constant itself.

If a successful Powell run returns a worse point than its seed, the fitter
can retain the seed after checking for descent with feasible coordinate
probes. The fit status identifies this check. It does not establish a global
minimum or exclude correlated descent directions.

Tester: replay both strict test files from
[the independent audit](https://github.com/tiagocamison/WIMP-LEGEND/commit/ec6acaccbf63705bc80ce001b63a63566a660009)
against this branch, alongside the repository statistics tests. In particular,
verify the $10^{12}$ rescaling, the $10^{16}$ penalty offset, and both
retained-seed cases. The previous coverage and optimizer-cost caveats remain.

Also replay both analytic stiff-penalty reproductions in
[the recheck](https://github.com/tiagocamison/WIMP-LEGEND/blob/7d6e9293d1d56d1a4d7076491dc83d45021c5563/verification/statistics_nuisance/recheck_38ac452/RECHECK.md).
The repository regression adds a second nuisance that affects the counts, to
check that rebasing improves the fit itself as well as the profile evaluation.
