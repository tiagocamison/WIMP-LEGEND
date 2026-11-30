import numpy as np
import pytest

from wimp_legend.statistics import (
    BinnedPoissonProfile, GaussianPenalty, NuisanceParameter,
    ProfiledBinnedPoisson, RootPolicy,
)


def test_unconstrained_conditional_and_global_fits():
    model = ProfiledBinnedPoisson(
        lambda mu, t: [mu+t['b'], t['b']],
        [NuisanceParameter('b', 5, 2, (0, None))],
    )
    fixed = model.fit([10, 4], mu=0)
    best = model.fit([10, 4])
    assert fixed.converged and best.converged
    assert fixed.theta_hat['b'] == pytest.approx(7)
    assert best.mu_hat == pytest.approx(6)
    assert best.theta_hat['b'] == pytest.approx(4)
    assert best.deviance == pytest.approx(0, abs=1e-12)
    assert model.q_mu(3, [10, 4]) == 0


def test_penalty_in_deviance_units_including_correlations():
    cov = np.array([[4., 1.], [1., 2.]])
    penalty = GaussianPenalty({'a': 0, 'b': 0}, cov)
    cov[:] = 0
    model = ProfiledBinnedPoisson(lambda mu, t: [mu, t['a']],
                                 [NuisanceParameter('a', 1, bounds=(0, None)),
                                  NuisanceParameter('b')], penalty)
    fit = model.fit([3, 2], mu=3)
    # Conditional on a, b=a/4, reducing the penalty to a²/4.
    # Minimize 2(a-2 log a)+a²/4: a²+4a-8=0.
    a = np.sqrt(12)-2
    assert fit.converged
    assert fit.theta_hat == pytest.approx({'a': a, 'b': a/4}, abs=1e-6)
    assert penalty({'a': 2, 'b': .5}) == pytest.approx(1)
    with pytest.raises(ValueError, match='positive definite'):
        GaussianPenalty({'a': 0, 'b': 0}, [[1, 1], [1, 1]])


def test_independent_gaussian_and_custom_penalty_at_upper_bound():
    assert GaussianPenalty.independent({'x': 2}, {'x': .5})({'x': 3}) == 4
    model = ProfiledBinnedPoisson(lambda mu, t: [mu+t['x']],
                                  [NuisanceParameter('x', .3, bounds=(0, 1))],
                                  lambda t: abs(t['x']-.5)**3)
    fit = model.fit([5], mu=0)
    assert fit.converged and fit.theta_hat['x'] == pytest.approx(1)
    assert fit.deviance == pytest.approx(2*(-4+5*np.log(5))+.125)


def test_unused_nuisance_and_fixed_parameter():
    model = ProfiledBinnedPoisson(lambda mu, t: [mu+t['fixed']],
                                  [NuisanceParameter('unused'),
                                   NuisanceParameter('fixed', 2, bounds=(2, 2))])
    fit = model.fit([4])
    assert fit.converged and fit.locally_flat == ('unused',)
    assert fit.theta_hat['fixed'] == 2
    assert model.observed_upper_limit([4]).mu_upper == pytest.approx(
        BinnedPoissonProfile().observed_upper_limit([1], [2], [4]).mu_upper)


@pytest.mark.parametrize('observed', ([9, 3], [1, 0], [0, 0]))
def test_nuisance_free_observed_parity(observed):
    s, b = np.array([2., 1.]), np.array([2., 1.])
    generic = ProfiledBinnedPoisson(lambda mu, t: mu*s+b)
    known = BinnedPoissonProfile()
    assert generic.observed_upper_limit(observed).mu_upper == pytest.approx(
        known.observed_upper_limit(s, b, observed).mu_upper, abs=1e-7)
    assert generic.q_mu(4, observed) == pytest.approx(known.q_mu(4, s, b, observed))


def test_asimov_fractional_counts_and_constrained_limit():
    s, b = np.array([1., 2.]), np.array([3.5, 1.25])
    known = BinnedPoissonProfile().expected_upper_limit(s, b)
    plain = ProfiledBinnedPoisson(lambda mu, t: mu*s+b)
    result = plain.expected_upper_limit()
    assert result.reference_counts == tuple(b)
    assert result.mu_upper == pytest.approx(known.mu_upper)
    model = ProfiledBinnedPoisson(lambda mu, t: mu*s+b*t['scale'],
                                  [NuisanceParameter('scale', 1, .8, (0, None))],
                                  GaussianPenalty.independent({'scale': 1}, {'scale': .5}))
    assert model.expected_upper_limit().mu_upper > result.mu_upper
    with pytest.raises(ValueError, match='integers'):
        model.fit(b)


def test_impossible_data_and_no_crossing():
    impossible = ProfiledBinnedPoisson(lambda mu, t: [0])
    assert not impossible.fit([1], mu=1).converged
    with pytest.raises(RuntimeError, match='fit failed'):
        impossible.observed_upper_limit([1])
    flat = ProfiledBinnedPoisson(lambda mu, t: [2], root_policy=RootPolicy(max_bracket_steps=4))
    with pytest.raises(RuntimeError, match='bracket'):
        flat.observed_upper_limit([2])


def test_nonconvergence_is_public_and_not_used_for_limits():
    model = ProfiledBinnedPoisson(lambda mu, t: [mu + t['b'], t['b']],
                                  [NuisanceParameter('b', 1, bounds=(0, None))], maxiter=1)
    assert not model.fit([10, 4]).converged
    with pytest.raises(RuntimeError, match='fit failed'):
        model.observed_upper_limit([10, 4])


def test_signal_absorbed_by_nuisance_has_no_finite_upper_crossing():
    model = ProfiledBinnedPoisson(lambda mu, t: [np.exp(mu+t['offset'])],
                                  [NuisanceParameter('offset')],
                                  root_policy=RootPolicy(max_bracket_steps=5))
    with pytest.raises(RuntimeError, match='bracket'):
        model.observed_upper_limit([1])


def test_bad_callback_shape_and_invalid_domain():
    wrong = ProfiledBinnedPoisson(lambda mu, t: [1, 2])
    with pytest.raises(ValueError, match='identical shapes'):
        wrong.fit([1], mu=0)
    excluded = ProfiledBinnedPoisson(lambda mu, t: None if mu < 1 else [mu])
    assert not excluded.fit([1], mu=0).converged
    assert excluded.fit([1]).mu_hat == pytest.approx(1)


def test_asimov_public_fit_and_profile_match_analytic_solution_and_limit():
    from scipy.stats import norm

    # Data are [2.5, 2.5], generated at nominal b (not initial b).
    model = ProfiledBinnedPoisson(
        lambda mu, t: [mu+t['b'], t['b']],
        [NuisanceParameter('b', 2.5, 1., (0., None))],
    )
    best = model.fit_asimov()
    assert best.converged and best.evaluations > 0 and best.status
    assert best.mu_hat == pytest.approx(0, abs=1e-8)
    assert best.theta_hat['b'] == pytest.approx(2.5)
    assert best.deviance == pytest.approx(0, abs=1e-12)
    for mu in (0., 1., 3.):
        conditional = model.fit_asimov(mu)
        # Solve 2 = 2.5/(mu+b) + 2.5/b.
        b = (2.5-mu+np.hypot(2.5, mu))/2
        means = np.array([mu+b, b])
        deviance = 2*np.sum(means-2.5-2.5*np.log(means/2.5))
        assert conditional.converged and conditional.evaluations > 0
        assert conditional.mu_hat == mu
        assert conditional.theta_hat['b'] == pytest.approx(b)
        assert conditional.deviance == pytest.approx(deviance, abs=1e-10)
        assert model.q_mu_asimov(mu) == pytest.approx(deviance, abs=1e-10)
    limit = model.expected_upper_limit()
    assert limit.reference_counts == (2.5, 2.5)
    assert model.q_mu_asimov(limit.mu_upper) == pytest.approx(norm.ppf(.9)**2)

    for call in (model.fit, model.observed_upper_limit,
                 lambda data: model.q_mu(1., data)):
        with pytest.raises(ValueError, match='integers'):
            call(limit.reference_counts)


def test_asimov_one_sided_statistic_with_positive_global_best_fit():
    # Nominal b=2 generates n=2. Prefer b=1 independently so mu_hat=1.
    model = ProfiledBinnedPoisson(
        lambda mu, t: [mu+t['b']],
        [NuisanceParameter('b', 2., bounds=(0., None))],
        GaussianPenalty.independent({'b': 1.}, {'b': .5}),
    )
    assert model.fit_asimov().mu_hat == pytest.approx(1.)
    assert model.fit_asimov(.5).deviance > 0
    assert model.q_mu_asimov(.5) == 0.
    assert model.q_mu_asimov(2.) > 0.


def test_asimov_invalid_nominal_model_rejected_consistently():
    model = ProfiledBinnedPoisson(lambda mu, t: None if mu == 0 else [mu])
    for call in (model.fit_asimov, lambda: model.q_mu_asimov(1.),
                 model.expected_upper_limit):
        with pytest.raises(ValueError, match='nominal background-only model'):
            call()


@pytest.mark.parametrize('scale', (1e-9, 1., 1e9, 1e12))
def test_asimov_limit_respects_signal_units_and_penalty_origin(scale):
    from scipy.stats import norm

    plain = ProfiledBinnedPoisson(lambda mu, t: [2.5+mu])
    model = ProfiledBinnedPoisson(lambda mu, t: [2.5+scale*mu],
                                  penalty=lambda t: 1e16, mu_initial=1/scale)
    fit = model.fit_asimov()
    assert fit.converged
    assert scale*fit.mu_hat == pytest.approx(0., abs=1e-12)
    assert fit.deviance == 1e16  # The public deviance retains the penalty origin.
    limit = model.expected_upper_limit()
    assert scale*limit.mu_upper == pytest.approx(plain.expected_upper_limit().mu_upper, rel=1e-8)
    assert model.q_mu_asimov(limit.mu_upper) == pytest.approx(norm.ppf(.9)**2, rel=1e-8)


def test_asimov_limit_rejects_jump_over_profile_threshold():
    model = ProfiledBinnedPoisson(lambda mu, t: [2.5 if mu < 1 else 10.])
    with pytest.raises(RuntimeError, match='likelihood-ratio residual'):
        model.expected_upper_limit()


def test_local_check_accepts_exact_seed_in_disconnected_penalty_domain():
    def penalty(theta):
        x = theta['x']
        if abs(x-1) < .05:
            return (x-1)**2
        if abs(x-3) < .05:
            return 2+(x-3)**2
        return np.inf

    model = ProfiledBinnedPoisson(lambda mu, t: [2.5+mu],
                                  [NuisanceParameter('x', 3., bounds=(.9, 3.1))], penalty)
    fitted = model.fit_asimov(0., starts=[(0., {'x': 1.})])
    assert fitted.converged and fitted.theta_hat['x'] == 1. and fitted.deviance == 0.


def test_stiff_penalty_refit_preserves_count_sensitive_nuisance():
    # x has a stiff penalty but does not affect the spectrum. y affects both.
    # At mu=2, the conditional y score is 1 - 2.5/(4.5+y) + y = 0.
    model = ProfiledBinnedPoisson(
        lambda mu, t: [2.5+mu+t['y']],
        [NuisanceParameter('x', 1., bounds=(-2., 2.)),
         NuisanceParameter('y', 0., bounds=(-1., 1.))],
        penalty=lambda t: 1e16*t['x']**2+t['y']**2,
    )
    y = (-5.5+np.sqrt(5.5**2-8.))/2
    expected_q = 2*(2+y-2.5*np.log1p((2+y)/2.5))+y*y
    fit = model.fit_asimov(2.)
    assert fit.converged
    assert fit.theta_hat['x'] == pytest.approx(0., abs=1e-12)
    assert fit.theta_hat['y'] == pytest.approx(y, abs=1e-7)
    assert model.q_mu_asimov(2.) == pytest.approx(expected_q, abs=1e-9)
