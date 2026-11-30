"""Independent likelihood and limit checks for WIMP-LEGEND 95ce5ae."""
from dataclasses import replace
from math import log, sqrt
from statistics import NormalDist

import numpy as np
import pytest
from scipy.optimize import brentq, root
from scipy.special import xlogy

from wimp_legend.statistics import GaussianPenalty, NuisanceParameter, ProfiledBinnedPoisson, RootPolicy


def deviance(n, m):
    return float(2 * np.sum(m - n + xlogy(n, n / m)))


def threshold(cl):
    return NormalDist().inv_cdf(cl)**2


@pytest.mark.parametrize('observed', [None, [12, 5], [3, 10]])
@pytest.mark.parametrize('cl', [.8, .9, .95])
def test_two_bin_closed_form(observed, cl):
    model = ProfiledBinnedPoisson(lambda mu, t: [mu+t['b'], 2*t['b']],
        [NuisanceParameter('b', 3.25, .1, (0, None))])
    n = np.array([3.25, 6.5] if observed is None else observed)
    mu_hat = max(0, n[0]-n[1]/2)
    def profile(mu):
        linear = 3*mu-n.sum()
        b = (sqrt(linear**2+12*n[1]*mu)-linear)/6
        return b, deviance(n, np.array([mu+b, 2*b]))
    fit = model.fit_asimov if observed is None else lambda mu=None: model.fit(observed, mu=mu)
    q = model.q_mu_asimov if observed is None else lambda mu: model.q_mu(mu, observed)
    limit = model.expected_upper_limit if observed is None else lambda **kw: model.observed_upper_limit(observed, **kw)
    global_fit = fit()
    assert global_fit.converged
    assert global_fit.mu_hat == pytest.approx(mu_hat, abs=3e-7)
    assert global_fit.deviance == pytest.approx(profile(mu_hat)[1], abs=1e-11)
    for mu in (0, .25, 5, 15):
        b, d = profile(mu)
        conditional = fit(mu)
        assert conditional.converged
        assert conditional.theta_hat['b'] == pytest.approx(b, abs=1e-7)
        assert conditional.deviance == pytest.approx(d, abs=1e-10)
        expected_q = 0 if mu <= mu_hat else d-profile(mu_hat)[1]
        assert q(mu) == pytest.approx(expected_q, abs=1e-10)
    upper = brentq(lambda m:profile(m)[1]-profile(mu_hat)[1]-threshold(cl), mu_hat, 50)
    result = limit(confidence_level=cl)
    assert result.mu_upper == pytest.approx(upper, abs=1e-8)
    assert q(result.mu_upper) == pytest.approx(threshold(cl), abs=1e-8)


@pytest.mark.parametrize('cl', [.8, .9, .95])
def test_fractional_nuisance_free_root(cl):
    n = 2.75
    model = ProfiledBinnedPoisson(lambda mu, t: [n+4*mu])
    expected = brentq(lambda mu:2*(4*mu-n*log(1+4*mu/n))-threshold(cl), 0, 10)
    assert model.expected_upper_limit(confidence_level=cl).mu_upper == pytest.approx(expected, abs=1e-9)
    for call in (model.fit, model.observed_upper_limit, lambda n:model.q_mu(1,n)):
        with pytest.raises(ValueError, match='integers'):
            call([n])


@pytest.mark.parametrize('kind', ['free', 'independent', 'correlated', 'custom'])
def test_sidebands_score_reference_and_starts(kind, record_property):
    # Three background templates: continuum, two correlated line groups, and neutrinos.
    # Bins 4–6 are background-only control regions.
    B = np.array([[12.1,5,9],[14,12,5],[16,7,3],[32,90,1],[150,5,.5],[9,4,52]])
    s = np.array([8.,5.,2.,0.,0.,0.])
    names = ('continuum','lines','neutrinos')
    nominal = np.ones(3)
    cov = np.array([[.16,.03,0],[.03,.09,-.018],[0,-.018,.25]])
    if kind == 'independent':
        cov = np.diag(np.diag(cov))
    P = np.zeros((3,3)) if kind in ('free','custom') else np.linalg.inv(cov)
    penalty = None
    if kind == 'independent':
        penalty = GaussianPenalty.independent(dict.fromkeys(names,1.), dict(zip(names,np.sqrt(np.diag(cov)))))
    if kind == 'correlated':
        # Deliberately use a different key order from the model.
        order = [2,0,1]
        penalty = GaussianPenalty({names[i]:1. for i in order},cov[np.ix_(order,order)])
    if kind == 'custom':
        penalty = lambda t:sum(3*(t[k]-1)**4 for k in names)
    n = B@nominal
    def expected(mu, t):
        return mu*s+B@np.array([t[k] for k in names])
    def opt(mu):
        def score(x):
            d = x-1
            return B.T@(1-n/(mu*s+B@x))+P@d+(6*d**3 if kind=='custom' else 0)
        result = root(score, nominal, tol=1e-11)
        x = result.x
        assert min(x)>0 and max(x)<3 and np.linalg.norm(score(x), np.inf)<1e-9
        d = x-1
        return x,deviance(n,mu*s+B@x)+d@P@d+(3*sum(d**4) if kind=='custom' else 0)
    upper = brentq(lambda mu:opt(mu)[1]-threshold(.9),0,4)
    record_property('reference_upper', upper)
    for initial in ([.15,2.7,.2],[2.8,.2,2.6]):
        model = ProfiledBinnedPoisson(expected, [NuisanceParameter(k,1.,x,(.05,3.)) for k,x in zip(names,initial)],penalty)
        starts = [(2.,dict(zip(names,initial)))]
        best = model.fit_asimov(starts=starts)
        assert best.converged and best.mu_hat == pytest.approx(0, abs=1e-8)
        for mu in (.25, upper, 1.5):
            theta,d = opt(mu)
            fit = model.fit_asimov(mu, starts=starts)
            assert fit.converged
            np.testing.assert_allclose(list(fit.theta_hat.values()),theta,rtol=0,atol=1e-6)
            assert fit.deviance == pytest.approx(d,abs=2e-10)
        result = model.expected_upper_limit(starts=starts)
        assert result.mu_upper == pytest.approx(upper, abs=5e-8)
        assert model.q_mu_asimov(result.mu_upper,starts=starts) == pytest.approx(threshold(.9), abs=5e-8)
    if kind == 'correlated':
        # Scale the templates and exposure together with mu. Fisher is local,
        # and the upper crossing approaches z/sqrt(I_eff) at high exposure.
        exposure = 2000.
        H = np.column_stack((s,B))
        I = exposure*H.T @ (H/n[:,None])
        I[1:,1:] += P
        effective = I[0,0]-I[0,1:]@np.linalg.solve(I[1:,1:], I[1:,0])
        fisher_limit = sqrt(threshold(.9)/effective)
        large = ProfiledBinnedPoisson(lambda mu,t:exposure*expected(mu,t), model.parameters, penalty)
        exact = large.expected_upper_limit().mu_upper
        record_property('fisher_upper', fisher_limit)
        record_property('high_exposure_upper', exact)
        assert exact == pytest.approx(fisher_limit,rel=.004)


def test_bound_active_and_fixed():
    model = ProfiledBinnedPoisson(lambda mu,t:[mu+t['a'],t['b']],
        [NuisanceParameter('a',.5,bounds=(0,1)),NuisanceParameter('b',2,bounds=(2,2))])
    lower = model.fit([0,2])
    assert lower.converged and lower.mu_hat == pytest.approx(0,abs=1e-8)
    assert lower.theta_hat == pytest.approx({'a':0,'b':2},abs=1e-8)
    upper = model.fit([4,2],mu=0)
    assert upper.converged and upper.theta_hat == pytest.approx({'a':1,'b':2},abs=1e-8)


def test_correlated_ridge_detected_by_profile_even_when_coordinate_probes_miss():
    model = ProfiledBinnedPoisson(lambda mu,t:[2.5*(1+.5*np.tanh(mu+t['x'])),5.25],
        [NuisanceParameter('x',bounds=(-40,40))],root_policy=RootPolicy(max_bracket_steps=5))
    for mu in (1., 4., 16.):
        fit = model.fit_asimov(mu)
        assert fit.converged and fit.theta_hat['x'] == pytest.approx(-mu,abs=1e-7)
        assert not fit.locally_flat
        assert model.q_mu_asimov(mu) == pytest.approx(0, abs=1e-12)
    with pytest.raises(RuntimeError,match='bracket'):
        model.expected_upper_limit()


def test_additive_penalty_offset_does_not_change_likelihood_ratio():
    model = ProfiledBinnedPoisson(lambda mu,t:[2.5+mu])
    shifted = replace(model, penalty=lambda _:1e16)
    assert shifted.q_mu_asimov(2.) == pytest.approx(model.q_mu_asimov(2.),abs=1e-9)
    assert shifted.expected_upper_limit().mu_upper == pytest.approx(model.expected_upper_limit().mu_upper)


def test_rescaled_strength_hits_requested_profile_crossing():
    model = ProfiledBinnedPoisson(lambda mu,t:[2.5+mu])
    scaled = replace(model,expected_counts=lambda mu,t:[2.5+1e12*mu])
    limit = scaled.expected_upper_limit()
    assert scaled.q_mu_asimov(limit.mu_upper) == pytest.approx(threshold(.9),abs=1e-8)
    assert 1e12*limit.mu_upper == pytest.approx(model.expected_upper_limit().mu_upper)


def test_exact_nominal_mle_does_not_report_unsuccessful_optimizer():
    model = ProfiledBinnedPoisson(lambda mu,t:[2.5+1e9*mu])
    best = model.fit_asimov()
    assert best.mu_hat == 0 and best.deviance == 0
    assert best.converged, best.status


def test_nearly_singular_gaussian_covariance_from_distant_starts(record_property):
    cov = np.array([[1.,.999],[.999,1.]])
    precision = np.linalg.inv(cov)
    n = np.array([40.,30.])
    template = np.array([20.,15.])
    def score(x):
        return template-n/x+precision@(x-1)
    oracle = root(score,[1.95,1.95],tol=1e-11).x
    assert np.linalg.norm(score(oracle),np.inf)<1e-9
    for initial in ([.2,2.7],[2.7,.2]):
        model = ProfiledBinnedPoisson(lambda mu,t:template*np.array([t['a'],t['b']])+[mu,0],
            [NuisanceParameter(k,1.,x,(.05,3.)) for k,x in zip(('a','b'),initial)],
            GaussianPenalty({'a':1.,'b':1.},cov))
        fit = model.fit(n,mu=0)
        assert fit.converged
        np.testing.assert_allclose(list(fit.theta_hat.values()),oracle,atol=3e-6,rtol=0)
        record_property('evaluations',fit.evaluations)


def test_finite_custom_domain_feasible_multistart():
    def penalty(t):
        x=t['x']
        if abs(x-1)<.05:
            return 2+(x-1)**2
        if abs(x-3)<.05:
            return (x-3)**2
        return np.inf
    model = ProfiledBinnedPoisson(lambda mu,t:[2.5+mu],
        [NuisanceParameter('x',1.,bounds=(.9,3.1))],penalty)
    local = model.fit_asimov(0.)
    supplied = model.fit_asimov(0.,starts=[(0.,{'x':3.})])
    assert supplied.deviance <= local.deviance + 1e-12
    assert local.deviance == pytest.approx(penalty(local.theta_hat))
    assert supplied.deviance == pytest.approx(0.)
    assert supplied.theta_hat['x'] == pytest.approx(3.)
