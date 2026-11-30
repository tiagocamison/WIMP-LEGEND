"""Analytic regression for a stiff penalty whose nominal value is far from its minimum."""
from math import log1p
from statistics import NormalDist

import pytest
from scipy.optimize import brentq

from wimp_legend.statistics import NuisanceParameter, ProfiledBinnedPoisson


def analytic_profile(mu):
    return 2 * (mu - 2.5 * log1p(mu / 2.5))


def model():
    # x only enters the penalty. Profiling exactly eliminates it at x=0.
    return ProfiledBinnedPoisson(
        lambda mu, theta: [2.5 + mu],
        (NuisanceParameter('x', nominal=1., bounds=(-2., 2.)),),
        penalty=lambda theta: 1e16 * theta['x']**2,
    )


def test_centering_preserves_profile_when_penalty_minimum_is_far_from_origin():
    assert model().q_mu_asimov(2.) == pytest.approx(analytic_profile(2.), abs=1e-9)


def test_centering_preserves_smooth_upper_crossing():
    critical = NormalDist().inv_cdf(.9)**2
    expected = brentq(lambda mu: analytic_profile(mu) - critical, 0., 10.)
    fit = model()
    result = fit.expected_upper_limit()
    assert result.mu_upper == pytest.approx(expected, rel=1e-8)
    assert fit.q_mu_asimov(result.mu_upper) == pytest.approx(critical, rel=1e-8)
