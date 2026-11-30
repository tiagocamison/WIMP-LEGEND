"""An exact feasible custom-penalty start must not lose its validation status."""
import numpy as np
import pytest

from wimp_legend.statistics import NuisanceParameter, ProfiledBinnedPoisson


def test_exact_feasible_custom_start_reports_convergence():
    def penalty(theta):
        x = theta['x']
        if abs(x - 1) < .05:
            return (x - 1)**2
        if abs(x - 3) < .05:
            return 2 + (x - 3)**2
        return np.inf

    model = ProfiledBinnedPoisson(
        lambda mu, theta: [2.5 + mu],
        [NuisanceParameter('x', 3., bounds=(.9, 3.1))],
        penalty,
    )
    ordinary = model.fit_asimov(0.)
    assert ordinary.converged and ordinary.deviance == pytest.approx(2.)
    seeded = model.fit_asimov(0., starts=[(0., {'x': 1.})])
    assert seeded.theta_hat['x'] == 1 and seeded.deviance == 0
    assert seeded.converged, seeded.status
