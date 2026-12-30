import numpy as np
import pytest

import riskfolio as rp


@pytest.mark.parametrize(
    ("wcvrg", "args"),
    [
        (rp.owa_wcvrg, (4,)),
        (rp.owa_wcvrg_scenarios, (np.arange(4), np.full(4, 0.25))),
    ],
)
@pytest.mark.parametrize(
    ("gain_args", "expected"),
    [
        ({}, [-0.75, -0.25, 0.25, 0.75]),
        ({"betas": [0.125, 0.25]}, [-0.75, -0.25, 0, 1]),
        ({"weights_b": [0.25, 0.75]}, [-0.75, -0.25, 0.375, 0.625]),
    ],
)
def test_wcvrg_independent_gain_defaults(wcvrg, args, gain_args, expected):
    result = wcvrg(*args, alphas=[0.25, 0.5], weights_a=[0.5, 0.5], **gain_args)

    np.testing.assert_array_equal(result, np.array(expected).reshape(-1, 1))
