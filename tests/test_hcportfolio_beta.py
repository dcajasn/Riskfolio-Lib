import pytest

import riskfolio as rp


@pytest.mark.parametrize("value", [None, 1e-8, 0.05, 0.5, 1 - 1e-8])
def test_hcportfolio_beta_accepts_valid_values(value):
    port = rp.HCPortfolio(beta=value)
    assert port.beta == value

    port_setter = rp.HCPortfolio()
    port_setter.beta = value
    assert port_setter.beta == value


@pytest.mark.parametrize(
    "value",
    [-0.1, 0.0, 1e-9, 1 - 1e-9, 1.0, 5.0, float("nan"), float("inf")],
)
def test_hcportfolio_beta_rejects_out_of_range_values(value):
    with pytest.raises(ValueError, match="beta"):
        rp.HCPortfolio(beta=value)

    port = rp.HCPortfolio()
    with pytest.raises(ValueError, match="beta"):
        port.beta = value


@pytest.mark.parametrize("value", ["0.05", 1, [0.05]])
def test_hcportfolio_beta_rejects_invalid_types(value):
    with pytest.raises(TypeError, match="beta"):
        rp.HCPortfolio(beta=value)

    port = rp.HCPortfolio()
    with pytest.raises(TypeError, match="beta"):
        port.beta = value
