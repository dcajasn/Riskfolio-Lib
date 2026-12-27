import pytest

from riskfolio.src.RiskFunctions import CVaR_Hist, VaR_Hist


@pytest.mark.parametrize("risk_measure", [VaR_Hist, CVaR_Hist])
@pytest.mark.parametrize(
    "probs,message",
    [([-0.25, 1.25], "non-negative"), ([0.5, 1.0], "sum one"), ([1.0], "Tx1 size")],
)
def test_historical_risk_rejects_invalid_probabilities(risk_measure, probs, message):
    with pytest.raises(ValueError, match=message):
        risk_measure([-0.20, 0.10], alpha=0.5, probs=probs)


@pytest.mark.parametrize("risk_measure", [VaR_Hist, CVaR_Hist])
def test_historical_risk_accepts_zero_probability_scenarios(risk_measure):
    assert risk_measure([-0.20, 0.10], alpha=0.5, probs=[1, 0]) == pytest.approx(0.20)
