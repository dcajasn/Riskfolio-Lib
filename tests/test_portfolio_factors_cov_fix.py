import numpy as np
import pandas as pd

import riskfolio as rp
import riskfolio.src.AuxFunctions as af


def _make_collinear_returns_and_factors(scale: float = 1.0):
    rng = np.random.default_rng(42)
    dates = pd.date_range("2024-01-01", periods=40, freq="B")
    f1 = rng.normal(0.0, scale, size=len(dates))
    f2 = rng.normal(0.0, 1.5 * scale, size=len(dates))
    f3 = f1 + f2  # exact collinearity -> singular factor covariance
    factors = pd.DataFrame({"F1": f1, "F2": f2, "F3": f3}, index=dates)
    returns = pd.DataFrame(
        {
            "A1": 0.5 * f1 + 0.3 * f2 + rng.normal(0.0, 0.2 * scale, size=len(dates)),
            "A2": 0.2 * f1 + 0.6 * f2 + rng.normal(0.0, 0.2 * scale, size=len(dates)),
            "A3": -0.3 * f1 + 0.4 * f2 + rng.normal(0.0, 0.2 * scale, size=len(dates)),
        },
        index=dates,
    )
    return returns, factors


def test_factors_stats_fixes_non_psd_cov_f_before_assets_stats():
    returns, factors = _make_collinear_returns_and_factors(scale=1.0)
    assert af.is_pos_def(factors.cov(), threshold=1e-6) is False

    port = rp.Portfolio(returns=returns)
    port.factors = factors
    assert port.cov is None

    port.factors_stats()

    assert port.cov is None
    assert isinstance(port.cov_f, pd.DataFrame)
    assert port.cov_f.index.tolist() == ["F1", "F2", "F3"]
    assert port.cov_f.columns.tolist() == ["F1", "F2", "F3"]
    assert af.is_pos_def(port.cov_f, threshold=1e-8) is True


def test_factors_stats_fixes_non_psd_cov_f_after_assets_stats_without_mutating_cov():
    returns, factors = _make_collinear_returns_and_factors(scale=1.0)
    assert af.is_pos_def(factors.cov(), threshold=1e-6) is False

    port = rp.Portfolio(returns=returns)
    port.factors = factors
    port.assets_stats()

    # Replace port.cov with a non-PD sentinel matrix to verify factors_stats()
    # never touches self.cov when fixing self.cov_f.
    sentinel_cov = pd.DataFrame(
        [[1.0, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]],
        index=returns.columns,
        columns=returns.columns,
    )
    port.cov = sentinel_cov.copy()

    port.factors_stats()

    pd.testing.assert_frame_equal(port.cov, sentinel_cov)
    assert af.is_pos_def(port.cov_f, threshold=1e-8) is True


def test_factors_stats_warning_references_cov_f_when_still_not_pos_def(capsys):
    returns, factors = _make_collinear_returns_and_factors(scale=0.01)
    assert af.is_pos_def(factors.cov(), threshold=1e-6) is False

    port = rp.Portfolio(returns=returns)
    port.factors = factors
    port.factors_stats()

    captured = capsys.readouterr()
    assert port.cov is None
    assert np.linalg.eigvalsh(port.cov_f.to_numpy()).min() > 0
    assert "You must convert self.cov_f to a positive definite matrix" in captured.out
    assert "self.cov " not in captured.out


def test_factors_stats_value_error_from_cov_fix_references_cov_f(monkeypatch, capsys):
    returns, factors = _make_collinear_returns_and_factors(scale=1.0)

    def _fail_first_cov_fix(cov, *args, **kwargs):
        if cov.columns.tolist() == ["F1", "F2", "F3"]:
            raise ValueError("cannot fix cov_f")
        return orig_cov_fix(cov, *args, **kwargs)

    orig_cov_fix = af.cov_fix
    monkeypatch.setattr(af, "cov_fix", _fail_first_cov_fix)

    port = rp.Portfolio(returns=returns)
    port.factors = factors
    port.factors_stats()

    captured = capsys.readouterr()
    assert port.cov is None
    assert "You must convert self.cov_f to a positive definite matrix" in captured.out
    assert "self.cov " not in captured.out
