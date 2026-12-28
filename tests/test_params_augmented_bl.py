import numpy as np
import pandas as pd
import pytest

import riskfolio.src.ParamsEstimation as pe


@pytest.fixture
def abl_inputs():
    rng = np.random.default_rng(42)
    assets = ["A", "B", "C"]
    factors = ["F1", "F2"]
    X = pd.DataFrame(rng.normal(0.001, 0.02, size=(60, 3)), columns=assets)
    F = pd.DataFrame(rng.normal(0.0005, 0.015, size=(60, 2)), columns=factors)
    B = pd.DataFrame(
        [[0.001, 0.8, 0.2], [0.002, 0.5, 0.5], [-0.001, 0.2, 0.9]],
        index=assets,
        columns=["const", *factors],
    )
    w_values = [0.4, 0.35, 0.25]
    w_df = pd.DataFrame(w_values, index=assets, columns=["weights"])
    P_df = pd.DataFrame([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]], columns=assets)
    Q_df = pd.DataFrame([[0.02], [-0.01]])
    P_f_df = pd.DataFrame([[1.0, 0.0], [0.0, 1.0]], columns=factors)
    Q_f_df = pd.DataFrame([[0.01], [0.005]])
    return {
        "X": X,
        "F": F,
        "B": B,
        "w_values": w_values,
        "w_df": w_df,
        "P_df": P_df,
        "Q_df": Q_df,
        "P_f_df": P_f_df,
        "Q_f_df": Q_f_df,
    }


def _assert_abl_parity(actual, expected):
    for got, exp in zip(actual, expected):
        pd.testing.assert_frame_equal(got, exp, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(
    "w_factory",
    [
        lambda vals, cols: np.array(vals),
        lambda vals, cols: pd.Series(vals, index=cols),
        lambda vals, cols: list(vals),
        lambda vals, cols: np.array([vals]),
        lambda vals, cols: pd.DataFrame([vals], columns=cols),
    ],
    ids=["1d_ndarray", "series", "list", "2d_row_ndarray", "2d_row_dataframe"],
)
def test_augmented_black_litterman_w_coercion_parity(abl_inputs, w_factory):
    X, F, B = abl_inputs["X"], abl_inputs["F"], abl_inputs["B"]
    P_df, Q_df = abl_inputs["P_df"], abl_inputs["Q_df"]
    P_f_df, Q_f_df = abl_inputs["P_f_df"], abl_inputs["Q_f_df"]

    expected = pe.augmented_black_litterman(
        X, abl_inputs["w_df"], F, B, P=P_df, Q=Q_df, P_f=P_f_df, Q_f=Q_f_df
    )
    w_in = w_factory(abl_inputs["w_values"], X.columns)
    actual = pe.augmented_black_litterman(
        X, w_in, F, B, P=P_df, Q=Q_df, P_f=P_f_df, Q_f=Q_f_df
    )

    _assert_abl_parity(actual, expected)


@pytest.mark.parametrize(
    "single_view", [False, True], ids=["multi_view", "single_view"]
)
def test_augmented_black_litterman_asset_views_list_and_1d_parity(
    abl_inputs, single_view
):
    X, F, B = abl_inputs["X"], abl_inputs["F"], abl_inputs["B"]
    P_df = abl_inputs["P_df"].iloc[:1] if single_view else abl_inputs["P_df"]
    Q_df = abl_inputs["Q_df"].iloc[:1] if single_view else abl_inputs["Q_df"]

    expected = pe.augmented_black_litterman(X, abl_inputs["w_df"], F, B, P=P_df, Q=Q_df)

    actual_list = pe.augmented_black_litterman(
        X,
        abl_inputs["w_values"],
        F,
        B,
        P=P_df.values.tolist(),
        Q=Q_df.values.tolist(),
    )
    _assert_abl_parity(actual_list, expected)

    if single_view:
        actual_1d = pe.augmented_black_litterman(
            X,
            np.array(abl_inputs["w_values"]),
            F,
            B,
            P=P_df.to_numpy().ravel(),
            Q=Q_df.to_numpy(),
        )
        _assert_abl_parity(actual_1d, expected)


@pytest.mark.parametrize(
    "single_view", [False, True], ids=["multi_view", "single_view"]
)
def test_augmented_black_litterman_factor_views_list_and_1d_parity(
    abl_inputs, single_view
):
    X, F, B = abl_inputs["X"], abl_inputs["F"], abl_inputs["B"]
    P_f_df = abl_inputs["P_f_df"].iloc[:1] if single_view else abl_inputs["P_f_df"]
    Q_f_df = abl_inputs["Q_f_df"].iloc[:1] if single_view else abl_inputs["Q_f_df"]

    expected = pe.augmented_black_litterman(
        X, abl_inputs["w_df"], F, B, P_f=P_f_df, Q_f=Q_f_df
    )

    actual_list = pe.augmented_black_litterman(
        X,
        pd.Series(abl_inputs["w_values"], index=X.columns),
        F,
        B,
        P_f=P_f_df.values.tolist(),
        Q_f=Q_f_df.values.tolist(),
    )
    _assert_abl_parity(actual_list, expected)

    if single_view:
        actual_1d = pe.augmented_black_litterman(
            X,
            np.array(abl_inputs["w_values"]),
            F,
            B,
            P_f=P_f_df.to_numpy().ravel(),
            Q_f=Q_f_df.to_numpy(),
        )
        _assert_abl_parity(actual_1d, expected)


def test_augmented_black_litterman_combined_views_list_parity(abl_inputs):
    X, F, B = abl_inputs["X"], abl_inputs["F"], abl_inputs["B"]
    P_df, Q_df = abl_inputs["P_df"], abl_inputs["Q_df"]
    P_f_df, Q_f_df = abl_inputs["P_f_df"], abl_inputs["Q_f_df"]

    expected = pe.augmented_black_litterman(
        X, abl_inputs["w_df"], F, B, P=P_df, Q=Q_df, P_f=P_f_df, Q_f=Q_f_df
    )
    actual = pe.augmented_black_litterman(
        X,
        abl_inputs["w_values"],
        F,
        B,
        P=P_df.values.tolist(),
        Q=Q_df.values.tolist(),
        P_f=P_f_df.values.tolist(),
        Q_f=Q_f_df.values.tolist(),
    )

    _assert_abl_parity(actual, expected)


@pytest.mark.parametrize(
    "bad_w",
    [
        np.ones((3, 2)),
        pd.DataFrame(np.ones((3, 2)), index=["A", "B", "C"]),
        np.array([0.5, 0.5]),
        [0.5, 0.5],
        np.ones((1, 3, 2)),
    ],
    ids=["2d_matrix", "2col_dataframe", "wrong_len_1d", "wrong_len_list", "3d_array"],
)
def test_augmented_black_litterman_rejects_invalid_w_shapes(abl_inputs, bad_w):
    X, F, B = abl_inputs["X"], abl_inputs["F"], abl_inputs["B"]
    with pytest.raises(ValueError, match="w must contain one weight per asset"):
        pe.augmented_black_litterman(
            X, bad_w, F, B, P=abl_inputs["P_df"], Q=abl_inputs["Q_df"]
        )
