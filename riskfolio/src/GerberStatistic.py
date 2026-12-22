# Copyright (c) 2020-2026, Dany Cajas
# This code is mainly based on Yinsen Miao's work available in:
# https://github.com/yinsenm/gerber/blob/af04c2ee5adf342393b028b85ab5546f31c0c8d3/src/gerber.py


import numpy as np
import pandas as pd
import riskfolio.src.AuxFunctions as af

__all__ = [
    "gerber_cov_stat0",
    "gerber_cov_stat1",
    "gerber_cov_stat2",
]

ArrayLike = np.ndarray | pd.DataFrame

def gerber_cov_stat0(
    X: ArrayLike,
    threshold: float = 0.5):
    r"""
    Compute Gerber covariance Statistics 0 or original Gerber statistics
    :cite:`d-Gerber2021`, not always PSD, however this function fixes the
    covariance matrix finding the nearest covariance matrix that is positive
    semidefinite.

    Parameters
    ----------
    X : array_like of shape (n_samples, n_assets), optional
        Assets returns matrix, where n_samples is the number of
        observations and n_assets is the number of assets.

    threshold : float
        Threshold value for the Gerber correlation calculation. It must be between 0 and 1.

    Returns
    -------
    value : ndarray
        Gerber covariance matrix of shape (n_features, n_features), where
        n_features is the number of features.

    """
    # Threshold shall between 0 and 1
    assert 1 > threshold > 0

    flag = False
    if isinstance(X, pd.DataFrame):
        cols = X.columns.tolist()
        X1 = X.to_numpy()
        flag = True
    else:
        X1 = X.copy()

    n, p = X1.shape

    # Sample standard deviations (ddof=1)
    sd_vec = X1.std(axis=0, ddof=1)

    # Threshold vector
    threshold_vec = threshold * sd_vec

    # U: positive observations
    # D: negative observations
    U = X1 >= threshold_vec
    D = X1 <= -threshold_vec

    # S = U - D
    S = U.astype(np.float64)
    S -= D.astype(np.float64)

    # A = U + D (active observations)
    A = U.astype(np.float64)
    A += D.astype(np.float64)

    # Numerator: N_CONC - N_DISC
    numerator = S.T @ S

    # Number of active observations per asset
    active_count = A.sum(axis=0)

    # Number of jointly active observations
    active_overlap = A.T @ A

    # Denominator: n - nn
    denominator = (active_count[:, None] + active_count[None, :] - active_overlap)

    # Gerber correlation
    corr = np.full((p, p), np.nan, dtype=np.float64)
    np.divide(numerator, denominator, out=corr, where=denominator > 0)

    # Gerber covariance
    cov = corr * np.outer(sd_vec, sd_vec)
    
    if af.is_pos_def(cov) == False:
        cov = af.cov_fix(cov, method="clipped")

    if flag:
        cov = pd.DataFrame(cov, index=cols, columns=cols)

    return cov


def gerber_cov_stat1(
    X: ArrayLike,
    threshold: float = 0.5
    ):
    r"""
    Compute Gerber covariance Statistics 1 :cite:`d-Gerber2021`.

    Parameters
    ----------
    X : array_like of shape (n_samples, n_assets), optional
        Assets returns matrix, where n_samples is the number of
        observations and n_assets is the number of assets.

    threshold : float
        Threshold is between 0 and 1.

    Returns
    -------
    value : bool
        Gerber covariance matrix of shape (n_features, n_features), where
        n_features is the number of features.

    """
    # Threshold shall between 0 and 1
    assert 1 > threshold > 0

    flag = False
    if isinstance(X, pd.DataFrame):
        cols = X.columns.tolist()
        X1 = X.to_numpy()
        flag = True
    else:
        X1 = X.copy()

    n, p = X1.shape

    # Sample standard deviations (ddof=1)
    sd_vec = X1.std(axis=0, ddof=1)

    # Threshold vector
    threshold_vec = threshold * sd_vec

    # U: positive observations
    # D: negative observations
    U = X1 >= threshold_vec
    D = X1 <= -threshold_vec

    # S = U - D
    S = U.astype(np.float64)
    S -= D.astype(np.float64)

    # A = U + D (active observations)
    A = U.astype(np.float64)
    A += D.astype(np.float64)

    # Numerator: N_CONC - N_DISC
    numerator = S.T @ S

    # Number of active observations per asset
    active_count = A.sum(axis=0)

    # Number of jointly active observations
    active_overlap = A.T @ A

    # Denominator: n - nn
    denominator = (active_count[:, None] + active_count[None, :] - active_overlap)

    # Gerber correlation
    corr = np.full((p, p), np.nan, dtype=np.float64)
    np.divide(numerator, denominator, out=corr, where=denominator > 0)

    # Gerber covariance
    cov = corr * np.outer(sd_vec, sd_vec)

    if flag:
        cov = pd.DataFrame(cov, index=cols, columns=cols)

    return cov


def gerber_cov_stat2(
    X: ArrayLike,
    threshold: float = 0.5
    ):
    r"""
    Compute Gerber covariance Statistics 2 :cite:`d-Gerber2021`.

    Parameters
    ----------
    X : array_like of shape (n_samples, n_assets), optional
        Assets returns matrix, where n_samples is the number of
        observations and n_assets is the number of assets.

    threshold : float
        Threshold is between 0 and 1.

    Returns
    -------
    value : bool
        Gerber covariance mtrix of shape (n_features, n_features), where
        n_features is the number of features.

    """
    # Threshold shall between 0 and 1
    assert 1 > threshold > 0

    flag = False
    if isinstance(X, pd.DataFrame):
        cols = X.columns.tolist()
        X1 = X.to_numpy()
        flag = True
    else:
        X1 = X.copy()

    n, p = X1.shape
    
    # Sample standard deviations (ddof=1)
    sd_vec = X1.std(axis=0, ddof=1)

    # Thresholds
    threshold_vec = threshold * sd_vec

    # Construct S = U - D
    S = (X1 >= threshold_vec).astype(np.float64) - (X1 <= -threshold_vec).astype(np.float64)

    # Single matrix multiplication
    H = S.astype(np.float64).T @ S.astype(np.float64)

    # Normalization
    h = np.sqrt(np.diag(H))

    # Avoid division by zero
    scale = np.zeros(p, dtype=np.float64)
    np.divide(sd_vec, h, out=scale, where=h > 0)

    # Covariance matrix directly
    cov = H * np.outer(scale, scale)

    if flag:
        cov = pd.DataFrame(cov, index=cols, columns=cols)

    return cov
