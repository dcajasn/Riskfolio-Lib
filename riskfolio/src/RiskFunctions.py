# Copyright (c) 2020-2026, Dany Cajas
# All rights reserved.
# This work is licensed under BSD 3-Clause "New" or "Revised" License.
# License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt


import numpy as np
import pandas as pd
import cvxpy as cp
import scipy.stats as st
import riskfolio.src.OwaWeights as owa
import riskfolio.src.ParamsEstimation as pe
import riskfolio.external.cppfunctions as cf
from scipy.optimize import minimize, Bounds
from scipy.linalg import null_space, pinv
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import warnings

ArrayLike = np.ndarray | pd.DataFrame | pd.Series

__all__ = [
    "MAD",
    "SemiDeviation",
    "Kurtosis",
    "SemiKurtosis",
    "EvenMoment",
    "EvenSemiMoment",
    "VaR_Hist",
    "CVaR_Hist",
    "WR",
    "LPM",
    "Entropic_RM",
    "EVaR_Hist",
    "RLVaR_Hist",
    "MDD_Abs",
    "ADD_Abs",
    "DaR_Abs",
    "CDaR_Abs",
    "EDaR_Abs",
    "RLDaR_Abs",
    "UCI_Abs",
    "MDD_Rel",
    "ADD_Rel",
    "DaR_Rel",
    "CDaR_Rel",
    "EDaR_Rel",
    "RLDaR_Rel",
    "UCI_Rel",
    "GMD",
    "TG",
    "RG",
    "VRG",
    "CVRG",
    "TGRG",
    "EVRG",
    "RVRG",
    "L_Moment",
    "L_Moment_CRM",
    "NEA",
    "Sharpe_Risk",
    "Sharpe",
    "Risk_Contribution",
    "Risk_Margin",
    "Factors_Risk_Contribution",
    "BrinsonAttribution",
    "indicators_prior_posterior",
]


def MAD(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Mean Absolute Deviation (MAD) of a returns series.

    .. math::
        \text{MAD}(X) = \sum_{t=1}^{T}
        q_{t}| X_{t} - \mathbb{E}(X_{t}) |
    
    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.
        
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
        
    Returns
    -------
    value : float
        MAD of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = a - mu
    value = np.average(np.absolute(value), axis=0, weights=probs_)
    value = np.array(value).item()

    return value


def SemiDeviation(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Semi Deviation of a returns series.

    .. math::
        \text{SemiDev}(X) = \left [\frac{T}{T-1}\sum_{t=1}^{T}
        q_{t} \min (X_{t} - \mathbb{E}(X_{t}), 0)^2 \right ]^{1/2}

    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Semi Deviation of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = mu - a
    value = np.average(np.power(np.where(value >= 0, value, 0), 2), axis=0, weights=probs_) * T / (T - 1)
    value = np.power(value, 0.5).item()

    return value


def Kurtosis(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Square Root Kurtosis of a returns series.

    .. math::
        \text{Kurt}(X) = \left [ \sum_{t=1}^{T}
        q_{t} (X_{t} - \mathbb{E}(X_{t}))^{4} \right ]^{1/2}

    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Square Root Kurtosis of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = mu - a
    value = np.average(np.power(value, 4), axis=0, weights=probs_)
    value = np.power(value, 0.5).item()

    return value


def SemiKurtosis(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Semi Square Root Kurtosis of a returns series.

    .. math::
        \text{SemiKurt}(X) = \left [ \sum_{t=1}^{T}
        q_{t} \min (X_{t} - \mathbb{E}(X_{t}), 0)^{4} \right ]^{1/2}

    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.
        
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Semi Square Root Kurtosis of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = mu - a
    value = np.average(np.power(np.where(value >= 0, value, 0), 4), axis=0, weights=probs_)
    value = np.power(value, 0.5).item()

    return value


def EvenMoment(
    X: ArrayLike,
    p: int = 2,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the p-th Root of Even Moment of order 2 * p of a returns series.

    .. math::
        \text{EM}_{p}(X) = \left [\sum_{t=1}^{T}
        q_{t} (X_{t} - \mathbb{E}(X_{t}))^{2p} \right ]^{1/p}

    Where:

    :math:`p` is the order of the Even Moment.
    :math:`q_{t}` is the probability of the t-th return scenario.

    Parameters
    ---------
    X : array_like
        Returns series, must have Tx1 size.
    p : int
        Order of the Even Moment. It must be higher equal than 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        p-th Root Even Moment of order 2 * p of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")
    if isinstance(p, int) is False or p < 2:
        raise ValueError("p must be an integer higher equal than 2")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if p < 2 or isinstance(p, int) is False:
        raise ValueError("p must be an integer higher equal than 2")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = mu - a
    value = np.average(np.power(value, int(2 * p)), axis=0, weights=probs_)
    value = np.power(value, 1 / int(p)).item()

    return value


def EvenSemiMoment(
    X: ArrayLike,
    p: int = 2,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the p-th Root of Semi Even Moment of order 2 * p of a returns series.

    .. math::
        \text{ESM}_{p}(X) = \left [ \sum_{t=1}^{T}
        q_{t} \min (X_{t} - \mathbb{E}(X_{t}), 0)^{2p} \right ]^{1/p}

    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.
    
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    p : int
        Order of the Semi Even Moment. It must be higher equal than 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        p-th Root Semi Even Moment of order 2 * p of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")
    if isinstance(p, int) is False or p < 2:
        raise ValueError("p must be an integer higher equal than 2")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if p < 2 or isinstance(p, int) is False:
        raise ValueError("p must be an integer higher equal than 2")

    mu = np.average(a, axis=0, weights=probs_).reshape(1, -1)
    mu = np.repeat(mu, T, axis=0)
    value = mu - a
    value = np.average(np.power(np.where(value >= 0, value, 0), int(2 * p)), axis=0, weights=probs_)
    value = np.power(value, 1 / int(p)).item()

    return value


def VaR_Hist(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Value at Risk (VaR) of a returns series.

    .. math::
        \text{VaR}_{\alpha}(X) = -\inf_{t \in (0,T)} \left \{ X_{t} \in
        \mathbb{R}: F_{X}(X_{t})>\alpha \right \}

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of VaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        VaR of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    indexes = np.argsort(a, axis=0).flatten()
    cum_probs = np.cumsum(probs_[indexes])
    index = np.where(cum_probs - alpha >= 0, cum_probs - alpha, np.inf).argmin()
    value = -a[indexes[index]]
    value = np.array(value).item()

    return value


def CVaR_Hist(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Conditional Value at Risk (CVaR) of a returns series.

    .. math::
        \text{CVaR}_{\alpha}(X) = \text{VaR}_{\alpha}(X) +
        \frac{1}{\alpha} \sum_{t=1}^{T} q_{t} \max(-X_{t} -
        \text{VaR}_{\alpha}(X), 0)

    Where:

    :math:`q_{t}` is the probability of the t-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of CVaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        CVaR of a returns series.
    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    indexes = np.argsort(a, axis=0).flatten()
    cum_probs = np.cumsum(probs_[indexes])
    index = np.where(cum_probs - alpha >= 0, cum_probs - alpha, np.inf).argmin()
    value = -a[indexes[index]] - probs_[indexes[:index]].T @ (a[indexes[:index]] - a[indexes[index]])/alpha
    value = np.array(value).item()

    return value


def WR(
    X: ArrayLike,
):
    r"""
    Calculate the Worst Realization (WR) or Worst Scenario of a returns series.

    .. math::
        \text{WR}(X) = \max(-X)

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        WR of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    value = -np.min(X)

    return value


def LPM(
    X: ArrayLike,
    MAR: float = 0,
    p: int = 2,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the First, Second or p-th Lower Partial Moment of a returns series.

    .. math::
        \text{LPM}(X, \text{MAR}, 1) &= \sum_{t=1}^{T} q_{t}
        \max(\text{MAR} - X_{t}, 0) \\
        \text{LPM}(X, \text{MAR}, 2) &= \left [ \sum_{t=1}^{T} q_{t}
        \max(\text{MAR} - X_{t}, 0)^{2} \right ]^{\frac{1}{2}} \\

    Where:

    :math:`\text{MAR}` is the minimum acceptable return.
    :math:`p` is the order of the :math:`\text{LPM}`.
    :math:`q_{t}` is the probability of the t-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    MAR : float, optional
        Minimum acceptable return. The default is 0.
    p : float, optional
        Order of the :math:`\text{LPM}`. The default is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        p-th Lower Partial Moment of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")
    if p not in [1, 2]:
        raise ValueError("p can only be 1 or 2")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if p < 2 or isinstance(p, int) is False:
        raise ValueError("p must be an integer higher equal than 1")

    if p == 2:
        factor = T / (T - 1)
    else:
        factor = 1

    value = MAR - a
    value = np.average(np.power(np.where(value >= 0, value, 0), int(p)), axis=0, weights=probs_) * factor
    value = np.power(value, 1 / int(p)).item()

    return value


def Entropic_RM(
    X: ArrayLike,
    z: float,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Entropic Risk Measure (ERM) of a returns series.

    .. math::
        \text{ERM}_{\alpha}(X) = z\ln \left (\frac{M_X(z^{-1})}{\alpha} \right )

    Where:

    :math:`M_X(z)` is the moment generating function of X.
    
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    z : float, optional
        Risk aversion parameter, must be greater than zero. The default is 1.
    alpha : float, optional
        Significance level of EVaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        ERM of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    value = np.average(np.exp(-a/z), axis=0, weights=probs_)
    value = z * (np.log(value) + np.log(1 / alpha))
    value = np.array(value).item()

    return value


def _Entropic_RM(
    z: float,
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
    ):
    r"""
    Evaluate the entropic risk objective for a returns series.

    Parameters
    ----------
    z : float or array_like
        Positive risk aversion parameter. A one-element array-like is accepted
        when called by the optimizer. The default is 1.
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level. The default is 0.05.

    Returns
    -------
    value : float
        Entropic risk measure.
    """
    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    value = np.average(np.exp(-a/z), axis=0, weights=probs_)
    value = z * (np.log(value) + np.log(1 / alpha))
    value = np.array(value).item()

    return value


def EVaR_Hist(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the Entropic Value at Risk (EVaR) of a returns series.

    .. math::
        \text{EVaR}_{\alpha}(X) = \inf_{z>0} \left \{ z
        \ln \left (\frac{M_X(z^{-1})}{\alpha} \right ) \right \}

    Where:

    :math:`M_X(t)` is the moment generating function of X.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of EVaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports exponential cone programming.
        Used to calculate EVaR, EVRG and EDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    (value, z) : tuple
        EVaR of a returns series and value of z that minimize EVaR.

    """

    solvers = ["CLARABEL", "ECOS", "SCS", "MOSEK", "COPT"]
    if solver not in solvers:
        raise ValueError("Only solvers that support exponential cone are allowed")
    else:
        solvers.remove(solver)
        solvers.insert(0, solver)

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    warnings.filterwarnings("ignore")

    # Primal Formulation with Scipy
    bnd = Bounds([1e-24], [np.inf])
    result = minimize(
        _Entropic_RM, [1], args=(a, alpha, probs_), method="SLSQP", bounds=bnd, tol=1e-12
    )

    if bool(result.success) is True:
        t = result.x
        t = t.item()
        value = _Entropic_RM(t, a, alpha, probs_)
    elif bool(result.success) is False:
        t = None
        value = None

    if value is None:
        # Primal Formulation with cvxpy
        t = cp.Variable((1, 1))
        z = cp.Variable((1, 1), nonneg=True)
        ui = cp.Variable((T, 1))
        ones = np.ones((T, 1))

        constraints = [
            probs_.T @ ui <= z,
            cp.ExpCone(-a - t, ones @ z, ui),
        ]

        risk = t + z * np.log(1 / alpha)
        objective = cp.Minimize(risk * 1000)
        prob = cp.Problem(objective, constraints)

        for solver_i in solvers:
            try:
                prob.solve(solver=solver_i)
                if risk.value is not None and np.isfinite(risk.value):
                    break
            except cp.SolverError:
                continue

        if risk.value is None:
            t = None
            value = None
        else:
            t = z.value.item()
            value = risk.value.item()

    if value is None:
        raise ValueError("EVaR cannot be calculated")

    return (value, t)


def RLVaR_Hist(
    X: ArrayLike,
    alpha: float = 0.05,
    kappa: float = 0.3,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the Relativistic Value at Risk (RLVaR) of a returns series.
    I recommend only use this function with MOSEK solver.

    .. math::
        \text{RLVaR}^{\kappa}_{\alpha}(X) & = \left \{
        \begin{array}{ll}
        \underset{z, t, \psi, \theta,  \varepsilon, \omega}{\text{inf}} & t + z \ln_{\kappa} \left ( \frac{1}{\alpha T} \right ) + \sum^T_{i=1} q_{i} T \left ( \psi_{i} + \theta_{i}  \right ) \\
        \text{s.t.} & -X  - t + \varepsilon + \omega \leq 0\\
        & z \geq 0 \\
        & \left ( z \left ( \frac{1+\kappa}{2\kappa} \right ), \psi_{i} \left ( \frac{1+\kappa}{\kappa} \right ), \varepsilon_{i} \right) \in \mathcal{P}_3^{1/(1+\kappa),\, \kappa/(1+\kappa)} \\
        & \left ( \omega_{i}\left ( \frac{1}{1-\kappa} \right ), \theta_{i}\left ( \frac{1}{\kappa} \right),  -z \left ( \frac{1}{2\kappa} \right ) \right ) \in \mathcal{P}_3^{1-\kappa,\, \kappa} \\
        \end{array} \right .

    Where:

    :math:`\mathcal{P}_3^{\alpha,\, 1-\alpha}` is the power cone 3D.
    :math:`\kappa` is the deformation parameter.
    :math:`q_{i}` is the probability of the i-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of EVaR. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLVaR, must be between 0 and 1. The default is 0.3.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used
        to calculate RLVaR and RLDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : tuple
        RLVaR of a returns series.

    """

    solvers = ["CLARABEL", "MOSEK", "SCS"]
    if solver not in solvers:
        raise ValueError("Only solvers that support 3D-power cone are allowed")
    else:
        solvers.remove(solver)
        solvers.insert(0, solver)

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    # Dual Formulation with cvxpy
    Z = cp.Variable((T, 1))
    nu = cp.Variable((T, 1))
    tau = cp.Variable((T, 1))
    ones = np.ones((T, 1))

    c = ((1 / (alpha * T)) ** kappa - (1 / (alpha * T)) ** (-kappa)) / (2 * kappa)

    constraints = [
        cp.sum(Z) == 1,
        Z >= 0,
        Z <= 1,
        cp.sum(nu - tau) / (2 * kappa) <= c,
        cp.PowCone3D(nu, probs_ * T, Z, 1 / (1 + kappa)),
        cp.PowCone3D(Z, probs_ * T, tau, 1 - kappa),
    ]
    risk = Z.T @ (-a)

    objective = cp.Maximize(risk)
    prob = cp.Problem(objective, constraints)

    for solver_i in solvers:
        try:
            prob.solve(solver=solver_i)
            if risk.value is not None and np.isfinite(risk.value):
                break
        except cp.SolverError:
            continue

    if risk.value is None:
        value = None
    else:
        value = risk.value.item()

    if value is None:
        # Primal Formulation with cvxpy
        t = cp.Variable((1, 1))
        z = cp.Variable((1, 1))
        omega = cp.Variable((T, 1))
        psi = cp.Variable((T, 1))
        theta = cp.Variable((T, 1))
        nu = cp.Variable((T, 1))

        constraints = [
            cp.PowCone3D(
                z * (1 + kappa) / (2 * kappa) * ones,
                psi * (1 + kappa) / kappa,
                nu,
                1 / (1 + kappa),
            ),
            cp.PowCone3D(
                omega / (1 - kappa), theta / kappa, -z / (2 * kappa) * ones, (1 - kappa)
            ),
            -a - t + nu + omega <= 0,
            z >= 0,
        ]

        c = ((1 / (alpha * T)) ** kappa - (1 / (alpha * T)) ** (-kappa)) / (2 * kappa)
        risk = t + c * z + T * probs_.T @ (psi + theta)

        objective = cp.Minimize(risk * 1000)
        prob = cp.Problem(objective, constraints)

        for solver_i in solvers:
            try:
                prob.solve(solver=solver_i)
                if risk.value is not None and np.isfinite(risk.value):
                    break
            except cp.SolverError:
                continue

        if risk.value is None:
            value = None
        else:
            value = risk.value.item()

    if value is None:
        raise ValueError("RLVaR cannot be calculated")

    return value


def _uncompoundend_drawdowns(
    X: ArrayLike,
):
    r"""
    Calculate Drawdown series (DD) of a returns series
    using uncumpounded cumulative returns.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : np.ndarray
        Drawdown series using uncumpounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    prices = np.insert(a, 0, 1, axis=0)
    NAV = np.cumsum(np.array(prices), axis=0)
    peak = -np.inf
    DD = []
    for i in NAV:
        if i > peak:
            peak = i
        DD.append(np.maximum(peak - i, 0).item())

    return np.array(DD[1:])


def MDD_Abs(
    X: ArrayLike,
):
    r"""
    Calculate the Maximum Drawdown (MDD) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{MDD}(X) & = \max_{k \in (0,T)} \left (\text{DD}(X,k) \right ) \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        MDD of an uncompounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = np.max(DD).item()

    return value


def ADD_Abs(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Average Drawdown (ADD) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{ADD}(X) & = \sum_{k=0}^{T} q_{k} \text{DD}(X,k) \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.
        
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        ADD of an uncompounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = np.average(DD, weights=probs_.flatten()).item()

    return value


def DaR_Abs(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Drawdown at Risk (DaR) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{DaR}_{\alpha}(X) & = \max_{k \in (0,T)} \left \{ \text{DD}(X,k)
        \in \mathbb{R}: F_{\text{DD}} \left ( \text{DD}(X,k) \right )< 1-\alpha
        \right \} \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\
    
    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of DaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        DaR of an uncompounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = VaR_Hist(-DD, alpha=alpha, probs=probs_)

    return value


def CDaR_Abs(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Conditional Drawdown at Risk (CDaR) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{CDaR}_{\alpha}(X) & = \text{DaR}_{\alpha}(X) + \frac{1}{\alpha}
        \sum_{k=0}^{T} q_{k} \max \left ( \text{DD}(X,k) - \text{DaR}_{\alpha}(X), 0 \right ) \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Where:

    :math:`\text{DaR}_{\alpha}` is the Drawdown at Risk of an uncompounded
    cumulated return series :math:`X`.
    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of CDaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        CDaR of an uncompounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = CVaR_Hist(-DD, alpha=alpha, probs=probs_)

    return value


def EDaR_Abs(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
    solver: str = 'CLARABEL',
):
    r"""
    Calculate the Entropic Drawdown at Risk (EDaR) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{EDaR}_{\alpha}(X) & = \inf_{z>0} \left \{ z
        \ln \left (\frac{M_{\text{DD}(X)}(z^{-1})}{\alpha} \right ) \right \}  \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of EDaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports exponential cone programming.
        Used to calculate EVaR, EVRG and EDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    (value, z) : tuple
        EDaR of an uncompounded cumulative returns series
        and value of z that minimize EDaR.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value, t = EVaR_Hist(-DD, alpha=alpha, probs=probs_, solver=solver)

    return (value, t)


def RLDaR_Abs(
    X: ArrayLike,
    alpha: float = 0.05,
    kappa: float = 0.3,
    probs: ArrayLike | None = None,
    solver: str = 'CLARABEL',
):
    r"""
    Calculate the Relativistic Drawdown at Risk (RLDaR) of a returns series
    using uncompounded cumulative returns. I recommend only use this function with MOSEK solver.

    .. math::
        \text{RLDaR}^{\kappa}_{\alpha}(X) & = \text{RLVaR}^{\kappa}_{\alpha}(\text{DD}(X)) \\
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.
        
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of EVaR. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLDaR, must be between 0 and 1. The default is 0.3.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used
        to calculate RLVaR, RVRG and RLDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : tuple
        RLDaR of an uncompounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = RLVaR_Hist(-DD, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)

    return value


def UCI_Abs(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Ulcer Index (UCI) of a returns series
    using uncompounded cumulative returns.

    .. math::
        \text{UCI}(X) =\sqrt{\sum_{j=0}^{T} q_{k} \left (\text{DD}(X,k)\right )^2}
        \text{DD}(X,k) & = \max_{j \in (0,k)} \left ( \sum_{i=0}^{j}X_{i} 
        \right )- \sum_{i=0}^{k}X_{i} \\

    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Ulcer Index of an uncompounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _uncompoundend_drawdowns(a)
    value = np.power(np.average(DD**2, weights=probs_.flatten()).item(), 0.5)

    return value


def _compoundend_drawdowns(
    X: ArrayLike,
):
    r"""
    Calculate Drawdown series (DD) of a returns series
    using cumpounded cumulative returns.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : np.ndarray
        Drawdown series using cumpounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    prices = 1 + np.insert(a, 0, 0, axis=0)
    NAV = np.cumprod(np.array(prices), axis=0)
    peak = -np.inf
    DD = []
    for i in NAV:
        if i > peak:
            peak = i
        DD.append(np.maximum((peak - i) / peak, 0).item())

    return np.array(DD[1:])


def MDD_Rel(
    X: ArrayLike,
):
    r"""
    Calculate the Maximum Drawdown (MDD) of a returns series
    using cumpounded cumulative returns.

    .. math::
         \text{MDD}(X) & = \max_{j \in (0,T)}\left ( \text{DD}(X,k) \right) \\
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\
    
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        MDD of a cumpounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = np.max(DD).item()

    return value


def ADD_Rel(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Average Drawdown (ADD) of a returns series
    using cumpounded cumulative returns.

    .. math::
        \text{ADD}(X) = \frac{1}{T}\sum_{j=0}^{T} \left [ \max_{t \in (0,j)}
        \left ( \prod_{i=0}^{t}(1+X_{i}) \right )- \prod_{i=0}^{j}(1+X_{i})
        \right ]

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        ADD of a cumpounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = np.average(DD, weights=probs_.flatten()).item()

    return value


def DaR_Rel(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Drawdown at Risk (DaR) of a returns series
    using cumpounded cumulative returns.

    .. math::
        \text{DaR}_{\alpha}(X) & = \max_{k \in (0,T)} \left \{ \text{DD}(X,k)
        \in \mathbb{R}: F_{\text{DD}} \left ( \text{DD}(X,k) \right )< 1 - \alpha
        \right \} \\
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\

    Where: 

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of DaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        DaR of a cumpounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("X must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = VaR_Hist(-DD, alpha=alpha, probs=probs_)

    return value


def CDaR_Rel(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Conditional Drawdown at Risk (CDaR) of a returns series
    using cumpounded cumulative returns.

    .. math::
        \text{CDaR}_{\alpha}(X) & = \text{DaR}_{\alpha}(X) + \frac{1}{\alpha}
        \sum_{k=0}^{T} q_{k} \max \left (\text{DD}(X,k) - \text{DaR}_{\alpha}(X), 0 \right ) \\
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\

    Where:

    :math:`\text{DaR}_{\alpha}` is the Drawdown at Risk of a cumpound
    cumulated return series :math:`X`.
    :math:`q_{k}` is the probability of the k-th return scenario.
    
    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of CDaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        CDaR of a cumpounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("X must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = CVaR_Hist(-DD, alpha=alpha, probs=probs_)

    return value


def EDaR_Rel(
    X: ArrayLike,
    alpha: float = 0.05,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the Entropic Drawdown at Risk (EDaR) of a returns series
    using cumpounded cumulative returns.

    .. math::
        \text{EDaR}_{\alpha}(X) & = \inf_{z>0} \left \{ z
        \ln \left (\frac{M_{\text{DD}(X)}(z^{-1})}{\alpha} \right ) \right \}  \\
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\

    Where:

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size..
    alpha : float, optional
        Significance level of EDaR. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports exponential cone programming.
        Used to calculate EVaR, EVRG and EDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    (value, z) : tuple
        EDaR of a cumpounded cumulative returns series
        and value of z that minimize EDaR.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("X must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value, t = EVaR_Hist(-DD, alpha=alpha, probs=probs_, solver=solver)

    return (value, t)


def RLDaR_Rel(
    X: ArrayLike,
    alpha: float = 0.05,
    kappa: float = 0.3,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the Relativistic Drawdown at Risk (RLDaR) of a returns series
    using compounded cumulative returns. I recommend only use this function with MOSEK solver.

    .. math::
        \text{RLDaR}^{\kappa}_{\alpha}(X) & = \text{RLVaR}^{\kappa}_{\alpha}(\text{DD}(X)) \\
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\

    Where:

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of RLDaR. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLDaR, must be between 0 and 1. The default is 0.3.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used
        to calculate RLVaR, RVRG and RLDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : tuple
        RLDaR of a compounded cumulative returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("X must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = RLVaR_Hist(-DD, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)

    return value


def UCI_Rel(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Ulcer Index (UCI) of a returns series
    using cumpounded cumulative returns.

    .. math::
        \text{UCI}(X) =\sqrt{\sum_{k=0}^{T} q_{k}\left ( \text{DD}(X,k) \right ) ^2}
        \text{DD}(X,k) & = \max_{t \in (0,j)} \left ( \prod_{i=0}^{t}(1+X_{i}) \right )
        - \prod_{i=0}^{j}(1+X_{i}) \\

    Where:

    :math:`q_{k}` is the probability of the k-th return scenario.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Ulcer Index of a cumpounded cumulative returns.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    DD = _compoundend_drawdowns(a)
    value = np.power(np.average(DD**2, weights=probs_.flatten()).item(), 0.5)

    return value


def GMD(
    X: ArrayLike,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Gini Mean Difference (GMD) of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Gini Mean Difference of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if probs is None:
        w_ = owa.owa_gmd(T)
    else:
        w_ = owa.owa_gmd_scenarios(a, probs_)

    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def TG(
    X: ArrayLike,
    alpha: float = 0.05,
    a_sim: int = 100,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Tail Gini of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of Tail Gini. The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini. The default is 100.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Tail Gini of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if probs_ is None:
        w_ = owa.owa_tg(T, alpha, a_sim)
    else:
        w_ = owa.owa_tg_scenarios(a, probs_, alpha, a_sim)

    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def RG(
    X: ArrayLike,
):
    r"""
    Calculate the range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T = a.shape[0]
    w_ = owa.owa_rg(T)
    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def VRG(
    X: ArrayLike,
    alpha: float = 0.05,
    beta: float | None = None,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the VaR range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of VaR of losses. The default is 0.05.
    beta : float or None, optional
        Significance level of VaR of gains. If None it duplicates alpha value.
        The default is None.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        VaR Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if beta is None:
        beta = alpha

    value_L = VaR_Hist(a, alpha=alpha, probs=probs_)
    value_G = VaR_Hist(-a, alpha=beta, probs=probs_)

    value = value_L + value_G

    return value


def CVRG(
    X: ArrayLike,
    alpha: float = 0.05,
    beta: float | None = None,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the CVaR range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of CVaR of losses. The default is 0.05.
    beta : float or None, optional
        Significance level of CVaR of gains. If None it duplicates alpha value.
        The default is None.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        CVaR Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if beta is None:
        beta = alpha

    value_L = CVaR_Hist(a, alpha=alpha, probs=probs_)
    value_G = CVaR_Hist(-a, alpha=beta, probs=probs_)

    value = value_L + value_G

    return value


def TGRG(
    X: ArrayLike,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the Tail Gini range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of Tail Gini of losses. The default is 0.05.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float, optional
        Significance level of Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : int or None, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Tail Gini Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if beta is None:
        beta = alpha
    if b_sim is None:
        b_sim = a_sim

    if probs is None:
        w_ = owa.owa_tgrg(T, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim)
    else:
        w_ = owa.owa_tgrg_scenarios(a, probs_, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim)

    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def EVRG(
    X: ArrayLike,
    alpha: float = 0.05,
    beta: float | None = None,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the EVaR Range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of EVaR of losses. The default is 0.05.
    beta : float or None, optional
        Significance level of EVaR of gains. If None it duplicates alpha value.
        The default is None.
    solver: str, optional
        Solver available for CVXPY that supports exponential cone programming.
        Used to calculate EVaR, EVRG and EDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        EVaR Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if beta is None:
        beta = alpha

    value_L = EVaR_Hist(a, alpha=alpha, probs=probs_, solver=solver)[0]
    value_G = EVaR_Hist(-a, alpha=beta, probs=probs_, solver=solver)[0]

    value = value_L + value_G

    return value


def RVRG(
    X: ArrayLike,
    alpha: float = 0.05,
    beta: float | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the RLVaR Range of a returns series.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    alpha : float, optional
        Significance level of RLVaR of losses. The default is 0.05.
    beta : float or None, optional
        Significance level of RLVaR of gains. If None it duplicates alpha value.
        The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR for gains, must be between 0 and 1.
        The default is None.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming.
        Used to calculate EVaR, EVRG and EDaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        RLVaR Range of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if beta is None:
        beta = alpha
    if kappa_g is None:
        kappa_g = kappa

    value_L = RLVaR_Hist(a, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
    value_G = RLVaR_Hist(-a, alpha=beta, kappa=kappa_g, probs=probs_, solver=solver)

    value = value_L + value_G

    return value


def L_Moment(
    X: ArrayLike,
    k: int = 2,
    probs: ArrayLike | None = None,
):
    r"""
    Calculate the kth l-moment of a returns series.

    .. math:
        \lambda_k = {\tbinom{T}{k}}^{-1} \mathop{\sum \sum \ldots \sum}_{1
        \leq i_{1} < i_{2} \cdots < i_{k} \leq n} \frac{1}{k}
        \sum^{k-1}_{j=0} (-1)^{j} \binom{k-1}{j} y_{[i_{k-j}]} \\

    Where $y_{[i]}$ is the ith-ordered statistic.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    k : int
        Order of the l-moment. Must be an integer greater than or equal to 1.
        The default is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Kth l-moment of a returns series.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if probs is None:
        probs_ = np.ones((T,1))/T
    else:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if probs is None:
        w_ = owa.owa_l_moment(T, k=k)
    else:
        w_ = owa.owa_l_moment_scenarios(a, probs=probs_, k=k)

    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def L_Moment_CRM(
    X: ArrayLike,
    k: int = 4,
    method: str = "MSD",
    g: float = 0.5,
    max_phi: float = 0.5,
    solver: str = "CLARABEL",
):
    r"""
    Calculate a custom convex risk measure that is a weighted average of
    first k-th l-moments.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    k : int, optional
        Order of the l-moment. Must be an integer greater than or equal to 2.
        The default is 4.
    method : str, optional
        Method to calculate the weights used to combine the l-moments with
        order higher than 2. The default value is 'MSD'. Possible values are:

        - 'CRRA': Normalized Constant Relative Risk Aversion coefficients.
        - 'ME': Maximum Entropy.
        - 'MSS': Minimum Sum Squares.
        - 'MSD': Minimum Square Distance.

    g : float, optional
        Risk aversion coefficient of CRRA utility function. The default is 0.5.
    max_phi : float, optional
        Maximum weight constraint of L-moments.
        The default is 0.5.
    solver: str, optional
        Solver available for CVXPY. Used to calculate 'ME', 'MSS' and 'MSD' weights.
        The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Custom convex risk measure that is a weighted average of first k-th l-moments of a returns series.

    """
    if k < 2 or (not isinstance(k, int)):
        raise ValueError("k must be an integer higher equal than 2")
    if method not in ["CRRA", "ME", "MSS", "MSD"]:
        raise ValueError("Available methods are 'CRRA', 'ME', 'MSS' and 'MSD'")
    if g >= 1 or g <= 0:
        raise ValueError("The risk aversion coefficient mus be between 0 and 1")
    if max_phi >= 1 or max_phi <= 0:
        raise ValueError(
            "The constraint on maximum weight of L-moments must be between 0 and 1"
        )

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T = a.shape[0]
    w_ = owa.owa_l_moment_crm(
        T, k=k, method=method, g=g, max_phi=max_phi, solver=solver
    )
    value = (w_.T @ np.sort(a, axis=0)).item()

    return value


def NEA(
    w: ArrayLike,
):
    r"""
    Calculate the number of effective assets (NEA) that is the inverse of the
    Herfindahl Hirschman index (HHI).

    Parameters
    ----------
    w : array_like of shape (n_assets, 1)
        Portfolio weights, where n_assets is the number of assets.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        The NEA of the portfolio.
    """

    a = np.array(w, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("w must have n_assets x 1 size")

    value = 1 / np.sum(a**2)

    return value


###############################################################################
# Risk Adjusted Return Ratios
###############################################################################


def Sharpe_Risk(
    returns: ArrayLike,
    w: ArrayLike | None = None,
    cov: ArrayLike | None = None,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the risk measure available on the Sharpe function.

    Parameters
    ----------
    returns : array_like of shape (n_samples, n_assets)
        Returns matrix, where n_samples is the number of samples and n_assets is the number of assets.
    w : array_like of shape (n_assets, 1), optional
        Portfolio weights vector. Required when returns has more than one column, otherwise it
        defaults to a single weight of 1.
    cov : array_like of shape (n_assets, n_assets), optional
        Covariance matrix of the returns matrix. If None, it is
        estimated from returns parameter. The default is None.
    rm : str, optional
        Risk measure used in the denominator of the ratio. The default is
        'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root Kurtosis.
        - 'EM': Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root Semi Kurtosis.
        - 'ESM': Even Semi Moment of order 2 * p_em.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'VaR': Value at Risk.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. I recommend only use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'VRG' VaR range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns. I recommend only use this function with MOSEK solver.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'DaR': Drawdown at Risk of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. I recommend only use this risk measure with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.
        - 'MDD_Rel': Maximum Drawdown of compounded cumulative returns (Calmar Ratio).
        - 'ADD_Rel': Average Drawdown of compounded cumulative returns.
        - 'DaR_Rel': Drawdown at Risk of compounded cumulative returns.
        - 'CDaR_Rel': Conditional Drawdown at Risk of compounded cumulative returns.
        - 'EDaR_Rel': Entropic Drawdown at Risk of compounded cumulative returns.
        - 'RLDaR_Rel': Relativistic Drawdown at Risk of compounded cumulative returns. I recommend only use this risk measure with MOSEK solver.
        - 'UCI_Rel': Ulcer Index of compounded cumulative returns.

    rf : float, optional
        Risk free rate. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, RLVaR, DaR, CDaR, EDaR, RLDaR
        and Tail Gini of losses. The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float or None, optional
        Significance level of CVaR and Tail Gini of gains. If None it
        duplicates alpha value. The default is None.
    b_sim : int or None, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it
        duplicates a_sim value. The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR and RLDaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports exponential and power cone
        programming. Used to calculate RLVaR and RLDaR. The default value is
        'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Risk measure of the portfolio.

    """

    if isinstance(returns, pd.Series):
        returns_ = returns.to_frame().to_numpy()
    elif isinstance(returns, pd.DataFrame):
        returns_ = returns.to_numpy()
    else:
        returns_ = np.array(returns, ndmin=2)

    probs_ = None
    if probs is not None:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if returns_.shape[1] == 1:
        w_ = np.array([[1]])
    else:
        if w is None:
            raise ValueError("weights must have n_assets x 1 size")
        else:
            w_ = np.array(w, ndmin=2)

    if w_.shape[0] == 1 and w_.shape[1] > 1:
        w_ = w_.T
    if w_.shape[0] > 1 and w_.shape[1] > 1:
        raise ValueError("weights must have n_assets x 1 size")

    if cov is None:
        if probs is None:
            cov_ = np.array(np.cov(returns_, rowvar=False), ndmin=2)
        else:
            cov_ = cf.covariance_matrix(returns_, probs_)
    else:
        cov_ = np.array(cov, ndmin=2)

    a = returns_ @ w_
    if rm == "MV":
        risk = w_.T @ cov_ @ w_
        risk = np.sqrt(risk.item())
    elif rm == "MAD":
        risk = MAD(a, probs=probs_)
    elif rm == "GMD":
        risk = GMD(a, probs=probs_)
    elif rm == "MSV":
        risk = SemiDeviation(a, probs=probs_)
    elif rm == "FLPM":
        risk = LPM(a, MAR=rf, p=1, probs=probs_)
    elif rm == "SLPM":
        risk = LPM(a, MAR=rf, p=2, probs=probs_)
    elif rm == "VaR":
        risk = VaR_Hist(a, alpha=alpha, probs=probs_)
    elif rm == "CVaR":
        risk = CVaR_Hist(a, alpha=alpha, probs=probs_)
    elif rm == "TG":
        risk = TG(a, alpha=alpha, a_sim=a_sim)
    elif rm == "EVaR":
        risk = EVaR_Hist(a, alpha=alpha, probs=probs_, solver=solver)[0]
    elif rm == "RLVaR":
        risk = RLVaR_Hist(a, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
    elif rm == "WR":
        risk = WR(a)
    elif rm == "RG":
        risk = RG(a)
    elif rm == "VRG":
        risk = VRG(a, alpha=alpha, beta=beta, probs=probs_)
    elif rm == "CVRG":
        risk = CVRG(a, alpha=alpha, beta=beta, probs=probs_)
    elif rm == "TGRG":
        risk = TGRG(a, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim, probs=probs_)
    elif rm == "EVRG":
        risk = EVRG(a, alpha=alpha, beta=beta, probs=probs_, solver=solver)
    elif rm == "RVRG":
        risk = RVRG(
            a, alpha=alpha, beta=beta, kappa=kappa, kappa_g=kappa_g, probs=probs_,
            solver=solver)
    elif rm == "MDD":
        risk = MDD_Abs(a)
    elif rm == "ADD":
        risk = ADD_Abs(a, probs=probs_)
    elif rm == "DaR":
        risk = DaR_Abs(a, alpha=alpha, probs=probs_)
    elif rm == "CDaR":
        risk = CDaR_Abs(a, alpha=alpha, probs=probs_)
    elif rm == "EDaR":
        risk = EDaR_Abs(a, alpha=alpha, probs=probs_)[0]
    elif rm == "RLDaR":
        risk = RLDaR_Abs(a, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
    elif rm == "UCI":
        risk = UCI_Abs(a, probs=probs_)
    elif rm == "MDD_Rel":
        risk = MDD_Rel(a)
    elif rm == "ADD_Rel":
        risk = ADD_Rel(a, probs=probs_)
    elif rm == "DaR_Rel":
        risk = DaR_Rel(a, alpha=alpha, probs=probs_)
    elif rm == "CDaR_Rel":
        risk = CDaR_Rel(a, alpha=alpha, probs=probs_)
    elif rm == "EDaR_Rel":
        risk = EDaR_Rel(a, alpha=alpha, probs=probs_)[0]
    elif rm == "RLDaR_Rel":
        risk = RLDaR_Rel(a, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
    elif rm == "UCI_Rel":
        risk = UCI_Rel(a, probs=probs_)
    elif rm == "KT":
        risk = Kurtosis(a, probs=probs_)
    elif rm == "SKT":
        risk = SemiKurtosis(a, probs=probs_)
    elif rm == "EM":
        risk = EvenMoment(a, p=p_em, probs=probs_)
    elif rm == "ESM":
        risk = EvenSemiMoment(a, p=p_esm, probs=probs_)
    else:
        raise ValueError("rm must be a valid risk measure, got " + str(rm))

    value = risk

    return value


def Sharpe(
    returns: ArrayLike,
    w: ArrayLike | None = None,
    mu: ArrayLike | None = None,
    cov: ArrayLike | None = None,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the Risk Adjusted Return Ratio from a portfolio returns series.

    .. math::
        \text{Sharpe}(X) = \frac{\mathbb{E}(X) - r_{f}}{\phi(X)}

    Where:

    :math:`X` is the vector of portfolio returns.

    :math:`r_{f}` is the risk free rate, when the risk measure is

    :math:`\text{LPM}` uses instead of :math:`r_{f}` the :math:`\text{MAR}`.

    :math:`\phi(X)` is a convex risk measure. The risk measures availabe are:

    Parameters
    ----------

    returns : array_like of shape (n_samples, n_assets)
        Returns matrix, where n_samples is the number of samples and n_assets is the number of assets.
    w : array_like of shape (n_assets, 1), optional
        Portfolio weights vector. Required when returns has more than one column, otherwise it
        defaults to a single weight of 1.
    mu : array_like of shape (1, n_assets), optional
        Vector of expected returns, If None, it is
        estimated from returns parameter. The default is None.
    cov : array_like of shape (n_assets, n_assets), optional
        Covariance matrix of the returns matrix. If None, it is
        estimated from returns parameter. The default is None.
    rm : str, optional
        Risk measure used in the denominator of the ratio. The default is
        'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root Kurtosis.
        - 'EM': Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root Semi Kurtosis.
        - 'ESM': Even Semi Moment of order 2 * p_em.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'VaR': Value at Risk.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. I recommend only use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'VRG' VaR range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns. I recommend only use this function with MOSEK solver.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'DaR': Drawdown at Risk of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.
        - 'MDD_Rel': Maximum Drawdown of compounded cumulative returns (Calmar Ratio).
        - 'ADD_Rel': Average Drawdown of compounded cumulative returns.
        - 'DaR_Rel': Drawdown at Risk of compounded cumulative returns.
        - 'CDaR_Rel': Conditional Drawdown at Risk of compounded cumulative returns.
        - 'EDaR_Rel': Entropic Drawdown at Risk of compounded cumulative returns.
        - 'RLDaR_Rel': Relativistic Drawdown at Risk of compounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI_Rel': Ulcer Index of compounded cumulative returns.

    rf : float, optional
        Risk free rate. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, RLVaR, DaR, CDaR, EDaR, RLDaR and Tail Gini of losses.
        The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float or None, optional
        Significance level of CVaR and Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : int or None, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR and RLDaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used to calculate RLVaR and RLDaR.
        The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Risk adjusted return ratio of :math:`X`.

    """

    if isinstance(returns, pd.Series):
        returns_ = returns.to_frame().to_numpy()
    elif isinstance(returns, pd.DataFrame):
        returns_ = returns.to_numpy()
    else:
        returns_ = np.array(returns, ndmin=2)

    probs_ = None
    if probs is not None:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if returns_.shape[1] == 1:
        w_ = np.array([[1]])
    else:
        if w is None:
            raise ValueError("weights must have n_assets x 1 size")
        else:
            w_ = np.array(w, ndmin=2)

    if w_.shape[0] == 1 and w_.shape[1] > 1:
        w_ = w_.T
    if w_.shape[0] > 1 and w_.shape[1] > 1:
        raise ValueError("weights must have n_assets x 1 size")

    if cov is None:
        if probs is None:
            cov_ = np.array(np.cov(returns_, rowvar=False), ndmin=2)
        else:
            cov_ = cf.covariance_matrix(returns_, probs_)
    else:
        cov_ = np.array(cov, ndmin=2)

    if mu is None:
        if probs is None:
            mu_ = np.array(np.average(returns_, axis=0), ndmin=2)
        else:
            mu_ = np.array(np.average(returns_, axis=0, weights=probs_), ndmin=2)
    else:
        mu_ = np.array(mu, ndmin=2)

    ret = mu_ @ w_
    ret = ret.item()

    risk = Sharpe_Risk(
        returns=returns_,
        w=w_,
        cov=cov_,
        rm=rm,
        rf=rf,
        alpha=alpha,
        a_sim=a_sim,
        beta=beta,
        b_sim=b_sim,
        kappa=kappa,
        kappa_g=kappa_g,
        p_em=p_em,
        p_esm=p_esm,
        probs=probs_,
        solver=solver,
    )

    value = (ret - rf) / risk

    return value


###############################################################################
# Risk Contribution Vectors
###############################################################################


def Risk_Contribution(
    w: ArrayLike,
    returns: ArrayLike,
    cov: ArrayLike | None = None,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the risk contribution for each asset based on the selected risk measure.

    Parameters
    ----------
    w : array_like of shape (n_assets, 1)
        Portfolio weights vector, where n_assets is the number of assets.
    returns : array_like of shape (n_samples, n_assets)
        Returns matrix, where n_samples is the number of samples.
    cov : array_like of shape (n_assets, n_assets), optional
        Covariance matrix of the returns matrix. If None, it is
        estimated from returns parameter. The default is None.
    rm : str, optional
        Risk measure used in the denominator of the ratio. The default is
        'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root Kurtosis.
        - 'EM': Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root Semi Kurtosis.
        - 'ESM': Even Semi Moment of order 2 * p_esm.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'VaR': Value at Risk.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. I recommend only use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'VRG' VaR range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns. I recommend only use this function with MOSEK solver.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'DaR': Drawdown at Risk of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.
        - 'MDD_Rel': Maximum Drawdown of compounded cumulative returns (Calmar Ratio).
        - 'ADD_Rel': Average Drawdown of compounded cumulative returns.
        - 'CDaR_Rel': Conditional Drawdown at Risk of compounded cumulative returns.
        - 'EDaR_Rel': Entropic Drawdown at Risk of compounded cumulative returns.
        - 'RLDaR_Rel': Relativistic Drawdown at Risk of compounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI_Rel': Ulcer Index of compounded cumulative returns.

    rf : float, optional
        Risk free rate. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, RLVaR, DaR, CDaR, EDaR, RLDaR and Tail Gini of losses.
        The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float or None, optional
        Significance level of CVaR and Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : int or None, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR and RLDaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used to calculate RLVaR and RLDaR.
        The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Risk measure of the portfolio.

    """

    w_ = np.array(w, ndmin=2)
    if w_.shape[0] == 1 and w_.shape[1] > 1:
        w_ = w_.T
    if w_.shape[0] > 1 and w_.shape[1] > 1:
        raise ValueError("weights must have n_assets x 1 size")

    if isinstance(returns, pd.Series):
        returns_ = returns.to_frame()
        returns_ = returns_.to_numpy()
    elif isinstance(returns, pd.DataFrame):
        returns_ = returns.to_numpy()
    else:
        returns_ = np.array(returns, ndmin=2)

    probs_ = None
    if probs is not None:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if cov is None:
        if probs is None:
            cov_ = np.array(np.cov(returns_, rowvar=False), ndmin=2)
        else:
            cov_ = cf.covariance_matrix(returns_, probs_)
    else:
        cov_ = np.array(cov, ndmin=2)

    RC = []
    if rm in [
        "EVaR",
        "EDaR",
        "RLVaR",
        "RLDaR",
        "EVRG",
        "RVRG",
        "EDaR_Rel",
        "RLDaR_Rel",
    ]:
        d_i = 0.0001
    else:
        d_i = 0.0000001

    for i in range(0, w_.shape[0]):
        delta = np.zeros((w_.shape[0], 1))
        delta[i, 0] = d_i
        w_1 = w_ + delta
        w_2 = w_ - delta
        a_1 = returns_ @ w_1
        a_2 = returns_ @ w_2
        if rm == "MV":
            risk_1 = w_1.T @ cov_ @ w_1
            risk_1 = np.sqrt(risk_1.item())
            risk_2 = w_2.T @ cov_ @ w_2
            risk_2 = np.sqrt(risk_2.item())
        elif rm == "MAD":
            risk_1 = MAD(a_1, probs=probs_)
            risk_2 = MAD(a_2, probs=probs_)
        elif rm == "GMD":
            risk_1 = GMD(a_1, probs=probs_)
            risk_2 = GMD(a_2, probs=probs_)
        elif rm == "MSV":
            risk_1 = SemiDeviation(a_1, probs=probs_)
            risk_2 = SemiDeviation(a_2, probs=probs_)
        elif rm == "FLPM":
            risk_1 = LPM(a_1, MAR=rf, p=1, probs=probs_)
            risk_2 = LPM(a_2, MAR=rf, p=1, probs=probs_)
        elif rm == "SLPM":
            risk_1 = LPM(a_1, MAR=rf, p=2, probs=probs_)
            risk_2 = LPM(a_2, MAR=rf, p=2, probs=probs_)
        elif rm == "VaR":
            risk_1 = VaR_Hist(a_1, alpha=alpha, probs=probs_)
            risk_2 = VaR_Hist(a_2, alpha=alpha, probs=probs_)
        elif rm == "CVaR":
            risk_1 = CVaR_Hist(a_1, alpha=alpha, probs=probs_)
            risk_2 = CVaR_Hist(a_2, alpha=alpha, probs=probs_)
        elif rm == "TG":
            risk_1 = TG(a_1, alpha=alpha, a_sim=a_sim, probs=probs_)
            risk_2 = TG(a_2, alpha=alpha, a_sim=a_sim, probs=probs_)
        elif rm == "EVaR":
            risk_1 = EVaR_Hist(a_1, alpha=alpha, probs=probs_, solver=solver)[0]
            risk_2 = EVaR_Hist(a_2, alpha=alpha, probs=probs_, solver=solver)[0]
        elif rm == "RLVaR":
            risk_1 = RLVaR_Hist(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLVaR_Hist(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "WR":
            risk_1 = WR(a_1)
            risk_2 = WR(a_2)
        elif rm == "VRG":
            risk_1 = VRG(a_1, alpha=alpha, beta=beta, probs=probs_)
            risk_2 = VRG(a_2, alpha=alpha, beta=beta, probs=probs_)
        elif rm == "CVRG":
            risk_1 = CVRG(a_1, alpha=alpha, beta=beta, probs=probs_)
            risk_2 = CVRG(a_2, alpha=alpha, beta=beta, probs=probs_)
        elif rm == "TGRG":
            risk_1 = TGRG(a_1, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim, probs=probs_)
            risk_2 = TGRG(a_2, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim, probs=probs_)
        elif rm == "EVRG":
            risk_1 = EVRG(a_1, alpha=alpha, beta=beta, probs=probs_, solver=solver)
            risk_2 = EVRG(a_2, alpha=alpha, beta=beta, probs=probs_, solver=solver)
        elif rm == "RVRG":
            risk_1 = RVRG(
                a_1, alpha=alpha, beta=beta, kappa=kappa, kappa_g=kappa_g, probs=probs_, solver=solver
            )
            risk_2 = RVRG(
                a_2, alpha=alpha, beta=beta, kappa=kappa, kappa_g=kappa_g, probs=probs_, solver=solver
            )
        elif rm == "RG":
            risk_1 = RG(a_1)
            risk_2 = RG(a_2)
        elif rm == "MDD":
            risk_1 = MDD_Abs(a_1)
            risk_2 = MDD_Abs(a_2)
        elif rm == "ADD":
            risk_1 = ADD_Abs(a_1, probs=probs_)
            risk_2 = ADD_Abs(a_2, probs=probs_)
        elif rm == "DaR":
            risk_1 = DaR_Abs(a_1, alpha=alpha, probs=probs_)
            risk_2 = DaR_Abs(a_2, alpha=alpha, probs=probs_)
        elif rm == "CDaR":
            risk_1 = CDaR_Abs(a_1, alpha=alpha, probs=probs_)
            risk_2 = CDaR_Abs(a_2, alpha=alpha, probs=probs_)
        elif rm == "EDaR":
            risk_1 = EDaR_Abs(a_1, alpha=alpha, probs=probs_)[0]
            risk_2 = EDaR_Abs(a_2, alpha=alpha, probs=probs_)[0]
        elif rm == "RLDaR":
            risk_1 = RLDaR_Abs(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLDaR_Abs(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "UCI":
            risk_1 = UCI_Abs(a_1, probs=probs_)
            risk_2 = UCI_Abs(a_2, probs=probs_)
        elif rm == "MDD_Rel":
            risk_1 = MDD_Rel(a_1)
            risk_2 = MDD_Rel(a_2)
        elif rm == "ADD_Rel":
            risk_1 = ADD_Rel(a_1, probs=probs_)
            risk_2 = ADD_Rel(a_2, probs=probs_)
        elif rm == "DaR_Rel":
            risk_1 = DaR_Rel(a_1, alpha=alpha, probs=probs_)
            risk_2 = DaR_Rel(a_2, alpha=alpha, probs=probs_)
        elif rm == "CDaR_Rel":
            risk_1 = CDaR_Rel(a_1, alpha=alpha, probs=probs_)
            risk_2 = CDaR_Rel(a_2, alpha=alpha, probs=probs_)
        elif rm == "EDaR_Rel":
            risk_1 = EDaR_Rel(a_1, alpha=alpha, probs=probs_)[0]
            risk_2 = EDaR_Rel(a_2, alpha=alpha, probs=probs_)[0]
        elif rm == "RLDaR_Rel":
            risk_1 = RLDaR_Rel(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLDaR_Rel(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "UCI_Rel":
            risk_1 = UCI_Rel(a_1, probs=probs_)
            risk_2 = UCI_Rel(a_2, probs=probs_)
        elif rm == "KT":
            risk_1 = Kurtosis(a_1, probs=probs_) * 0.5
            risk_2 = Kurtosis(a_2, probs=probs_) * 0.5
        elif rm == "SKT":
            risk_1 = SemiKurtosis(a_1, probs=probs_) * 0.5
            risk_2 = SemiKurtosis(a_2, probs=probs_) * 0.5
        elif rm == "EM":
            risk_1 = EvenMoment(a_1, p=p_em, probs=probs_) * 0.5
            risk_2 = EvenMoment(a_2, p=p_em, probs=probs_) * 0.5
        elif rm == "ESM":
            risk_1 = EvenSemiMoment(a_1, p=p_esm, probs=probs_) * 0.5
            risk_2 = EvenSemiMoment(a_2, p=p_esm, probs=probs_) * 0.5
        else:
            raise ValueError("rm must be a valid risk measure, got " + str(rm))

        RC_i = (risk_1 - risk_2) / (2 * d_i) * w_[i, 0]
        RC.append(RC_i)

    RC = np.array(RC, ndmin=1)

    return RC


def Risk_Margin(
    w: ArrayLike,
    returns: ArrayLike,
    cov: ArrayLike | None = None,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
):
    r"""
    Calculate the risk margin for each asset based on the risk measure
    selected.

    Parameters
    ----------
    w : array_like of shape (n_assets, 1)
        Portfolio weights vector, where n_assets is the number of assets.
    returns : array_like of shape (n_samples, n_assets)
        Returns matrix, where n_samples is the number of samples.
    cov : array_like of shape (n_assets, n_assets), optional
        Covariance matrix of the returns matrix. If None, it is
        estimated from returns parameter. The default is None.
    rm : str, optional
        Risk measure used in the denominator of the ratio. The default is
        'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root Kurtosis.
        - 'EM': Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root Semi Kurtosis.
        - 'ESM': Even Semi Moment of order 2 * p_esm.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'VaR': Value at Risk.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. I recommend only use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'VRG' VaR range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'DaR': Drawdown at Risk of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.
        - 'MDD_Rel': Maximum Drawdown of compounded cumulative returns (Calmar Ratio).
        - 'ADD_Rel': Average Drawdown of compounded cumulative returns.
        - 'CDaR_Rel': Conditional Drawdown at Risk of compounded cumulative returns.
        - 'EDaR_Rel': Entropic Drawdown at Risk of compounded cumulative returns.
        - 'RLDaR_Rel': Relativistic Drawdown at Risk of compounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI_Rel': Ulcer Index of compounded cumulative returns.

    rf : float, optional
        Risk free rate. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, RLVaR, DaR, CDaR, EDaR, RLDaR
        and Tail Gini of losses. The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float or None, optional
        Significance level of VaR, CVaR, Tail Gini, EVaR and RLVaR of gains. If
        None it duplicates alpha value. The default is None.
    b_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it
        duplicates a_sim value.
        The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR and RLDaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports exponential and power cone
        programming. Used to calculate EVaR, EVRG, EDaR, RLVaR, RVRG and RLDaR.
        The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Risk margin of the portfolio.

    """

    w_ = np.array(w, ndmin=2)
    if w_.shape[0] == 1 and w_.shape[1] > 1:
        w_ = w_.T
    if w_.shape[0] > 1 and w_.shape[1] > 1:
        raise ValueError("weights must have n_assets x 1 size")

    if isinstance(returns, pd.Series):
        returns_ = returns.to_frame()
    elif isinstance(returns, pd.DataFrame):
        returns_ = returns.to_numpy()
    else:
        returns_ = np.array(returns, ndmin=2)

    probs_ = None
    if probs is not None:
        probs_ = np.array(probs, ndmin=2)
        if probs_.shape[0] == 1 and probs_.shape[1] > 1:
            probs_ = probs_.T
        if probs_.shape[0] > 1 and probs_.shape[1] > 1:
            raise ValueError("probs must have Tx1 size")
        if np.sum(probs_) <= 0.9999:
            raise ValueError("probs must sum one")
        if not np.all(np.isfinite(probs_)):
            raise ValueError("probs must not contain NaN or infinite values")

    if cov is None:
        if probs is None:
            cov_ = np.array(np.cov(returns_, rowvar=False), ndmin=2)
        else:
            cov_ = cf.covariance_matrix(returns_, probs_)
    else:
        cov_ = np.array(cov, ndmin=2)

    RM = []
    if rm in [
        "EVaR",
        "EDaR",
        "RLVaR",
        "RLDaR",
        "EVRG",
        "RVRG",
        "EDaR_Rel",
        "RLDaR_Rel",
    ]:
        d_i = 0.0001
    else:
        d_i = 0.0000001

    for i in range(0, w_.shape[0]):
        delta = np.zeros((w_.shape[0], 1))
        delta[i, 0] = d_i
        w_1 = w_ + delta
        w_2 = w_ - delta
        a_1 = returns_ @ w_1
        a_2 = returns_ @ w_2
        if rm == "MV":
            risk_1 = w_1.T @ cov_ @ w_1
            risk_1 = np.sqrt(risk_1.item())
            risk_2 = w_2.T @ cov_ @ w_2
            risk_2 = np.sqrt(risk_2.item())
        elif rm == "MAD":
            risk_1 = MAD(a_1, probs=probs_)
            risk_2 = MAD(a_2, probs=probs_)
        elif rm == "GMD":
            risk_1 = GMD(a_1, probs=probs_)
            risk_2 = GMD(a_2, probs=probs_)
        elif rm == "MSV":
            risk_1 = SemiDeviation(a_1, probs=probs_)
            risk_2 = SemiDeviation(a_2, probs=probs_)
        elif rm == "FLPM":
            risk_1 = LPM(a_1, MAR=rf, p=1, probs=probs_)
            risk_2 = LPM(a_2, MAR=rf, p=1, probs=probs_)
        elif rm == "SLPM":
            risk_1 = LPM(a_1, MAR=rf, p=2, probs=probs_)
            risk_2 = LPM(a_2, MAR=rf, p=2, probs=probs_)
        elif rm == "VaR":
            risk_1 = VaR_Hist(a_1, alpha=alpha, probs=probs_)
            risk_2 = VaR_Hist(a_2, alpha=alpha, probs=probs_)
        elif rm == "CVaR":
            risk_1 = CVaR_Hist(a_1, alpha=alpha, probs=probs_)
            risk_2 = CVaR_Hist(a_2, alpha=alpha, probs=probs_)
        elif rm == "TG":
            risk_1 = TG(a_1, alpha=alpha, a_sim=a_sim, probs=probs_)
            risk_2 = TG(a_2, alpha=alpha, a_sim=a_sim, probs=probs_)
        elif rm == "EVaR":
            risk_1 = EVaR_Hist(a_1, alpha=alpha, probs=probs_, solver=solver)[0]
            risk_2 = EVaR_Hist(a_2, alpha=alpha, probs=probs_, solver=solver)[0]
        elif rm == "RLVaR":
            risk_1 = RLVaR_Hist(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLVaR_Hist(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "WR":
            risk_1 = WR(a_1)
            risk_2 = WR(a_2)
        elif rm == "VRG":
            risk_1 = VRG(a_1, alpha=alpha, beta=beta, probs=probs_)
            risk_2 = VRG(a_2, alpha=alpha, beta=beta, probs=probs_)
        elif rm == "CVRG":
            risk_1 = CVRG(a_1, alpha=alpha, beta=beta, probs=probs_)
            risk_2 = CVRG(a_2, alpha=alpha, beta=beta, probs=probs_)
        elif rm == "TGRG":
            risk_1 = TGRG(a_1, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim, probs=probs_)
            risk_2 = TGRG(a_2, alpha=alpha, a_sim=a_sim, beta=beta, b_sim=b_sim, probs=probs_)
        elif rm == "EVRG":
            risk_1 = EVRG(a_1, alpha=alpha, beta=beta, probs=probs_, solver=solver)
            risk_2 = EVRG(a_2, alpha=alpha, beta=beta, probs=probs_, solver=solver)
        elif rm == "RVRG":
            risk_1 = RVRG(
                a_1, alpha=alpha, beta=beta, kappa=kappa, kappa_g=kappa_g, probs=probs_, solver=solver
            )
            risk_2 = RVRG(
                a_2, alpha=alpha, beta=beta, kappa=kappa, kappa_g=kappa_g, probs=probs_, solver=solver
            )
        elif rm == "RG":
            risk_1 = RG(a_1)
            risk_2 = RG(a_2)
        elif rm == "MDD":
            risk_1 = MDD_Abs(a_1)
            risk_2 = MDD_Abs(a_2)
        elif rm == "ADD":
            risk_1 = ADD_Abs(a_1, probs=probs_)
            risk_2 = ADD_Abs(a_2, probs=probs_)
        elif rm == "DaR":
            risk_1 = DaR_Abs(a_1, alpha=alpha, probs=probs_)
            risk_2 = DaR_Abs(a_2, alpha=alpha, probs=probs_)
        elif rm == "CDaR":
            risk_1 = CDaR_Abs(a_1, alpha=alpha, probs=probs_)
            risk_2 = CDaR_Abs(a_2, alpha=alpha, probs=probs_)
        elif rm == "EDaR":
            risk_1 = EDaR_Abs(a_1, alpha=alpha, probs=probs_, solver=solver)[0]
            risk_2 = EDaR_Abs(a_2, alpha=alpha, probs=probs_, solver=solver)[0]
        elif rm == "RLDaR":
            risk_1 = RLDaR_Abs(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLDaR_Abs(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "UCI":
            risk_1 = UCI_Abs(a_1, probs=probs_)
            risk_2 = UCI_Abs(a_2, probs=probs_)
        elif rm == "MDD_Rel":
            risk_1 = MDD_Rel(a_1)
            risk_2 = MDD_Rel(a_2)
        elif rm == "ADD_Rel":
            risk_1 = ADD_Rel(a_1, probs=probs_)
            risk_2 = ADD_Rel(a_2, probs=probs_)
        elif rm == "DaR_Rel":
            risk_1 = DaR_Rel(a_1, alpha=alpha, probs=probs_)
            risk_2 = DaR_Rel(a_2, alpha=alpha, probs=probs_)
        elif rm == "CDaR_Rel":
            risk_1 = CDaR_Rel(a_1, alpha=alpha, probs=probs_)
            risk_2 = CDaR_Rel(a_2, alpha=alpha, probs=probs_)
        elif rm == "EDaR_Rel":
            risk_1 = EDaR_Rel(a_1, alpha=alpha, probs=probs_, solver=solver)[0]
            risk_2 = EDaR_Rel(a_2, alpha=alpha, probs=probs_, solver=solver)[0]
        elif rm == "RLDaR_Rel":
            risk_1 = RLDaR_Rel(a_1, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
            risk_2 = RLDaR_Rel(a_2, alpha=alpha, kappa=kappa, probs=probs_, solver=solver)
        elif rm == "UCI_Rel":
            risk_1 = UCI_Rel(a_1, probs=probs_)
            risk_2 = UCI_Rel(a_2, probs=probs_)
        elif rm == "KT":
            risk_1 = Kurtosis(a_1, probs=probs_) * 0.5
            risk_2 = Kurtosis(a_2, probs=probs_) * 0.5
        elif rm == "SKT":
            risk_1 = SemiKurtosis(a_1, probs=probs_) * 0.5
            risk_2 = SemiKurtosis(a_2, probs=probs_) * 0.5
        elif rm == "EM":
            risk_1 = EvenMoment(a_1, p=p_em, probs=probs_) * 0.5
            risk_2 = EvenMoment(a_2, p=p_em, probs=probs_) * 0.5
        elif rm == "ESM":
            risk_1 = EvenSemiMoment(a_1, p=p_esm, probs=probs_) * 0.5
            risk_2 = EvenSemiMoment(a_2, p=p_esm, probs=probs_) * 0.5
        else:
            raise ValueError("rm must be a valid risk measure, got " + str(rm))

        RM_i = (risk_1 - risk_2) / (2 * d_i)
        RM.append(RM_i)

    RM = np.array(RM, ndmin=1)

    return RM


def Factors_Risk_Contribution(
    w: ArrayLike,
    returns: pd.DataFrame,
    factors: pd.DataFrame,
    cov: ArrayLike | None = None,
    B: pd.DataFrame | None = None,
    const: bool = False,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    kappa: float = 0.3,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
    feature_selection: str = "stepwise",
    stepwise: str = "Forward",
    criterion: str = "pvalue",
    threshold: float = 0.05,
    n_components: int | float = 0.95,
):
    r"""
    Calculate the risk contribution for each factor based on the selected risk measure.

    Parameters
    ----------
    w : array_like of shape (n_assets, 1)
        Portfolio weights vector, where n_assets is the number of assets.
    returns : array_like of shape (n_samples, n_assets)
        Returns matrix, where n_samples is the number of samples.
    factors : array_like of shape (n_samples, n_factors)
        Risk factors matrix, where n_factors is the number of factors.
    cov : array_like of shape (n_assets, n_assets), optional
        Covariance matrix of the returns matrix. If None, it is
        estimated from returns parameter. The default is None.
    B : DataFrame of shape (n_assets, n_factors), optional
        Loadings matrix, where n_assets is the number assets and n_factors is
        the number of risk factors (with an optional constant column). If not
        specified, it is estimated using the selected feature method. The
        default is None.
    const : bool, optional
        Indicate if the loadings matrix has a constant.
        The default is False.
    rm : str, optional
        Risk measure used in the denominator of the ratio. The default is
        'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root Kurtosis.
        - 'EM': Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root Semi Kurtosis.
        - 'ESM': Even Semi Moment of order 2 * p_esm.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'VaR': Value at Risk.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. I recommend only use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'VRG' VaR range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns. I recommend only use this function with MOSEK solver.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'DaR': Drawdown at Risk of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.
        - 'MDD_Rel': Maximum Drawdown of compounded cumulative returns (Calmar Ratio).
        - 'ADD_Rel': Average Drawdown of compounded cumulative returns.
        - 'CDaR_Rel': Conditional Drawdown at Risk of compounded cumulative returns.
        - 'EDaR_Rel': Entropic Drawdown at Risk of compounded cumulative returns.
        - 'RLDaR_Rel': Relativistic Drawdown at Risk of compounded cumulative returns. I recommend only use this function with MOSEK solver.
        - 'UCI_Rel': Ulcer Index of compounded cumulative returns.

    rf : float, optional
        Risk free rate. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, RLVaR, DaR, CDaR, EDaR, RLDaR and Tail Gini of losses.
        The default is 0.05.
    a_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float or None, optional
        Significance level of CVaR and Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : int or None, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1.
        The default is 0.3.
    kappa_g : float or None, optional
        Deformation parameter of RLVaR and RLDaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming. Used to calculate RLVaR and RLDaR.
        The default value is 'CLARABEL'.
    feature_selection : str, optional
        Indicate the method used to estimate the loadings matrix.
        The default is 'stepwise'. Supported values are 'stepwise' and 'PCR'.
    stepwise : str, optional
        Indicate the method used for stepwise regression.
        The default is 'Forward'. Supported values are 'Forward' and 'Backward'.
    criterion : str, optional
        The default is 'pvalue'. Possible values of the criterion used to select
        the best features are:

        - 'pvalue': select the features based on p-values.
        - 'AIC': select the features based on lowest Akaike Information Criterion.
        - 'SIC': select the features based on lowest Schwarz Information Criterion.
        - 'R2': select the features based on highest R Squared.
        - 'R2_A': select the features based on highest Adjusted R Squared.
    threshold : float, optional
        Is the maximum p-value for each variable that will be
        accepted in the model. The default is 0.05.
    n_components : int or float, optional
        If between 0 and 1, specifies the fraction of variance to retain. If
        greater than or equal to 1, it is converted to an integer number of
        components. Values greater than 0 are required.
        See `PCA <https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html>`_
        for more details. The default is 0.95.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : float
        Risk measure of the portfolio.

    """
    w_ = np.array(w, ndmin=2)
    if w_.shape[0] == 1 and w_.shape[1] > 1:
        w_ = w_.T
    if w_.shape[0] > 1 and w_.shape[1] > 1:
        raise ValueError("weights must have n_assets x 1 size")

    if isinstance(returns, (pd.DataFrame, pd.Series)) and isinstance(factors, (pd.DataFrame, pd.Series)):
        if returns.index.tolist() != factors.index.tolist():
            raise ValueError("returns and factors must have same dates.")
    else:
        raise TypeError("returns and factors be dataframes.")

    RM = Risk_Margin(
        w=w_,
        returns=returns,
        cov=cov,
        rm=rm,
        rf=rf,
        alpha=alpha,
        a_sim=a_sim,
        beta=beta,
        b_sim=b_sim,
        kappa=kappa,
        kappa_g=kappa_g,
        p_em=p_em,
        p_esm=p_esm,
        probs=probs,
        solver=solver,
    ).reshape(-1, 1)

    if B is None:
        B = pe.loadings_matrix(
            X=factors,
            Y=returns,
            feature_selection=feature_selection,
            stepwise=stepwise,
            criterion=criterion,
            threshold=threshold,
            n_components=n_components,
        )
        const = True
    elif not isinstance(B, pd.DataFrame):
        raise TypeError("B must be a DataFrame")

    if const is True or factors.shape[1] + 1 == B.shape[1]:
        B_ = B.iloc[:, 1:].to_numpy()
    else:
        B_ = B_.to_numpy()

    if feature_selection == "PCR":
        scaler = StandardScaler()
        scaler.fit(factors)
        factors_std = scaler.transform(factors)
        if n_components > 0 and n_components < 1:
            pca = PCA(n_components=n_components)
        elif n_components >= 1:
            pca = PCA(n_components=int(n_components))
        pca.fit(factors_std)
        V_p = pca.components_.T
        std = np.array(np.std(factors, axis=0, ddof=1), ndmin=2)
        B0 = (pinv(V_p) @ (B_.T * std.T)).T

    B1 = pinv(B0.T)
    B2 = pinv(null_space(B0.T).T)
    B3 = pinv(B2.T)

    RC_F = (B0.T @ w_) * (B1.T @ RM)
    RC_OF = np.array(((B2.T @ w_) * (B3.T @ RM)).sum(), ndmin=2)
    RC_F = np.vstack([RC_F, RC_OF]).ravel()

    return RC_F


###############################################################################
# Performance Attribution
###############################################################################


def BrinsonAttribution(
    prices: pd.DataFrame,
    w: pd.DataFrame | pd.Series,
    wb: pd.DataFrame | pd.Series,
    start: str,
    end: str,
    asset_classes: pd.DataFrame,
    classes_col: str | int,
    method: str = "nearest",
):
    r"""
    Creates a DataFrame with the Brinson Performance Attribution per class and
    aggregate based on :cite:`f-Brinson1985`.

    Parameters
    ----------
    prices : DataFrame of shape (n_samples, n_assets)
        Assets prices DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    w : DataFrame or Series
        Portfolio weights.
    wb : DataFrame or Series
        Benchmark portfolio weights.
    start : str or datetime-like
        Start date, usually in 'YYYY-MM-DD' format.
    end : str or datetime-like
        End date, usually in 'YYYY-MM-DD' format.
    asset_classes : DataFrame of shape (n_assets, n_cols)
        Asset's classes DataFrame, where n_assets is the number of assets and
        n_cols is the number of columns of the DataFrame where the first column
        is the asset list and the next columns are the different asset's
        classes sets. This parameter must be a pandas DataFrame.
    classes_col : str or int
        If value is str, it is the column name of the set of classes from
        asset_classes dataframe. If value is int, it is the column number of
        the set of classes from asset_classes DataFrame.
    method : str or None, optional
        Matching method used to locate the start and end dates when an exact
        match is unavailable. The default is 'nearest'; None requires an exact
        match.
        See `get_indexer <https://pandas.pydata.org/docs/reference/api/pandas.Index.get_indexer.html#pandas.Index.get_indexer>`__ for more details.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    BrinAttr : DataFrame
        A DataFrame with the Brinson Performance Attribution per class and aggregate.

    (start_, end_) : tuple
        Start and end dates calculated using get_indexer method in string format.

    """

    if not isinstance(prices, pd.DataFrame):
        raise ValueError("prices must be a DataFrame")

    if not isinstance(w, pd.DataFrame):
        if isinstance(w, pd.Series):
            wp_ = w.to_frame()
        else:
            raise TypeError("w must be a column DataFrame or Series")
    else:
        if w.shape[0] == 1:
            wp_ = w.T.copy()
        elif w.shape[1] == 1:
            wp_ = w.copy()
        else:
            raise TypeError("w must be a column DataFrame or Series")

    if not isinstance(wb, pd.DataFrame):
        if isinstance(wb, pd.Series):
            wb_ = wb.to_frame()
        else:
            raise TypeError("w must be a column DataFrame or Series")
    else:
        if wb.shape[0] == 1:
            wb_ = wb.T.copy()
        elif wb.shape[1] == 1:
            wb_ = wb.copy()
        else:
            raise TypeError("w must be a column DataFrame or Series")

    if not isinstance(asset_classes, pd.DataFrame):
        raise TypeError("asset_classes must be a DataFrame")
    else:
        if asset_classes.shape[1] < 2:
            raise ValueError("asset_classes must have at least two columns")
        classes = asset_classes.columns.tolist()
        if isinstance(classes_col, str) and classes_col in classes:
            col = classes_col
        elif isinstance(classes_col, int) and classes[classes_col] in classes:
            col = classes[classes_col]
        else:
            raise ValueError(
                "classes_col must be a valid column or column position of asset_classes"
            )

    prices_ = prices.copy()
    prices_.index = prices_.index.tz_localize(None)

    start_ = prices_.index.get_indexer([pd.Timestamp(start)], method=method)
    end_ = prices_.index.get_indexer([pd.Timestamp(end)], method=method)

    p1 = prices_.iloc[start_].to_numpy().reshape(-1, 1)
    p2 = prices_.iloc[end_].to_numpy().reshape(-1, 1)
    p3 = p2 / p1 - 1

    wp_ = wp_.to_numpy().reshape(-1, 1)
    wb_ = wb_.to_numpy().reshape(-1, 1)

    # Rp = (p3.T @ wp_).item()
    Rb = (p3.T @ wb_).item()

    classes = asset_classes[col].tolist()
    unique_classes = list(set(classes))
    unique_classes.sort()

    labels = [
        "Asset Allocation",
        "Security Selection",
        "Interaction",
        "Total Excess Return",
    ]
    BrinAttr = pd.DataFrame([], index=labels)

    for i in unique_classes:
        sets_i = []
        for j in classes:
            sets_i.append(i == j)
        sets_i = np.array(sets_i, dtype=int).reshape(-1, 1)

        wb_i = (sets_i.T @ wb_).item()
        wp_i = (sets_i.T @ wp_).item()

        Rb_i = (np.multiply(p3, sets_i).T @ wb_).item() / wb_i
        Rp_i = (np.multiply(p3, sets_i).T @ wp_).item() / wp_i

        AAE_i = (wp_i - wb_i) * (Rb_i - Rb)
        SSE_i = wb_i * (Rp_i - Rb_i)
        IE_i = (wp_i - wb_i) * (Rp_i - Rb_i)
        TER_i = AAE_i + SSE_i + IE_i

        BrinAttr_i = pd.DataFrame(
            [AAE_i, SSE_i, IE_i, TER_i], index=labels, columns=[i]
        )

        BrinAttr = pd.concat([BrinAttr, BrinAttr_i], axis=1)

    total = BrinAttr.sum(axis=1).to_frame()
    total.columns = ["Total"]

    BrinAttr = pd.concat([BrinAttr, total], axis=1)

    start_ = prices_.index.tolist()[start_.item()].strftime("%Y-%m-%d")
    end_ = prices_.index.tolist()[end_.item()].strftime("%Y-%m-%d")

    return BrinAttr, (start_, end_)


###############################################################################
# Prior vs Posterior Indicators
###############################################################################


def indicators_prior_posterior(
    X,
    prior: ArrayLike | None = None,
    posterior: ArrayLike | None = None,
    alpha: float | list = 0.05,
    kappa: float = 0.30,
    solver: str = "CLARABEL",
    ):
    r"""
    Calculate the indicators for the prior and posterior distributions that can be directly 
    modified using the Entropy Pooling approach.

    Parameters
    ----------
    X : array_like
        Returns series, must have Tx1 size.
    prior : array_like, optional
        Prior probability of each scenario, must have Tx1 size.
    posterior : array_like, optional
        Posterior probability of each scenario, must have Tx1 size.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR and RLVaR. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLVaR for losses, must be between 0 and 1.
        The default is 0.3.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming.
        Used to calculate RLVaR. The default value is 'CLARABEL'.

    Raises
    ------
    ValueError
        When the value cannot be calculated.

    Returns
    -------
    value : DataFrame
        DataFrame with indicators of the prior and posterior distributions.

    """

    a = np.array(X, ndmin=2)
    if a.shape[0] == 1 and a.shape[1] > 1:
        a = a.T
    if a.shape[0] > 1 and a.shape[1] > 1:
        raise ValueError("returns must have Tx1 size")
    if not np.all(np.isfinite(a)):
        raise ValueError("returns must not contain NaN or infinite values")

    T, N = a.shape
    if prior is not None:
        prior_ = np.array(prior, ndmin=2)
        if prior_.shape[0] == 1 and prior_.shape[1] > 1:
            prior_ = prior_.T
        if prior_.shape[0] > 1 and prior_.shape[1] > 1:
            raise ValueError("prior must have Tx1 size")
        if np.sum(prior_) <= 0.9999:
            raise ValueError("prior must sum one")
        if not np.all(np.isfinite(prior_)):
            raise ValueError("prior must not contain NaN or infinite values")

    if posterior is not None:
        posterior_ = np.array(posterior, ndmin=2)
        if posterior_.shape[0] == 1 and posterior_.shape[1] > 1:
            posterior_ = posterior_.T
        if posterior_.shape[0] > 1 and posterior_.shape[1] > 1:
            raise ValueError("posterior must have Tx1 size")
        if np.sum(posterior_) <= 0.9999:
            raise ValueError("posterior must sum one")
        if not np.all(np.isfinite(posterior_)):
            raise ValueError("posterior must not contain NaN or infinite values")

    if isinstance(alpha, list):
        if len(alpha) == 4:
            alphas = [i for i in alpha]
        else:
            raise ValueError("when alpha is a list, must have 4 elements")
    else:
        alphas = [alpha]*4

    rowLabels = [
        "Mean Return",
        "Standard Deviation",
        "Skewness",
        "Kurtosis",
        "Value at Risk (VaR)" + " $\\alpha=$" + "{0:.2%}".format(alphas[0]),
        "Conditional VaR (CVaR)" + " $\\alpha=$" + "{0:.2%}".format(alphas[1]),
        "Entropic VaR (EVaR)" + " $\\alpha=$" + "{0:.2%}".format(alphas[2]),
        "Relativistic VaR (RLVaR)"+ " $\\alpha=$" + "{0:.2%}".format(alphas[3]) + ", $\\kappa=$" + "{0:.2}".format(kappa),
    ]

    if prior is None:
        indicators_prior = [np.average(a, axis=0).item()]
    else:
        indicators_prior = [np.average(a, axis=0, weights=prior).item()]

    if posterior is None:
        indicators_posterior = [np.average(a, axis=0).item()]
    else:
        indicators_posterior = [np.average(a, axis=0, weights=posterior).item()]

    indicators = ['Mean', 'MV', 'Skew', 'Kurt', 'VaR', 'CVaR', 'EVaR', 'RLVaR']

    for i in indicators:
        if i not in ['Skew', 'Kurt', 'Mean']:
            indicators_prior += [
                Sharpe_Risk(
                    returns=a,
                    w=np.ones((1,1)),
                    rm=i,
                    alpha=alpha,
                    kappa=kappa,
                    probs=prior,
                    solver=solver,
                    )
                ]
            indicators_posterior += [
                Sharpe_Risk(
                    returns=a,
                    w=np.ones((1,1)),
                    rm=i,
                    alpha=alpha,
                    kappa=kappa,
                    probs=posterior,
                    solver=solver,
                    )
                ]
        elif i == 'Skew':
            mean_prior, std_prior = indicators_prior[0], indicators_prior[1]
            mean_posterior, std_posterior = indicators_posterior[0], indicators_posterior[1]
            if prior is None:
                indicators_prior += [st.skew(a).item()]
            else:
                indicators_prior += [np.average((a - mean_prior)**3, axis=0, weights=prior).item()/std_prior**3]

            if posterior is None:
                indicators_posterior += [st.skew(a).item()]
            else:
                indicators_posterior += [np.average((a - mean_posterior)**3, axis=0, weights=posterior).item()/std_posterior**3]
        elif i == 'Kurt':
            mean_prior, std_prior = indicators_prior[0], indicators_prior[1]
            mean_posterior, std_posterior = indicators_posterior[0], indicators_posterior[1]
            if prior is None:
                indicators_prior += [st.kurtosis(a).item()]
            else:
                indicators_prior += [np.average((a - mean_prior)**4, axis=0, weights=prior).item()/std_prior**4 - 3]

            if posterior is None:
                indicators_posterior += [st.kurtosis(a).item()]
            else:
                indicators_posterior += [np.average((a - mean_posterior)**4, axis=0, weights=posterior).item()/std_posterior**4 - 3]

    data = pd.DataFrame({"A": rowLabels, "B": indicators_prior, "C": indicators_posterior})

    return data