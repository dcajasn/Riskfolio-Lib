# Copyright (c) 2020-2026, Dany Cajas
# All rights reserved.
# This work is licensed under BSD 3-Clause "New" or "Revised" License.
# License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt


import numpy as np
import pandas as pd
import cvxpy as cp
import statsmodels.api as sm
import scipy.stats as st
import sklearn.covariance as skcov
import arch.bootstrap as bs

from sklearn.decomposition import PCA
from scipy.linalg import inv
from itertools import product

import riskfolio.src.AuxFunctions as af
import riskfolio.src.DBHT as db
import riskfolio.src.GerberStatistic as gs
import riskfolio.external.cppfunctions as cf

ArrayLike = np.ndarray | pd.DataFrame | pd.Series

__all__ = [
    "mean_vector",
    "covar_matrix",
    "cokurt_matrix",
    "forward_regression",
    "backward_regression",
    "PCR",
    "loadings_matrix",
    "risk_factors",
    "black_litterman",
    "augmented_black_litterman",
    "black_litterman_bayesian",
    "entropy_pooling",
    "bootstrapping",
    "normal_simulation",
]


def mean_vector(
    X: pd.DataFrame,
    method: str = "hist",
    d: float = 0.94,
    target: str = "b1",
):
    r"""
    Calculate the expected returns vector using the selected method.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    method : str, optional
        The method used to estimate the expected returns.
        The default value is 'hist'. Possible values are:

        - 'hist': use historical estimator.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'JS': James-Stein estimator. For more information see :cite:`b-Meucci2005` and :cite:`b-Feng2016`.
        - 'BS': Bayes-Stein estimator. For more information see :cite:`b-Jorion1986`.
        - 'BOP': BOP estimator. For more information see :cite:`b-Bodnar2019`.
    d : float, optional
        The smoothing factor of ewma methods.
        The default is 0.94.
    target : str, optional
        The target mean vector. The default value is 'b1'.
        Possible values are:

        - 'b1': grand mean.
        - 'b2': volatility weighted grand mean.
        - 'b3': mean square error of sample mean.

    Returns
    -------
    mu : ndarray
        The estimation of expected returns.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    assets = X.columns.tolist()

    if method == "hist":
        mu = np.array(X.mean(), ndmin=2)
    elif method == "ewma1":
        mu = np.array(X.ewm(alpha=1 - d).mean().iloc[-1, :], ndmin=2)
    elif method == "ewma2":
        mu = np.array(X.ewm(alpha=1 - d, adjust=False).mean().iloc[-1, :], ndmin=2)
    elif method in ["JS", "BS", "BOP"]:
        if target not in ("b1", "b2", "b3"):
            raise ValueError(
                f"Invalid target '{target}'. Possible values are 'b1', 'b2', 'b3'."
            )

        T, n = np.array(X, ndmin=2).shape
        ones = np.ones((n, 1))
        mu = np.array(X.mean(), ndmin=2).reshape(-1, 1)
        Sigma = np.array(np.cov(X, rowvar=False), ndmin=2)
        Sigma_inv = np.linalg.inv(Sigma)
        eigvals = np.linalg.eigvalsh(Sigma)

        # Calculate target vector
        if target == "b1":
            b = ones.T @ mu / n * ones
        elif target == "b2":
            b = ones.T @ Sigma_inv @ mu / (ones.T @ Sigma_inv @ ones) * ones
        else:
            b = np.trace(Sigma) / T * ones

        # Calculate Estimators
        if method == "JS":
            denom = float(np.squeeze((mu - b).T @ (mu - b)))
            if denom == 0:
                alpha_1 = 0.0
            else:
                alpha_1 = np.maximum(
                    0,
                    np.minimum(
                        1,
                        (
                            1
                            / T
                            * (n * np.mean(eigvals) - 2 * np.max(eigvals))
                            / denom
                        ),
                    ),
                )
            mu = (1 - alpha_1) * mu + alpha_1 * b
        elif method == "BS":
            alpha_1 = np.maximum(
                0,
                np.minimum(
                    1, (n + 2) / ((n + 2) + T * (mu - b).T @ Sigma_inv @ (mu - b))
                ),
            )
            mu = (1 - alpha_1) * mu + alpha_1 * b
        elif method == "BOP":
            mu_s_mu = float(np.squeeze(mu.T @ Sigma_inv @ mu))
            b_s_b = float(np.squeeze(b.T @ Sigma_inv @ b))
            mu_s_b = float(np.squeeze(mu.T @ Sigma_inv @ b))
            denom = mu_s_mu * b_s_b - mu_s_b**2
            if n == 1 or b_s_b == 0 or denom <= 1e-12 * abs(mu_s_mu * b_s_b):
                alpha_1 = 1.0
                beta_1 = 0.0
            else:
                alpha_1 = ((mu_s_mu - n / (T - n)) * b_s_b - mu_s_b**2) / denom
                beta_1 = (1 - alpha_1) * mu_s_b / b_s_b
            mu = alpha_1 * mu + beta_1 * b
        mu = mu.T
    else:
        raise ValueError(
            f"Invalid method '{method}'. Possible values are "
            "'hist', 'ewma1', 'ewma2', 'JS', 'BS', 'BOP'."
        )

    mu = pd.DataFrame(np.array(mu, ndmin=2), columns=assets)

    return mu


def covar_matrix(
    X: pd.DataFrame,
    method: str = "hist",
    d: float = 0.94,
    alpha: float = 0.1,
    bWidth: float = 0.01,
    detone: bool = False,
    mkt_comp: int = 1,
    threshold: float = 0.5,
):
    r"""
    Calculate the covariance matrix using the selected method.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    method : str, optional
        The method used to estimate the covariance matrix:
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'semi': use semi lower covariance matrix.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ledoit': use the Ledoit and Wolf Shrinkage method.
        - 'oas': use the Oracle Approximation Shrinkage method.
        - 'shrunk': use the basic Shrunk Covariance method.
        - 'gl': use the basic Graphical Lasso Covariance method.
        - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`b-jLogo`.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`b-Gerber2021`.
        - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`b-Gerber2021`.
    d : float, optional
        The smoothing factor of ewma methods. The default is 0.94.
    alpha : float, optional
        The shrinkage factor of the 'shrunk' and 'shrink' methods. The default is 0.1.
    bWidth : float, optional
        The bandwidth of the kernel for 'fixed', 'spectral' and 'shrink' methods.
    detone : bool, optional
        If remove the first mkt_comp of correlation matrix for 'fixed', 'spectral'
        and 'shrink' methods. The detone correlation matrix is singular, so it
        cannot be inverted.
    mkt_comp : int, optional
        Number of first components that will be removed using the detone method.
    threshold : float, optional
        Threshold for 'gerber1' and 'gerber2' methods is between 0 and 1.

    Returns
    -------
    cov : ndarray
        The estimation of covariance matrix.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    assets = X.columns.tolist()

    if method == "hist":
        cov = np.cov(X, rowvar=False)
    elif method == "semi":
        T, N = X.shape
        mu = X.mean().to_numpy().reshape(1, -1)
        a = X - np.repeat(mu, T, axis=0)
        a = np.minimum(a, np.zeros_like(a))
        cov = 1 / (T - 1) * a.T @ a
    elif method == "ewma1":
        cov = X.ewm(alpha=1 - d).cov()
        item = cov.iloc[-1, :].name[0]
        cov = cov.loc[(item, slice(None)), :]
    elif method == "ewma2":
        cov = X.ewm(alpha=1 - d, adjust=False).cov()
        item = cov.iloc[-1, :].name[0]
        cov = cov.loc[(item, slice(None)), :]
    elif method == "ledoit":
        lw = skcov.LedoitWolf()
        lw.fit(X)
        cov = lw.covariance_
    elif method == "oas":
        oas = skcov.OAS()
        oas.fit(X)
        cov = oas.covariance_
    elif method == "shrunk":
        sc = skcov.ShrunkCovariance(shrinkage=alpha)
        sc.fit(X)
        cov = sc.covariance_
    elif method == "gl":
        gl = skcov.GraphicalLassoCV()
        gl.fit(X)
        cov = gl.covariance_
    elif method == "jlogo":
        S = np.cov(X, rowvar=False)
        R = np.corrcoef(X, rowvar=False)
        D = np.sqrt(np.clip((1 - R) / 2, a_min=0.0, a_max=1.0))
        _, _, separators, cliques, _ = db.PMFG_T2s(1 - D**2, nargout=4)
        cov = db.j_LoGo(S, separators, cliques)
        cov = np.linalg.inv(cov)
    elif method in ["fixed", "spectral", "shrink"]:
        cov = np.cov(X, rowvar=False)
        T, N = X.shape
        q = T / N
        cov = af.denoiseCov(
            cov,
            q,
            kind=method,
            bWidth=bWidth,
            detone=detone,
            mkt_comp=int(mkt_comp),
            alpha=alpha,
        )
    elif method == "gerber1":
        cov = gs.gerber_cov_stat1(X, threshold=threshold)
    elif method == "gerber2":
        cov = gs.gerber_cov_stat2(X, threshold=threshold)

    cov = pd.DataFrame(np.array(cov, ndmin=2), columns=assets, index=assets)

    return cov


def cokurt_matrix(
    X: pd.DataFrame,
    method: str = "hist",
    alpha: float = 0.1,
    bWidth: float = 0.01,
    detone: bool = False,
    mkt_comp: int = 1,
):
    r"""
    Calculate the cokurtosis square matrix using the selected method.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    method : str, optional
        The method used to estimate the cokurtosis square matrix:
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'semi': use semi lower cokurtosis square matrix.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
    alpha : float, optional
        The shrinkage factor of the 'shrink' method. The default is 0.1.
    bWidth : float, optional
        The bandwidth of the kernel for 'fixed', 'spectral' and 'shrink' methods.
    detone : bool, optional
        If remove the first mkt_comp of correlation matrix for 'fixed', 'spectral'
        and 'shrink' methods. The detone correlation matrix is singular, so it
        cannot be inverted.
    mkt_comp : int, optional
        Number of first components that will be removed using the detone method.

    Returns
    -------
    kurt : ndarray
        The estimation of cokurtosis square matrix.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    assets = X.columns.tolist()
    cols = list(product(assets, assets))
    cols = [str(y) + " - " + str(x) for x, y in cols]

    if method == "hist":
        kurt = cf.cokurtosis_matrix(X)
    if method == "semi":
        kurt = cf.semi_cokurtosis_matrix(X)
    elif method in ["fixed", "spectral", "shrink"]:
        kurt = cf.cokurtosis_matrix(X)
        T, N = X.shape
        q = T / N
        kurt = af.denoiseCov(
            kurt,
            q,
            kind=method,
            bWidth=bWidth,
            detone=detone,
            mkt_comp=mkt_comp,
            alpha=alpha,
        )

    kurt = pd.DataFrame(np.array(kurt, ndmin=2), columns=cols, index=cols)

    return kurt


def forward_regression(
    X: pd.DataFrame,
    y: pd.DataFrame | pd.Series,
    criterion: str = "pvalue",
    threshold: float = 0.05,
    verbose: bool = False,
):
    r"""
    Select the variables that estimate the best model using stepwise
    forward regression. In case none of the variables has a p-value lower
    than threshold, the algorithm will select the variable with lowest p-value.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_factors)
        Risk factors returns matrix, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    y : DataFrame or Series of shape (n_samples, 1)
        Asset returns column DataFrame or Series, where n_samples is the number
        of samples.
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
    verbose : bool, optional
        Enable verbose output. The default is False.

    Returns
    -------
    value : list
        A list of the variables that produce the best model.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(y, (pd.Series, pd.DataFrame)):
        raise TypeError("y must be a Series or a column DataFrame")

    if isinstance(y, pd.DataFrame):
        if y.shape[0] > 1 and y.shape[1] > 1:
            raise TypeError("y must be a column DataFrame")

    included = []
    aic = 1e10
    sic = 1e10
    r2 = -1e10
    r2_a = -1e10
    pvalues = None

    if criterion == "pvalue":
        value = 0
        while value <= threshold:
            excluded = list(set(X.columns) - set(included))
            best_pvalue = 999999
            new_feature = None
            for i in excluded:
                factors = included + [i]
                X1 = X[factors]
                X1 = sm.add_constant(X1)
                results = sm.OLS(y, X1).fit()
                new_pvalues = results.pvalues
                new_pvalues = new_pvalues[new_pvalues.index != "const"]
                cond_1 = new_pvalues.max()
                if best_pvalue > new_pvalues[i] and cond_1 <= threshold:
                    best_pvalue = results.pvalues[i]
                    new_feature = i
                    pvalues = new_pvalues.copy()

            if pvalues is not None:
                value = pvalues[pvalues.index != "const"].max()

            if new_feature is None:
                break
            else:
                included.append(new_feature)

            if verbose:
                print("Add {} with p-value {:.6}".format(new_feature, best_pvalue))

        # This part is how to deal when there isn't an asset with pvalue lower than threshold
        if len(included) == 0:
            excluded = list(set(X.columns) - set(included))
            best_pvalue = 999999
            new_feature = None
            for i in excluded:
                factors = included + [i]
                X1 = X[factors]
                X1 = sm.add_constant(X1)
                results = sm.OLS(y, X1).fit()
                new_pvalues = results.pvalues
                new_pvalues = new_pvalues[new_pvalues.index != "const"]
                if best_pvalue > new_pvalues[i]:
                    best_pvalue = results.pvalues[i]
                    new_feature = i
                    pvalues = new_pvalues.copy()

            value = pvalues[pvalues.index != "const"].max()

            included.append(new_feature)

            if verbose:
                print(
                    "Add {} with p-value {:.6}".format(pvalues.idxmax(), pvalues.max())
                )
    else:
        excluded = X.columns.tolist()
        flag = False
        n = len(excluded)

        for j in range(n):
            value = {}
            n_ini = len(excluded)
            for i in excluded:
                factors = included.copy()
                factors.append(i)
                X1 = X[factors]
                X1 = sm.add_constant(X1)
                results = sm.OLS(y, X1).fit()

                if criterion == "AIC":
                    value[i] = results.aic
                elif criterion == "SIC":
                    value[i] = results.bic
                elif criterion == "R2":
                    value[i] = results.rsquared
                elif criterion == "R2_A":
                    value[i] = results.rsquared_adj

            value = pd.Series(value)

            if criterion in ["AIC", "SIC"]:
                key = value.idxmin()
                value = value.min()
            if criterion in ["R2", "R2_A"]:
                key = value.idxmax()
                value = value.max()

            if criterion == "AIC":
                if value < aic:
                    excluded.remove(key)
                    included.append(key)
                    aic = value
                    flag = True
            elif criterion == "SIC":
                if value < sic:
                    excluded.remove(key)
                    included.append(key)
                    sic = value
                    flag = True
            elif criterion == "R2":
                if value > r2:
                    excluded.remove(key)
                    included.append(key)
                    r2 = value
                    flag = True
            elif criterion == "R2_A":
                if value > r2_a:
                    excluded.remove(key)
                    included.append(key)
                    r2_a = value
                    flag = True

            if n_ini == len(excluded):
                break

            if flag and verbose:
                print("Add {} with {} {:.6}".format(key, criterion, value))

            flag = False

    return included


def backward_regression(
    X: pd.DataFrame,
    y: pd.DataFrame | pd.Series,
    criterion: str = "pvalue",
    threshold: float = 0.05,
    verbose: bool = False,
):
    r"""
    Select the variables that estimate the best model using stepwise
    backward regression. In case none of the variables has a p-value lower
    than threshold, the algorithm will select the variable with lowest p-value.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_factors)
        Risk factors returns matrix, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    y : DataFrame or Series of shape (n_samples, 1)
        Asset returns column DataFrame or Series, where n_samples is the number
        of samples.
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
    verbose : bool, optional
        Enable verbose output. The default is False.

    Returns
    -------
    value : list
        A list of the variables that produce the best model.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(y, (pd.Series, pd.DataFrame)):
        raise TypeError("y must be a Series or a column DataFrame")

    if isinstance(y, pd.DataFrame):
        if y.shape[0] > 1 and y.shape[1] > 1:
            raise TypeError("y must be a column DataFrame")

    X1 = sm.add_constant(X)
    results = sm.OLS(y, X1).fit()
    pvalues = results.pvalues
    aic = results.aic
    sic = results.bic
    r2 = results.rsquared
    r2_a = results.rsquared_adj

    included = pvalues.index.tolist()

    if criterion == "pvalue":
        excluded = ["const"]
        while pvalues[pvalues.index != "const"].max() > threshold:
            factors = pvalues[~pvalues.index.isin(excluded)].index.tolist()
            X1 = X[factors]
            X1 = sm.add_constant(X1)
            results = sm.OLS(y, X1).fit()
            pvalues = results.pvalues
            pvalues = pvalues[pvalues.index != "const"]
            if pvalues.shape[0] == 0:
                break
            excluded = ["const", pvalues.idxmax()]
            if verbose and pvalues.max() > threshold:
                print(
                    "Drop {} with p-value {:.6}".format(pvalues.idxmax(), pvalues.max())
                )

        included = pvalues[pvalues.index != "const"].index.tolist()

        # This part is how to deal when there isn't an asset with pvalue lower than threshold
        if len(included) == 0:
            excluded = list(set(X.columns) - set(included))
            best_pvalue = 999999
            new_feature = None
            for i in excluded:
                factors = included + [i]
                X1 = X[factors]
                X1 = sm.add_constant(X1)
                results = sm.OLS(y, X1).fit()
                new_pvalues = results.pvalues
                new_pvalues = results.pvalues
                new_pvalues = new_pvalues[new_pvalues.index != "const"]
                if best_pvalue > new_pvalues[i]:
                    best_pvalue = results.pvalues[i]
                    new_feature = i
                    pvalues = new_pvalues.copy()

            value = pvalues[pvalues.index != "const"].max()

            included.append(new_feature)

            if verbose:
                print(
                    "Add {} with p-value {:.6}".format(pvalues.idxmax(), pvalues.max())
                )

    else:
        included.remove("const")
        flag = False
        n = len(included)

        for j in range(n):
            value = {}
            n_ini = len(included)
            for i in included:
                factors = included.copy()
                factors.remove(i)
                X1 = X[factors]
                X1 = sm.add_constant(X1)
                results = sm.OLS(y, X1).fit()

                if criterion == "AIC":
                    value[i] = results.aic
                elif criterion == "SIC":
                    value[i] = results.bic
                elif criterion == "R2":
                    value[i] = results.rsquared
                elif criterion == "R2_A":
                    value[i] = results.rsquared_adj

            value = pd.Series(value)

            if criterion in ["AIC", "SIC"]:
                key = value.idxmin()
                value = value.min()
            if criterion in ["R2", "R2_A"]:
                key = value.idxmax()
                value = value.max()

            if criterion == "AIC":
                if value < aic:
                    included.remove(key)
                    aic = value
                    flag = True
            elif criterion == "SIC":
                if value < sic:
                    included.remove(key)
                    sic = value
                    flag = True
            elif criterion == "R2":
                if value > r2:
                    included.remove(key)
                    r2 = value
                    flag = True
            elif criterion == "R2_A":
                if value > r2_a:
                    included.remove(key)
                    r2_a = value
                    flag = True

            if n_ini == len(included):
                break

            if flag and verbose:
                print("Drop {} with {} {:.6}".format(key, criterion, value))

            flag = False

    return included


def PCR(
    X: pd.DataFrame,
    y: pd.DataFrame | pd.Series,
    n_components: int | float = 0.95,
):
    r"""
    Estimate the coefficients using Principal Components Regression (PCR).

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_factors)
        Risk factors returns matrix, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    y : DataFrame or Series of shape (n_samples, 1)
        Asset returns, where n_samples is the number of samples.
    n_components : int or float, optional
        If between 0 and 1, specifies the fraction of variance to retain. If
        greater than or equal to 1, it is converted to an integer number of
        components. Values greater than 0 are required.
        See `PCA <https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html>`_
        for more details. The default is 0.95.

    Returns
    -------
    value : ndarray
        An array with the coefficients of the model calculated using PCR.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(y, (pd.Series, pd.DataFrame)):
        raise TypeError("y must be a Series or a column DataFrame")

    if isinstance(y, pd.DataFrame):
        if y.shape[0] > 1 and y.shape[1] > 1:
            raise TypeError("y must be a column DataFrame")

    mean = np.array(np.mean(X, axis=0), ndmin=2)
    std = np.array(np.std(X, axis=0, ddof=1), ndmin=2)

    X_std = (np.array(X, ndmin=2) - mean) / std

    if n_components > 0 and n_components < 1:
        pca = PCA(n_components=n_components)
    elif n_components >= 1:
        pca = PCA(n_components=int(n_components))

    pca.fit(X_std)
    Z_p = pca.transform(X_std)
    V_p = pca.components_.T

    results = sm.OLS(y, sm.add_constant(Z_p)).fit()
    beta_pc = results.params[1:]
    beta_pc = np.array(beta_pc, ndmin=2)

    beta = V_p @ beta_pc.T / std.T

    beta_0 = np.array(y.mean(), ndmin=2) - np.sum(beta * mean.T)

    beta = np.insert(beta, 0, beta_0)
    beta = np.array(beta, ndmin=2)

    return beta


def loadings_matrix(
    X: pd.DataFrame,
    Y: pd.DataFrame,
    feature_selection: str = "stepwise",
    stepwise: str = "Forward",
    criterion: str = "pvalue",
    threshold: float = 0.05,
    n_components: int | float = 0.95,
    verbose: bool = False,
):
    r"""
    Estimate the loadings matrix using stepwise regression.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_factors)
        Risk factors returns matrix, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    Y : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    feature_selection : str, optional
        Indicate the method used to estimate the loadings matrix.
        The default is 'stepwise'.  Possible values are:

        - 'stepwise': use stepwise regression to select the best factors and estimate coefficients.
        - 'PCR': use principal components regression to estimate coefficients.
    stepwise : str, optional
        Indicate the method used for stepwise regression.
        The default is 'Forward'.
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
    verbose : bool, optional
        Enable verbose output. The default is False.

    Returns
    -------
    loadings : DataFrame
        Loadings matrix.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(Y, pd.DataFrame):
        raise TypeError("Y must be a DataFrame")

    rows = Y.columns.tolist()
    cols = X.columns.tolist()
    cols.insert(0, "const")
    loadings = np.zeros((len(rows), len(cols)))
    loadings = pd.DataFrame(loadings, index=rows, columns=cols)

    for i in rows:
        if feature_selection == "stepwise":
            if stepwise == "Forward":
                included = forward_regression(
                    X, Y[i], criterion=criterion, threshold=threshold, verbose=verbose
                )
            elif stepwise == "Backward":
                included = backward_regression(
                    X, Y[i], criterion=criterion, threshold=threshold, verbose=verbose
                )
            else:
                raise ValueError("Choose and adequate stepwise method")
            results = sm.OLS(Y[i], sm.add_constant(X[included])).fit()
            params = results.params
            loadings.loc[i, params.index.tolist()] = params.T
        elif feature_selection == "PCR":
            beta = PCR(X, Y[i], n_components=n_components)
            beta = pd.Series(np.ravel(beta), index=cols)
            loadings.loc[i, cols] = beta.T

    return loadings


def risk_factors(
    X: pd.DataFrame,
    Y: pd.DataFrame,
    B: pd.DataFrame | None = None,
    const: bool = True,
    method_mu: str = "hist",
    method_cov: str = "hist",
    method_kurt: str = "hist",
    feature_selection: str = "stepwise",
    stepwise: str = "Forward",
    criterion: str = "pvalue",
    threshold: float = 0.05,
    n_components: int | float = 0.95,
    higher_comoments: bool = False,
    dict_mu: dict = {},
    dict_cov: dict = {},
    dict_kurt: dict = {},
):
    r"""
    Estimate the expected returns vector, covariance matrix, coskewness tensor and
    cokurtosis square matrix based on risk factors models :cite:`b-Ross`
    :cite:`b-Fan` :cite:`b-Boudt2015`.

    .. math::
        \begin{aligned}
        R & = \alpha + B F + \epsilon \\
        \mu_{f} & = \alpha + B \mu_{F} \\
        \Sigma_{f} & = B \Sigma_{F} B^{\prime} + \Sigma_{\epsilon} \\
        \Phi_{f} & = B \Phi_{F} \left ( B^{\prime} \otimes B^{\prime} \right )+ \Phi_{\epsilon} \\
        \Psi_{f} & = \left ( B \otimes B \right ) \Psi_{F} \left ( B^{\prime} \otimes B^{\prime} \right ) + \Psi_{\epsilon} \\
        \end{aligned}


    where:

    :math:`R` is the series returns.

    :math:`\alpha` is the intercept.

    :math:`B` is the loadings matrix.

    :math:`\mu_{F}` is the expected returns vector of the risk factors.

    :math:`\Sigma_{F}` is the covariance matrix of the risk factors.

    :math:`\Phi_{F}` is the coskewness tensor of the risk factors.

    :math:`\Psi_{F}` is the cokurtosis square matrix of the risk factors.

    :math:`\Sigma_{\epsilon}` is the covariance matrix of error terms.

    :math:`\Phi_{\epsilon}` is the coskewness tensor of error terms.

    :math:`\Psi_{\epsilon}` is the cokurtosis square matrix of error terms.

    :math:`\mu_{f}` is the expected returns vector obtained with the
    risk factor model.

    :math:`\Sigma_{f}` is the covariance matrix obtained with the risk
    factor model.

    :math:`\Phi_{f}` is the coskewness tensor obtained with the risk
    factor model.

    :math:`\Psi_{f}` is the cokurtosis square matrix obtained with the risk
    factor model.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_factors)
        Risk factors returns matrix, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    Y : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    B : DataFrame of shape (n_assets, n_factors), optional
        Loadings matrix, where n_assets is the number assets and n_factors is
        the number of risk factors. If not specified, it is estimated using
        stepwise regression. The default is None.
    const : bool, optional
        Indicate if the loadings matrix has a constant.
        The default is True.
    method_mu : str, optional
        The method used to estimate the expected returns of factors.
        The default value is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`__ for more details.
        - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`__ for more details.
        - 'JS': James-Stein estimator. For more information see :cite:`b-Meucci2005` and :cite:`b-Feng2016`.
        - 'BS': Bayes-Stein estimator. For more information see :cite:`b-Jorion1986`.
        - 'BOP': BOP estimator. For more information see :cite:`b-Bodnar2019`.
    method_cov : str, optional
        The method used to estimate the covariance matrix of factors.
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`__ for more details.
        - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`__ for more details.
        - 'ledoit': use the Ledoit and Wolf Shrinkage method.
        - 'oas': use the Oracle Approximation Shrinkage method.
        - 'shrunk': use the basic Shrunk Covariance method.
        - 'gl': use the basic Graphical Lasso Covariance method.
        - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`b-jLogo`.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`b-Gerber2021`.
        - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`b-Gerber2021`.
    method_kurt : str, optional
        The method used to estimate the cokurtosis square matrix:
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'semi': use semi lower cokurtosis square matrix.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
    feature_selection : str, optional
        Indicate the method used to estimate the loadings matrix.
        The default is 'stepwise'.  Possible values are:

        - 'stepwise': use stepwise regression to select the best factors and estimate coefficients.
        - 'PCR': use principal components regression to estimate coefficients.
    stepwise : str, optional
        Indicate the method used for stepwise regression.
        The default is 'Forward'.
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
    higher_comoments : bool, optional
        If True calculate the coskewness tensor and cokurtosis square matrix.
        The default is False.
    dict_mu : dict, optional
        Other variables related to the expected returns.
    dict_cov : dict, optional
        Other variables related to the covariance estimation.
    dict_kurt : dict, optional
        Other variables related to the cokurtosis estimation.

    Returns
    -------
    mu : DataFrame
        The mean vector of risk factors model.
    cov : DataFrame
        The covariance matrix of risk factors model.
    returns : DataFrame
        The returns based on a risk factor model.
    B : DataFrame
        Loadings matrix.
    skew : DataFrame
        The coskewness tensor of risk factors model.
    kurt : DataFrame
        The cokurtosis square matrix of risk factors model.

    """

    if not isinstance(X, pd.DataFrame) or not isinstance(Y, pd.DataFrame):
        raise TypeError("X and Y must be DataFrames")

    if B is None:
        B = loadings_matrix(
            X=X,
            Y=Y,
            feature_selection=feature_selection,
            stepwise=stepwise,
            criterion=criterion,
            threshold=threshold,
            n_components=n_components,
            verbose=False,
        )
    elif not isinstance(B, pd.DataFrame):
        raise TypeError("B must be a DataFrame")

    assets = Y.columns.tolist()
    dates = X.index.tolist()

    X1 = X.copy()
    if const is True or ("const" in B.columns.tolist()):
        mu_f = np.hstack(
            [
                np.ones((1, 1)),
                np.array(mean_vector(X1, method=method_mu, **dict_mu), ndmin=2),
            ]
        )
        X1 = sm.add_constant(X)
    else:
        mu_f = np.array(mean_vector(X1, method=method_mu, **dict_mu), ndmin=2)
    S_f = np.array(covar_matrix(X1, method=method_cov, **dict_cov), ndmin=2)
    B_ = np.array(B, ndmin=2)

    returns = np.array(X1, ndmin=2) @ B_.T
    mu = B_ @ mu_f.T

    e = np.array(Y, ndmin=2) - returns
    S_e = np.diag(np.var(np.array(e), ddof=1, axis=0))
    S = B_ @ S_f @ B_.T + S_e

    if higher_comoments:
        cols = list(product(assets, assets))
        cols = [str(y) + " - " + str(x) for x, y in cols]

        skew_f = cf.coskewness_matrix(X1).to_numpy()
        skew_e = cf.residuals_coskewness_fm(e)
        skew = B_ @ skew_f @ np.kron(B_, B_).T + skew_e
        skew = pd.DataFrame(skew, index=assets, columns=cols)

        kurt_f = cokurt_matrix(X1, method=method_kurt, **dict_kurt).to_numpy()
        kurt_e = cf.residuals_cokurtosis_fm(B_, S_f, e)
        kurt = np.kron(B_, B_) @ kurt_f @ np.kron(B_, B_).T + kurt_e
        kurt = pd.DataFrame(kurt, index=cols, columns=cols)
    else:
        skew, kurt = None, None

    mu = pd.DataFrame(mu.T, columns=assets)
    cov = pd.DataFrame(S, index=assets, columns=assets)
    returns = pd.DataFrame(returns, index=dates, columns=assets)

    return mu, cov, returns, B, skew, kurt


def black_litterman(
    X: pd.DataFrame,
    w: ArrayLike,
    P: ArrayLike,
    Q: ArrayLike,
    delta: float = 1,
    rf: float = 0,
    eq: bool = True,
    method_mu: str = "hist",
    method_cov: str = "hist",
    dict_mu: dict = {},
    dict_cov: dict = {},
):
    r"""
    Estimate the expected returns vector and covariance matrix based
    on the Black Litterman model :cite:`b-BlackLitterman` :cite:`b-Black1`.

    .. math::
        \begin{aligned}
        \Pi & = \delta \Sigma w \\
        \Pi_{BL} & = \left [ (\tau\Sigma)^{-1}+ P^{\prime} \Omega^{-1}P \right]^{-1}
        \left[(\tau\Sigma)^{-1} \Pi + P^{\prime} \Omega^{-1} Q \right] \\
        M & = \left((\tau\Sigma)^{-1} + P^{\prime}\Omega^{-1} P \right)^{-1} \\
        \mu_{BL} & = \Pi_{BL} + r_{f} \\
        \Sigma_{BL} & = \Sigma + M \\
        \end{aligned}


    where:

    :math:`r_{f}` is the risk free rate.

    :math:`\delta` is the risk aversion factor.

    :math:`\Pi` is the equilibrium excess returns.

    :math:`\Sigma` is the covariance matrix.

    :math:`P` is the views matrix.

    :math:`Q` is the views returns matrix.

    :math:`\Omega` is the covariance matrix of the error views.

    :math:`\mu_{BL}` is the mean vector obtained with the black
    litterman model.

    :math:`\Sigma_{BL}` is the covariance matrix obtained with the black
    litterman model.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    w : array_like of shape (n_assets, 1) or (1, n_assets)
        Portfolio weights, where n_assets is the number of assets.
    P : array_like of shape (n_views, n_assets)
        Analyst's views matrix, can be relative or absolute.
    Q : array_like of shape (n_views, 1)
        Expected returns of analyst's views.
    delta : float, optional
        Risk aversion factor. The default value is 1.
    rf : float, optional
        Risk free rate. The default is 0.
    eq : bool, optional
        Indicate if use equilibrium or historical excess returns.
        The default is True.
    method_mu : str, optional
        The method used to estimate the expected returns.
        The default value is 'hist'.

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'JS': James-Stein estimator. For more information see :cite:`b-Meucci2005` and :cite:`b-Feng2016`.
        - 'BS': Bayes-Stein estimator. For more information see :cite:`b-Jorion1986`.
        - 'BOP': BOP estimator. For more information see :cite:`b-Bodnar2019`.
    method_cov : str, optional
        The method used to estimate the covariance matrix.
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ledoit': use the Ledoit and Wolf Shrinkage method.
        - 'oas': use the Oracle Approximation Shrinkage method.
        - 'shrunk': use the basic Shrunk Covariance method.
        - 'gl': use the basic Graphical Lasso Covariance method.
        - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`b-jLogo`.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`b-Gerber2021`.
        - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`b-Gerber2021`.
    dict_mu : dict, optional
        Other variables related to the mean vector estimation method.
    dict_cov : dict, optional
        Other variables related to the covariance estimation method.

    Returns
    -------
    mu : DataFrame
        The mean vector of Black Litterman model.
    cov : DataFrame
        The covariance matrix of Black Litterman model.
    w : DataFrame
        The equilibrium weights of Black Litterman model, without constraints.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    assets = X.columns.tolist()

    w_ = np.array(w, ndmin=2)
    if w_.shape[0] == 1:
        w_ = w_.T
    if w_.ndim != 2 or w_.shape[1] != 1 or w_.shape[0] != len(assets):
        raise ValueError("w must contain one weight per asset")

    mu = np.array(mean_vector(X, method=method_mu, **dict_mu), ndmin=2)
    S = np.array(covar_matrix(X, method=method_cov, **dict_cov), ndmin=2)
    P_ = np.array(P, ndmin=2)
    Q_ = np.array(Q, ndmin=2)
    tau = 1 / X.shape[0]
    Omega = np.array(np.diag(np.diag(P_ @ (tau * S) @ P_.T)), ndmin=2)

    if eq is True:
        PI = delta * (S @ w_)
    elif eq is False:
        PI = mu.T - rf

    PI_ = inv(inv(tau * S) + P_.T @ inv(Omega) @ P_) @ (
        inv(tau * S) @ PI + P_.T @ inv(Omega) @ Q_
    )
    M = inv(inv(tau * S) + P_.T @ inv(Omega) @ P_)
    # PI_1 = PI + (tau * S* P.T) * inv(P * tau * S * P.T + Omega) * (Q - P * PI)
    # M = tau * S - (tau * S * P.T) * inv(P * tau * S * P.T + Omega) * P * tau * S

    mu = PI_ + rf
    mu = mu.T
    cov = S + M
    w_ = inv(delta * cov) @ PI_

    mu = pd.DataFrame(mu, columns=assets)
    cov = pd.DataFrame(cov, index=assets, columns=assets)
    w = pd.DataFrame(w_, index=assets)

    return mu, cov, w


def augmented_black_litterman(
    X: pd.DataFrame,
    w: ArrayLike,
    F: pd.DataFrame,
    B: pd.DataFrame,
    P: ArrayLike | None = None,
    Q: ArrayLike | None = None,
    P_f: ArrayLike | None = None,
    Q_f: ArrayLike | None = None,
    delta: float = 1,
    rf: float = 0,
    eq: bool = True,
    const: bool = True,
    method_mu: str = "hist",
    method_cov: str = "hist",
    dict_mu: dict = {},
    dict_cov: dict = {},
):
    r"""
    Estimate the expected returns vector and covariance matrix based
    on the Augmented Black Litterman model :cite:`b-Cheung2007`.

    .. math::
        \begin{aligned}
        \Pi^{a} & = \delta \left [ \begin{array}{c} \Sigma \\ \Sigma_{F} B^{\prime} \\ \end{array} \right ] w \\
        P^{a} & = \left [ \begin{array}{cc} P & 0 \\ 0 & P_{F} \\ \end{array} \right ] \\
        Q^{a} & = \left [ \begin{array}{c} Q \\ Q_{F} \\ \end{array} \right ] \\
        \Sigma^{a} & = \left [ \begin{array}{cc} \Sigma & B \Sigma_{F}\\ \Sigma_{F} B^{\prime} & \Sigma_{F} \\ \end{array} \right ] \\
        \Omega^{a} & = \left [ \begin{array}{cc} \Omega & 0 \\ 0 & \Omega_{F} \\ \end{array} \right ] \\
        \Pi^{a}_{BL} & = \left [ (\tau \Sigma^{a})^{-1} + (P^{a})^{\prime} (\Omega^{a})^{-1} P^{a} \right ]^{-1}
        \left [ (\tau\Sigma^{a})^{-1} \Pi^{a} + (P^{a})^{\prime} (\Omega^{a})^{-1} Q^{a} \right ] \\
        M^{a} & = \left ( (\tau\Sigma^{a})^{-1} + (P^{a})^{\prime} (\Omega^{a})^{-1} P^{a} \right )^{-1} \\
        \mu^{a}_{BL} & = \Pi^{a}_{BL} + r_{f} \\
        \Sigma^{a}_{BL} & = \Sigma^{a} + M^{a} \\
        \end{aligned}


    where:

    :math:`r_{f}` is the risk free rate.

    :math:`\delta` is the risk aversion factor.

    :math:`B` is the loadings matrix.

    :math:`\Sigma` is the covariance matrix of assets.

    :math:`\Sigma_{F}` is the covariance matrix of factors.

    :math:`\Sigma^{a}` is the augmented covariance matrix.

    :math:`P` is the assets views matrix.

    :math:`Q` is the assets views returns matrix.

    :math:`P_{F}` is the factors views matrix.

    :math:`Q_{F}` is the factors views returns matrix.

    :math:`P^{a}` is the augmented views matrix.

    :math:`Q^{a}` is the augmented views returns matrix.

    :math:`\Pi^{a}` is the augmented equilibrium excess returns.

    :math:`\Omega` is the covariance matrix of errors of assets views.

    :math:`\Omega_{F}` is the covariance matrix of errors of factors views.

    :math:`\Omega^{a}` is the covariance matrix of errors of augmented views.

    :math:`\mu^{a}_{BL}` is the mean vector obtained with the Augmented Black
    Litterman model.

    :math:`\Sigma^{a}_{BL}` is the covariance matrix obtained with the Augmented
    Black Litterman model.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    w : array_like of shape (n_assets, 1) or (1, n_assets)
        Portfolio weights, where n_assets is the number of assets.
    F : DataFrame of shape (n_samples, n_factors)
        Risk factors returns DataFrame, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    B : DataFrame of shape (n_assets, n_factors)
        Loadings matrix, where n_assets is the number assets and n_factors is
        the number of risk factors.
    P : array_like of shape (n_views, n_assets), optional
        Analyst's views matrix, can be relative or absolute.  Supply together
        with Q.
    Q : array_like of shape (n_views, 1), optional
        Expected returns of analyst's views. Supply together
        with P.
    P_f : array_like of shape (n_views, n_factors), optional
        Analyst's factors views matrix, can be relative or absolute.  Supply together
        with Q_f.
    Q_f : array_like of shape (n_views, 1), optional
        Expected returns of analyst's factors views. Supply together
        with P_f.
    delta : float, optional
        Risk aversion factor. The default value is 1.
    rf : float, optional
        Risk free rate. The default is 0.
    eq : bool, optional
        Indicate if use equilibrium or historical excess returns.
        The default is True.
    const : bool, optional
        Indicate if the loadings matrix has a constant.
        The default is True.
    method_mu : str, optional
        The method used to estimate the expected returns.
        The default value is 'hist'.

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'JS': James-Stein estimator. For more information see :cite:`b-Meucci2005` and :cite:`b-Feng2016`.
        - 'BS': Bayes-Stein estimator. For more information see :cite:`b-Jorion1986`.
        - 'BOP': BOP estimator. For more information see :cite:`b-Bodnar2019`.
    method_cov : str, optional
        The method used to estimate the covariance matrix.
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ledoit': use the Ledoit and Wolf Shrinkage method.
        - 'oas': use the Oracle Approximation Shrinkage method.
        - 'shrunk': use the basic Shrunk Covariance method.
        - 'gl': use the basic Graphical Lasso Covariance method.
        - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`b-jLogo`.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`b-Gerber2021`.
        - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`b-Gerber2021`.
    dict_mu : dict, optional
        Other variables related to the mean vector estimation method.
    dict_cov : dict, optional
        Other variables related to the covariance estimation method.

    Returns
    -------
    mu : DataFrame
        The mean vector of Augmented Black Litterman model.
    cov : DataFrame
        The covariance matrix of Augmented Black Litterman model.
    w : DataFrame
        The equilibrium weights of Augmented Black Litterman model, without constraints.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(F, pd.DataFrame) or not isinstance(B, pd.DataFrame):
        raise TypeError("F must be a Series or a DataFrame and B must be a DataFrame")

    if w.shape[0] > 1 and w.shape[1] > 1:
        raise TypeError("w must be a column DataFrame")

    if all(i is None for i in (P, Q, P_f, Q_f)):
        raise ValueError("At least one pair (P, Q) or (P_f, Q_f) must be provided.")

    if (P is None) != (Q is None):
        raise ValueError("P and Q must be provided together.")

    if (P_f is None) != (Q_f is None):
        raise ValueError("P_f and Q_f must be provided together.")

    assets = X.columns.tolist()
    N = len(assets)

    w_ = np.array(w, ndmin=2)
    if w_.shape[0] == 1:
        w_ = w_.T
    if w_.ndim != 2 or w_.shape[1] != 1:
        raise ValueError("w must contain one weight per asset")

    if B is not None:
        B_ = np.array(B, ndmin=2)
        if const is True:
            alpha = B_[:, :1]
            B_ = B_[:, 1:]

    mu = np.array(mean_vector(X, method=method_mu, **dict_mu), ndmin=2)
    S = np.array(covar_matrix(X, method=method_cov, **dict_cov), ndmin=2)

    tau = 1 / X.shape[0]

    mu_f = np.array(mean_vector(F, method=method_mu, **dict_mu), ndmin=2)
    S_f = np.array(covar_matrix(F, method=method_cov, **dict_cov), ndmin=2)

    S_a = np.bmat([[S, B_ @ S_f], [S_f @ B_.T, S_f]])
    mu_vstack = np.vstack((mu.T, mu_f.T))
    S_vstack = np.vstack((S, S_f @ B_.T))

    if P is not None:
        P_ = np.array(P, ndmin=2)
    if Q is not None:
        Q_ = np.array(Q, ndmin=2)
    if P_f is not None:
        P_f_ = np.array(P_f, ndmin=2)
    if Q_f is not None:
        Q_f_ = np.array(Q_f, ndmin=2)

    if P is not None and Q is not None and P_f is None and Q_f is None:
        zeros_2 = np.zeros((P.shape[0], S_f.shape[1]))
        P_a = np.bmat([P_, zeros_2])
        Q_a = Q_
        Omega_a = np.array(np.diag(np.diag(P_a @ (tau * S_a) @ P_a.T)), ndmin=2)

        if eq is True:
            PI_a_ = delta * S_vstack @ w_
        elif eq is False:
            PI_a_ = mu_vstack - rf

    elif P is None and Q is None and P_f is not None and Q_f is not None:
        zeros_1 = np.zeros((P_f.shape[0], S.shape[1]))
        P_a = np.bmat([zeros_1, P_f_])
        Q_a = Q_f_
        Omega_a = np.array(np.diag(np.diag(P_a @ (tau * S_a) @ P_a.T)), ndmin=2)

        if eq is True:
            PI_a_ = delta * S_vstack @ w_
        elif eq is False:
            PI_a_ = mu_vstack - rf

    elif P is not None and Q is not None and P_f is not None and Q_f is not None:
        P_ = np.array(P, ndmin=2)
        Q_ = np.array(Q, ndmin=2)
        P_f_ = np.array(P_f, ndmin=2)
        Q_f_ = np.array(Q_f, ndmin=2)
        zeros_1 = np.zeros((P_f_.shape[0], S.shape[1]))
        zeros_2 = np.zeros((P_.shape[0], S_f.shape[1]))
        P_a = np.bmat([[P_, zeros_2], [zeros_1, P_f_]])
        Q_a = np.vstack((Q_, Q_f_))

        Omega = np.array(np.diag(np.diag(P_ @ (tau * S) @ P_.T)), ndmin=2)
        Omega_f = np.array(np.diag(np.diag(P_f_ @ (tau * S_f) @ P_f_.T)), ndmin=2)
        zeros_3 = np.zeros((Omega.shape[0], Omega_f.shape[0]))
        Omega_a = np.bmat([[Omega, zeros_3], [zeros_3.T, Omega_f]])

        if eq is True:
            PI_a_ = delta * S_vstack @ w_
        elif eq is False:
            PI_a_ = mu_vstack - rf

    PI_a = inv(inv(tau * S_a) + P_a.T @ inv(Omega_a) @ P_a) @ (
        inv(tau * S_a) @ PI_a_ + P_a.T @ inv(Omega_a) @ Q_a
    )
    M_a = inv(inv(tau * S_a) + P_a.T @ inv(Omega_a) @ P_a)
    # PI_a = PI_a_ + (tau * S_a @ P_a.T) * inv(P_a @ tau * S_a @ P_a.T + Omega) * (Q_a - P_a @ PI_a_)
    # M = tau * S_a - (tau * S_a @ P_a.T) * inv(P_a @ tau * S_a @ P_a.T + Omega_a) @ P_a @ tau * S_a

    mu_a = PI_a + rf
    mu_a = mu_a.T
    cov_a = S_a + M_a
    w_a = inv(delta * cov_a) @ PI_a

    if const is True:
        mu_a = mu_a[:, :N] + alpha.T

    mu_a = pd.DataFrame(mu_a[:, :N], columns=assets)
    cov_a = pd.DataFrame(cov_a[:N, :N], index=assets, columns=assets)
    w_a = pd.DataFrame(w_a[:N, 0], index=assets)

    return mu_a, cov_a, w_a


def black_litterman_bayesian(
    X: pd.DataFrame,
    F: pd.DataFrame,
    B: pd.DataFrame,
    P_f: ArrayLike,
    Q_f: ArrayLike,
    delta: float = 1,
    rf: float = 0,
    const: bool = True,
    method_mu: str = "hist",
    method_cov: str = "hist",
    dict_mu: dict = {},
    dict_cov: dict = {},
):
    r"""
    Estimate the expected returns vector and covariance matrix based
    on the black litterman model :cite:`b-BLB`.

    .. math::
        \begin{aligned}
        \Sigma_{F} & = B \Sigma_{F} B^{\prime} + D \\
        \overline{\Pi}_{F} & = \left ( \Sigma_{F}^{-1} + P_{F}^{\prime}\Omega_{F}^{-1}P_{F} \right )^{-1} \left ( \Sigma_{F}^{-1}\Pi_{F} + P_{F}^{\prime}\Omega_{F}^{-1}Q_{F} \right) \\
        \overline{\Sigma}_{F} & = \left ( \Sigma_{F}^{-1} + P_{F}^{\prime}\Omega_{F}^{-1}P_{F} \right )^{-1} \\
        \Sigma_{BLB} & = \left( \Sigma^{-1} - \Sigma^{-1} B \left( \overline{\Sigma}_{F}^{-1} + B^{\prime}\Sigma^{-1}B \right)^{-1} B^{\prime}\Sigma^{-1} \right )^{-1} \\
        \mu_{BLB} & = \Sigma_{BLB} \left ( \Sigma^{-1} B \left( \overline{\Sigma}_{F}^{-1} +B^{\prime}\Sigma^{-1}B \right)^{-1} \overline{\Sigma}_{F}^{-1} \overline{\Pi}_{F} \right ) + r_{f} \\
        \end{aligned}


    where:

    :math:`r_{f}` is the risk free rate.

    :math:`B` is the loadings matrix.

    :math:`D` is a diagonal matrix of variance of errors of a factor model.

    :math:`\Sigma` is the covariance matrix obtained with a factor model.

    :math:`\Pi_{F}` is the equilibrium excess returns of factors.

    :math:`\overline{\Pi}_{F}` is the posterior excess returns of factors.

    :math:`\Sigma_{F}` is the covariance matrix of factors.

    :math:`\overline{\Sigma}_{F}` is the posterior covariance matrix of factors.

    :math:`P_{F}` is the factors views matrix.

    :math:`Q_{F}` is the factors views returns matrix.

    :math:`\Omega_{F}` is the covariance matrix of errors of factors views.

    :math:`\mu_{BLB}` is the mean vector obtained with the Black
    Litterman Bayesian model or posterior predictive mean.

    :math:`\Sigma_{BLB}` is the covariance matrix obtained with the Black
    Litterman Bayesian model or posterior predictive covariance.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    F : DataFrame of shape (n_samples, n_factors)
        Risk factors returns DataFrame, where n_samples is the number of samples
        and n_factors is the number of risk factors.
    B : DataFrame of shape (n_assets, n_factors)
        Loadings matrix, where n_assets is the number assets and n_factors is
        the number of risk factors. The default is None.
    P_f : array_like of shape (n_views, n_factors)
        Analyst's factors views matrix, can be relative or absolute.
    Q_f : array_like of shape (n_views, 1)
        Expected returns of analyst's factors views.
    delta : float, optional
        Risk aversion factor. The default value is 1.
    rf : float, optional
        Risk free rate. The default is 0.
    const : bool, optional
        Indicate if the loadings matrix has a constant.
        The default is True.
    method_mu : str, optional
        The method used to estimate the expected returns.
        The default value is 'hist'.

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False, For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'JS': James-Stein estimator. For more information see :cite:`b-Meucci2005` and :cite:`b-Feng2016`.
        - 'BS': Bayes-Stein estimator. For more information see :cite:`b-Jorion1986`.
        - 'BOP': BOP estimator. For more information see :cite:`b-Bodnar2019`.
    method_cov : str, optional
        The method used to estimate the covariance matrix:
        The default is 'hist'. Possible values are:

        - 'hist': use historical estimates.
        - 'ewma1': use ewma with adjust=True. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ewma2': use ewma with adjust=False. For more information see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/window.html#exponentially-weighted-window>`__.
        - 'ledoit': use the Ledoit and Wolf Shrinkage method.
        - 'oas': use the Oracle Approximation Shrinkage method.
        - 'shrunk': use the basic Shrunk Covariance method.
        - 'gl': use the basic Graphical Lasso Covariance method.
        - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`b-jLogo`.
        - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.
        - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`b-Gerber2021`.
        - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`b-Gerber2021`.
    dict_mu : dict, optional
        Other variables related to the mean vector estimation method.
    dict_cov : dict, optional
        Other variables related to the covariance estimation method.

    Returns
    -------
    mu : DataFrame
        The mean vector of Black Litterman model.
    cov : DataFrame
        The covariance matrix of Black Litterman model.
    w : DataFrame
        The equilibrium weights of Black Litterman model, without constraints.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if not isinstance(F, pd.DataFrame) or not isinstance(B, pd.DataFrame):
        raise TypeError("F and B must be DataFrames")

    assets = X.columns.tolist()
    X_ = np.array(X, ndmin=2)
    F_ = np.array(F, ndmin=2)
    P_f_ = np.array(P_f, ndmin=2)
    Q_f_ = np.array(Q_f, ndmin=2)

    if B is not None:
        B_ = np.array(B, ndmin=2)
        if const is True:
            alpha = B_[:, :1]
            B_ = B_[:, 1:]

    mu_f = np.array(mean_vector(F, method=method_mu, **dict_mu), ndmin=2)
    mu_f = (mu_f - rf).T

    tau = 1 / X.shape[0]

    S_f = np.array(covar_matrix(F, method=method_cov, **dict_cov), ndmin=2)
    S = B_ @ S_f @ B_.T

    e = X_ - F_ @ B_.T
    S_e = np.diag(np.var(np.array(e), ddof=1, axis=0))
    S = S + S_e

    P_f_ = np.array(P_f, ndmin=2)
    Q_f_ = np.array(Q_f, ndmin=2)

    Omega_f = np.array(np.diag(np.diag(P_f_ @ (tau * S_f) @ P_f_.T)), ndmin=2)

    S_hat = inv(inv(S_f) + P_f_.T @ inv(Omega_f) @ P_f_)

    Pi_hat = S_hat @ (inv(S_f) @ mu_f + P_f_.T @ inv(Omega_f) @ Q_f_)

    S_blb = inv(
        inv(S) - inv(S) @ B_ @ inv(inv(S_hat) + B_.T @ inv(S) @ B_) @ B_.T @ inv(S)
    )

    Pi_blb = (
        S_blb @ inv(S) @ B_ @ inv(inv(S_hat) + B_.T @ inv(S) @ B_) @ inv(S_hat) @ Pi_hat
    )

    mu = Pi_blb + rf

    if const is True:
        mu = mu + alpha

    mu = mu.T
    cov = S_blb
    w = inv(delta * cov) @ Pi_blb

    mu = pd.DataFrame(mu, columns=assets)
    cov = pd.DataFrame(cov, index=assets, columns=assets)
    w = pd.DataFrame(w, index=assets)

    return mu, cov, w


def entropy_pooling(
    X: ArrayLike,
    P_eq: ArrayLike | None = None,
    Q_eq: ArrayLike | None = None,
    P_in: ArrayLike | None = None,
    Q_in: ArrayLike | None = None,
    prior: ArrayLike | None = None,
    tail_views: pd.DataFrame | None = None,
    higher_comoments: bool = False,
    solver: str = "CLARABEL",
):
    r"""
    Estimate the optimal scenario weights and comoments parameters using the
    Entropy Pooling model :cite:`b-Meucci2010`, :cite:`b-Alexandersson2021`,
    :cite:`b-Cajas16`, and :cite:`b-Cajas17`. The Entropy Pooling model
    consists of solving the following optimization problem:

    .. math::
        \begin{align}
        \min_{Z} & \quad \sum^{T}_{i=1}Z_{i} \ln (Z_{i}) - Z_{i} ln \left ( p_{i} \right) \\
        \text{s. t.} & \quad Z \geq 0\\
        & \quad Z \leq 1\\
        & \quad \mathbf{1}^{\prime}_{T} Z = 1\\
        & \quad P_{eq} Z = Q_{eq}\\
        & \quad P_{in} Z \geq Q_{in}\\
        \end{align}

    Where:

    :math:`Z` are the scenario weights.
    :math:`p_{i}` are the prior scenario probabilities.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    P_eq : array_like, optional
        Matrix P of views that can be expressed as equality constraints. Supply together
        with Q_eq.
    Q_eq : array_like, optional
        Matrix Q of views that can be expressed as equality constraints. Supply together
        with Q_eq.
    P_in : array_like, optional
        Matrix P of views that can be expressed as inequality constraints. Supply together
        with Q_in.
    Q_in : ndarray, optional
        Matrix Q of views that can be expressed as inequality constraints. Supply together
        with P_in.
    tail_views : pd.DataFrame of shape (n_views, n_fields)
        views DataFrame, where n_views is the number of views
        and n_fields is the number of fields of views DataFrame, the fields
        are:

        - Disabled: (bool) indicates if the view is enable.
        - Kind: (str) can be: 'VaR', 'CVaR', 'EVaR' and 'RLVaR'.
        - Position: (str) the name of the asset of the view.
        - Sign: (str) can be '>=' or '=='.
        - Return: (float) is the return of the view.
        - Alpha: (float) is the significance level of the tail risk measure.
        - Kappa: (float) is the deformation parameter of the RLVaR view.

    higher_comoments : bool, optional
        If True, calculate coskewness tensor and cokurtosis square matrix.
    solver : str, optional
        CVXPY solver used to solve the Entropy Pooling problem. The default is
        'CLARABEL'.

    Returns
    -------
    mu: ndarray
        Weighted mean vector based on optimal scenario weights obtained with the Entropy Pooling model.
    cov: ndarray
        Weighted covariance matrix based on optimal scenario weights obtained with the Entropy Pooling model.
    skew: ndarray
        Weighted coskewness tensor based on optimal scenario weights obtained with the Entropy Pooling model.
    kurt: ndarray
        Weighted cokurtosis tensor based on optimal scenario weights obtained with the Entropy Pooling model.
    Z : np.ndarray
        Optimal scenario weights obtained with the Entropy Pooling model.

    """

    X_ = np.array(X, ndmin=2)
    if all(x is None for x in (tail_views, P_eq, Q_eq, P_in, Q_in)):
        raise ValueError(
            "At least tail_views, or one pair (P_eq, Q_eq) or (P_in, Q_in) must be provided."
        )

    if (P_eq is None) != (Q_eq is None):
        raise ValueError("P_eq and Q_eq must be provided together.")

    if (P_in is None) != (Q_in is None):
        raise ValueError("P_in and Q_in must be provided together.")

    T, N = X_.shape
    if prior is None:
        prior_ = np.ones((T, 1)) / T
    else:
        prior_ = np.array(prior, ndmin=2)
        if prior_.shape[0] == 1 and prior_.shape[1] > 1:
            prior_ = prior_.T
        if prior_.shape[0] > 1 and prior_.shape[1] > 1:
            raise ValueError("prior must have Tx1 size")
        if np.sum(prior_) <= 0.9999:
            raise ValueError("prior must sum one")
        if not np.all(np.isfinite(prior_)):
            raise ValueError("prior must not contain NaN or infinite values")

    cols = X.columns.tolist()
    T, n = X_.shape

    # Variable
    Z = cp.Variable((T, 1))

    # Constraints
    constraints = [
        cp.sum(Z) == 1,
        Z >= 0,
        Z <= 1,
    ]
    if P_eq is not None and Q_eq is not None:
        P_eq_ = np.array(P_eq, ndmin=2)
        Q_eq_ = np.array(Q_eq, ndmin=2)
        constraints += [
            P_eq_ @ Z == Q_eq_,
        ]
    if P_in is not None and Q_in is not None:
        P_in_ = np.array(P_in, ndmin=2)
        Q_in_ = np.array(Q_in, ndmin=2)
        constraints += [
            P_in_ @ Z >= Q_in_,
        ]

    if tail_views is not None:

        def ln_k(x, kappa=0.3):
            return (x**kappa - x ** (-kappa)) / (2 * kappa)

        (
            p_1,
            p_2,
            p_3,
        ) = (
            {},
            {},
            {},
        )
        t_2, u_3, v_3 = {}, {}, {}
        tail_risk = ["VaR", "CVaR", "EVaR", "RLVaR"]

        tail_views0 = tail_views.values.tolist()
        for tail_view in tail_views0:
            error_message = (
                "Tail view |"
                + "|".join(str(x) for x in tail_view)
                + "| is not well designed"
            )
            if tail_view[0] is False:
                if tail_view[1] not in tail_risk:
                    raise ValueError(error_message)
                elif tail_view[2] not in cols:
                    raise ValueError(error_message)
                elif (
                    tail_view[2] in cols
                    and isinstance(tail_view[4], float)
                    and isinstance(tail_view[5], float)
                ):
                    key = tail_view[2]
                    target = tail_view[4]
                    alpha = tail_view[5]
                    item = cols.index(key)
                    index = np.where(-X_[:, item] >= target)[0]
                    if tail_view[1] == "VaR":
                        if tail_view[6] != "":
                            raise ValueError(error_message)
                        else:
                            if tail_view[3] == "==":
                                constraints += [cp.sum(Z[index]) * 1000 == alpha * 1000]
                            elif tail_view[3] == ">=":
                                constraints += [cp.sum(Z[index]) * 1000 >= alpha * 1000]
                            else:
                                raise ValueError(error_message)
                    elif tail_view[1] == "CVaR":
                        if tail_view[6] != "":
                            raise ValueError(error_message)
                        else:
                            p_1[key] = cp.Variable((T, 1), nonneg=True)
                            constraints += [p_1[key] <= Z / alpha]
                            constraints += [cp.sum(p_1[key]) == 1]
                            if tail_view[3] == "==":
                                constraints += [
                                    p_1[key].T @ -X_[:, item : item + 1] * 1000
                                    == target * 1000
                                ]
                            elif tail_view[3] == ">=":
                                constraints += [
                                    p_1[key].T @ -X_[:, item : item + 1] * 1000
                                    >= target * 1000
                                ]
                            else:
                                raise ValueError(error_message)
                    elif tail_view[1] == "EVaR":
                        if tail_view[6] != "":
                            raise ValueError(error_message)
                        else:
                            p_2[key] = cp.Variable((T, 1), nonneg=True)
                            t_2[key] = cp.Variable((T, 1))
                            constraints += [cp.sum(t_2[key]) <= np.log(1 / (alpha))]
                            constraints += [cp.ExpCone(-t_2[key], p_2[key], Z)]
                            constraints += [cp.sum(p_2[key]) == 1]
                            if tail_view[3] == "==":
                                constraints += [
                                    p_2[key].T @ -X_[:, item : item + 1] * 1000
                                    == target * 1000
                                ]
                            elif tail_view[3] == ">=":
                                constraints += [
                                    p_2[key].T @ -X_[:, item : item + 1] * 1000
                                    >= target * 1000
                                ]
                    elif tail_view[1] == "RLVaR":
                        if tail_view[6] == "":
                            raise ValueError(error_message)
                        else:
                            kappa = tail_view[6]
                            p_3[key] = cp.Variable((T, 1), nonneg=True)
                            u_3[key] = cp.Variable((T, 1))
                            v_3[key] = cp.Variable((T, 1))
                            constraints += [
                                cp.sum(u_3[key] - v_3[key]) / (2 * kappa)
                                <= ln_k(1 / (alpha * T), kappa=kappa)
                            ]
                            constraints += [
                                cp.PowCone3D(
                                    Z * T, u_3[key], p_3[key], kappa / (1 + kappa)
                                )
                            ]
                            constraints += [
                                cp.PowCone3D(Z * T, p_3[key], v_3[key], kappa)
                            ]
                            constraints += [cp.sum(p_3[key]) == 1]
                            if tail_view[3] == "==":
                                constraints += [
                                    p_3[key].T @ -X_[:, item : item + 1] * 1000
                                    == target * 1000
                                ]
                            elif tail_view[3] == ">=":
                                constraints += [
                                    p_3[key].T @ -X_[:, item : item + 1] * 1000
                                    >= target * 1000
                                ]
                            else:
                                raise ValueError(error_message)
                else:
                    raise ValueError(error_message)

    # Objective function
    entropy = -cp.sum(cp.entr(Z)) - Z.T @ np.log(prior_)
    objective = cp.Minimize(entropy)

    # Solving the problem
    prob = cp.Problem(objective, constraints)
    prob.solve(solver=solver)
    Z = np.abs(Z.value)
    Z /= Z.sum()

    if Z is not None:
        mu = Z.T @ X
        cov = cf.covariance_matrix(X, Z)
        if higher_comoments:
            skew = cf.coskewness_matrix(X, Z)
            kurt = cf.cokurtosis_matrix(X, Z)
        else:
            skew = None
            kurt = None
        return mu, cov, skew, kurt, Z
    else:
        raise ValueError(
            "Views are incompatible, please try again by removing one of the views."
        )


def bootstrapping(
    X: pd.DataFrame,
    kind: str = "stationary",
    q: float = 0.05,
    n_sim: int = 6000,
    window: int = 3,
    diag: bool = False,
    threshold: float = 1e-15,
    seed: int = 0,
):
    r"""
    Estimates the uncertainty sets of mean and covariance matrix through the selected
    bootstrapping method.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    kind : str, optional
        The bootstrapping method. The default value is 'stationary'. Possible values are:

        - 'stationary': stationary bootstrapping method, see `StationaryBootstrap <https://bashtage.github.io/arch/bootstrap/generated/arch.bootstrap.StationaryBootstrap.html#arch.bootstrap.StationaryBootstrap>`_ for more details.
        - 'circular': circular bootstrapping method, see `CircularBlockBootstrap <https://bashtage.github.io/arch/bootstrap/generated/arch.bootstrap.CircularBlockBootstrap.html#arch.bootstrap.CircularBlockBootstrap>`_ for more details.
        - 'moving': moving bootstrapping method, see `MovingBlockBootstrap <https://bashtage.github.io/arch/bootstrap/generated/arch.bootstrap.MovingBlockBootstrap.html#arch.bootstrap.MovingBlockBootstrap>`_ for more details.
    q : float, optional
        Significance level for box and elliptical constraints.
        The default is 0.05.
    n_sim : int, optional
        Number of simulations of the bootstrapping method.
        The default is 6000.
    window : int, optional
        Block size of the bootstrapping method. Must be greather than 1
        and lower than the n_samples - n_factors + 1
        The default is 3.
    diag : bool, optional
        If consider only the main diagonal of covariance matrices of estimation
        errors following :cite:`b-fabozzi2007robust`. The default is False.
    threshold : float, optional
        Parameter used to fix covariance matrices in case they are not positive semidefinite.
        The default is 1e-15.
    seed : int, optional
        Seed used to generate random numbers for bootstrapping method.
        The default is 0.

    Returns
    -------
    mu_l : DataFrame
        The q/2 percentile of mean vector obtained through the selected
        bootstrapping method.
    mu_u : DataFrame
        The 1-q/2 percentile of mean vector obtained through the selected
        bootstrapping method.
    cov_l : DataFrame
        The q/2 percentile of covariance matrix obtained through the selected
        bootstrapping method.
    cov_u : DataFrame
        The 1-q/2 percentile of covariance matrix obtained through the selected
        bootstrapping method.
    cov_mu : DataFrame
        The covariance matrix of estimation errors of mean vector obtained
        through the selected bootstrapping method.
    cov_sigma : DataFrame
        The covariance matrix of estimation errors of covariance matrix
        obtained through the selected bootstrapping method.
    k_mu : DataFrame
        The square root of size of elliptical constraint of mean vector
        estimation error based on 1-q percentile.
    k_sigma : DataFrame
        The square root of size of elliptical constraint of covariance matrix
        estimation error based on 1-q percentile.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    if window >= X.shape[0] - window + 1:
        raise ValueError("block must be lower than  n_samples - window + 1")
    elif window <= 1:
        raise ValueError("block must be greather than 1")

    cols = X.columns.tolist()
    cols_2 = [i + "-" + j for i in cols for j in cols]
    T, n = X.shape

    mu = X.mean().to_numpy().reshape(1, n)
    vec_Sigma = X.cov().to_numpy().reshape((1, n**2), order="F")

    mus = np.zeros((n_sim, 1, n))
    covs = np.zeros((n_sim, n, n))

    if kind == "stationary":
        gen = bs.StationaryBootstrap(window, X, seed=seed)
    elif kind == "circular":
        gen = bs.CircularBlockBootstrap(window, X, seed=seed)
    elif kind == "moving":
        gen = bs.MovingBlockBootstrap(window, X, seed=seed)
    else:
        raise ValueError("kind only can be 'stationary', 'circular' or 'moving'")

    i = 0
    for data in gen.bootstrap(n_sim):
        A = data[0][0]
        mus[i] = A.mean().to_numpy().reshape(1, n)
        covs[i] = A.cov().to_numpy()
        i += 1

    # Box Constraint for Mean
    mu_l = np.percentile(mus, q=q / 2 * 100, axis=0, keepdims=True).reshape(1, n)
    mu_u = np.percentile(mus, q=(1 - q / 2) * 100, axis=0, keepdims=True).reshape(1, n)
    mu_l = pd.DataFrame(mu_l, index=[0], columns=cols)
    mu_u = pd.DataFrame(mu_u, index=[0], columns=cols)

    # Box Constraint for Covariance
    cov_l = np.percentile(covs, q=q / 2 * 100, axis=0, keepdims=True).reshape(n, n)
    cov_u = np.percentile(covs, q=(1 - q / 2) * 100, axis=0, keepdims=True).reshape(
        n, n
    )
    cov_l = pd.DataFrame(cov_l, index=cols, columns=cols)
    cov_u = pd.DataFrame(cov_u, index=cols, columns=cols)

    # Check and fix if upper and lower bound for Covariance are positive
    # semidefinite and fix when they are not
    if af.is_pos_def(cov_l) is False:
        cov_l = af.cov_fix(cov_l, method="clipped", threshold=threshold)
    if af.is_pos_def(cov_u) is False:
        cov_u = af.cov_fix(cov_u, method="clipped", threshold=threshold)

    # Elliptical Constraint for Mean
    A_mu = mus.reshape(n_sim, n) - np.repeat(mu, n_sim, axis=0)
    cov_mu = np.cov(A_mu, rowvar=False)
    if diag is True:
        cov_mu = np.diag(np.diag(cov_mu))
    k_mus = np.diag(A_mu @ inv(cov_mu) @ A_mu.T)
    k_mu = np.percentile(k_mus, q=(1 - q) * 100) ** 0.5
    cov_mu = pd.DataFrame(cov_mu, index=cols, columns=cols)

    # Elliptical Constraint for Covariance
    A_Sigma = covs.reshape((n_sim, n**2), order="F")
    A_Sigma = A_Sigma - np.repeat(vec_Sigma, n_sim, axis=0)
    cov_sigma = np.cov(A_Sigma, rowvar=False)
    cov_sigma = af.cov_fix(cov_sigma, method="clipped", threshold=threshold)
    if diag is True:
        cov_sigma = np.diag(np.diag(cov_sigma))
    if af.is_pos_def(cov_sigma) is False:
        cov_sigma = af.cov_fix(cov_sigma, method="clipped", threshold=threshold)
    k_sigmas = np.diag(A_Sigma @ inv(cov_sigma) @ A_Sigma.T)
    k_sigma = np.percentile(k_sigmas, q=(1 - q) * 100) ** 0.5
    cov_sigma = pd.DataFrame(cov_sigma, index=cols_2, columns=cols_2)

    return mu_l, mu_u, cov_l, cov_u, cov_mu, cov_sigma, k_mu, k_sigma


def normal_simulation(
    X: pd.DataFrame,
    q: float = 0.05,
    n_sim: int = 6000,
    diag: bool = False,
    threshold: float = 1e-15,
    seed: int = 0,
):
    r"""
    Estimates the uncertainty sets of mean and covariance matrix assuming that
    assets returns follows a multivariate normal distribution.

    Parameters
    ----------
    X : DataFrame of shape (n_samples, n_assets)
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    q : float, optional
        Significance level for box and elliptical constraints.
        The default is 0.05.
    n_sim : int, optional
        Number of simulations of the bootstrapping method.
        The default is 6000.
    diag : bool, optional
        If consider only the main diagonal of covariance matrices of estimation
        errors following :cite:`b-fabozzi2007robust`. The default is False.
    threshold : float, optional
        Parameter used to fix covariance matrices in case they are not positive
        semidefinite. The default is 1e-10.
    seed : int, optional
        Seed used to generate random numbers for simulation.
        The default is 0.

    Returns
    -------
    mu_l : DataFrame
        The q/2 percentile of mean vector obtained through the normal
        simulation.
    mu_u : DataFrame
        The 1-q/2 percentile of mean vector obtained through the normal
        simulation.
    cov_l : DataFrame
        The q/2 percentile of covariance matrix obtained through the normal
        simulation.
    cov_u : DataFrame
        The 1-q/2 percentile of covariance matrix obtained through the normal
        simulation.
    cov_mu : DataFrame
        The covariance matrix of estimation errors of mean vector obtained
        through the normal simulation.
    cov_sigma : DataFrame
        The covariance matrix of estimation errors of covariance matrix
        obtained through the normal simulation.
    k_mu : DataFrame
        The square root of size of elliptical constraint of mean vector
        estimation error based on 1-q percentile.
    k_sigma : DataFrame
        The square root of size of elliptical constraint of covariance matrix
        estimation error based on 1-q percentile.

    """

    if not isinstance(X, pd.DataFrame):
        raise TypeError("X must be a DataFrame")

    cols = X.columns.tolist()
    cols_2 = [i + "-" + j for i in cols for j in cols]
    T, n = X.shape

    # Set initial parameters based on assumption of normality
    mu = X.mean().to_numpy().reshape(1, n)
    vec_Sigma = X.cov().to_numpy().reshape((1, n**2), order="F")
    Sigma = X.cov().to_numpy()
    cov_mu = Sigma / T
    K = cf.commutation_matrix(T=n, n=n)
    I = np.identity(n**2)
    cov_sigma = T * (I + K) @ np.kron(cov_mu, cov_mu)
    if diag is True:
        cov_sigma = np.diag(np.diag(cov_sigma))
    if af.is_pos_def(cov_sigma) is False:
        cov_sigma = af.cov_fix(cov_sigma, method="clipped", threshold=threshold)
    cov_sigma = pd.DataFrame(cov_sigma, index=cols_2, columns=cols_2)

    # Box Constraint for Mean
    delta_mu = st.norm.ppf(1 - q / 2) * np.sqrt(np.diag(cov_mu)).reshape(-1, 1)
    mu_l = mu - delta_mu.T
    mu_u = mu + delta_mu.T
    mu_l = pd.DataFrame(mu_l, index=[0], columns=cols)
    mu_u = pd.DataFrame(mu_u, index=[0], columns=cols)

    # Box Constraints for Covariance
    rs = np.random.RandomState(seed=seed)
    covs = st.wishart.rvs(T, cov_mu, size=n_sim, random_state=rs)
    cov_l = np.percentile(covs, q=q / 2, axis=0)
    cov_u = np.percentile(covs, q=1 - q / 2, axis=0)
    cov_l = pd.DataFrame(cov_l, index=cols, columns=cols)
    cov_u = pd.DataFrame(cov_u, index=cols, columns=cols)

    # Check and fix if upper and lower bound for Covariance are positive
    # semidefinite and fix when they are not
    if af.is_pos_def(cov_l) is False:
        cov_l = af.cov_fix(cov_l, method="clipped", threshold=threshold)
    if af.is_pos_def(cov_u) is False:
        cov_u = af.cov_fix(cov_u, method="clipped", threshold=threshold)

    # Elliptical Constraint for Mean
    A_mu = rs.multivariate_normal(mu.ravel(), cov_mu, size=n_sim)
    # cov_mu =  np.cov(A_mu - np.repeat(mu, n_sim, axis=0), rowvar=False)
    if diag is True:
        cov_mu = np.diag(np.diag(cov_mu))
    k_mus = np.diag(A_mu @ inv(cov_mu) @ A_mu.T)
    k_mu = np.percentile(k_mus, q=1 - q) ** 0.5
    # k_mu = st.chi2.ppf(1 - q, df=n) ** 0.5
    cov_mu = pd.DataFrame(cov_mu, index=cols, columns=cols)

    # Elliptical Constraint for Covariance
    A_Sigma = covs.reshape((n_sim, n**2), order="F")
    A_Sigma = A_Sigma - np.repeat(vec_Sigma, n_sim, axis=0)
    A_cov_sigma = np.cov(A_Sigma, rowvar=False)
    if diag is True:
        A_cov_sigma = np.diag(np.diag(A_cov_sigma))
    if af.is_pos_def(A_cov_sigma) is False:
        A_cov_sigma = af.cov_fix(A_cov_sigma, method="clipped", threshold=threshold)
    k_sigmas = np.diag(A_Sigma @ inv(A_cov_sigma) @ A_Sigma.T)
    k_sigma = np.percentile(k_sigmas, q=1 - q) ** 0.5

    return mu_l, mu_u, cov_l, cov_u, cov_mu, cov_sigma, k_mu, k_sigma
