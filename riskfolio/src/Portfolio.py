# Copyright (c) 2020-2025, Dany Cajas
# All rights reserved.
# This work is licensed under BSD 3-Clause "New" or "Revised" License.
# License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt

import numpy as np
import pandas as pd
import cvxpy as cp
from scipy.linalg import sqrtm, norm, pinv
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import riskfolio.src.RiskFunctions as rk
import riskfolio.src.ParamsEstimation as pe
import riskfolio.src.AuxFunctions as af
import riskfolio.src.OwaWeights as owa
import riskfolio.external.cppfunctions as cf

__all__ = [
    "Portfolio",
]

rmeasures = [
    "MV",
    "KT",
    "EM",
    "MAD",
    "GMD",
    "MSV",
    "SKT",
    "ESM",
    "FLPM",
    "SLPM",
    "EXPT",
    "CVaR",
    "TG",
    "EVaR",
    "RLVaR",
    "WR",
    "RG",
    "CVRG",
    "TGRG",
    "EVRG",
    "RVRG",
    "MDD",
    "ADD",
    "EDD",
    "CDaR",
    "EDaR",
    "RLDaR",
    "UCI",
]

rmeasuresrp = [
    "MV",
    "KT",
    "EM",
    "MAD",
    "GMD",
    "MSV",
    "SKT",
    "ESM",
    "FLPM",
    "SLPM",
    "EXPT",
    "CVaR",
    "TG",
    "EVaR",
    "RLVaR",
    "CVRG",
    "TGRG",
    "EVRG",
    "RVRG",
    "EDD",
    "CDaR",
    "EDaR",
    "RLDaR",
    "UCI",
]

ArrayLike = np.ndarray | pd.DataFrame | pd.Series


class Portfolio(object):
    r"""
    Class that creates a portfolio object with all properties needed to
    calculate optimal portfolios.

    Parameters
    ----------
    returns : DataFrame of shape (n_samples, n_assets), optional
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
        The default is None.
    sht : bool, optional
        Indicate if the portfolio consider short positions (negative weights).
        The default is False.
    uppersht : float, optional
        Indicate the maximum absolute value of short
        positions (negative weights). The default is 0.2.
    upperlng : float, optional
        Indicate the maximum value of long positions (positive weights).
        The default is 1.
    budget : float, optional
        Indicate the maximum value of the sum of long positions (positive
        weights) and short positions (negative weights). The default is 1.
    budgetsht : float, optional
        Indicate the maximum value of the sum of absolute value of short
        positions (negative weights). The default is 0.2.
    nea : int, optional
        Indicate the minimum number of effective assets (NEA) used in
        portfolio. This value is the inverse of Herfindahl-Hirschman index of
        portfolio's weights. The default is None.
    card : int, optional
        Indicate the maximum number of assets used in portfolio. It requires
        a solver that supports Mixed Integer Programs (MIP), see `Solvers <https://www.cvxpy.org/tutorial/advanced/index.html#solve-method-options>`_ for more details.
        This constraint is based on :cite:`a-YUE2014949`. The default is None.
    factors : DataFrame, optional
        A dataframe that containts the returns of the factors.
        The default is None.
    B : DataFrame of shape (n_assets, n_factors), optional
        Loadings matrix, where n_assets is the number assets and n_factors is
        the number of risk factors. The default is None.
    alpha : float, optional
        Significance level of CVaR, EVaR, CDaR, EDaR and Tail Gini of losses. The default is 0.05.
    a_sim : float, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float, optional
        Significance level of CVaR and Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : float, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.
    tau : float, optional
        Significance level of EXPT and EDD. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR, must be between 0 and 1. The default is 0.30.
    kappa_g : float, optional
        Deformation parameter of RLVaR of gains used in RLVaR Range, must be between 0 and 1. The default is None.
    n_max_kurt : int, optional
        Maximum number of assets to use Kurtosis model based on semidefinte formulation. If number of
        assets is higher than n_max_kurt, it uses relaxed kurtosis model based on second order cone.
        The default is 50.
    m_cvars : int, optional
        Number of CVaRs used to approximate GMD and Tail Gini for the non uniform probabilities case.
        The default is 50.
    kindbench : bool, optional
        True if the benchmark is a portfolio with detailed weights and False if
        the benchmark is an index. The default is True.
    allowTO : bool, optional
        Indicate if there is turnover constraints. The default is False.
    turnover : float, optional
        The maximum limit of turnover deviations. The default is 0.05.
    allowTE : bool, optional
        Indicate if there is tracking error constraints.. The default is False.
    TE : float, optional
        The maximum limit of tracking error deviations. The default is 0.05.
    benchindex : DataFrame, optional
        A dataframe that containts the returns of an index. If kindbench is
        False the tracking error constraints are calculated respect to this
        index. The default is None.
    benchweights : DataFrame, optional
        A dataframe that containts the weights of an index. The default is the
        equally weighted portfolio 1/N.
    ainequality : nd-array, optional
        The matrix :math:`A` of the linear constraint :math:`A \leq b`.
        The default is None.
    binequality : 1d-array, optional
        The matrix :math:`b` of the linear constraint :math:`A \leq b`.
        The default is None.
    arcinequality : nd-array, optional
        The matrix :math:`A_{rc}` of the linear constraint :math:`A_{rc} \text{diag}(\text{Tr}(\Sigma X)) \leq b_{rc} \text{Tr}(\Sigma X)`.
        The default is None.
    brcinequality : 1d-array, optional
        The matrix :math:`B_{rc}` of the linear constraint :math:`A_{rc} \text{diag}(\text{Tr}(\Sigma X)) \leq b_{rc} \text{Tr}(\Sigma X)`.
        The default is None.
    afrcinequality : nd-array, optional
        The matrix :math:`A_{frc}` of the linear constraint :math:`A_{frc} \text{diag}\left ( \bar{\Sigma} W_{\text{f}} \right) \leq b_{frc} \, \text{Tr} \left ( \bar{\Sigma} W_{\text{f}} \right )`.
        The default is None.
    bfrcinequality : 1d-array, optional
        The matrix :math:`b_{frc}` of the linear constraint :math:`A_{frc} \text{diag}\left ( \bar{\Sigma} W_{\text{f}} \right) \leq b_{frc} \, \text{Tr} \left ( \bar{\Sigma} W_{\text{f}} \right )`.
        The default is None.
    aintinequality : nd-array, optional
        The matrix :math:`A_{int}` of the linear integer constraint :math:`A_{int}k \leq B_{int}`.
        The default is None.
    bintinequality : 1d-array, optional
        The matrix :math:`B_{int}` of the linear integer constraint :math:`A_{int}k \leq B_{int}`.
        The default is None.
    cintinequality : nd-array, optional
        The matrix :math:`C_{int}` of the linear integer constraint :math:`C_{int}k \leq D_{int} \odot k_{s}`.
        The default is None.
    dintinequality : 1d-array, optional
        The matrix :math:`D_{int}` of the linear integer constraint :math:`C_{int}k \leq D_{int} \odot k_{s}`.
        The default is None.
    eintinequality : nd-array, optional
        The matrix :math:`E_{int}` of the linear integer constraint :math:`E_{int} k_{s}\leq F_{int}`.
        The default is None.
    fintinequality : 1d-array, optional
        The matrix :math:`F_{int}` of the linear integer constraint :math:`E_{int} k_{s}\leq F_{int}`.
        The default is None.
    b : 1d-array, optional
        The risk budgeting constraint vector. The default is None.
    network_sdp : nd-array, optional
        Connection matrix for semidefinite programming (SDP) network constraint.
        Users cannot use network_sdp and network_ip at the same time, when a value
        is assigned to network_sdp automatically network_ip becomes None.
        This constraint is based on :cite:`a-Cajas10` and :cite:`a-Cajas11`.
        The default is None.
    cluster_sdp : nd-array, optional
        Adjacency label matrix for semidefinite programming (SDP) cluster constraint.
        Users cannot use cluster_sdp and cluster_ip at the same time, when a value
        is assigned to cluster_sdp automatically cluster_ip becomes None.
        This constraint is based on :cite:`a-Cajas10` and :cite:`a-Cajas11`.
        The default is None.
    network_ip : nd-array, optional
        Connection matrix for integer programming (IP) network constraint. Users
        cannot use network_sdp and network_ip at the same time, when a value is
        assigned to network_ip automatically network_sdp becomes None.
        This constraint is based on :cite:`a-Cajas10` and :cite:`a-Cajas11`.
        The default is None.
    cluster_ip : nd-array, optional
        Adjacency label matrix for integer programming (IP) cluster constraint. Users
        cannot use cluster_sdp and cluster_ip at the same time, when a value is
        assigned to cluster_ip automatically cluster_sdp becomes None.
        This constraint is based on :cite:`a-Cajas10` and :cite:`a-Cajas11`.
        The default is None.
    graph_penalty : float, optional
        The weight of SDP network constraint when the risk measure is not 'MV'.
        This constraint is based on :cite:`a-Cajas10` and :cite:`a-Cajas11`.
        The default is 0.05.
    acentrality : nd-array, optional
        The matrix :math:`A_c` of the centrality constraint :math:`A_c = B_c`.
        This constraint is based on :cite:`a-Cajas10`.
        The default is None.
    bcentrality : nd-array, optional
        The matrix :math:`B_c` of the centrality constraint :math:`A_c = B_c`.
        This constraint is based on :cite:`a-Cajas10`.
        The default is None.
    lowerret : float, optional
        Constraint on min level of expected return. The default is None.
    upperdev : float, optional
        Constraint on max level of standard deviation. The default is None.
    lowerskew : float, optional
        Constraint on min level of skewness. The default is None.
    upperkt : float, optional
        Constraint on max level of square root kurtosis. The default is None.
    uppermad : float, optional
        Constraint on max level of MAD. The default is None.
    uppergmd : float, optional
        Constraint on max level of GMD. The default is None.
    uppersdev : float, optional
        Constraint on max level of semi standard deviation. The default is None.
    upperskt : float, optional
        Constraint on max level of square root semi kurtosis. The default is None.
    upperflpm : float, optional
        Constraint on max level of first lower partial moment.
        The default is None.
    upperslpm : float, optional
        Constraint on max level of second lower partial moment.
        The default is None.
    upperexpt : float, optional
        Constraint on max level of expectile.
        The default is None.
    upperCVaR : float, optional
        Constraint on max level of conditional value at risk (CVaR). The default is None.
    uppertg : float, optional
        Constraint on max level of Tail Gini. The default is None.
    upperEVaR : float, optional
        Constraint on max level of entropic value at risk (EVaR). The default is None.
    upperRLVaR : float, optional
        Constraint on max level of relativistic value at risk (RLVaR). The default is None.
    upperwr : float, optional
        Constraint on max level of worst realization. The default is None.
    upperrg : float, optional
        Constraint on max level of range. The default is None.
    uppercvrg : float, optional
        Constraint on max level of CVaR range. The default is None.
    uppertgrg : float, optional
        Constraint on max level of Tail Gini range. The default is None.
    upperevrg : float, optional
        Constraint on max level of EVaR range. The default is None.
    upperrvrg : float, optional
        Constraint on max level of RLVaR range. The default is None.
    uppermdd : float, optional
        Constraint on max level of maximum drawdown of uncompounded cumulative
        returns. The default is None.
    upperadd : float, optional
        Constraint on max level of average drawdown of uncompounded cumulative
        returns. The default is None.
    upperedd : float, optional
        Constraint on max level of expectile of drawdowns.
        The default is None.
    upperCDaR : float, optional
        Constraint on max level of conditional drawdown at risk (CDaR) of
        uncompounded cumulative returns. The default is None.
    upperEDaR : float, optional
        Constraint on max level of entropic drawdown at risk (EDaR) of
        uncompounded cumulative returns. The default is None.
    upperRLDaR : float, optional
        Constraint on max level of relativistic drawdown at risk (RLDaR) of
        uncompounded cumulative returns. The default is None.
    upperuci : float, optional
        Constraint on max level of ulcer index (UCI) of
        uncompounded cumulative returns. The default is None.
    p_1 : float, optional
        First p-norm used to approximate GMD, TG and TGRG. The default is 2.
    p_2 : float, optional
        Second p-norm used to approximate GMD, TG and TGRG. The default is 3.
    p_3 : float, optional
        Third p-norm used to approximate GMD, TG and TGRG. The default is 4.
    p_4 : float, optional
        Fourth p-norm used to approximate GMD, TG and TGRG. The default is 10.
    p_5 : float, optional
        Fifth p-norm used to approximate GMD, TG and TGRG. The default is 50.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    """

    def __init__(
        self,
        returns: pd.DataFrame | None = None,
        sht: bool = False,
        uppersht: float = 0.2,
        upperlng: float = 1,
        lowerlng: float = 0,
        budget: float = 1,
        budgetsht: float = 0.2,
        nea: int | None = None,
        card: int | None = None,
        factors: pd.DataFrame | pd.Series | None = None,
        B: pd.DataFrame | None = None,
        alpha: float = 0.05,
        a_sim: float = 100,
        beta: float | None = None,
        b_sim: float | None = None,
        tau: float = 0.05,
        kappa: float = 0.30,
        kappa_g: float | None = None,
        n_max_kurt: int = 50,
        m_cvars: int = 50,
        kindbench: bool = True,
        allowTO: bool = False,
        turnover: float = 0.05,
        allowTE: bool = False,
        TE: float = 0.05,
        benchindex: pd.DataFrame | pd.Series | None = None,
        benchweights: pd.DataFrame | pd.Series | None = None,
        ainequality: np.ndarray | pd.DataFrame | None = None,
        binequality: np.ndarray | pd.DataFrame | None = None,
        arcinequality: np.ndarray | pd.DataFrame | None = None,
        brcinequality: np.ndarray | pd.DataFrame | None = None,
        afrcinequality: np.ndarray | pd.DataFrame | None = None,
        bfrcinequality: np.ndarray | pd.DataFrame | None = None,
        aintinequality: dict | None = None,
        bintinequality: dict | None = None,
        cintinequality: dict | None = None,
        dintinequality: dict | None = None,
        eintinequality: dict | None = None,
        fintinequality: dict | None = None,
        b: ArrayLike | None = None,
        network_sdp: np.ndarray | pd.DataFrame | None = None,
        cluster_sdp: np.ndarray | pd.DataFrame | None = None,
        network_ip: np.ndarray | pd.DataFrame | None = None,
        cluster_ip: np.ndarray | pd.DataFrame | None = None,
        graph_penalty: float = 0.05,
        acentrality: np.ndarray | pd.DataFrame | None = None,
        bcentrality: np.ndarray | pd.DataFrame | None = None,
        lowerret: float | None = None,
        upperdev: float | None = None,
        lowerskew: float | None = None,
        upperkt: float | None = None,
        uppermad: float | None = None,
        uppergmd: float | None = None,
        uppersdev: float | None = None,
        upperskt: float | None = None,
        upperflpm: float | None = None,
        upperslpm: float | None = None,
        upperCVaR: float | None = None,
        uppertg: float | None = None,
        upperEVaR: float | None = None,
        upperRLVaR: float | None = None,
        upperwr: float | None = None,
        uppercvrg: float | None = None,
        uppertgrg: float | None = None,
        upperevrg: float | None = None,
        upperrvrg: float | None = None,
        upperrg: float | None = None,
        uppermdd: float | None = None,
        upperadd: float | None = None,
        upperCDaR: float | None = None,
        upperEDaR: float | None = None,
        upperRLDaR: float | None = None,
        upperuci: float | None = None,
        upperem: float | None = None,
        upperesm: float | None = None,
        upperexpt: float | None = None,
        upperedd: float | None = None,
        p_1: float = 2,
        p_2: float = 3,
        p_3: float = 4,
        p_4: float = 10,
        p_5: float = 50,
        p_em: int = 2,
        p_esm: int = 2,
    ):
        # Optimization Models Options

        self.returns = returns
        self.sht = sht
        self.uppersht = uppersht
        self.upperlng = upperlng
        self.lowerlng = lowerlng
        self.budget = budget
        self.budgetsht = budgetsht
        self.nea = nea
        self.card = card
        self.factors = factors
        self.B = B
        self.alpha = alpha
        self.a_sim = a_sim
        self.beta = beta
        self.b_sim = b_sim
        self.tau = tau
        self.kappa = kappa
        self.kappa_g = kappa_g
        self.n_max_kurt = n_max_kurt
        self.m_cvars = m_cvars
        self.kindbench = kindbench
        self.benchindex = benchindex
        self.benchweights = benchweights
        self.ainequality = ainequality
        self.binequality = binequality
        self.arcinequality = arcinequality
        self.brcinequality = brcinequality
        self.afrcinequality = afrcinequality
        self.bfrcinequality = bfrcinequality
        self.aintinequality = aintinequality
        self.bintinequality = bintinequality
        self.cintinequality = cintinequality
        self.dintinequality = dintinequality
        self.eintinequality = eintinequality
        self.fintinequality = fintinequality
        self.b = b
        self.network_sdp = network_sdp
        self.cluster_sdp = cluster_sdp
        self.network_ip = network_ip
        self.cluster_ip = cluster_ip
        self.graph_penalty = graph_penalty
        self.acentrality = acentrality
        self.bcentrality = bcentrality
        self.lowerret = lowerret
        self.upperdev = upperdev
        self.lowerskew = lowerskew
        self.upperkt = upperkt
        self.uppermad = uppermad
        self.uppergmd = uppergmd
        self.uppersdev = uppersdev
        self.upperskt = upperskt
        self.upperflpm = upperflpm
        self.upperslpm = upperslpm
        self.upperCVaR = upperCVaR
        self.uppertg = uppertg
        self.upperEVaR = upperEVaR
        self.upperRLVaR = upperRLVaR
        self.upperwr = upperwr
        self.uppercvrg = uppercvrg
        self.uppertgrg = uppertgrg
        self.upperevrg = upperevrg
        self.upperrvrg = upperrvrg
        self.upperrg = upperrg
        self.uppermdd = uppermdd
        self.upperadd = upperadd
        self.upperCDaR = upperCDaR
        self.upperEDaR = upperEDaR
        self.upperRLDaR = upperRLDaR
        self.upperuci = upperuci
        self.upperem = upperem
        self.upperesm = upperesm
        self.upperexpt = upperexpt
        self.upperedd = upperedd
        self.p_1 = p_1
        self.p_2 = p_2
        self.p_3 = p_3
        self.p_4 = p_4
        self.p_5 = p_5
        self.p_em = p_em
        self.p_esm = p_esm

        self.allowTO = allowTO
        self.turnover = turnover
        self.allowTE = allowTE
        self.TE = TE

        # Inputs of Optimization Models

        self.mu = None
        self.cov = None
        self.skew = None
        self.kurt = None
        self.skurt = None
        self.L_2 = None
        self.S_2 = None
        self.mu_f = None
        self.cov_f = None
        self.B = None
        self.feature_selection = None
        self.n_components = None
        self.mu_fm = None
        self.cov_fm = None
        self.skew_fm = None
        self.kurt_fm = None
        self.mu_bl = None
        self.cov_bl = None
        self.mu_bl_fm = None
        self.cov_bl_fm = None
        self.returns_fm = None
        self.mu_ep = None
        self.cov_ep = None
        self.skew_ep = None
        self.kurt_ep = None
        self.probs = None
        self.z_EVaR = None
        self.z_EDaR = None
        self.z_RLVaR = None
        self.z_RLDaR = None

        # Inputs of Worst Case Optimization Models

        self.cov_l = None
        self.cov_u = None
        self.cov_mu = None
        self.cov_sigma = None
        self.d_mu = None
        self.k_mu = None
        self.k_sigma = None

        # Optimal portfolios

        self.optimal = None
        self.rp_optimal = None
        self.rrp_optimal = None
        self.wc_optimal = None
        self.limits = None
        self.frontier = None

        # Solver params

        self.solvers = ["CLARABEL", "ECOS", "SCS", "OSQP", "CVXOPT"]
        self.sol_params = {
            # 'ECOS': {"max_iters": 500, "abstol": 1e-8},
            # 'SCS': {"max_iters": 2500, "eps": 1e-5},
            # 'OSQP': {"max_iter": 10000, "eps_abs": 1e-8},
            # 'CVXOPT': {"max_iters": 500, "abstol": 1e-8},
        }

    @property
    def returns(self):
        return self._returns

    @returns.setter
    def returns(self, value: pd.DataFrame | None):
        if value is not None and not isinstance(value, pd.DataFrame):
            raise TypeError("returns must be None or a DataFrame")
        elif isinstance(value, pd.DataFrame):
            if not np.all(np.isfinite(value)):
                raise ValueError("returns must not contain NaN or infinite values")
            self._returns = value
        else:
            self._returns = None

    @property
    def assetslist(self):
        if isinstance(self.returns, pd.DataFrame):
            return self.returns.columns.tolist()
        elif self.returns is None:
            return None

    @property
    def numassets(self):
        if isinstance(self.returns, pd.DataFrame):
            return self.returns.shape[1]
        elif self.returns is None:
            return None

    @property
    def factors(self):
        return self._factors

    @factors.setter
    def factors(self, value: pd.DataFrame | pd.Series | None):
        if (
            value is not None
            and not isinstance(value, pd.DataFrame)
            and not isinstance(value, pd.Series)
        ):
            raise TypeError("factors must be None, a Series or a DataFrame")
        elif isinstance(value, pd.DataFrame):
            if not np.all(np.isfinite(value)):
                raise ValueError("factors must not contain NaN or infinite values")
            if self.returns.index.equals(value.index):
                self._factors = value
            else:
                raise ValueError("factors and returns must have same date index")
        elif isinstance(value, pd.Series):
            if not np.all(np.isfinite(value)):
                raise ValueError("factors must not contain NaN or infinite values")
            if self.returns.index.equals(value.index):
                self._factors = value.to_frame()
            else:
                raise ValueError("factors and returns must have same date index")
        else:
            self._factors = None

    @property
    def factorslist(self):
        if self.factors is not None and isinstance(self.factors, pd.DataFrame):
            return self.factors.columns.tolist()
        elif self.factors is None:
            return None

    @property
    def B(self):
        return self._B

    @B.setter
    def B(self, value: pd.DataFrame | None):
        if value is not None and not isinstance(value, pd.DataFrame):
            raise TypeError("Loadings matrix must be None or a DataFrame")
        elif isinstance(value, pd.DataFrame):
            if not np.all(np.isfinite(value)):
                raise ValueError(
                    "Loadings matrix must not contain NaN or infinite values"
                )
            self._B = value
        else:
            self._B = None

    @property
    def benchindex(self):
        return self._benchindex

    @benchindex.setter
    def benchindex(self, value: pd.DataFrame | pd.Series | None):
        if value is not None and not isinstance(value, (pd.DataFrame, pd.Series)):
            raise TypeError("benchindex must be a Series or a DataFrame")
        elif isinstance(value, (pd.DataFrame, pd.Series)) is True:
            if self.returns is not None:
                if not np.all(np.isfinite(value)):
                    raise ValueError(
                        "benchindex must not contain NaN or infinite values"
                    )
                if self.returns.index.equals(value.index):
                    T = self.returns.shape[0]
                    if isinstance(value, pd.Series):
                        if value.shape[0] == T:
                            self._benchindex = value.to_frame()
                        else:
                            raise ValueError(
                                "benchindex must have a size of shape (n_observations,1)"
                            )
                    else:
                        if value.shape[0] == T and value.shape[1] == 1:
                            self._benchindex = value
                        elif value.shape[0] == 1 and value.shape[1] == T:
                            self._benchindex = value.T
                        else:
                            raise ValueError(
                                "benchindex must have a size of shape (n_observations,1)"
                            )
                else:
                    raise ValueError("benchindex and returns must have same date index")
            else:
                self._benchindex = None
        else:
            self._benchindex = None

    @property
    def benchweights(self):
        return self._benchweights

    @benchweights.setter
    def benchweights(self, value: pd.DataFrame | pd.Series | None):
        if value is not None and not isinstance(value, (pd.DataFrame, pd.Series)):
            raise TypeError("benchweights must be a Series or a DataFrame")
        elif isinstance(value, (pd.DataFrame, pd.Series)) is True:
            if self.returns is not None:
                n = self.numassets
                if not np.all(np.isfinite(value)):
                    raise ValueError(
                        "benchweights must not contain NaN or infinite values"
                    )
                if isinstance(value, pd.Series):
                    if value.shape[0] == n:
                        self._benchweights = value.to_frame()
                    else:
                        raise ValueError(
                            "benchweights must have a size of shape (n_assets,1)"
                        )
                else:
                    if value.shape[0] == n and value.shape[1] == 1:
                        self._benchweights = value
                    elif value.shape[0] == 1 and value.shape[1] == n:
                        self._benchweights = value.T
                    else:
                        raise ValueError(
                            "benchweights must have a size of shape (n_assets,1)"
                        )
            else:
                self._benchweights = None
        else:
            if self.returns is not None:
                n = self.numassets
                self._benchweights = pd.DataFrame(
                    np.ones((n, 1)) / n, index=self.assetslist, columns=["weights"]
                )
            else:
                self._benchweights = None

    @property
    def ainequality(self):
        return self._ainequality

    @ainequality.setter
    def ainequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == self.numassets:
                self._ainequality = value
            else:
                raise ValueError(
                    "The matrix ainequality must have the same number of columns than number of assets"
                )
        else:
            self._ainequality = None

    @property
    def binequality(self):
        return self._binequality

    @binequality.setter
    def binequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == 1:
                self._binequality = value
            else:
                raise ValueError("The matrix binequality must have one column")
        else:
            self._binequality = None

    @property
    def arcinequality(self):
        return self._arcinequality

    @arcinequality.setter
    def arcinequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == self.numassets:
                self._arcinequality = value
            else:
                raise ValueError(
                    "The matrix arcinequality must have the same number of columns than number of assets"
                )
        else:
            self._arcinequality = None

    @property
    def brcinequality(self):
        return self._brcinequality

    @brcinequality.setter
    def brcinequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == 1:
                self._brcinequality = value
            else:
                raise ValueError("The matrix brcinequality must have one column")
        else:
            self._brcinequality = None

    @property
    def afrcinequality(self):
        return self._afrcinequality

    @afrcinequality.setter
    def afrcinequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == len(self.factorslist):
                self._afrcinequality = value
            else:
                raise ValueError(
                    "The matrix afrcinequality must have the same number of columns than number of factors"
                )
        else:
            self._afrcinequality = None

    @property
    def bfrcinequality(self):
        return self._bfrcinequality

    @bfrcinequality.setter
    def bfrcinequality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == 1:
                self._bfrcinequality = value
            else:
                raise ValueError("The matrix bfrcinequality must have one column")
        else:
            self._bfrcinequality = None

    ############

    @property
    def aintinequality(self):
        return self._aintinequality

    @aintinequality.setter
    def aintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] != self.numassets:
                            raise ValueError(
                                "The non-empty components of aintinequality must have the same number of columns than number of assets"
                            )
                self._aintinequality = value
            else:
                raise ValueError("aintinequality must be a dictionary")
        else:
            self._aintinequality = None

    @property
    def bintinequality(self):
        return self._bintinequality

    @bintinequality.setter
    def bintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] != 1:
                            raise ValueError(
                                "The non-empty components of bintinequality must have one column"
                            )
                self._bintinequality = value
            else:
                raise ValueError("bintinequality must be a dictionary")
        else:
            self._bintinequality = None

    @property
    def cintinequality(self):
        return self._cintinequality

    @cintinequality.setter
    def cintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] != self.numassets:
                            raise ValueError(
                                "The non-empty components of cintinequality must have the same number of columns than number of assets"
                            )
                self._cintinequality = value
            else:
                raise ValueError("cintinequality must be a dictionary")
        else:
            self._cintinequality = None

    @property
    def dintinequality(self):
        return self._dintinequality

    @dintinequality.setter
    def dintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] != 1:
                            raise NameError(
                                "The non-empty components of dintinequality must have one column"
                            )
                self._dintinequality = value
            else:
                raise NameError("dintinequality must be a dictionary")
        else:
            self._dintinequality = None

    @property
    def eintinequality(self):
        return self._eintinequality

    @eintinequality.setter
    def eintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] >= 2:
                            pass
                        else:
                            raise NameError(
                                "The non-empty components of eintinequality must have at least two columns"
                            )
                self._eintinequality = value
            else:
                raise NameError("eintinequality must be a dictionary")
        else:
            self._eintinequality = None

    @property
    def fintinequality(self):
        return self._fintinequality

    @fintinequality.setter
    def fintinequality(self, value: dict | None):
        if value is not None:
            if isinstance(value, dict):
                for key in value.keys():
                    if min(value[key].shape) > 0:
                        if value[key].shape[1] != 1:
                            raise NameError(
                                "The non-empty components of fintinequality must have one column"
                            )
                self._fintinequality = value
            else:
                raise NameError("fintinequality must be a dictionary")
        else:
            self._fintinequality = None

    ############

    @property
    def b(self):
        return self._b

    @b.setter
    def b(self, value: ArrayLike | None):
        if value is not None:
            if value.shape[0] == self.numassets and value.shape[1] == 1:
                self._b = value
            elif value.shape[0] == 1 and value.shape[1] == self.numassets:
                self._b = value.T
            elif len(value.shape) == 1 and value.shape[0] == self.numassets:
                self._b = np.reshape(np.array(value), (-1, 1), order="F")
            else:
                raise ValueError(
                    "The vector of risk contribution constraints must have a size equal than the number of assets"
                )
        else:
            self._b = None

    @property
    def network_sdp(self):
        return self._network_sdp

    @network_sdp.setter
    def network_sdp(self, value: np.ndarray | pd.DataFrame | None):
        n = self.numassets
        if value is not None:
            if value.shape[0] == n and value.shape[1] == n:
                self._network_sdp = value
                self.network_ip = None
                self.card = None
            else:
                raise ValueError(
                    "Connection matrix network_sdp must have a size of shape (n_assets, n_assets)"
                )
        else:
            self._network_sdp = None

    @property
    def cluster_sdp(self):
        return self._cluster_sdp

    @cluster_sdp.setter
    def cluster_sdp(self, value: np.ndarray | pd.DataFrame | None):
        n = self.numassets
        if value is not None:
            if value.shape[0] == n and value.shape[1] == n:
                self._cluster_sdp = value
                self.cluster_ip = None
                self.card = None
            else:
                raise ValueError(
                    "Connection matrix cluster_sdp must have a size of shape (n_assets, n_assets)"
                )
        else:
            self._cluster_sdp = None

    @property
    def network_ip(self):
        return self._network_ip

    @network_ip.setter
    def network_ip(self, value: np.ndarray | pd.DataFrame | None):
        n = self.numassets
        if value is not None:
            if value.shape[1] == n:
                self._network_ip = value
                self.network_sdp = None
            else:
                raise ValueError(
                    "Connection matrix network_ip must have a n_assets columns"
                )
        else:
            self._network_ip = None

    @property
    def cluster_ip(self):
        return self._cluster_ip

    @cluster_ip.setter
    def cluster_ip(self, value: np.ndarray | pd.DataFrame | None):
        n = self.numassets
        if value is not None:
            if value.shape[1] == n:
                self._cluster_ip = value
                self.cluster_sdp = None
            else:
                raise ValueError(
                    "Connection matrix cluster_ip must have a n_assets columns"
                )
        else:
            self._cluster_ip = None

    @property
    def acentrality(self):
        return self._acentrality

    @acentrality.setter
    def acentrality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == self.numassets:
                self._acentrality = value
            else:
                raise ValueError(
                    "The matrix ainequality must have the same number of columns than number of assets."
                )
        else:
            self._acentrality = None

    @property
    def bcentrality(self):
        return self._bcentrality

    @bcentrality.setter
    def bcentrality(self, value: np.ndarray | pd.DataFrame | None):
        if value is not None:
            if value.shape[1] == 1:
                self._bcentrality = value
            else:
                raise NameError("The matrix binequality must have one column")
        else:
            self._bcentrality = None

    @property
    def alpha(self):
        return self._alpha

    @alpha.setter
    def alpha(self, value: float | None):
        if value is not None and not isinstance(value, float):
            raise TypeError("alpha must be a float between 0 and 1")
        elif isinstance(value, float):
            if not 1e-8 <= value <= 1 - 1e-8:
                raise ValueError("alpha must be a float between 0 and 1")
            else:
                self._alpha = value
        elif value is None:
            self._alpha = 0.05
        else:
            raise ValueError("alpha must be a float between 0 and 1")

    @property
    def beta(self):
        return self._beta

    @beta.setter
    def beta(self, value: float | None):
        if value is not None and not isinstance(value, float):
            raise TypeError("beta must be None or a float between 0 and 1")
        elif isinstance(value, float):
            if not 1e-8 <= value <= 1 - 1e-8:
                raise ValueError("beta must be None or a float between 0 and 1")
            else:
                self._beta = value
        elif value is None:
            self._beta = None
        else:
            raise ValueError("beta must be None or a float between 0 and 1")

    @property
    def tau(self):
        return self._tau

    @tau.setter
    def tau(self, value: float | None):
        if value is not None and not isinstance(value, float):
            raise TypeError("tau must be None or a float between 0 and 0.5")
        elif isinstance(value, float):
            if not 1e-8 <= value <= 0.5:
                raise ValueError("tau must be None or a float between 0 and 0.5")
            else:
                self._tau = value
        elif value is None:
            self._tau = 0.05
        else:
            raise ValueError("tau must be None or a float between 0 and 0.5")

    @property
    def kappa(self):
        return self._kappa

    @kappa.setter
    def kappa(self, value: float | None):
        if value is not None and not isinstance(value, float):
            raise TypeError("kappa must be a float between 0.0001 and 0.9999")
        elif isinstance(value, float):
            if not 0.0001 <= value <= 0.9999:
                raise ValueError("kappa must be a float between 0.0001 and 0.9999")
            else:
                self._kappa = value
        elif value is None:
            self._kappa = 0.3
        else:
            raise ValueError("kappa must be a float between 0.0001 and 0.9999")

    @property
    def kappa_g(self):
        return self._kappa_g

    @kappa_g.setter
    def kappa_g(self, value: float | None):
        if value is not None and not isinstance(value, float):
            raise TypeError("kappa_g must be None or a float")
        elif isinstance(value, float):
            if not 0.0001 <= value <= 0.9999:
                raise ValueError("kappa_g must be a float between 0.0001 and 0.9999")
            else:
                self._kappa_g = value
        elif value is None:
            self._kappa_g = None
        else:
            raise ValueError("kappa_g must be a float between 0.0001 and 0.9999")

    @property
    def p_em(self):
        return self._p_em

    @p_em.setter
    def p_em(self, value: int | None):
        if isinstance(value, int) and value >= 2:
            self._p_em = value
        elif value is None:
            self._p_em = 2
        else:
            raise ValueError(
                "p_em must be an integer higher equal than 2, values lower to 2 are setting to 2"
            )

    @property
    def p_esm(self):
        return self._p_esm

    @p_esm.setter
    def p_esm(self, value: int | None):
        if isinstance(value, int) and value >= 2:
            self._p_esm = value
        elif value is None:
            self._p_esm = 2
        else:
            raise ValueError(
                "p_esm must be an integer higher equal than 2, values lower to 2 are setting to 2"
            )

    def assets_stats(
        self,
        method_mu: str = "hist",
        method_cov: str = "hist",
        method_kurt: str | None = None,
        dict_mu: dict = {},
        dict_cov: dict = {},
        dict_kurt: dict = {},
    ):
        r"""
        Calculate the inputs that will be used by the optimization method when
        we select the input model='Classic'.

        Parameters
        ----------
        method_mu : str, optional
            The method used to estimate the expected returns.
            The default value is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'JS': James-Stein estimator. For more information see :cite:`a-Meucci2005` and :cite:`a-Feng2016`.
            - 'BS': Bayes-Stein estimator. For more information see :cite:`a-Jorion1986`.
            - 'BOP': BOP estimator. For more information see :cite:`a-Bodnar2019`.

        method_cov : str, optional
            The method used to estimate the covariance matrix.
            The default is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ledoit': use the Ledoit and Wolf Shrinkage method.
            - 'oas': use the Oracle Approximation Shrinkage method.
            - 'shrunk': use the basic Shrunk Covariance method.
            - 'gl': use the basic Graphical Lasso Covariance method.
            - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`a-jLogo`.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`a-Gerber2021`.
            - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`a-Gerber2021`.

        method_kurt : str, optional
            The method used to estimate the kurtosis square matrix:
            The default is None. Possible values are:

            - None: do not calculate kurtosis square matrix.
            - 'hist': use historical estimates. For more information see :cite:`a-Cajas4`.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`a-MLforAM`.

        dict_mu : dict
            Other variables related to the mean vector estimation method.
        dict_cov : dict
            Other variables related to the covariance estimation method.
        dict_kurt : dict
            Other variables related to the cokurtosis estimation method.

        See Also
        --------
        riskfolio.src.ParamsEstimation.mean_vector
        riskfolio.src.ParamsEstimation.covar_matrix
        riskfolio.src.ParamsEstimation.cokurt_matrix

        """

        self.mu = pe.mean_vector(self.returns, method=method_mu, **dict_mu)
        self.cov = pe.covar_matrix(self.returns, method=method_cov, **dict_cov)

        value = af.is_pos_def(self.cov, threshold=1e-6)
        for i in range(5):
            if value is False:
                try:
                    self.cov = af.cov_fix(self.cov, method="clipped", threshold=1e-8)
                    value = af.is_pos_def(self.cov, threshold=1e-8)
                    if value is True:
                        break
                except ValueError:
                    continue

        if value is False:
            print("You must convert self.cov to a positive definite matrix")

        if method_kurt is not None:
            if method_kurt == "semi":
                raise ValueError(
                    "method_kurt not support 'semi' value because semi cokurtosis matrix is calculated when cokurtosis matrix is calculated"
                )
            else:
                T, N = self.returns.shape
                self.L_2 = cf.duplication_elimination_matrix(N)
                self.D_2 = cf.duplication_matrix(N)
                self.S_2 = cf.duplication_summation_matrix(N)

                # Calculate cokurtosis matrix

                self.skew = cf.coskewness_matrix(self.returns)

                self.kurt = pe.cokurt_matrix(
                    self.returns, method=method_kurt, **dict_kurt
                )
                value = af.is_pos_def(self.kurt, threshold=1e-8)
                for i in range(5):
                    if value is False:
                        try:
                            self.kurt = af.cov_fix(
                                self.kurt, method="clipped", threshold=1e-8
                            )
                            value = af.is_pos_def(self.kurt, threshold=1e-8)
                            if value is True:
                                break
                        except ValueError:
                            continue

                if value is False:
                    print("You must convert self.kurt to a positive definite matrix")

                self.skurt = pe.cokurt_matrix(self.returns, method="semi")
                value = af.is_pos_def(self.skurt, threshold=1e-6)
                for i in range(5):
                    if value is False:
                        try:
                            self.skurt = af.cov_fix(
                                self.skurt, method="clipped", threshold=1e-8
                            )
                            value = af.is_pos_def(self.skurt, threshold=1e-8)
                            if value is True:
                                break
                        except ValueError:
                            continue

                if value is False:
                    print("You must convert self.skurt to a positive definite matrix")

        else:
            self.skew = None
            self.kurt = None
            self.skurt = None
            self.L_2 = None
            self.D_2 = None
            self.S_2 = None

    def blacklitterman_stats(
        self,
        P: ArrayLike,
        Q: ArrayLike,
        rf: float = 0,
        w: ArrayLike | None = None,
        delta: float | None = None,
        eq: bool = True,
        method_mu: str = "hist",
        method_cov: str = "hist",
        dict_mu: dict = {},
        dict_cov: dict = {},
    ):
        r"""
        Calculate the inputs that will be used by the optimization method when
        we select the input model='BL'.

        Parameters
        ----------
        P : array_like of shape (n_views, n_assets)
            Analyst's views matrix, can be relative or absolute.
        Q: array_like of shape (n_views, 1)
            Expected returns of analyst's views.
        delta: float
            Risk aversion factor. The default value is 1.
        rf: scalar, optional
            Risk free rate. The default is 0.
        w : array_like of shape (n_assets, 1)
            Weights matrix, where n_assets is the number of assets.
            The default is None.
        eq: bool, optional
            Indicates if use equilibrium or historical excess returns.
            The default is True.
        method_mu : str, optional
            The method used to estimate the expected returns.
            The default value is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'JS': James-Stein estimator. For more information see :cite:`a-Meucci2005` and :cite:`a-Feng2016`.
            - 'BS': Bayes-Stein estimator. For more information see :cite:`a-Jorion1986`.
            - 'BOP': BOP estimator. For more information see :cite:`a-Bodnar2019`.
        method_cov : str, optional
            The method used to estimate the covariance matrix.
            The default is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ledoit': use the Ledoit and Wolf Shrinkage method.
            - 'oas': use the Oracle Approximation Shrinkage method.
            - 'shrunk': use the basic Shrunk Covariance method.
            - 'gl': use the basic Graphical Lasso Covariance method.
            - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`a-jLogo`.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`a-Gerber2021`.
            - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`a-Gerber2021`.
        dict_mu : dict
            Other variables related to the mean vector estimation method.
        dict_cov : dict
            Other variables related to the covariance estimation method.

        See Also
        --------
        riskfolio.src.ParamsEstimation.black_litterman

        """
        X = self.returns

        if w is None:
            w_ = np.array(self.benchweights, ndmin=2)
        elif isinstance(w, (pd.Series, pd.DataFrame)):
            if w.shape[0] == self.numassets and w.shape[1] == 1:
                w_ = np.array(w, ndmin=2)
            elif w.shape[0] == 1 and w.shape[1] == self.numassets:
                w_ = np.array(w, ndmin=2).T
            else:
                raise ValueError("w must have a size of shape (n_assets,1)")
        else:
            raise TypeError("w must be a Series or DataFrame")

        if delta is None:
            a = np.array(self.mu, ndmin=2) @ w_
            delta = (a - rf) / (w_.T @ np.array(self.cov, ndmin=2) @ w_)
            delta = delta.item()

        mu, cov, w = pe.black_litterman(
            X=X,
            w=w_,
            P=P,
            Q=Q,
            delta=delta,
            rf=rf,
            eq=eq,
            method_mu=method_mu,
            method_cov=method_cov,
            dict_mu=dict_mu,
            dict_cov=dict_cov,
        )
        self.mu_bl = mu
        self.cov_bl = cov

        value = af.is_pos_def(self.cov_bl, threshold=1e-6)
        for i in range(5):
            if value is False:
                try:
                    self.cov_bl = af.cov_fix(
                        self.cov_bl, method="clipped", threshold=1e-6
                    )
                    value = af.is_pos_def(self.cov_bl, threshold=1e-6)
                    if value is True:
                        break
                except ValueError:
                    continue

        if value is False:
            print("You must convert self.cov_bl to a positive definite matrix")

    def factors_stats(
        self,
        method_mu: str = "hist",
        method_cov: str = "hist",
        method_kurt: str = "hist",
        B: pd.DataFrame | None = None,
        const: bool = True,
        higher_comoments: bool = False,
        dict_load: dict = {},
        dict_mu: dict = {},
        dict_cov: dict = {},
        dict_kurt: dict = {},
    ):
        r"""
        Calculate the inputs that will be used by the optimization method when
        we select the input model='FM'.

        Parameters
        ----------
        method_mu : str, optional
            The method used to estimate the expected returns.
            The default value is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'JS': James-Stein estimator. For more information see :cite:`a-Meucci2005` and :cite:`a-Feng2016`.
            - 'BS': Bayes-Stein estimator. For more information see :cite:`a-Jorion1986`.
            - 'BOP': BOP estimator. For more information see :cite:`a-Bodnar2019`.

        method_cov : str, optional
            The method used to estimate the covariance matrix.
            The default is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ledoit': use the Ledoit and Wolf Shrinkage method.
            - 'oas': use the Oracle Approximation Shrinkage method.
            - 'shrunk': use the basic Shrunk Covariance method.
            - 'gl': use the basic Graphical Lasso Covariance method.
            - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`a-jLogo`.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`a-Gerber2021`.
            - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`a-Gerber2021`.

        method_kurt : str, optional
            The method used to estimate the cokurtosis square matrix:
            The default is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'semi': use semi lower cokurtosis square matrix.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`b-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`b-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`b-MLforAM`.

        B : DataFrame of shape (n_assets, n_factors), optional
            Loadings matrix, where the number of rows represent the assets and the
            columns the risk factors. If is not specified, is estimated using
            stepwise regression. The default is None.
        const : bool, optional
            Indicate if the loadings matrix has a constant.
            The default is False.
        dict_load : dict
            Other variables related to the loadings matrix estimation.
        dict_mu : dict
            Other variables related to the mean vector estimation method.
        dict_cov : dict
            Other variables related to the covariance estimation method.
        dict_kurt : dict
            Other variables related to the cokurtosis estimation.

        See Also
        --------
        riskfolio.src.ParamsEstimation.forward_regression
        riskfolio.src.ParamsEstimation.backward_regression
        riskfolio.src.ParamsEstimation.loadings_matrix
        riskfolio.src.ParamsEstimation.risk_factors

        """
        X = self.factors
        Y = self.returns

        mu_f = pe.mean_vector(self.factors, method=method_mu, **dict_mu)
        cov_f = pe.covar_matrix(self.factors, method=method_cov, **dict_cov)

        self.mu_f = mu_f
        self.cov_f = cov_f

        value = af.is_pos_def(self.cov_f, threshold=1e-6)
        if value is False:
            try:
                self.cov = af.cov_fix(self.cov, method="clipped", threshold=1e-8)
                value = af.is_pos_def(self.cov, threshold=1e-8)
                if value is False:
                    print("You must convert self.cov to a positive definite matrix")
            except ValueError:
                print("You must convert self.cov to a positive definite matrix")

        if B is None:
            self.B = pe.loadings_matrix(X=X, Y=Y, **dict_load)
            const = True
            self.feature_selection = None
            self.n_components = 0.95
            if "feature_selection" in dict_load:
                if dict_load["feature_selection"] == "PCR":
                    self.feature_selection = "PCR"
            if "n_components" in dict_load:
                self.n_components = dict_load["n_components"]
        elif B is not None:
            self.B = B

        mu, cov, returns, B_, skew, kurt = pe.risk_factors(
            X=X,
            Y=Y,
            B=self.B,
            const=const,
            method_mu=method_mu,
            method_cov=method_cov,
            method_kurt=method_kurt,
            higher_comoments=higher_comoments,
            dict_mu=dict_mu,
            dict_cov=dict_cov,
            dict_kurt=dict_kurt,
        )

        self.mu_fm = mu
        self.cov_fm = cov
        self.skew_fm = skew
        self.kurt_fm = kurt
        self.returns_fm = returns

        if B_.shape[1] == len(self.factorslist):
            self.B = pd.DataFrame(B_, index=self.assetslist, columns=self.factorslist)
        else:
            self.B = pd.DataFrame(
                B_, index=self.assetslist, columns=["const"] + self.factorslist
            )

        value = af.is_pos_def(self.cov_fm, threshold=1e-6)
        for i in range(5):
            if value is False:
                try:
                    self.cov_fm = af.cov_fix(
                        self.cov_fm, method="clipped", threshold=1e-8
                    )
                    value = af.is_pos_def(self.cov_fm, threshold=1e-8)
                    if value is True:
                        break
                except ValueError:
                    continue

        if value is False:
            print("You must convert self.cov_fm to a positive definite matrix")

        if higher_comoments:
            value = af.is_pos_def(self.kurt_fm, threshold=1e-6)
            for i in range(5):
                if value is False:
                    try:
                        self.kurt_fm = af.cov_fix(
                            self.kurt_fm, method="clipped", threshold=1e-8
                        )
                        value = af.is_pos_def(self.kurt_fm, threshold=1e-8)
                        if value is True:
                            break
                    except ValueError:
                        continue

            if value is False:
                print("You must convert self.kurt_fm to a positive definite matrix")

    def blfactors_stats(
        self,
        flavor: str = "BLB",
        B: pd.DataFrame | None = None,
        P: ArrayLike | None = None,
        Q: ArrayLike | None = None,
        P_f: ArrayLike | None = None,
        Q_f: ArrayLike | None = None,
        rf: float = 0,
        w: ArrayLike | pd.Series | None = None,
        delta: float | None = None,
        eq: bool = True,
        const: bool = True,
        method_mu: str = "hist",
        method_cov: str = "hist",
        dict_load: dict = {},
        dict_mu: dict = {},
        dict_cov: dict = {},
    ):
        r"""
        Calculate the inputs that will be used by the optimization method when
        we select the input model='BL'.

        Parameters
        ----------
        flavor : str
            Model used, can be 'BLB' for Black Litterman Bayesian or 'ABL' for
            Augmented Black Litterman. The default value is 'BLB'.
        B : DataFrame of shape (n_assets, n_features)
            Loadings matrix. The default value is None.
        P : array_like of shape (n_views, n_assets)
            Analyst's views matrix, can be relative or absolute.
        Q: array_like of shape (n_views, 1)
            Expected returns of analyst's views.
        P_f : array_like of shape (n_views, n_assets)
            Analyst's factors views matrix, can be relative or absolute.
        Q_f: array_like of shape (n_views, 1)
            Expected returns of analyst's factors views.
        delta: float
            Risk aversion factor. The default value is 1.
        rf: float, optional
            Risk free rate. The default is 0.
        w : array_like of shape (n_assets, 1)
            Weights matrix, where n_assets is the number of assets.
            The default is None.
        eq: bool, optional
            Indicates if use equilibrium or historical excess returns.
            The default is True.
        const : bool, optional
            Indicate if the loadings matrix has a constant.
            The default is False.
        method_mu : str, optional
            The method used to estimate the expected returns.
            The default value is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'JS': James-Stein estimator. For more information see :cite:`a-Meucci2005` and :cite:`a-Feng2016`.
            - 'BS': Bayes-Stein estimator. For more information see :cite:`a-Jorion1986`.
            - 'BOP': BOP estimator. For more information see :cite:`a-Bodnar2019`.
        method_cov : str, optional
            The method used to estimate the covariance matrix:
            The default is 'hist'. Possible values are:

            - 'hist': use historical estimates.
            - 'ewma1'': use ewma with adjust=True, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ewma2': use ewma with adjust=False, see `EWM <https://pandas.pydata.org/pandas-docs/stable/user_guide/computation.html#exponentially-weighted-windows>`_ for more details.
            - 'ledoit': use the Ledoit and Wolf Shrinkage method.
            - 'oas': use the Oracle Approximation Shrinkage method.
            - 'shrunk': use the basic Shrunk Covariance method.
            - 'gl': use the basic Graphical Lasso Covariance method.
            - 'jlogo': use the j-LoGo Covariance method. For more information see: :cite:`a-jLogo`.
            - 'fixed': denoise using fixed method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'spectral': denoise using spectral method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'shrink': denoise using shrink method. For more information see chapter 2 of :cite:`a-MLforAM`.
            - 'gerber1': use the Gerber statistic 1. For more information see: :cite:`a-Gerber2021`.
            - 'gerber2': use the Gerber statistic 2. For more information see: :cite:`a-Gerber2021`.
        dict_load : dict
            Other variables related to the loadings matrix estimation.
        dict_mu : dict
            Other variables related to the mean vector estimation method.
        dict_cov : dict
            Other variables related to the covariance estimation method.

        See Also
        --------
        riskfolio.src.ParamsEstimation.augmented_black_litterman
        riskfolio.src.ParamsEstimation.black_litterman_bayesian

        """
        X = self.returns
        F = self.factors

        if w is None:
            w_ = np.array(self.benchweights, ndmin=2)
        elif isinstance(w, (pd.Series, pd.DataFrame)):
            if w.shape[0] == self.numassets and w.shape[1] == 1:
                w_ = np.array(w, ndmin=2)
            elif w.shape[0] == 1 and w.shape[1] == self.numassets:
                w_ = np.array(w, ndmin=2).T
            else:
                raise ValueError("w must have a size of shape (n_assets,1)")
        else:
            raise TypeError("w must be a Series or DataFrame")

        if delta is None:
            a = np.array(self.mu, ndmin=2) @ w_
            delta = (a - rf) / (w_.T @ np.array(self.cov, ndmin=2) @ w_)
            delta = delta.item()

        if B is None:
            self.B = pe.loadings_matrix(X=F, Y=X, **dict_load)
            const = True
        elif B is not None:
            self.B = B

        if flavor == "BLB":
            mu, cov, w = pe.black_litterman_bayesian(
                X=X,
                F=F,
                B=self.B,
                P_f=P_f,
                Q_f=Q_f,
                delta=delta,
                rf=rf,
                const=const,
                method_mu=method_mu,
                method_cov=method_cov,
                dict_mu=dict_mu,
                dict_cov=dict_cov,
            )

        elif flavor == "ABL":
            mu, cov, w = pe.augmented_black_litterman(
                X=X,
                w=w_,
                F=F,
                B=self.B,
                P=P,
                Q=Q,
                P_f=P_f,
                Q_f=Q_f,
                delta=delta,
                rf=rf,
                eq=eq,
                const=const,
                method_mu=method_mu,
                method_cov=method_cov,
                dict_mu=dict_mu,
                dict_cov=dict_cov,
            )

        self.mu_bl_fm = mu
        self.cov_bl_fm = cov

        value = af.is_pos_def(self.cov_bl_fm, threshold=1e-6)
        for i in range(5):
            if value is False:
                try:
                    self.cov_bl_fm = af.cov_fix(
                        self.cov_bl_fm, method="clipped", threshold=1e-8
                    )
                    value = af.is_pos_def(self.cov_bl_fm, threshold=1e-8)
                    if value is True:
                        break
                except ValueError:
                    continue

        if value is False:
            print("You must convert self.cov_bl_fm to a positive definite matrix")

    def entropy_pooling_stats(
        self,
        P_eq: ArrayLike = None,
        Q_eq: ArrayLike = None,
        P_in: ArrayLike = None,
        Q_in: ArrayLike = None,
        prior: ArrayLike | None = None,
        tail_views: pd.DataFrame | None = None,
        higher_comoments: bool = False,
        solver: str = "CLARABEL",
    ):
        r"""
        Calculate the inputs that will be used by the optimization method when
        we select the input model='EP'.

        Parameters
        ----------
        P_eq : array_like, optional
            Matrix P of views that can be expressed as equality constraints. Supply together
            with Q_eq.
        Q_eq : array_like, optional
            Matrix Q of views that can be expressed as equality constraints. Supply together
            with P_eq.
        P_in : array_like, optional
            Matrix P of views that can be expressed as inequality constraints. Supply together
            with Q_in.
        Q_in : array_like, optional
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
            - Value: (float) is the value of the view.
            - Alpha: (float) is the significance level of the tail risk measure.
            - Kappa: (float) is the deformation parameter of the RLVaR view.

        higher_comoments : bool, optional
            If True, calculate coskewness tensor and cokurtosis square matrix.
        solver : str, optional
            CVXPY solver used to solve the Entropy Pooling problem. The default is
            'CLARABEL'.

        See Also
        --------
        riskfolio.src.ParamsEstimation.entropy_pooling

        """

        mu_ep, cov_ep, skew_ep, kurt_ep, probs = pe.entropy_pooling(
            self.returns,
            P_eq=P_eq,
            Q_eq=Q_eq,
            P_in=P_in,
            Q_in=Q_in,
            prior=prior,
            tail_views=tail_views,
            higher_comoments=higher_comoments,
            solver=solver,
        )

        self.mu_ep = mu_ep
        self.cov_ep = cov_ep
        self.skew_ep = skew_ep
        self.kurt_ep = kurt_ep
        self.probs = probs

    def wc_stats(
        self,
        box: str = "s",
        ellip: str = "s",
        q: float = 0.05,
        n_sim: int = 3000,
        window: int = 3,
        diag: bool = False,
        threshold: float = 1e-15,
        dmu: float = 0.1,
        dcov: float = 0.1,
        method_k_mu: str | int | float = "normal",
        method_k_sigma: str | int | float = "normal",
        seed: int = 0,
    ):
        r"""
        Calculate the inputs that will be used by the wc_optimization method.

        Parameters
        ----------
        box : string
            The method used to estimate the box uncertainty sets. The default is 's'. Possible values are:

            - 's': stationary bootstrapping method.
            - 'c': circular bootstrapping method.
            - 'm': moving bootstrapping method.
            - 'n': assuming normal returns to calculate confidence levels.
            - 'd': delta method, this method increase and decrease by a percentage.

        ellip : string
            The method used to estimate the elliptical uncertainty sets. The default is 's'. Possible values are:

            - 's': stationary bootstrapping method.
            - 'c': circular bootstrapping method.
            - 'm': moving bootstrapping method.
            - 'n': assuming normal returns to calculate confidence levels.

        q : scalar
            Significance level of the selected bootstrapping method.
            The default is 0.05.
        n_sim : scalar
            Number of simulations of the bootstrapping method.
            The default is 3000.
        window:
            Block size of the bootstrapping method. Must be greather than 1
            and lower than the n_samples - n_features + 1
            The default is 3.
        diag: bool
            If consider only the main diagonal of covariance matrices of estimation
            errors following :cite:`a-fabozzi2007robust`. The default is False.
        threshold: float
            Parameter used to fix covariance matrices in case they are not positive semidefinite.
            The default is 1e-10.
        dmu : scalar
            Percentage used by delta method to increase and decrease the mean vector in box constraints.
            The default is 0.1.
        dcov : scalar
            Percentage used by delta method to increase and decrease the covariance matrix in box constraints.
            The default is 0.1.
        method_k_mu : string or int or float
            Method used to calculate the distance parameter of the elliptical uncertainty set of the mean.
            The default is 'normal'. Possible values are:

            - 'normal': assumes normal distribution of returns. Uses a bootstrapping method. :cite:`a-Yang2019` and :cite:`a-Tutuncu2004` .
            - 'general': for any possible distribution of returns. Uses the ratio √((1-q)/q). :cite:`a-Fabozzi` and :cite:`a-ElGhaoui2003`.
            - int or float value: we can use a custom distance parameter, that following lobo could be 1 or a near parameter. :cite:`a-Lobo`.

        method_k_sigma : string or int or float
            Method used to calculate the distance parameter of the elliptical uncertainty set of the covariance matrix.
            The default is 'normal'. Possible values are:

            - 'normal': assumes normal distribution of returns. Uses a bootstrapping method. :cite:`a-Yang2019` and :cite:`a-Tutuncu2004` .
            - 'general': for any possible distribution of returns. Uses the ratio √((1-q)/q). :cite:`a-Fabozzi` and :cite:`a-ElGhaoui2003`.
            - float value: we can use a custom distance parameter, that following lobo could be 1 or a near parameter. :cite:`a-Lobo`.

        seed: int
            Seed used to generate the boostrapping sample. The defailt is 0.

        See Also
        --------
        riskfolio.src.ParamsEstimation.bootstrapping

        """

        if box not in list("scmdn"):
            raise ValueError("box only can be 's', 'c', 'm', 'd' or 'n'")
        if ellip not in list("scmn"):
            raise ValueError("box only can be 's', 'c', 'm' or 'n'")

        X = self.returns

        if box == "s":
            mu_l, mu_u, cov_l, cov_u, _, _, _, _ = pe.bootstrapping(
                X,
                kind="stationary",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
            d_mu = (mu_u - mu_l) / 2
        elif box == "c":
            mu_l, mu_u, cov_l, cov_u, _, _, _, _ = pe.bootstrapping(
                X,
                kind="circular",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
            d_mu = (mu_u - mu_l) / 2
        elif box == "m":
            mu_l, mu_u, cov_l, cov_u, _, _, _, _ = pe.bootstrapping(
                X,
                kind="moving",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
            d_mu = (mu_u - mu_l) / 2
        elif box == "n":
            mu_l, mu_u, cov_l, cov_u, _, _, _, _ = pe.normal_simulation(
                X, q=q, n_sim=n_sim, diag=diag, threshold=threshold, seed=seed
            )
            d_mu = (mu_u - mu_l) / 2
        elif box == "d":
            cols = X.columns.tolist()
            mu = X.mean().to_frame().T
            cov = X.cov()
            d_mu = dmu * np.abs(mu)
            cov_l = cov - dcov * np.abs(cov)
            cov_u = cov + dcov * np.abs(cov)
            d_mu = pd.DataFrame(d_mu, index=[0], columns=cols)
            cov_l = pd.DataFrame(cov_l, index=cols, columns=cols)
            cov_u = pd.DataFrame(cov_u, index=cols, columns=cols)

        if ellip == "s":
            _, _, _, _, cov_mu, cov_sigma, k_mu, k_sigma = pe.bootstrapping(
                X,
                kind="stationary",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
        elif ellip == "c":
            _, _, _, _, cov_mu, cov_sigma, k_mu, k_sigma = pe.bootstrapping(
                X,
                kind="circular",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
        elif ellip == "m":
            _, _, _, _, cov_mu, cov_sigma, k_mu, k_sigma = pe.bootstrapping(
                X,
                kind="moving",
                q=q,
                n_sim=n_sim,
                window=window,
                diag=diag,
                threshold=threshold,
                seed=seed,
            )
        elif ellip == "n":
            _, _, _, _, cov_mu, cov_sigma, k_mu, k_sigma = pe.normal_simulation(
                X, q=q, n_sim=n_sim, diag=diag, threshold=threshold, seed=seed
            )

        self.cov_l = cov_l
        self.cov_u = cov_u
        self.cov_mu = cov_mu
        self.cov_sigma = cov_sigma
        self.d_mu = d_mu

        if method_k_mu == "normal":
            self.k_mu = k_mu
        elif method_k_mu == "general":
            self.k_mu = np.sqrt((1 - q) / q)
        elif isinstance(
            method_k_mu, (int, float, np.integer, np.floating)
        ) and not isinstance(method_k_mu, bool):
            self.k_mu = float(method_k_mu)
        else:
            raise ValueError(
                "The only available values of parameter method_k_mu are "
                "'normal', 'general', or an int or float number"
            )

        if method_k_sigma == "normal":
            self.k_sigma = k_sigma
        elif method_k_sigma == "general":
            self.k_sigma = np.sqrt((1 - q) / q)
        elif isinstance(
            method_k_sigma, (int, float, np.integer, np.floating)
        ) and not isinstance(method_k_sigma, bool):
            self.k_sigma = float(method_k_sigma)
        else:
            raise ValueError(
                "The only available values of parameter method_k_sigma are "
                "'normal', 'general', or an int or float number"
            )

    def optimization(
        self,
        model: str = "Classic",
        rm: str = "MV",
        obj: str = "Sharpe",
        kelly: str | None = None,
        rf: float = 0,
        l: float = 2,
        hist: bool = True,
    ):
        r"""
        This method that calculates the optimal portfolio according to the
        optimization model selected by the user. The general problem that
        solves is:

        .. math::
            \begin{align}
            \underset{w}{\text{optimize}} & \quad F(w)\\
            \text{s. t.} & \quad Aw \leq b\\
            & \quad A RC(w) \leq b \sigma^{2}(w)\\
            & \quad \phi_{i}(w) \leq c_{i}\\
            \end{align}

        Where:

        :math:`F(w)` is the objective function.

        :math:`Aw \leq b` is a set of linear constraints on asset weights.

        :math:`A RC(w) \leq b \sigma^{2}(w)` is a set of linear risk contribution constraints for variance.

        :math:`\phi_{i}(w) \leq c_{i}` are constraints on maximum values of
        several risk measures.

        Parameters
        ----------
        model : str can be {'Classic', 'BL', 'FM', 'BL_FM', 'EP'}
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': use estimates of expected return vector and covariance matrix that depends on historical data.
            - 'BL': use estimates of expected return vector and covariance matrix based on the Black Litterman model.
            - 'FM': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on a Risk Factor model specified by the user.
            - 'BL_FM': use estimates of expected return vector and covariance matrix based on Black Litterman applied to a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        rm : str, optional
            The risk measure used to optimize the portfolio.
            The default is 'MV'. Possible values are:

            - 'MV': Standard Deviation.
            - 'KT': Square Root of Kurtosis. It is recommended to use this risk measure with MOSEK solver.
            - 'EM': p_em Root of Even Moment of order 2 * p_em.
            - 'MAD': Mean Absolute Deviation.
            - 'GMD': Gini Mean Difference.
            - 'MSV': Semi Standard Deviation.
            - 'SKT': Square Root of Semi Kurtosis. It is recommended to use this risk measure with MOSEK solver.
            - 'ESM': p_esm Root of Even Semi Moment of order 2 * p_esm.
            - 'FLPM': First Lower Partial Moment (Omega Ratio).
            - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
            - 'EXPT': Expectile.
            - 'CVaR': Conditional Value at Risk.
            - 'TG': Tail Gini.
            - 'EVaR': Entropic Value at Risk. It is recommended to use this risk measure with MOSEK solver.
            - 'RLVaR': Relativistic Value at Risk. It is recommended to use this risk measure with MOSEK solver.
            - 'WR': Worst Realization (Minimax).
            - 'RG': Range of returns.
            - 'CVRG': CVaR range of returns.
            - 'TGRG': Tail Gini range of returns.
            - 'EVRG': EVaR range of returns. It is recommended to use this risk measure with MOSEK solver.
            - 'RVRG': RLVaR range of returns. It is recommended to use this risk measure with MOSEK solver.
            - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
            - 'ADD': Average Drawdown of uncompounded cumulative returns.
            - 'EDD': Expectile of Drawdowns of uncompounded cumulative returns.
            - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
            - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with MOSEK solver.
            - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with MOSEK solver.
            - 'UCI': Ulcer Index of uncompounded cumulative returns.

        obj : str can be {'MinRisk', 'Utility', 'Sharpe' or 'MaxRet'}.
            Objective function of the optimization model.
            The default is 'Sharpe'. Possible values are:

            - 'MinRisk': Minimize the selected risk measure.
            - 'Utility': Maximize the Utility function :math:`\mu w - l \phi_{i}(w)`.
            - 'Sharpe': Maximize the risk adjusted return ratio based on the selected risk measure.
            - 'MaxRet': Maximize the expected return of the portfolio.

        kelly : str, optional
            Method used to calculate mean return. Possible values are: None for
            arithmetic mean return, "approx" for approximate mean logarithmic
            return using first and second moment and "exact" for mean logarithmic
            return. The default is None.
        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            The default is 0.
        l : scalar, optional
            Risk aversion factor of the 'Utility' objective function.
            The default is 2.
        hist : bool, optional
            Indicate what kind of returns are used to calculate risk measures
            that depends on scenarios (All except 'MV' risk measure).
            If model = 'BL', True means historical covariance and returns and
            False Black Litterman covariance and historical returns.
            If model = 'FM', True means historical covariance and returns and
            False Risk Factor model for covariance and returns.
            If model = 'BL_FM', True means historical covariance and returns,
            False Black Litterman with Risk Factor model for covariance and
            Risk Factor model for returns, and '2' Risk Factor model for
            covariance and returns. The default is True.

        Returns
        -------
        optimal : DataFrame
            The weights of optimal portfolio.

        """

        # General model Variables

        mu = None
        sigma = None
        kurt = None
        returns = None
        probs = None
        if model == "Classic":
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
            if self.kurt is not None:
                kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_fm, ndmin=2)
                if self.kurt_fm is not None:
                    kurt = np.array(self.kurt_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                if self.kurt is not None:
                    kurt = np.array(self.kurt, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
        elif model == "BL":
            mu = np.array(self.mu_bl, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_bl, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
            if self.kurt is not None:
                kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "BL_FM":
            mu = np.array(self.mu_bl_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_bl_fm, ndmin=2)
                if self.kurt_fm is not None:
                    kurt = np.array(self.kurt_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                if self.kurt is not None:
                    kurt = np.array(self.kurt, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
            elif hist == 2:
                sigma = np.array(self.cov_fm, ndmin=2)
                if self.kurt_fm is not None:
                    kurt = np.array(self.kurt_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_ep, ndmin=2)
                if self.kurt_ep is not None:
                    kurt = np.array(self.kurt_ep, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                if self.kurt is not None:
                    kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
            probs = np.array(self.probs, ndmin=2)
        else:
            raise ValueError(
                "Parameter model does not support the value '" + model + "'"
            )

        if obj not in ["MinRisk", "Utility", "Sharpe", "MaxRet"]:
            raise ValueError("Parameter obj does not support the value '" + obj + "'")
        if rm not in rmeasures:
            raise ValueError("Parameter rm does not support the value '" + rm + "'")

        # General Model Variables

        returns = np.array(returns, ndmin=2)
        T, N = returns.shape
        onesvec = np.ones((T, 1))
        if probs is None:
            probs = onesvec / T
        w = cp.Variable((N, 1))
        k = cp.Variable((1, 1))
        rf0 = rf
        gr = cp.Variable((T, 1))

        constraints = []

        # SDP Model Variables

        sdpmodel = False
        if rm in ["KT", "SKT"]:
            sdpmodel = True
        elif (
            kurt is not None
            or self.skurt is not None
            or self.network_sdp is not None
            or self.cluster_sdp is not None
            or (self.arcinequality is not None and self.brcinequality is not None)
        ):
            sdpmodel = True
        elif self.upperkt is not None or self.upperskt is not None:
            sdpmodel = True

        if sdpmodel:
            W = cp.Variable((N, N), symmetric=True)
            M1 = cp.vstack([W, w.T])
            if obj == "Sharpe":
                M2 = cp.vstack([w, k])
            else:
                M2 = cp.vstack([w, np.ones((1, 1))])
            M3 = cp.hstack([M1, M2])
            sdpconstraints = [M3 >> 0]

        # MV Model Variables

        penalty_factor = cp.Constant(0)
        if (
            self.network_sdp is None
            and self.cluster_sdp is None
            and (self.arcinequality is None and self.brcinequality is None)
        ):
            g = cp.Variable(nonneg=True)
            G = sqrtm(sigma)
            risk1 = g**2
            devconstraints = [cp.SOC(g, G.T @ w)]
        elif (
            self.network_sdp is not None
            or self.cluster_sdp is not None
            or (self.arcinequality is not None and self.brcinequality is not None)
        ):
            risk1 = cp.trace(sigma @ W)
            devconstraints = []
            if rm != "MV" and self.upperdev is None:
                penalty_factor = self.graph_penalty * cp.trace(W)

        # Return Variables

        if model == "Classic":
            if kelly == "exact":
                if obj == "Sharpe":
                    ret = 1 / T * cp.sum(gr)
                else:
                    ret = 1 / T * cp.sum(cp.log(1 + returns @ w))
            elif kelly == "approx":
                if obj == "Sharpe":
                    ret = mu @ w - 0.5 * cp.quad_over_lin(g, k)
                else:
                    ret = mu @ w - 0.5 * g**2
            elif kelly is None:
                ret = mu @ w
        else:
            ret = mu @ w

        # MAD Model Variables

        madmodel = False
        Y = cp.Variable((T, 1))
        Rc = returns - np.repeat(mu, T, axis=0)
        risk2 = probs.T @ Y
        madconstraints = [Y * 1000 >= -Rc @ w * 1000, Y * 1000 >= 0]

        # Semi Variance Model Variables

        risk3 = cp.pnorm(cp.multiply(probs**0.5, Y), p=2) * cp.sqrt(T / (T - 1))

        # CVaR Model Variables

        cvarmodel = False
        VaR_1 = cp.Variable((1, 1))
        alpha = self.alpha
        X = returns @ w
        Z1 = cp.Variable((T, 1))
        CVaR_L = VaR_1 + 1 / alpha * probs.T @ Z1
        risk4 = CVaR_L
        cvarconstraints = [Z1 * 1000 >= 0, Z1 * 1000 >= -X * 1000 - VaR_1 * 1000]

        # Worst Realization (Minimax) Model Variables

        wrmodel = False
        M_L = cp.Variable((1, 1))
        risk5 = M_L
        wrconstraints = [-X <= M_L]

        # Lower Partial Moment Variables

        lpmmodel = False
        lpm = cp.Variable((T, 1))
        lpmconstraints = [lpm * 1000 >= 0]

        if obj == "Sharpe":
            lpmconstraints += [lpm * 1000 >= rf0 * k * 1000 - X * 1000]
        else:
            lpmconstraints += [lpm * 1000 >= rf0 * 1000 - X * 1000]

        # First Lower Partial Moment (Omega) Model Variables

        risk6 = probs.T @ lpm

        # Second Lower Partial Moment (Sortino) Model Variables

        risk7 = cp.pnorm(cp.multiply(probs**0.5, lpm), p=2) * np.sqrt(T / (T - 1))

        # Drawdown Model Variables

        drawdown = False
        U = cp.Variable((T + 1, 1))
        ddconstraints = [
            U[1:] * 1000 >= U[:-1] * 1000 - X * 1000,
            U[1:] * 1000 >= 0,
            U[0] * 1000 == 0,
        ]

        # Maximum Drawdown Model Variables

        MDD = cp.Variable((1, 1))
        risk8 = MDD
        mddconstraints = [MDD >= U[1:]]

        # Average Drawdown Model Variables

        risk9 = probs.T @ U[1:]

        # Conditional Drawdown Model Variables

        DaR = cp.Variable((1, 1))
        Zd1 = cp.Variable((T, 1))
        risk10 = DaR + 1 / alpha * probs.T @ Zd1
        cdarconstraints = [
            Zd1 * 1000 >= U[1:] * 1000 - DaR * 1000,
            Zd1 * 1000 >= 0,
        ]

        # Ulcer Index Model Variables

        risk11 = cp.pnorm(cp.multiply(probs**0.5, U[1:]) * 1000, p=2)

        # Entropic Value at Risk Model Variables

        t1 = cp.Variable((1, 1))
        s1 = cp.Variable((1, 1), nonneg=True)
        u1 = cp.Variable((T, 1))
        EVaR_L = t1 + s1 * np.log(1 / alpha)
        risk12 = EVaR_L
        evarmodel = False

        if obj == "Sharpe":
            evarconstraints = [probs.T @ u1 * 1000 <= s1 * 1000]
            evarconstraints += [
                cp.ExpCone(-X * 1000 - t1 * 1000, onesvec @ s1 * 1000, u1 * 1000)
            ]
        else:
            evarconstraints = [probs.T @ u1 <= s1]
            evarconstraints += [cp.ExpCone(-X - t1, onesvec @ s1, u1)]

        # Entropic Drawdown at Risk Model Variables

        t2 = cp.Variable((1, 1))
        s2 = cp.Variable((1, 1), nonneg=True)
        u2 = cp.Variable((T, 1))
        risk13 = t2 + s2 * np.log(1 / alpha)

        if obj == "Sharpe":
            edarconstraints = [probs.T @ u2 * 1000 <= s2 * 1000]
            edarconstraints += [
                cp.ExpCone(
                    U[1:] * 1000 - t2 * 1000,
                    onesvec @ s2 * 1000,
                    u2 * 1000,
                )
            ]
        else:
            edarconstraints = [probs.T @ u2 <= s2]
            edarconstraints += [cp.ExpCone(U[1:] - t2, onesvec @ s2, u2)]

        # Gini Mean Difference Model Variables

        if probs is None:
            p_1, p_2, p_3, p_4, p_5 = self.p_1, self.p_2, self.p_3, self.p_4, self.p_5

            t5 = cp.Variable((1, 1))
            nu5 = cp.Variable((T, 1), nonneg=True)
            eta5 = cp.Variable((T, 1), nonneg=True)

            epsilon51 = cp.Variable((T, 1))
            psi51 = cp.Variable((T, 1))
            Z51 = cp.Variable((1, 1))
            Y51 = cp.Variable((1, 1), nonneg=True)

            epsilon52 = cp.Variable((T, 1))
            psi52 = cp.Variable((T, 1))
            Z52 = cp.Variable((1, 1))
            Y52 = cp.Variable((1, 1), nonneg=True)

            epsilon53 = cp.Variable((T, 1))
            psi53 = cp.Variable((T, 1))
            Z53 = cp.Variable((1, 1))
            Y53 = cp.Variable((1, 1), nonneg=True)

            epsilon54 = cp.Variable((T, 1))
            psi54 = cp.Variable((T, 1))
            Z54 = cp.Variable((1, 1))
            Y54 = cp.Variable((1, 1), nonneg=True)

            epsilon55 = cp.Variable((T, 1))
            psi55 = cp.Variable((T, 1))
            Z55 = cp.Variable((1, 1))
            Y55 = cp.Variable((1, 1), nonneg=True)

            gmd_w = -owa.owa_gmd(T)

            c51 = gmd_w.sum()
            c52 = gmd_w.min()
            c53 = gmd_w.max()
            d51 = norm(gmd_w.flatten(), ord=p_1)
            d52 = norm(gmd_w.flatten(), ord=p_2)
            d53 = norm(gmd_w.flatten(), ord=p_3)
            d54 = norm(gmd_w.flatten(), ord=p_4)
            d55 = norm(gmd_w.flatten(), ord=p_5)

            risk14 = (
                c51 * t5
                - c52 * cp.sum(nu5)
                + d51 * Y51
                + d52 * Y52
                + d53 * Y53
                + d54 * Y54
                + d55 * Y55
                + c53 * cp.sum(eta5)
            )

            gmdconstraints = [
                X
                + t5
                - nu5
                + eta5
                - epsilon51
                - epsilon52
                - epsilon53
                - epsilon54
                - epsilon55
                == 0,
                Z51 + Y51 == cp.sum(psi51),
                Z52 + Y52 == cp.sum(psi52),
                Z53 + Y53 == cp.sum(psi53),
                Z54 + Y54 == cp.sum(psi54),
                Z55 + Y55 == cp.sum(psi55),
                cp.PowCone3D(
                    -Z51 * p_1 * onesvec, psi51 * p_1 / (p_1 - 1), epsilon51, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z52 * p_2 * onesvec, psi52 * p_2 / (p_2 - 1), epsilon52, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z53 * p_3 * onesvec, psi53 * p_3 / (p_3 - 1), epsilon53, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z54 * p_4 * onesvec, psi54 * p_4 / (p_4 - 1), epsilon54, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z55 * p_5 * onesvec, psi55 * p_5 / (p_5 - 1), epsilon55, 1 / p_5
                ),
            ]
        else:
            alphas5 = np.arange(1, self.m_cvars + 1) / self.m_cvars
            weights5 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights5[i] = 2 * (i + 1) / self.m_cvars**2
            weights5[-1] = 1 / self.m_cvars

            t5 = cp.Variable((self.m_cvars, 1))
            Z5 = cp.Variable((T, self.m_cvars))
            gmdconstraints = [Z5 * 1000 >= 0]

            risk14 = 2 * mu @ w
            for i in range(self.m_cvars):
                risk14 += (
                    (t5[i, 0] + 1 / alphas5[i] * probs.T @ Z5[:, i : i + 1])
                    * weights5[i]
                    * 2
                )
                gmdconstraints += [
                    Z5[:, i : i + 1] * 1000 >= -X * 1000 - t5[i, 0] * 1000
                ]

        # Tail Gini Model Variables

        tgmodel = False
        if probs is None:
            t6 = cp.Variable((1, 1))
            nu6 = cp.Variable((T, 1), nonneg=True)
            eta6 = cp.Variable((T, 1), nonneg=True)

            epsilon61 = cp.Variable((T, 1))
            psi61 = cp.Variable((T, 1))
            Z61 = cp.Variable((1, 1))
            Y61 = cp.Variable((1, 1), nonneg=True)

            epsilon62 = cp.Variable((T, 1))
            psi62 = cp.Variable((T, 1))
            Z62 = cp.Variable((1, 1))
            Y62 = cp.Variable((1, 1), nonneg=True)

            epsilon63 = cp.Variable((T, 1))
            psi63 = cp.Variable((T, 1))
            Z63 = cp.Variable((1, 1))
            Y63 = cp.Variable((1, 1), nonneg=True)

            epsilon64 = cp.Variable((T, 1))
            psi64 = cp.Variable((T, 1))
            Z64 = cp.Variable((1, 1))
            Y64 = cp.Variable((1, 1), nonneg=True)

            epsilon65 = cp.Variable((T, 1))
            psi65 = cp.Variable((T, 1))
            Z65 = cp.Variable((1, 1))
            Y65 = cp.Variable((1, 1), nonneg=True)

            a_sim = self.a_sim
            tg_w = -owa.owa_tg(T, alpha=alpha, a_sim=a_sim)

            c61 = tg_w.sum()
            c62 = tg_w.min()
            c63 = tg_w.max()
            d61 = norm(tg_w.flatten(), ord=p_1)
            d62 = norm(tg_w.flatten(), ord=p_2)
            d63 = norm(tg_w.flatten(), ord=p_3)
            d64 = norm(tg_w.flatten(), ord=p_4)
            d65 = norm(tg_w.flatten(), ord=p_5)

            TG_L = (
                c61 * t6
                - c62 * cp.sum(nu6)
                + d61 * Y61
                + d62 * Y62
                + d63 * Y63
                + d64 * Y64
                + d65 * Y65
                + c63 * cp.sum(eta6)
            )
            risk15 = TG_L

            tgconstraints = [
                X * 100
                + t6 * 100
                - nu6 * 100
                + eta6 * 100
                - epsilon61 * 100
                - epsilon62 * 100
                - epsilon63 * 100
                - epsilon64 * 100
                - epsilon65 * 100
                == 0,
                Z61 + Y61 == cp.sum(psi61),
                Z62 + Y62 == cp.sum(psi62),
                Z63 + Y63 == cp.sum(psi63),
                Z64 + Y64 == cp.sum(psi64),
                Z65 + Y65 == cp.sum(psi65),
                cp.PowCone3D(
                    -Z61 * p_1 * onesvec, psi61 * p_1 / (p_1 - 1), epsilon61, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z62 * p_2 * onesvec, psi62 * p_2 / (p_2 - 1), epsilon62, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z63 * p_3 * onesvec, psi63 * p_3 / (p_3 - 1), epsilon63, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z64 * p_4 * onesvec, psi64 * p_4 / (p_4 - 1), epsilon64, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z65 * p_5 * onesvec, psi65 * p_5 / (p_5 - 1), epsilon65, 1 / p_5
                ),
            ]
        else:
            alphas6 = np.arange(1, self.m_cvars + 1) * alpha / self.m_cvars
            weights6 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights6[i] = 2 * (i + 1) / self.m_cvars**2
            weights6[-1] = 1 / self.m_cvars

            t6 = cp.Variable((self.m_cvars, 1))
            Z6 = cp.Variable((T, self.m_cvars))
            tgconstraints = [Z6 * 1000 >= 0]

            TG_L = 0
            for i in range(self.m_cvars):
                TG_L += (
                    t6[i, 0] + 1 / alphas6[i] * probs.T @ Z6[:, i : i + 1]
                ) * weights6[i]
                tgconstraints += [
                    Z6[:, i : i + 1] * 1000 >= -X * 1000 - t6[i, 0] * 1000
                ]
            risk15 = TG_L

        # Range Model Variables

        M_G = cp.Variable((1, 1))
        risk16 = M_L - M_G
        rgconstraints = [-X >= M_G]

        # CVaR Range Model Variables

        VaR_2 = cp.Variable((1, 1))
        Z2 = cp.Variable((T, 1))

        if self.beta is None:
            beta = alpha
        else:
            beta = self.beta

        CVaR_G = VaR_2 + 1 / beta * probs.T @ Z2
        risk17 = CVaR_L - CVaR_G
        cvrgconstraints = [Z2 * 1000 <= 0, Z2 * 1000 <= -X * 1000 - VaR_2 * 1000]

        # Tail Gini Range Model Variables

        if probs is None:
            t7 = cp.Variable((1, 1))
            nu7 = cp.Variable((T, 1), nonneg=True)
            eta7 = cp.Variable((T, 1), nonneg=True)

            epsilon71 = cp.Variable((T, 1))
            psi71 = cp.Variable((T, 1))
            Z71 = cp.Variable((1, 1))
            Y71 = cp.Variable((1, 1), nonneg=True)

            epsilon72 = cp.Variable((T, 1))
            psi72 = cp.Variable((T, 1))
            Z72 = cp.Variable((1, 1))
            Y72 = cp.Variable((1, 1), nonneg=True)

            epsilon73 = cp.Variable((T, 1))
            psi73 = cp.Variable((T, 1))
            Z73 = cp.Variable((1, 1))
            Y73 = cp.Variable((1, 1), nonneg=True)

            epsilon74 = cp.Variable((T, 1))
            psi74 = cp.Variable((T, 1))
            Z74 = cp.Variable((1, 1))
            Y74 = cp.Variable((1, 1), nonneg=True)

            epsilon75 = cp.Variable((T, 1))
            psi75 = cp.Variable((T, 1))
            Z75 = cp.Variable((1, 1))
            Y75 = cp.Variable((1, 1), nonneg=True)

            if self.b_sim is None:
                b_sim = a_sim
            else:
                b_sim = self.b_sim

            tgrg_w = -owa.owa_tg(T, alpha=beta, a_sim=b_sim)

            c71 = tgrg_w.sum()
            c72 = tgrg_w.min()
            c73 = tgrg_w.max()
            d71 = norm(tgrg_w.flatten(), ord=p_1)
            d72 = norm(tgrg_w.flatten(), ord=p_2)
            d73 = norm(tgrg_w.flatten(), ord=p_3)
            d74 = norm(tgrg_w.flatten(), ord=p_4)
            d75 = norm(tgrg_w.flatten(), ord=p_5)

            TG_G = (
                c71 * t7
                - c72 * cp.sum(nu7)
                + d71 * Y71
                + d72 * Y72
                + d73 * Y73
                + d74 * Y74
                + d75 * Y75
                + c73 * cp.sum(eta7)
            )
            risk18 = TG_L + TG_G

            tgrgconstraints = [
                -X * 100
                + t7 * 100
                - nu7 * 100
                + eta7 * 100
                - epsilon71 * 100
                - epsilon72 * 100
                - epsilon73 * 100
                - epsilon74 * 100
                - epsilon75 * 100
                == 0,
                Z71 + Y71 == cp.sum(psi71),
                Z72 + Y72 == cp.sum(psi72),
                Z73 + Y73 == cp.sum(psi73),
                Z74 + Y74 == cp.sum(psi74),
                Z75 + Y75 == cp.sum(psi75),
                cp.PowCone3D(
                    -Z71 * p_1 * onesvec, psi71 * p_1 / (p_1 - 1), epsilon71, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z72 * p_2 * onesvec, psi72 * p_2 / (p_2 - 1), epsilon72, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z73 * p_3 * onesvec, psi73 * p_3 / (p_3 - 1), epsilon73, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z74 * p_4 * onesvec, psi74 * p_4 / (p_4 - 1), epsilon74, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z75 * p_5 * onesvec, psi75 * p_5 / (p_5 - 1), epsilon75, 1 / p_5
                ),
            ]
        else:
            betas6 = np.arange(1, self.m_cvars + 1) * beta / self.m_cvars
            weights6 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights6[i] = 2 * (i + 1) / self.m_cvars**2
            weights6[-1] = 1 / self.m_cvars

            t6 = cp.Variable((self.m_cvars, 1))
            Z6 = cp.Variable((T, self.m_cvars))
            tgrgconstraints = [Z6 * 1000 <= 0]

            TG_G = 0
            for i in range(self.m_cvars):
                TG_G += (
                    t6[i, 0] + 1 / betas6[i] * probs.T @ Z6[:, i : i + 1]
                ) * weights6[i]
                tgrgconstraints += [
                    Z6[:, i : i + 1] * 1000 <= -X * 1000 - t6[i, 0] * 1000
                ]
            risk18 = TG_L - TG_G

        # Kurtosis Model Variables

        if kurt is not None:
            ktconstraints = []

            if N > self.n_max_kurt:
                K = 2 * N
                g2 = cp.Variable((K, 1))
                risk19 = cp.pnorm(g2, p=2)
                A = af.block_vec_pq(kurt, N, N)
                s_A, V_A = af.k_eigh(A, K)
                s_A = np.clip(s_A, 0, np.inf)

                Bi = []
                for i in range(K):
                    B = s_A[i] ** 0.5 * V_A[:, i]
                    B = B.reshape((N, N), order="F").real
                    Bi.append(B)

                for i in range(K):
                    ktconstraints += [g2[i, 0] == cp.trace(Bi[i] @ W)]
            else:
                L_2 = self.L_2
                S_2 = self.S_2
                Sqrt_Sigma_4 = S_2 @ kurt @ S_2.T
                Sqrt_Sigma_4 = sqrtm(Sqrt_Sigma_4)
                g2 = cp.Variable(nonneg=True)
                risk19 = g2
                z = L_2 @ cp.reshape(cp.vec(W, order="F"), (N * N, 1), order="F")
                ktconstraints += [cp.SOC(g2, Sqrt_Sigma_4 @ z)]

        # Semi Kurtosis Model Variables

        if self.skurt is not None:
            sktconstraints = []

            if N > self.n_max_kurt:
                K = 2 * N
                sg2 = cp.Variable((K, 1))
                risk20 = cp.pnorm(sg2, p=2)
                SA = af.block_vec_pq(self.skurt, N, N)
                s_SA, V_SA = af.k_eigh(SA, K)
                s_SA = np.clip(s_SA, 0, np.inf)

                SBi = []
                for i in range(K):
                    SB = s_SA[i] ** 0.5 * V_SA[:, i]
                    SB = SB.reshape((N, N), order="F").real
                    SBi.append(SB)

                for i in range(K):
                    sktconstraints += [sg2[i, 0] == cp.trace(SBi[i] @ W)]

            else:
                L_2 = self.L_2
                S_2 = self.S_2
                Sqrt_SSigma_4 = S_2 @ self.skurt @ S_2.T
                Sqrt_SSigma_4 = sqrtm(Sqrt_SSigma_4)
                sg2 = cp.Variable(nonneg=True)
                risk20 = sg2
                sz = L_2 @ cp.reshape(cp.vec(W, order="F"), (N * N, 1), order="F")
                sktconstraints += [cp.SOC(sg2, Sqrt_SSigma_4 @ sz)]

        # Relativistic Value at Risk Variables

        kappa = self.kappa
        t3 = cp.Variable((1, 1))
        s3 = cp.Variable((1, 1), nonneg=True)
        omega3 = cp.Variable((T, 1))
        psi3 = cp.Variable((T, 1))
        theta3 = cp.Variable((T, 1))
        epsilon3 = cp.Variable((T, 1))

        rlvarconstraints = [
            cp.constraints.power.PowCone3D(
                s3 * (1 + kappa) / (2 * kappa) * onesvec,
                psi3 * (1 + kappa) / kappa,
                epsilon3,
                1 / (1 + kappa),
            ),
            cp.constraints.power.PowCone3D(
                omega3 / (1 - kappa),
                theta3 / kappa,
                -s3 / (2 * kappa) * onesvec,
                (1 - kappa),
            ),
            -X * 1000 - t3 * 1000 + epsilon3 * 1000 + omega3 * 1000 <= 0,
        ]

        ln_k = ((1 / (alpha * T)) ** kappa - (1 / (alpha * T)) ** (-kappa)) / (
            2 * kappa
        )
        RLVaR_L = t3 + ln_k * s3 + T * probs.T @ (psi3 + theta3)
        risk21 = RLVaR_L
        rlvarmodel = False

        # Relativistic Drawdown at Risk Variables

        t4 = cp.Variable((1, 1))
        s4 = cp.Variable((1, 1), nonneg=True)
        omega4 = cp.Variable((T, 1))
        psi4 = cp.Variable((T, 1))
        theta4 = cp.Variable((T, 1))
        epsilon4 = cp.Variable((T, 1))

        rldarconstraints = [
            cp.constraints.power.PowCone3D(
                s4 * (1 + kappa) / (2 * kappa) * onesvec,
                psi4 * (1 + kappa) / kappa,
                epsilon4,
                1 / (1 + kappa),
            ),
            cp.constraints.power.PowCone3D(
                omega4 / (1 - kappa),
                theta4 / kappa,
                -s4 / (2 * kappa) * onesvec,
                (1 - kappa),
            ),
            U[1:] * 1000 - t4 * 1000 + epsilon4 * 1000 + omega4 * 1000 <= 0,
        ]

        risk22 = t4 + ln_k * s4 + T * probs.T @ (psi4 + theta4)

        # Entropic Value at Risk Range Model Variables

        t8 = cp.Variable((1, 1))
        s8 = cp.Variable((1, 1), nonpos=True)
        u8 = cp.Variable((T, 1))
        EVaR_G = t8 + s8 * np.log(1 / beta)
        risk23 = EVaR_L - EVaR_G

        if obj == "Sharpe":
            evrgconstraints = [probs.T @ u8 * 1000 >= s8 * 1000]
            evrgconstraints += [
                cp.ExpCone(X * 1000 + t8 * 1000, onesvec @ -s8 * 1000, -u8 * 1000)
            ]
        else:
            evrgconstraints = [probs.T @ u8 >= s8]
            evrgconstraints += [cp.ExpCone(X + t8, onesvec @ -s8, -u8)]

        # Relativistic Value at Risk Range Variables

        if self.kappa_g is None:
            kappa_g = kappa
        else:
            kappa_g = self.kappa_g

        t9 = cp.Variable((1, 1))
        s9 = cp.Variable((1, 1), nonpos=True)
        omega9 = cp.Variable((T, 1))
        psi9 = cp.Variable((T, 1))
        theta9 = cp.Variable((T, 1))
        epsilon9 = cp.Variable((T, 1))

        rvrgconstraints = [
            cp.constraints.power.PowCone3D(
                -s9 * (1 + kappa_g) / (2 * kappa_g) * onesvec,
                -psi9 * (1 + kappa_g) / kappa_g,
                -epsilon9,
                1 / (1 + kappa_g),
            ),
            cp.constraints.power.PowCone3D(
                -omega9 / (1 - kappa_g),
                -theta9 / kappa_g,
                s9 / (2 * kappa_g) * onesvec,
                (1 - kappa_g),
            ),
            X * 1000 + t9 * 1000 - epsilon9 * 1000 - omega9 * 1000 <= 0,
        ]

        ln_k_g = ((1 / (beta * T)) ** kappa_g - (1 / (beta * T)) ** (-kappa_g)) / (
            2 * kappa_g
        )

        RLVaR_G = t9 + ln_k_g * s9 + T * probs.T @ (psi9 + theta9)
        risk24 = RLVaR_L - RLVaR_G

        # Even Moment of order 2p Risk Variables

        p_em = self.p_em
        u10 = cp.Variable((T, 1))
        theta10 = cp.Variable((T, 1))
        g10 = cp.Variable(nonneg=True)

        emconstraints = [
            cp.sum(u10) <= g10,
            cp.PowCone3D(u10 / probs, g10 * onesvec, theta10, 1 / p_em),
        ]
        if obj == "Sharpe":
            emconstraints += [
                cp.PowCone3D(theta10, onesvec * k, Rc @ w, 1 / 2),
            ]
        else:
            emconstraints += [
                cp.PowCone3D(theta10, onesvec, Rc @ w, 1 / 2),
            ]

        risk25 = g10

        # Even Semi Moment of order 2p Risk Variables

        p_esm = self.p_esm
        y = cp.Variable((T, 1), nonneg=True)
        u11 = cp.Variable((T, 1))
        theta11 = cp.Variable((T, 1))
        g11 = cp.Variable(nonneg=True)

        esmconstraints = [
            cp.sum(u11) <= g11,
            cp.PowCone3D(u11 / probs, g11 * onesvec, theta11, 1 / p_esm),
            y >= -Rc @ w,
        ]
        if obj == "Sharpe":
            esmconstraints += [
                cp.PowCone3D(theta11, onesvec * k, y, 1 / 2),
            ]
        else:
            esmconstraints += [
                cp.PowCone3D(theta11, onesvec, y, 1 / 2),
            ]

        risk26 = g11

        # Expectile Risk Variables

        tau = self.tau
        t10 = cp.Variable()
        d_pos10 = cp.Variable((T, 1), nonneg=True)
        d_neg10 = cp.Variable((T, 1), nonneg=True)

        exptconstraints = [
            (1 - tau) * probs.T @ d_pos10 == tau * probs.T @ d_neg10,
            -X - t10 == d_pos10 - d_neg10,
        ]

        risk27 = t10

        # Expectile of Drawdowns Risk Variables

        t11 = cp.Variable()
        d_pos11 = cp.Variable((T, 1), nonneg=True)
        d_neg11 = cp.Variable((T, 1), nonneg=True)

        eddconstraints = [
            (1 - tau) * probs.T @ d_pos11 == tau * probs.T @ d_neg11,
            U[1:] - t11 == d_pos11 - d_neg11,
        ]

        risk28 = t11

        # Boolean Variables

        flag_int = False
        if (
            self.card is not None
            or self.network_ip is not None
            or self.cluster_ip is not None
            or (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            )
        ):
            flag_int = True
            if obj == "Sharpe":
                e = cp.Variable((mu.shape[1], 1), boolean=True)
                e1 = cp.Variable((mu.shape[1], 1))
            else:
                e = cp.Variable((mu.shape[1], 1), boolean=True)

        # Problem Weight Constraints

        if obj == "Sharpe":
            constraints += [cp.sum(w) == self.budget * k, k * 1000 >= 0]
            if self.sht is False:
                constraints += [w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w <= self.upperlng * e1,
                        w >= self.lowerlng * e1,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng * k,
                        w >= self.lowerlng * k,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000
                    <= (self.budget + self.budgetsht) * k * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * k * 1000,
                ]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w >= -min(self.uppersht, self.budgetsht) * e1,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e1,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * k,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * k,
                    ]
        else:
            constraints += [cp.sum(w) == self.budget]
            if self.sht is False:
                constraints += [w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        w <= self.upperlng * e,
                        w >= self.lowerlng * e,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng,
                        w >= self.lowerlng,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000 <= (self.budget + self.budgetsht) * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * 1000,
                ]
                if flag_int:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * e,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht),
                        w <= min(self.upperlng, (self.budget + self.budgetsht)),
                    ]

        # Problem network constraints

        if flag_int:

            # Cardinality Constraint

            if self.card is not None:
                constraints += [
                    cp.sum(e) <= self.card,
                ]

            # Integer Constraint

            if (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            ):
                e_set = {}
                for key in self.aintinequality.keys():
                    if min(self.aintinequality[key].shape) > 0:
                        constraints += [
                            np.array(self.aintinequality[key], ndmin=2) @ e
                            <= np.array(self.bintinequality[key], ndmin=2)
                        ]
                    if min(self.cintinequality[key].shape) > 0:
                        e_set[key] = cp.Variable(
                            (
                                int(
                                    np.array(self.cintinequality[key], ndmin=2).shape[0]
                                    / 2
                                ),
                                1,
                            ),
                            boolean=True,
                        )
                        constraints += [
                            np.array(self.cintinequality[key], ndmin=2) @ e
                            <= cp.multiply(
                                np.array(self.dintinequality[key], ndmin=2),
                                cp.vstack([e_set[key], e_set[key]]),
                            ),
                            np.array(self.eintinequality[key], ndmin=2) @ e_set[key]
                            <= np.array(self.fintinequality[key], ndmin=2),
                        ]

            # Network IP Constraint

            if self.network_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.network_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]
            # Cluster IP Constraint

            if self.cluster_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.cluster_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]
        else:

            # Network SDP Constraint

            if self.network_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.network_sdp, ndmin=2), W) == 0
                ]

            # Cluster SDP Constraint

            if self.cluster_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.cluster_sdp, ndmin=2), W) == 0
                ]

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            if obj == "Sharpe":
                constraints += [A @ w - B @ k <= 0]
            else:
                constraints += [A @ w - B <= 0]

        # Problem Linear Risk Contribution Constraints

        if self.arcinequality is not None and self.brcinequality is not None:
            A_rc = np.array(self.arcinequality, ndmin=2) * 1000
            B_rc = np.array(self.brcinequality, ndmin=2) * 1000
            constraints += [
                A_rc @ cp.reshape(cp.diag(sigma @ W), (N, 1), order="F") - B_rc * risk1
                <= 0
            ]

        # Number of Effective Assets Constraints

        if self.nea is not None:
            if obj == "Sharpe":
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5 * k]
            else:
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5]

        # Tracking Error Model Variables

        c = np.array(self.benchweights, ndmin=2)
        if self.kindbench is True:
            bench = returns @ c
        elif self.kindbench is False:
            bench = np.array(self.benchindex, ndmin=2)

        # Tracking error Constraints

        if obj == "Sharpe":
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench @ k, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * k * 1000]
        else:
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * 1000]

        # Turnover Constraints

        if obj == "Sharpe":
            if self.allowTO is True:
                TO_1 = cp.abs(w - c @ k) * 1000
                constraints += [TO_1 <= self.turnover * k * 1000]
        else:
            if self.allowTO is True:
                TO_1 = cp.abs(w - c) * 1000
                constraints += [TO_1 <= self.turnover * 1000]

        # Problem return Constraints

        if self.lowerret is not None:
            if obj == "Sharpe":
                constraints += [ret >= self.lowerret * k]
            else:
                constraints += [ret >= self.lowerret]

        # Problem centrality measures constraints

        if self.acentrality is not None and self.bcentrality is not None:
            if obj == "Sharpe":
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2) * k
                ]
            else:
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2)
                ]

        # Problem risk Constraints

        if self.upperdev is not None:
            if self.network_sdp is None and self.cluster_sdp is None:
                if obj == "Sharpe":
                    constraints += [g <= self.upperdev * k]
                else:
                    constraints += [g <= self.upperdev]
                constraints += devconstraints
            else:
                if obj == "Sharpe":
                    constraints += [risk1 <= self.upperdev**2 * k]
                else:
                    constraints += [risk1 <= self.upperdev**2]
                constraints += devconstraints

        if self.uppermad is not None:
            if obj == "Sharpe":
                constraints += [risk2 <= self.uppermad * k / 2]
            else:
                constraints += [risk2 <= self.uppermad / 2]
            madmodel = True

        if self.uppersdev is not None:
            if obj == "Sharpe":
                constraints += [risk3 <= self.uppersdev * k]
            else:
                constraints += [risk3 <= self.uppersdev]
            madmodel = True

        if self.upperCVaR is not None:
            if obj == "Sharpe":
                constraints += [risk4 <= self.upperCVaR * k]
            else:
                constraints += [risk4 <= self.upperCVaR]
            constraints += cvarconstraints

        if self.upperwr is not None:
            if obj == "Sharpe":
                constraints += [-X <= self.upperwr * k]
            else:
                constraints += [-X <= self.upperwr]
            wrmodel = True

        if self.upperflpm is not None:
            if obj == "Sharpe":
                constraints += [risk6 <= self.upperflpm * k]
            else:
                constraints += [risk6 <= self.upperflpm]
            lpmmodel = True

        if self.upperslpm is not None:
            if obj == "Sharpe":
                constraints += [risk7 <= self.upperslpm * k]
            else:
                constraints += [risk7 <= self.upperslpm]
            lpmmodel = True

        if self.uppermdd is not None:
            if obj == "Sharpe":
                constraints += [U[1:] <= self.uppermdd * k]
            else:
                constraints += [U[1:] <= self.uppermdd]
            constraints += mddconstraints
            drawdown = True

        if self.upperadd is not None:
            if obj == "Sharpe":
                constraints += [risk9 <= self.upperadd * k]
            else:
                constraints += [risk9 <= self.upperadd]
            drawdown = True

        if self.upperCDaR is not None:
            if obj == "Sharpe":
                constraints += [risk10 <= self.upperCDaR * k]
            else:
                constraints += [risk10 <= self.upperCDaR]
            constraints += cdarconstraints
            drawdown = True

        if self.upperuci is not None:
            if obj == "Sharpe":
                constraints += [risk11 <= self.upperuci * k * 1000]
            else:
                constraints += [risk11 <= self.upperuci * 1000]
            drawdown = True

        if self.upperEVaR is not None:
            if obj == "Sharpe":
                constraints += [risk12 <= self.upperEVaR * k]
            else:
                constraints += [risk12 <= self.upperEVaR]
            constraints += evarconstraints
            evarmodel = True

        if self.upperEDaR is not None:
            if obj == "Sharpe":
                constraints += [risk13 <= self.upperEDaR * k]
            else:
                constraints += [risk13 <= self.upperEDaR]
            constraints += edarconstraints

        if self.uppergmd is not None:
            if obj == "Sharpe":
                constraints += [risk14 <= self.uppergmd * k]
            else:
                constraints += [risk14 <= self.uppergmd]
            constraints += gmdconstraints

        if self.uppertg is not None:
            if obj == "Sharpe":
                constraints += [risk15 <= self.uppertg * k]
            else:
                constraints += [risk15 <= self.uppertg]
            constraints += tgconstraints

        if self.upperrg is not None:
            if obj == "Sharpe":
                constraints += [risk16 <= self.upperrg * k]
            else:
                constraints += [risk16 <= self.upperrg]
            constraints += rgconstraints
            wrmodel = True

        if self.uppercvrg is not None:
            if obj == "Sharpe":
                constraints += [risk17 <= self.uppercvrg * k]
            else:
                constraints += [risk17 <= self.uppercvrg]
            constraints += cvrgconstraints
            cvarmodel = True

        if self.uppertgrg is not None:
            if obj == "Sharpe":
                constraints += [risk18 <= self.uppertgrg * k]
            else:
                constraints += [risk18 <= self.uppertgrg]
            constraints += tgrgconstraints
            tgmodel = True

        if kurt is not None:
            if self.upperkt is not None:
                if obj == "Sharpe":
                    constraints += [risk19 <= self.upperkt * k]
                else:
                    constraints += [risk19 <= self.upperkt]
                constraints += ktconstraints

        if self.skurt is not None:
            if self.upperskt is not None:
                if obj == "Sharpe":
                    constraints += [risk20 <= self.upperskt * k]
                else:
                    constraints += [risk20 <= self.upperskt]
                constraints += sktconstraints

        if self.upperRLVaR is not None:
            if obj == "Sharpe":
                constraints += [risk21 <= self.upperRLVaR * k]
            else:
                constraints += [risk21 <= self.upperRLVaR]
            constraints += rlvarconstraints

        if self.upperRLDaR is not None:
            if obj == "Sharpe":
                constraints += [risk22 <= self.upperRLDaR * k]
            else:
                constraints += [risk22 <= self.upperRLDaR]
            constraints += rldarconstraints

        if self.upperevrg is not None:
            if obj == "Sharpe":
                constraints += [risk23 <= self.upperevrg * k]
            else:
                constraints += [risk23 <= self.upperevrg]
            constraints += evrgconstraints
            evarmodel = True

        if self.upperrvrg is not None:
            if obj == "Sharpe":
                constraints += [risk24 <= self.upperrvrg * k]
            else:
                constraints += [risk24 <= self.upperrvrg]
            constraints += rvrgconstraints
            rlvarmodel = True

        if self.upperem is not None:
            if obj == "Sharpe":
                constraints += [risk25 <= self.upperem * k]
            else:
                constraints += [risk25 <= self.upperem]
            constraints += emconstraints

        if self.upperesm is not None:
            if obj == "Sharpe":
                constraints += [risk26 <= self.upperesm * k]
            else:
                constraints += [risk26 <= self.upperesm]
            constraints += esmconstraints

        if self.upperexpt is not None:
            if obj == "Sharpe":
                constraints += [risk27 <= self.upperexpt * k]
            else:
                constraints += [risk27 <= self.upperexpt]
            constraints += exptconstraints

        if self.upperedd is not None:
            if obj == "Sharpe":
                constraints += [risk28 <= self.upperedd * k]
            else:
                constraints += [risk28 <= self.upperedd]
            constraints += eddconstraints

        # Defining risk function

        if rm == "MV":
            risk = risk1
            if self.upperdev is None:
                constraints += devconstraints
        elif rm == "MAD":
            risk = risk2
            madmodel = True
        elif rm == "MSV":
            risk = risk3
            madmodel = True
        elif rm == "CVaR":
            risk = risk4
            if self.upperCVaR is None:
                constraints += cvarconstraints
        elif rm == "WR":
            risk = risk5
            if self.upperwr is None:
                constraints += wrconstraints
        elif rm == "FLPM":
            risk = risk6
            lpmmodel = True
        elif rm == "SLPM":
            risk = risk7
            lpmmodel = True
        elif rm == "MDD":
            risk = risk8
            drawdown = True
            if self.uppermdd is None:
                constraints += mddconstraints
        elif rm == "ADD":
            risk = risk9
            drawdown = True
        elif rm == "CDaR":
            risk = risk10
            drawdown = True
            if self.upperCDaR is None:
                constraints += cdarconstraints
        elif rm == "UCI":
            risk = risk11
            drawdown = True
            l = l / 1000
        elif rm == "EVaR":
            risk = risk12
            evarmodel = True
        elif rm == "EDaR":
            risk = risk13
            drawdown = True
            if self.upperEDaR is None:
                constraints += edarconstraints
        elif rm == "GMD":
            risk = risk14
            if self.uppergmd is None:
                constraints += gmdconstraints
        elif rm == "TG":
            risk = risk15
            if self.uppertg is None:
                constraints += tgconstraints
        elif rm == "RG":
            risk = risk16
            wrmodel = True
            if self.upperrg is None:
                constraints += rgconstraints
        elif rm == "CVRG":
            risk = risk17
            cvarmodel = True
            if self.uppercvrg is None:
                constraints += cvrgconstraints
        elif rm == "TGRG":
            risk = risk18
            tgmodel = True
            if self.uppertgrg is None:
                constraints += tgrgconstraints
        elif rm == "KT":
            if kurt is not None:
                risk = risk19
                if self.upperkt is None:
                    constraints += ktconstraints
            else:
                raise ValueError(
                    "First you need to calculate Cokurtosis Square Matrix."
                )
        elif rm == "SKT":
            if self.skurt is not None:
                risk = risk20
                if self.upperskt is None:
                    constraints += sktconstraints
            else:
                raise ValueError(
                    "First you need to calculate Semi Cokurtosis Square Matrix."
                )
        elif rm == "RLVaR":
            risk = risk21
            rlvarmodel = True
        elif rm == "RLDaR":
            risk = risk22
            drawdown = True
            if self.upperRLDaR is None:
                constraints += rldarconstraints
        elif rm == "EVRG":
            risk = risk23
            evarmodel = True
            if self.upperevrg is None:
                constraints += evrgconstraints
        elif rm == "RVRG":
            risk = risk24
            rlvarmodel = True
            if self.upperrvrg is None:
                constraints += rvrgconstraints
        elif rm == "EM":
            risk = risk25
            if self.upperem is None:
                constraints += emconstraints
        elif rm == "ESM":
            risk = risk26
            if self.upperesm is None:
                constraints += esmconstraints
        elif rm == "EXPT":
            risk = risk27
            if self.upperexpt is None:
                constraints += exptconstraints
        elif rm == "EDD":
            risk = risk28
            drawdown = True
            if self.upperedd is None:
                constraints += eddconstraints

        if madmodel is True:
            constraints += madconstraints
        if lpmmodel is True:
            constraints += lpmconstraints
        if cvarmodel is True:
            constraints += cvarconstraints
        if tgmodel is True:
            constraints += tgconstraints
        if wrmodel is True:
            constraints += wrconstraints
        if drawdown is True:
            constraints += ddconstraints
        if sdpmodel is True:
            constraints += sdpconstraints
        if evarmodel is True:
            constraints += evarconstraints
        if rlvarmodel is True:
            constraints += rlvarconstraints

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function
        if obj == "Sharpe":
            if model == "Classic":
                if kelly == "exact":
                    constraints += [risk <= 1]
                    constraints += [cp.ExpCone(gr, onesvec @ k, k + returns @ w)]
                    objective = cp.Maximize(
                        ret * 1000 - rf0 * k * 1000 - penalty_factor * 1000
                    )
                elif kelly == "approx":
                    constraints += [risk <= 1]
                    if rm != "MV":
                        constraints += devconstraints
                    objective = cp.Maximize(ret - rf0 * k - penalty_factor)
                elif kelly is None:
                    if (mu < 0).all():
                        constraints += [risk <= 1]
                        objective = cp.Maximize(ret - rf0 * k - penalty_factor)
                    else:
                        constraints += [ret - rf0 * k == 1]
                        objective = cp.Minimize(risk * 1000 + penalty_factor * 1000)
            else:
                if (mu < 0).all():
                    constraints += [risk <= 1]
                    objective = cp.Maximize(
                        ret * 1000 - rf0 * k * 1000 - penalty_factor * 1000
                    )
                else:
                    constraints += [ret - rf0 * k == 1]
                    objective = cp.Minimize(risk * 1000 + penalty_factor * 1000)
        elif obj == "MinRisk":
            objective = cp.Minimize(risk * 1000 + penalty_factor * 1000)
        elif obj == "Utility":
            objective = cp.Maximize(ret - l * risk - penalty_factor)
        elif obj == "MaxRet":
            objective = cp.Maximize(ret * 1000 - penalty_factor * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if obj == "Sharpe":
                weights = np.array(w.value / k.value, ndmin=2).T
                if rm == "EVaR" or self.upperEVaR is not None:
                    self.z_EVaR = s1.value / k.value
                if rm == "EDaR" or self.upperEDaR is not None:
                    self.z_EDaR = s2.value / k.value
                if rm == "RLVaR" or self.upperRLVaR is not None:
                    self.z_RLVaR = s3.value / k.value
                if rm == "RLDaR" or self.upperRLDaR is not None:
                    self.z_RLDaR = s4.value / k.value
            else:
                weights = np.array(w.value, ndmin=2).T
                if rm == "EVaR" or self.upperEVaR is not None:
                    self.z_EVaR = s1.value
                if rm == "EDaR" or self.upperEDaR is not None:
                    self.z_EDaR = s2.value
                if rm == "RLVaR" or self.upperRLVaR is not None:
                    self.z_RLVaR = s3.value
                if rm == "RLDaR" or self.upperRLDaR is not None:
                    self.z_RLDaR = s4.value

            if self.sht is False:
                weights = np.abs(weights) / np.sum(np.abs(weights)) * self.budget

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.optimal

    def rp_optimization(
        self,
        model: str = "Classic",
        rm: str = "MV",
        rf: float = 0,
        b: ArrayLike | float | None = None,
        b_f: ArrayLike | float | None = None,
        hist: bool = True,
    ):
        r"""
        This method that calculates the risk parity portfolio using the risk
        budgeting approach :cite:`a-Roncalli` :cite:`a-RichardRoncalli` and
        the risk parity with risk factors approach :cite:`a-Roncalli2012b`
        according to the optimization model selected by the user. The general
        problem that solves is:

        .. math::
            \begin{aligned}
            &\underset{w}{\min} & & \phi(w)\\
            &\text{s.t.} & & \mathbf{b}^{\prime} \log(w) \geq c\\
            & & & \mu w \geq \overline{\mu} \\
            & & & Aw \leq b \\
            & & & w \geq 0 \\
            \end{aligned}

        Where:

        :math:`w` are the weights of the portfolio.

        :math:`\mu`: is the vector of expected returns.

        :math:`\mathbf{b}` is a vector of risk contribution targets.

        :math:`Aw \leq b`: is a set of linear constraints on asset weights.

        :math:`\phi(w)`: is a risk measure.

        :math:`c`: is an arbitrary constant.

        Parameters
        ----------
        model : str can be 'Classic' or 'FM'
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': uses estimates of expected return vector and covariance matrix that depends on historical data.
            - 'FM': uses estimates of expected return vector and covariance matrix based on a Risk Factor model specified by the user.
            - 'FC': uses risk contributions based on risk factors.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        rm : str, optional
            The risk measure used to optimize the portfolio.
            The default is 'MV'. Possible values are:

            - 'MV': Standard Deviation.
            - 'KT': Square Root of Kurtosis. It is recommended to use this risk measure with MOSEK solver.
            - 'EM': p_em Root of Even Moment of order 2 * p_em.
            - 'MAD': Mean Absolute Deviation.
            - 'GMD': Gini Mean Difference.
            - 'MSV': Semi Standard Deviation.
            - 'SKT': Square Root of Semi Kurtosis. It is recommended to use this risk measure with MOSEK solver.
            - 'ESM': p_esm Root of Even Semi Moment of order 2 * p_esm.
            - 'FLPM': First Lower Partial Moment (Omega Ratio).
            - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
            - 'EXPT': Expectile.
            - 'CVaR': Conditional Value at Risk.
            - 'TG': Tail Gini.
            - 'EVaR': Entropic Value at Risk. It is recommended to use this risk measure with MOSEK solver.
            - 'RLVaR': Relativistic Value at Risk. It is recommended to use this risk measure with MOSEK solver.
            - 'CVRG': CVaR range of returns.
            - 'TGRG': Tail Gini range of returns.
            - 'EVRG': EVaR range of returns. It is recommended to use this risk measure with MOSEK solver.
            - 'RVRG': RLVaR range of returns. It is recommended to use this risk measure with MOSEK solver.
            - 'EDD': Expectile of Drawdowns of uncompounded cumulative returns.
            - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
            - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with MOSEK solver.
            - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with MOSEK solver.
            - 'UCI': Ulcer Index of uncompounded cumulative returns.

        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            Used for 'FLPM' and 'SLPM'.
            The default is 0.
        b : float, optional
            The vector of risk constraints per asset.
            The default is 1/n (number of assets).
        b_f : float, optional
            The vector of risk constraints per risk factor.
            The default is 1/n_f (number of risk factors).
        hist : bool, optional
            Indicate what kind of returns are used to calculate risk measures
            that depends on scenarios (All except 'MV' risk measure).
            If model = 'FM', True means historical covariance and returns and
            False means Risk Factor model for covariance and returns. The
            default is True.

        Returns
        -------
        rp_optimal : DataFrame
            The weights of optimal portfolio.

        """

        # General model Variables

        mu = None
        sigma = None
        kurt = None
        returns = None
        probs = None
        if model in ["Classic", "FC"]:
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
            if self.kurt is not None:
                kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_fm, ndmin=2)
                if self.kurt_fm is not None:
                    kurt = np.array(self.kurt_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                if self.kurt is not None:
                    kurt = np.array(self.kurt, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_ep, ndmin=2)
                if self.kurt_ep is not None:
                    kurt = np.array(self.kurt_ep, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                if self.kurt is not None:
                    kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
            probs = np.array(self.probs, ndmin=2)
        else:
            raise ValueError(
                "Parameter model does not support the value '" + model + "'"
            )

        if rm not in rmeasuresrp:
            raise ValueError("Parameter rm does not support the value '" + rm + "'")

        # General Model Variables

        T, N = returns.shape
        onesvec = np.ones((T, 1))
        if probs is None:
            probs = onesvec / T
        returns = np.array(returns, ndmin=2)

        if model == "FC":
            if self.B.shape[1] == len(self.factorslist):
                B1 = self.B.to_numpy()
            else:
                B1 = self.B.to_numpy()[:, 1:]

            if self.feature_selection == "PCR":
                mean = np.array(np.mean(self.factors, axis=0), ndmin=2)
                std = np.array(np.std(self.factors, axis=0, ddof=1), ndmin=2)
                X_std = (np.array(self.factors, ndmin=2) - mean) / std
                if 0 < self.n_components < 1:
                    pca = PCA(n_components=self.n_components)
                elif self.n_components >= 1:
                    pca = PCA(n_components=int(self.n_components))
                pca.fit(X_std)
                V_p = pca.components_.T
                B1 = (pinv(V_p) @ (B1.T * std.T)).T

            B2 = pinv(B1.T)
            N_f = B2.shape[1]
            w1 = cp.Variable((N_f, 1))
            w = B2 @ w1

            if b_f is None:
                rb = np.ones((N_f, 1))
                rb = rb / N_f
            else:
                self.b_f = np.array(b_f, ndmin=2)
                rb = self.b_f
        else:
            w = cp.Variable((N, 1))
            if b is None:
                rb = np.ones((N, 1))
                rb = rb / N
            else:
                self.b = np.array(b, ndmin=2)
                rb = self.b

        k = cp.Variable((1, 1))
        rf0 = rf
        ret = mu @ w

        constraints = []

        # MV Model Variables

        g = cp.Variable(nonneg=True)
        G = sqrtm(sigma)
        risk1 = g**2
        devconstraints = [cp.SOC(g, G.T @ w)]

        # MAD Model Variables

        Y = cp.Variable((T, 1))
        Rc = returns - np.repeat(mu, T, axis=0)
        risk2 = probs.T @ Y
        madconstraints = [Y * 1000 >= -Rc @ w * 1000, Y * 1000 >= 0]

        # Semi Variance Model Variables

        risk3 = cp.pnorm(cp.multiply(probs**0.5, Y), p=2) * cp.sqrt(T / (T - 1))

        # CVaR Model Variables

        VaR_1 = cp.Variable((1, 1))
        alpha = self.alpha
        X = returns @ w
        Z1 = cp.Variable((T, 1))
        CVaR_L = VaR_1 + 1 / alpha * probs.T @ Z1
        risk4 = CVaR_L
        cvarconstraints = [Z1 * 1000 >= 0, Z1 * 1000 >= -X * 1000 - VaR_1 * 1000]

        # Lower Partial Moment Variables

        lpm = cp.Variable((T, 1))
        lpmconstraints = [lpm * 1000 >= 0, lpm * 1000 >= rf0 * k * 1000 - X * 1000]

        # First Lower Partial Moment (Omega) Model Variables

        risk6 = probs.T @ lpm

        # Second Lower Partial Moment (Sortino) Model Variables

        risk7 = cp.pnorm(cp.multiply(probs**0.5, lpm), p=2) * np.sqrt(T / (T - 1))

        # Drawdown Model Variables

        U = cp.Variable((T + 1, 1))
        ddconstraints = [
            U[1:] * 1000 >= U[:-1] * 1000 - X * 1000,
            U[1:] * 1000 >= 0,
            U[0] * 1000 == 0,
        ]

        # Conditional Drawdown Model Variables

        DaR = cp.Variable((1, 1))
        Zd1 = cp.Variable((T, 1))
        risk10 = DaR + 1 / alpha * probs.T @ Zd1
        cdarconstraints = [
            Zd1 * 1000 >= U[1:] * 1000 - DaR * 1000,
            Zd1 * 1000 >= 0,
        ]

        # Ulcer Index Model Variables

        risk11 = cp.pnorm(cp.multiply(probs**0.5, U[1:]) * 1000, p=2)

        # Entropic Value at Risk Model Variables

        t1 = cp.Variable((1, 1))
        s1 = cp.Variable((1, 1), nonneg=True)
        u1 = cp.Variable((T, 1))
        EVaR_L = t1 + s1 * np.log(1 / alpha)
        risk12 = EVaR_L
        evarconstraints = [probs.T @ u1 * 1000 <= s1 * 1000]
        evarconstraints += [
            cp.ExpCone(-X * 1000 - t1 * 1000, onesvec @ s1 * 1000, u1 * 1000)
        ]

        # Entropic Drawdown at Risk Model Variables

        t2 = cp.Variable((1, 1))
        s2 = cp.Variable((1, 1), nonneg=True)
        u2 = cp.Variable((T, 1))
        risk13 = t2 + s2 * np.log(1 / alpha)
        edarconstraints = [probs.T @ u2 * 1000 <= s2 * 1000]
        edarconstraints += [
            cp.ExpCone(
                U[1:] * 1000 - t2 * 1000,
                onesvec @ s2 * 1000,
                u2 * 1000,
            )
        ]

        # Gini Mean Difference Model Variables

        if probs is None:
            p_1, p_2, p_3, p_4, p_5 = self.p_1, self.p_2, self.p_3, self.p_4, self.p_5

            t5 = cp.Variable((1, 1))
            nu5 = cp.Variable((T, 1), nonneg=True)
            eta5 = cp.Variable((T, 1), nonneg=True)

            epsilon51 = cp.Variable((T, 1))
            psi51 = cp.Variable((T, 1))
            Z51 = cp.Variable((1, 1))
            Y51 = cp.Variable((1, 1), nonneg=True)

            epsilon52 = cp.Variable((T, 1))
            psi52 = cp.Variable((T, 1))
            Z52 = cp.Variable((1, 1))
            Y52 = cp.Variable((1, 1), nonneg=True)

            epsilon53 = cp.Variable((T, 1))
            psi53 = cp.Variable((T, 1))
            Z53 = cp.Variable((1, 1))
            Y53 = cp.Variable((1, 1), nonneg=True)

            epsilon54 = cp.Variable((T, 1))
            psi54 = cp.Variable((T, 1))
            Z54 = cp.Variable((1, 1))
            Y54 = cp.Variable((1, 1), nonneg=True)

            epsilon55 = cp.Variable((T, 1))
            psi55 = cp.Variable((T, 1))
            Z55 = cp.Variable((1, 1))
            Y55 = cp.Variable((1, 1), nonneg=True)

            gmd_w = -owa.owa_gmd(T)

            c51 = gmd_w.sum()
            c52 = gmd_w.min()
            c53 = gmd_w.max()
            d51 = norm(gmd_w.flatten(), ord=p_1)
            d52 = norm(gmd_w.flatten(), ord=p_2)
            d53 = norm(gmd_w.flatten(), ord=p_3)
            d54 = norm(gmd_w.flatten(), ord=p_4)
            d55 = norm(gmd_w.flatten(), ord=p_5)

            risk14 = (
                c51 * t5
                - c52 * cp.sum(nu5)
                + d51 * Y51
                + d52 * Y52
                + d53 * Y53
                + d54 * Y54
                + d55 * Y55
                + c53 * cp.sum(eta5)
            )

            gmdconstraints = [
                X
                + t5
                - nu5
                + eta5
                - epsilon51
                - epsilon52
                - epsilon53
                - epsilon54
                - epsilon55
                == 0,
                Z51 + Y51 == cp.sum(psi51),
                Z52 + Y52 == cp.sum(psi52),
                Z53 + Y53 == cp.sum(psi53),
                Z54 + Y54 == cp.sum(psi54),
                Z55 + Y55 == cp.sum(psi55),
                cp.PowCone3D(
                    -Z51 * p_1 * onesvec, psi51 * p_1 / (p_1 - 1), epsilon51, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z52 * p_2 * onesvec, psi52 * p_2 / (p_2 - 1), epsilon52, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z53 * p_3 * onesvec, psi53 * p_3 / (p_3 - 1), epsilon53, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z54 * p_4 * onesvec, psi54 * p_4 / (p_4 - 1), epsilon54, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z55 * p_5 * onesvec, psi55 * p_5 / (p_5 - 1), epsilon55, 1 / p_5
                ),
            ]
        else:
            alphas5 = np.arange(1, self.m_cvars + 1) / self.m_cvars
            weights5 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights5[i] = 2 * (i + 1) / self.m_cvars**2
            weights5[-1] = 1 / self.m_cvars

            t5 = cp.Variable((self.m_cvars, 1))
            Z5 = cp.Variable((T, self.m_cvars))
            gmdconstraints = [Z5 * 1000 >= 0]

            risk14 = 2 * mu @ w
            for i in range(self.m_cvars):
                risk14 += (
                    (t5[i, 0] + 1 / alphas5[i] * probs.T @ Z5[:, i : i + 1])
                    * weights5[i]
                    * 2
                )
                gmdconstraints += [
                    Z5[:, i : i + 1] * 1000 >= -X * 1000 - t5[i, 0] * 1000
                ]

        # Tail Gini Model Variables

        if probs is None:
            t6 = cp.Variable((1, 1))
            nu6 = cp.Variable((T, 1), nonneg=True)
            eta6 = cp.Variable((T, 1), nonneg=True)

            epsilon61 = cp.Variable((T, 1))
            psi61 = cp.Variable((T, 1))
            Z61 = cp.Variable((1, 1))
            Y61 = cp.Variable((1, 1), nonneg=True)

            epsilon62 = cp.Variable((T, 1))
            psi62 = cp.Variable((T, 1))
            Z62 = cp.Variable((1, 1))
            Y62 = cp.Variable((1, 1), nonneg=True)

            epsilon63 = cp.Variable((T, 1))
            psi63 = cp.Variable((T, 1))
            Z63 = cp.Variable((1, 1))
            Y63 = cp.Variable((1, 1), nonneg=True)

            epsilon64 = cp.Variable((T, 1))
            psi64 = cp.Variable((T, 1))
            Z64 = cp.Variable((1, 1))
            Y64 = cp.Variable((1, 1), nonneg=True)

            epsilon65 = cp.Variable((T, 1))
            psi65 = cp.Variable((T, 1))
            Z65 = cp.Variable((1, 1))
            Y65 = cp.Variable((1, 1), nonneg=True)

            a_sim = self.a_sim
            tg_w = -owa.owa_tg(T, alpha=alpha, a_sim=a_sim)

            c61 = tg_w.sum()
            c62 = tg_w.min()
            c63 = tg_w.max()
            d61 = norm(tg_w.flatten(), ord=p_1)
            d62 = norm(tg_w.flatten(), ord=p_2)
            d63 = norm(tg_w.flatten(), ord=p_3)
            d64 = norm(tg_w.flatten(), ord=p_4)
            d65 = norm(tg_w.flatten(), ord=p_5)

            TG_L = (
                c61 * t6
                - c62 * cp.sum(nu6)
                + d61 * Y61
                + d62 * Y62
                + d63 * Y63
                + d64 * Y64
                + d65 * Y65
                + c63 * cp.sum(eta6)
            )
            risk15 = TG_L

            tgconstraints = [
                X * 100
                + t6 * 100
                - nu6 * 100
                + eta6 * 100
                - epsilon61 * 100
                - epsilon62 * 100
                - epsilon63 * 100
                - epsilon64 * 100
                - epsilon65 * 100
                == 0,
                Z61 + Y61 == cp.sum(psi61),
                Z62 + Y62 == cp.sum(psi62),
                Z63 + Y63 == cp.sum(psi63),
                Z64 + Y64 == cp.sum(psi64),
                Z65 + Y65 == cp.sum(psi65),
                cp.PowCone3D(
                    -Z61 * p_1 * onesvec, psi61 * p_1 / (p_1 - 1), epsilon61, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z62 * p_2 * onesvec, psi62 * p_2 / (p_2 - 1), epsilon62, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z63 * p_3 * onesvec, psi63 * p_3 / (p_3 - 1), epsilon63, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z64 * p_4 * onesvec, psi64 * p_4 / (p_4 - 1), epsilon64, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z65 * p_5 * onesvec, psi65 * p_5 / (p_5 - 1), epsilon65, 1 / p_5
                ),
            ]
        else:
            alphas6 = np.arange(1, self.m_cvars + 1) * alpha / self.m_cvars
            weights6 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights6[i] = 2 * (i + 1) / self.m_cvars**2
            weights6[-1] = 1 / self.m_cvars

            t6 = cp.Variable((self.m_cvars, 1))
            Z6 = cp.Variable((T, self.m_cvars))
            tgconstraints = [Z6 * 1000 >= 0]

            TG_L = 0
            for i in range(self.m_cvars):
                TG_L += (
                    t6[i, 0] + 1 / alphas6[i] * probs.T @ Z6[:, i : i + 1]
                ) * weights6[i]
                tgconstraints += [
                    Z6[:, i : i + 1] * 1000 >= -X * 1000 - t6[i, 0] * 1000
                ]
            risk15 = TG_L

        # CVaR Range Model Variables

        VaR_2 = cp.Variable((1, 1))
        Z2 = cp.Variable((T, 1))

        if self.beta is None:
            beta = alpha
        else:
            beta = self.beta

        CVaR_G = VaR_2 + 1 / beta * probs.T @ Z2
        risk17 = CVaR_L - CVaR_G
        cvrgconstraints = [Z2 * 1000 <= 0, Z2 * 1000 <= -X * 1000 - VaR_2 * 1000]

        # Tail Gini Range Model Variables

        if probs is None:
            t7 = cp.Variable((1, 1))
            nu7 = cp.Variable((T, 1), nonneg=True)
            eta7 = cp.Variable((T, 1), nonneg=True)

            epsilon71 = cp.Variable((T, 1))
            psi71 = cp.Variable((T, 1))
            Z71 = cp.Variable((1, 1))
            Y71 = cp.Variable((1, 1), nonneg=True)

            epsilon72 = cp.Variable((T, 1))
            psi72 = cp.Variable((T, 1))
            Z72 = cp.Variable((1, 1))
            Y72 = cp.Variable((1, 1), nonneg=True)

            epsilon73 = cp.Variable((T, 1))
            psi73 = cp.Variable((T, 1))
            Z73 = cp.Variable((1, 1))
            Y73 = cp.Variable((1, 1), nonneg=True)

            epsilon74 = cp.Variable((T, 1))
            psi74 = cp.Variable((T, 1))
            Z74 = cp.Variable((1, 1))
            Y74 = cp.Variable((1, 1), nonneg=True)

            epsilon75 = cp.Variable((T, 1))
            psi75 = cp.Variable((T, 1))
            Z75 = cp.Variable((1, 1))
            Y75 = cp.Variable((1, 1), nonneg=True)

            if self.b_sim is None:
                b_sim = a_sim
            else:
                b_sim = self.b_sim

            tgrg_w = -owa.owa_tg(T, alpha=beta, a_sim=b_sim)

            c71 = tgrg_w.sum()
            c72 = tgrg_w.min()
            c73 = tgrg_w.max()
            d71 = norm(tgrg_w.flatten(), ord=p_1)
            d72 = norm(tgrg_w.flatten(), ord=p_2)
            d73 = norm(tgrg_w.flatten(), ord=p_3)
            d74 = norm(tgrg_w.flatten(), ord=p_4)
            d75 = norm(tgrg_w.flatten(), ord=p_5)

            TG_G = (
                c71 * t7
                - c72 * cp.sum(nu7)
                + d71 * Y71
                + d72 * Y72
                + d73 * Y73
                + d74 * Y74
                + d75 * Y75
                + c73 * cp.sum(eta7)
            )
            risk18 = TG_L + TG_G

            tgrgconstraints = [
                -X * 100
                + t7 * 100
                - nu7 * 100
                + eta7 * 100
                - epsilon71 * 100
                - epsilon72 * 100
                - epsilon73 * 100
                - epsilon74 * 100
                - epsilon75 * 100
                == 0,
                Z71 + Y71 == cp.sum(psi71),
                Z72 + Y72 == cp.sum(psi72),
                Z73 + Y73 == cp.sum(psi73),
                Z74 + Y74 == cp.sum(psi74),
                Z75 + Y75 == cp.sum(psi75),
                cp.PowCone3D(
                    -Z71 * p_1 * onesvec, psi71 * p_1 / (p_1 - 1), epsilon71, 1 / p_1
                ),
                cp.PowCone3D(
                    -Z72 * p_2 * onesvec, psi72 * p_2 / (p_2 - 1), epsilon72, 1 / p_2
                ),
                cp.PowCone3D(
                    -Z73 * p_3 * onesvec, psi73 * p_3 / (p_3 - 1), epsilon73, 1 / p_3
                ),
                cp.PowCone3D(
                    -Z74 * p_4 * onesvec, psi74 * p_4 / (p_4 - 1), epsilon74, 1 / p_4
                ),
                cp.PowCone3D(
                    -Z75 * p_5 * onesvec, psi75 * p_5 / (p_5 - 1), epsilon75, 1 / p_5
                ),
            ]
        else:
            betas6 = np.arange(1, self.m_cvars + 1) * beta / self.m_cvars
            weights6 = np.zeros((self.m_cvars,))
            for i in range(0, self.m_cvars - 1):
                weights6[i] = 2 * (i + 1) / self.m_cvars**2
            weights6[-1] = 1 / self.m_cvars

            t6 = cp.Variable((self.m_cvars, 1))
            Z6 = cp.Variable((T, self.m_cvars))
            tgrgconstraints = [Z6 * 1000 <= 0]

            TG_G = 0
            for i in range(self.m_cvars):
                TG_G += (
                    t6[i, 0] + 1 / betas6[i] * probs.T @ Z6[:, i : i + 1]
                ) * weights6[i]
                tgrgconstraints += [
                    Z6[:, i : i + 1] * 1000 <= -X * 1000 - t6[i, 0] * 1000
                ]
            risk18 = TG_L - TG_G

        # Kurtosis Model Variables

        if kurt is not None:
            W = cp.Variable((N, N), symmetric=True)
            M1 = cp.vstack([W, w.T])
            M2 = cp.vstack([w, np.ones((1, 1))])
            M3 = cp.hstack([M1, M2])
            ktconstraints = [M3 >> 0]

            if N > self.n_max_kurt:
                K = 2 * N
                g2 = cp.Variable((K, 1))
                risk19 = cp.pnorm(g2, p=2)
                A = af.block_vec_pq(kurt, N, N)
                s_A, V_A = np.linalg.eig(A)
                s_A = np.clip(s_A, 0, np.inf)

                Bi = []
                for i in range(K):
                    B = s_A[i] ** 0.5 * V_A[:, i]
                    B = B.reshape((N, N), order="F").real
                    Bi.append(B)

                for i in range(K):
                    ktconstraints += [g2[i, 0] == cp.trace(Bi[i] @ W)]
            else:
                L_2 = self.L_2
                S_2 = self.S_2
                Sqrt_Sigma_4 = S_2 @ kurt @ S_2.T
                Sqrt_Sigma_4 = sqrtm(Sqrt_Sigma_4)
                g2 = cp.Variable(nonneg=True)
                risk19 = g2
                z = L_2 @ cp.reshape(cp.vec(W, order="F"), (N * N, 1), order="F")
                ktconstraints += [cp.SOC(g2, Sqrt_Sigma_4 @ z)]

        # Semi Kurtosis Model Variables

        if self.skurt is not None:
            SW = cp.Variable((N, N), symmetric=True)
            SM1 = cp.vstack([SW, w.T])
            SM2 = cp.vstack([w, np.ones((1, 1))])
            SM3 = cp.hstack([SM1, SM2])
            sktconstraints = [SM3 >> 0]

            if N > self.n_max_kurt:
                K = 2 * N
                sg2 = cp.Variable((K, 1))
                risk20 = cp.pnorm(sg2, p=2)
                SA = af.block_vec_pq(self.skurt, N, N)
                s_SA, V_SA = np.linalg.eig(SA)
                s_SA = np.clip(s_SA, 0, np.inf)

                SBi = []
                for i in range(K):
                    SB = s_SA[i] ** 0.5 * V_SA[:, i]
                    SB = SB.reshape((N, N), order="F").real
                    SBi.append(SB)

                for i in range(K):
                    sktconstraints += [sg2[i, 0] == cp.trace(SBi[i] @ SW)]

            else:
                L_2 = self.L_2
                S_2 = self.S_2
                Sqrt_SSigma_4 = S_2 @ self.skurt @ S_2.T
                Sqrt_SSigma_4 = sqrtm(Sqrt_SSigma_4)
                sg2 = cp.Variable(nonneg=True)
                risk20 = sg2
                sz = L_2 @ cp.reshape(cp.vec(SW, order="F"), (N * N, 1), order="F")
                sktconstraints += [cp.SOC(sg2, Sqrt_SSigma_4 @ sz)]

        # Relativistic Value at Risk Variables

        kappa = self.kappa
        t3 = cp.Variable((1, 1))
        s3 = cp.Variable((1, 1), nonneg=True)
        omega3 = cp.Variable((T, 1))
        psi3 = cp.Variable((T, 1))
        theta3 = cp.Variable((T, 1))
        epsilon3 = cp.Variable((T, 1))

        rlvarconstraints = [
            cp.constraints.power.PowCone3D(
                s3 * (1 + kappa) / (2 * kappa) * onesvec,
                psi3 * (1 + kappa) / kappa,
                epsilon3,
                1 / (1 + kappa),
            ),
            cp.constraints.power.PowCone3D(
                omega3 / (1 - kappa),
                theta3 / kappa,
                -s3 / (2 * kappa) * onesvec,
                (1 - kappa),
            ),
            -X * 1000 - t3 * 1000 + epsilon3 * 1000 + omega3 * 1000 <= 0,
        ]

        ln_k = ((1 / (alpha * T)) ** kappa - (1 / (alpha * T)) ** (-kappa)) / (
            2 * kappa
        )
        RLVaR_L = t3 + ln_k * s3 + T * probs.T @ (psi3 + theta3)
        risk21 = RLVaR_L

        # Relativistic Drawdown at Risk Variables

        t4 = cp.Variable((1, 1))
        s4 = cp.Variable((1, 1), nonneg=True)
        omega4 = cp.Variable((T, 1))
        psi4 = cp.Variable((T, 1))
        theta4 = cp.Variable((T, 1))
        epsilon4 = cp.Variable((T, 1))

        rldarconstraints = [
            cp.constraints.power.PowCone3D(
                s4 * (1 + kappa) / (2 * kappa) * onesvec,
                psi4 * (1 + kappa) / kappa,
                epsilon4,
                1 / (1 + kappa),
            ),
            cp.constraints.power.PowCone3D(
                omega4 / (1 - kappa),
                theta4 / kappa,
                -s4 / (2 * kappa) * onesvec,
                (1 - kappa),
            ),
            U[1:] * 1000 - t4 * 1000 + epsilon4 * 1000 + omega4 * 1000 <= 0,
        ]

        risk22 = t4 + ln_k * s4 + T * probs.T @ (psi4 + theta4)

        # Entropic Value at Risk Range Model Variables

        t8 = cp.Variable((1, 1))
        s8 = cp.Variable((1, 1), nonpos=True)
        u8 = cp.Variable((T, 1))
        EVaR_G = t8 + s8 * np.log(1 / beta)
        risk23 = EVaR_L - EVaR_G
        evrgconstraints = [probs.T @ u8 * 1000 >= s8 * 1000]
        evrgconstraints += [
            cp.ExpCone(X * 1000 + t8 * 1000, onesvec @ -s8 * 1000, -u8 * 1000)
        ]

        # Relativistic Value at Risk Range Variables

        if self.kappa_g is None:
            kappa_g = kappa
        else:
            kappa_g = self.kappa_g

        t9 = cp.Variable((1, 1))
        s9 = cp.Variable((1, 1), nonpos=True)
        omega9 = cp.Variable((T, 1))
        psi9 = cp.Variable((T, 1))
        theta9 = cp.Variable((T, 1))
        epsilon9 = cp.Variable((T, 1))

        rvrgconstraints = [
            cp.constraints.power.PowCone3D(
                -s9 * (1 + kappa_g) / (2 * kappa_g) * onesvec,
                -psi9 * (1 + kappa_g) / kappa_g,
                -epsilon9,
                1 / (1 + kappa_g),
            ),
            cp.constraints.power.PowCone3D(
                -omega9 / (1 - kappa_g),
                -theta9 / kappa_g,
                s9 / (2 * kappa_g) * onesvec,
                (1 - kappa_g),
            ),
            X * 1000 + t9 * 1000 - epsilon9 * 1000 - omega9 * 1000 <= 0,
        ]

        ln_k_g = ((1 / (beta * T)) ** kappa_g - (1 / (beta * T)) ** (-kappa_g)) / (
            2 * kappa_g
        )

        RLVaR_G = t9 + ln_k_g * s9 + T * probs.T @ (psi9 + theta9)
        risk24 = RLVaR_L - RLVaR_G

        # Even Moment of order 2 * p_em Risk Variables

        p_em = self.p_em
        u10 = cp.Variable((T, 1))
        theta10 = cp.Variable((T, 1))
        g10 = cp.Variable(nonneg=True)

        emconstraints = [
            cp.sum(u10) <= g10,
            cp.PowCone3D(u10 / probs, g10 * onesvec, theta10, 1 / p_em),
            cp.PowCone3D(theta10, onesvec, Rc @ w, 1 / 2),
        ]

        risk25 = g10

        # Even Semi Moment of order 2 * p_esm Risk Variables

        p_esm = self.p_esm
        y = cp.Variable((T, 1), nonneg=True)
        u11 = cp.Variable((T, 1))
        theta11 = cp.Variable((T, 1))
        g11 = cp.Variable(nonneg=True)

        esmconstraints = [
            cp.sum(u11) <= g11,
            cp.PowCone3D(u11 / probs, g11 * onesvec, theta11, 1 / p_esm),
            cp.PowCone3D(theta11, onesvec, y, 1 / 2),
            y >= -Rc @ w,
        ]

        risk26 = g11

        # Expectile Risk Variables

        tau = self.tau
        t10 = cp.Variable()
        d_pos10 = cp.Variable((T, 1), nonneg=True)
        d_neg10 = cp.Variable((T, 1), nonneg=True)

        exptconstraints = [
            (1 - tau) * probs.T @ d_pos10 == tau * probs.T @ d_neg10,
            -X - t10 == d_pos10 - d_neg10,
        ]

        risk27 = t10

        # Expectile of Drawdowns Risk Variables

        t11 = cp.Variable()
        d_pos11 = cp.Variable((T, 1), nonneg=True)
        d_neg11 = cp.Variable((T, 1), nonneg=True)

        eddconstraints = [
            (1 - tau) * probs.T @ d_pos11 == tau * probs.T @ d_neg11,
            U[1:] - t11 == d_pos11 - d_neg11,
        ]

        risk28 = t11

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            constraints += [A @ w - B @ k <= 0]

        # Problem Return Constraint

        if self.lowerret is not None:
            constraints += [ret >= self.lowerret * k]

        # Defining risk function

        if rm == "MV":
            risk = risk1
            constraints += devconstraints
        elif rm == "MAD":
            risk = risk2
            constraints += madconstraints
        elif rm == "MSV":
            risk = risk3
            constraints += madconstraints
        elif rm == "CVaR":
            risk = risk4
            constraints += cvarconstraints
        elif rm == "FLPM":
            risk = risk6
            constraints += lpmconstraints
        elif rm == "SLPM":
            risk = risk7
            constraints += lpmconstraints
        elif rm == "CDaR":
            risk = risk10
            constraints += ddconstraints
            constraints += cdarconstraints
        elif rm == "UCI":
            risk = risk11
            constraints += ddconstraints
        elif rm == "EVaR":
            risk = risk12
            constraints += evarconstraints
        elif rm == "EDaR":
            risk = risk13
            constraints += ddconstraints
            constraints += edarconstraints
        elif rm == "GMD":
            risk = risk14
            constraints += gmdconstraints
        elif rm == "TG":
            risk = risk15
            constraints += tgconstraints
        elif rm == "CVRG":
            risk = risk17
            constraints += cvarconstraints
            constraints += cvrgconstraints
        elif rm == "TGRG":
            risk = risk18
            constraints += tgconstraints
            constraints += tgrgconstraints
        elif rm == "KT":
            if kurt is not None:
                risk = risk19
                constraints += ktconstraints
            else:
                raise ValueError(
                    "First you need to calculate Cokurtosis Square Matrix."
                )
        elif rm == "SKT":
            if self.skurt is not None:
                risk = risk20
                constraints += sktconstraints
            else:
                raise ValueError(
                    "First you need to calculate Semi Cokurtosis Square Matrix."
                )
        elif rm == "RLVaR":
            risk = risk21
            constraints += rlvarconstraints
        elif rm == "RLDaR":
            risk = risk22
            constraints += ddconstraints
            constraints += rldarconstraints
        elif rm == "EVRG":
            risk = risk23
            constraints += evarconstraints
            constraints += evrgconstraints
        elif rm == "RVRG":
            risk = risk24
            constraints += rlvarconstraints
            constraints += rvrgconstraints
        elif rm == "EM":
            risk = risk25
            constraints += emconstraints
        elif rm == "ESM":
            risk = risk26
            constraints += esmconstraints
        elif rm == "EXPT":
            risk = risk27
            constraints += exptconstraints
        elif rm == "EDD":
            risk = risk28
            constraints += ddconstraints
            constraints += eddconstraints

        # Risk budgeting constraint

        if model == "FC":
            # log_w = cp.Variable((N_f, 1))
            constraints += [
                rb.T @ cp.log(w1) >= 1,
                # rb.T @ log_w >= 1,
                # cp.ExpCone(log_w * 1000, np.ones((N_f, 1)) * 1000, w1 * 1000),
            ]
        else:
            log_w = cp.Variable((N, 1))
            constraints += [
                w * 1000 >= 0,
                # rb.T @ cp.log(w) >= 1,
                rb.T @ log_w >= 1,
                cp.ExpCone(log_w * 1000, np.ones((N, 1)) * 1000, w * 1000),
            ]

        constraints += [
            cp.sum(w) * 1000 == k * 1000,
        ]

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function

        objective = cp.Minimize(risk * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if rm == "EVaR":
                self.z_EVaR = s1.value
            if rm == "EDaR":
                self.z_EDaR = s2.value
            if rm == "RLVaR":
                self.z_RLVaR = s3.value
            if rm == "RLDaR":
                self.z_RLDaR = s4.value
            weights = np.array(w.value, ndmin=2).T
            if model == "FC":
                weights = weights / np.array(k.value)
            else:
                weights = np.abs(weights) / np.sum(np.abs(weights))

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.rp_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.rp_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.rp_optimal

    def rrp_optimization(
        self,
        model: str = "Classic",
        version: str = "A",
        l: float = 1,
        b: ArrayLike | float | None = None,
        hist: bool = True,
    ):
        r"""
        This method that calculates the relaxed risk parity portfolio according
        to the optimization model and version selected by the user
        :cite:`a-GambetaKwon`. The general problem that solves is:

        .. math::
            \begin{aligned}
            \min_{w} & \quad \psi - \gamma \\
            \text{s.t.} & \quad \zeta = \Sigma w \\
            & \quad w^{T} \Sigma w \leq \left ( \psi^{2} - \rho^{2} \right ) \\
            & \quad w_{i} \zeta_{i} \geq \gamma^{2} \mathbf{b}_{i} & \forall i=1 , \ldots , N \\
            & \quad \lambda w^{T} \Theta w \leq \rho^{2} \\
            & \quad \mu w \geq \overline{\mu} \\
            & \quad Aw \leq b \\
            & \quad \sum^{N}_{i=1} w_{i} = 1 \\
            & \quad \psi, \gamma, \rho, w  \geq 0 \\
            \end{aligned}

        Where:

        :math:`w`: is the vector of weights of the optimum portfolio.

        :math:`\mu`: is the vector of expected returns.

        :math:`\Sigma`: is the covariance matrix of assets returns.

        :math:`\psi`: is the average risk of the portfolio.

        :math:`\gamma`: is the lower bound of each asset risk constribution.

        :math:`\mathbf{b}`: is the vector of risk constribution targets.

        :math:`\zeta_{i}`: is the marginal risk of asset :math:`i`.

        :math:`\rho`: is a regularization variable.

        :math:`\lambda`: is a penalty parameter of :math:`\rho`.

        :math:`\Theta = \text{diag}(\Sigma)`

        :math:`Aw \leq b`: is a set of linear constraints on asset weights.

        Parameters
        ----------
        model : str can be 'Classic' or 'FM'
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': use estimates of expected return vector and covariance matrix that depends on historical data.
            - 'FM': use estimates of expected return vector and covariance matrix based on a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        version : str can be 'A', 'B' or 'C'
            Relaxed risk parity model version proposed in :cite:`a-RichardRoncalli`.
            The default is 'A'. Possible values are:

            - 'A': without regularization and penalization constraints.
            - 'B': with regularization constraint but without penalization constraint.
            - 'C': with regularization and penalization constraints.

        l : float, optional
            The penalization factor of penalization constraints. Only used with
            version 'C'. The default is 1.
        b : float, optional
            The vector of risk constraints per asset.
            The default is 1/n (number of assets).
        hist : bool, optional
            Indicate what kind of covariance matrix is used.
            If model = 'FM', True means historical covariance and
            False means Risk Factor model for covariance. The default is
            True.

        Returns
        -------
        rrp_optimal : DataFrame
            The weights of optimal portfolio.

        """

        # General model Variables

        mu = None
        sigma = None
        if model == "Classic":
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_ep, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
        else:
            raise ValueError(
                "Parameter model does not support the value '" + model + "'"
            )

        if version not in ["A", "B", "C"]:
            raise ValueError(
                "Parameter version does not support the value '" + version + "'"
            )

        # General Model Variables

        _, N = sigma.shape

        if b is None:
            rb = np.ones((N, 1))
            rb = rb / N
        else:
            self.b = np.array(b, ndmin=2)
            rb = self.b

        w = cp.Variable((mu.shape[1], 1))
        ret = mu @ w

        # RRP Model Variables

        G = sqrtm(sigma)
        Theta = np.diag(np.sqrt(np.diag(sigma)))
        psi = cp.Variable(nonneg=True)
        rho = cp.Variable(nonneg=True)
        gamma = cp.Variable(nonneg=True)
        zeta = cp.Variable((mu.shape[1], 1))
        risk = psi - gamma

        # General Model Constraints

        constraints = [
            zeta == sigma @ w,
            cp.sum(w) == 1,
            gamma >= 0,
            psi >= 0,
            zeta >= 0,
            w >= 0,
        ]

        for i in range(mu.shape[1]):
            constraints += [
                cp.SOC(
                    w[i, 0] + zeta[i, 0],
                    cp.vstack([2 * gamma * rb[i] ** 0.5, w[i, 0] - zeta[i, 0]]),
                )
            ]

        # Specific Model Constraints

        if version == "A":
            constraints += [cp.SOC(psi, G.T @ w)]
        elif version == "B":
            constraints += [
                cp.SOC(
                    2 * psi,
                    cp.vstack([2 * G.T @ w, -2 * rho * np.ones((1, 1))]),
                )
            ]
            constraints += [cp.SOC(rho, G.T @ w)]
        elif version == "C":
            constraints += [
                cp.SOC(
                    2 * psi,
                    cp.vstack([2 * G.T @ w, -2 * rho * np.ones((1, 1))]),
                )
            ]
            constraints += [cp.SOC(rho, l**0.5 * Theta.T @ w)]

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            constraints += [A @ w - B <= 0]

        # Problem Return Constraint

        if self.lowerret is not None:
            constraints += [ret >= self.lowerret]

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function

        objective = cp.Minimize(risk * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            weights = np.array(w.value, ndmin=2).T
            weights = np.abs(weights) / np.sum(np.abs(weights))

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.rrp_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.rrp_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.rrp_optimal

    def wc_optimization(
        self,
        obj: str = "Sharpe",
        rf: float = 0,
        l: float = 2,
        Umu: str = "box",
        Ucov: str = "box",
    ):
        r"""
        This method that calculates the worst case mean variance portfolio
        according to the objective function and uncertainty sets selected by
        the user.

        Parameters
        ----------
        obj : str can be {'MinRisk', 'Utility', 'Sharpe' or 'MaxRet'}.
            Objective function of the optimization model.
            The default is 'Sharpe'. Possible values are:

            - 'MinRisk': Minimize the worst case formulation of the selected risk measure.
            - 'Utility': Maximize the worst case formulation of the Utility function :math:`\mu w - l \phi_{i}(w)`.
            - 'Sharpe': Maximize the worst case formulation of the risk adjusted return ratio based on the selected risk measure.
            - 'MaxRet': Maximize the worst case formulation of the expected return of the portfolio.

        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            The default is 0.
        l : scalar, optional
            Risk aversion factor of the 'Utility' objective function.
            The default is 2.
        Umu : str, optional
            The type of uncertainty set for the mean vector used in the model.
            The default is 'box'. Possible values are:

            - 'box': Use a box uncertainty set for the mean vector.
            - 'ellip': Use a elliptical uncertainty set for the mean vector.
            - None: Don't use an uncertainty set for mean vector.

        Ucov : str, optional
            The type of uncertainty set for the covariance matrix used in the model.
            The default is 'box'. Possible values are:

            - 'box': Use a box uncertainty set for the covariance matrix.
            - 'ellip': Use a elliptical uncertainty set for the covariance matrix.
            - None: Don't use an uncertainty set for covariance matrix.

        Returns
        -------
        wc_optimal : DataFrame
            The weights of optimal portfolio.

        """

        if obj not in ["MinRisk", "Utility", "Sharpe", "MaxRet"]:
            raise ValueError("Parameter obj does not support the value '" + obj + "'")

        # General model Variables

        mu = self.mu.to_numpy()
        sigma = self.cov.to_numpy()
        returns = self.returns.to_numpy()

        cov_l = self.cov_l.to_numpy()
        cov_u = self.cov_u.to_numpy()
        cov_mu = self.cov_mu.to_numpy()
        cov_sigma = self.cov_sigma.to_numpy()
        d_mu = self.d_mu.to_numpy()
        k_mu = self.k_mu
        k_sigma = self.k_sigma

        T, N = returns.shape
        w = cp.Variable((N, 1))
        Au = cp.Variable((N, N), symmetric=True)
        Al = cp.Variable((N, N), symmetric=True)
        Z = cp.Variable((N, N), symmetric=True)

        k = cp.Variable((1, 1))
        rf0 = rf
        g = cp.Variable(nonneg=True)

        constraints = []

        # Uncertainty Sets for Mean Vector

        if Umu == "box":
            #            if obj == "Sharpe":
            #                constraints += [mu @ w - d_mu @ cp.abs(w) - rf0 * k >= 1]
            #            else:
            ret = mu @ w - d_mu @ cp.abs(w)
        elif Umu == "ellip":
            #            if obj == "Sharpe":
            #                constraints += [
            #                    mu @ w - k_mu * cp.pnorm(sqrtm(cov_mu) @ w, 2) - rf0 * k >= 1
            #                ]
            #            else:
            ret = mu @ w - k_mu * cp.pnorm(sqrtm(cov_mu) @ w, 2)
        else:
            #            if obj == "Sharpe":
            #                constraints += [mu @ w - rf0 * k >= 1]
            #            else:
            ret = mu @ w

        # SDP Model Variables

        sdpmodel = False
        if (
            self.network_sdp is not None
            or self.cluster_sdp is not None
            or Ucov in ["box", "ellip"]
        ):
            sdpmodel = True

        if sdpmodel:
            W = cp.Variable((N, N), symmetric=True)
            M1 = cp.vstack([W, w.T])
            if obj == "Sharpe":
                M2 = cp.vstack([w, k])
            else:
                M2 = cp.vstack([w, np.ones((1, 1))])
            M3 = cp.hstack([M1, M2])
            sdpconstraints = [M3 >> 0]

        # Uncertainty Sets for Covariance Matrix

        if Ucov == "box":
            risk = cp.trace(Au @ cov_u) - cp.trace(Al @ cov_l)
            constraints += [W == Au - Al, Au >= 0, Al >= 0]
        elif Ucov == "ellip":
            risk = cp.trace(sigma @ (W + Z))
            risk += k_sigma * cp.pnorm(
                sqrtm(cov_sigma) @ (cp.vec(W, order="F") + cp.vec(Z, order="F")), 2
            )
            constraints += [Z >> 0]
        else:
            if sdpmodel:
                risk = cp.trace(sigma @ w)
            else:
                G = sqrtm(sigma)
                risk = g**2
                constraints += [cp.SOC(g, G.T @ w)]

        # Boolean Variables

        flag_int = False
        if (
            self.card is not None
            or self.network_ip is not None
            or self.cluster_ip is not None
            or (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            )
        ):
            flag_int = True
            if obj == "Sharpe":
                e = cp.Variable((mu.shape[1], 1), boolean=True)
                e1 = cp.Variable((mu.shape[1], 1))
            else:
                e = cp.Variable((mu.shape[1], 1), boolean=True)

        # Problem Weight Constraints

        if obj == "Sharpe":
            constraints += [cp.sum(w) == self.budget * k, k * 1000 >= 0]
            if self.sht is False:
                constraints += [w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w <= self.upperlng * e1,
                        w >= self.lowerlng * e1,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng * k,
                        w >= self.lowerlng * k,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000
                    <= (self.budget + self.budgetsht) * k * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * k * 1000,
                ]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w >= -min(self.uppersht, self.budgetsht) * e1,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e1,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * k,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * k,
                    ]
        else:
            constraints += [cp.sum(w) == self.budget]
            if self.sht is False:
                constraints += [w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        w <= self.upperlng * e,
                        w >= self.lowerlng * e,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng,
                        w >= self.lowerlng,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000 <= (self.budget + self.budgetsht) * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * 1000,
                ]
                if flag_int:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * e,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht),
                        w <= min(self.upperlng, (self.budget + self.budgetsht)),
                    ]

        if flag_int:

            # Cardinality Constraint

            if self.card is not None:
                constraints += [
                    cp.sum(e) <= self.card,
                ]

            # Integer Constraint

            if (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            ):
                e_set = {}
                for key in self.aintinequality.keys():
                    if min(self.aintinequality[key].shape) > 0:
                        constraints += [
                            self.aintinequality[key] @ e <= self.bintinequality[key]
                        ]
                    if min(self.cintinequality[key].shape) > 0:
                        e_set[key] = cp.Variable(
                            (self.cintinequality[key].shape[0], 1), boolean=True
                        )
                        constraints += [
                            self.cintinequality[key] @ e
                            <= cp.multiply(self.dintinequality[key], e_set[key]),
                            self.eintinequality[key] @ e_set[key]
                            <= self.fintinequality[key],
                        ]

            # Network IP Constraint

            if self.network_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.network_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]

            # Cluster IP Constraint

            if self.cluster_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.cluster_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]
        else:

            # Network SDP Constraint

            if self.network_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.network_sdp, ndmin=2), W) == 0
                ]

            # Cluster SDP Constraint

            if self.cluster_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.cluster_sdp, ndmin=2), W) == 0
                ]

        # Number of effective assets constraints

        if self.nea is not None:
            if obj == "Sharpe":
                constraints += [cp.sum_squares(w) * 1000 <= 1 / self.nea * k * 1000]
            else:
                constraints += [cp.sum_squares(w) * 1000 <= 1 / self.nea * 1000]

        # Tracking Error Model Variables

        c = np.array(self.benchweights, ndmin=2)
        if self.kindbench is True:
            bench = returns @ c
        elif self.kindbench is False:
            bench = np.array(self.benchindex, ndmin=2)

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            if obj == "Sharpe":
                constraints += [A @ w - B @ k <= 0]
            else:
                constraints += [A @ w - B <= 0]

        # Tracking error Constraints

        if obj == "Sharpe":
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench @ k, "fro") / np.sqrt(T - 1)
                constraints += [TE_1 <= self.TE * k]
        else:
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench, "fro") / np.sqrt(T - 1)
                constraints += [TE_1 <= self.TE]

        # Turnover Constraints

        if obj == "Sharpe":
            if self.allowTO is True:
                TO_1 = cp.abs(w - c @ k) * 1000
                constraints += [TO_1 <= self.turnover * k * 1000]
        else:
            if self.allowTO is True:
                TO_1 = cp.abs(w - c) * 1000
                constraints += [TO_1 <= self.turnover * 1000]

        # Problem centrality measures constraints

        if self.acentrality is not None and self.bcentrality is not None:
            if obj == "Sharpe":
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2) * k
                ]
            else:
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2)
                ]

        # SDP constraints

        if sdpmodel is True:
            constraints += sdpconstraints

        # Frontier Variables

        portafolio = {}
        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function
        if obj == "Sharpe":
            #            objective = cp.Minimize(risk * 1000)
            objective = cp.Maximize(ret * 1000 - rf0 * k * 1000)
            constraints += [risk <= 1]
        elif obj == "MinRisk":
            objective = cp.Minimize(risk * 1000)
        elif obj == "Utility":
            objective = cp.Maximize(ret * 1000 - l * risk * 1000)
        elif obj == "MaxRet":
            objective = cp.Maximize(ret * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if obj == "Sharpe":
                weights = np.array(w.value / k.value, ndmin=2).T
            else:
                weights = np.array(w.value, ndmin=2).T

            if self.sht is False:
                weights = np.abs(weights) / np.sum(np.abs(weights)) * self.budget

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.wc_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.wc_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.wc_optimal

    def frc_optimization(
        self,
        model: str = "Classic",
        obj: str = "Sharpe",
        kelly: str | None = None,
        rf: float = 0,
        l: float = 2,
        hist: bool = True,
    ):
        r"""
        This method that calculates the risk parity portfolio using the risk
        budgeting approach :cite:`a-Cajas13` according to the objective function
        selected by the user. The general problem that solves is:

        .. math::
            \begin{aligned}
            \underset{w_{f}}{\text{optimize}} & \quad F(w)\\
            \text{s.t.} & \quad \begin{bmatrix} W_{\text{f}}  & w_{\text{f}} \\ w^{\prime}_{\text{f}} & 1 \end{bmatrix} \succeq 0 \\
            & \quad A w \leq b \\
            & \quad w = (B^{\prime})^{+} w_{\text{f}} \\
            & \quad A_{\text{frc}} \text{diag}\left ( \bar{\Sigma} W_{\text{f}} \right) \leq b_{\text{frc}} \, \text{Tr} \left ( \bar{\Sigma} W_{\text{f}} \right ) \\
            & \quad W_{\text{f}} \in \mathbf{S}^{n}\\
            \end{aligned}

        Where:

        :math:`w_f` are the weights of the risk factors.

        :math:`W_f`: is the symmetric matrix variable that approximates :math:`w_f w^{\prime}_f`.

        :math:`B` is the loadings matrix.

        :math:`Aw \leq b`: is a set of linear constraints on asset weights.

        :math:`\bar{\Sigma} = \left ((B^{\prime})^{+} \right )^{\prime} \Sigma (B^{\prime})^{+} $, $X_{\text{f}}`.

        :math:`A_{\text{frc}} \text{diag}\left ( \bar{\Sigma} W_{\text{f}} \right) \leq b_{\text{frc}} \, \text{Tr} \left ( \bar{\Sigma} W_{\text{f}} \right )`: is a set of linear factor risk contribution constraints.

        Parameters
        ----------
        model : str can be 'Classic' or 'FM'
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': uses estimates of expected return vector and covariance matrix that depends on historical data.
            - 'FM': uses estimates of expected return vector and covariance matrix based on a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        obj : str can be {'MinRisk', 'Utility', 'Sharpe' or 'MaxRet'}.
            Objective function of the optimization model.
            The default is 'Sharpe'. Possible values are:

            - 'MinRisk': Minimize the selected risk measure.
            - 'Utility': Maximize the Utility function :math:`\mu w - l \phi_{i}(w)`.
            - 'Sharpe': Maximize the risk adjusted return ratio based on the selected risk measure.
            - 'MaxRet': Maximize the expected return of the portfolio.

        kelly : str, optional
            Method used to calculate mean return. Possible values are: None for
            arithmetic mean return, "approx" for approximate mean logarithmic
            return using first and second moment and "exact" for mean logarithmic
            return. The default is None.
        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            The default is 0.
        l : scalar, optional
            Risk aversion factor of the 'Utility' objective function.
            The default is 2.
        hist : bool, optional
            Indicate what kind of returns are used to calculate risk measures
            that depends on scenarios (All except 'MV' risk measure).
            If model = 'FM', True means historical covariance and returns and
            False means Risk Factor model for covariance and returns. The
            default is True.

        Returns
        -------
        frc_optimal : DataFrame
            The weights of optimal portfolio.

        """

        if model not in ["Classic", "FM", "EP"]:
            raise ValueError(
                "Parameter model does not support the value '" + model + "'"
            )
        if obj not in ["MinRisk", "Utility", "Sharpe", "MaxRet"]:
            raise ValueError("Parameter rm does not support the value '" + obj + "'")

        # General model Variables

        mu = None
        sigma = None
        returns = None
        if model == "Classic":
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_ep, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
            returns = np.array(self.returns, ndmin=2)

        # General Model Variables

        T, N = returns.shape
        onesvec = np.ones((T, 1))

        if self.B.shape[1] == len(self.factorslist):
            B1 = self.B.to_numpy()
        else:
            B1 = self.B.to_numpy()[:, 1:]

        if self.feature_selection == "PCR":
            mean = np.array(np.mean(self.factors, axis=0), ndmin=2)
            std = np.array(np.std(self.factors, axis=0, ddof=1), ndmin=2)
            X_std = (np.array(self.factors, ndmin=2) - mean) / std
            if 0 < self.n_components < 1:
                pca = PCA(n_components=self.n_components)
            elif self.n_components >= 1:
                pca = PCA(n_components=int(self.n_components))
            pca.fit(X_std)
            V_p = pca.components_.T
            B1 = (pinv(V_p) @ (B1.T * std.T)).T

        B2 = pinv(B1.T)
        N_f = B2.shape[1]
        w1 = cp.Variable((N_f, 1))
        w = B2 @ w1

        k = cp.Variable((1, 1))
        gr = cp.Variable((T, 1))
        g = cp.Variable(nonneg=True)
        rf0 = rf

        constraints = []

        # Variance Variables

        W1 = cp.Variable((N_f, N_f), symmetric=True)
        M1 = cp.vstack([W1, w1.T])
        if obj == "Sharpe":
            M2 = cp.vstack([w1, k])
        else:
            M2 = cp.vstack([w1, np.ones((1, 1))])
        M3 = cp.hstack([M1, M2])

        risk = cp.trace(B2.T @ sigma @ B2 @ W1)
        constraints += [M3 >> 0]

        # Return Variables

        if model == "Classic":
            if kelly == "exact":
                if obj == "Sharpe":
                    ret = 1 / T * cp.sum(gr)
                    constraints += [cp.ExpCone(gr, onesvec @ k, k + returns @ w)]
                else:
                    ret = 1 / T * cp.sum(cp.log(1 + returns @ w))
            elif kelly == "approx":
                if obj == "Sharpe":
                    ret = mu @ w - 0.5 * cp.quad_over_lin(g, k)
                    constraints += [cp.SOC(g, sqrtm(sigma) @ w)]
                else:
                    ret = mu @ w - 0.5 * g**2
            elif kelly is None:
                ret = mu @ w
        else:
            ret = mu @ w

        # Problem Weight Constraints

        if obj == "Sharpe":
            constraints += [cp.sum(w) == self.budget * k, k * 1000 >= 0]
            if self.sht is False:
                constraints += [
                    w <= self.upperlng * k,
                    w >= self.lowerlng * k,
                    w * 1000 >= 0,
                ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000
                    <= (self.budget + self.budgetsht) * k * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * k * 1000,
                    w >= -min(self.uppersht, self.budgetsht) * k * 1000,
                    w <= min(self.upperlng, (self.budget + self.budgetsht)) * k * 1000,
                ]
        else:
            constraints += [cp.sum(w) == self.budget]
            if self.sht is False:
                constraints += [w <= self.upperlng, w >= self.lowerlng, w * 1000 >= 0]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000 <= (self.budget + self.budgetsht) * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * 1000,
                    w >= -min(self.uppersht, self.budgetsht) * 1000,
                    w <= min(self.upperlng, (self.budget + self.budgetsht)) * 1000,
                ]

        # Network SDP Constraint

        if self.network_sdp is not None:
            constraints += [cp.multiply(np.array(self.network_sdp, ndmin=2), W1) == 0]

        # Cluster SDP Constraint

        if self.cluster_sdp is not None:
            constraints += [cp.multiply(np.array(self.cluster_sdp, ndmin=2), W1) == 0]

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            if obj == "Sharpe":
                constraints += [A @ w - B @ k <= 0]
            else:
                constraints += [A @ w - B <= 0]

        # Problem Linear Risk Contribution Constraints

        if self.afrcinequality is not None and self.bfrcinequality is not None:
            A_frc = np.array(self.afrcinequality, ndmin=2) * 1000
            B_frc = np.array(self.bfrcinequality, ndmin=2) * 1000
            constraints += [
                A_frc @ cp.reshape(cp.diag(B2.T @ sigma @ B2 @ W1), (N_f, 1), order="F")
                - B_frc * risk
                <= 0
            ]

        # Number of Effective Assets Constraints

        if self.nea is not None:
            if obj == "Sharpe":
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5 * k]
            else:
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5]

        # Tracking Error Model Variables

        c = np.array(self.benchweights, ndmin=2)
        if self.kindbench is True:
            bench = returns @ c
        elif self.kindbench is False:
            bench = np.array(self.benchindex, ndmin=2)

        # Tracking error Constraints

        if obj == "Sharpe":
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench @ k, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * k * 1000]
        else:
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * 1000]

        # Turnover Constraints

        if obj == "Sharpe":
            if self.allowTO is True:
                TO_1 = cp.abs(w - c @ k) * 1000
                constraints += [TO_1 <= self.turnover * k * 1000]
        else:
            if self.allowTO is True:
                TO_1 = cp.abs(w - c) * 1000
                constraints += [TO_1 <= self.turnover * 1000]

        # Problem return Constraints

        if self.lowerret is not None:
            if obj == "Sharpe":
                constraints += [ret >= self.lowerret * k]
            else:
                constraints += [ret >= self.lowerret]

        # Problem centrality measures constraints

        if self.acentrality is not None and self.bcentrality is not None:
            if obj == "Sharpe":
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2) * k
                ]
            else:
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2)
                ]

        # Problem risk Constraints

        if self.upperdev is not None:
            if obj == "Sharpe":
                constraints += [risk <= self.upperdev**2 * k]
            else:
                constraints += [risk <= self.upperdev**2]

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function
        if obj == "Sharpe":
            if model == "Classic":
                if kelly == "exact":
                    constraints += [risk <= 1]
                    objective = cp.Maximize(ret * 1000 - rf0 * k * 1000)
                elif kelly == "approx":
                    constraints += [risk <= 1]
                    objective = cp.Maximize(ret - rf0 * k)
                elif kelly is None:
                    if (mu < 0).all():
                        constraints += [risk <= 1]
                        objective = cp.Maximize(ret - rf0 * k)
                    else:
                        constraints += [ret - rf0 * k == 1]
                        objective = cp.Minimize(risk * 1000)
            else:
                if (mu < 0).all():
                    constraints += [risk <= 1]
                    objective = cp.Maximize(ret - rf0 * k)
                else:
                    constraints += [ret - rf0 * k == 1]
                    objective = cp.Minimize(risk * 1000)
        elif obj == "MinRisk":
            objective = cp.Minimize(risk * 1000)
        elif obj == "Utility":
            objective = cp.Maximize(ret - l * risk)
        elif obj == "MaxRet":
            objective = cp.Maximize(ret * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if obj == "Sharpe":
                weights = np.array(w.value / k.value, ndmin=2).T
            else:
                weights = np.array(w.value, ndmin=2).T

            if self.sht is False:
                weights = np.abs(weights) / np.sum(np.abs(weights)) * self.budget

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.frc_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.frc_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.frc_optimal

    def owa_optimization(
        self,
        obj: str = "Sharpe",
        owa_w: ArrayLike | None = None,
        kelly: str | None = None,
        rf: float = 0,
        l: float = 2,
    ):
        r"""
        This method that calculates the owa optimal portfolio according to the
        weight vector given by the user. The general problem that
        solves is:

        .. math::
            \begin{align}
            &\underset{w}{\text{optimize}} & & F(w)\\
            &\text{s. t.} & & Aw \leq b\\
            \end{align}

        Where:

        :math:`F(w)` is the objective function based on an owa risk measure.

        :math:`Aw \leq b` is a set of linear constraints on asset weights.

        Parameters
        ----------
        obj : str can be {'MinRisk', 'Utility', 'Sharpe' or 'MaxRet'}.
            Objective function of the optimization model.
            The default is 'Sharpe'. Possible values are:

            - 'MinRisk': Minimize the selected risk measure.
            - 'Utility': Maximize the Utility function :math:`\mu w - l \phi_{i}(w)`.
            - 'Sharpe': Maximize the risk adjusted return ratio based on the selected risk measure.
            - 'MaxRet': Maximize the expected return of the portfolio.

        owa_w : 1darray, optional
            The owa weight used to define the owa risk measure.
            The default is 'MV'. Possible values are:
        kelly : str, optional
            Method used to calculate mean return. Possible values are: None for
            arithmetic mean return, "approx" for approximate mean logarithmic
            return using first and second moment and "exact" for mean logarithmic
            return. The default is None.
        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            The default is 0.
        l : scalar, optional
            Risk aversion factor of the 'Utility' objective function.
            The default is 2.

        Returns
        -------
        owa_optimal : DataFrame
            The weights of optimal portfolio.

        """

        if obj not in ["MinRisk", "Utility", "Sharpe", "MaxRet"]:
            raise ValueError("Parameter obj does not support the value '" + obj + "'")

        # General model Variables

        mu = np.array(self.mu, ndmin=2)
        sigma = np.array(self.cov, ndmin=2)
        returns = np.array(self.returns, ndmin=2)

        w = cp.Variable((mu.shape[1], 1))
        k = cp.Variable((1, 1))
        rf0 = rf
        T, N = returns.shape
        gr = cp.Variable((T, 1))

        # MV Model Variables (for approx log returns)

        g = cp.Variable(nonneg=True)
        G = sqrtm(sigma)
        devconstraints = [cp.SOC(g, G.T @ w)]

        # Return Variables

        if kelly == "exact":
            if obj == "Sharpe":
                ret = 1 / T * cp.sum(gr)
            else:
                ret = 1 / T * cp.sum(cp.log(1 + returns @ w))
        elif kelly == "approx":
            if obj == "Sharpe":
                ret = mu @ w - 0.5 * cp.quad_over_lin(g, k)
            else:
                ret = mu @ w - 0.5 * g**2
        elif kelly is None:
            ret = mu @ w

        # SDP Model Variables

        penalty_factor = cp.Constant(0)
        sdpmodel = False
        if self.network_sdp is not None or self.cluster_sdp is not None:
            sdpmodel = True

        if sdpmodel:
            W = cp.Variable((N, N), symmetric=True)
            M1 = cp.vstack([W, w.T])
            if obj == "Sharpe":
                M2 = cp.vstack([w, k])
            else:
                M2 = cp.vstack([w, np.ones((1, 1))])
            M3 = cp.hstack([M1, M2])
            sdpconstraints = [M3 >> 0]
            penalty_factor = self.graph_penalty * cp.trace(W)

        # OWA Model Variables

        a = cp.Variable((T, 1))
        b = cp.Variable((T, 1))
        y = cp.Variable((T, 1))
        risk = cp.sum(a + b)

        constraints = []
        constraints += [returns @ w == y]
        if owa_w is None:
            owa_w = owa.owa_gmd(T)

        onesvec = np.ones((T, 1))
        constraints += [y @ owa_w.T <= onesvec @ a.T + b @ onesvec.T]

        # Boolean Variables

        flag_int = False
        if (
            self.card is not None
            or self.network_ip is not None
            or self.cluster_ip is not None
            or (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            )
        ):
            flag_int = True
            if obj == "Sharpe":
                e = cp.Variable((mu.shape[1], 1), boolean=True)
                e1 = cp.Variable((mu.shape[1], 1))
            else:
                e = cp.Variable((mu.shape[1], 1), boolean=True)

        # Problem Weight Constraints

        if obj == "Sharpe":
            constraints += [cp.sum(w) == self.budget * k, k * 1000 >= 0]
            if self.sht is False:
                constraints += [w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w <= self.upperlng * e1,
                        w >= self.lowerlng * e1,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng * k,
                        w >= self.lowerlng * k,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000
                    <= (self.budget + self.budgetsht) * k * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * k * 1000,
                ]
                if flag_int:
                    constraints += [
                        e1 <= k,
                        e1 >= 0,
                        e1 <= 100000 * e,
                        e1 >= k - 100000 * (1 - e),
                        w >= -min(self.uppersht, self.budgetsht) * e1,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e1,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * k,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * k,
                    ]
        else:
            constraints += [cp.sum(w) == self.budget]
            if self.sht is False:
                constraints += [w <= self.upperlng, w >= self.lowerlng, w * 1000 >= 0]
                if flag_int:
                    constraints += [
                        w <= self.upperlng * e,
                        w >= self.lowerlng * e,
                    ]
                else:
                    constraints += [
                        w <= self.upperlng,
                        w >= self.lowerlng,
                    ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000 <= (self.budget + self.budgetsht) * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * 1000,
                ]
                if flag_int:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht) * e,
                        w <= min(self.upperlng, (self.budget + self.budgetsht)) * e,
                    ]
                else:
                    constraints += [
                        w >= -min(self.uppersht, self.budgetsht),
                        w <= min(self.upperlng, (self.budget + self.budgetsht)),
                    ]

        if flag_int:

            # Cardinality Constraint

            if self.card is not None:
                constraints += [
                    cp.sum(e) <= self.card,
                ]

            # Integer Constraint

            if (
                self.aintinequality is not None
                and self.bintinequality is not None
                and self.cintinequality is not None
                and self.dintinequality is not None
                and self.eintinequality is not None
                and self.fintinequality is not None
            ):
                e_set = {}
                for key in self.aintinequality.keys():
                    if min(self.aintinequality[key].shape) > 0:
                        constraints += [
                            self.aintinequality[key] @ e <= self.bintinequality[key]
                        ]
                    if min(self.cintinequality[key].shape) > 0:
                        e_set[key] = cp.Variable(
                            (self.cintinequality[key].shape[0], 1), boolean=True
                        )
                        constraints += [
                            self.cintinequality[key] @ e
                            <= cp.multiply(self.dintinequality[key], e_set[key]),
                            self.eintinequality[key] @ e_set[key]
                            <= self.fintinequality[key],
                        ]

            # Network IP Constraint

            if self.network_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.network_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]

            # Cluster IP Constraint

            if self.cluster_ip is not None:
                constraints += [
                    np.unique(
                        np.array(self.cluster_ip, ndmin=2) + np.identity(N), axis=0
                    )
                    @ e
                    <= 1
                ]
        else:

            # Network SDP Constraint

            if self.network_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.network_sdp, ndmin=2), W) == 0
                ]

            # Cluster SDP Constraint

            if self.cluster_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.cluster_sdp, ndmin=2), W) == 0
                ]

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            if obj == "Sharpe":
                constraints += [A @ w - B @ k <= 0]
            else:
                constraints += [A @ w - B <= 0]

        # Number of Effective Assets Constraints

        if self.nea is not None:
            if obj == "Sharpe":
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5 * k]
            else:
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5]

        # Tracking Error Model Variables

        c = np.array(self.benchweights, ndmin=2)
        if self.kindbench is True:
            bench = returns @ c
        elif self.kindbench is False:
            bench = np.array(self.benchindex, ndmin=2)

        # Tracking error Constraints

        if obj == "Sharpe":
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench @ k, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * k * 1000]
        else:
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * 1000]

        # Turnover Constraints

        if obj == "Sharpe":
            if self.allowTO is True:
                TO_1 = cp.abs(w - c @ k) * 1000
                constraints += [TO_1 <= self.turnover * k * 1000]
        else:
            if self.allowTO is True:
                TO_1 = cp.abs(w - c) * 1000
                constraints += [TO_1 <= self.turnover * 1000]

        # Problem return Constraints

        if self.lowerret is not None:
            if obj == "Sharpe":
                constraints += [ret >= self.lowerret * k]
            else:
                constraints += [ret >= self.lowerret]

        # Problem centrality measures constraints

        if self.acentrality is not None and self.bcentrality is not None:
            if obj == "Sharpe":
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2) * k
                ]
            else:
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2)
                ]

        # SDP constraints

        if sdpmodel is True:
            constraints += sdpconstraints

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function
        if obj == "Sharpe":
            if kelly == "exact":
                constraints += [risk <= 1]
                constraints += [cp.ExpCone(gr, onesvec @ k, k + returns @ w)]
                objective = cp.Maximize(
                    ret * 1000 - rf0 * k * 1000 - penalty_factor * 1000
                )
            elif kelly == "approx":
                constraints += [risk <= 1]
                constraints += devconstraints
                objective = cp.Maximize(
                    ret * 1000 - rf0 * k * 1000 - penalty_factor * 1000
                )
            elif kelly is None:
                if (mu < 0).all():
                    constraints += [risk <= 1]
                    objective = cp.Maximize(
                        ret * 1000 - rf0 * k * 1000 - penalty_factor * 1000
                    )
                else:
                    constraints += [ret - rf0 * k == 1]
                    objective = cp.Minimize(risk * 1000 + penalty_factor * 1000)
        elif obj == "MinRisk":
            objective = cp.Minimize(risk + penalty_factor)
        elif obj == "Utility":
            objective = cp.Maximize(ret - l * risk - penalty_factor)
        elif obj == "MaxRet":
            objective = cp.Maximize(ret * 1000 - penalty_factor * 1000)

        prob = cp.Problem(objective, constraints)

        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if obj == "Sharpe":
                weights = np.array(w.value / k.value, ndmin=2).T
            else:
                weights = np.array(w.value, ndmin=2).T

            if self.sht is False:
                weights = np.abs(weights) / np.sum(np.abs(weights)) * self.budget

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.owa_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.owa_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.owa_optimal

    def mvsk_optimization(
        self,
        model: str = "Classic",
        obj: str = "Sharpe",
        rf: float = 0,
        l: list[float] = [2, 3, 4],
        solvers: list[str] = ["SCS"],
    ):
        r"""
        This method that calculates the MVSK portfolio using a semidefinite
        relaxation of higher moments. The general problem that solves is:

        .. math::
            \begin{align}
            \underset{w}{\text{optimize}} & \quad F(w)\\
            \text{s. t.} & \quad Aw \leq b\\
            \end{align}

        Where:

        :math:`F(w)` is a function based on the first fourth portfolio moments.

        :math:`Aw \leq b` is a set of linear constraints on asset weights.

        Parameters
        ----------
        model : str can be {'Classic', 'FM', 'EP'}
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': use estimates of expected return vector and covariance matrix that depends on historical data.
            - 'FM': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        obj : str can be {'MinRisk', 'Utility', 'Sharpe' or 'MaxRet'}.
            Objective function of the optimization model.
            The default is 'Sharpe'. Possible values are:

            - 'MinRisk': Minimize the risk function based on portfolio variance, skewness and kurtosis.
            - 'Utility': Maximize the Utility function based on the first fourth portfolio moments.
            - 'Sharpe': Maximize the risk adjusted return ratio based on portfolio variance, skewness and kurtosis.
            - 'MaxRet': Maximize the expected return of the portfolio.

        rf : float, optional
            Risk free rate, must be in the same period of assets returns.
            The default is 0.
        l : list, optional
            List with the risk aversion factors of the portfolio variance,
            skewness and kurtosis. The default is '[2, 3, 4]'.
        solvers : list, optional
            List of solvers used to solve the MVSK problem. It is recommended to use
            solvers that supports first-order algorithms such as 'SCS' because
            the problem is hard and it consumes a lot of resources. The default
            value is'SCS'.

        Returns
        -------
        mvsk_optimal : DataFrame
            The weights of optimal MVSK portfolio.

        """

        if model not in ["Classic", "FM", "EP"]:
            raise ValueError(
                "Parameter model does not support the value '" + model + "'"
            )
        if obj not in ["MinRisk", "Utility", "Sharpe", "MaxRet"]:
            raise ValueError("Parameter obj does not support the value '" + obj + "'")

        # General model Variables

        mu = None
        sigma = None
        skew = None
        kurt = None
        returns = None
        if model == "Classic":
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
            skew = np.array(self.skew, ndmin=2)
            kurt = np.array(self.kurt, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            sigma = np.array(self.cov_fm, ndmin=2)
            skew = np.array(self.skew_fm, ndmin=2)
            kurt = np.array(self.kurt_fm, ndmin=2)
            returns = np.array(self.returns_fm, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            sigma = np.array(self.cov_ep, ndmin=2)
            skew = np.array(self.skew_ep, ndmin=2)
            kurt = np.array(self.kurt_ep, ndmin=2)
            returns = np.array(self.returns, ndmin=2)

        if skew is None or kurt is None:
            raise ValueError("You need to estimate cokurtosis matrix")

        self.solvers = solvers

        w = cp.Variable((mu.shape[1], 1))
        k = cp.Variable((1, 1))
        rf0 = rf
        T, N = returns.shape
        rows = int(N * (N + 1) / 2)

        L2 = self.L_2
        D2 = self.D_2
        S2 = self.S_2
        S_kurt = S2 @ kurt @ S2.T

        # Return Variables

        ret = mu @ w

        # MVSK Model Variables

        W2 = cp.Variable((N, N), symmetric=True)  # represents x @ x.T
        W3 = cp.Variable((rows, N))  # represents z @ x.T
        W4 = cp.Variable((rows, rows), symmetric=True)  # represents z @ z.T
        vec_W2 = L2 @ cp.reshape(cp.vec(W2, order="F"), (N**2, 1), order="F")
        if obj == "Sharpe":
            M = cp.bmat([[k, w.T, vec_W2.T], [w, W2, W3.T], [vec_W2, W3, W4]])
        else:
            M = cp.bmat([[np.eye(1), w.T, vec_W2.T], [w, W2, W3.T], [vec_W2, W3, W4]])
        constraints = []
        constraints += [M >> 0]

        variance = cp.trace(sigma @ W2)
        skewness = cp.trace(skew @ D2 @ W3)
        kurtosis = cp.trace(S_kurt @ W4)
        risk = l[0] * variance - l[1] * skewness + l[2] * kurtosis

        # Problem Weight Constraints

        if obj == "Sharpe":
            constraints += [cp.sum(w) == self.budget * k, k * 1000 >= 0]
            if self.sht is False:
                constraints += [
                    w * 1000 >= 0,
                    w <= self.upperlng * k,
                    w >= self.lowerlng * k,
                ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000
                    <= (self.budget + self.budgetsht) * k * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * k * 1000,
                    w >= -min(self.uppersht, self.budgetsht) * k,
                    w <= min(self.upperlng, (self.budget + self.budgetsht)) * k,
                ]
        else:
            constraints += [cp.sum(w) == self.budget]
            if self.sht is False:
                constraints += [
                    w * 1000 >= 0,
                    w <= self.upperlng,
                    w >= self.lowerlng,
                ]
            elif self.sht is True:
                constraints += [
                    cp.sum(cp.pos(w)) * 1000 <= (self.budget + self.budgetsht) * 1000,
                    cp.sum(cp.neg(w)) * 1000 <= self.budgetsht * 1000,
                    w >= -min(self.uppersht, self.budgetsht),
                    w <= min(self.upperlng, (self.budget + self.budgetsht)),
                ]

            # Network SDP Constraint

            if self.network_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.network_sdp, ndmin=2), W2) == 0
                ]

            # Cluster SDP Constraint

            if self.cluster_sdp is not None:
                constraints += [
                    cp.multiply(np.array(self.cluster_sdp, ndmin=2), W2) == 0
                ]

        # Problem Linear Constraints

        if self.ainequality is not None and self.binequality is not None:
            A = np.array(self.ainequality, ndmin=2) * 1000
            B = np.array(self.binequality, ndmin=2) * 1000
            if obj == "Sharpe":
                constraints += [A @ w - B @ k <= 0]
            else:
                constraints += [A @ w - B <= 0]

        # Number of Effective Assets Constraints

        if self.nea is not None:
            if obj == "Sharpe":
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5 * k]
            else:
                constraints += [cp.norm(w, "fro") <= 1 / self.nea**0.5]

        # Tracking Error Model Variables

        c = np.array(self.benchweights, ndmin=2)
        if self.kindbench is True:
            bench = returns @ c
        elif self.kindbench is False:
            bench = np.array(self.benchindex, ndmin=2)

        # Tracking error Constraints

        if obj == "Sharpe":
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench @ k, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * k * 1000]
        else:
            if self.allowTE is True:
                TE_1 = cp.norm(returns @ w - bench, "fro") / cp.sqrt(T - 1)
                constraints += [TE_1 * 1000 <= self.TE * 1000]

        # Turnover Constraints

        if obj == "Sharpe":
            if self.allowTO is True:
                TO_1 = cp.abs(w - c @ k) * 1000
                constraints += [TO_1 <= self.turnover * k * 1000]
        else:
            if self.allowTO is True:
                TO_1 = cp.abs(w - c) * 1000
                constraints += [TO_1 <= self.turnover * 1000]

        # Moments Constraints

        if self.lowerret is not None:
            if obj == "Sharpe":
                constraints += [ret >= self.lowerret * k]
            else:
                constraints += [ret >= self.lowerret]

        if self.upperdev is not None:
            if obj == "Sharpe":
                constraints += [variance * 1000 <= self.upperdev**2 * k * 1000]
            else:
                constraints += [variance * 1000 <= self.upperdev**2 * 1000]

        if self.lowerskew is not None:
            if obj == "Sharpe":
                constraints += [skewness * 1000 >= self.lowerskew * k * 1000]
            else:
                constraints += [skewness * 1000 >= self.lowerskew * 1000]

        if self.upperkt is not None:
            if obj == "Sharpe":
                constraints += [kurtosis * 1000 <= self.upperkt**2 * k * 1000]
            else:
                constraints += [kurtosis * 1000 <= self.upperkt**2 * 1000]

        # Problem centrality measures constraints

        if self.acentrality is not None and self.bcentrality is not None:
            if obj == "Sharpe":
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2) * k
                ]
            else:
                constraints += [
                    np.array(self.acentrality, ndmin=2) @ w
                    == np.array(self.bcentrality, ndmin=2)
                ]

        # Frontier Variables

        portafolio = {}

        for i in self.assetslist:
            portafolio.update({i: []})

        # Optimization Process

        # Defining objective function
        if obj == "Sharpe":
            if (mu < 0).all():
                constraints += [risk <= 1]
                objective = cp.Maximize(ret * 1000 - rf0 * k * 1000)
            else:
                constraints += [ret - rf0 * k == 1]
                objective = cp.Minimize(risk * 1000)
        elif obj == "MinRisk":
            objective = cp.Minimize(risk)
        elif obj == "Utility":
            objective = cp.Maximize(ret - risk)
        elif obj == "MaxRet":
            objective = cp.Maximize(ret * 1000)

        prob = cp.Problem(objective, constraints)
        for solver in self.solvers:
            try:
                if len(self.sol_params) == 0:
                    prob.solve(solver=solver)
                else:
                    prob.solve(solver=solver, **self.sol_params[solver])
            except cp.SolverError:
                continue
            if w.value is not None:
                break

        if w.value is not None:
            if obj == "Sharpe":
                weights = np.array(w.value / k.value, ndmin=2).T
            else:
                weights = np.array(w.value, ndmin=2).T

            if self.sht is False:
                weights = np.abs(weights) / np.sum(np.abs(weights)) * self.budget

            for j in self.assetslist:
                portafolio[j].append(weights[0, self.assetslist.index(j)])

            self.mvsk_optimal = pd.DataFrame(
                portafolio, index=["weights"], dtype=np.float64
            ).T
        else:
            self.mvsk_optimal = None
            print("The problem doesn't have a solution with actual input parameters")

        return self.mvsk_optimal

    def frontier_limits(
        self,
        model: str = "Classic",
        rm: str = "MV",
        kelly: str | None = None,
        rf: float = 0,
        hist: bool = True,
    ):
        r"""
        Method that calculates the minimum risk and maximum return portfolios
        available with current assets and constraints.

        Parameters
        ----------
        model : str can be {'Classic', 'BL', 'FM', 'BL_FM', 'EP'}
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': use estimates of expected return vector and covariance matrix that depends on historical data.
            - 'BL': use estimates of expected return vector and covariance matrix based on the Black Litterman model.
            - 'FM': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on a Risk Factor model specified by the user.
            - 'BL_FM': use estimates of expected return vector and covariance matrix based on Black Litterman applied to a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        rm : str, optional
            The risk measure used to optimize the portfolio.
            The default is 'MV'. Possible values are:

            - 'MV': Standard Deviation.
            - 'KT': Square Root of Kurtosis. It is recommended to use this risk measure with the MOSEK solver.
            - 'EM': p_em Root of Even Moment of order 2 * p_em.
            - 'MAD': Mean Absolute Deviation.
            - 'GMD': Gini Mean Difference.
            - 'MSV': Semi Standard Deviation.
            - 'SKT': Square Root of Semi Kurtosis. It is recommended to use this risk measure with the MOSEK solver.
            - 'ESM': p_esm Root of Even Semi Moment of order 2 * p_esm.
            - 'FLPM': First Lower Partial Moment (Omega Ratio).
            - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
            - 'EXPT': Expectile.
            - 'CVaR': Conditional Value at Risk.
            - 'TG': Tail Gini.
            - 'EVaR': Entropic Value at Risk. It is recommended to use this risk measure with the MOSEK solver.
            - 'RLVaR': Relativistic Value at Risk. It is recommended to use this risk measure with the MOSEK solver.
            - 'WR': Worst Realization (Minimax).
            - 'RG': Range of returns.
            - 'CVRG': CVaR range of returns.
            - 'TGRG': Tail Gini range of returns.
            - 'EVRG': EVaR range of returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'RVRG': RLVaR range of returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
            - 'ADD': Average Drawdown of uncompounded cumulative returns.
            - 'EDD': Expectile of Drawdowns of uncompounded cumulative returns.
            - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
            - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'UCI': Ulcer Index of uncompounded cumulative returns.

        kelly : str, optional
            Method used to calculate mean return. Possible values are: None for
            arithmetic mean return, "approx" for approximate mean logarithmic
            return using first and second moment and "exact" for mean logarithmic
            return. The default is None.
        rf : scalar, optional
            Risk free rate. The default is 0.
        hist : bool, optional
            Indicate what kind of returns are used to calculate risk measures
            that depends on scenarios (All except 'MV' risk measure).
            If model = 'BL', True means historical covariance and returns and
            False Black Litterman covariance and historical returns.
            If model = 'FM', True means historical covariance and returns and
            False Risk Factor model for covariance and returns.
            If model = 'BL_FM', True means historical covariance and returns,
            False Black Litterman with Risk Factor model for covariance and
            Risk Factor model for returns, and '2' Risk Factor model for
            covariance and returns. The default is True.

        Returns
        -------
        limits : DataFrame
            A dataframe that containts the weights of the portfolios.

        Notes
        -----
        This method is preferable (faster) to use instead of efficient_frontier
        method to know the range of expected return and expected risk.

        """

        w_min = self.optimization(
            model=model, rm=rm, obj="MinRisk", kelly=kelly, rf=rf, l=0, hist=hist
        )
        w_max = self.optimization(
            model=model, rm=rm, obj="MaxRet", kelly=kelly, rf=rf, l=0, hist=hist
        )

        if w_min is not None and w_max is not None:
            self.limits = pd.concat([w_min, w_max], axis=1)
            self.limits.columns = ["w_min", "w_max"]
            return self.limits
        else:
            raise NameError("The limits of the frontier can't be found")

    def efficient_frontier(
        self,
        model: str = "Classic",
        rm: str = "MV",
        kelly: str | None = None,
        points: int = 20,
        rf: float = 0,
        solver: str = "CLARABEL",
        hist: bool | int = True,
    ):
        r"""
        Method that calculates several portfolios in the efficient frontier
        of the selected risk measure, available with current assets and
        constraints.

        Parameters
        ----------
        model : str can be {'Classic', 'BL', 'FM', 'BL_FM', 'EP'}
            The model used for optimize the portfolio.
            The default is 'Classic'. Possible values are:

            - 'Classic': use estimates of expected return vector and covariance matrix that depends on historical data.
            - 'BL': use estimates of expected return vector and covariance matrix based on the Black Litterman model.
            - 'FM': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on a Risk Factor model specified by the user.
            - 'BL_FM': use estimates of expected return vector and covariance matrix based on Black Litterman applied to a Risk Factor model specified by the user.
            - 'EP': use estimates of expected return vector, covariance matrix and cokurtosis square matrix based on Entropy Pooling model.

        rm : str, optional
            The risk measure used to optimize the portfolio.
            The default is 'MV'. Possible values are:

            - 'MV': Standard Deviation.
            - 'KT': Square Root of Kurtosis. It It is recommended to use this risk measure with the MOSEK solver.
            - 'EM': p_em Root of Even Moment of order 2 * p_em.
            - 'MAD': Mean Absolute Deviation.
            - 'GMD': Gini Mean Difference.
            - 'MSV': Semi Standard Deviation.
            - 'SKT': Square Root of Semi Kurtosis. It is recommended to use this risk measure with the MOSEK solver.
            - 'ESM': p_esm Root of Even Semi Moment of order 2 * p_esm.
            - 'FLPM': First Lower Partial Moment (Omega Ratio).
            - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
            - 'EXPT': Expectile.
            - 'CVaR': Conditional Value at Risk.
            - 'TG': Tail Gini.
            - 'EVaR': Entropic Value at Risk. It is recommended to use this risk measure with the MOSEK solver.
            - 'RLVaR': Relativistic Value at Risk. It is recommended to use this risk measure with the MOSEK solver.
            - 'WR': Worst Realization (Minimax).
            - 'RG': Range of returns.
            - 'CVRG': CVaR range of returns.
            - 'TGRG': Tail Gini range of returns.
            - 'EVRG': EVaR range of returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'RVRG': RLVaR range of returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
            - 'ADD': Average Drawdown of uncompounded cumulative returns.
            - 'EDD': Expectile of Drawdowns of uncompounded cumulative returns.
            - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
            - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this risk measure with the MOSEK solver.
            - 'UCI': Ulcer Index of uncompounded cumulative returns.

        kelly : str, optional
            Method used to calculate mean return. Possible values are: None for
            arithmetic mean return, "approx" for approximate mean logarithmic
            return using first and second moment and "exact" for mean logarithmic
            return. The default is None.
        points : scalar, optional
            Number of point calculated from the efficient frontier.
            The default is 50.
        rf : scalar, optional
            Risk free rate. The default is 0.
        solver : str, optional
            Solver available for CVXPY that supports power cone programming.
            Used to calculate RLVaR and RLDaR. The default value is 'CLARABEL'.
        hist : bool or int, optional
            Indicate what kind of returns are used to calculate risk measures
            that depends on scenarios (All except 'MV' risk measure).
            If model = 'BL', True means historical covariance and returns and
            False Black Litterman covariance and historical returns.
            If model = 'FM', True means historical covariance and returns and
            False Risk Factor model for covariance and returns.
            If model = 'BL_FM', True means historical covariance and returns,
            False Black Litterman with Risk Factor model for covariance and
            Risk Factor model for returns, and '2' Risk Factor model for
            covariance and returns. The default is True.

        Returns
        -------
        frontier : DataFrame
            A dataframe that containts the weights of the portfolios.

        Notes
        -----
        It's recommendable that don't use this method when there are too many
        assets (more than 100) and you are using a scenario based risk measure
        (all except standard deviation). It's preferable to use frontier_limits
        method (faster) to know the range of expected return and expected risk.
        """

        mu = None
        sigma = None
        returns = None
        probs = None
        if model == "Classic":
            mu = np.array(self.mu, ndmin=2)
            sigma = np.array(self.cov, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "FM":
            mu = np.array(self.mu_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
        elif model == "BL":
            mu = np.array(self.mu_bl, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_bl, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
        elif model == "BL_FM":
            mu = np.array(self.mu_bl_fm, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_bl_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
                returns = np.array(self.returns, ndmin=2)
            elif hist == 2:
                sigma = np.array(self.cov_fm, ndmin=2)
                returns = np.array(self.returns_fm, ndmin=2)
        elif model == "EP":
            mu = np.array(self.mu_ep, ndmin=2)
            if hist is False:
                sigma = np.array(self.cov_ep, ndmin=2)
            elif hist is True:
                sigma = np.array(self.cov, ndmin=2)
            returns = np.array(self.returns, ndmin=2)
            probs = np.array(self.probs, ndmin=2)

        alpha = self.alpha
        a_sim = self.a_sim
        tau = self.tau

        if self.beta is None:
            beta = alpha
        else:
            beta = self.beta

        if self.b_sim is None:
            b_sim = a_sim
        else:
            b_sim = self.b_sim

        kappa = self.kappa

        if self.kappa_g is None:
            kappa_g = kappa
        else:
            kappa_g = self.kappa_g

        p_em = self.p_em
        p_esm = self.p_esm

        limits = self.frontier_limits(model=model, rm=rm, kelly=kelly, rf=rf, hist=hist)

        w_min = np.array(limits.iloc[:, 0], ndmin=2).T
        w_max = np.array(limits.iloc[:, 1], ndmin=2).T

        ret_min = (mu @ w_min).item()
        ret_max = (mu @ w_max).item()

        if rm == "MV":
            risk_min = np.sqrt(w_min.T @ sigma @ w_min).item()
            risk_max = np.sqrt(w_max.T @ sigma @ w_max).item()
        elif rm == "KT":
            risk_min = rk.Kurtosis(returns @ w_min, probs=probs)
            risk_max = rk.Kurtosis(returns @ w_max, probs=probs)
        elif rm == "MAD":
            risk_min = rk.MAD(returns @ w_min, probs=probs)
            risk_max = rk.MAD(returns @ w_max, probs=probs)
        elif rm == "MSV":
            risk_min = rk.SemiDeviation(returns @ w_min, probs=probs)
            risk_max = rk.SemiDeviation(returns @ w_max, probs=probs)
        elif rm == "SKT":
            risk_min = rk.SemiKurtosis(returns @ w_min, probs=probs)
            risk_max = rk.SemiKurtosis(returns @ w_max, probs=probs)
        elif rm == "CVaR":
            risk_min = rk.CVaR_Hist(returns @ w_min, alpha=alpha, probs=probs)
            risk_max = rk.CVaR_Hist(returns @ w_max, alpha=alpha, probs=probs)
        elif rm == "WR":
            risk_min = rk.WR(returns @ w_min)
            risk_max = rk.WR(returns @ w_max)
        elif rm == "FLPM":
            risk_min = rk.LPM(returns @ w_min, MAR=rf, p=1, probs=probs)
            risk_max = rk.LPM(returns @ w_max, MAR=rf, p=1, probs=probs)
        elif rm == "SLPM":
            risk_min = rk.LPM(returns @ w_min, MAR=rf, p=2, probs=probs)
            risk_max = rk.LPM(returns @ w_max, MAR=rf, p=2, probs=probs)
        elif rm == "MDD":
            risk_min = rk.MDD_Abs(returns @ w_min)
            risk_max = rk.MDD_Abs(returns @ w_max)
        elif rm == "ADD":
            risk_min = rk.ADD_Abs(returns @ w_min, probs=probs)
            risk_max = rk.ADD_Abs(returns @ w_max, probs=probs)
        elif rm == "CDaR":
            risk_min = rk.CDaR_Abs(returns @ w_min, alpha=alpha, probs=probs)
            risk_max = rk.CDaR_Abs(returns @ w_max, alpha=alpha, probs=probs)
        elif rm == "UCI":
            risk_min = rk.UCI_Abs(returns @ w_min, probs=probs)
            risk_max = rk.UCI_Abs(returns @ w_max, probs=probs)
        elif rm == "EVaR":
            risk_min = rk.EVaR_Hist(returns @ w_min, alpha=alpha, probs=probs)[0]
            risk_max = rk.EVaR_Hist(returns @ w_max, alpha=alpha, probs=probs)[0]
        elif rm == "EDaR":
            risk_min = rk.EDaR_Abs(returns @ w_min, alpha=alpha, probs=probs)[0]
            risk_max = rk.EDaR_Abs(returns @ w_max, alpha=alpha, probs=probs)[0]
        elif rm == "GMD":
            risk_min = rk.GMD(returns @ w_min)
            risk_max = rk.GMD(returns @ w_max)
        elif rm == "TG":
            risk_min = rk.TG(returns @ w_min, alpha=alpha, a_sim=a_sim, probs=probs)
            risk_max = rk.TG(returns @ w_max, alpha=alpha, a_sim=a_sim, probs=probs)
        elif rm == "RG":
            risk_min = rk.RG(returns @ w_min)
            risk_max = rk.RG(returns @ w_max)
        elif rm == "CVRG":
            risk_min = rk.CVRG(returns @ w_min, alpha=alpha, beta=beta, probs=probs)
            risk_max = rk.CVRG(returns @ w_max, alpha=alpha, beta=beta, probs=probs)
        elif rm == "TGRG":
            risk_min = rk.TGRG(
                returns @ w_min,
                alpha=alpha,
                a_sim=a_sim,
                beta=beta,
                b_sim=b_sim,
                probs=probs,
            )
            risk_max = rk.TGRG(
                returns @ w_max,
                alpha=alpha,
                a_sim=a_sim,
                beta=beta,
                b_sim=b_sim,
                probs=probs,
            )
        elif rm == "RLVaR":
            risk_min = rk.RLVaR_Hist(
                returns @ w_min, alpha=alpha, kappa=kappa, probs=probs, solver=solver
            )
            risk_max = rk.RLVaR_Hist(
                returns @ w_max, alpha=alpha, kappa=kappa, probs=probs, solver=solver
            )
        elif rm == "RLDaR":
            risk_min = rk.RLDaR_Abs(
                returns @ w_min, alpha=alpha, kappa=kappa, probs=probs, solver=solver
            )
            risk_max = rk.RLDaR_Abs(
                returns @ w_max, alpha=alpha, kappa=kappa, probs=probs, solver=solver
            )
        elif rm == "EVRG":
            risk_min = rk.EVRG(
                returns @ w_min, alpha=alpha, beta=beta, probs=probs, solver=solver
            )
            risk_max = rk.EVRG(
                returns @ w_max, alpha=alpha, beta=beta, probs=probs, solver=solver
            )
        elif rm == "RVRG":
            risk_min = rk.RVRG(
                returns @ w_min,
                alpha=alpha,
                beta=beta,
                kappa=kappa,
                kappa_g=kappa_g,
                probs=probs,
                solver=solver,
            )
            risk_max = rk.RVRG(
                returns @ w_max,
                alpha=alpha,
                beta=beta,
                kappa=kappa,
                kappa_g=kappa_g,
                probs=probs,
                solver=solver,
            )
        elif rm == "EM":
            risk_min = rk.EvenMoment(returns @ w_min, p=p_em, probs=probs)
            risk_max = rk.EvenMoment(returns @ w_max, p=p_em, probs=probs)
        elif rm == "ESM":
            risk_min = rk.EvenSemiMoment(returns @ w_min, p=p_esm, probs=probs)
            risk_max = rk.EvenSemiMoment(returns @ w_max, p=p_esm, probs=probs)
        elif rm == "EXPT":
            risk_min = rk.Expectile(returns @ w_min, tau=tau, probs=probs)
            risk_max = rk.Expectile(returns @ w_max, tau=tau, probs=probs)
        elif rm == "EDD":
            risk_min = rk.EDD_Abs(returns @ w_min, tau=tau, probs=probs)
            risk_max = rk.EDD_Abs(returns @ w_max, tau=tau, probs=probs)
        else:
            raise ValueError("rm must be a valid risk measure, got " + str(rm))

        mus = np.linspace(ret_min, ret_max, int(points))

        risks = np.linspace(risk_min, risk_max, int(points))

        risk_lims = [
            "upperdev",
            "upperkt",
            "upperem",
            "uppermad",
            "uppergmd",
            "uppersdev",
            "upperskt",
            "upperesm",
            "upperCVaR",
            "uppertg",
            "upperEVaR",
            "upperRLVaR",
            "upperwr",
            "upperrg",
            "uppercvrg",
            "uppertgrg",
            "upperevrg",
            "upperrvrg",
            "upperflpm",
            "upperslpm",
            "upperexpt",
            "upperedd",
            "uppermdd",
            "upperadd",
            "upperCDaR",
            "upperEDaR",
            "upperRLDaR",
            "upperuci",
        ]

        risk_names = [
            "MV",
            "KT",
            "EM",
            "MAD",
            "GMD",
            "MSV",
            "SKT",
            "ESM",
            "CVaR",
            "TG",
            "EVaR",
            "RLVaR",
            "WR",
            "RG",
            "CVRG",
            "TGRG",
            "EVRG",
            "RVRG",
            "FLPM",
            "SLPM",
            "EXPT",
            "EDD",
            "MDD",
            "ADD",
            "CDaR",
            "EDaR",
            "RLDaR",
            "UCI",
        ]

        item = risk_names.index(rm)
        current_bound = getattr(self, risk_lims[item])

        frontier = []
        n = 0
        for i in range(len(risks)):
            if n == 0:
                w = self.optimization(
                    model=model,
                    rm=rm,
                    obj="MinRisk",
                    kelly=kelly,
                    rf=rf,
                    l=0,
                    hist=hist,
                )
            else:
                setattr(self, risk_lims[item], risks[i])
                w = self.optimization(
                    model=model,
                    rm=rm,
                    obj="MaxRet",
                    kelly=kelly,
                    rf=rf,
                    l=0,
                    hist=hist,
                )
            if w is not None:
                n += 1
                frontier.append(w)

        setattr(self, risk_lims[item], current_bound)
        self.frontier = pd.concat(frontier, axis=1)
        self.frontier.columns = list(range(n))

        return self.frontier

    def reset_risk_constraints(self):
        r"""
        Reset all risk constraints.
        """
        cons = [
            "lowerret",
            "upperdev",
            "upperkt",
            "uppermad",
            "uppergmd",
            "uppersdev",
            "upperskt",
            "upperCVaR",
            "uppertg",
            "upperEVaR",
            "upperRLVaR",
            "upperwr",
            "upperrg",
            "uppercvrg",
            "uppertgrg",
            "upperevrg",
            "upperrvrg",
            "upperflpm",
            "upperslpm",
            "upperexpt",
            "upperedd",
            "uppermdd",
            "upperadd",
            "upperCDaR",
            "upperEDaR",
            "upperRLDaR",
            "upperuci",
            "upperem",
            "upperesm",
        ]

        for i in cons:
            setattr(self, i, None)

    def reset_linear_constraints(self):
        r"""
        Reset all linear constraints.

        """

        self.ainequality = None
        self.binequality = None
        self.arcinequality = None
        self.brcinequality = None
        self.afrcinequality = None
        self.bfrcinequality = None
        self.aintinequality = None
        self.bintinequality = None
        self.cintinequality = None
        self.dintinequality = None
        self.eintinequality = None
        self.fintinequality = None
        self.b = None
        self.network_sdp = None
        self.graph_penalty = 0.05
        self.network_ip = None
        self.acentrality = None
        self.bcentrality = None

    def reset_inputs(self):
        r"""
        Reset all inputs parameters of optimization models.

        """

        cons = [
            "mu",
            "cov",
            "kurt",
            "skurt",
            "L_2",
            "S_2",
            "mu_fm",
            "cov_fm",
            "mu_bl",
            "cov_bl",
            "mu_bl_fm",
            "cov_bl_fm",
            "returns_fm",
            "mu_ep",
            "cov_ep",
            "skew_ep",
            "kurt_ep",
            "probs",
            "cov_l",
            "cov_u",
            "cov_mu",
            "cov_sigma",
            "d_mu",
            "k_mu",
            "k_sigma",
            "z_EVaR",
            "z_EDaR",
            "z_RLVaR",
            "z_RLDaR",
        ]

        for i in cons:
            setattr(self, i, None)

    def reset_all(self):
        r"""
        Reset portfolio object to defatult values.

        """

        self.sht = False
        self.uppersht = 0.2
        self.upperlng = 1
        self.budget = 1
        self.budgetsh = 0.2
        self.nea = None
        self.card = None
        self._factors = None
        self.B = None
        self.alpha = 0.05
        self.a_sim = 100
        self.beta = None
        self.b_sim = None
        self.tau = 0.05
        self.kappa = 0.30
        self.kappa_g = None
        self.p_em = 2
        self.p_esm = 2
        self.n_max_kurt = 50
        self.m_cvars = 50
        self.kindbench = True
        self.benchindex = None
        self.benchweights = None
        self.allowTO = False
        self.turnover = 0.05
        self.allowTE = False
        self.TE = 0.05

        self.reset_risk_constraints()
        self.reset_linear_constraints()
        self.reset_inputs()
