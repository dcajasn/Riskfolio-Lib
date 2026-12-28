# Copyright (c) 2020-2026, Dany Cajas
# All rights reserved.
# This work is licensed under BSD 3-Clause "New" or "Revised" License.
# License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from xlsxwriter.utility import xl_range_abs, xl_range, xl_rowcol_to_cell, xl_col_to_name
import datetime
import riskfolio.src.PlotFunctions as plf
import riskfolio.src.RiskFunctions as rk
import riskfolio.external.cppfunctions as cf

__all__ = [
    "jupyter_report",
    "excel_report",
]

__LICENSE__ = """Copyright (c) 2020-2026, Dany Cajas
All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
* Redistributions of source code must retain the above copyright notice, this  list of conditions and the following disclaimer.
* Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
* Neither the name of Riskfolio-Lib nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE."""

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
    "VaR",
    "CVaR",
    "TG",
    "EVaR",
    "RLVaR",
    "WR",
    "CVRG",
    "TGRG",
    "EVRG",
    "RVRG",
    "RG",
    "MDD",
    "ADD",
    "EDD",
    "DaR",
    "CDaR",
    "EDaR",
    "RLDaR",
    "UCI",
]

ArrayLike = np.ndarray | pd.DataFrame | pd.Series


def jupyter_report(
    returns: pd.DataFrame,
    w: pd.DataFrame | pd.Series,
    rm: str = "MV",
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    beta: float | None = None,
    b_sim: int | None = None,
    tau: float = 0.05,
    kappa: float = 0.30,
    kappa_g: float | None = None,
    p_em: int = 2,
    p_esm: int = 2,
    probs: ArrayLike | None = None,
    solver: str = "CLARABEL",
    percentage: bool = False,
    erc_line: bool = True,
    color: str = "tab:blue",
    erc_linecolor: str = "r",
    others: float = 0.05,
    nrow: int = 25,
    cmap: str = "tab20",
    height: float = 6,
    width: float = 14,
    t_factor: float = 252,
    ini_days: float = 1,
    days_per_year: float = 252,
    calendar: bool = False,
    bins: int = 50,
):
    r"""
    Create a matplotlib report with useful information to analyze risk and
    profitability of investment portfolios.

    Parameters
    ----------
    returns : DataFrame of shape (n_samples, n_assets), optional
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    w : DataFrame or Series of shape (n_assets, 1)
        Portfolio weights, where n_assets is the number of assets.
    rm : str, optional
        Risk measure used to estimate risk contribution.
        The default is 'MV'. Possible values are:

        - 'MV': Standard Deviation.
        - 'KT': Square Root of Kurtosis.
        - 'EM': p_em Root of Even Moment of order 2 * p_em.
        - 'MAD': Mean Absolute Deviation.
        - 'GMD': Gini Mean Difference.
        - 'MSV': Semi Standard Deviation.
        - 'SKT': Square Root of Semi Kurtosis.
        - 'ESM': p_esm Root of Even Semi Moment of order 2 * p_esm.
        - 'FLPM': First Lower Partial Moment (Omega Ratio).
        - 'SLPM': Second Lower Partial Moment (Sortino Ratio).
        - 'EXPT': Expectile.
        - 'CVaR': Conditional Value at Risk.
        - 'TG': Tail Gini.
        - 'EVaR': Entropic Value at Risk.
        - 'RLVaR': Relativistic Value at Risk. It is recommended to use this function with MOSEK solver.
        - 'WR': Worst Realization (Minimax).
        - 'RG': Range of returns.
        - 'CVRG': CVaR range of returns.
        - 'TGRG': Tail Gini range of returns.
        - 'EVRG': EVaR range of returns.
        - 'RVRG': RLVaR range of returns. It is recommended to use this function with MOSEK solver.
        - 'MDD': Maximum Drawdown of uncompounded cumulative returns (Calmar Ratio).
        - 'ADD': Average Drawdown of uncompounded cumulative returns.
        - 'EDD': Expectile of Drawdowns of uncompounded cumulative returns.
        - 'CDaR': Conditional Drawdown at Risk of uncompounded cumulative returns.
        - 'EDaR': Entropic Drawdown at Risk of uncompounded cumulative returns.
        - 'RLDaR': Relativistic Drawdown at Risk of uncompounded cumulative returns. It is recommended to use this function with MOSEK solver.
        - 'UCI': Ulcer Index of uncompounded cumulative returns.

    rf : float, optional
        Risk free rate or minimum acceptable return (MAR). The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, Tail Gini, EVaR, RLVaR, CDaR, EDaR and RLDaR. The default is 0.05.
        The default is 0.05.
    a_sim : float, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    beta : float, optional
        Significance level of CVaR and Tail Gini of gains. If None it duplicates alpha value.
        The default is None.
    b_sim : int, optional
        Number of CVaRs used to approximate Tail Gini of gains. If None it duplicates a_sim value.
        The default is None.
    tau : float, optional
        Significance level of EXPT and EDD. Must be a value between 0 and 0.5. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1. The default is 0.30.
    kappa_g : float, optional
        Deformation parameter of RLVaR for gains, must be between 0 and 1.
        The default is None.
    p_em : int, optional
        Order of the Even Moment of order 2 * p_em. It must be an integer higher equal than 2. The default value is 2.
    p_esm : int, optional
        Order of the Even Semi Moment of order 2 * p_esm. It must be an integer higher equal than 2. The default value is 2.
    probs : array_like, optional
        Probability of each return scenario, used to calculate expected returns
        and risk. The default is None, which assigns equal probability to each scenario.
    solver: str, optional
        Solver available for CVXPY that supports power cone programming and exponential cone programming.
        Used to calculate EVaR, EDaR, RLVaR and RLDaR. The default value is 'CLARABEL'.
    percentage : bool, optional
        If risk contribution per asset is expressed as percentage or as a value. The default is False.
    erc_line : bool, optional
        If equal risk contribution line is plotted.
        The default is False.
    color : str, optional
        Color used to plot each asset risk contribution.
        The default is 'tab:blue'.
    erc_linecolor : str, optional
        Color used to plot equal risk contribution line.
        The default is 'r'.
    others : float, optional
        Percentage of others section. The default is 0.05.
    nrow : int, optional
        Number of rows of the legend. The default is 25.
    cmap : cmap, optional
        Color scale used to plot each asset weight.
        The default is 'tab20'.
    height : float, optional
        Average height of charts in the image in inches. The default is 6.
    width : float, optional
        Width of the image in inches. The default is 14.
    t_factor : float, optional
        Factor used to annualize expected return and expected risks for
        risk measures based on returns (not drawdowns). The default is 252.

        .. math::

            \begin{align}
            \text{Annualized Return} & = \text{Return} \, \times \, \text{t_factor} \\
            \text{Annualized Risk} & = \text{Risk} \, \times \, \sqrt{\text{t_factor}}
            \end{align}

    ini_days : float, optional
        If provided, it is the number of days of compounding for first return.
        It is used to calculate Compound Annual Growth Rate (CAGR). This value
        depend on assumptions used in t_factor, for example if data is monthly
        you can use 21 (252 days per year) or 30 (360 days per year). The
        default is 1 for daily returns.
    days_per_year: float, optional
        Days per year assumption. It is used to calculate Compound Annual
        Growth Rate (CAGR). Default value is 252 trading days per year.
    calendar : bool, optional
        If True, calculates the number of days based on the calendar difference between
        the first and last date in the returns index. If False, uses the number of trading
        days. The default is False.
    bins : float, optional
        Number of bins of the histogram. The default is 50.

    Returns
    -------
    ax : matplotlib axis of size (6,1)
        Returns the Axes object with the plot for further tweaking.

    Example
    -------
    ::

        ax = rp.jupyter_report(
            returns,
            w,
            rm='MV',
            rf=0,
            alpha=0.05,
            a_sim=100,
            beta=None,
            b_sim=None,
            tau=0.05,
            kappa=0.30,
            kappa_g=None,
            p_em=2,
            p_esm=2
        )

    .. image:: ../images/Report_1.png


    """

    if rm not in rmeasures:
        raise ValueError("Parameter rm does not support the value '" + rm + "'")

    fig, ax = plt.subplots(figsize=(width, height * 7))
    ax.axis("off")

    gs0 = GridSpec(6, 1, figure=fig, height_ratios=[2.2, 1.5, 1, 1, 2, 1])
    gs00 = gs0[0].subgridspec(1, 1)
    ax0 = fig.add_subplot(gs00[0, 0])

    gs01 = gs0[1].subgridspec(1, 1)
    ax1 = fig.add_subplot(gs01[0, 0])

    gs02 = gs0[2].subgridspec(1, 1)
    ax2 = fig.add_subplot(gs02[0, 0])

    gs03 = gs0[3].subgridspec(1, 1)
    ax3 = fig.add_subplot(gs03[0, 0])

    gs04 = gs0[4].subgridspec(1, 1)
    ax4 = fig.add_subplot(gs04[0, 0])

    gs05 = gs0[5].subgridspec(1, 1)
    ax5 = fig.add_subplot(gs05[0, 0])

    ax0 = plf.plot_table(
        returns=returns,
        w=w,
        MAR=rf,
        alpha=alpha,
        a_sim=a_sim,
        tau=tau,
        kappa=kappa,
        probs=probs,
        solver=solver,
        t_factor=t_factor,
        ini_days=ini_days,
        days_per_year=days_per_year,
        calendar=calendar,
        ax=ax0,
    )

    ax1 = plf.plot_pie(
        w=w,
        title="Portfolio Composition",
        others=others,
        nrow=nrow,
        cmap=cmap,
        ax=ax1,
    )

    ax2 = plf.plot_hist(
        returns=returns,
        w=w,
        alpha=alpha,
        a_sim=a_sim,
        kappa=kappa,
        tau=tau,
        probs=probs,
        solver=solver,
        bins=bins,
        ax=ax2,
    )

    ax3 = plf.plot_range(
        returns=returns,
        w=w,
        alpha=alpha,
        a_sim=a_sim,
        beta=beta,
        b_sim=b_sim,
        kappa=kappa,
        kappa_g=kappa_g,
        probs=probs,
        solver=solver,
        bins=bins,
        ax=ax3,
    )

    ax4 = plf.plot_drawdown(
        returns=returns,
        w=w,
        alpha=alpha,
        tau=tau,
        kappa=kappa,
        probs=probs,
        solver=solver,
        ax=ax4,
    )

    ax5 = plf.plot_risk_con(
        w=w,
        returns=returns,
        rm=rm,
        rf=rf,
        alpha=alpha,
        a_sim=a_sim,
        beta=beta,
        b_sim=b_sim,
        tau=tau,
        kappa=kappa,
        kappa_g=kappa_g,
        p_em=p_em,
        p_esm=p_esm,
        probs=probs,
        solver=solver,
        percentage=percentage,
        erc_line=erc_line,
        color=color,
        erc_linecolor=erc_linecolor,
        t_factor=t_factor,
        ax=ax5,
    )

    year = str(datetime.datetime.now().year)

    title = "Riskfolio-Lib Report"
    subtitle = "Copyright (c) 2020-" + year + ", Dany Cajas. All rights reserved."

    fig.suptitle(title, fontsize="xx-large", y=1.011, fontweight="bold")
    ax0.set_title(subtitle, fontsize="large", ha="center", pad=10)

    return ax


def excel_report(
    returns: pd.DataFrame,
    w: pd.DataFrame | pd.Series,
    rf: float = 0,
    alpha: float = 0.05,
    a_sim: int = 100,
    tau: float = 0.05,
    kappa: float = 0.30,
    solver: str = "CLARABEL",
    t_factor: float = 252,
    ini_days: float = 1,
    days_per_year: float = 252,
    calendar: bool = False,
    name: str = "report",
):
    r"""
    Create an Excel report (with formulas) with useful information to analyze
    risk and profitability of investment portfolios.

    Parameters
    ----------
    returns : DataFrame of shape (n_samples, n_assets), optional
        Assets returns DataFrame, where n_samples is the number of
        observations and n_assets is the number of assets.
    w : DataFrame or Series of shape (n_assets, 1)
        Portfolio weights, where n_assets is the number of assets.
    rf : float, optional
        Risk free rate or minimum acceptable return. The default is 0.
    alpha : float, optional
        Significance level of VaR, CVaR, EVaR, DaR and CDaR.
    a_sim : float, optional
        Number of CVaRs used to approximate Tail Gini of losses. The default is 100.
    tau : float, optional
        Significance level of EXPT and EDD. Must be a value between 0 and 0.5. The default is 0.05.
    kappa : float, optional
        Deformation parameter of RLVaR and RLDaR for losses, must be between 0 and 1. The default is 0.30.
    solver: str, optional
        Solver available for CVXPY that supports exponential cone programming.
        Used to calculate EVaR, EDaR, EXPT and EDD. The default value is 'CLARABEL'.
    t_factor : float, optional
        Factor used to annualize expected return and expected risks for
        risk measures based on returns (not drawdowns). The default is 252.

        .. math::

            \begin{align}
            \text{Annualized Return} & = \text{Return} \, \times \, \text{t_factor} \\
            \text{Annualized Risk} & = \text{Risk} \, \times \, \sqrt{\text{t_factor}}
            \end{align}

    ini_days : float, optional
        If provided, it is the number of days of compounding for first return.
        It is used to calculate Compound Annual Growth Rate (CAGR). This value
        depend on assumptions used in t_factor, for example if data is monthly
        you can use 21 (252 days per year) or 30 (360 days per year). The
        default is 1 for daily returns.
    days_per_year: float, optional
        Days per year assumption. It is used to calculate Compound Annual
        Growth Rate (CAGR). Default value is 252 trading days per year.
    calendar : bool, optional
        If True, calculates the number of days based on the calendar difference between
        the first and last date in the returns index. If False, uses the number of trading
        days. The default is False.
    name : str, optional
        Name or name with path where the Excel report will be saved. If no
        path is provided the report will be saved in the same path of
        current file.

    Raises
    ------
    ValueError
        When the report cannot be built.

    Example
    -------
    ::

        rp.excel_report(
            returns,
            w,
            rf=0,
            alpha=0.05,
            a_sim=100,
            beta=None,
            b_sim=None,
            tau=0.05,
            kappa=0.30,
            kappa_g=None,
            p_em=2,
            p_esm=2
            t_factor=252,
            ini_days=1,
            days_per_year=252,
            name="report"
            )

    .. image:: ../images/Excel.png

    """
    if isinstance(w, pd.Series):
        w_ = w.to_frame()
    else:
        w_ = w.copy()

    returns_ = returns.copy()

    n1 = w_.shape[0]
    n2 = returns_.shape[0]

    portfolios = w_.columns.tolist()
    if isinstance(returns_.index, pd.DatetimeIndex):
        returns_.index = returns_.index.tz_localize(None)
    dates = returns_.index.tolist()
    year = str(datetime.datetime.now().year)

    if calendar:
        days = (returns_.index[-1] - returns_.index[0]).days + ini_days
        label_days = "Based on calendar days"
    else:
        days = len(returns_.index) + ini_days
        label_days = "Based on trading days"

    # Create a Pandas Excel writer using XlsxWriter as the engine.
    writer = pd.ExcelWriter(name + ".xlsx", engine="xlsxwriter")

    # Convert the dataframe to an XlsxWriter Excel object.
    w_.to_excel(writer, sheet_name="Resume", startrow=40, startcol=0)
    returns_.to_excel(writer, sheet_name="Returns", index_label=["Date"])

    # Get the xlsxwriter objects from the dataframe writer object.
    workbook = writer.book
    worksheet1 = writer.sheets["Resume"]
    worksheet2 = writer.sheets["Returns"]
    worksheet3 = workbook.add_worksheet("Portfolios")
    worksheet4 = workbook.add_worksheet("Absdev")
    worksheet5 = workbook.add_worksheet("CumRet")
    worksheet6 = workbook.add_worksheet("Drawdown")
    worksheet7 = workbook.add_worksheet("devBelowTarget")
    worksheet8 = workbook.add_worksheet("devBelowMean")

    worksheet1.hide_gridlines(2)
    worksheet2.hide_gridlines(2)
    worksheet3.hide_gridlines(2)
    worksheet4.hide_gridlines(2)
    worksheet5.hide_gridlines(2)
    worksheet6.hide_gridlines(2)
    worksheet7.hide_gridlines(2)
    worksheet8.hide_gridlines(2)

    # Cell Formats
    cell_format1 = workbook.add_format({"bold": True, "border": True})
    cell_format2 = workbook.add_format({"bold": True, "font_size": 28, "right": True})
    cell_format3 = workbook.add_format({"num_format": "0.0000%"})
    cell_format4 = workbook.add_format({"num_format": "0.0000%", "border": True})
    cell_format5 = workbook.add_format({"num_format": "yyyy-mm-dd", "bold": True})
    cell_format6 = workbook.add_format({"num_format": "0.0000", "border": True})
    cell_format7 = workbook.add_format(
        {"num_format": "yyyy-mm-dd", "bold": True, "border": True}
    )
    cell_format8 = workbook.add_format({"num_format": "0,000", "border": True})

    cols = xl_col_to_name(1) + ":" + xl_col_to_name(n2)
    worksheet1.set_column(cols, 11, cell_format3)
    worksheet2.set_column(cols, 9, cell_format3)

    worksheet2.write(0, 0, "Date", cell_format1)
    worksheet3.write(0, 0, "Date", cell_format1)
    worksheet4.write(0, 0, "Date", cell_format1)
    worksheet5.write(0, 0, "Date", cell_format1)
    worksheet6.write(0, 0, "Date", cell_format1)
    worksheet7.write(0, 0, "Date", cell_format1)
    worksheet8.write(0, 0, "Date", cell_format1)

    worksheet1.set_column("A:A", 36)
    worksheet2.set_column("A:A", 10, cell_format5)
    worksheet3.set_column("A:A", 10, cell_format5)
    worksheet4.set_column("A:A", 10, cell_format5)
    worksheet5.set_column("A:A", 10, cell_format5)
    worksheet6.set_column("A:A", 10, cell_format5)
    worksheet7.set_column("A:A", 10, cell_format5)
    worksheet8.set_column("A:A", 10, cell_format5)

    for i in range(0, n2):
        r = xl_rowcol_to_cell(i + 1, 0)
        formula = "=Returns!" + r + ""
        worksheet2.write(i + 1, 0, dates[i], cell_format7)
        worksheet3.write_formula(i + 1, 0, formula, cell_format7)
        worksheet4.write_formula(i + 1, 0, formula, cell_format7)
        worksheet5.write_formula(i + 1, 0, formula, cell_format7)
        worksheet6.write_formula(i + 1, 0, formula, cell_format7)
        worksheet7.write_formula(i + 1, 0, formula, cell_format7)
        worksheet8.write_formula(i + 1, 0, formula, cell_format7)

    labels_1 = [
        "",
        "",
        "",
        "",
        "Profitability and Other Inputs",
        "Total Days (" + label_days + ")",
        "Mean Return (1)",
        "Compound Annual Growth Rate (CAGR)",
        "Minimum Acceptable Return (MAR) (1)",
        "Significance Level",
        "",
        "Risk Measures based on Returns",
        "Standard Deviation (2)",
        "Mean Absolute Deviation (MAD) (2)",
        "Semi Standard Deviation (2)",
        "First Lower Partial Moment (FLPM) (2)",
        "Second Lower Partial Moment (SLPM) (2)",
        "Expectile (EXPT)",
        "Value at Risk (VaR) (2)",
        "Conditional Value at Risk (CVaR) (2)",
        "Tail Gini of Losses (TG) (2)",
        "Entropic Value at Risk (EVaR) (2)",
        "Relativistic Value at Risk (RLVaR) (2)",
        "Worst Realization (2)",
        "Skewness",
        "Kurtosis",
        "",
        "Risk Measures based on Drawdowns (3)",
        "Ulcer Index (UCI)",
        "Average Drawdown (ADD)",
        "Expectile of Drawdowns (ADD)",
        "Drawdown at Risk (DaR)",
        "Conditional Drawdown at Risk (CDaR)",
        "Entropic Drawdown at Risk (EDaR)",
        "Relativistic Drawdown at Risk (RLDaR)",
        "Max Drawdown (MDD)",
    ]

    for i in range(0, len(labels_1)):
        if labels_1[i] != "":
            worksheet1.write(i, 0, labels_1[i], cell_format1)

    for i in range(0, len(portfolios)):
        a = "Portfolio " + str(i + 1)
        worksheet1.write(3, 1 + i, a, cell_format1)
        worksheet1.write(40, 1 + i, a, cell_format1)
        worksheet3.write(0, 1 + i, a, cell_format1)
        worksheet4.write(0, 1 + i, a, cell_format1)
        worksheet5.write(0, 1 + i, a, cell_format1)
        worksheet6.write(0, 1 + i, a, cell_format1)
        worksheet7.write(0, 1 + i, a, cell_format1)
        worksheet8.write(0, 1 + i, a, cell_format1)

    for j in range(0, len(portfolios)):
        r_0 = xl_rowcol_to_cell(8, 1 + j)  # MAR cell
        r_1 = xl_range_abs(41, 1 + j, 40 + n1, 1 + j)
        r_2 = xl_range_abs(1, 1 + j, n2, 1 + j)
        for i in range(0, n2):
            r_3 = xl_range(i + 1, 1, i + 1, n1)
            r_4 = xl_rowcol_to_cell(i + 1, 1 + j)
            r_5 = xl_range_abs(1, 1 + j, i + 1, 1 + j)
            formula1 = "{=MMULT(" + "Returns!" + r_3 + ",Resume!" + r_1 + ")}"
            formula2 = "=ABS(Portfolios!" + r_4 + "-AVERAGE(Portfolios!" + r_2 + "))"
            formula3 = "=SUM(Portfolios!" + r_5 + ")"
            formula4 = "=MAX(CumRet!" + r_5 + ")-CumRet!" + r_4
            formula5 = (
                "=MAX(Resume!"
                + r_0
                + "/ "
                + str(t_factor)
                + "-Portfolios!"
                + r_4
                + ", 0)"
            )
            formula6 = "=MAX(AVERAGE(Portfolios!" + r_2 + ")-Portfolios!" + r_4 + ", 0)"
            worksheet3.write_formula(i + 1, 1 + j, formula1, cell_format3)
            worksheet4.write_formula(i + 1, 1 + j, formula2, cell_format3)
            worksheet5.write_formula(i + 1, 1 + j, formula3, cell_format3)
            worksheet6.write_formula(i + 1, 1 + j, formula4, cell_format3)
            worksheet7.write_formula(i + 1, 1 + j, formula5, cell_format3)
            worksheet8.write_formula(i + 1, 1 + j, formula6, cell_format3)

        r_6 = xl_rowcol_to_cell(1, 1 + j, True, True)
        formula7 = "=MAX(-CumRet!" + r_6 + ", 0)"
        worksheet6.write_formula(1, 1 + j, formula7, cell_format3)

        r_7 = xl_rowcol_to_cell(9, 1 + j)  # Alpha cell
        AVG = "=AVERAGE(Portfolios!" + r_2 + ") * " + str(t_factor) + ""
        CUM = (
            "{=PRODUCT(1 + Portfolios!"
            + r_2
            + ")^("
            + str(days_per_year)
            + "/"
            + str(days)
            + ")-1}"
        )
        STDEV = "=STDEV(Portfolios!" + r_2 + ") * SQRT(" + str(t_factor) + ")"
        MAD = "=AVERAGE(Absdev!" + r_2 + ") * SQRT(" + str(t_factor) + ")"
        ALPHA = "=" + str(alpha)
        VaR = (
            "=-SMALL(Portfolios!"
            + r_2
            + ",ROUNDUP(COUNT(Portfolios!"
            + r_2
            + ")*"
            + r_7
            + ",0)) * SQRT("
            + str(t_factor)
            + ")"
        )
        CVaR = (
            "=-((SUMIF(Portfolios!"
            + r_2
            + ',"<="&'
            + VaR[2:]
            + "/SQRT("
            + str(t_factor)
            + "),Portfolios!"
            + r_2
            + ")"
        )
        CVaR += (
            "-ROUNDUP(COUNT(Portfolios!"
            + r_2
            + ")*"
            + r_7
            + ",0)*"
            + VaR[2:]
            + "/SQRT("
            + str(t_factor)
            + ")"
            + ")/(COUNT(Portfolios!"
            + r_2
            + ")*"
            + r_7
            + ")+"
            + VaR[2:]
            + "/SQRT("
            + str(t_factor)
            + ")"
            + ") * SQRT("
            + str(t_factor)
            + ")"
        )
        TG = (
            "="
            + str(rk.TG(returns_ @ w_.iloc[:, j], alpha=alpha, a_sim=a_sim))
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        EVaR = (
            "="
            + str(rk.EVaR_Hist(returns_ @ w_.iloc[:, j], alpha=alpha, solver=solver)[0])
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        EXPT = (
            "="
            + str(rk.Expectile(returns_ @ w_.iloc[:, j], tau=tau))
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        RLVaR = (
            "="
            + str(
                rk.RLVaR_Hist(
                    returns_ @ w_.iloc[:, j], alpha=alpha, kappa=kappa, solver=solver
                )
            )
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        WR = "=-MIN(Portfolios!" + r_2 + ") * SQRT(" + str(t_factor) + ")"
        MDD = "=MAX(Drawdown!" + r_2 + ")"
        ADD = "=AVERAGE(Drawdown!" + r_2 + ")"
        DaR = (
            "=+LARGE(Drawdown!"
            + r_2
            + ",ROUNDUP(COUNT(Drawdown!"
            + r_2
            + ")*"
            + r_7
            + ",0))"
        )
        CDaR = (
            "=((SUMIF(Drawdown!" + r_2 + ',">="&' + DaR[2:] + ",Drawdown!" + r_2 + ")"
        )
        CDaR += (
            "-ROUNDUP(COUNT(Drawdown!"
            + r_2
            + ")*"
            + r_7
            + ",0)*"
            + DaR[2:]
            + ")/(COUNT(Drawdown!"
            + r_2
            + ")*"
            + r_7
            + ")+"
            + DaR[2:]
            + ")"
        )
        EDaR = "=" + str(
            rk.EDaR_Abs(returns_ @ w_.iloc[:, j], alpha=alpha, solver=solver)[0]
        )
        EDD = "=" + str(rk.EDD_Abs(returns_ @ w_.iloc[:, j], tau=tau))
        RLDaR = "=" + str(
            rk.RLDaR_Abs(
                returns_ @ w_.iloc[:, j], alpha=alpha, kappa=kappa, solver=solver
            )
        )
        UCI = "=SQRT(SUMSQ(Drawdown!" + r_2 + ")/COUNT(Drawdown!" + r_2 + "))"
        MAR = "=" + str(rf)
        FLPM = "=AVERAGE(devBelowTarget!" + r_2 + ") * SQRT(" + str(t_factor) + ")"
        SLPM = (
            "=SQRT(SUMSQ(devBelowTarget!"
            + r_2
            + ")/(COUNT(devBelowTarget!"
            + r_2
            + ") - 1))"
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        SDEV = (
            "=SQRT(SUMSQ(devBelowMean!"
            + r_2
            + ")/(COUNT(devBelowMean!"
            + r_2
            + ") - 1))"
            + " * SQRT("
            + str(t_factor)
            + ")"
        )
        SKEW = "=SKEW(Portfolios!" + r_2 + ")"
        KURT = "=KURT(Portfolios!" + r_2 + ")"

        labels_2 = [
            "",
            "",
            "",
            "",
            "",
            str(days),
            AVG,
            CUM,
            MAR,
            ALPHA,
            "",
            "",
            STDEV,
            MAD,
            SDEV,
            FLPM,
            SLPM,
            EXPT,
            VaR,
            CVaR,
            TG,
            EVaR,
            RLVaR,
            WR,
            SKEW,
            KURT,
            "",
            "",
            UCI,
            ADD,
            EDD,
            DaR,
            CDaR,
            EDaR,
            RLDaR,
            MDD,
        ]

        for i in range(0, len(labels_2)):
            if labels_1[i] in ["Skewness", "Kurtosis"]:
                worksheet1.write_formula(i, 1 + j, labels_2[i], cell_format6)
            elif labels_1[i][:10] in ["Total Days"]:
                worksheet1.write_formula(i, 1 + j, labels_2[i], cell_format8)
            elif labels_2[i] != "":
                worksheet1.write_formula(i, 1 + j, labels_2[i], cell_format4)

    merge_format = workbook.add_format({"align": "Left", "valign": "vjustify"})
    merge_format.set_text_wrap()
    worksheet1.set_row(1, 215)
    worksheet1.merge_range("A2:K2", __LICENSE__.replace("2021", year), merge_format)
    worksheet1.write(2, 0, "https://portfoliooptimization.org")
    worksheet1.write(36, 0, "(1) Annualized, multiplied by " + str(t_factor))
    worksheet1.write(37, 0, "(2) Annualized, multiplied by √" + str(t_factor))
    worksheet1.write(38, 0, "(3) Based on uncompounded cumulated returns")
    worksheet1.write(0, 0, "Riskfolio-Lib Report", cell_format2)

    workbook.close()
