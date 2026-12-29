# SteadyMix

面向个人的人民币资产配置、持仓对账和长期复利研究工具。批处理 CLI 读取真实行情与私人流水，按规则提出待人工复核的方案。不会下单。下方保留 Riskfolio-Lib 的上游说明。

| 从这里开始 | 内容 |
|---|---|
| [使用手册](docs/steadymix/guide.md) | 安装、共享数据库、记账、对账、调仓、备份及故障处理 |
| [研究报告](docs/steadymix/research.md) | 六种策略、选型依据、保留检验期、成本和局限 |
| [小额资金补充研究](docs/steadymix/retail.md) | 1 万元的整手限制、可选的场外国开债基金与分月建仓测试 |
| [研究协议](docs/steadymix/protocol.md) · [选型记录](docs/steadymix/selection.json) | 2024 年以前的选型规则与输出 |
| [验证记录](docs/steadymix/validation.md) | 运行证据、独立复算与上游测试限制 |
| [Dot / Codex Skill](.agents/skills/steadymix/SKILL.md) | 机器调用流程、解释规则与隐私边界 |

```bash
./scripts/setup-steadymix
./sm doctor
./sm update
./sm analyze --offline --compare --text
./sm analyze --offline --contribution 10000 --text
./sm backtest --offline --text
```

默认输出 JSON，`--text` 给出中文摘要。空账本只能做模型与空仓情景分析。**个人数据请保存在仓库外。** 默认 SQLite 限本机使用，Dot 等独立任务需配置私有 PostgreSQL 并启用 `STEADYMIX_REQUIRE_SHARED=1`。请在录入真实流水前阅读[隐私与持久化说明](docs/steadymix/guide.md#storage)。

默认模型按预先规定的比较规则选取。历史收益与回撤均来自模拟，无法保证本金安全或未来收益。

---

# Riskfolio-Lib

**Portfolio Optimization in Python, Easy for Everyone.**

<a href="https://www.kqzyfj.com/click-101360347-15150084?url=https%3A%2F%2Flink.springer.com%2Fbook%2F9783031843037" target="_blank">
<div>
<img src="https://raw.githubusercontent.com/dcajasn/Riskfolio-Lib/refs/heads/master/docs/source/_static/Button.png" height="40" />
</div>
</a>
<a href="https://portfoliooptimization.org/course/course.html" target="_blank">
<div>
<img src="https://raw.githubusercontent.com/dcajasn/Riskfolio-Lib/refs/heads/master/docs/source/_static/Button2.png" height="40" />
</div>
<br>
</a>

<div class="row">
<img src="https://raw.githubusercontent.com/dcajasn/Riskfolio-Lib/master/docs/source/images/MSV_Frontier.png" height="200">
<img src="https://raw.githubusercontent.com/dcajasn/Riskfolio-Lib/master/docs/source/images/Pie_Chart.png" height="200">
</div>
<br>
<a href="https://github.com/sponsors/dcajasn"> <img src="https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86" height="30" /></a>
<br>
<a href='https://ko-fi.com/B0B833SXD' target='_blank'><img height='36' style='border:0px;height:36px;' src='https://cdn.ko-fi.com/cdn/kofi1.png?v=2' border='0' alt='Buy Me a Coffee at ko-fi.com' /></a>

<a href="https://github.com/dcajasn/Riskfolio-Lib/stargazers"> <img src="https://img.shields.io/github/stars/dcajasn/Riskfolio-Lib" height="28" /></a>
<a href="https://pepy.tech/projects/riskfolio-lib"> <img src="https://static.pepy.tech/personalized-badge/riskfolio-lib?period=total&units=INTERNATIONAL_SYSTEM&left_color=GREY&right_color=BRIGHTGREEN&left_text=downloads" height="28" /></a>
<a href="https://pepy.tech/projects/riskfolio-lib"> <img src="https://static.pepy.tech/personalized-badge/riskfolio-lib?period=monthly&units=INTERNATIONAL_SYSTEM&left_color=GREY&right_color=ORANGE&left_text=downloads%2Fmonth" height="28" /></a>
<a href="https://riskfolio-lib.readthedocs.io/en/latest/?badge=latest"> <img src="https://readthedocs.org/projects/riskfolio-lib/badge/?version=latest" height="28" /></a>
<a href="https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt"> <img src="https://img.shields.io/github/license/dcajasn/Riskfolio-Lib" height="28" /></a>
<a href="https://mybinder.org/v2/gh/dcajasn/Riskfolio-Lib/HEAD"> <img src="https://mybinder.org/badge_logo.svg" height="28" /></a>
<a href="https://www.star-history.com/?repos=dcajasn%2Friskfolio-lib&type=date&legend=top-left">
 <picture>
   <source media="(prefers-color-scheme: dark)" srcset="https://api.star-history.com/chart?repos=dcajasn/riskfolio-lib&type=date&theme=dark&legend=top-left" />
   <source media="(prefers-color-scheme: light)" srcset="https://api.star-history.com/chart?repos=dcajasn/riskfolio-lib&type=date&legend=top-left" />
   <img alt="Star History Chart" src="https://api.star-history.com/chart?repos=dcajasn/riskfolio-lib&type=date&legend=top-left" />
 </picture>
</a>

## Description

Riskfolio-Lib is a library for making __Portfolio Optimization in Python__ made in Peru &#x1F1F5;&#x1F1EA;. Its objective is to help students, academics and practitioners to build investment portfolios based on mathematically complex models with low effort. It is built on top of
[CVXPY](https://www.cvxpy.org/) and closely integrated
with [Pandas](https://pandas.pydata.org/) data structures.

Some of key functionalities that Riskfolio-Lib offers:

- Mean Risk and Logarithmic Mean Risk (Kelly Criterion) Portfolio Optimization with 4 objective functions:

    - Minimum Risk.
    - Maximum Return.
    - Maximum Utility Function.
    - Maximum Risk Adjusted Return Ratio.

- Mean Risk and Logarithmic Mean Risk (Kelly Criterion) Portfolio Optimization with 28 convex risk measures:

    **Dispersion Risk Measures:**

    - Standard Deviation.
    - Square Root Kurtosis.
    - p-th Root Even Moment of order 2p.
    - Mean Absolute Deviation (MAD).
    - Gini Mean Difference (GMD).
    - Conditional Value at Risk Range.
    - Tail Gini Range.
    - Entropic Value at Risk Range.
    - Relativistic Value at Risk Range.
    - Range.
    &nbsp;
    
    **Downside Risk Measures:**

    - Semi Standard Deviation.
    - Square Root Semi Kurtosis.
    - p-th Root Even Semi Moment of order 2p.
    - First Lower Partial Moment (Omega Ratio).
    - Second Lower Partial Moment (Sortino Ratio).
    - Expectile (EXPT).
    - Conditional Value at Risk (CVaR).
    - Tail Gini.
    - Entropic Value at Risk (EVaR).
    - Relativistic Value at Risk (RLVaR).
    - Worst Case Realization (Minimax).
    &nbsp;
    
    **Drawdown Risk Measures:**

    - Average Drawdown for uncompounded cumulative returns.
    - Ulcer Index for uncompounded cumulative returns.
    - Expectile of Drawdowns (EDD) for uncompounded cumulative returns.
    - Conditional Drawdown at Risk (CDaR) for uncompounded cumulative returns.
    - Entropic Drawdown at Risk (EDaR) for uncompounded cumulative returns.
    - Relativistic Drawdown at Risk (RLDaR) for uncompounded cumulative returns.
    - Maximum Drawdown (Calmar Ratio) for uncompounded cumulative returns.

- Risk Parity Portfolio Optimization with 24 convex risk measures:

    **Dispersion Risk Measures:**

    - Standard Deviation.
    - Square Root Kurtosis.
    - p-th Root Even Moment of order 2p.
    - Mean Absolute Deviation (MAD).
    - Gini Mean Difference (GMD).
    - Conditional Value at Risk Range.
    - Tail Gini Range.
    - Entropic Value at Risk Range.
    - Relativistic Value at Risk Range.
    &nbsp;

    **Downside Risk Measures:**

    - Semi Standard Deviation.
    - Square Root Semi Kurtosis.
    - p-th Root Even Semi Moment of order 2p.
    - First Lower Partial Moment (Omega Ratio).
    - Second Lower Partial Moment (Sortino Ratio).
    - Expectile (EXPT).
    - Conditional Value at Risk (CVaR).
    - Tail Gini.
    - Entropic Value at Risk (EVaR).
    - Relativistic Value at Risk (RLVaR).
    &nbsp;
    
    **Drawdown Risk Measures:**

    - Ulcer Index for uncompounded cumulative returns.
    - Expectile of Drawdowns (EDD) for uncompounded cumulative returns.
    - Conditional Drawdown at Risk (CDaR) for uncompounded cumulative returns.
    - Entropic Drawdown at Risk (EDaR) for uncompounded cumulative returns.
    - Relativistic Drawdown at Risk (RLDaR) for uncompounded cumulative returns.

- Hierarchical Clustering Portfolio Optimization: Hierarchical Risk Parity (HRP) and Hierarchical Equal Risk Contribution (HERC) with 40 risk measures using naive risk parity:

    **Dispersion Risk Measures:**

    - Standard Deviation.
    - Variance.
    - Square Root Kurtosis.
    - 2p-th Root of Even Moment of Order 2p.
    - Mean Absolute Deviation (MAD).
    - Gini Mean Difference (GMD).
    - Value at Risk Range.
    - Conditional Value at Risk Range.
    - Tail Gini Range.
    - Entropic Value at Risk Range.
    - Relativistic Value at Risk Range.
    - Range.
    &nbsp;
    
    **Downside Risk Measures:**

    - Semi Standard Deviation.
    - Fourth Root Semi Kurtosis.
    - 2p-th Root Even Semi Moment of order 2p.
    - First Lower Partial Moment (Omega Ratio).
    - Second Lower Partial Moment (Sortino Ratio).
    - Expectile (EXPT).
    - Value at Risk (VaR).
    - Conditional Value at Risk (CVaR).
    - Tail Gini.
    - Entropic Value at Risk (EVaR).
    - Relativistic Value at Risk (RLVaR).
    - Worst Case Realization (Minimax).
    &nbsp;
    
    **Drawdown Risk Measures:**

    - Average Drawdown for compounded and uncompounded cumulative returns.
    - Ulcer Index for compounded and uncompounded cumulative returns.
    - Expectile of Drawdowns (EDD) for compounded and uncompounded cumulative returns.
    - Drawdown at Risk (DaR) for compounded and uncompounded cumulative returns.
    - Conditional Drawdown at Risk (CDaR) for compounded and uncompounded cumulative returns.
    - Entropic Drawdown at Risk (EDaR) for compounded and uncompounded cumulative returns.
    - Relativistic Drawdown at Risk (RLDaR) for compounded and uncompounded cumulative returns.
    - Maximum Drawdown (Calmar Ratio) for compounded and uncompounded cumulative returns.

- Nested Clustered Optimization (NCO) with four objective functions and the available risk measures to each objective:

    - Minimum Risk.
    - Maximum Return.
    - Maximum Utility Function.
    - Equal Risk Contribution.

- Worst Case Mean Variance Portfolio Optimization.
- Relaxed Risk Parity Portfolio Optimization.
- Ordered Weighted Averaging (OWA) Portfolio Optimization.
- Mean-Variance-Skewness-Kurtosis (MVSK) Portfolio Optimization (Semidefinite Relaxation).
- Portfolio optimization with Black Litterman model.
- Portfolio optimization with Risk Factors model.
- Portfolio optimization with Black Litterman Bayesian model.
- Portfolio optimization with Augmented Black Litterman model.
- Portfolio optimization with Entropy Pooling model.
- Portfolio optimization with constraints on tracking error and turnover.
- Portfolio optimization with short positions and leveraged portfolios.
- Portfolio optimization with constraints on maximum number of assets and number of effective assets.
- Portfolio optimization with constraints based on graph information.
- Portfolio optimization with inequality constraints on risk contributions for variance.
- Portfolio optimization with inequality constraints on factor risk contributions for variance.
- Portfolio optimization with integer constraints such as Cardinality on Assets and Categories, Mutually Exclusive and Join Investment.
- Tools to build efficient frontier for 24 convex risk measures.
- Tools to build linear constraints on assets, asset classes and risk factors.
- Tools to build views on assets and asset classes.
- Tools to build views on risk factors.
- Tools to build views on linear risk measures.
- Tools to build views on tail risk measures.
- Tools to build risk contribution constraints per asset classes.
- Tools to build risk contribution constraints per risk factor using explicit risk factors and principal components.
- Tools to build bounds constraints for Hierarchical Clustering Portfolios.
- Tools to calculate risk measures.
- Tools to calculate risk contributions per asset.
- Tools to calculate risk contributions per risk factor.
- Tools to calculate uncertainty sets for mean vector and covariance matrix.
- Tools to calculate assets clusters based on codependence metrics.
- Tools to estimate loadings matrix (Stepwise Regression and Principal Components Regression).
- Tools to visualizing portfolio properties and risk measures.
- Tools to build reports on Jupyter Notebook and Excel. 
- Option to use commercial optimization solvers such as MOSEK or GUROBI for large scale problems.


## Documentation

Online documentation is available at [Documentation](https://riskfolio-lib.readthedocs.io/en/latest/).

The docs include a [tutorial](https://riskfolio-lib.readthedocs.io/en/latest/examples.html)
with examples that shows the capacities of Riskfolio-Lib.


## Choosing a Solver

Due to Riskfolio-Lib is based on CVXPY, Riskfolio-Lib can use the same solvers available for CVXPY. The list of solvers compatible with CVXPY is available in [Choosing a solver](https://www.cvxpy.org/tutorial/advanced/index.html#choosing-a-solver) section of CVXPY's documentation. However, to select an adequate solver for each risk measure we can use the following table that specifies which type of programming technique is used to model each risk measure.

| Risk Measure                          | LP | QP | SOCP | SDP | EXP | POW |
|---------------------------------------|----|----|------|-----|-----|-----|
| Variance (MV)                         |    |    | X    | X*  |     |     |
| Mean Absolute Deviation (MAD)         | X  |    |      |     |     |     |
| Gini Mean Difference (GMD)            |    |    |      |     |     | X** |
| Semi Variance (MSV)                   |    |    | X    |     |     |     |
| Kurtosis (KT)                         |    |    |      | X   |     |     |
| Even Moment (EM)                      |    |    |      |     |     | X** |
| Semi Kurtosis (SKT)                   |    |    |      | X   |     |     |
| Even Semi Moment (ESM)                |    |    |      |     |     | X** |
| First Lower Partial Moment (FLPM)     | X  |    |      |     |     |     |
| Second Lower Partial Moment (SLPM)    |    |    | X    |     |     |     |
| Expectile (EXPT)                      | X  |    |      |     |     |     |
| Conditional Value at Risk (CVaR)      | X  |    |      |     |     |     |
| Tail Gini (TG)                        |    |    |      |     |     | X** |
| Entropic Value at Risk (EVaR)         |    |    |      |     | X** |     |
| Relativistic Value at Risk (RLVaR)    |    |    |      |     |     | X** |
| Worst Realization (WR)                | X  |    |      |     |     |     |
| CVaR Range (CVRG)                     | X  |    |      |     |     |     |
| Tail Gini Range (TGRG)                |    |    |      |     |     | X** |
| EVaR Range (EVRG)                     |    |    |      |     | X** |     |
| RLVaR Range (RVRG)                    |    |    |      |     |     | X** |
| Range (RG)                            | X  |    |      |     |     |     |
| Average Drawdown (ADD)                | X  |    |      |     |     |     |
| Ulcer Index (UCI)                     |    |    | X    |     |     |     |
| Expectile of Drawdowns (EDD)          | X  |    |      |     |     |     |
| Conditional Drawdown at Risk (CDaR)   | X  |    |      |     |     |     |
| Entropic Drawdown at Risk (EDaR)      |    |    |      |     | X** |     |
| Relativistic Drawdown at Risk (RLDaR) |    |    |      |     |     | X** |
| Maximum Drawdown (MDD)                | X  |    |      |     |     |     |

(*) When SDP graph theory constraints or risk contribution constraints are included. In the case integer programming graph theory constraints are included, the model assume the SOCP formulation.

(**) For these models is highly recommended to use MOSEK as solver, due to in some cases CLARABEL cannot find a solution and SCS takes too much time to solve them.

LP - Linear Programming refers to problems with a linear objective function and linear constraints.

QP - Quadratic Programming refers to problems with a quadratic objective function and linear constraints.

SOCP - Second Order Cone Programming refers to problems with second-order cone constraints.

SDP - Semidefinite Programming refers to problems with positive semidefinite constraints.

EXP - refers to problems with exponential cone constraints.

POW - refers to problems with 3-dimensional power cone constraints.


## Dependencies

Riskfolio-Lib supports Python 3.11 or higher.

Installation requires:

- [numpy](http://www.numpy.org/) >= 1.26.4
- [scipy](https://www.scipy.org/) >= 1.16.1
- [pandas](https://pandas.pydata.org/) >= 2.2.2
- [matplotlib](https://matplotlib.org/) >= 3.9.2
- [clarabel](https://clarabel.org/stable/) >= 0.11.1
- [scs](https://www.cvxgrp.org/scs/) >= 3.2.7
- [cvxpy](https://www.cvxpy.org/) >= 1.7.2
- [scikit-learn](https://scikit-learn.org/stable/) >= 1.7.0
- [statsmodels](https://www.statsmodels.org/) >= 0.14.5
- [arch](https://bashtage.github.io/arch/) >= 7.2
- [xlsxwriter](https://xlsxwriter.readthedocs.io) >= 3.2.2
- [networkx](https://networkx.org) >= 3.4.2
- [astropy](https://www.astropy.org) >= 6.1.3
- [pybind11](https://pybind11.readthedocs.io/en/stable/) >= 3.1.0

Examples requires:

- [yfinance](https://ranaroussi.github.io/yfinance/)
- [mosek](https://www.mosek.com)
- [vectorbt](https://vectorbt.dev)
  

## Installation

The latest stable release (and older versions) can be installed from PyPI:

    pip install riskfolio-lib


## Contributing

Contributions of all kinds are welcome and greatly appreciated. Riskfolio-Lib is an 
independent open-source project, and community support plays a vital role in its 
continued development, maintenance, and growth.

### Financial Support

If you would like to support the long-term sustainability of Riskfolio-Lib, you can 
contribute financially in any of the following ways:

- Purchase my book [Advanced Portfolio Optimization: a Cutting-Edge Quantitative Approach](https://www.kqzyfj.com/click-101359873-15150084?url=https%3A%2F%2Flink.springer.com%2Fbook%2F9783031843037).
- Enroll in my course [Portfolio Optimization with Python](https://www.paypal.com/ncp/payment/GN55W4UQ7VAMN).
- Become a sponsor through [GitHub Sponsors](https://github.com/sponsors/dcajasn).
- Make a donation via [Ko-fi](https://ko-fi.com/B0B833SXD).
- Hire me for consulting services through my [LinkedIn](https://www.linkedin.com/in/dany-cajas/) or contact me by [Email](mailto:dcajasn@gmail.com).

### Other Ways to Contribute

You can also contribute directly to the project by:

- Improve and expand the documentation.
- Enhance the performance and efficiency of existing code.
- Implement new optimization objectives, risk measures, robust estimation techniques, and 
  other portfolio optimization features.
- Develop additional examples and tutorials using Jupyter notebooks.
- Help expand the test suite by writing and improving tests with pytest.
- Suggest journal articles, research papers, blog posts, or other resources related to 
  portfolio optimization, quantitative finance, machine learning or econometrics that 
  could inspire new features or improvements in Riskfolio-Lib.

Whether you contribute code, documentation, examples, tests, ideas, feedback, financial 
support, or simply help spread the word about Riskfolio-Lib, your support helps make the 
project a better tool for the quantitative finance community.

## Citing

If you use Riskfolio-Lib for published work, please use the following BibTeX entry:

```bibtex
@misc{riskfolio,
      author = {Dany Cajas},
      title = {Riskfolio-Lib (8.0)},
      year  = {2026},
      url   = {https://github.com/dcajasn/Riskfolio-Lib},
      }
```

## RoadMap

The plan for this module is to add more functions that will be very useful
to asset managers.

- Add more functions based on suggestion of users.
