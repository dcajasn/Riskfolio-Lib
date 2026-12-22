#####################
Parameters Estimation
#####################

.. raw:: html

    <a href="https://www.kqzyfj.com/click-101359873-15150084?url=https%3A%2F%2Flink.springer.com%2Fbook%2F9783031843037" target="_blank">
        <button style="padding:10px 20px; font-size:16px; background-color: #FFA500; color:white; border:none; border-radius:5px; cursor:pointer; font-weight: bold;">
            Buy Advanced Portfolio Optimization Book on Springer
        </button>
    </a>
    <br>
    <br>

.. raw:: html
    
    <a href="https://portfoliooptimization.org/course/course.html" target="_blank">
        <button style="padding:10px 20px; font-size:16px; background-color: #32CD32; color:white; border:none; border-radius:5px; cursor:pointer; font-weight: bold;">
            Enroll in the Portfolio Optimization with Python Course
        </button>
    </a>
    <br>
    <br>

.. image:: https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86
   :target: https://github.com/sponsors/dcajasn
   :height: 1.75em

.. raw:: html
   
    <br>
   
.. raw:: html

    <a href='https://ko-fi.com/B0B833SXD' target='_blank'><img height='36'style='border:0px;height:36px;' src='https://cdn.ko-fi.com/cdn/kofi1.png?v=2' border='0' alt='Buy Me a Coffee at ko-fi.com' /></a>


This module has functions that allows us to estimate the vector of means, covariance matrix and cokurtosis square matrix using several methods:

- Historical estimates.
- Estimates using exponencial weighted moving averages (EWMA).
- Robust estimates of the covariance matrix like Ledoit and Wolf, Oracle, Shrinkage and Graphical Lasso, j-LoGo :cite:`b-jLogo`, Gerber statistic :cite:`b-Gerber2021` and Denoise :cite:`b-MLforAM` estimators.
- Factors models to estimate the vector of means, covariance matrix, coskewness tensor and cokurtosis square matrix :cite:`b-Boudt2015`.
- The Black Litterman model that allows to incorporate analyst's views on assets' returns in estimates of vector of means and covariance matrix :cite:`b-BlackLitterman`, :cite:`b-Black1`.
- The Augmented Black Litterman model that allows to incorporate analyst's views on risk factors in estimates of vector of means and covariance matrix :cite:`b-Cheung2007`.
- The Black Litterman Bayesian model that allows to incorporate analyst's views on risk factors in estimates of vector of means and covariance matrix :cite:`b-BLB`.
- The Entropy Pooling model that allows to incorporate analyst's views on linear risk measures :cite:`b-Meucci2010`, :cite:`b-Alexandersson2021`.
- The Entropy Pooling model that allows to incorporate analyst's views on tail risk measures :cite:`b-Cajas16`, :cite:`b-Cajas17`.
- Bootstrapping methods to estimate the input parameters of the uncertainty sets on mean vector and covariance matrix for worst case optimization models.


Module Functions
================

.. automodule:: ParamsEstimation
   :members:
   :private-members:
   :member-order: bysource


.. raw:: html

   <h2>Bibliography</h2>

.. bibliography:: biblio.bib
   :style: unsrt
   :labelprefix: B
   :keyprefix: b-
