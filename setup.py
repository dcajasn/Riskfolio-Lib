# Copyright (c) 2020-2026 Dany Cajas
# All rights reserved.
# This work is licensed under BSD 3-Clause "New" or "Revised" License.
# License available at https://github.com/dcajasn/Riskfolio-Lib/blob/master/LICENSE.txt


import os
import numpy as np

from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

MAJOR = 8
MINOR = 0
MICRO = 0
VERSION = '%d.%d.%d' % (MAJOR, MINOR, MICRO)

def write_version_py(filename='riskfolio/version.py'):
    cnt = """
# THIS FILE IS GENERATED FROM RISKFOLIO-LIB SETUP.PY
version = '%(version)s'
    """
    a = open(filename, 'w')
    try:
        a.write(cnt % {'version': VERSION,})
    finally:
        a.close()

write_version_py()

DESCRIPTION = "Portfolio Optimization in Python"

with open("README.md", encoding='UTF-8') as fh:
    LONG_DESCRIPTION = fh.read()

DISTNAME = 'riskfolio-lib'
MAINTAINER = 'Dany Cajas'
MAINTAINER_EMAIL = 'dany.cajas.n@uni.pe'
URL = 'https://portfoliooptimization.org'
LICENSE = 'BSD (3-clause)'
KEYWORDS = 'finance, portfolio, optimization, quant, asset allocation, investing'
DOWNLOAD_URL = 'https://github.com/dcajasn/Riskfolio-Lib'
PYTHON_REQUIRES = ">=3.11"

INSTALL_REQUIRES = [
    'numpy>=1.26.4',
    'scipy>=1.16.1',
    'pandas>=2.2.2',
    'matplotlib>=3.9.2',
    'clarabel>=0.11.1',
    'SCS>=3.2.7',
    'cvxpy>=1.7.2',
    'scikit-learn>=1.7.0',
    'statsmodels>=0.14.5',
    'arch>=7.2',
    'xlsxwriter>=3.2.2',
    'networkx>=3.4.2',
    'astropy>=6.1.3',
    'pybind11>=3.1.0',
    'vectorbt>=0.28.0',
]

PACKAGES = [
    'riskfolio',
    'riskfolio.src',
    'riskfolio.external',
]

CLASSIFIERS = [
    'Intended Audience :: Financial and Insurance Industry',
    'Intended Audience :: Science/Research',
    'Programming Language :: Python :: 3.11',
    'Programming Language :: Python :: 3.12',
    'Programming Language :: Python :: 3.13',
    'Programming Language :: Python :: 3.14',
    'Programming Language :: Python :: 3.15',
    'Topic :: Office/Business :: Financial :: Investment',
    'Topic :: Office/Business :: Financial',
    'Topic :: Scientific/Engineering :: Mathematics',
    'Operating System :: Microsoft',
    'Operating System :: Unix',
    'Operating System :: MacOS'
]

if __name__ == "__main__":

    from setuptools import Extension, setup, find_packages
    import sys

    _min_version = PYTHON_REQUIRES.lstrip(">=").split(".")
    if sys.version_info[:2] < (int(_min_version[0]), int(_min_version[1])):
        raise RuntimeError("Riskfolio-Lib requires python " + PYTHON_REQUIRES)

    # Obtain the numpy include directory.  This logic works across numpy versions.
    try:
        numpy_include = np.get_include()
    except AttributeError:
        numpy_include = np.get_numpy_include()

    WIN = sys.platform.startswith("win32")
    eigen_path = os.path.abspath(os.path.join('.', 'lib', 'eigen-3.4.0', 'Eigen'))
    eigen_core_path = os.path.abspath(os.path.join('.', 'lib', 'eigen-3.4.0'))
    eigen_unsupported_path = os.path.abspath(os.path.join('.', 'lib', 'eigen-3.4.0', 'unsupported'))
    external_path = os.path.abspath(os.path.join('.', 'riskfolio', 'external'))

    sources = [os.path.join('riskfolio', 'external', 'cpp_functions_bindings.cpp')]
    if WIN:
        external_module = Pybind11Extension('riskfolio.external.functions',
            sources=sources,
            include_dirs = [numpy_include, eigen_path, eigen_core_path, eigen_unsupported_path, external_path, external_path],
            extra_compile_args = ['/O2', '/fp:fast', '/openmp'],
            define_macros = [('VERSION_INFO', VERSION)],
            )
    elif sys.platform == "darwin":
        include_dirs = [numpy_include, eigen_path, eigen_core_path, eigen_unsupported_path, external_path]
        extra_link_args = ['-lomp']
        openmp_prefix = os.environ.get('OPENMP_PREFIX')
        if openmp_prefix and not (
            os.path.isfile(os.path.join(openmp_prefix, 'include', 'omp.h'))
            and os.path.isfile(os.path.join(openmp_prefix, 'lib', 'libomp.dylib'))
        ):
            raise RuntimeError("OPENMP_PREFIX must contain include/omp.h and lib/libomp.dylib")
        for prefix in (openmp_prefix, os.environ.get('CONDA_PREFIX'), sys.prefix, sys.base_prefix,
                       '/opt/homebrew/opt/libomp', '/usr/local/opt/libomp'):
            if prefix and os.path.isfile(os.path.join(prefix, 'include', 'omp.h')) \
                    and os.path.isfile(os.path.join(prefix, 'lib', 'libomp.dylib')):
                include_dirs.append(os.path.join(prefix, 'include'))
                extra_link_args = [
                    os.path.join(prefix, 'lib', 'libomp.dylib'),
                    '-Wl,-rpath,' + os.path.join(prefix, 'lib'),
                ]
                break
        external_module = Pybind11Extension('riskfolio.external.functions',
            sources=sources,
            include_dirs=include_dirs,
            extra_compile_args=['-O2', '-Ofast', '-Xpreprocessor', '-fopenmp'],
            extra_link_args=extra_link_args,
            define_macros=[('VERSION_INFO', VERSION)],
            )
    else:
        external_module = Pybind11Extension('riskfolio.external.functions',
            sources=sources,
            include_dirs = [numpy_include, eigen_path, eigen_core_path, eigen_unsupported_path, external_path,external_path],
            extra_compile_args = ['-O2', '-Ofast', '-fopenmp'],
            extra_link_args = ['-fopenmp'],
            define_macros = [('VERSION_INFO', VERSION)],
            )

    setup(
        name=DISTNAME,
        author=MAINTAINER,
        author_email=MAINTAINER_EMAIL,
        maintainer=MAINTAINER,
        maintainer_email=MAINTAINER_EMAIL,
        description=DESCRIPTION,
        long_description=LONG_DESCRIPTION,
        long_description_content_type='text/markdown; charset=UTF-8; variant=GFM',
        license=LICENSE,
        keywords=KEYWORDS,
        url=URL,
        version=VERSION,
        download_url=DOWNLOAD_URL,
        python_requires=PYTHON_REQUIRES,
        install_requires=INSTALL_REQUIRES,
        packages=PACKAGES,
        classifiers=CLASSIFIERS,
        project_urls={"Documentation": "https://portfoliooptimization.org",
                      "Issues": "https://github.com/dcajasn/Riskfolio-Lib/issues",
                      "Personal website": "http://financioneroncios.wordpress.com",
                      },
        cmdclass={"build_ext": build_ext},
        ext_modules=[external_module],
    )