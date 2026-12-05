==========================
Tigger-LSM: LSM Libs/utils
==========================

Installing Tigger-LSM
=====================

Ubuntu package
--------------

Enable the KERN suite and install the tigger-lsm package.


from pypi or from source
------------------------

requirements: astropy, numpy and scipy. pip installs these automatically.

From pip::

    $ pip install astro-tigger-lsm

Some ``tigger-convert`` options need optional dependencies, installed as extras:

* ``beams`` (MeqTrees Cattery): FITS primary beam patterns with ``--primary-beam``
* ``casacore`` (python-casacore): ``--center``/``--recenter`` with a measures direction
  string such as ``j2000,1h5m0.2s,+30d14m15s``, and ``--pa-from-ms``

::

    $ pip install 'astro-tigger-lsm[beams,casacore]'

or from source::

    $ git clone https://github.com/ratt-ru/tigger-lsm
    $ cd tigger-lsm
    $ pip install .

Development
-----------

With `uv <https://docs.astral.sh/uv/>`_, ``uv sync`` creates a virtual environment with
the package (editable) and the development tools (pytest, ruff); add ``--extra beams``
and/or ``--extra casacore`` for the optional dependencies. Then::

    $ uv run pytest
    $ uv run ruff check

``uv.lock`` pins the development environment; after changing dependencies in
``pyproject.toml``, run ``uv lock`` and commit the updated lockfile. It does not
constrain users installing the package from PyPI.

uv is optional: ``pip install -e . pytest ruff`` gives the same environment.


Using Tigger-LSM
================

In python:

    $ import Tigger
    $ model = Tigger.load("foo.lsm.html")

In the shell

    $ tigger-convert foo.txt foo.lsm.html


Questions or problems
=====================

Open an issue on github

https://github.com/ratt-ru/tigger-lsm/issues


Tests
=====

.. image:: https://github.com/ratt-ru/tigger-lsm/actions/workflows/test_installation.yml/badge.svg?branch=master
    :target: https://github.com/ratt-ru/tigger-lsm/actions/workflows/test_installation.yml
