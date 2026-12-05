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

    $ git clone https://github.com/ska-sa/tigger-lsm
    $ cd tigger-lsm
    $ python setup.py install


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

https://github.com/ska-sa/tigger-lsm


Travis
======

.. image:: https://travis-ci.org/ska-sa/tigger-lsm.svg?branch=master
    :target: https://travis-ci.org/ska-sa/tigger-lsm
