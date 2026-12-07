================
Tigger Changelog
================

Unreleased
==========

Changes to results:

* Fix east-west pixel scale of FITS images, which was CDELT1/cos(dec) instead of CDELT1. Away from the
  equator, ``tigger-restore`` output changes: beams were too narrow east-west, so restored flux was low
  by a factor of cos(dec). Fitted PSF sizes (``--psf-file``), radial distances ``r`` set when loading
  ASCII, BBS and AIPS CC models, and ``tigger-convert --rename`` names change accordingly.
* ``tigger-restore -n N`` and ``-s SCALE,N`` now act on the N brightest sources, not the N faintest
* ``tigger-restore -s`` now uses the given scale, instead of always scaling by 0.01
* Pixel to sky conversion no longer truncates fractional pixels when CRPIX is an integer

Dependencies:

* MeqTrees Cattery is now optional. FITS primary beams in ``tigger-convert`` need
  ``pip install astro-tigger-lsm[beams]``
* python-casacore is now optional. ``tigger-convert --pa-from-ms``, and ``--center``/``--recenter`` with
  casacore measures directions, need ``pip install astro-tigger-lsm[casacore]``
* Kittens and future are no longer used. Debug messages go through the standard ``logging`` module; the
  verbosity and debug command-line options are unchanged
* The ``dprint``, ``dprintf`` and ``_verbosity`` names (e.g. ``Tigger.dprint``), and
  ``Tigger.startup_dprint``, are removed

Other bug fixes:

* Primary beam expressions can use math functions such as ``cos`` again
* ``tigger-restore --psf-file`` no longer crashes
* ``tigger-tag TAG=TYPE:VALUE`` works again for int, float, str and complex
* NEWSTAR models can be loaded and saved again
* Models loaded from ``.gaul`` files can be saved as ASCII without giving an output format
* Classes added with ``ModelClasses.registerClass`` are now accepted as attribute types
* Unknown ds9 region shapes raise a ``KeyError`` naming the shape
* Fix invalid escape sequences and deprecated SciPy imports

Packaging and development:

* Move the package to ``src/Tigger`` and build with hatchling instead of Poetry
* Add a uv development environment (``uv sync``) with a tracked ``uv.lock``; uv is optional
* Lint with ruff instead of flake8, and update the CI runners and actions
* Expand the test suite, with coverage reports from ``pytest --cov``

1.7.0
=====

* Ported from PyQt 4 to PyQt 5
* Works with Tigger 1.6.0 and Python 3
* Various bug fixes

1.3.9
=====

Changes since 1.3.8:
 
* Improve freq0 parsing logic (#84)
* Install vext.pyqt4 if in virtualenv (#86)
* Use KERN-2 in Dockerfile
* Define f0 outside the "if" block #87

1.3.8
=====

changes since 1.3.7:
 * hack around problem with pkg_resources package bug


1.3.5
=====

 * Provide MS list to tigger-convert --app-to-int operation (#69)
 * Tigger incompatible with pyfits>=3.4 (#71)
 * It's given the correct name (install_requires) so that it will actually have an
   effect on the package manager.
 * PyQt4 is removed from install_requires, since it is not a PyPA-installable package.
   Instead, a check is added to fail setup if it is not already installed.
 * Added missing scipy and pyfits dependencies.



1.3.3
=====

 * renamed package to astro-tigger to resolve name conflict on pypi


