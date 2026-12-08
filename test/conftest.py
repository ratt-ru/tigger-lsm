import math
import pathlib

import pytest

DATA = pathlib.Path(__file__).parent
DEG = math.pi / 180
ARCSEC = DEG / 3600

# field centre of the small model: RA 85.65 deg, Dec 49.85 deg (near 3C147)
RA0, DEC0 = 85.65 * DEG, 49.85 * DEG


@pytest.fixture
def data_dir():
    return DATA


def make_small_model():
    """A five-source model exercising points, gaussians, polarization, RM, spectral indices and tags.

    Fluxes are distinct so that brightness ordering is unambiguous: A (10) > B (5) > C (2) > D (1) > E (0.5).
    """
    from Tigger.Models import ModelClasses, SkyModel

    def pos(dra_arcsec, ddec_arcsec):
        return ModelClasses.Position(RA0 + dra_arcsec * ARCSEC / math.cos(DEC0), DEC0 + ddec_arcsec * ARCSEC)

    freq0 = 1.4e9
    sources = [
        SkyModel.Source("A", pos(0, 0), ModelClasses.Polarization(10.0, 0.1, 0.2, 0.0),
                        spectrum=ModelClasses.SpectralIndex(-0.7, freq0)),
        SkyModel.Source("B", pos(60, 30), ModelClasses.PolarizationWithRM(5.0, 0.5, 0.0, 0.0, 30.0, freq0),
                        shape=ModelClasses.Gaussian(10 * ARCSEC, 5 * ARCSEC, 30 * DEG)),
        SkyModel.Source("C", pos(-120, 60), ModelClasses.Polarization(2.0, 0.0, 0.0, 0.0),
                        spectrum=ModelClasses.SpectralIndex(-1.0, freq0)),
        SkyModel.Source("D", pos(200, -100), ModelClasses.Polarization(1.0, 0.0, 0.0, 0.0)),
        SkyModel.Source("E", pos(-300, -300), ModelClasses.Polarization(0.5, 0.0, 0.0, 0.0)),
    ]
    sources[0].setAttribute("calibrator", True)
    sources[2].setAttribute("calibrator", True)
    sources[3].setAttribute("faint", True)
    model = SkyModel.SkyModel(*sources)
    model.setFieldCenter(RA0, DEC0)
    model.setRefFreq(freq0)
    return model


@pytest.fixture
def small_model():
    return make_small_model()


@pytest.fixture
def refmodel(data_dir):
    """The 325-source 3C147 reference model shipped with the tests."""
    import Tigger
    return Tigger.load(str(data_dir / "3C147-HI6.refmodel.lsm.html"), verbose=False)


@pytest.fixture
def run_cli(monkeypatch, data_dir):
    """Runs a Tigger console script's main() in-process (so coverage and tracebacks work), from the test data dir.

    Returns the exit code: 0 on normal return, else the SystemExit code.
    """
    monkeypatch.chdir(data_dir)
    # the scripts set logger levels from their verbosity options: put them back afterwards
    import logging
    loggers = [logging.getLogger(name) for name in
               ("Tigger", "Tigger.Models.Formats", "Tigger.Models.Formats.ModelHTML", "Tigger.Tools.Imaging")]
    for logger in loggers:
        monkeypatch.setattr(logger, "level", logger.level)

    def run(script, *args):
        import importlib
        module = importlib.import_module(f"Tigger.bin.{script}")
        monkeypatch.setattr("sys.argv", [script.replace("_", "-"), *map(str, args)])
        try:
            module.main()
        except SystemExit as exc:
            return exc.code if isinstance(exc.code, int) else (0 if exc.code is None else 1)
        return 0

    return run
