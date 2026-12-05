"""Tigger.verbosity: the Kittens-compatible verbosity levels on top of logging."""
import logging

import pytest

from Tigger import verbosity
from Tigger.verbosity import log_level


@pytest.fixture(autouse=True)
def restore_logger_levels():
    names = ["Tigger", *verbosity.LEGACY_CONTEXTS.values(), "custom.logger"]
    saved = {name: logging.getLogger(name).level for name in names}
    yield
    for name, level in saved.items():
        logging.getLogger(name).setLevel(level)


@pytest.mark.parametrize("verbosity_level, expected", [
    (-1, logging.WARNING), (0, logging.WARNING), (1, logging.INFO),
    (2, logging.DEBUG), (3, logging.DEBUG - 1), (5, logging.DEBUG - 3),
])
def test_log_level(verbosity_level, expected):
    assert log_level(verbosity_level) == expected


@pytest.mark.parametrize("n", range(0, 6))
def test_verbosity_n_shows_exactly_messages_of_level_up_to_n(n):
    """The Kittens rule: with verbosity N, a message of level k is shown iff 1 <= N and k <= N."""
    logger = logging.getLogger("custom.logger")
    logger.setLevel(log_level(n))
    message_level = {0: logging.INFO, 1: logging.INFO, 2: logging.DEBUG}
    for k in range(0, 6):
        shown = logger.isEnabledFor(message_level.get(k, log_level(k)))
        assert shown == (n >= 1 and k <= n), (n, k)


def test_set_verbosity_maps_legacy_contexts():
    verbosity.set_verbosity("lsmformats", 2)
    assert logging.getLogger("Tigger.Models.Formats").level == logging.DEBUG
    assert logging.getLogger("Tigger.Models.Formats.ASCII").getEffectiveLevel() == logging.DEBUG
    verbosity.set_verbosity("imaging", 1)
    assert logging.getLogger("Tigger.Tools.Imaging").level == logging.INFO
    verbosity.set_verbosity("custom.logger", 3)
    assert logging.getLogger("custom.logger").level == log_level(3)


def test_configure_parses_debug_specs():
    imaging_before = logging.getLogger("Tigger.Tools.Imaging").level
    verbosity.configure(debug=["tigger=1", "lsmhtml=4", "imaging=notanumber", "nolevel"])
    assert logging.getLogger("Tigger").level == logging.INFO
    assert logging.getLogger("Tigger.Models.Formats.ModelHTML").level == log_level(4)
    assert logging.getLogger("Tigger.Tools.Imaging").level == imaging_before  # ignored, as Kittens did


def test_messages_reach_the_log(caplog, data_dir):
    import Tigger
    with caplog.at_level(logging.DEBUG, logger="Tigger.Models.Formats"):
        Tigger.load(str(data_dir / "deep4.gaul"), verbose=False)
    messages = [rec.getMessage() for rec in caplog.records]
    assert any(msg.startswith("importing PyBDSM gaul/srl file") for msg in messages)
    assert any(msg.startswith("imported 38 sources") for msg in messages)
