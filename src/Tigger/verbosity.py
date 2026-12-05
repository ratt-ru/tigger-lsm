"""Verbosity levels for Tigger's loggers.

Tigger used to print debug messages via Kittens.utils.verbosity, where a message of level k
was shown when the verbosity of its context was set to N >= k (N=0 meaning silent). The
same scheme is kept on top of the standard logging module, so that the command-line
options (-d Context=Level, -v N) behave as before:

    message level 0, 1  -> logging.INFO
    message level 2     -> logging.DEBUG
    message level k > 2 -> logging.DEBUG + 2 - k   (finer-grained debug)

and verbosity N sets a logger's threshold to log_level(N).
"""
import logging

# Kittens verbosity contexts used by earlier versions, mapped to the loggers that replace them
LEGACY_CONTEXTS = {
    "tigger": "Tigger",
    "lsmformats": "Tigger.Models.Formats",
    "lsmhtml": "Tigger.Models.Formats.ModelHTML",
    "imaging": "Tigger.Tools.Imaging",
}


def log_level(verbosity):
    """Returns the logging level corresponding to a verbosity (or message) level."""
    if verbosity <= 0:
        return logging.WARNING
    if verbosity == 1:
        return logging.INFO
    return logging.DEBUG + 2 - verbosity


def set_verbosity(context, verbosity):
    """Sets the verbosity of a context: a legacy Kittens context name, or a logger name."""
    logging.getLogger(LEGACY_CONTEXTS.get(context, context)).setLevel(log_level(verbosity))


def configure(debug=(), timestamps=False):
    """Sets up console logging (to stderr) for the command-line tools.

    debug: "Context=Level" strings as given to the -d/--debug options. Entries without an
    integer level are ignored, as they were by Kittens.
    timestamps: prefix messages with the time elapsed since startup (useful for timing).
    """
    fmt = "%(name)s(%(filename)s:%(lineno)d:%(funcName)s): %(message)s"
    if timestamps:
        fmt = "%(relativeCreated)8.0fms " + fmt
    logging.basicConfig(format=fmt)
    for spec in debug or ():
        context, _, level = spec.partition("=")
        try:
            set_verbosity(context, int(level))
        except ValueError:
            pass
