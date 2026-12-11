"""Exceptions raised by peptide_builder."""


class BuilderError(Exception):
    """A user-facing error: bad input, missing tool, or a failed conversion."""


class SequenceError(BuilderError):
    """The peptide sequence could not be parsed or is not supported."""
