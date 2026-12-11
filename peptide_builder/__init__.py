"""Peptide sequence to Martini 3 ITP/GRO generator."""

__version__ = "0.1.0"

from .core import BuildResult, build_peptide  # noqa: E402
from .errors import BuilderError, SequenceError  # noqa: E402
from .sequence import ParsedSequence, parse_sequence  # noqa: E402

__all__ = [
    "BuildResult",
    "BuilderError",
    "ParsedSequence",
    "SequenceError",
    "__version__",
    "build_peptide",
    "parse_sequence",
]
