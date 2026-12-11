"""Parse peptide sequences written in one-letter or hyphenated three-letter form.

Accepted forms:

- One-letter codes, case-insensitive: ``KLVFF``
- Hyphen-separated three-letter codes: ``Lys-Leu-Val-Phe-Phe``
- D-residues in three-letter form: ``Tyr-D-Ala-Gly``
- A trailing ``-NH2`` marks an amidated C terminus: ``KLVFF-NH2``

Whitespace is ignored.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from .errors import SequenceError

THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
ONE_LETTER = frozenset(THREE_TO_ONE.values())

# Residues people commonly type that martinize2's Martini 3 mappings do not cover.
KNOWN_NONSTANDARD = {
    "AIB": "Aib",
    "NAL": "Nal",
    "2-NAL": "2-Nal",
    "ORN": "Orn",
    "NLE": "Nle",
    "SEC": "Sec",
    "PYL": "Pyl",
    "HYP": "Hyp",
    "DAB": "Dab",
    "DAP": "Dap",
    "CIT": "Cit",
    "SAR": "Sar",
}


@dataclass(frozen=True)
class ParsedSequence:
    """A parsed peptide.

    ``one_letter`` is the residue sequence N to C terminus. ``d_positions`` holds
    1-based positions entered as D-residues. ``amidated`` is True when the input
    ended in ``-NH2``.
    """

    one_letter: str
    d_positions: tuple[int, ...] = ()
    amidated: bool = False

    def __len__(self) -> int:
        return len(self.one_letter)


def parse_sequence(text: str) -> ParsedSequence:
    """Parse ``text`` into a :class:`ParsedSequence` or raise :class:`SequenceError`."""
    if text is None:
        raise SequenceError("Sequence is empty.")
    cleaned = re.sub(r"\s+", "", text)
    if not cleaned:
        raise SequenceError("Sequence is empty.")

    amidated = False
    suffix = re.search(r"-NH2$", cleaned, flags=re.IGNORECASE)
    if suffix:
        amidated = True
        cleaned = cleaned[: suffix.start()]
        if not cleaned:
            raise SequenceError("Sequence has a -NH2 terminus but no residues.")

    if cleaned.startswith("-") or cleaned.endswith("-") or "--" in cleaned:
        raise SequenceError(f"Malformed sequence: {text.strip()!r}.")

    if "-" in cleaned:
        one_letter, d_positions = _parse_three_letter(cleaned)
    else:
        one_letter, d_positions = _parse_one_letter(cleaned), ()

    return ParsedSequence(one_letter=one_letter, d_positions=d_positions, amidated=amidated)


def _parse_one_letter(text: str) -> str:
    upper = text.upper()
    invalid = sorted(set(upper) - ONE_LETTER)
    if invalid:
        raise SequenceError(
            "Unsupported one-letter code(s): "
            + ", ".join(invalid)
            + ". Use the 20 standard amino acids (ACDEFGHIKLMNPQRSTVWY), "
            "or hyphen-separated three-letter codes such as Lys-Leu-Val."
        )
    return upper


def _parse_three_letter(text: str) -> tuple[str, tuple[int, ...]]:
    tokens = text.split("-")
    letters: list[str] = []
    d_positions: list[int] = []
    index = 0
    while index < len(tokens):
        token = tokens[index].upper()
        is_d = False
        if token == "D" and index + 1 < len(tokens):
            is_d = True
            index += 1
            token = tokens[index].upper()
        elif token == "D":
            raise SequenceError("A D- prefix must be followed by an amino-acid name.")

        if token == "2" and index + 1 < len(tokens) and tokens[index + 1].upper() == "NAL":
            token = "2-NAL"
        if token in KNOWN_NONSTANDARD:
            raise SequenceError(
                f"Residue {KNOWN_NONSTANDARD[token]!r} is not available in the Martini 3 "
                "martinize2 mappings; it needs a custom mapping."
            )
        if token not in THREE_TO_ONE:
            raise SequenceError(
                f"Unknown residue {tokens[index]!r}. Three-letter input must use "
                "standard names such as Ala, Lys or Phe, separated by hyphens."
            )
        letters.append(THREE_TO_ONE[token])
        if is_d:
            if token == "GLY":
                raise SequenceError("Glycine is achiral, so D-Gly is not meaningful.")
            d_positions.append(len(letters))
        index += 1

    return "".join(letters), tuple(d_positions)
