import pytest

from peptide_builder import SequenceError, parse_sequence


@pytest.mark.parametrize(
    "text, expected",
    [
        ("KLVFF", "KLVFF"),
        ("klvff", "KLVFF"),
        ("  KLV FF\n", "KLVFF"),
        ("Lys-Leu-Val-Phe-Phe", "KLVFF"),
        ("LYS-leu-VAL-phe-PHE", "KLVFF"),
        ("Ala", "ALA"),  # no hyphen means one-letter codes
    ],
)
def test_parses_one_and_three_letter_forms(text, expected):
    parsed = parse_sequence(text)
    assert parsed.one_letter == expected
    assert parsed.d_positions == ()
    assert parsed.amidated is False


def test_amidated_suffix_one_letter():
    parsed = parse_sequence("KLVFF-NH2")
    assert parsed.one_letter == "KLVFF"
    assert parsed.amidated is True


def test_amidated_suffix_three_letter():
    parsed = parse_sequence("Lys-Leu-NH2")
    assert parsed.one_letter == "KL"
    assert parsed.amidated is True


def test_d_residues_are_recorded():
    parsed = parse_sequence("Tyr-D-Ala-Gly-Phe-D-Leu")
    assert parsed.one_letter == "YAGFL"
    assert parsed.d_positions == (2, 5)


@pytest.mark.parametrize(
    "text, message",
    [
        ("", "empty"),
        ("   ", "empty"),
        ("-NH2", "no residues"),
        ("KLVXZ", "X, Z"),
        ("Lys-Xyz", "Unknown residue"),
        ("His-Aib-Glu", "Aib"),
        ("Lys-D-2-Nal", "2-Nal"),
        ("Lys--Leu", "Malformed"),
        ("Lys-D", "D- prefix"),
        ("Ala-D-Gly", "achiral"),
    ],
)
def test_rejects_bad_sequences(text, message):
    with pytest.raises(SequenceError, match=message):
        parse_sequence(text)
