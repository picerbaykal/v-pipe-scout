"""Tests for how the Primer & Probe Checker places an oligo on the reference."""

from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from subpages.primer_probe_checker import (
    align_primer_to_reference,
    extract_positions_from_header,
    get_primer_letters,
    search_reference,
)

DATA = Path(__file__).parent.parent / "data"


@pytest.fixture(scope="module")
def reference():
    return str(next(SeqIO.parse(DATA / "NC_045512.2.fasta", "fasta")).seq).upper()


@pytest.fixture(scope="module")
def artic():
    return [
        (rec.id, str(rec.seq).upper())
        for rec in SeqIO.parse(DATA / "SARS-CoV-2.primer.fasta", "fasta")
    ]


class TestHeaderCoordinates:
    def test_every_bundled_artic_oligo_is_placed(self, artic, reference):
        """All 197 bundled oligos carry header coordinates and get a place."""
        placed = [extract_positions_from_header(n, s, reference) for n, s in artic]
        assert len(artic) == 197
        assert all(p is not None for p in placed)

    def test_place_has_the_oligos_length(self, artic, reference):
        for name, seq in artic:
            start, end, _ = extract_positions_from_header(name, seq, reference)
            assert end - start + 1 == len(seq), name

    def test_expected_letters_match_the_reference(self, artic, reference):
        """191 oligos equal the reference exactly; 6 differ at one base by design."""
        differing = {}
        for name, seq in artic:
            start, end, strand = extract_positions_from_header(name, seq, reference)
            letters = get_primer_letters(seq, start, strand)
            n = sum(reference[pos - 1] != base for pos, base in letters.items())
            if n:
                differing[name.split("::")[0]] = n
        assert len(differing) == 6
        assert set(differing.values()) == {1}

    def test_header_place_equals_string_search(self, artic, reference):
        """Where the oligo occurs exactly, the header and the search agree."""
        for name, seq in artic:
            found = search_reference(seq, reference)
            if found:
                assert extract_positions_from_header(name, seq, reference) == found, name

    def test_start_counted_from_zero(self, reference):
        seq = reference[47:78]  # bases 48..78
        assert extract_positions_from_header("x::NC_045512.2:47-78", seq, reference) == (48, 78, "+")

    def test_start_counted_from_one(self, reference):
        seq = reference[47:78]
        assert extract_positions_from_header("x::NC_045512.2:48-78", seq, reference) == (48, 78, "+")

    def test_strand_comes_from_the_sequence_not_the_name(self, reference):
        seq = str(Seq(reference[28334:28358]).reverse_complement())  # CDC N1-R
        assert extract_positions_from_header("N1-R::NC_045512.2:28334-28358", seq, reference) == (28335, 28358, "-")

    def test_no_coordinates_in_header(self, reference):
        assert extract_positions_from_header("N1-F", "GACCCCAAAATCAGCGAAAT", reference) is None

    def test_length_fits_neither_reading(self, reference):
        seq = reference[47:78]
        assert extract_positions_from_header("x::NC_045512.2:47-90", seq, reference) is None

    def test_oligo_does_not_sit_at_the_header_place(self, reference):
        seq = reference[1000:1031]
        assert extract_positions_from_header("x::NC_045512.2:47-78", seq, reference) is None


CDC = {
    "N1-F": ("GACCCCAAAATCAGCGAAAT", (28287, 28306, "+")),
    "N1-P": ("ACCCCGCATTACGTTTGGTGGACC", (28309, 28332, "+")),
    "N1-R": ("TCTGGTTACTGCCAGTTGAATCTG", (28335, 28358, "-")),
    "N2-F": ("TTACAAACATTGGCCGCAAA", (29164, 29183, "+")),
    "N2-P": ("ACAATTTGCCCCCAGCGCTTCAG", (29188, 29210, "+")),
    "N2-R": ("GCGCGACATTCCGAAGAA", (29213, 29230, "-")),
}
OTHER = {"A": "C", "C": "A", "G": "T", "T": "G"}


def _change(seq, *indexes):
    out = list(seq)
    for i in indexes:
        out[i] = OTHER[out[i]]
    return "".join(out)


class TestClosestFit:
    @pytest.mark.parametrize("name", CDC)
    def test_one_changed_base_anywhere_keeps_the_place(self, name, reference):
        """Each base of the oligo changed in turn, the two ends included."""
        seq, place = CDC[name]
        for i in range(len(seq)):
            got = align_primer_to_reference(_change(seq, i), reference)
            assert got is not None, (name, i + 1)
            assert got[:3] == place, (name, i + 1)
            assert got[3] == pytest.approx((len(seq) - 1) / len(seq))
            assert got[4] == 1

    @pytest.mark.parametrize("name", CDC)
    def test_three_changed_bases_keep_the_place(self, name, reference):
        seq, place = CDC[name]
        got = align_primer_to_reference(_change(seq, 0, len(seq) // 2, len(seq) - 1), reference)
        assert got[:3] == place
        assert got[4] == 1

    def test_strand_is_the_better_fit(self, reference):
        seq, place = CDC["N1-R"]
        assert align_primer_to_reference(_change(seq, 5), reference)[2] == "-"

    def test_too_many_changes_is_not_found(self, reference):
        """20 bases allow 4 differences at 80 %; 5 is one too many."""
        seq, place = CDC["N1-F"]
        assert align_primer_to_reference(_change(seq, 0, 4, 8, 12), reference)[:3] == place
        assert align_primer_to_reference(_change(seq, 0, 4, 8, 12, 16), reference) is None

    def test_deleted_base_is_not_found(self, reference):
        seq, _ = CDC["N1-P"]
        assert align_primer_to_reference(seq[:10] + seq[11:], reference) is None

    def test_two_equally_good_places_are_counted(self):
        ref = "TTTT" + "ACGTACGGAC" + "TTTTTTTT" + "ACGTACGGAC" + "TTTT"
        got = align_primer_to_reference("ACGTACGGAG", ref)  # last base differs
        assert got[:3] == (5, 14, "+")
        assert got[4] == 2

    def test_empty_or_too_long(self, reference):
        assert align_primer_to_reference("", reference) is None
        assert align_primer_to_reference("ACGT" * 10, "ACGT") is None
