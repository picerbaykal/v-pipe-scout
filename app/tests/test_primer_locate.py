"""Tests for how the Primer & Probe Checker places an oligo on the reference."""

from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from subpages.primer_probe_checker import (
    align_primer_to_reference,
    build_assay_block_html,
    describe_assay,
    assay_mutations,
    group_assays,
    latest_month_with_data,
    assign_roles,
    describe_upload,
    build_primer_heatmap_data,
    oligo_letter_matches,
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

    def test_five_oligos_differ_once_the_y_counts_as_c_or_t(self, artic, reference):
        """SARS-CoV-2_400_84_RIGHT_2 has Y where the reference has C: no difference."""
        differing = []
        for name, seq in artic:
            start, end, strand = extract_positions_from_header(name, seq, reference)
            letters = get_primer_letters(seq, start, strand)
            if any(not oligo_letter_matches(base, reference[pos - 1]) for pos, base in letters.items()):
                differing.append(name.split("::")[0])
        assert len(differing) == 5
        assert "SARS-CoV-2_400_84_RIGHT_2" not in differing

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

    def test_any_reference_name_in_the_header(self, reference):
        seq = reference[47:78]
        for header in ("x::MN908947.3:47-78", "x:47-78", "x::chr1:47-78(+)"):
            assert extract_positions_from_header(header, seq, reference) == (48, 78, "+"), header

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


class TestDegenerateBases:
    @pytest.mark.parametrize("letter,yes,no", [
        ("A", "A", "CGT"), ("Y", "CT", "AG"), ("R", "AG", "CT"),
        ("S", "CG", "AT"), ("W", "AT", "CG"), ("K", "GT", "AC"), ("M", "AC", "GT"),
        ("B", "CGT", "A"), ("D", "AGT", "C"), ("H", "ACT", "G"), ("V", "ACG", "T"),
        ("N", "ACGT", ""),
    ])
    def test_letter_stands_for(self, letter, yes, no):
        assert all(oligo_letter_matches(letter, b) for b in yes)
        assert not any(oligo_letter_matches(letter, b) for b in no)

    def test_a_deletion_matches_no_letter(self):
        assert not oligo_letter_matches("N", "-")
        assert not oligo_letter_matches("A", "-")

    def test_oligo_with_y_is_placed_at_full_identity(self, reference):
        seq, place = CDC["N2-F"]                    # TTACAAACATTGGCCGCAAA
        with_y = "Y" + seq[1:]                      # first base T -> Y (C or T)
        got = align_primer_to_reference(with_y, reference)
        assert got[:3] == place
        assert got[3] == 1.0
        assert got[4] == 1

    def test_y_on_a_reverse_primer(self, reference):
        """The oligo is written 5'->3'; on the genome's strand its Y reads as R."""
        seq, place = CDC["N1-R"]                    # TCTGGTTACTGCCAGTTGAATCTG
        with_y = seq[0] + "Y" + seq[2:]             # second base C -> Y (C or T)
        got = align_primer_to_reference(with_y, reference)
        assert got[:3] == place
        assert got[3] == 1.0
        assert get_primer_letters(with_y, place[0], "-")[place[1] - 1] == "R"

    @staticmethod
    def _cell(oligo_letter, share_t):
        """One oligo base at position 100 (reference C), one month, C100T at share_t."""
        time_series = {"C100T": {"2026-07": {
            "proportion": share_t, "coverage": 2000, "count": int(2000 * share_t)}}}
        results = [{"Name": "X-F", "Start": 100, "End": 100, "Strand": "+",
                    "PrimerLetters": {100: oligo_letter}}]
        return build_primer_heatmap_data(time_series, results, {}, threshold=0.5)["X-F"]["months"]["2026-07"]

    def test_plain_c_is_a_mismatch_when_t_circulates(self):
        cell = self._cell("C", 0.9)
        assert cell["status"] == "mismatch"
        assert cell["proportion"] == pytest.approx(0.9)

    def test_y_matches_when_t_circulates(self):
        assert self._cell("Y", 0.9)["status"] == "match"

    def test_y_matches_when_c_circulates(self):
        assert self._cell("Y", 0.1)["status"] == "match"

    def test_r_is_a_mismatch_and_none_of_the_virus_matches_it(self):
        cell = self._cell("R", 0.9)                 # R = A or G; the virus has C and T
        assert cell["status"] == "mismatch"
        assert cell["proportion"] == pytest.approx(1.0)


def _placed(name, place):
    return {"Name": name, "Start": place[0], "End": place[1], "Strand": place[2]}


class TestRoles:
    def test_cdc_by_position(self):
        roles = assign_roles([_placed(n, place) for n, (_, place) in CDC.items()])
        assert roles == {"N1-F": "forward", "N1-P": "probe", "N1-R": "reverse",
                         "N2-F": "forward", "N2-P": "probe", "N2-R": "reverse"}

    def test_names_do_not_matter(self):
        """The same six pieces under names the name rule cannot read."""
        other = {"N1-F": "a", "N1-P": "b", "N1-R": "c", "N2-F": "d", "N2-P": "e", "N2-R": "f"}
        roles = assign_roles([_placed(other[n], place) for n, (_, place) in CDC.items()])
        assert roles == {"a": "forward", "b": "probe", "c": "reverse",
                         "d": "forward", "e": "probe", "f": "reverse"}

    def test_artic_has_no_probes(self, artic, reference):
        results = []
        for name, seq in artic:
            place = extract_positions_from_header(name, seq, reference)
            results.append(_placed(name.split("::")[0], place))
        roles = assign_roles(results)
        counts = {role: list(roles.values()).count(role) for role in ("forward", "probe", "reverse")}
        assert counts == {"forward": 97, "probe": 0, "reverse": 100}

    def test_probe_alone_is_recognised_by_its_name(self):
        """With no primers around it, position says nothing; the name rule decides."""
        assert assign_roles([_placed("N1-P", CDC["N1-P"][1])]) == {"N1-P": "probe"}

    def test_pieces_not_placed_get_no_role(self):
        results = [_placed("N1-F", CDC["N1-F"][1]),
                   {"Name": "lost", "Start": None, "End": None, "Strand": None}]
        assert assign_roles(results) == {"N1-F": "forward"}

    def test_two_primers_far_apart_do_not_make_a_probe(self):
        """N1-F and N2-R are 944 bases apart: N1-P between them is no probe by position."""
        results = [_placed("x1", CDC["N1-F"][1]), _placed("x2", CDC["N1-P"][1]),
                   _placed("x3", CDC["N2-R"][1])]
        assert assign_roles(results)["x2"] == "forward"


class TestDescribeUpload:
    def test_dpcr(self):
        roles = assign_roles([_placed(n, place) for n, (_, place) in CDC.items()])
        assert describe_upload(roles) == (
            "dpcr",
            "6 pieces placed: 2 forward primers, 2 probes, 2 reverse primers · read as dPCR assays",
        )

    def test_primer_set(self):
        roles = {"a": "forward", "b": "reverse", "c": "reverse"}
        assert describe_upload(roles) == (
            "primer_set",
            "3 pieces placed: 1 forward primer, 2 reverse primers, no probes · read as a sequencing primer set",
        )


def _piece(name, seq=None, place=None):
    """A placed piece as the page holds it, with its expected letters."""
    seq = seq or CDC[name][0]
    place = place or CDC[name][1]
    piece = _placed(name, place)
    piece["PrimerLetters"] = get_primer_letters(seq, place[0], place[2])
    return piece


def _cdc_pieces():
    return [_piece(name) for name in CDC]


def _series(**shares):
    """{mutation: {"2026-11": cell}} with 40,000 reads unless (share, reads) is given."""
    out = {}
    for mutation, value in shares.items():
        share, reads = value if isinstance(value, tuple) else (value, 40000)
        out[mutation] = {"2026-11": {"proportion": share, "coverage": reads, "count": int(share * reads)}}
    return out


class TestGroupAssays:
    def test_cdc_gives_two_assays(self):
        pieces = _cdc_pieces()
        assays = group_assays(pieces, assign_roles(pieces))
        assert [(a["name"], a["start"], a["end"]) for a in assays] == [
            ("N1", 28287, 28358), ("N2", 29164, 29230)]
        assert [p["Name"] for p in assays[0]["pieces"]] == ["N1-F", "N1-P", "N1-R"]

    def test_artic_gives_none(self, artic, reference):
        pieces = []
        for name, seq in artic:
            pieces.append(_placed(name.split("::")[0], extract_positions_from_header(name, seq, reference)))
        assert group_assays(pieces, assign_roles(pieces)) == []

    def test_a_pair_without_a_probe_is_not_an_assay(self):
        pieces = [_piece("N1-F"), _piece("N1-R")]
        assert group_assays(pieces, assign_roles(pieces)) == []


class TestLatestMonth:
    def test_latest_month_with_enough_reads(self):
        series = {"C28311T": {
            "2026-10": {"proportion": 1.0, "coverage": 5000, "count": 5000},
            "2026-11": {"proportion": 1.0, "coverage": 4000, "count": 4000},
            "2026-12": {"proportion": 0.0, "coverage": 0, "count": 0}}}
        assert latest_month_with_data(series, 1000) == "2026-11"

    def test_none_when_no_month_has_enough(self):
        assert latest_month_with_data(_series(C28311T=(1.0, 200)), 1000) is None


class TestAssayMutations:
    @staticmethod
    def _facts(series, pieces=None):
        pieces = pieces or _cdc_pieces()
        roles = assign_roles(pieces)
        n1 = group_assays(pieces, roles)[0]
        return {f["mutation"]: f for f in assay_mutations(
            n1, roles, series, "2026-11", flag_threshold=0.5, watch_threshold=0.2,
            three_prime_n=5, min_coverage=1000)}

    def test_where_each_mutation_sits(self):
        facts = self._facts(_series(C28311T=1.0, T28297C=0.64))
        probe, primer = facts["C28311T"], facts["T28297C"]
        assert (probe["piece"], probe["role"], probe["base"], probe["length"]) == ("N1-P", "probe", 3, 24)
        assert (primer["piece"], primer["role"], primer["base"], primer["length"]) == ("N1-F", "forward", 11, 20)
        assert list(facts) == ["T28297C", "C28311T"]

    def test_colours(self):
        facts = self._facts(_series(
            C28311T=1.0,            # probe, above the flag threshold
            T28297C=0.64,           # forward primer, middle, above the flag threshold
            A28303G=0.60,           # forward primer, 3' zone, above the flag threshold
            C28290T=0.30,           # forward primer, between watch and flag
            C28291T=0.12,           # under the watch threshold
            T28340C=(0.90, 640),    # fewer reads than the minimum
        ))
        assert {m: f["colour"] for m, f in facts.items()} == {
            "C28311T": "red", "T28297C": "blue", "A28303G": "red",
            "C28290T": "blue", "C28291T": "grey", "T28340C": "hollow"}
        assert facts["A28303G"]["in_3prime_zone"] and not facts["T28297C"]["in_3prime_zone"]

    def test_the_3prime_zone_of_a_reverse_primer_is_at_its_low_positions(self):
        facts = self._facts(_series(A28336G=0.9, G28357A=0.9))
        assert facts["A28336G"]["in_3prime_zone"] and facts["A28336G"]["colour"] == "red"
        assert not facts["G28357A"]["in_3prime_zone"] and facts["G28357A"]["colour"] == "blue"
        assert (facts["A28336G"]["base"], facts["A28336G"]["length"]) == (23, 24)

    def test_mutation_outside_the_assay_is_left_out(self):
        assert self._facts(_series(T29164C=0.5)) == {}

    def test_degenerate_piece_letter_matches_both(self):
        seq = CDC["N1-P"][0]
        with_y = seq[:2] + "Y" + seq[3:]            # base 3: C -> Y (C or T)
        pieces = [_piece("N1-F"), _piece("N1-P", seq=with_y), _piece("N1-R")]
        fact = self._facts(_series(C28311T=1.0), pieces)["C28311T"]
        assert fact["matched"] and fact["differ"] == 0.0 and fact["colour"] == "grey"

    def test_updated_probe_carrying_the_mutation(self):
        seq = CDC["N1-P"][0]
        updated = seq[:2] + "T" + seq[3:]           # the probe now has T at 28311
        pieces = [_piece("N1-F"), _piece("N1-P", seq=updated), _piece("N1-R")]
        at_100 = self._facts(_series(C28311T=1.0), pieces)["C28311T"]
        at_30 = self._facts(_series(C28311T=0.3), pieces)["C28311T"]
        assert at_100["matched"] and at_100["differ"] == 0.0 and at_100["colour"] == "grey"
        assert at_30["differ"] == pytest.approx(0.7) and at_30["colour"] == "red"


class TestAssayBlock:
    @staticmethod
    def _n1(series):
        pieces = _cdc_pieces()
        roles = assign_roles(pieces)
        assay = group_assays(pieces, roles)[0]
        facts = assay_mutations(assay, roles, series, "2026-11", 0.5, 0.2, 5, 1000)
        return assay, facts, roles

    def test_heading_says_what_differs_per_piece(self):
        assay, facts, roles = self._n1(_series(C28311T=1.0, T28297C=0.64))
        assert describe_assay(assay, facts, roles, 0.5) == (
            "red", "forward primer: 1 base differs · probe: 1 base differs · reverse primer: none")

    def test_heading_gives_the_share_for_one_mutation_under_the_flag_setting(self):
        assay, facts, roles = self._n1(_series(T28297C=0.12))
        assert describe_assay(assay, facts, roles, 0.5) == (
            "grey", "forward primer: 1 base differs in 12% of reads · probe: none · reverse primer: none")

    def test_heading_does_not_count_a_month_with_too_few_reads(self):
        assay, facts, roles = self._n1(_series(C28311T=(1.0, 640)))
        assert describe_assay(assay, facts, roles, 0.5) == (
            None, "forward primer: none · probe: none · reverse primer: none")

    def test_block_holds_the_pieces_the_mutations_and_the_month(self, reference):
        assay, facts, roles = self._n1(_series(C28311T=1.0, T28297C=0.64))
        html, height = build_assay_block_html(assay, facts, roles, reference, "2026-11", 5, 0.5)
        for text in ("N1-F", "N1-P", "N1-R", "C28311T", "T28297C", "November 2026",
                     "28,287–28,358 · 72 bases", "3 of 24", "11 of 20"):
            assert text in html, text
        assert height == 256 + 44 + 34 * 2

    def test_block_without_mutations(self, reference):
        assay, facts, roles = self._n1({})
        html, height = build_assay_block_html(assay, facts, roles, reference, "2026-11", 5, 0.5)
        assert "No listed mutation on this assay." in html
        assert height == 256 + 30
