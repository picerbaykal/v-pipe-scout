"""Tests for how the Primer & Probe Checker places an oligo on the reference."""

from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from subpages.primer_probe_checker import (
    align_primer_to_reference,
    assay_history,
    build_assay_block_html,
    build_assay_table_html,
    describe_assay,
    format_share,
    merge_by_position,
    months_with_reads_until_last,
    pin_colour,
    pin_label_places,
    pins_to_compare,
    read_clauses,
    together_from_counts,
    top_combinations,
    wasap_cooccurrence_url,
    wasap_mutations_url,
    sampling_date_range,
    assay_block_legend_html,
    clade_first_lineages,
    build_lineage_tree_html,
    clade_rank,
    clade_year,
    clades_newer_than_tracked,
    clinical_family_text,
    clinical_caption,
    clinical_for_assay,
    clinical_time_series,
    dashboard_dates,
    combination_queries,
    lineage_differences,
    lineage_rows,
    reads_with_pattern,
    assay_mutations,
    group_assays,
    latest_month_with_data,
    month_option_label,
    month_date_range,
    months_with_enough_reads,
    mutations_on_pieces,
    mutations_reaching,
    pooled_shares,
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


class TestLookupOnceFilterOnThePage:
    ENTRIES = [
        {"mutationFrom": "C", "position": 28311, "mutationTo": "T", "proportion": 0.99},
        {"mutationFrom": "A", "position": 28299, "mutationTo": "G", "proportion": 0.012},
        {"mutationFrom": "T", "position": 29164, "mutationTo": "C", "count": 30, "coverage": 1000},
        {"mutationFrom": "G", "position": 29229, "mutationTo": "C"},
        {"mutationFrom": "A", "position": 100, "mutationTo": "G", "proportion": 0.5},
    ]
    POSITIONS = {28299, 28311, 29164, 29229}

    def test_pooled_shares_of_the_mutations_on_the_pieces(self):
        shares = pooled_shares(self.ENTRIES, self.POSITIONS)
        assert shares == {"C28311T": 0.99, "A28299G": 0.012, "T29164C": 0.03, "G29229C": 1.0}

    def test_a_higher_setting_keeps_fewer_of_the_same_list(self):
        shares = pooled_shares(self.ENTRIES, self.POSITIONS)
        assert mutations_reaching(shares, 0.01) == ["A28299G", "C28311T", "G29229C", "T29164C"]
        assert mutations_reaching(shares, 0.02) == ["C28311T", "G29229C", "T29164C"]
        assert mutations_reaching(shares, 0.05) == ["C28311T", "G29229C"]
        assert mutations_reaching({}, 0.01) == []


class TestLegendWithNumbers:
    def test_the_defaults_are_written_out(self):
        html = assay_block_legend_html(0.01, 0.50, 5, 1000)
        for text in ("more than 50% of reads differ at that base", "1% to 50%",
                     "fewer than 1,000 reads", "underline = the last 5 bases at a primer",
                     "a dot = under 1%"):
            assert text in html, text
        assert "probe" not in html and "blue" not in html.lower()

    def test_the_legend_follows_the_settings(self):
        html = assay_block_legend_html(0.05, 0.30, 5, 500)
        for text in ("more than 30% of reads differ at that base", "5% to 30%", "fewer than 500 reads"):
            assert text in html, text

    def test_no_grey_line_when_every_pin_is_red(self):
        html = assay_block_legend_html(0.10, 0.05, 5, 1000)
        assert "10% to" not in html


class TestMonthPicker:
    def test_months_with_enough_reads_oldest_first(self):
        series = {"C28311T": {
            "2026-11": {"proportion": 1.0, "coverage": 4000, "count": 4000},
            "2026-09": {"proportion": 1.0, "coverage": 800, "count": 800},
            "2026-10": {"proportion": 1.0, "coverage": 5000, "count": 5000},
            "2026-12": {"proportion": 0.0, "coverage": 0, "count": 0}}}
        assert months_with_enough_reads(series, 1000) == ["2026-10", "2026-11"]
        assert months_with_enough_reads(series, 500) == ["2026-09", "2026-10", "2026-11"]
        assert months_with_enough_reads({}, 1000) == []

    def test_a_whole_month_is_named_alone(self):
        from datetime import date
        assert month_option_label("2026-10") == "Oct 2026"
        assert month_option_label("2026-10", date(2026, 3, 20), date(2026, 11, 15)) == "Oct 2026"
        assert month_option_label("2026-11", None, date(2026, 11, 30)) == "Nov 2026"

    def test_a_month_the_data_ends_in(self):
        from datetime import date
        assert month_option_label("2026-11", date(2026, 3, 20), date(2026, 11, 15)) == "Nov 2026, to 15 Nov"

    def test_a_month_the_data_begins_in(self):
        from datetime import date
        assert month_option_label("2026-03", date(2026, 3, 20), date(2026, 11, 15)) == "Mar 2026, from 20 Mar"
        assert month_option_label("2026-03", date(2026, 3, 1), None) == "Mar 2026"

    def test_data_begins_and_ends_in_the_same_month(self):
        from datetime import date
        assert month_option_label("2026-03", date(2026, 3, 20), date(2026, 3, 27)) == "Mar 2026, 20 to 27 Mar"


class TestAssayMutations:
    @staticmethod
    def _facts(series, pieces=None):
        pieces = pieces or _cdc_pieces()
        roles = assign_roles(pieces)
        n1 = group_assays(pieces, roles)[0]
        return {f["mutation"]: f for f in assay_mutations(
            n1, roles, series, "2026-11", flag_threshold=0.5,
            three_prime_n=5, min_coverage=1000)}

    def test_where_each_mutation_sits(self):
        facts = self._facts(_series(C28311T=1.0, T28297C=0.64))
        probe, primer = facts["C28311T"], facts["T28297C"]
        assert (probe["piece"], probe["role"], probe["base"], probe["length"]) == ("N1-P", "probe", 3, 24)
        assert (primer["piece"], primer["role"], primer["base"], primer["length"]) == ("N1-F", "forward", 11, 20)
        assert list(facts) == ["T28297C", "C28311T"]

    def test_colours(self):
        facts = self._facts(_series(
            C28311T=1.0,            # probe, more than half of the reads
            T28297C=0.64,           # forward primer, middle, more than half
            A28303G=0.60,           # forward primer, 3' zone, more than half
            C28290T=0.30,           # forward primer, under half
            C28291T=0.12,           # under half
            T28340C=(0.90, 640),    # fewer reads than the minimum
        ))
        # the colour follows the share alone: the piece and the 3' zone do not change it
        assert {m: f["colour"] for m, f in facts.items()} == {
            "C28311T": "red", "T28297C": "red", "A28303G": "red",
            "C28290T": "grey", "C28291T": "grey", "T28340C": "hollow"}
        assert facts["A28303G"]["in_3prime_zone"] and not facts["T28297C"]["in_3prime_zone"]

    def test_the_3prime_zone_of_a_reverse_primer_is_at_its_low_positions(self):
        facts = self._facts(_series(A28336G=0.9, G28357A=0.9))
        assert facts["A28336G"]["in_3prime_zone"] and facts["A28336G"]["colour"] == "red"
        assert not facts["G28357A"]["in_3prime_zone"] and facts["G28357A"]["colour"] == "red"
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


def _n1(series, pieces=None, month="2026-11"):
    """N1 with its per-mutation facts and its positions, at the default settings."""
    pieces = pieces or _cdc_pieces()
    roles = assign_roles(pieces)
    assay = group_assays(pieces, roles)[0]
    facts = assay_mutations(assay, roles, series, month, 0.5, 5, 1000)
    positions = merge_by_position(facts, 0.5, 1000)
    return assay, facts, positions, roles


def _n2(series):
    pieces = _cdc_pieces()
    roles = assign_roles(pieces)
    assay = group_assays(pieces, roles)[1]
    facts = assay_mutations(assay, roles, series, "2026-11", 0.5, 5, 1000)
    return assay, facts, merge_by_position(facts, 0.5, 1000), roles


class TestPinColour:
    def test_the_colour_follows_the_share_alone(self):
        assert pin_colour(0.9, 640, 0.5, 1000) == "hollow"
        assert pin_colour(0.9, 5000, 0.5, 1000) == "red"
        assert pin_colour(0.51, 5000, 0.5, 1000) == "red"
        assert pin_colour(0.5, 5000, 0.5, 1000) == "grey"      # "more than": exactly half is not red
        assert pin_colour(0.1, 5000, 0.5, 1000) == "grey"
        assert pin_colour(0.3, 5000, 0.2, 1000) == "red"       # the "Red above" setting moves the line


class TestFormatShare:
    @pytest.mark.parametrize("share,text", [
        (1.0, "100%"), (0.48, "48%"), (0.0996, "10%"), (0.03, "3.0%"),
        (0.024, "2.4%"), (0.001, "0.1%"), (0.0004, "<0.1%"), (0.0, "0%")])
    def test_one_decimal_under_ten_percent(self, share, text):
        assert format_share(share) == text


class TestMergeByPosition:
    def test_three_mutations_at_one_position_become_one_entry(self):
        """As in the data of November 2026: G29229C 2 %, G29229A 1 %, G29229T 1 %."""
        _, facts, positions, _ = _n2(_series(G29229C=0.02, G29229A=0.01, G29229T=0.01, T29164C=0.03))
        assert len(facts) == 4
        assert [p["position"] for p in positions] == [29164, 29229]
        merged = positions[1]
        assert merged["label"] == "G29229C/A/T"
        assert merged["mutations"] == ["G29229C", "G29229A", "G29229T"]
        assert merged["differ"] == pytest.approx(0.04)
        assert merged["share"] == pytest.approx(0.04)
        assert (merged["piece"], merged["base"], merged["length"]) == ("N2-R", 2, 18)
        assert merged["colour"] == "grey"

    def test_a_single_mutation_keeps_its_name(self):
        _, _, positions, _ = _n1(_series(C28311T=1.0))
        assert positions[0]["label"] == "C28311T"
        assert positions[0]["colour"] == "red"

    def test_shares_that_add_up_past_the_red_setting(self):
        """Two mutations at one base, 30 % each: 60 % of reads differ, which is red."""
        _, _, positions, _ = _n1(_series(T28297C=0.30, T28297A=0.30))
        assert positions[0]["differ"] == pytest.approx(0.60)
        assert positions[0]["colour"] == "red"

    def test_updated_piece_and_a_second_letter(self):
        """The probe carries T at 28311. T 90 %, G 4 %: the 6 % with C and the 4 % with G differ."""
        seq = CDC["N1-P"][0]
        updated = seq[:2] + "T" + seq[3:]
        pieces = [_piece("N1-F"), _piece("N1-P", seq=updated), _piece("N1-R")]
        _, _, positions, _ = _n1(_series(C28311T=0.90, C28311G=0.04), pieces)
        assert positions[0]["differ"] == pytest.approx(0.10)
        assert positions[0]["share"] == pytest.approx(0.94)


class TestNoReads:
    def test_updated_piece_in_a_month_without_reads_differs_by_nothing(self):
        """Seen on 17 Dec: December had no reads, and the updated probe got a column for it."""
        seq = CDC["N1-P"][0]
        updated = seq[:2] + "T" + seq[3:]
        pieces = [_piece("N1-F"), _piece("N1-P", seq=updated), _piece("N1-R")]
        _, facts, positions, _ = _n1(_series(C28311T=(0.0, 0)), pieces)
        assert facts[0]["differ"] == 0.0
        assert positions[0]["differ"] == 0.0


class TestAssayHistory:
    def test_months_newest_first(self):
        series = {"T28297C": {
            "2026-09": {"proportion": 0.91, "coverage": 5000, "count": 4550},
            "2026-10": {"proportion": 0.70, "coverage": 5000, "count": 3500},
            "2026-11": {"proportion": 0.48, "coverage": 5000, "count": 2400},
            "2026-12": {"proportion": 0.0, "coverage": 0, "count": 0}}}
        pieces = _cdc_pieces()
        roles = assign_roles(pieces)
        assay = group_assays(pieces, roles)[0]
        history = assay_history(assay, roles, series, list(series["T28297C"]), 0.5, 5, 1000)
        assert [month for month, _ in history] == ["2026-12", "2026-11", "2026-10", "2026-09"]
        assert [round(entries[28297]["differ"], 2) for _, entries in history] == [0.0, 0.48, 0.70, 0.91]
        assert history[0][1][28297]["reads"] == 0


def _lineage(parent, clade, *substitutions):
    return {"parent": parent, "nextstrainClade": clade, "nucSubstitutions": list(substitutions)}


# a small tree: an old tracked variant with a new clade under it, a tracked
# recombinant that founds a clade and has a newer clade and a tracked child under it
LINEAGES = {
    "KP.3": _lineage("JN.1.11.1", "24C", "C28311T"),
    "KP.3.1": _lineage("KP.3", "24C", "C28311T"),
    "PE.1": _lineage("KP.3.1", "25D", "C28311T"),
    "PE.1.1": _lineage("PE.1", "25D", "C28311T"),
    "XFG": _lineage("", "25C", "C28311T", "T28297C"),
    "XFG.1": _lineage("XFG", "25C", "C28311T", "T28297C"),
    "XFG.1.1": _lineage("XFG.1", "26A", "C28311T", "T28297C"),
    "XFG.1.1.1": _lineage("XFG.1.1", "26A", "C28311T"),
    "XFG.6": _lineage("XFG", "25C", "C28311T", "T28297C"),
    "ST.1": _lineage("XFG.6", "25C", "C28311T", "T28297C"),
    "XEC": _lineage("", "24F", "C28311T", "C28291A"),
    "XYZ": _lineage("", "recombinant"),
}
TRACKED = ["XFG", "KP.3", "XEC", "ST.1"]


class TestLineageRows:
    def test_the_year_and_the_order_of_clade_names(self):
        assert clade_year("25C") == 25 and clade_year("26A") == 26
        assert clade_year("recombinant") is None and clade_year("") is None and clade_year(None) is None
        assert clade_rank("26A") > clade_rank("25I") > clade_rank("25C") > clade_rank("recombinant")

    def test_the_very_new_clades_are_those_named_after_every_tracked_one(self):
        # the tracked variants reach 25C (XFG, ST.1); PE.1's 25D and XFG.1.1's 26A are newer
        assert clades_newer_than_tracked(LINEAGES, TRACKED) == {"25D", "26A"}
        assert clades_newer_than_tracked(LINEAGES, TRACKED + ["PE.1"]) == {"26A"}
        assert clades_newer_than_tracked(LINEAGES, []) == {"24C", "24F", "25C", "25D", "26A"}

    def test_the_first_lineage_of_each_given_clade(self):
        assert clade_first_lineages(LINEAGES, {"25C", "25D", "26A"}) == {
            "25C": ["XFG"], "25D": ["PE.1"], "26A": ["XFG.1.1"]}

    def test_rows_are_the_tracked_variants_and_the_new_clades(self):
        rows = lineage_rows(LINEAGES, TRACKED, {"25D", "26A"})
        assert [(r["name"], r["depth"], r["last"]) for r in rows] == [
            ("XFG", 0, False), ("XFG.1.1", 1, False), ("ST.1", 1, True),
            ("KP.3", 0, False), ("PE.1", 1, True), ("XEC", 0, False)]
        assert [r["name"] for r in rows if r["new"]] == ["XFG.1.1", "PE.1"]

    def test_a_tracked_name_missing_from_the_file_still_gets_a_row(self):
        rows = lineage_rows(LINEAGES, TRACKED + ["ZZ.9"], {"26A"})
        assert rows[-1]["name"] == "ZZ.9" and rows[-1]["in_file"] is False


class TestLineageAgainstAssay:
    """N1's three pinned positions: the forward primer has C and T, the probe C."""
    PINS = [{"position": 28291, "mutations": ["C28291A"], "label": "C28291A", "differ": 0.028},
            {"position": 28297, "mutations": ["T28297C"], "label": "T28297C", "differ": 0.48},
            {"position": 28311, "mutations": ["C28311T"], "label": "C28311T", "differ": 1.0}]
    LETTERS = {28291: "C", 28297: "T", 28311: "C"}

    def test_where_a_lineage_differs_from_the_assay(self):
        assert lineage_differences(["C28311T", "T28297C", "A100G"], self.PINS, self.LETTERS) == [
            (28297, "T28297C"), (28311, "C28311T")]
        assert lineage_differences(["C28311T"], self.PINS, self.LETTERS) == [(28311, "C28311T")]
        assert lineage_differences([], self.PINS, self.LETTERS) == []

    def test_an_updated_piece_fits_the_lineage_that_has_the_mutation(self):
        letters = dict(self.LETTERS)
        letters[28311] = "T"                      # a probe redesigned for C28311T
        assert lineage_differences(["C28311T"], self.PINS, letters) == []
        assert lineage_differences([], self.PINS, letters) == [(28311, "C at 28,311")]

    def test_a_degenerate_base_fits_both_letters(self):
        letters = dict(self.LETTERS)
        letters[28297] = "Y"
        assert lineage_differences(["T28297C"], self.PINS, letters) == []

    TOGETHER = {"positions": [28291, 28297, 28311], "covering": 1000, "left_out": [],
                "reads_by": {frozenset({28297, 28311}): 480, frozenset({28311}): 490,
                             frozenset({28291, 28311}): 28, frozenset(): 2},
                "rows": [], "others": (0, 0.0)}

    def test_the_reads_that_show_a_lineage_s_pattern(self):
        assert reads_with_pattern({28297, 28311}, self.PINS, self.TOGETHER) == "48% of reads"
        assert reads_with_pattern({28311}, self.PINS, self.TOGETHER) == "49% of reads"
        assert reads_with_pattern({28291, 28297}, self.PINS, self.TOGETHER) == "0% of reads"
        assert reads_with_pattern(set(), self.PINS, self.TOGETHER) == ""

    def test_positions_that_cannot_be_compared_are_given_one_by_one(self):
        note = {"note": "4 reads cover all the pinned positions"}
        assert reads_with_pattern({28297}, self.PINS, note) == "48% of reads"
        assert reads_with_pattern({28291, 28297}, self.PINS, note) == (
            "C28291A 2.8% · T28297C 48% of reads, each counted alone")

    def test_how_common_a_lineage_is_among_clinical_sequences(self):
        counts = [("TA.1", 70), ("ST.1", 41), ("XEC.4", 9), (None, 5), ("PE.1", 155)]
        assert clinical_family_text(["XFG", "TA.1", "ST.1", "TK.1"], counts) == "40% · 111 of 280 sequences"
        assert clinical_family_text(["BA.3.2"], counts) == "0% · 0 of 280 sequences"
        assert clinical_family_text(["XFG"], []) == "no sequences"


class TestLineageTree:
    ROWS = [
        {"name": "XFG", "clade": "25C", "new": False, "depth": 0, "last": False, "in_file": True,
         "cells": [{"differences": [(28297, "T28297C"), (28311, "C28311T")],
                    "mutations": "T28297C, C28311T", "reads": "48% of reads"},
                   {"differences": [], "mutations": "", "reads": ""}],
         "clinical": "40% · 111 of 280 sequences"},
        {"name": "XFG.1.1", "clade": "26A", "new": True, "depth": 1, "last": True, "in_file": True,
         "cells": [{"differences": [(28297, "T28297C"), (28311, "C28311T")],
                    "mutations": "T28297C, C28311T", "reads": "48% of reads"},
                   {"differences": [], "mutations": "", "reads": ""}],
         "clinical": "2.1% · 6 of 280 sequences"},
        {"name": "ZZ.9", "clade": None, "new": False, "depth": 0, "last": False, "in_file": False,
         "clinical": None},
    ]

    def test_the_tree_holds_the_lineages_the_numbers_and_the_reads(self):
        html, height = build_lineage_tree_html(self.ROWS, ["N1", "N2"], "2026-11")
        for text in ("XFG.1.1", "26A", "T28297C, C28311T", "48% of reads", "└",
                     "N1 · bases that differ", "N2 · bases that differ",
                     "pinned positions and reads of November 2026", "not in the lineage file"):
            assert text in html, text
        assert "tracked" not in html.lower()
        assert "Clinical" not in html and "111 of 280" not in html
        assert height == 120 + 34 * 3

    def test_a_clinical_column_only_when_it_is_asked_for(self):
        html, _ = build_lineage_tree_html(self.ROWS, ["N1", "N2"], "2026-11",
                                          "Clinical sequences · Europe · November 2026")
        assert "Clinical sequences · Europe · November 2026" in html
        assert "40% · 111 of 280 sequences" in html


class TestAssayBlock:
    def test_heading_says_what_differs_per_piece(self):
        assay, _, positions, roles = _n1(_series(C28311T=1.0, T28297C=0.64))
        assert describe_assay(assay, positions, roles) == (
            "red", "forward primer: 1 base differs in 64% of reads · "
                   "probe: 1 base differs in 100% of reads · reverse primer: none")

    def test_heading_gives_the_highest_share_for_several_bases(self):
        """The case of 17 Dec: pins at 2.8 % and 48 % read '2 bases differ', with no share."""
        assay, _, positions, roles = _n1(_series(C28311T=1.0, T28297C=0.48, C28291A=0.028))
        assert describe_assay(assay, positions, roles) == (
            "red", "forward primer: 2 bases differ, in up to 48% of reads · "
                   "probe: 1 base differs in 100% of reads · reverse primer: none")

    def test_heading_gives_the_share_for_one_base_under_the_flag_setting(self):
        assay, _, positions, roles = _n1(_series(T28297C=0.12))
        assert describe_assay(assay, positions, roles) == (
            "grey", "forward primer: 1 base differs in 12% of reads · probe: none · reverse primer: none")

    def test_heading_counts_positions_not_mutations(self):
        """The case that read '5 bases differ' on 16 Dec."""
        assay, _, positions, roles = _n2(_series(
            T29164C=0.03, G29229C=0.02, G29229A=0.01, G29229T=0.01, C29215T=0.002, A29221G=0.001))
        pins = [p for p in positions if p["differ"] >= 0.01]
        assert describe_assay(assay, pins, roles) == (
            "grey",
            "forward primer: 1 base differs in 3.0% of reads · probe: none · "
            "reverse primer: 1 base differs in 4.0% of reads")

    def test_heading_does_not_count_a_month_with_too_few_reads(self):
        assay, _, positions, roles = _n1(_series(C28311T=(1.0, 640)))
        assert describe_assay(assay, positions, roles) == (
            None, "forward primer: none · probe: none · reverse primer: none")

    @staticmethod
    def _block(series, reference, n2=False):
        assay, facts, positions, roles = (_n2 if n2 else _n1)(series)
        history = assay_history(assay, roles, series, ["2026-11"], 0.5, 5, 1000)
        return build_assay_block_html(assay, positions, history, roles, reference,
                                      "2026-11", 5, 0.01)

    @staticmethod
    def _table(series, n2=False):
        _, facts, positions, _ = (_n2 if n2 else _n1)(series)
        return build_assay_table_html(positions, facts, "2026-11", 0.01)

    def test_block_holds_the_pieces_the_pins_and_the_month_rows(self, reference):
        html, height = self._block(_series(C28311T=1.0, T28297C=0.64), reference)
        for text in ("N1-F", "N1-P", "N1-R", "C28311T · 100%", "T28297C · 64%",
                     "Nov 2026", "28,287–28,358 · 72 bases"):
            assert text in html, text
        assert height == 296 + 20 * 1

    def test_the_picture_holds_no_table(self, reference):
        html, _ = self._block(_series(C28311T=1.0, T28297C=0.64), reference)
        assert "<table" not in html and "3 of 24" not in html

    def test_the_table_lists_the_mutations_behind_the_pins(self):
        html, height = self._table(_series(C28311T=1.0, T28297C=0.64))
        for text in ("C28311T", "T28297C", "N1-P · probe", "N1-F · forward primer",
                     "3 of 24", "11 of 20", "Share, November 2026", "100%", "64%"):
            assert text in html, text
        assert height == 40 + 34 * 2 + 10

    def test_no_pin_under_the_detect_setting_but_named_below(self, reference):
        series = _series(
            T29164C=0.03, G29229C=0.02, G29229A=0.01, G29229T=0.01, C29215T=0.002, A29221G=0.001)
        html, _ = self._block(series, reference, n2=True)
        assert "G29229C/A/T · 4.0%" in html
        assert "C29215T ·" not in html and "A29221G ·" not in html
        table, _ = self._table(series, n2=True)
        assert "Under 1.0% in November 2026, no pin: C29215T, A29221G" in table

    def test_a_mutation_the_piece_carries_gets_no_pin(self, reference):
        seq = CDC["N1-P"][0]
        updated = seq[:2] + "T" + seq[3:]
        pieces = [_piece("N1-F"), _piece("N1-P", seq=updated), _piece("N1-R")]
        series = _series(C28311T=1.0)
        assay, facts, positions, roles = _n1(series, pieces)
        history = assay_history(assay, roles, series, ["2026-11"], 0.5, 5, 1000)
        html, _ = build_assay_block_html(assay, positions, history, roles, reference,
                                         "2026-11", 5, 0.01)
        assert "C28311T · 100%" not in html
        table, _ = build_assay_table_html(positions, facts, "2026-11", 0.01)
        assert "Carried by the piece itself, no pin: C28311T (100%)" in table

    def test_a_month_without_reads_is_a_grey_row(self, reference):
        series = {"C28311T": {
            "2026-11": {"proportion": 1.0, "coverage": 5000, "count": 5000},
            "2026-12": {"proportion": 0.0, "coverage": 0, "count": 0}}}
        assay, facts, positions, roles = _n1(series)
        history = assay_history(assay, roles, series, ["2026-11", "2026-12"], 0.5, 5, 1000)
        html, _ = build_assay_block_html(assay, positions, history, roles, reference,
                                         "2026-11", 5, 0.01)
        assert "no reads" in html and "Dec 2026" in html

    def test_each_piece_label_gives_its_gc_content(self, reference):
        html, _ = self._block({}, reference)
        # N1-F GACCCCAAAATCAGCGAAAT: 9 of 20 letters are G or C
        assert "28,287–28,306 · 5′ → 3′ · GC 45%" in html

    def test_block_without_mutations(self, reference):
        html, height = self._block({}, reference)
        assert "forward primer: none · probe: none · reverse primer: none" in html
        assert height == 296 + 20 * 1
        table, table_height = self._table({})
        assert "No position where 1.0% of the reads differ from a piece in November 2026." in table
        assert table_height == 30 + 10


class TestSeenTogether:
    """The numbers are those measured on the data server for N1, October 2026."""

    def test_how_one_base_is_asked(self):
        assert read_clauses(28297, "T") == ("28297T", "!28297T & !28297N")
        assert read_clauses(100, "Y") == ("(100C | 100T)", "!100C & !100T & !100N")

    def test_one_question_per_combination_and_one_for_the_cover(self):
        cover, combinations = combination_queries([(28297, "T"), (28311, "C")])
        assert cover == "!28297N & !28311N"
        assert combinations == {
            frozenset(): "28297T & 28311C",
            frozenset({28311}): "28297T & !28311C & !28311N",
            frozenset({28297}): "!28297T & !28297N & 28311C",
            frozenset({28297, 28311}): "!28297T & !28297N & !28311C & !28311N",
        }
        assert len(combination_queries([(1, "A"), (2, "C"), (3, "G")])[1]) == 8

    def test_the_combinations_with_the_most_reads(self):
        reads = {frozenset({28297, 28311}): 2213233, frozenset({28311}): 713867,
                 frozenset({28297}): 5000, frozenset(): 2564}
        found = top_combinations(reads, 2934664)
        assert [(sorted(r["differ_at"]), r["reads"]) for r in found["rows"]] == [
            ([28297, 28311], 2213233), ([28311], 713867), ([28297], 5000)]
        assert found["rows"][0]["share"] == pytest.approx(0.7542, abs=1e-4)
        assert found["others"][0] == 1 and found["others"][1] == pytest.approx(2564 / 2934664)

    def test_a_combination_without_reads_is_never_listed(self):
        found = top_combinations({frozenset({1}): 90, frozenset({2}): 0, frozenset(): 10}, 100)
        assert [sorted(r["differ_at"]) for r in found["rows"]] == [[1], []]
        assert found["others"] == (0, 0.0)

    def test_at_most_four_pins_are_compared_the_highest_first(self):
        pins = [{"position": p, "differ": d, "colour": c, "label": f"X{p}Y"} for p, d, c in (
            (10, 0.02, "grey"), (20, 0.90, "red"), (30, 0.30, "grey"),
            (40, 0.05, "grey"), (50, 0.60, "red"), (60, 0.99, "hollow"))]
        compared, left_out = pins_to_compare(pins)
        assert [p["position"] for p in compared] == [20, 30, 40, 50]
        assert [p["position"] for p in left_out] == [10]       # the hollow pin is in neither list

    PINS = [{"position": 29164, "label": "T29164C"}, {"position": 29229, "label": "G29229A/T"}]
    COMBINATIONS = combination_queries([(29164, "T"), (29229, "G")])[1]

    def test_no_share_on_a_handful_of_reads(self):
        """The case of 18 Dec: N2 read '100%' on the 4 reads that cover both positions."""
        got = together_from_counts(self.PINS, [], self.COMBINATIONS, [4, 4, 0, 0, 0], 1000)
        assert got == {"note": "4 reads cover all the pinned positions, fewer than the minimum "
                               "of 1,000, so they cannot be compared"}

    def test_no_read_or_no_answer(self):
        assert together_from_counts(self.PINS, [], self.COMBINATIONS, [0, 0, 0, 0, 0], 1000) == {
            "note": "no read covers all the pinned positions, so they cannot be compared"}
        assert together_from_counts(self.PINS, [], self.COMBINATIONS, None, 1000) == {
            "note": "the data server could not be asked"}

    def test_enough_reads_give_the_rows(self):
        got = together_from_counts(self.PINS, [{"label": "C29215T"}], self.COMBINATIONS,
                                   [5000, 4700, 150, 140, 10], 1000)
        assert got["positions"] == [29164, 29229] and got["covering"] == 5000
        assert got["left_out"] == ["C29215T"]
        assert [sorted(r["differ_at"]) for r in got["rows"]] == [[], [29229], [29164]]
        assert got["others"] == (1, pytest.approx(0.002))
        # the reads of every combination are kept, for the summary tree
        assert got["reads_by"][frozenset({29164, 29229})] == 10 and len(got["reads_by"]) == 4

    def test_the_days_of_a_month(self):
        from datetime import date
        assert month_date_range("2026-10") == ("2026-10-01", "2026-10-31")
        assert month_date_range("2026-11", date(2026, 11, 28)) == ("2026-11-01", "2026-11-28")
        assert month_date_range("2026-10", date(2026, 11, 28)) == ("2026-10-01", "2026-10-31")

    TOGETHER = {
        "positions": [28291, 28297, 28311], "covering": 2934664, "left_out": [],
        "rows": [{"differ_at": {28297, 28311}, "reads": 2213233, "share": 0.7542},
                 {"differ_at": {28311}, "reads": 713867, "share": 0.2433}],
        "others": (2, 0.0026),
    }

    def _block(self, reference, together):
        series = _series(C28311T=1.0, T28297C=0.75, C28291A=0.015)
        assay, _, positions, roles = _n1(series)
        history = assay_history(assay, roles, series, ["2026-11"], 0.5, 5, 1000)
        return build_assay_block_html(assay, positions, history, roles, reference,
                                      "2026-11", 5, 0.01, together)

    def test_the_rows_replace_the_month_rows(self, reference):
        html, height = self._block(reference, self.TOGETHER)
        for text in ("On the same read · November 2026 · 2,934,664 reads cover the 3 pinned positions",
                     ">75%<", ">24%<", 'title="2,213,233 reads"',
                     "2 other combinations: 0.3% of these reads"):
            assert text in html, text
        assert "by month" not in html and "Nov 2026" not in html
        assert height == 296 + 20 * 3

    def test_by_month_is_drawn_when_nothing_is_passed(self, reference):
        html, _ = self._block(reference, None)
        assert "% of reads that differ at that base, by month" in html and "On the same read" not in html

    def test_a_note_when_nothing_can_be_compared(self, reference):
        html, height = self._block(reference, {"note": "fewer than two pins, nothing to compare"})
        assert "On the same read · November 2026 · fewer than two pins, nothing to compare" in html
        assert height == 296

    def test_positions_left_out_are_named(self, reference):
        html, _ = self._block(reference, dict(self.TOGETHER, left_out=["C28291A"]))
        assert "not compared: C28291A" in html

    def test_the_legend_explains_the_rows_that_are_drawn(self):
        assert "month by month" in assay_block_legend_html(0.01, 0.5, 5, 1000)
        by_read = assay_block_legend_html(0.01, 0.5, 5, 1000, rows="read")
        assert "a line joins what sits on the same read" in by_read and "month by month" not in by_read


class TestPinLabels:
    @staticmethod
    def _pins(*places):
        return [{"position": position, "differ": share} for position, share in places]

    def test_a_label_goes_right_by_default_and_left_near_the_right_edge(self):
        places = pin_label_places(self._pins((28311, 1.0), (28350, 0.04)), 28287, 72)
        assert [p["left"] for p in places] == [False, True]

    def test_a_label_goes_left_to_make_room_for_a_close_pin(self):
        places = pin_label_places(self._pins((28311, 0.3), (28315, 0.9)), 28287, 72)
        assert [p["left"] for p in places] == [True, False]

    def test_no_label_is_cut_off_at_the_left_edge(self):
        """The case of 18 Dec: pins at the 1st and the 5th base, both labels collided at the edge."""
        places = pin_label_places(self._pins((28287, 0.011), (28291, 0.079), (28297, 0.83)), 28287, 72)
        assert [p["left"] for p in places] == [False, False, False]
        # the first label is moved past the head of the pin 4 bases on (17 px against 22 px)
        assert [p["lift"] for p in places] == [18 + 5, 0, 0]


class TestClinicalPins:
    """European sequences for October 2026, as the open CoV-Spectrum server gave them on 18 Dec."""
    ENTRIES = [
        {"mutation": "G28287A", "count": 8, "coverage": 734, "position": 28287},
        {"mutation": "C28291A", "count": 58, "coverage": 734, "position": 28291},
        {"mutation": "T28297C", "count": 605, "coverage": 733, "position": 28297},
        {"mutation": "C28311T", "count": 734, "coverage": 734, "position": 28311},
        {"mutation": "G28350A", "count": 30, "coverage": 734, "position": 28350},
        {"mutation": "T29164C", "count": 22, "coverage": 759, "position": 29164},
        {"mutation": "A29221G", "count": 8, "coverage": 769, "position": 29221},
        {"mutation": "A100G", "count": 5, "coverage": 0, "position": 100},
    ]
    MONTH = {"region": "Europe", "sequences": 769, "mutations": ENTRIES,
             "places": [("United Kingdom", 590), ("Germany", 160), ("Netherlands", 19)]}

    def _for(self, name, clinical, detect=0.01):
        pieces = _cdc_pieces()
        roles = assign_roles(pieces)
        assay = next(a for a in group_assays(pieces, roles) if a["name"] == name)
        return assay, roles, clinical_for_assay(assay, roles, "2026-10", clinical, detect, 0.5, 5)

    def test_the_server_list_in_the_page_shape(self):
        series = clinical_time_series(self.ENTRIES, "2026-10")
        assert series["T28297C"] == {"2026-10": {"proportion": 605 / 733, "coverage": 733, "count": 605}}
        assert "A100G" not in series          # no sequence has a call there

    def test_the_caption_names_the_source_and_where_the_sequences_come_from(self):
        assert clinical_caption("Europe", "2026-10", 769, self.MONTH["places"]) == (
            "Clinical sequences · Europe · October 2026 · 769 sequences "
            "(United Kingdom 77%, Germany 21%) · share of sequences that differ")
        assert clinical_caption("World", "2026-10", 0, []) == (
            "Clinical sequences · World · October 2026 · 0 sequences · share of sequences that differ")

    def test_the_pins_of_each_assay(self):
        _, _, n1 = self._for("N1", self.MONTH)
        assert [(p["label"], format_share(p["differ"])) for p in n1["pins"]] == [
            ("G28287A", "1.1%"), ("C28291A", "7.9%"), ("T28297C", "83%"),
            ("C28311T", "100%"), ("G28350A", "4.1%")]
        _, _, n2 = self._for("N2", self.MONTH)
        assert [p["label"] for p in n2["pins"]] == ["T29164C", "A29221G"]

    def test_show_a_pin_from_applies_to_clinical_pins_too(self):
        _, _, n1 = self._for("N1", self.MONTH, detect=0.05)
        assert [p["label"] for p in n1["pins"]] == ["C28291A", "T28297C", "C28311T"]

    def test_too_few_sequences_or_no_answer_give_a_note(self):
        _, _, thin = self._for("N1", dict(self.MONTH, sequences=12))
        assert thin["note"] == "fewer than 30 sequences, so no pins are drawn" and "pins" not in thin
        _, _, failed = self._for("N1", None)
        assert failed == {"caption": "Clinical sequences",
                          "note": "the clinical server could not be asked"}

    def _block(self, reference, clinical):
        series = _series(C28311T=1.0, T28297C=0.75)
        assay, _, positions, roles = _n1(series)
        history = assay_history(assay, roles, series, ["2026-11"], 0.5, 5, 1000)
        return build_assay_block_html(assay, positions, history, roles, reference,
                                      "2026-11", 5, 0.01, None, clinical)

    def test_the_clinical_pins_are_drawn_under_the_pieces(self, reference):
        _, _, clinical = self._for("N1", self.MONTH)
        html, height = self._block(reference, clinical)
        without, plain_height = self._block(reference, None)
        for text in ("Clinical sequences · Europe · October 2026 · 769 sequences",
                     "G28350A · 4.1%", 'title="605 of 733 sequences"', "#1d4ed8"):
            assert text in html, text
            assert text not in without, text
        assert 'title="30,000 of 40,000 reads"' in html      # the wastewater pin keeps its own count
        assert height == plain_height + 28 + (16 + 72 + 30) + 1

    def test_a_note_is_drawn_without_pins(self, reference):
        html, height = self._block(reference, {"caption": "Clinical sequences", "note": "the clinical server could not be asked"})
        assert "Clinical sequences · the clinical server could not be asked" in html
        assert height == self._block(reference, None)[1] + 28

    def test_the_legend_names_both_kinds_of_pins(self):
        legend = assay_block_legend_html(0.01, 0.5, 5, 1000, clinical=True)
        assert "Pins pointing up: wastewater" in legend and "Pins pointing down: clinical sequences" in legend
        assert "clinical" not in assay_block_legend_html(0.01, 0.5, 5, 1000)


class TestDashboardLinks:
    def test_the_mutations_of_one_assay_in_genome_order(self):
        pieces = _cdc_pieces()
        roles = assign_roles(pieces)
        n1 = group_assays(pieces, roles)[0]
        listed = ["T29164C", "C28311T", "T28297C", "C28291A", "A100G", "not a mutation"]
        assert mutations_on_pieces(listed, n1["pieces"]) == ["C28291A", "T28297C", "C28311T"]

    def test_the_mutation_list_view(self):
        """The form of the address pasted from the dashboard on 18 Dec."""
        assert wasap_mutations_url(["T28297C", "C28311T"], None, "2026-10-01", "2026-11-30") == (
            "https://dashboard.wasap.genspectrum.org/covid/manual?locations="
            "&date=2026-10-01--2026-11-30&mutations=28297C%2C28311T")
        assert "locations=Z%C3%BCrich+%28ZH%29&" in wasap_mutations_url(
            ["C28311T"], "Zürich (ZH)", "2026-10-01", "2026-11-30")

    def test_the_cooccurrence_view(self):
        """The form the Abundance & Co-occurrence page uses."""
        # the two addresses pasted from the dashboard on 18 Dec: one site, and all sites
        assert wasap_cooccurrence_url([28291, 28297, 28311], "Lugano (TI)", "2026-11-01", "2026-11-28") == (
            "https://dashboard.wasap.genspectrum.org/covid/cooccurrence?locations=Lugano+%28TI%29"
            "&date=2026-11-01--2026-11-28&locationName=&positionSource=manual"
            "&positions=28291%7C28297%7C28311&anchorPosition=28291")
        assert wasap_cooccurrence_url([28291, 28297, 28311], None, "2026-11-01", "2026-11-28") == (
            "https://dashboard.wasap.genspectrum.org/covid/cooccurrence?locations="
            "&date=2026-11-01--2026-11-28&locationName=&positionSource=manual"
            "&positions=28291%7C28297%7C28311&anchorPosition=28291")

    def test_the_mutations_view_gets_at_most_199_days(self):
        """The dashboard refused 211 daily points on 18 Dec: 'reduce the number to below 200'."""
        from datetime import date
        assert dashboard_dates(date(2026, 5, 2), date(2026, 11, 28)) == ("2026-05-14", "2026-11-28")
        assert (date(2026, 11, 28) - date(2026, 5, 14)).days + 1 == 199
        assert dashboard_dates(date(2026, 10, 1), date(2026, 11, 28)) == ("2026-10-01", "2026-11-28")


class TestDateRange:
    def test_first_and_last_sampling_date(self):
        from datetime import date
        days = ["2026-11-15", "2026-03-20", None, "", "2026-07-01", "not a date"]
        assert sampling_date_range(days) == (date(2026, 3, 20), date(2026, 11, 15))

    def test_no_dates(self):
        assert sampling_date_range([]) == (None, None)
        assert sampling_date_range([None, ""]) == (None, None)


class TestMonthsToShow:
    @staticmethod
    def _cells(**reads):
        return {month.replace("_", "-"): {"proportion": 0.5 if n else 0.0, "coverage": n, "count": n // 2}
                for month, n in reads.items()}

    def test_empty_months_at_the_end_are_left_out(self):
        series = {"C28311T": self._cells(m2026_10=5000, m2026_11=4000, m2026_12=0)}
        series = {k: {m[1:]: c for m, c in v.items()} for k, v in series.items()}
        assert months_with_reads_until_last(series) == ["2026-10", "2026-11"]

    def test_a_gap_in_the_middle_stays(self):
        series = {"C28311T": {m[1:]: c for m, c in self._cells(
            m2026_08=5000, m2026_09=0, m2026_10=4000, m2026_11=0, m2026_12=0).items()}}
        assert months_with_reads_until_last(series) == ["2026-08", "2026-09", "2026-10"]

    def test_reads_at_any_listed_mutation_count(self):
        series = {
            "C28311T": {"2026-10": {"proportion": 1.0, "coverage": 5000, "count": 5000},
                        "2026-11": {"proportion": 0.0, "coverage": 0, "count": 0}},
            "T29164C": {"2026-10": {"proportion": 0.1, "coverage": 900, "count": 90},
                        "2026-11": {"proportion": 0.1, "coverage": 300, "count": 30}}}
        assert months_with_reads_until_last(series) == ["2026-10", "2026-11"]

    def test_no_reads_at_all(self):
        assert months_with_reads_until_last({"C28311T": {"2026-12": {"proportion": 0.0, "coverage": 0, "count": 0}}}) == []
