from unittest import TestCase
from liftover.classify_refchanged import allele_state, raw_state, AMBIGUOUS_PADDING, UNKNOWN


class RefChangedTest(TestCase):
    def test_allele_states(self):
        cases = [
            (["A", "AC"], ["ACT", "AT"], "+", ("swap", 1)),
            (["TA", "TCA"], ["TC", "T", "TG"], "+", ("swap", 1)),
            (["A", "C", "G"], ["G", "A"], "+", ("swap", 2)),
            (["A", "AC"], ["GT", "T"], "-", ("swap", 1)),
            (["ATC", "A"], ["AGG", "GT"], "+", ("third_allele", ".")),
            (["A", "<DEL>"], ["C", "A"], "+", UNKNOWN),
            (["ATC", "A"], ["A", "G"], "+", AMBIGUOUS_PADDING),
            (["A", "AC"], ["GC", "G"], "+", ("undetermined", "ambiguous_padding")),
            (["A", "C"], ["C", "A"], ".", UNKNOWN),
        ]
        for source, lifted, strand, expected in cases:
            self.assertEqual(allele_state(source, lifted, strand), expected, (source, lifted, strand))

    def test_raw_alleles_against_hg38(self):
        source = ["ATC", "A"]
        self.assertEqual(raw_state(source, ["ATC", "A"], "+", "AGG"), (AMBIGUOUS_PADDING, ["A"]))
        self.assertEqual(raw_state(source, ["A", "ATC"], "+", "ATC"), (AMBIGUOUS_PADDING, ["A", "ATC"]))
        self.assertEqual(raw_state(["A", "C"], ["A", "C"], "+", "C"), (("swap", 1), ["C"]))

    def test_raw_nonmatching_indel_needs_complete_span(self):
        source = ["ATC", "A"]
        self.assertEqual(raw_state(source, source, "+", "CGG"), (("third_allele", "."), []))
        self.assertEqual(raw_state(source, source, "+", "CG"), (UNKNOWN, []))
