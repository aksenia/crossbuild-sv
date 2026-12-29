"""Boundary and multiallelic checks for the source-haplotype classifier."""
from unittest import TestCase
from unittest.mock import patch

from liftover.classify_refchanged import allele_lengths, haplotype_state, UNKNOWN
from tests.test_hg38_ref_rule import build_cases, P


class Fasta:
    def __init__(self, name, sequence):
        self.references = (name,)
        self.sequence = sequence

    def fetch(self, chrom, start, end):
        return self.sequence[start:end]

    def get_reference_length(self, chrom):
        return len(self.sequence)


class RefChangedTest(TestCase):
    def setUp(self):
        self.case = build_cases()['ins_swap_tool_alleles']
        self.source = dict(chrom='1', pos=P, ref=self.case['ref'], alt=self.case['alt'])

    def classify(self, **changes):
        args = dict(source=self.source, strand='+',
                    hg19=Fasta('1', self.case['hg19']), hg38=Fasta('chr1', self.case['hg38']),
                    chrom='chr1', pos=P, flank=50, min_margin=5, max_divergence=0.2)
        args.update(changes)
        return haplotype_state(**args)

    def test_allele_lengths(self):
        for alleles, expected in (('A', '1'), ('ACG,A', '3,1'), ('<DEL>', '.'), ('AC,<INS>', '2,.')):
            self.assertEqual(allele_lengths(alleles), expected)

    def test_missing_strand_or_contig(self):
        self.assertEqual(self.classify(strand='.'), (UNKNOWN, []))
        self.assertEqual(self.classify(chrom='chr2'), (UNKNOWN, []))

    def test_invalid_coordinates(self):
        for pos in (0, len(self.case['hg38']) + 1):
            self.assertEqual(self.classify(pos=pos), (UNKNOWN, []))

    def test_multiallelic_swap_index(self):
        source = dict(self.source, alt=self.source['ref'] + 'G' * 100 + ',' + self.source['alt'])
        self.assertEqual(self.classify(source=source)[0], ('swap', 2))

    def test_tied_alt_haplotypes_are_undetermined(self):
        source = dict(self.source, alt=','.join([self.source['alt']] * 2))
        self.assertEqual(self.classify(source=source)[0], UNKNOWN)

    def test_margin_is_configurable(self):
        self.assertEqual(self.classify()[0], ('swap', 1))
        self.assertEqual(self.classify(min_margin=1000)[0], UNKNOWN)

    def test_divergence_precedes_margin(self):
        source = dict(chrom='1', pos=100, ref='A', alt='AT')
        state, distances = self.classify(source=source, pos=100,
                                        hg19=Fasta('1', 'A' * 1000), hg38=Fasta('chr1', 'C' * 1000))
        self.assertEqual(distances, [101, 102])
        self.assertEqual(state, ('third_allele', '.'))

    def test_event_size_uses_all_alts(self):
        source = dict(self.source, alt=self.source['ref'] + 'T,' + self.source['alt'])
        # The larger ALT sets the divergence allowance, independent of ALT order.
        with patch('liftover.classify_refchanged.edlib.align',
                   side_effect=[{'editDistance': 12}, {'editDistance': 13}, {'editDistance': 6}]):
            self.assertEqual(self.classify(source=source, max_divergence=0.02)[0], ('swap', 2))

    def test_equal_length_event_size_counts_mismatches(self):
        source = dict(self.source, ref='A' * 100, alt='A' * 99 + 'C')
        with patch('liftover.classify_refchanged.edlib.align', side_effect=[{'editDistance': 12}, {'editDistance': 6}]):
            self.assertEqual(self.classify(source=source)[0], ('third_allele', '.'))
