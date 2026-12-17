"""Step 3: boundaries, sequence padding, and upstream main-set membership."""
import tempfile
import unittest
from scripts.insertion_pairs import COLS, candidates, inserted, repeats


def call(id='n', pos=10, alt='A' * 101):
    return dict(id=id, chrom='chr1', pos=pos, ref='A', alt=alt, info={'SVTYPE': 'INS'})


class InsertionPairsTest(unittest.TestCase):
    def test_sequence(self):
        self.assertEqual(inserted(dict(ref='AC', alt='ATTC')), 'TT')
        self.assertEqual(inserted(dict(ref='A', alt='ATNN')), 'TNN')
        for ref, alt in [('A', '<INS>'), ('A', 'AT,AG'), ('AC', 'ATTT')]:
            self.assertIsNone(inserted(dict(ref=ref, alt=alt)))

    def test_catalog_boundaries_and_multiple_hits(self):
        with tempfile.NamedTemporaryFile(mode='w+') as f:
            for motif in ['AC', 'GT']:
                f.write('\t'.join(['0', 'chr1', '10', '20', 'tr', '2', '5'] + ['0'] * 9 + [motif]) + '\n')
            f.flush()
            hits = repeats(f.name, {'chr1': {10, 11, 20, 21}})
        self.assertEqual(set(hits), {('chr1', 11), ('chr1', 20)})
        self.assertEqual(len(hits['chr1', 11]), 2)

    def test_only_upstream_main_unmatched_and_all_alternatives(self):
        row = dict(tool='t', set='main', source_id='.', lift_chrom='.', lift_pos='.',
                   match_class='native_only', nat_svtype='INS', native_id='n')
        placed = dict(row, source_id='s', lift_chrom='chr1', lift_pos='10', match_class='matched')
        n = call()
        # 10% and 30% differences included; refchanged and shifted calls excluded.
        calls = [call('s', alt='A' * 91), call('s', alt='A' * 71), call('s', pos=11), call('excluded')]
        union = dict(row, tool='union')
        result = list(candidates([union, row, placed, dict(placed, set='refchanged', source_id='excluded')], {'n': n}, {'t': calls}))
        result = [dict(zip(COLS, r)) for r in result]
        self.assertEqual([r['lift_svlen'] for r in result], [90, 70])
        # A per-tool miss already matched in union is outside step 3.
        self.assertEqual(list(candidates([row, placed], {'n': n}, {'t': calls})), [])
