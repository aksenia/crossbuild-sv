"""Check block boundaries and chain-span nesting using the existing fixture."""
import tempfile
import unittest
from pathlib import Path
from liftover import chain_context as cc
from tests.test_finalize_sv import CHAIN
from liftover.finalize_sv import ChainIndex


class ChainContextTest(unittest.TestCase):
    def test_boundaries_and_nesting(self):
        with tempfile.TemporaryDirectory() as directory:
            chain = Path(directory, 'x.chain')
            chain.write_text(CHAIN)
            index = ChainIndex(str(chain))
            for chrom, pos, field, expected in (
                ('chr1', 300, 'edge_dist', 0), ('chr1', 550, 'edge_dist', 50),
                ('chr1', 601, 'edge_dist', 0), ('chr3', 100, 'nested', 0),
                ('chr3', 400, 'nested', 1), ('chr3', 400, 'inverted', 1),
                ('chr9', 1, 'edge_dist', '.'),
                ('chr3', 100, 'score', 700), ('chr3', 400, 'score', 300),
                ('chr9', 1, 'score', '.'),
            ):
                self.assertEqual(cc.chain_context(index, chrom, pos)[field], expected)
            row = dict(nat_chrom='chr3', nat_pos=100, nat_end=400, nat_svtype='DEL')
            self.assertEqual(cc.annotate(row, 'nat', index, None)['score'], 700)
            cc.chain_context.cache_clear()

    def test_score_columns_and_no_score_strata(self):
        from tests.test_chain_strata import CHAIN as REVERSE_CHAIN, compare
        with tempfile.TemporaryDirectory() as directory:
            chain = Path(directory, 'reverse.chain')
            chain.write_text(REVERSE_CHAIN)
            rows, metrics = compare(directory, ['--hg38-chain', str(chain)])
            expected = {
                'chr14_18422421_INS_18422421': '100',
                'chr14_20236451_INS_20236451': '50',
                'chrY_20136373_DUP_20141502': '.',
            }
            for nid, score in expected.items():
                selected = [r for r in rows if r['tool'] == 'union' and r['native_id'] == nid]
                self.assertTrue(selected, nid)
                self.assertEqual({r['nat_chain_score'] for r in selected}, {score})
            self.assertTrue(all(r['nat_chain_score'] == '.' for r in rows if r['native_id'] == '.'))
            self.assertTrue(all(r['lift_chain_score'] == '.' for r in rows if r['source_id'] == '.'))
            self.assertFalse(any('chain_score=' in key[2] for key in metrics))
            plain, _ = compare(directory, [])
            self.assertNotIn('nat_chain_score', plain[0])
            self.assertNotIn('lift_chain_score', plain[0])
