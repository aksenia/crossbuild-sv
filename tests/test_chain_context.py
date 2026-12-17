"""Check chain boundaries and the upstream net hierarchy using the existing fixture."""
import tempfile
import unittest
from pathlib import Path
from liftover import chain_context as cc
from tests.test_finalize_sv import CHAIN


class ChainContextTest(unittest.TestCase):
    def test_boundaries_and_net_level(self):
        with tempfile.TemporaryDirectory() as directory:
            chain, net = Path(directory, 'x.chain'), Path(directory, 'x.net')
            chain.write_text(CHAIN)
            net.write_text('net chr3 1000\n fill 0 1000 chr3 + 0 1000 id 3\n'
                           '  gap 300 300 chr3 + 300 300\n   fill 300 300 chr3 - 400 300 id 4\n')
            index = cc.load_index(str(chain), str(net))
            for chrom, pos, field, expected in (
                ('chr1', 300, 'gap_dist', 1), ('chr1', 550, 'gap_dist', 0),
                ('chr1', 601, 'edge_dist', 0), ('chr3', 100, 'secondary', 0),
                ('chr3', 400, 'secondary', 1), ('chr3', 400, 'inverted', 1),
                ('chr9', 1, 'score', '.'),
            ):
                self.assertEqual(cc.chain_context(index, chrom, pos)[field], expected)
            cc.chain_context.cache_clear()
