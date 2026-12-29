"""Chain context in compare_native (reverse chain hg38ToHg19, optional).

Per call, on hg38 coordinates (native calls: own POS/END; lifted calls:
their hg38 placement), breakpoints only (POS; also END for DEL/DUP/INV):

- chain: at each breakpoint, a chain with a block on it (best score),
  else the innermost chain span (as LIFT_STRAND);
- chain_edge_dist: bp from the breakpoint base to the nearest first/last
  base of a block of that chain, minimum over breakpoints; '.' without chain;
- chain_nested: 1 if another chain's span (gaps included) covers POS and is
  longer than the chain's own span (no net needed); chain_inverted: 1 on a
  '-' chain; both at POS;
- chain_fix_alt: 1 if a breakpoint falls in a fix/ALT BED interval.

Columns nat_chain_* / lift_chain_*; '.' when --hg38-chain is not given.
Strata from the native call if present, else the lifted placement (as
context): chain_edge=<offset bin>, chain_nested, chain_inverted,
chain_fix_alt, and context=<label>|chain_edge=near|far (near: <= 100 bp)
when the context BED is given.

Reverse-chain fixture (hg38 is the chain's first assembly):
  chr14 18422416-18423415   +  native/lifted INS 18422421: edge 5
  chr14 18480001-18482700   +  lifted-only DEL 18482615-18482663: edge 37 (END)
  chr14 20230001-20240000   +  6 kb block, 1 kb gap, 3 kb block
  chr14 20236001-20237000   -  nested in the gap: native-only INS 20236451, edge 450
  chr14 20270001-20276550   +  DEL 20276437-20276495: edge 55 (END)
  chr21 44900001-44950000   +  INS 44918935: edge 18934
  chrY  none                   DUP: '.'
fix/ALT BED: chr21 44918000-44919000 (hits the INS), chr14 20276450-20276460
(inside the DEL span, no breakpoint: not counted).
"""
import csv
import gzip
import os
import subprocess
import sys
import tempfile
import unittest

from liftover import compare_native as cn
from tests.test_compare_native import DATA, ROOT, TOOLS, write_chain

CHAIN = """\
chain 100 chr14 107043718 + 18422415 18423415 chr14 107349540 + 1000 2000 1
1000

chain 100 chr14 107043718 + 18480000 18482700 chr14 107349540 + 3000 5700 2
2700

chain 1000 chr14 107043718 + 20230000 20240000 chr14 107349540 + 10000 20000 3
6000 1000 1000
3000

chain 50 chr14 107043718 + 20236000 20237000 chr14 107349540 - 30000 31000 4
1000

chain 100 chr14 107043718 + 20270000 20276550 chr14 107349540 + 40000 46550 5
6550

chain 100 chr21 46709983 + 44900000 44950000 chr21 48129895 + 1000 51000 6
50000
"""
FIX_ALT = 'chr14\t20276450\t20276460\tfix_in_span\nchr21\t44918000\t44919000\talt_at_ins\n'
CONTEXT = 'chr14\t0\t300000000\tsatellites\nchr21\t0\t300000000\tsegdups\nchrY\t0\t300000000\tsatellites\n'


def compare(d, extra):
    f = lambda name: os.path.join(DATA, name)
    chain = os.path.join(d, 'fixture.chain')
    write_chain(chain)
    links, metrics = os.path.join(d, 'links.tsv.gz'), os.path.join(d, 'metrics.tsv')
    subprocess.run([
        sys.executable, os.path.join(ROOT, 'liftover', 'compare_native.py'),
        '--sample', 'S', '--tools', ','.join(TOOLS),
        '--source', f('source.vcf'), '--native', f('native.vcf'),
        '--tool-vcf', *(f'{t}={f(t + ".vcf")}' for t in TOOLS),
        '--rejected', *(f'{t}={f(t + ".rejected.vcf")}' for t in TOOLS),
        '--qc-rejected', *(f'{t}={f(t + ".qc_rejected.vcf")}' for t in TOOLS),
        '--lifted-annotated', f('lifted.merged.vcf'), f('lifted.refchanged.vcf'),
        '--refchanged-ids', f('refchanged_ids.tsv'),
        '--svdb', *(f'{t}:{s}={f(f"svdb.{t}.{s}.vcf")}' for t in TOOLS for s in cn.SETS),
        '--raw-source', f('source.vcf'), '--raw-native', f('native.vcf'), '--chain', chain,
        '--links', links, '--metrics', metrics, *extra], check=True, capture_output=True)
    with gzip.open(links, 'rt') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    with open(metrics) as fh:
        m = {(r['tool'], r['set'], r['stratum'], r['metric']): r['value']
             for r in csv.DictReader(fh, delimiter='\t')}
    return rows, m


class ChainStrataTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as d:
            paths = {}
            for name, text in (('hg38ToHg19.chain', CHAIN), ('fix_alt.bed', FIX_ALT),
                               ('flags.tsv', 'priority\tflag\tfile\n1\tsatellites\ta\n2\tsegdups\tb\n')):
                paths[name] = os.path.join(d, name)
                with open(paths[name], 'w') as fh:
                    fh.write(text)
            paths['context'] = os.path.join(d, 'context.bed.gz')
            with gzip.open(paths['context'], 'wt') as fh:
                fh.write(CONTEXT)
            os.mkdir(os.path.join(d, 'with'))
            os.mkdir(os.path.join(d, 'without'))
            cls.rows, cls.m = compare(os.path.join(d, 'with'), [
                '--hg38-chain', paths['hg38ToHg19.chain'], '--fix-alt-bed', paths['fix_alt.bed'],
                '--context-bed', paths['context'], '--context-flags', paths['flags.tsv']])
            cls.plain_rows, cls.plain_m = compare(os.path.join(d, 'without'), [])

    def union(self, **kw):
        rows = [r for r in self.rows if r['tool'] == 'union' and r['set'] == 'main'
                and all(r[k] == v for k, v in kw.items())]
        self.assertTrue(rows, kw)
        return rows[0]

    def chain(self, row, side):
        return tuple(row[f'{side}_chain_{f}'] for f in ('edge_dist', 'nested', 'inverted', 'fix_alt'))

    def test_native_calls(self):
        cases = {
            'chr14_18422421_INS_18422421': ('5', '0', '0', '0'),
            'chr14_20236451_INS_20236451': ('450', '1', '1', '0'),     # nested, inverted chain
            'chr14_20276437_DEL_20276495': ('55', '0', '0', '0'),      # END is closer; fix/ALT only inside span
            'chr21_44918935_INS_44918935': ('18934', '0', '0', '1'),
            'chrY_20136373_DUP_20141502': ('.', '.', '.', '0'),        # no chain
        }
        for nid, expected in cases.items():
            with self.subTest(native_id=nid):
                self.assertEqual(self.chain(self.union(native_id=nid), 'nat'), expected)

    def test_lifted_placements(self):
        self.assertEqual(self.chain(self.union(source_id='14_19198898_INS_19198898', lift_chrom='chr14'), 'lift')[0], '5')
        self.assertEqual(self.chain(self.union(source_id='14_19259092_DEL_19259140', lift_chrom='chr14'), 'lift'),
                         ('37', '0', '0', '0'))

    def test_strata(self):
        m = lambda stratum, metric: self.m.get(('union', 'main', stratum, metric))
        self.assertEqual(m('chain_edge=1-10', 'native_ids'), '1')
        self.assertEqual(m('chain_edge=11-100', 'native_ids'), '1')
        self.assertEqual(m('chain_edge=11-100', 'lifted_only_ids'), '1')    # lifted-only: own placement
        self.assertEqual(m('chain_nested=1', 'native_only'), '1')
        self.assertEqual(m('chain_inverted=1', 'native_ids'), '1')
        self.assertEqual(m('chain_fix_alt=1', 'native_ids'), '1')
        self.assertIsNone(m('chain_edge=.', 'native_ids'))                  # unassessed: no stratum

    def test_context_crossed_with_edge(self):
        m = lambda stratum, metric: self.m.get(('union', 'main', stratum, metric))
        self.assertEqual(m('context=satellites|chain_edge=near', 'native_ids'), '2')
        self.assertEqual(m('context=satellites|chain_edge=far', 'native_only'), '1')
        self.assertEqual(m('context=segdups|chain_edge=far', 'native_ids'), '1')
        self.assertEqual(m('context=satellites|chain_edge=near', 'lifted_only_ids'), '1')

    def test_optional(self):
        cols = [c for c in self.plain_rows[0] if '_chain_' in c]
        self.assertEqual(len(cols), 8)
        self.assertTrue(all(r[c] == '.' for r in self.plain_rows for c in cols))
        self.assertFalse(any(k[2].startswith('chain_') or '|chain_' in k[2] for k in self.plain_m))


if __name__ == '__main__':
    unittest.main()
