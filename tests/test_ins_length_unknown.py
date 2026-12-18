"""Unknown-length insertions: diff_reason and metrics stratum.

DRAGEN writes an insertion it could not assemble through as
LEFT_SVINSSEQ + NNNNN + RIGHT_SVINSSEQ in ALT (no SVLEN). Its ALT length is
not the insertion length, so two runs that call the same insertion report
different lengths and SVDB leaves them unlinked (WG: 247 of 407 native-only
near_same_type INS).

Wanted:
- diff_reason=ins_length_unknown, checked before near_same_type: an
  unmatched INS with a same-type call of the other build within 25 bp, where
  either of the two has N in ALT. Without such a partner the reason stays
  as before.
- stratum ins_length=known|unknown for INS rows (native call if present,
  else the source call), like context.

The comparison fixture is copied and four loci are appended on chr21:
  A  30000000  unknown native + unknown lifted, same base      -> ins_length_unknown (both)
  B  30100000  known native + known lifted, same base           -> near_same_type
  C  30500000  unknown native, no lifted call nearby            -> not ins_length_unknown
  D  30200000  unknown native, known lifted 300 bp away         -> near_same_type
"""
import csv
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

from liftover import compare_native as cn
from tests.test_compare_native import DATA, ROOT, TOOLS

_rng = random.Random(3)


def seq(n):
    return ''.join(_rng.choice('ACGT') for _ in range(n))


UNKNOWN = lambda left, right: 'A' + seq(left) + 'NNNNN' + seq(right)
KNOWN = lambda n: 'A' + seq(n)

# name: (native (pos, alt) or None, lifted (hg19 pos, hg38 pos, alt) or None)
LOCI = {
    'A': ((30000000, UNKNOWN(60, 40)), (31000000, 30000000, UNKNOWN(100, 30))),
    'B': ((30100000, KNOWN(100)), (31100000, 30100000, KNOWN(80))),
    'C': ((30500000, UNKNOWN(70, 50)), None),
    'D': ((30200000, UNKNOWN(60, 60)), (31200300, 30200300, KNOWN(120))),
}


def nid(name):
    return f'chr21_{LOCI[name][0][0]}_INS_{LOCI[name][0][0]}'


def sid(name):
    return f'21_{LOCI[name][1][0]}_INS_{LOCI[name][1][0]}'


def append(path, lines):
    with open(path, 'a') as fh:
        fh.writelines(lines)


def vcf(chrom, pos, vid, alt, info, sample=True):
    cols = [chrom, str(pos), vid, 'A', alt, '100', 'PASS', f'END={pos};SVTYPE=INS{info}']
    return '\t'.join(cols + (['GT', '1/1'] if sample else [])) + '\n'


class InsLengthUnknownTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as d:
            data = os.path.join(d, 'data')
            shutil.copytree(DATA, data)
            f = lambda name: os.path.join(data, name)
            for name, (nat, lift) in LOCI.items():
                if nat:
                    append(f('native.vcf'), [vcf('chr21', nat[0], nid(name), nat[1], '')])
                    for t in TOOLS:
                        append(f(f'svdb.{t}.main.vcf'), [vcf(
                            'chr21', nat[0], nid(name), nat[1],
                            f';set=native;native_CHROM={nid(name)}|chr21;native_POS={nid(name)}|{nat[0]}',
                            sample=False)])
                if lift:
                    src_pos, pos, alt = lift
                    append(f('source.vcf'), [vcf('21', src_pos, sid(name), alt, '')])
                    lifted = vcf('chr21', pos, sid(name), alt, ';LIFTOVER_TOOL=bcftools,picard;LIFT_STRAND=+')
                    append(f('lifted.merged.vcf'), [lifted])
                    for t in TOOLS:
                        append(f(f'{t}.vcf'), [lifted])
                        append(f(f'svdb.{t}.main.vcf'), [vcf(
                            'chr21', pos, sid(name), alt,
                            f';set=lifted;lifted_CHROM={sid(name)}|chr21;lifted_POS={sid(name)}|{pos}',
                            sample=False)])

            # one 2 kb chain block around each lifted record (as test_compare_native)
            chain = os.path.join(d, 'fixture.chain')
            src = {r['id']: r for r in cn.records(f('source.vcf'))}
            with open(chain, 'w') as fh:
                for i, r in enumerate(cn.records(f('bcftools.vcf'))):
                    s, t = src[r['id']]['pos'] - 1001, r['pos'] - 1001
                    fh.write(f"chain 1 chr{src[r['id']]['chrom']} 300000000 + {s} {s + 2000} "
                             f"{r['chrom']} 300000000 + {t} {t + 2000} {i}\n2000\n\n")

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
                '--links', links, '--metrics', metrics], check=True, capture_output=True)
            with gzip.open(links, 'rt') as fh:
                cls.links = list(csv.DictReader(fh, delimiter='\t'))
            with open(metrics) as fh:
                cls.metrics = {(r['tool'], r['set'], r['stratum'], r['metric']): r['value']
                               for r in csv.DictReader(fh, delimiter='\t')}

    def reason(self, **kw):
        rows = [r for r in self.links if r['tool'] == 'union' and r['set'] == 'main'
                and all(r[k] == v for k, v in kw.items())]
        self.assertEqual(len(rows), 1, kw)
        return rows[0]['diff_reason']

    def test_diff_reason(self):
        self.assertEqual(self.reason(native_id=nid('A')), 'ins_length_unknown')
        self.assertEqual(self.reason(source_id=sid('A')), 'ins_length_unknown')
        self.assertEqual(self.reason(native_id=nid('B')), 'near_same_type')
        self.assertNotEqual(self.reason(native_id=nid('C')), 'ins_length_unknown')
        self.assertEqual(self.reason(native_id=nid('D')), 'near_same_type')

    def test_metrics(self):
        m = lambda stratum, metric: self.metrics.get(('union', 'main', stratum, metric))
        self.assertEqual(m('all', 'native_only_ins_length_unknown'), '1')
        self.assertEqual(m('all', 'lifted_only_ins_length_unknown'), '1')
        self.assertEqual(m('ins_length=unknown', 'native_only'), '3')       # A, C, D
        self.assertEqual(m('ins_length=unknown', 'lifted_only_ids'), '1')   # A
        self.assertIsNotNone(m('ins_length=known', 'native_ids'))


if __name__ == '__main__':
    unittest.main()
