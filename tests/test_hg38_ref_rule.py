"""Step 2 rule: HG38_REF from hg19 haplotypes against the hg38 FASTA.

Per tool placement, build two hg19 haplotypes, flank + REF + flank and
flank + ALT + flank (flanks from hg19), align both to the hg38 sequence
around the placement (edit distance; reverse complement on a - lift) and
take the closer one:

- swap: closer to ALT by at least min_margin edits;
- third_allele: closer to REF but not identical, or both further than
  max(5, max_divergence * event size);
- undetermined: margin below min_margin, REF identical, symbolic ALT or N
  in ALT (unknown-length INS), or tool placements disagree.

The label must not depend on how a tool wrote REF/ALT. Each case is a small
synthetic locus modelled on a WG REF-changed call (ID in the comment).
"""
import os
import random
import tempfile
import unittest
from types import SimpleNamespace

import pysam

from liftover.classify_refchanged import classify

TOOLS = ('crossmap', 'bcftools', 'picard', 'transanno')
P = 600           # source POS (1-based) of every case
CONTIG = 1500
_rng = random.Random(7)


def rnd(n):
    return ''.join(_rng.choice('ACGT') for _ in range(n))


def rc(s):
    return s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def snv(s, *idx):
    s = list(s)
    for i in idx:
        s[i] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[i]]
    return ''.join(s)


def build_cases():
    """name -> dict(hg19, hg38, minus, ref, alt, svtype, gt, tools, expected)."""
    cases = {}

    def add(name, hg19, hg38, ref, alt, svtype, tools, expected, gt='1/1', minus=False):
        cases[name] = dict(hg19=hg19, hg38=hg38, ref=ref, alt=alt, svtype=svtype,
                           tools=tools, expected=expected, gt=gt, minus=minus)

    # 10_117006327_INS: hg38 carries the insertion. CrossMap/Picard keep the
    # source alleles, bcftools/transanno swap them: one label for all.
    b = rnd(CONTIG); x = b[P - 1]; s = rnd(300)
    add('ins_swap_tool_alleles', b, b[:P] + s + b[P:], x, x + s, 'INS',
        [('crossmap', P, x, x + s, ''), ('picard', P, x, x + s, ''),
         ('bcftools', P, x + s, x, 'SWAP=1'), ('transanno', P, x + s, x, 'REF_CHANGED')],
        ('swap', '1'))

    # 11_124109326_DEL: hg38 lacks the deleted bases.
    b = rnd(CONTIG); x = b[P - 1]; d = b[P:P + 40]
    add('del_swap', b, b[:P] + b[P + 40:], x + d, x, 'DEL',
        [('crossmap', P, x + d, x, ''), ('transanno', P, x, x + d, 'REF_CHANGED')],
        ('swap', '1'), gt='0/1')

    # 10_47088375_DEL: the same on a - lift (hg38 contig is the reverse complement).
    b = rnd(CONTIG); x = b[P - 1]; d = b[P:P + 60]
    edited = b[:P] + b[P + 60:]
    h38 = rc(edited); j = len(edited) - 1 - P     # 0-based hg38 index of comp(base after D)
    add('del_swap_minus', b, h38, x + d, x, 'DEL',
        [('bcftools', j + 1, h38[j], h38[j] + rc(d), 'SWAP=1'),
         ('transanno', j + 1, h38[j], h38[j] + rc(d), 'REF_CHANGED')],
        ('swap', '1'), minus=True)

    # Build difference in both flanks: exact flank matching fails, still a swap.
    b = rnd(CONTIG); x = b[P - 1]; s = rnd(200)
    add('swap_flank_divergence', b, snv(b[:P], P - 21) + s + snv(b[P:], 19), x, x + s, 'INS',
        [('crossmap', P, x, x + s, ''), ('bcftools', P, x + s, x, 'SWAP=1')],
        ('swap', '1'))

    # Sample SNVs in the assembled INS sequence: hg38 has the insertion without them.
    b = rnd(CONTIG); x = b[P - 1]; s = rnd(250)
    add('swap_sample_snvs', b, b[:P] + s + b[P:], x, x + snv(s, 40, 180), 'INS',
        [('crossmap', P, x, x + snv(s, 40, 180), ''), ('transanno', P, x + s, x, 'REF_CHANGED')],
        ('swap', '1'))

    # Tandem-duplication INS, hg38 identical to hg19: hg38 starts with the ALT,
    # but the flanks show it carries REF. Not a swap.
    b = rnd(CONTIG); x = b[P - 1]; u = b[P:P + 80]
    add('ref_unchanged_tandem_dup', b, b, x, x + u, 'INS',
        [('crossmap', P, x, x + u, ''), ('bcftools', P, x, x + u, '')],
        ('undetermined', '.'))

    # REF with a few base changes in hg38: the SV still applies (third_allele).
    b = rnd(CONTIG); x = b[P - 1]; d = b[P:P + 100]
    h38 = b[:P] + snv(d, 10, 50, 90) + b[P + 100:]
    add('ref_small_changes', b, h38, x + d, x, 'DEL',
        [('bcftools', P, x + snv(d, 10, 50, 90), x, 'SWAP=-1'),
         ('transanno', P, x + snv(d, 10, 50, 90), x, 'REF_CHANGED')],
        ('third_allele', '.'))

    # Different sequence in hg38: far from both haplotypes.
    b = rnd(CONTIG); x = b[P - 1]; d = b[P:P + 100]
    add('far_from_both', b, b[:P] + rnd(100) + b[P + 100:], x + d, x, 'DEL',
        [('crossmap', P, x + d, x, '')],
        ('third_allele', '.'))

    # Haplotypes differ by fewer edits than min_margin (3 bp event).
    b = rnd(CONTIG); x = b[P - 1]
    add('margin_too_small', b, b[:P] + 'GTC' + b[P:], x, x + 'GTC', 'INS',
        [('crossmap', P, x, x + 'GTC', '')],
        ('undetermined', '.'))

    # Symbolic ALT: no sequence to compare.
    b = rnd(CONTIG); x = b[P - 1]
    add('symbolic_alt', b, b[:P] + b[P + 100:], x, '<DEL>', 'DEL',
        [('crossmap', P, x, '<DEL>', '')],
        ('undetermined', '.'))

    # DRAGEN unknown-length INS (LEFT + NNNNN + RIGHT): the ALT is not the allele.
    b = rnd(CONTIG); x = b[P - 1]; s = rnd(300)
    alt = x + s[:100] + 'NNNNN' + s[-100:]
    add('unknown_length_ins', b, b[:P] + s + b[P:], x, alt, 'INS',
        [('crossmap', P, x, alt, ''), ('bcftools', P, x, alt, '')],
        ('undetermined', '.'))

    # Tools place the call 800 bp apart: labels differ, so undetermined and listed.
    b = rnd(CONTIG); x = b[P - 1]; s = rnd(300)
    add('placements_differ', b, b[:P] + s + b[P:], x, x + s, 'INS',
        [('crossmap', P + 800, x, x + s, ''), ('bcftools', P, x + s, x, 'SWAP=1')],
        ('undetermined', '.'))
    return cases


HEADER = ('##fileformat=VCFv4.2\n'
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')


def vcf_line(chrom, pos, vid, ref, alt, info, gt='1/1'):
    return '\t'.join([chrom, str(pos), vid, ref, alt, '.', 'PASS', info or '.', 'GT', gt]) + '\n'


class HG38RefRuleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = build_cases()
        cls.tmp = tempfile.TemporaryDirectory()
        f = lambda name: os.path.join(cls.tmp.name, name)
        names = {c: str(i) for i, c in enumerate(cls.cases, 1)}   # hg19 '1', hg38 'chr1', ...
        cls.ids = {c: f'{names[c]}_{P}_{cls.cases[c]["svtype"]}_{P}' for c in cls.cases}

        with open(f('hg19.fa'), 'w') as h19, open(f('hg38.fa'), 'w') as h38, \
                open(f('ucsc.chain'), 'w') as ucsc, open(f('transanno.chain'), 'w') as ta:
            for c, case in cls.cases.items():
                n = names[c]
                h19.write(f'>{n}\n{case["hg19"]}\n')
                h38.write(f'>chr{n}\n{case["hg38"]}\n')
                # one block over the shared sequence up to the event (POS included)
                strand = '-' if case['minus'] else '+'
                for out, prefix in ((ucsc, 'chr'), (ta, '')):
                    out.write(f'chain 1000 {prefix}{n} {len(case["hg19"])} + 0 {P} '
                              f'{prefix}{n} {len(case["hg38"])} {strand} 0 {P} {n}\n{P}\n\n')
        pysam.faidx(f('hg19.fa'))
        pysam.faidx(f('hg38.fa'))

        with open(f('source.vcf'), 'w') as src, open(f('ids.tsv'), 'w') as ids:
            src.write(HEADER)
            for c, case in cls.cases.items():
                end = P + len(case['ref']) - 1 if case['svtype'] == 'DEL' and not case['alt'].startswith('<') \
                    else (P + 100 if case['alt'].startswith('<') else P)
                src.write(vcf_line(names[c], P, cls.ids[c], case['ref'], case['alt'],
                                   f'SVTYPE={case["svtype"]};END={end}', case['gt']))
                ids.write(f'{cls.ids[c]}\tbcftools\n')

        hg38 = pysam.FastaFile(f('hg38.fa'))
        raw, final = {t: [] for t in TOOLS}, {t: [] for t in TOOLS}
        for c, case in cls.cases.items():
            for tool, pos, ref, alt, info in case['tools']:
                chrom = names[c] if tool == 'transanno' else f'chr{names[c]}'
                raw[tool].append(vcf_line(chrom, pos, cls.ids[c], ref, alt, info, case['gt']))
                # finalize_sv keeps a record only if its REF matches hg38
                if hg38.fetch(f'chr{names[c]}', pos - 1, pos - 1 + len(ref)) == ref:
                    strand = '-' if case['minus'] else '+'
                    final[tool].append(vcf_line(chrom, pos, cls.ids[c], ref, alt,
                                                f'{info + ";" if info else ""}LIFT_STRAND={strand}',
                                                case['gt']))
        for tool in TOOLS:
            for kind, recs in (('raw', raw), ('final', final)):
                with open(f(f'{tool}.{kind}.vcf'), 'w') as out:
                    out.write(HEADER + ''.join(recs[tool]))

        cls.out = SimpleNamespace(classifications=f('HG38_REF.tsv'), flags=f('flags.tsv'),
                                  gt=f('gt.tsv'), disagreements=f('disagreements.tsv'), placements=f('placements.tsv'))
        job = SimpleNamespace(
            input=SimpleNamespace(ids=f('ids.tsv'), source=f('source.vcf'),
                                  raw=[f(f'{t}.raw.vcf') for t in TOOLS],
                                  lifted=[f(f'{t}.final.vcf') for t in TOOLS],
                                  fasta=f('hg38.fa'), fai=f('hg38.fa.fai'), hg19_fasta=f('hg19.fa')),
            output=cls.out,
            params=SimpleNamespace(
                chains={t: f('transanno.chain' if t == 'transanno' else 'ucsc.chain') for t in TOOLS},
                flank=50, min_margin=5, max_divergence=0.2))
        classify(job)

        def table(path):
            with open(path) as fh:
                head, *rows = [line.rstrip('\n').split('\t') for line in fh]
            return [dict(zip(head, r)) for r in rows]
        cls.labels = {r['source_id']: (r['HG38_REF'], r['source_alt_index'])
                      for r in table(cls.out.classifications)}
        cls.disagreeing = {r['source_id'] for r in table(cls.out.disagreements)}
        cls.placements = table(cls.out.placements)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_labels(self):
        for c, case in self.cases.items():
            with self.subTest(case=c):
                self.assertEqual(self.labels.get(self.ids[c]), case['expected'])

    def test_one_label_per_placement_whatever_the_tool_alleles(self):
        same_place = [c for c, case in self.cases.items()
                      if len({pos for _, pos, *_ in case['tools']}) == 1]
        for c in same_place:
            with self.subTest(case=c):
                self.assertNotIn(self.ids[c], self.disagreeing)
        self.assertIn(self.ids['placements_differ'], self.disagreeing)

    def test_distances_for_every_raw_placement(self):
        self.assertEqual(len(self.placements), sum(len(c['tools']) for c in self.cases.values()))
        self.assertEqual({r['source_id'] for r in self.placements}, set(self.ids.values()))
        lengths = {(self.ids[c], tool): (str(len(ref)), '.' if alt.startswith('<') else str(len(alt)))
                   for c, case in self.cases.items() for tool, _, ref, alt, _ in case['tools'] if ',' not in alt}
        for row in self.placements:
            expected = lengths.get((row['source_id'], row['tool']))
            if expected:
                self.assertEqual((row['ref_len'], row['alt_len']), expected)
            if row['haplotype_edit_distances'] == '.':
                self.assertEqual((row['d_ref'], row['d_alt']), ('.', '.'))
            else:
                distances = list(map(int, row['haplotype_edit_distances'].split(',')))
                self.assertEqual((int(row['d_ref']), int(row['d_alt'])), (distances[0], min(distances[1:])))


if __name__ == '__main__':
    unittest.main()
