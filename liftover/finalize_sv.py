#!/usr/bin/env python3
"""
Finalize one normalized SV VCF (one liftover tool's output, or native hg38).

Input must already be through `bcftools norm -f <hg38>` (left-aligned,
shared padding trimmed), so every tool's alleles are in the same canonical
representation. This script then:

- validates REF against the hg38 FASTA (mismatches are rejected, not repaired);
- sets INFO/END from the record itself:
    sequence-resolved   END = POS + len(REF) - 1
    symbolic INS        END = POS
    symbolic DEL/DUP/INV  source POS and END mapped through one chain record;
                        accepted only if the mapped source POS equals the
                        tool's POS (else END_NOT_IN_CHAIN / INVERTED_CHAIN /
                        CHAIN_DOES_NOT_MATCH_TOOL_POS)
                        (native mode: the record's own END is kept)
- tags INFO/LIFTOVER_TOOL=<tool> (tool mode only);
- tags INFO/LIFT_STRAND=+|-|. (tool mode only): strand of the chain, in the
  tool's own chain file, that covers the source POS and the tool's POS
  (see ChainIndex.strand);
- copies CIPOS/CIEND from the source record (tool mode only): they are
  offsets, not coordinates, but CrossMap lifts CIEND like a position.
  On a - lift they are negated and, for intervals, swapped (hg38 POS is
  the source END side).

Reads a VCF from stdin, writes plain VCFs.
"""
import argparse
import bisect
import gzip
import re
import sys
from dataclasses import dataclass, field

import pysam

INTERVAL_TYPES = {'DEL', 'DUP', 'INV'}

_HEADERS = {
    'END': '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant on hg38">',
    'LIFTOVER_TOOL': '##INFO=<ID=LIFTOVER_TOOL,Number=.,Type=String,Description="Liftover tool(s) that produced this record">',
    'LIFT_STRAND': '##INFO=<ID=LIFT_STRAND,Number=1,Type=String,Description="Strand of the chain the record was lifted through (+, -, or . if no chain covers it)">',
    'QC_REJECT_REASON': '##INFO=<ID=QC_REJECT_REASON,Number=1,Type=String,Description="Why the record failed post-liftover QC">',
    'QC_FAILED': '##FILTER=<ID=QC_FAILED,Description="Failed post-liftover QC (REF or END could not be established)">',
}


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def parse_info(info_str):
    d = {}
    if info_str in ('', '.'):
        return d
    for field in info_str.split(';'):
        if '=' in field:
            k, v = field.split('=', 1)
            d[k] = v
        elif field:
            d[field] = True
    return d


def format_info(d):
    if not d:
        return '.'
    return ';'.join(k if v is True else f'{k}={v}' for k, v in d.items())


def first_int(value):
    try:
        return int(str(value).split(',', 1)[0])
    except (TypeError, ValueError):
        return None


def bare_contig(chrom):
    if chrom == 'chrM':
        return 'MT'
    return chrom[3:] if chrom.startswith('chr') else chrom


def is_symbolic(alt):
    return alt.startswith('<') and alt.endswith('>')


@dataclass
class SourceVariant:
    chrom: str
    pos: int
    end: int
    ci: dict = field(default_factory=dict)


def load_source(path):
    """Stamped hg19 source VCF -> {ID: SourceVariant}."""
    variants = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            info = parse_info(parts[7])
            end = first_int(info.get('END'))
            ci = {k: info[k] for k in ('CIPOS', 'CIEND') if k in info}
            variants[parts[2]] = SourceVariant(parts[0], int(parts[1]),
                                               end if end is not None else int(parts[1]), ci)
    return variants


@dataclass
class ChainBlock:
    source_start: int
    source_end: int
    target_start: int


class Chain:
    def __init__(self, score, target_name, target_size, target_strand):
        self.score = score
        self.target_name = target_name
        self.target_size = target_size
        self.target_strand = target_strand
        self.blocks = []
        self.starts = []

    def map_point(self, pos):
        """Map a 1-based source base to a 1-based target base, or None."""
        zero = pos - 1
        i = bisect.bisect_right(self.starts, zero) - 1
        if i < 0:
            return None
        block = self.blocks[i]
        if not block.source_start <= zero < block.source_end:
            return None
        target = block.target_start + zero - block.source_start
        if self.target_strand == '-':
            target = self.target_size - target - 1
        return target + 1

    def covers(self, source_pos, target_pos):
        """True if both 1-based bases fall inside the chain's spans (gaps included)."""
        first, last = self.blocks[0], self.blocks[-1]
        t_start = first.target_start
        t_end = last.target_start + last.source_end - last.source_start
        if self.target_strand == '-':
            t_start, t_end = self.target_size - t_end, self.target_size - t_start
        return (first.source_start < source_pos <= last.source_end
                and t_start < target_pos <= t_end)


class ChainIndex:
    """UCSC-format chain file indexed by source contig (+ strand sources only)."""

    def __init__(self, path):
        self.by_source = {}
        chain = None
        with open_text(path) as fh:
            for line in fh:
                fields = line.split()
                if not fields:
                    continue
                if fields[0] == 'chain':
                    chain = None
                    if fields[4] != '+':
                        continue
                    chain = Chain(int(fields[1]), fields[7], int(fields[8]), fields[9])
                    chain.id = fields[12]
                    s, t = int(fields[5]), int(fields[10])
                    self.by_source.setdefault(bare_contig(fields[2]), []).append(chain)
                    continue
                if chain is None:
                    continue
                size = int(fields[0])
                chain.blocks.append(ChainBlock(s, s + size, t))
                chain.starts.append(s)
                s += size
                t += size
                if len(fields) == 3:
                    s += int(fields[1])
                    t += int(fields[2])

    def lift_point(self, chrom, pos):
        """(target chrom, pos) through the best-scoring chain covering pos, or None."""
        hits = [(c.score, c.target_name, t) for c in self.by_source.get(bare_contig(chrom), [])
                if (t := c.map_point(pos))]
        return max(hits)[1:] if hits else None

    def strand(self, src, target_chrom, target_pos):
        """
        Strand of the chain the record was lifted through, else '.'.
        Candidates are chains whose spans (gaps included) cover the source POS
        and the tool's POS, so an anchor base in a chain gap still gets one.
        A chain with a block on the source POS wins (best score); else the
        innermost span. Not best score overall: UCSC inversions are small
        chains nested in a gap of the large + chain, whose span covers them.
        """
        found = [c for c in self.by_source.get(bare_contig(src.chrom), [])
                 if bare_contig(c.target_name) == bare_contig(target_chrom)
                 and c.covers(src.pos, target_pos)]
        on_block = [c for c in found if c.map_point(src.pos)]
        if on_block:
            return max(on_block, key=lambda c: c.score).target_strand
        if found:
            return min(found, key=lambda c: c.blocks[-1].source_end - c.blocks[0].source_start).target_strand
        return '.'

    def target_end(self, src, target_chrom, target_pos):
        """
        END for a symbolic interval, if one chain maps it onto the tool's POS
        (its left end); else raise with the most specific reason. On an
        inverted chain tools may keep POS at the mapped source POS, which is
        then the interval's right end: rejected as INVERTED_CHAIN, not repaired.
        """
        best, reason = None, 'CHAIN_DOES_NOT_MATCH_TOOL_POS'
        for chain in self.by_source.get(bare_contig(src.chrom), []):
            if bare_contig(chain.target_name) != bare_contig(target_chrom):
                continue
            a, b = chain.map_point(src.pos), chain.map_point(src.end)
            if a is None:
                continue
            if b is None:
                if a == target_pos:
                    reason = 'END_NOT_IN_CHAIN'
            elif min(a, b) == target_pos:
                if best is None or chain.score > best[0]:
                    best = (chain.score, max(a, b))
            elif a == target_pos:
                reason = 'INVERTED_CHAIN'
        if best is None:
            raise ValueError(reason)
        return best[1]


def target_end(parts, info, source, chains):
    pos, ref, alts = int(parts[1]), parts[3], parts[4].split(',')
    svtype = str(info.get('SVTYPE', ''))
    if any(a in ('.', '*') or '[' in a or ']' in a for a in alts):
        raise ValueError('UNSUPPORTED_ALT')
    symbolic = [is_symbolic(a) for a in alts]
    # transanno reverse-complements a symbolic ALT on inverted chains
    # (<DUP:TANDEM> -> XXXXNTAXXXXX)
    if any(not s and not re.fullmatch(r'[ACGTNacgtn]+', a) for s, a in zip(symbolic, alts)):
        raise ValueError('NON_BASE_ALT')
    if not any(symbolic):
        return pos + len(ref) - 1
    if not all(symbolic):
        raise ValueError('MIXED_SYMBOLIC_ALT')
    if svtype == 'INS':
        return pos
    if svtype not in INTERVAL_TYPES:
        raise ValueError('UNSUPPORTED_SVTYPE')
    if chains is None:
        end = first_int(info.get('END'))
        if end is None:
            raise ValueError('END_MISSING')
        return end
    src = source.get(parts[2])
    if src is None:
        raise ValueError('SOURCE_ID_NOT_FOUND')
    return chains.target_end(src, parts[0], pos)


def oriented_ci(ci, strand, svtype):
    """
    Source CIPOS/CIEND for the hg38 record. On a - lift the offsets change
    sign and, for intervals, CIPOS and CIEND trade places (hg38 POS is the
    source END side); a missing one counts as 0,0. INS has one breakpoint.
    """
    if strand != '-' or not ci:
        return dict(ci)

    def flip(value):
        lo, hi = (int(x) for x in value.split(','))
        return f'{-hi},{-lo}'

    if svtype == 'INS':
        return {k: flip(v) for k, v in ci.items()}
    return {'CIPOS': flip(ci.get('CIEND', '0,0')), 'CIEND': flip(ci.get('CIPOS', '0,0'))}


def check_ref(fasta, chrom, pos, ref):
    if chrom not in fasta.references:
        raise ValueError('CONTIG_NOT_IN_HG38')
    observed = fasta.fetch(chrom, pos - 1, pos - 1 + len(ref)).upper()
    if observed != ref.upper():
        raise ValueError('REF_MISMATCH')


def reject(parts, info, reason):
    info['QC_REJECT_REASON'] = re.sub(r'[^A-Za-z0-9_.:-]+', '_', reason)[:200]
    parts[6] = 'QC_FAILED'
    parts[7] = format_info(info)
    return parts


def with_headers(header, tool):
    wanted = ['END', 'QC_REJECT_REASON', 'QC_FAILED'] + (['LIFT_STRAND', 'LIFTOVER_TOOL'] if tool else [])
    present = '\n'.join(header)
    extra = [_HEADERS[k] for k in wanted if f'<ID={k},' not in present]
    if tool and '<ID=LIFTOVER_TOOL,' in present:
        header = [h for h in header if '<ID=LIFTOVER_TOOL,' not in h]
        extra.append(_HEADERS['LIFTOVER_TOOL'])
    return header[:-1] + extra + header[-1:]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--tool', help='Liftover tool name; omit for native hg38 calls')
    parser.add_argument('--source', help='Stamped hg19 source VCF (tool mode)')
    parser.add_argument('--chain', help='Chain used by this tool (tool mode)')
    parser.add_argument('--fasta', required=True, help='hg38 FASTA')
    parser.add_argument('--output', required=True)
    parser.add_argument('--reject', required=True)
    args = parser.parse_args()
    if args.tool and not (args.source and args.chain):
        parser.error('--tool requires --source and --chain')

    source = load_source(args.source) if args.tool else {}
    chains = ChainIndex(args.chain) if args.tool else None
    fasta = pysam.FastaFile(args.fasta)

    counts = {'kept': 0, 'rejected': 0}
    header = []
    with open(args.output, 'w') as out, open(args.reject, 'w') as rej:
        for line in sys.stdin:
            if line.startswith('#'):
                header.append(line.rstrip('\n'))
                if line.startswith('#CHROM'):
                    for fh in (out, rej):
                        fh.write('\n'.join(with_headers(header, args.tool)) + '\n')
                continue
            parts = line.rstrip('\n').split('\t')
            info = parse_info(parts[7])
            try:
                check_ref(fasta, parts[0], int(parts[1]), parts[3])
                end = target_end(parts, info, source, chains)
                if end < int(parts[1]):
                    raise ValueError('END_BEFORE_POS')
            except ValueError as err:
                rej.write('\t'.join(reject(parts, info, str(err))) + '\n')
                counts['rejected'] += 1
                continue
            info['END'] = str(end)
            if args.tool:
                src = source.get(parts[2])
                strand = chains.strand(src, parts[0], int(parts[1])) if src else '.'
                if src:
                    info.update(oriented_ci(src.ci, strand, info.get('SVTYPE')))
                info['LIFT_STRAND'] = strand
                info['LIFTOVER_TOOL'] = args.tool
            parts[7] = format_info(info)
            out.write('\t'.join(parts) + '\n')
            counts['kept'] += 1

    print(f"[{args.tool or 'native'}] finalize: " +
          ', '.join(f'{k}={v}' for k, v in counts.items()), file=sys.stderr)


if __name__ == '__main__':
    main()
