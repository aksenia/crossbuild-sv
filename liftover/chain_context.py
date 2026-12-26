"""Optional hg38 breakpoint context from the reverse assembly chain."""
import bisect
from collections import defaultdict
from functools import cache

from finalize_sv import INTERVAL_TYPES, bare_contig, open_text

FIELDS = ('edge_dist', 'nested', 'inverted', 'fix_alt')


def load_fix_alt(path):
    regions = defaultdict(list)
    with open_text(path) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            chrom, start, end, *_ = line.split()
            regions[bare_contig(chrom)].append((int(start), int(end)))
    return regions


@cache
def chain_context(index, chrom, pos):
    zero = pos - 1
    chains = [c for c in index.by_source.get(bare_contig(chrom), [])
              if c.blocks[0].source_start <= zero < c.blocks[-1].source_end]
    if not chains:
        return dict.fromkeys((*FIELDS[:-1], 'score'), '.')
    hits = [c for c in chains if c.map_point(pos) is not None]
    span = lambda c: c.blocks[-1].source_end - c.blocks[0].source_start
    chain = max(hits, key=lambda c: c.score) if hits else min(chains, key=span)
    i = bisect.bisect_right(chain.starts, zero)
    return dict(edge_dist=min(abs(zero - edge) for block in chain.blocks[max(0, i - 1):i + 1]
                              for edge in (block.source_start, block.source_end - 1)),
                nested=int(any(span(c) > span(chain) for c in chains)),
                inverted=int(chain.target_strand == '-'), score=chain.score)


def annotate(row, side, index, bed):
    if row[f'{side}_pos'] == '.':
        return dict.fromkeys((*FIELDS, 'score'), '.')
    chrom, pos = row[f'{side}_chrom'], row[f'{side}_pos']
    points = [pos]
    if row['nat_svtype' if side == 'nat' else 'src_svtype'] in INTERVAL_TYPES:
        points.append(row[f'{side}_end'])
    contexts = [chain_context(index, chrom, p) for p in points]
    result = dict(contexts[0])  # Keep cached breakpoint results unchanged.
    result['edge_dist'] = min((c['edge_dist'] for c in contexts if c['edge_dist'] != '.'), default='.')
    result['fix_alt'] = int(any(start <= p - 1 < end for p in points
                                for start, end in bed.get(bare_contig(chrom), ()))) if bed is not None else '.'
    return result
