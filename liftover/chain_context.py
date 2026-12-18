#!/usr/bin/env python3
"""Annotate comparison links and metrics using matching hg38-to-hg19 chain/net."""
import argparse
import bisect
import csv
import gzip
import pysam
from functools import cache
from compare_native import INTERVAL_TYPES, comparison_metrics, offset_bin
from finalize_sv import ChainIndex, bare_contig, open_text

FIELDS = ('edge_dist', 'gap_dist', 'score', 'inverted', 'secondary', 'fix_alt')

def load_index(chain_path, net_path):
    index = ChainIndex(chain_path)
    chains = {c.id: c for group in index.by_source.values() for c in group}
    for chain in chains.values():
        chain.fills = []
        chain.edges = sorted({p for b in chain.blocks for p in (b.source_start, b.source_end - 1)})
        chain.gaps = [(a.source_end, b.source_start) for a, b in zip(chain.blocks, chain.blocks[1:])
                      if a.source_end != b.source_start or
                      a.target_start + a.source_end - a.source_start != b.target_start]
    with open_text(net_path) as net:
        for line in net:
            f = line.split()
            if f and f[0] == 'fill':
                chains[f[f.index('id') + 1]].fills.append(
                    (int(f[1]), int(f[1]) + int(f[2]), len(line) - len(line.lstrip()) > 1))
    return index

@cache
def chain_context(index, chrom, pos):
    zero = pos - 1
    chains = [c for c in index.by_source.get(bare_contig(chrom), [])
              if c.blocks[0].source_start <= zero < c.blocks[-1].source_end]
    if not chains:
        return dict.fromkeys(FIELDS[:-1], '.')
    hits = [c for c in chains if c.map_point(pos) is not None]
    chain = (max(hits, key=lambda c: c.score) if hits else
             min(chains, key=lambda c: c.blocks[-1].source_end - c.blocks[0].source_start))
    i = bisect.bisect_left(chain.edges, zero)
    j = bisect.bisect_right(chain.gaps, (zero, float('inf')))
    return dict(edge_dist=min(abs(zero - e) for e in chain.edges[max(0, i - 1):i + 1]),
                gap_dist=min((max(a - zero, zero - max(a, b - 1), 0)
                              for a, b in chain.gaps[max(0, j - 1):j + 1]), default='.'),
                score=chain.score, inverted=int(chain.target_strand == '-'),
                secondary=next((int(s) for a, b, s in chain.fills if a <= zero < b), '.'))

def annotate(row, side, index, bed):
    if row[f'{side}_pos'] == '.':
        return dict.fromkeys(FIELDS, '.')
    chrom, pos = row[f'{side}_chrom'], int(row[f'{side}_pos'])
    end = int(row[f'{side}_end']) if row['nat_svtype' if side == 'nat' else 'src_svtype'] in INTERVAL_TYPES else pos
    contexts = [chain_context(index, chrom, p) for p in (pos, end)]
    result = dict(contexts[0])  # Keep cached breakpoint results unchanged.
    for field in ('edge_dist', 'gap_dist'):
        result[field] = min((c[field] for c in contexts if c[field] != '.'), default='.')
    result['fix_alt'] = int(chrom in bed.contigs and any(bed.fetch(chrom, pos - 1, end)))
    return result

def chain_strata(row):
    side = 'nat' if row['native_id'] != '.' else 'lift'
    for field in FIELDS:
        value = row[f'{side}_chain_{field}']
        if value != '.' and field != 'score':
            yield f'chain_{field}={offset_bin(value) if field.endswith("dist") else value}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('links', 'chain', 'net', 'fix-alt-bed', 'output', 'metrics', 'output-metrics'):
        parser.add_argument(f'--{option}', required=True)
    args = parser.parse_args()
    index = load_index(args.chain, args.net)
    with open_text(args.links) as source, pysam.TabixFile(args.fix_alt_bed) as bed, gzip.open(args.output, 'wt') as output:
        reader = csv.DictReader(source, delimiter='\t')
        fields = reader.fieldnames + [f'{s}_chain_{f}' for s in ('nat', 'lift') for f in FIELDS]
        rows = list(reader)
        writer = csv.DictWriter(output, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in rows:
            for side in ('nat', 'lift'):
                row.update({f'{side}_chain_{k}': v for k, v in annotate(row, side, index, bed).items()})
            writer.writerow(row)
            for key in ('exact', 'within_ci', 'gt_match', 'd_pos', 'd_end', 'nearest_dist'):
                row[key] = int(row[key]) if row[key] != '.' else '.'
    with open(args.metrics) as source, open(args.output_metrics, 'w') as output:
        output.write(source.read())
        for tool, set_, stratum, metric, value in comparison_metrics(rows, chain_strata):
            output.write('\t'.join(map(str, (rows[0]['sample_id'], tool, set_, stratum, metric, value))) + '\n')

if __name__ == '__main__':
    main()
