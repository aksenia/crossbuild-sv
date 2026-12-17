#!/usr/bin/env python3
"""Audit unmatched same-site INS against main-set lifted calls; no matching changes."""
import argparse
import bisect
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'liftover'))
from compare_native import kv_args, open_text, records, svlen_of


def inserted(r):
    """Remove shared VCF padding; symbolic and complex alleles are unassessed; retain N padding."""
    ref, alt = r['ref'].upper(), r['alt'].upper()
    if alt.startswith('<') or ',' in alt:
        return None
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return alt if not ref and alt else None


def candidates(links, native, lifted):
    """Use upstream main-set membership and unmatched labels; retain all same-site alternatives."""
    allowed, unmatched = defaultdict(set), set()
    for r in links:
        if r['set'] != 'main':
            continue
        if r['tool'] == 'union':
            if r['match_class'] == 'native_only' and r['nat_svtype'] == 'INS':
                unmatched.add(r['native_id'])
        elif r['source_id'] != '.':
            allowed[r['tool']].add((r['source_id'], r['lift_chrom'], int(r['lift_pos'])))
    for tool, calls in lifted.items():
        sites = defaultdict(list)
        for r in calls:
            if r['info'].get('SVTYPE') == 'INS' and (r['id'], r['chrom'], r['pos']) in allowed[tool]:
                sites[r['chrom'], r['pos']].append(r)
        for nid in sorted(unmatched):
            n = native[nid]
            for r in sites[n['chrom'], n['pos']]:
                a, b = svlen_of(n), svlen_of(r)
                if a and b and 0.7 <= min(a, b) / max(a, b) <= 0.9:
                    yield tool, n, r


def repeats(path, sites):
    """UCSC simpleRepeat table (0-based half-open); retain every overlapping repeat."""
    hits = defaultdict(list)
    positions = {chrom: sorted(pos) for chrom, pos in sites.items()}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip().split('\t')
            chrom, start, end = p[1], int(p[2]), int(p[3])
            points = positions.get(chrom, [])
            # VCF POS is 1-based: start <= POS-1 < end.
            for pos in points[bisect.bisect_right(points, start):bisect.bisect_right(points, end)]:
                hits[chrom, pos].append((start, end, int(p[5]), p[6], p[16]))
    return hits


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--links', required=True)
    p.add_argument('--native', required=True)
    p.add_argument('--tool-vcf', nargs='+', required=True, help='tool=normalized.vcf.gz')
    p.add_argument('--repeats', required=True, help='hg38 UCSC simpleRepeat.txt.gz')
    p.add_argument('--output', required=True)
    args = p.parse_args()
    import truvari  # pinned in the pipeline image
    native = {r['id']: r for r in records(args.native)}
    lifted = {t: records(f) for t, f in kv_args(args.tool_vcf).items()}
    with open_text(args.links) as fh:
        pairs = list(candidates(csv.DictReader(fh, delimiter='\t'), native, lifted))
    sites = defaultdict(set)
    for _, n, _ in pairs:
        sites[n['chrom']].add(n['pos'])
    catalog = repeats(args.repeats, sites)
    columns = 'tool native_id source_id chrom pos nat_svlen lift_svlen size_ratio d_svlen native_N lifted_N seqsim repeat_start repeat_end period ref_copies motif delta_copies motif_remainder'.split()
    with open(args.output, 'w') as fh:
        out = csv.writer(fh, delimiter='\t')
        out.writerow(columns)
        for tool, n, r in pairs:
            a, b = svlen_of(n), svlen_of(r)
            ns, rs = inserted(n), inserted(r)
            sim = truvari.seqsim(ns, rs) if ns and rs else '.'
            base = [tool, n['id'], r['id'], n['chrom'], n['pos'], a, b,
                    min(a, b) / max(a, b), b - a,
                    ns.count('N') if ns else '.', rs.count('N') if rs else '.', sim]
            for start, end, period, copies, motif in catalog.get((n['chrom'], n['pos']), []):
                out.writerow(base + [start, end, period, copies, motif,
                                     (b - a) / period, abs(b - a) % period])
            if not catalog.get((n['chrom'], n['pos'])):
                out.writerow(base + ['.'] * 7)
    print(f'{len(pairs)} tool-pairs; {len({n["id"] for _, n, _ in pairs})} native calls', file=sys.stderr)


if __name__ == '__main__':
    main()
