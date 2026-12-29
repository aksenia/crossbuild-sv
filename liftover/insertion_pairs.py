#!/usr/bin/env python3
"""Compare known-length unmatched native and lifted insertions within 25 bp on hg38."""
import argparse, bisect, csv, sys
from collections import defaultdict
from os.path import commonprefix
from compare_native import kv_args, open_text, records, svlen_of, unknown_ins
COLS = ('tool native_id source_id chrom pos nat_svlen lift_svlen size_ratio d_svlen native_N lifted_N '
        'seqsim lift_pos repeat_start repeat_end period ref_copies motif delta_copies motif_remainder').split()

def inserted(r):
    """Extract known inserted sequence; symbolic, multiallelic and complex alleles return None."""
    ref, alt = r['ref'].upper(), r['alt'].upper()
    if alt.startswith('<') or ',' in alt or 'N' in alt:
        return None
    k = len(commonprefix([ref, alt])); ref, alt = ref[k:], alt[k:]
    k = len(commonprefix([ref[::-1], alt[::-1]])); ref, alt = ref[:len(ref) - k], alt[:len(alt) - k]
    return alt if alt and not ref else None

def candidates(links, native, lifted):
    """Compare known-length unmatched native insertions with nearby main-set lifted insertions."""
    import truvari
    allowed, unmatched = defaultdict(set), set()
    for r in (r for r in links if r['set'] == 'main'):
        if r['tool'] == 'union':
            if r['match_class'] == 'native_only' and r['nat_svtype'] == 'INS':
                unmatched.add(r['native_id'])
        elif r['source_id'] != '.':
            allowed[r['tool']].add((r['source_id'], r['lift_chrom'], int(r['lift_pos'])))
    for tool, calls in lifted.items():
        sites = defaultdict(list)
        for r in calls:
            if (r['info'].get('SVTYPE') == 'INS' and not unknown_ins(r)
                    and (r['id'], r['chrom'], r['pos']) in allowed[tool]):
                sites[r['chrom'], r['pos']].append(r)
        for n in (native[i] for i in sorted(unmatched) if not unknown_ins(native[i])):
            a, ns = svlen_of(n), inserted(n)
            nearby = (r for pos in range(n['pos'] - 25, n['pos'] + 26) for r in sites.get((n['chrom'], pos), []))
            for r in nearby:
                b, rs = svlen_of(r), inserted(r)
                if a and b and 0.7 <= min(a, b) / max(a, b) <= 0.9:
                    yield [tool, n['id'], r['id'], n['chrom'], n['pos'], a, b, min(a, b) / max(a, b), b - a,
                           ns.count('N') if ns else '.', rs.count('N') if rs else '.',
                           truvari.seqsim(ns, rs) if ns and rs else '.', r['pos']]

def repeats(path, sites):
    """Find UCSC repeats containing the VCF anchor, where start <= POS-1 < end."""
    hits, pos = defaultdict(list), {c: sorted(p) for c, p in sites.items()}
    with open_text(path) as fh:
        for p in csv.reader(fh, delimiter='\t'):
            pts = pos.get(p[1], [])
            for x in pts[bisect.bisect_right(pts, int(p[2])):bisect.bisect_right(pts, int(p[3]))]:
                hits[p[1], x].append((int(p[2]), int(p[3]), int(p[5]), p[6], p[16]))
    return hits

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for a in 'links native repeats output'.split():
        p.add_argument('--' + a, required=True)
    p.add_argument('--tool-vcf', nargs='+', required=True, help='tool=normalized.vcf.gz')
    args = p.parse_args()
    native = {r['id']: r for r in records(args.native)}
    lifted = {t: records(f) for t, f in kv_args(args.tool_vcf).items()}
    with open_text(args.links) as fh:
        rows = list(candidates(csv.DictReader(fh, delimiter='\t'), native, lifted))
    sites = defaultdict(set)
    for r in rows:
        sites[r[3]].add(r[4])
    catalog = repeats(args.repeats, sites)
    with open(args.output, 'w', newline='') as fh:
        out = csv.writer(fh, delimiter='\t'); out.writerow(COLS)
        for r in rows:
            for h in catalog.get((r[3], r[4])) or [None]:
                out.writerow(r + ([*h, r[8] / h[2], abs(r[8]) % h[2]] if h else ['.'] * 7))
    print(f'{len(rows)} tool-pairs; {len({r[1] for r in rows})} native calls', file=sys.stderr)
