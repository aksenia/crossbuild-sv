# Comparison with native hg38 calls

Runs when `native_vcf` is set in the config (`snake/rules/comparison.smk`,
`liftover/compare_native.py`). The native hg38 calls of the same individual
are the reference: a lifted call is judged by how well it reproduces the
native call, not the other way round.

## Steps

1. **prep_native_vcf**: the native VCF gets the same treatment as the
   source: SVTYPE/PASS filter, same contig subset (in chr naming), ID stamp
   `CHROM_POS_SVTYPE_END` (hg38 coords, `_2`, `_3` on collisions),
   `bcftools norm` + `finalize_sv.py` (REF check, END from the record), hg38
   region flags (CUPs, DISCREPs). Records failing QC go to
   `comparison/native/<s>.qc_rejected.vcf`.
2. **lifted_set**: each tool's normalized hg38 VCF is split into
   `main` (source IDs not REF-changed) and `refchanged` (IDs any tool flagged
   as REF-changed, see `refchanged_ids` in `liftover.smk`).
3. **svdb_link**: `svdb --merge --no_intra` per tool × set, native listed
   first, `--overlap 0.8`, `--data_profile sample` (config `comparison:`).
   SVDB is used **only** to decide which native and lifted calls belong
   together; no SVDB coordinates or statistics are reported.
4. **compare_native**: reads the SVDB clusters, looks every member up in the
   normalized VCFs and writes the two tables below. Links are 1:1: if SVDB puts
   several lifted calls in one native cluster, the closest (same chrom, then
   smallest `|d_pos|+|d_end|`) stays `matched` and the others become
   `lifted_only`. Every unmatched call also gets a `diff_reason` (below).

`tool=union` is not a separate SVDB run; it is derived from the per-tool
links (one SVDB run over the merged set would let a native call join only one
of a source ID's several placements):

- every distinct matched (native, source, placement) from any tool;
- `lifted_only` placements of source IDs that no tool matched;
- `native_only` calls that no tool matched.

### Why a call is unmatched: `diff_reason`

Source and native are two runs of the same caller on the same reads, so an
unmatched call is usually explained by what the other build has nearby.
compare_native looks at the **unfiltered** other-build VCF (config
`input_vcf` / `native_vcf`: any FILTER, any SVTYPE, BND included) within
1 kb of the call; hg19 records are placed on hg38 by lifting their POS
through the UCSC chain. The first reason that applies wins:

| `diff_reason` | meaning |
|---|---|
| `hg38_ref_matches_sample` | lifted-only, `set=refchanged`: `HG38_REF=swap` and the source GT is homozygous for the matching ALT, so both copies match hg38 REF and no native call is expected |
| `ins_length_unknown` | an unmatched INS has another INS in the other build within 25 bp, and either sequence ALT contains N; checked before `near_same_type` |
| `near_same_type` | a PASS call of the same SVTYPE is there, but SVDB did not link it (offset, size, or for INS a different inserted sequence) |
| `filtered_other_build` | a same-SVTYPE call is there, but not PASS |
| `other_type_other_build` | only calls of another SVTYPE (often BND) |
| `no_hg19_sequence` | native-only: nothing nearby, and no chain block covers the locus |
| `none` | nothing within 1 kb |

Both files carry `sample_id` in every row, so a cohort is their
concatenation (e.g. DuckDB
`read_csv('*/comparison/*.metrics.tsv', delim='\t')`).

## `comparison/<sample>.links.tsv.gz`

One row per (tool, set, link). `.` = not applicable / missing.

| Column | Meaning |
|---|---|
| `sample_id`, `tool`, `set` | `tool` ∈ configured tools + `union`; `set` ∈ `main`, `refchanged` |
| `match_class` | `matched` (native + lifted in one SVDB cluster), `native_only`, `lifted_only`. The refchanged set has no `native_only` rows (all native calls are linked against it, so "unmatched" is not meaningful there) |
| `native_id`, `source_id` | stamped IDs: native hg38, source hg19 |
| `n_links` | matched rows: number of distinct source IDs SVDB put in this native call's cluster within (tool, set), before the 1:1 step. >1 = the others were demoted to `lifted_only` |
| `nat_chrom/pos/end/svtype` | native record (normalized) |
| `nat_svlen` | native event size in bp, positive, from the record (allele lengths; SVLEN for symbolic INS; END−POS for symbolic intervals) |
| `nat_gt` | native GT, first sample |
| `nat_precise` | 1 unless INFO/IMPRECISE |
| `nat_cipos`, `nat_ciend` | native CIPOS/CIEND as `lo,hi` (`0,0` if absent) |
| `nat_CUPs`, `nat_DISCREPs` | hg38 region flags of the native call (0/1) |
| `src_chrom/pos/end/svtype/svlen/gt` | hg19 source record |
| `src_CUPs/DISCREPs/CENTEL/SEGDUP` | hg19 region flags of the source call |
| `lift_chrom/pos/end` | the hg38 placement (normalized) of this source ID by this tool |
| `lift_svlen` | event size of the lifted record |
| `tools_same_placement` | tools that put the source ID at exactly this CHROM/POS/END |
| `n_tools_lifted` | tools that lifted this source ID at all (any placement) |
| `n_placements` | distinct CHROM/POS/END placements of this source ID across tools |
| `tools_rejected` | `tool:reason` for tools that did not lift it; reason is the tool's own (CrossMap `Fail(...)`, bcftools/Picard FILTER, transanno `FAILED_REASON`) or `qc:<reason>` from `finalize_sv.py` |
| `lift_CUPs`, `lift_DISCREPs` | hg38 region flags at the lifted placement |
| `HG38_REF` | Shared classification from raw tool placements for REF-changed source IDs (`swap`, `third_allele`, or `undetermined`); `.` for other rows |
| `exact` | 1 if same chrom and `d_pos == d_end == 0` |
| `d_pos`, `d_end` | lifted − native POS / END (same chrom only) |
| `d_svlen` | `lift_svlen − nat_svlen` |
| `recip_overlap` | overlap / longer interval, DEL/DUP/INV only (`.` for INS) |
| `within_ci` | `d_pos` within native CIPOS and `d_end` within CIEND (for precise calls this equals `exact`) |
| `chrom_match`, `svtype_match` | lifted chrom = native chrom; source SVTYPE = native SVTYPE |
| `gt_match` | unphased, allele-sorted source GT = native GT |
| `diff_reason` | unmatched rows only, see above |
| `nearest_dist` | `near_same_type` only: bp from POS to the nearest same-SVTYPE PASS call of the other build |
| `nearest_size_ratio` | `near_same_type` only: smaller / larger event size of the two |
| `closest_tool` | tool(s) whose placement of this source ID is closest to the native call (`|d_pos|+|d_end|`, all tools, ties comma-joined) |
| `svtype`, `size_bin`, `precision` | strata, taken from the native call when present (it is the reference), else from the source call. Size bins: `<50`, `50-100`, `100-500`, `500-1k`, `1k-10k`, `>=10k` |
| `in_region` | 1 if any native, source or lifted region flag is set |
| `lift_strand` | `LIFT_STRAND` of the lifted placement (`+`, `-`, `.` if none or no lifted call) |
| `native_context` | Context at the native hg38 breakpoints; `.` if absent or unassessed |
| `lifted_context` | Context at the lifted hg38 breakpoints, from the merged record of the placement (same key as `lift_strand`); `.` if absent or unassessed |
| `context` | Native context when a native call is present; otherwise lifted context |
| `ins_length` | `known` or `unknown` for INS, taken from the native call when present, otherwise the source call; `.` for other SV types |

### Optional genomic context

Set `regions.giab_context` to the hg38 BED built by
`regions/build_context.sh` (see [plan.md](plan.md), Step 1; needs bedtools,
which is not in the pipeline image). `regions.giab_context_flags` is the
priority manifest `regions/giab_context_flags.tsv`. Optionally set
`regions.giab_context_sizes` for genome fractions: the whole-genome table is
`regions/giab_v3.6_context_sizes.tsv`; leave it unset for a contig subset.

Labels use POS for INS and POS/END for DEL/DUP/INV, including confidence
intervals. Highest priority wins; no hit is `unique`. Unassessed (`.`):
contigs other than chr1-22, X, Y, other SV types, malformed CIs.

Outputs: the three context columns above, `context=<label>` strata in
`metrics.tsv` and `comparison/<sample>.context.tsv`.

## `comparison/<sample>.metrics.tsv`

Long format: `sample_id, tool, set, stratum, metric, value`. Counts are
reported next to every rate so a cohort can pool numerators and denominators
instead of averaging rates.

### `set=all`: liftover yield (no native involved)

Strata: `all`, `svtype=<T>`. Counted over source IDs.

| tool | metric | meaning |
|---|---|---|
| each tool | `source_ids` | filtered source records |
| | `lifted_ids` | in the tool's normalized hg38 output |
| | `tool_rejected_ids` | in the tool's own reject file (`.unmap` / `rejected.vcf`) |
| | `qc_rejected_ids` | lifted by the tool but failed `finalize_sv.py` QC |
| | `unaccounted_ids` | neither lifted nor rejected, should be 0 |
| | `refchanged_flagged_ids` | IDs this tool flagged as REF-changed |
| | `yield` | `lifted_ids / source_ids` |
| `union` | `source_ids`, `lifted_ids`, `yield` | as above, lifted by any tool |
| | `all_tools_agree_ids` | one placement shared by all tools |
| | `multi_placement_ids` | tools disagree on CHROM/POS/END |
| | `refchanged_ids` | IDs routed to the refchanged set |
| | `all_tools_agree_rate` | `all_tools_agree_ids / lifted_ids` |

### `set=main` / `set=refchanged`: agreement with native

Strata: `all`, `svtype=`, `size=`, `precision=`, `region=any|none`,
`svtype` crossed with size bin (e.g. `svtype=DEL|size=1k-10k`), and
`strand=+|-` (lifted calls only: no recall or `native_only_*` metrics) and,
with genomic context, `context=<label>` (assessed rows only). INS rows also
use `ins_length=known|unknown`, where N bases in a sequence ALT mark an
unknown insertion length.

| metric | meaning |
|---|---|
| `lifted_ids` | source IDs in the set (matched or lifted_only) |
| `matched_ids` | source IDs linked to a native call |
| `lifted_only_ids` | source IDs with no native link |
| `native_ids`, `native_matched`, `native_only` | native calls; linked; not linked (main only) |
| `precision` | `matched_ids / lifted_ids` |
| `recall` | `native_matched / native_ids` (main only) |
| `exact_ids`, `exact_rate` | matched IDs with `exact=1`; / `matched_ids` |
| `within_ci_ids`, `within_ci_rate` | matched IDs with `within_ci=1`; / `matched_ids` |
| `gt_match_ids`, `gt_match_rate` | matched IDs with `gt_match=1`; / `matched_ids` |
| `median_abs_d_pos`, `median_abs_d_end` | over matched rows on the same chrom |
| `matched_offset_<bin>` | matched IDs by their smallest `max(|d_pos|, |d_end|)`; bins `0`, `1-10`, `11-100`, `101-1k`, `>1k`, `other_chrom`. Sums to `matched_ids` |
| `native_only_<reason>` | native-only calls by `diff_reason` (main only). Sums to `native_only` |
| `lifted_only_<reason>` | lifted-only IDs by `diff_reason` (first in table order if placements differ). Sums to `lifted_only_ids` |
| `native_only_near_offset_<bin>`, `lifted_only_near_offset_<bin>` | `near_same_type` calls by `nearest_dist`, bins `0` to `101-1k` |

For `set=refchanged`, `lifted_only_hg38_ref_matches_sample` counts unique
lifted-only source IDs classified as `swap`, whose homozygous source GT
uses the matching ALT index (`1/1` or `1|1` for ALT1, `2/2` for ALT2).
Both copies then match hg38 REF. Heterozygous source calls keep their
existing discordance reason.

Large offsets: SVDB links only close, similar calls (DEL/DUP: 0.8 overlap;
INS: within 25 bp, SVLEN ratio 0.9, similar sequence with the `sample`
profile), so a shifted call is usually unmatched with `near_same_type`, not
matched with a large offset. Read
`matched_offset_*` and `*_near_offset_*` together.

Caveats: an ID counts as exact/within-CI if any of its matched rows is; a
stratum taken from the native call can differ from the source call's
(e.g. size bin), so `lifted_ids` per stratum is not a partition of the source.

## `comparison/<sample>.context.tsv`

Only with genomic context. One row per (tool, set, side, context). Each
native call (`side=native`) or lifted placement (`side=lifted`) is counted
once, as matched if any of its rows is matched.

| column | meaning |
|---|---|
| `count_unit` | `native_call` or `lifted_placement` |
| `context` | label, in priority order, then `unique` and `.` |
| `matched_count`, `unmatched_count` | calls of this context with / without a match |
| `matched_total`, `unmatched_total` | same, over all contexts including `.` |
| `matched_share`, `unmatched_share` | count / total |
| `unmatched_vs_matched` | `unmatched_share / matched_share` |
| `genome_fraction` | bp of this context / all bp in the sizes table (`.` without sizes) |
| `unmatched_vs_genome` | `unmatched_share / genome_fraction` |

Unmatched columns are `.` for `set=refchanged`, `side=native` (no
native-only there); ratios are `.` for context `.` or a zero denominator.

## Chain context

With `--hg38-chain`, the comparison annotates hg38 breakpoints using a
reverse hg38-to-hg19 chain. Lookup uses `ChainIndex` from `finalize_sv.py`.
`--fix-alt-bed` optionally adds hg38 fix-patch and ALT placement overlap.

The forward hg19-to-hg38 chain and `LIFT_STRAND` describe the liftover
placement. The reverse hg38-to-hg19 chain describes assembly context at
the hg38 breakpoint. These chains can select different alignments;
reverse-chain orientation does not replace `LIFT_STRAND`.

Columns use `nat_chain_` for native calls and `lift_chain_` for lifted
placements:

| Suffix | Meaning |
|---|---|
| `edge_dist` | Minimum breakpoint distance to a selected chain block's first or last base |
| `nested` | 1 if another chain covering POS has a longer span, otherwise 0 |
| `inverted` | 1 if the chain selected at POS has reverse orientation, otherwise 0 |
| `fix_alt` | 1 if a breakpoint overlaps a fix/ALT interval, otherwise 0; `.` without the BED |
| `score` | Score of the chain selected at POS; columns present only when enabled |

At each breakpoint, select the highest-score chain with a covering
block; otherwise use the innermost covering chain span. INS uses POS;
DEL/DUP/INV use POS and END. Confidence intervals do not widen the
breakpoints. Nesting, inversion and score describe POS.

Fix/ALT overlap uses breakpoint bases, not the interval between them.
BED coordinates are 0-based, half-open.

Without a reverse chain, the eight standard columns are `.` and score
columns are omitted. Missing calls have `.` annotations. Without chain
coverage, edge distance, nesting, inversion and score are `.`; fix/ALT
overlap is assessed independently.

Metrics use native annotations when a native call is present, otherwise
the lifted placement. Strata are `chain_edge=<bin>`,
`chain_nested=0|1`, `chain_inverted=0|1` and `chain_fix_alt=0|1`.
Edge bins are `0`, `1-10`, `11-100`, `101-1k`, `>1k`.

With genomic context, `context=<label>|chain_edge=near|far` uses
near ≤100 bp and far >100 bp. Unassessed values have no stratum.
Scores remain numeric annotations. Counts, rates and cohort pooling
use the existing comparison and aggregation functions.

Report each chain stratum using the share of unmatched calls and the
share of matched calls. For native calls, these are `native_only` in the
stratum divided by total `native_only`, and `matched_native_ids` in the
stratum divided by total `matched_native_ids`. Their ratio measures
enrichment among unmatched calls.

Report `context=<label>|chain_edge=near|far` as unmatched calls divided
by native calls in each crossed stratum. Use counts from the same tool
and set throughout. A ratio with a zero denominator is unassessed.

Chain context identifies associations with unmatched calls. It does not
change matching or assign an expected-absence reason. Edge proximity,
nesting, inversion and fix/ALT overlap are overlapping annotations, so
their counts must not be added as distinct explained calls.

## Same-site insertion pairs

## Insertion pairs with known lengths

DRAGEN can write an insertion it could not assemble through as
`LEFT_SVINSSEQ + NNNNN + RIGHT_SVINSSEQ`, without SVLEN. The unresolved
middle has unknown length, so ALT length is not the insertion length.
These calls receive `ins_length=unknown` and are excluded from length,
motif and sequence-similarity comparisons. The `ins_length_unknown` reason
applies only when another INS is present in the other build within 25 bp.
It is checked before `near_same_type`.

`liftover/insertion_pairs.py` pairs known-length native-only insertions
from `tool=union`, `set=main` with known-length main-set lifted insertions
on the same hg38 chromosome within 25 bp. The shorter insertion must be
70–90% of the longer insertion. The lifted insertion may already be
matched to another native call.

Run the script after comparison, using the prepared native VCF and
normalized per-tool VCFs. Main-set membership excludes REF-changed records.
Truvari is already installed in the pipeline image.

```bash
python3 liftover/insertion_pairs.py \
    --links comparison/HG002.links.tsv.gz \
    --native comparison/native/HG002.hg38.vcf.gz \
    --tool-vcf \
        crossmap=liftover/crossmap/HG002.hg38.vcf.gz \
        bcftools=liftover/bcftools/HG002.hg38.vcf.gz \
        picard=liftover/picard/HG002.hg38.vcf.gz \
        transanno=liftover/transanno/HG002.hg38.vcf.gz \
    --repeats /ref/simpleRepeat.txt.gz \
    --output comparison/HG002.insertion_pairs.tsv
```

The repeat input is the UCSC hg38 `simpleRepeat` table, including its bin
column, rather than a BED file. It can be plain text or gzip-compressed.
Include the tools available in the run in `--tool-vcf`.

The output contains one row per tool, candidate pair and overlapping repeat
annotation. Pairs without a repeat overlap are retained with `.` in the
repeat columns.

| Column | Meaning |
|---|---|
| `tool` | Tool that produced the lifted insertion |
| `native_id`, `source_id` | Stamped native hg38 and source hg19 IDs |
| `chrom`, `pos` | Native hg38 chromosome and 1-based VCF position |
| `lift_pos` | Lifted hg38 position, within 25 bp of the native position |
| `nat_svlen`, `lift_svlen` | Native and lifted insertion lengths in bp |
| `size_ratio` | Shorter insertion length / longer insertion length |
| `d_svlen` | Lifted − native insertion length |
| `native_N`, `lifted_N` | Number of N bases in each extracted insertion sequence; `.` if unavailable |
| `seqsim` | Truvari sequence similarity after shared VCF padding is removed; `.` if either sequence is unavailable |
| `repeat_start`, `repeat_end` | Repeat interval in 0-based, half-open hg38 coordinates |
| `period` | Repeat-unit length in bp |
| `ref_copies` | Repeat copy number in the reference genome |
| `motif` | Repeat sequence from the catalog |
| `delta_copies` | `d_svlen / period` |
| `motif_remainder` | `abs(d_svlen) % period`; 0 means the length difference is a whole number of repeat units |

Repeat overlap is assessed at the VCF anchor:
`repeat_start <= POS−1 < repeat_end`. All overlapping annotations are
retained. Reference copy number describes the reference genome, not the
sample allele.

Sequence similarity is calculated only when both insertions can be
extracted from sequence-resolved alleles. Symbolic, multiallelic and
complex alleles receive `.`. Insertions with N in their sequence ALT are
excluded before length and motif comparisons.

A candidate pair can appear under several tools or repeat annotations.
For counts of distinct native/source pairs, deduplicate by native ID and
source ID. Different tools can give a pair different positions or lengths.
A whole-motif length difference alone does not establish that the calls
represent the same allele. The script writes a separate analysis table;
existing matches and concordance metrics remain unchanged. Results are in
[pilot_results.md](pilot_results.md#step-3-insertions-with-unknown-length).

## Cohort metrics: `liftover/aggregate.py`

Pools the per-sample `metrics.tsv` files into one table of the same long
shape, with `sample_id=cohort` (or `--cohort NAME`) and an extra
`n_samples` column (samples that have that row). Not part of the Snakefile.

```
python3 liftover/aggregate.py --output cohort.metrics.tsv runs/*/comparison/*.metrics.tsv
```

- Counts are summed per (tool, set, stratum, metric).
- Rates (`precision`, `recall`, `exact_rate`, `within_ci_rate`,
  `gt_match_rate`, `yield`, `all_tools_agree_rate`) are recomputed from the
  pooled counts with the formulas above, not averaged.
- `median_abs_d_pos` / `median_abs_d_end` are the median of the per-sample
  medians.
- A `sample_id` seen in two input files is an error (it would double count).


## REF-changed outputs

`classify_refchanged` determines whether hg38 carries a source ALT at
each REF-changed locus. It builds REF and ALT haplotypes from the source
hg19 alleles and their hg19 flanks, then compares them with a local hg38
window at each raw tool placement using edlib HW alignment. The complete
haplotype is aligned with free target ends.

Negative-strand lifts reverse-complement the source haplotypes.
`LIFT_STRAND` comes from the finalized record when available, otherwise
from the tool’s chain. Sequence and event size come from the source
call.

The `refchanged` config section controls the comparison:

| Key | Default | Meaning |
|---|---|---|
| `flank` | 50 | hg19 bases on each side of the source allele |
| `min_margin` | 5 | Minimum edit-distance difference between REF and the best ALT |
| `max_divergence` | 0.2 | Maximum accepted distance relative to source event size, with a minimum allowance of 5 edits |

The hg38 window extends by the longest source allele plus twice the
flank on each side of the placement. Event size is calculated for each
source ALT as the absolute REF/ALT length difference. Equal-length
alleles use the number of mismatching bases, with a minimum of 1. The
largest event size across source ALTs sets the divergence threshold.

If both the REF and best-ALT edit distances exceed `max(5,
max_divergence × event_size)`, the label is `third_allele`. Otherwise,
an identical REF haplotype or a distance margin below `min_margin` gives
`undetermined`. A closer ALT gives `swap`; a closer nonidentical REF
gives `third_allele`.

Symbolic or N-containing alleles, unavailable sequence, unknown strand
and ambiguous ALT matches remain `undetermined`. Each source ID receives
one shared label and matching ALT index. Conflicting placement labels or
ALT indices give `undetermined` and are listed in the disagreement
table.

| File under `liftover/merged/` | Description |
|---|---|
| `<s>.HG38_REF.tsv` | Shared label and matching source ALT index |
| `<s>.HG38_REF.placements.tsv` | Every raw tool placement, REF/ALT lengths, strand, REF/ALT edit distances, label and matching source ALT index |
| `<s>.HG38_REF.disagreements.tsv` | The same columns, only for source IDs with conflicting placements |
| `<s>.HG38_REF.flags.tsv` | Cross-check against bcftools `SWAP` and transanno `REF_CHANGED`, counted once per source ID and tool |
| `<s>.HG38_REF.gt.tsv` | Label counts by source `0/1`, `1/1` and other genotypes |

`ref_len` and `alt_len` are the lengths of the alleles as the tool wrote
them (comma-separated if multiallelic, `.` if symbolic); the sequences
are in the raw tool VCFs.

`d_ref` is the REF haplotype edit distance; `d_alt` is the minimum ALT
haplotype edit distance. `haplotype_edit_distances` lists distances in
source REF, ALT1, ALT2 order; `.` means unassessed. Merged and per-tool
REF-changed comparison records carry `INFO/HG38_REF`.

For the overall expected-absence count, select
`lifted_only_hg38_ref_matches_sample` with `tool=union`,
`set=refchanged` and `stratum=all`. Subtract this count from
`lifted_only_ids` to obtain the remaining lifted-only count.
