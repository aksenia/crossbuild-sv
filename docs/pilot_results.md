# Pilot results: HG002 whole genome

Status of the pipeline and numbers from the first whole-genome run with the
native comparison. Metric definitions: [comparison.md](comparison.md).

## Setup

| | |
|---|---|
| Sample | HG002 (GIAB) |
| Source calls | DRAGEN 4.4.4 SV, GRCh37 (`human_g1k_v37_decoy`), 21,659 records |
| Native calls | DRAGEN 4.4.4 SV, same FASTQ, hg38 (`HS_hg38_v5`), 24,221 records |
| Filter | PASS, SVTYPE DEL/DUP/INS/INV (BND out of scope); HG002 has no PASS INV |
| Chains | UCSC hg19ToHg38 (CrossMap, bcftools, Picard); transanno minimap2 chain |
| Tools | CrossMap 0.7.3, bcftools 1.22 +liftover, Picard 3.4.0, transanno 0.4.5 |
| Linking | SVDB 2.12.0 (`--overlap 0.8`, profile `sample`), made 1:1 in compare_native.py |
| Pipeline | main at `3200a00`; run on hetzner, in `crossbuild-sv-dev/runs/wg5`, about 2 min |

After filtering: 16,930 source calls, 17,480 native calls.

**Union** = the four tools combined, derived from the per-tool links (no
separate SVDB run). A source call is lifted if any tool lifted it; a native
call is matched if any tool's placement links to it; native-only and
lifted-only mean no tool matched the call.

## Liftover yield (all source calls)

| Tool | Lifted | Yield | Rejected by tool | Rejected by QC | Unaccounted |
|---|---|---|---|---|---|
| CrossMap | 16,890 | 0.998 | 34 | 6 | 0 |
| bcftools | 16,853 | 0.996 | 71 | 6 | 0 |
| Picard | 16,701 | 0.987 | 229 | 0 | 0 |
| transanno | 16,824 | 0.994 | 101 | 5 | 0 |
| Union | 16,910 | 0.999 | | | |

- All four tools agree on one hg38 placement for 90.4% of lifted calls.
- 171 source calls have a reference allele that changed between builds
  (flagged by at least one tool); they form the separate `refchanged` set.

## Agreement with native calls (main set)

| Tool | Precision | Recall | Exact position | Within native CI | GT match |
|---|---|---|---|---|---|
| CrossMap | 0.941 | 0.902 | 0.913 | 0.925 | 0.998 |
| bcftools | 0.945 | 0.903 | 0.988 | 0.999 | 0.998 |
| Picard | 0.944 | 0.900 | 0.989 | 0.999 | 0.998 |
| transanno | 0.945 | 0.902 | 0.988 | 0.999 | 0.998 |
| Union | 0.943 | 0.903 | 0.988 | 0.999 | 0.998 |

CrossMap's lower exact rate comes from truncating the REF of DRAGEN complex
insertions to one base (see [tools.md](tools.md)).

`refchanged` set (union): 171 lifted, 29 matched to a native call
(precision 0.17), all 29 at the exact position.

### By SV type

| SVTYPE | Native calls | Metric | CrossMap | bcftools | Picard | transanno | Union |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DEL | 8,041 | precision | 0.963 | 0.964 | 0.964 | 0.965 | 0.963 |
| | | recall | 0.924 | 0.924 | 0.924 | 0.924 | 0.924 |
| | | exact position | 0.979 | 0.979 | 0.979 | 0.979 | 0.979 |
| INS | 9,252 | precision | 0.924 | 0.930 | 0.927 | 0.930 | 0.927 |
| | | recall | 0.895 | 0.897 | 0.897 | 0.897 | 0.898 |
| | | exact position | 0.856 | 0.998 | 0.998 | 0.998 | 0.998 |
| DUP | 187 | precision | 0.662 | 0.662 | | 0.682 | 0.662 |
| | | recall | 0.241 | 0.241 | 0.000 | 0.241 | 0.241 |
| | | exact position | 0.622 | 0.622 | | 0.622 | 0.622 |

Picard rejects all symbolic DUPs (`IndelStraddlesMultipleIntervals`).

### Recall by type and size

| SVTYPE | Size | Native calls | CrossMap | bcftools | Picard | transanno | Union |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DEL | <50 | 2,111 | 0.949 | 0.949 | 0.949 | 0.950 | 0.950 |
| | 50-100 | 2,120 | 0.946 | 0.946 | 0.946 | 0.946 | 0.946 |
| | 100-500 | 2,588 | 0.934 | 0.934 | 0.934 | 0.933 | 0.934 |
| | 500-1k | 311 | 0.820 | 0.820 | 0.820 | 0.823 | 0.823 |
| | 1k-10k | 812 | 0.858 | 0.858 | 0.857 | 0.855 | 0.858 |
| | >=10k | 99 | 0.545 | 0.535 | 0.535 | 0.535 | 0.545 |
| INS | <50 | 2,018 | 0.946 | 0.951 | 0.951 | 0.950 | 0.952 |
| | 50-100 | 2,462 | 0.929 | 0.931 | 0.931 | 0.931 | 0.932 |
| | 100-500 | 3,923 | 0.882 | 0.882 | 0.882 | 0.882 | 0.882 |
| | 500-1k | 770 | 0.743 | 0.742 | 0.742 | 0.742 | 0.743 |
| | 1k-10k | 79 | 0.696 | 0.696 | 0.696 | 0.683 | 0.696 |
| DUP | 1k-10k | 169 | 0.237 | 0.237 | 0.000 | 0.237 | 0.237 |
| | >=10k | 18 | 0.278 | 0.278 | 0.000 | 0.278 | 0.278 |

## Position offsets of matched calls

Matched calls by `max(|d_pos|, |d_end|)` in bp:

| SVTYPE | Tool | Matched | 0 | 1-10 | 11-100 | 101-1k | >1k | other chrom | Within CI |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all | CrossMap | 15,753 | 14,385 | 1,250 | 100 | 18 | 0 | 0 | 0.924 |
| | bcftools | 15,775 | 15,581 | 153 | 25 | 16 | 0 | 0 | 0.999 |
| | Picard | 15,729 | 15,553 | 142 | 22 | 12 | 0 | 0 | 0.999 |
| | transanno | 15,771 | 15,578 | 152 | 25 | 16 | 0 | 0 | 0.999 |
| | Union | 15,778 | 15,582 | 153 | 25 | 18 | 0 | 0 | 0.999 |
| DEL | CrossMap | 7,432 | 7,275 | 126 | 17 | 14 | 0 | 0 | 0.999 |
| | bcftools | 7,431 | 7,275 | 126 | 17 | 13 | 0 | 0 | 0.999 |
| | Picard | 7,430 | 7,275 | 126 | 17 | 12 | 0 | 0 | 0.999 |
| | transanno | 7,429 | 7,274 | 125 | 17 | 13 | 0 | 0 | 0.999 |
| | Union | 7,434 | 7,276 | 126 | 17 | 15 | 0 | 0 | 0.999 |
| INS | CrossMap | 8,276 | 7,082 | 1,113 | 80 | 1 | 0 | 0 | 0.858 |
| | bcftools | 8,299 | 8,278 | 16 | 5 | 0 | 0 | 0 | 0.999 |
| | Picard | 8,299 | 8,278 | 16 | 5 | 0 | 0 | 0 | 0.999 |
| | transanno | 8,297 | 8,276 | 16 | 5 | 0 | 0 | 0 | 0.999 |
| | Union | 8,299 | 8,278 | 16 | 5 | 0 | 0 | 0 | 0.999 |
| DUP | CrossMap | 45 | 28 | 11 | 3 | 3 | 0 | 0 | 0.956 |
| | bcftools | 45 | 28 | 11 | 3 | 3 | 0 | 0 | 0.956 |
| | transanno | 45 | 28 | 11 | 3 | 3 | 0 | 0 | 0.956 |
| | Union | 45 | 28 | 11 | 3 | 3 | 0 | 0 | 0.956 |

- DEL and DUP offsets are the same for every tool: they are differences
  between the two DRAGEN runs (mostly imprecise calls, 120 of 153 bcftools
  1-10 bp offsets are imprecise DELs), not liftover shifts.
- The only tool effect is CrossMap on INS: 1,113 at 1-10 bp and 80 at
  11-100 bp, from truncating the REF of complex insertions.

Offsets of unmatched calls to the nearest same-type call of the other build
(`near_same_type` only, within 1 kb):

| SVTYPE | Tool | Native-only near | 0 | 1-10 | 11-100 | 101-1k | Lifted-only near | 0 | 1-10 | 11-100 | 101-1k |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all | CrossMap | 535 | 257 | 99 | 69 | 110 | 459 | 277 | 54 | 67 | 61 |
| | bcftools | 519 | 262 | 81 | 66 | 110 | 432 | 251 | 65 | 57 | 59 |
| | Picard | 564 | 293 | 91 | 67 | 113 | 433 | 251 | 66 | 57 | 59 |
| | transanno | 523 | 264 | 82 | 66 | 111 | 430 | 250 | 66 | 56 | 58 |
| | Union | 512 | 257 | 79 | 66 | 110 | 436 | 278 | 40 | 57 | 61 |
| DEL | CrossMap | 103 | 25 | 24 | 10 | 44 | 58 | 13 | 11 | 12 | 22 |
| | bcftools | 104 | 25 | 25 | 10 | 44 | 57 | 13 | 10 | 12 | 22 |
| | Picard | 104 | 25 | 25 | 10 | 44 | 57 | 13 | 10 | 12 | 22 |
| | transanno | 106 | 25 | 26 | 10 | 45 | 57 | 13 | 10 | 12 | 22 |
| | Union | 103 | 25 | 24 | 10 | 44 | 58 | 13 | 11 | 12 | 22 |
| INS | CrossMap | 430 | 232 | 75 | 58 | 65 | 399 | 264 | 43 | 55 | 37 |
| | bcftools | 413 | 237 | 56 | 55 | 65 | 373 | 238 | 55 | 45 | 35 |
| | Picard | 413 | 237 | 56 | 55 | 65 | 376 | 238 | 56 | 45 | 37 |
| | transanno | 415 | 239 | 56 | 55 | 65 | 372 | 237 | 56 | 44 | 35 |
| | Union | 407 | 232 | 55 | 55 | 65 | 376 | 265 | 29 | 45 | 37 |
| DUP | CrossMap | 2 | 0 | 0 | 1 | 1 | 2 | 0 | 0 | 0 | 2 |
| | bcftools | 2 | 0 | 0 | 1 | 1 | 2 | 0 | 0 | 0 | 2 |
| | Picard | 47 | 31 | 10 | 2 | 4 | 0 | 0 | 0 | 0 | 0 |
| | transanno | 2 | 0 | 0 | 1 | 1 | 1 | 0 | 0 | 0 | 1 |
| | Union | 2 | 0 | 0 | 1 | 1 | 2 | 0 | 0 | 0 | 2 |

Picard's 47 native-only DUPs near a same-type hg19 call are the DUPs it
rejected.

## Unmatched calls (main set)

`diff_reason`: what the other build's unfiltered VCF has within 1 kb.

| Native-only | CrossMap | bcftools | Picard | transanno | Union |
| --- | --- | --- | --- | --- | --- |
| near_same_type | 535 | 519 | 564 | 523 | 512 |
| filtered_other_build | 45 | 45 | 45 | 45 | 45 |
| other_type_other_build | 134 | 134 | 134 | 134 | 134 |
| no_hg19_sequence | 542 | 542 | 542 | 541 | 541 |
| none | 465 | 465 | 466 | 466 | 464 |
| **Total** | **1,721** | **1,705** | **1,751** | **1,709** | **1,696** |

| Lifted-only | CrossMap | bcftools | Picard | transanno | Union |
| --- | --- | --- | --- | --- | --- |
| near_same_type | 459 | 432 | 433 | 430 | 436 |
| filtered_other_build | 55 | 53 | 52 | 52 | 55 |
| other_type_other_build | 94 | 91 | 89 | 90 | 95 |
| none | 375 | 345 | 352 | 339 | 375 |
| **Total** | **983** | **921** | **926** | **911** | **961** |

Native-only reasons other than `near_same_type` are identical across tools:
they depend on the hg19 calls, not on liftover. Tools differ only in
`near_same_type`, i.e. calls the tool did not lift or link: Picard +45 (the
rejected DUPs), CrossMap +17 INS compared with bcftools.

Observations (union) from the links table:

- `no_hg19_sequence`: 284 of 541 lie in 29 clusters of 5 or more calls, at
  hg38 centromere and pericentromere models (chr1, 3, 7, 10, 12, 16, 17, 20,
  22, Y). Includes 92 of the 142 native-only DUPs.
- `near_same_type`: 407 of 512 native-only are INS; 232 have an hg19 INS at
  the same base, mostly with a 10-30% different length (SVDB's `sample`
  profile requires SVLEN ratio >= 0.9). Native-only DELs with a same-type
  call 101 bp to 1 kb away mostly differ in size (ratio 0.04-0.8).
- `none`: lower median QUAL than matched calls (588 vs 707), more often
  heterozygous (58% vs 49%) and in flagged regions (21% vs 5%).
- `other_type_other_build`: mostly BND in the other build; 78% heterozygous.
- `filtered_other_build`: median QUAL 322.

## Lift strand (main set)

`LIFT_STRAND` is the strand of the chain each tool lifted through. About
0.3% of calls lift onto an inverted chain segment (`-`):

| Tool | `-` lifted | `-` matched | Precision `-` | Precision `+` |
| --- | --- | --- | --- | --- |
| CrossMap | 52 | 13 | 0.250 | 0.943 |
| bcftools | 46 | 16 | 0.348 | 0.947 |
| Picard | 48 | 15 | 0.313 | 0.946 |
| transanno | 45 | 14 | 0.311 | 0.947 |
| Union | 54 | 17 | 0.315 | 0.945 |

- Of the 37 union lifted-only `-` calls, 29 have no native call within 1 kb
  (`none`), 6 a filtered one, 2 a same-type call nearby. The low precision
  comes from native having no call there, not from shifted placements.
- Matched `-` calls are at the exact position (union 16 of 17). CrossMap:
  8 of 13, the other 4 INS from its REF truncation and 1 DEL.
- `LIFT_STRAND` agrees with the tools' own tags on every record
  (Picard `ReverseComplementedAlleles` 48, transanno `ORIGINAL_STRAND` 52,
  bcftools `FLIP` 53), except one bcftools `FLIP` record tagged `+`: an INS
  whose hg19 anchor base sits in a chain gap, rewritten to a multiallelic
  record (refchanged set). No record is left without a strand.

## REF-changed loci

The source-haplotype classifier was run on HG002 chromosomes 14, 21 and
Y, then whole genome, using the existing raw tool placements and
hg19/hg38 references. All 49 tests passed in the pipeline container.

The placement table records 59 dev and 499 whole-genome raw tool
placements, with REF and best-ALT edit distances. The event-size and
threshold-order corrections leave the observed classification counts
unchanged.

Of the 171 whole-genome REF-changed source IDs, 83 are `swap`, 41 are
`third_allele` and 47 are `undetermined`. Fifty-six swaps have source GT
`1/1`; the other 27 are heterozygous. Six IDs have conflicting placement
labels at different coordinates or strands and remain `undetermined`.
They are listed in `HG002.HG38_REF.disagreements.tsv`.

The 47 undetermined IDs by reason:

| Reason | IDs |
|---|---:|
| REF and ALT distances differ by less than `min_margin` | 24 |
| N in the source ALT (unknown-length INS) | 9 |
| Placements disagree | 6 |
| `d_ref` is 0 | 5 |
| Not assessed (non-ACGT bases in the source REF, flanks or hg38 window) | 3 |

Labels in repeats depend on the flank length. With 200 bp instead of 50 bp
flanks, 11 undetermined IDs become `swap` and 14 swaps become
`third_allele` (160 IDs compared; 11 with alleles over 20 kb left out).
Distances below are `d_ref`/`d_alt`:

| Source ID | 50 bp | 200 bp |
|---|---|---|
| `X_114744009_INS_114744009` | 1/0, `undetermined` | 52/0, `swap` |
| `10_49213835_DEL_49215004` | 11/5, `swap` | 13/31, `third_allele` |

A longer flank is not better throughout: differences between the builds in
the flanks add to both distances and can push them over the threshold. The
default stays at 50 bp.

The expected-absence reason applies to lifted-only swaps whose
homozygous source GT uses the matching ALT index. The counts below use
`set=refchanged`, `stratum=all`.

| Tool | Lifted-only | Expected absences | Remaining lifted-only |
|---|---:|---:|---:|
| CrossMap | 129 | 50 | 79 |
| bcftools | 128 | 50 | 78 |
| Picard | 46 | 17 | 29 |
| transanno | 115 | 44 | 71 |
| Union | 142 | 55 | 87 |

The union retains 171 lifted IDs and 29 matched IDs, with precision
0.1696. Matching, coordinates and concordance rates are unchanged;
expected absences are reported separately. Of the 56 homozygous swaps,
one has a native link and is not counted as an expected absence. On the
dev set, 10 of 18 union lifted-only IDs are expected absences, leaving
8.

## Chain context

Chain context was evaluated on HG002 chromosomes 14, 21 and Y, then
whole genome, using the existing comparison inputs. All 42 chain-context
tests and all 61 tests for the combined implementation passed. The
combined Snakemake comparison rule also completed on both scopes,
reusing upstream outputs. Matching, coordinates and concordance rates
were unchanged.

The whole-genome union main set contains 17,480 native calls: 1,696
unmatched and 15,784 matched. Shares below use those totals as their
denominators. The ratio is unmatched share divided by matched share.

| Annotation | Native calls | Unmatched | Unmatched share | Matched share | Ratio |
|---|---:|---:|---:|---:|---:|
| `chain_edge=0` | 66 | 66 | 3.89% | 0.000% | — |
| `chain_edge=1-10` | 87 | 84 | 4.95% | 0.019% | 260.58 |
| `chain_edge=11-100` | 102 | 97 | 5.72% | 0.032% | 180.55 |
| `chain_edge=101-1k` | 131 | 85 | 5.01% | 0.291% | 17.20 |
| `chain_edge=>1k` | 17,074 | 1,344 | 79.25% | 99.658% | 0.80 |
| `chain_nested=0` | 17,271 | 1,516 | 89.39% | 99.816% | 0.90 |
| `chain_nested=1` | 187 | 158 | 9.32% | 0.184% | 50.70 |
| `chain_inverted=0` | 17,351 | 1,582 | 93.28% | 99.905% | 0.93 |
| `chain_inverted=1` | 107 | 92 | 5.42% | 0.095% | 57.08 |
| `chain_fix_alt=0` | 16,144 | 1,364 | 80.42% | 93.639% | 0.86 |
| `chain_fix_alt=1` | 1,336 | 332 | 19.58% | 6.361% | 3.08 |

Unassessed annotations are omitted from the strata but remain in the
overall matched and unmatched denominators. A dash indicates a zero
matched-share denominator.

Native calls within 100 bp of a block edge are unmatched in 247 of 255
cases (96.86%). Longer spanning chains identify 187 nested calls,
including 158 unmatched calls. These annotations overlap and do not
establish that each unmatched call is caused by an assembly difference.

Crossing genomic context with edge distance separates near (≤100 bp)
from far (>100 bp) calls. Values are unmatched/native calls.

| Genomic context | Near | Far |
|---|---:|---:|
| TR_201to10k | 52/53 | 380/3,719 |
| TR_51to200 | 24/25 | 68/3,359 |
| TR_ge10k | — | 18/38 |
| XY_difficult | 1/1 | 15/104 |
| false_dup | 9/9 | 39/77 |
| gaps | 24/24 | 243/267 |
| hypervariable | 12/12 | 17/112 |
| lowmap_l100 | 24/24 | 151/2,515 |
| satellites | 12/12 | 121/205 |
| segdups | 35/40 | 161/734 |
| unique | 54/55 | 216/6,075 |

In unique context, 54 of 55 near-edge calls are unmatched (98.18%),
compared with 216 of 6,075 far-edge calls (3.56%). A dash means no
native calls in that stratum.

Five unique-context native-only insertions were inspected using adjacent
chain blocks and local hg19/hg38 reference sequence. Coordinates below
are 1-based hg38 positions. Inserted sequence excludes the VCF anchor.

| Locus | INS length (bp) | Reference evidence |
|---|---:|---|
| chr1:13470159 | unknown (290 + N + 229) | 11 bp from a block edge; adjacent reference gaps are 4 bp in both assemblies. This gap does not explain the insertion. |
| chr1:147489693 | 72 | The complete insertion exactly matches the 72-bp hg19 segment absent from hg38 between adjacent blocks. |
| chr1:149920128 | 341 | The complete insertion exactly matches the 341-bp hg19 segment absent from hg38 between adjacent blocks. |
| chr2:171976066 | unknown (451 + N + 564) | Adjacent blocks enclose 8,427 bp present in hg19 and absent from hg38. The left assembled end exactly matches the start of that segment and the right end exactly matches its end. |
| chr2:241805110 | 142 | The complete insertion exactly matches the 142-bp hg19 segment absent from hg38 between adjacent blocks. |

Two of the five are unknown-length insertions (`LEFT + NNNNN + RIGHT`), so
their ALT length is not the insertion length and each assembled end is
compared separately.

In four of the five, the inserted sequence (for chr2:171976066, its two
assembled ends) matches an hg19 segment that is absent from hg38. This
explains why only the native call exists. chr1:13470159 remains
unresolved. This inspection does not change their matching or
`diff_reason`.

Reverse-chain orientation differs from `LIFT_STRAND` in 22 per-tool link
rows, representing 17 distinct source/placement combinations. The
derived union contributes another 15 rows and is excluded below to avoid
counting it as a fifth tool. For reverse-chain orientation, `+` is
non-inverted and `-` is inverted. Placement coordinates are 1-based hg38
POS–END.

| Tool | Set | Source ID | hg38 placement | `LIFT_STRAND` | Reverse-chain orientation |
|---|---|---|---|---|---|
| CrossMap | main | `2_90481871_DEL_90484916` | chr2:87394150–87397195 | - | + |
| CrossMap | main | `2_90478750_DEL_90479028` | chr2:87404035–87404313 | - | + |
| CrossMap | main | `9_43710465_INS_43710465` | chr9:67083506–67083506 | + | - |
| CrossMap | main | `22_16507316_INS_16507316` | chr22:15470645–15470645 | - | + |
| CrossMap | main | `22_16347209_INS_16347240` | chr22:15630754–15630754 | - | + |
| CrossMap | refchanged | `1_149613903_INS_149613903` | chr1:120950577–120950577 | + | - |
| bcftools | main | `9_43710465_INS_43710465` | chr9:67083506–67083506 | + | - |
| bcftools | main | `22_16347209_INS_16347240` | chr22:15630723–15630753 | - | + |
| bcftools | refchanged | `1_149613903_INS_149613903` | chr1:120950588–120950588 | + | - |
| bcftools | refchanged | `14_22578791_INS_22578791` | chr14:22110823–22110834 | + | - |
| bcftools | refchanged | `17_35071989_INS_35071990` | chr17:36715544–36715674 | + | - |
| bcftools | refchanged | `17_35427968_INS_35427968` | chr17:37070986–37070986 | + | - |
| bcftools | refchanged | `X_46810804_INS_46810804` | chrX:46971305–46971553 | + | - |
| Picard | main | `1_144609982_INS_144609982` | chr1:149087268–149087268 | - | + |
| Picard | main | `9_43710465_INS_43710465` | chr9:67083506–67083506 | + | - |
| Picard | main | `22_16347209_INS_16347240` | chr22:15630723–15630753 | - | + |
| Picard | refchanged | `1_149613903_INS_149613903` | chr1:120950577–120950577 | + | - |
| transanno | main | `9_43710465_INS_43710465` | chr9:42103907–42103907 | - | + |
| transanno | main | `14_19552703_DEL_19552749` | chr14:19434949–19434995 | - | + |
| transanno | main | `22_16347209_INS_16347240` | chr22:15630723–15630753 | - | + |
| transanno | refchanged | `17_35071989_INS_35071990` | chr17:36715674–36715674 | + | - |
| transanno | refchanged | `17_35427968_INS_35427968` | chr17:37070676–37071019 | + | - |

The two orientations describe different chain selections. Reverse-chain
orientation does not alter the strand used by liftover or the
source-haplotype classification.

## Insertions with unknown length

DRAGEN can report an insertion it could not assemble through as
`LEFT_SVINSSEQ + NNNNN + RIGHT_SVINSSEQ`, without SVLEN. The five N bases
represent a middle of unknown length. ALT length is therefore not the
insertion length, and these calls are excluded from length, motif and
sequence-similarity comparisons.

The comparison assigns `diff_reason=ins_length_unknown` to an unmatched
INS when another INS is present in the other build within 25 bp and
either sequence ALT contains N. Without that nearby partner, the existing
reason is retained.

### Agreement by insertion length

The whole-genome HG002 union contains 9,252 native insertions. Unknown-length
insertions have a lower match rate than known-length insertions:

| Native insertion length | Calls | Matched | Native-only | Recall |
|---|---:|---:|---:|---:|
| Known | 7,204 | 6,680 | 524 | 0.9273 |
| Unknown | 2,048 | 1,625 | 423 | 0.7935 |

The new reason explains 252 native-only calls: 248 previously labelled
`near_same_type` and four labelled `filtered_other_build`.

### Unmatched calls

The revised whole-genome union counts below cover all SV types in the
main set:

| Reason | Native-only | Lifted-only IDs |
|---|---:|---:|
| `ins_length_unknown` | 252 | 254 |
| `near_same_type` | 264 | 186 |
| `filtered_other_build` | 41 | 51 |
| `other_type_other_build` | 134 | 95 |
| `no_hg19_sequence` | 541 | — |
| `none` | 464 | 375 |
| **Total** | **1,696** | **961** |

Matching, coordinates and concordance rates are unchanged. The new reason
separates unknown-length insertions from the remaining discordance.

### Repeat-length candidates

The repeat analysis used known-length, main-set insertions within 25 bp,
with the shorter insertion measuring 70–90% of the longer insertion.
Unknown-length insertions and REF-changed records were excluded.

| Result | Distinct native/source pairs |
|---|---:|
| Passed position and length filters | 18 |
| Overlapped a tandem repeat | 16 |
| Had a whole-motif length difference | 9 |
| Had extractable sequences for similarity comparison | 12 |
| Had both a whole-motif difference and a sequence comparison | 6 |

The 18 pairs involve 17 native calls. Counts collapse tools and overlapping
repeat annotations by native ID and source ID. Motif and reference copy
number come from the UCSC hg38 `simpleRepeat` catalog; sequence similarity
uses Truvari 5.3.0 after shared VCF padding is removed.

Of the nine pairs with a whole-motif length difference, five qualify only
through a 2 bp repeat unit, where any even length difference passes. Four
pairs have a longer unit (4, 8, 17 and 25 bp) and are the stronger
candidates.

Unknown length explains most of the original same-site discrepancy.
The remaining known-length pairs are candidates for repeat-length
variation, but a whole-motif difference alone does not establish that
they represent the same allele. No additional repeat-specific
`diff_reason` is assigned.

### Validation

The comparison and repeat analysis were run on chromosomes 14, 21 and Y,
then whole genome, using the existing normalized calls and SVDB links.
All 40 tests passed, including the unknown-length and boundary cases.
Existing matching and concordance metrics were preserved.

## Open points

- No hg38 centromere flag yet; `no_hg19_sequence` is the proxy.
- INS at the same site with a different length are counted as unmatched.
- Next steps: [plan.md](plan.md).
