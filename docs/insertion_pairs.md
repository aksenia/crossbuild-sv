# Step 3: Same-site insertions of different length

These results describe the initial same-position analysis, before
unknown-length insertions were excluded. They do not describe the
current known-length analysis.

The analysis tested whether insertions at the same hg38 position could represent
repeat expansions assembled to different lengths. It was first run on HG002
chromosomes 14, 21 and Y, then across the whole genome.

Native-only insertions from the union set were paired with lifted insertions
at the same position. The shorter insertion had to be 70–90% of the longer
insertion. Existing normalized calls and main-set membership were used.
REF-changed records were excluded. Candidate pairs were evaluated without
changing the existing matches.

The UCSC hg38 simpleRepeat catalog provided the motif, repeat period and
reference copy number. Reference copy number describes the reference genome,
not the sample allele. Length differences were tested for whole repeat units.
All overlapping repeat annotations were retained. Inserted sequences were
compared using Truvari 5.3.0 `seqsim` after shared VCF padding was removed.
Symbolic and complex alleles were not assigned a sequence similarity.

The whole-genome comparison contained 232 same-base native-only insertions.
The length filter and pairing identified 158 native calls and 159 candidate
pairs. Each candidate pair was counted once across tools and overlapping
repeat annotations. Of these pairs, 60 overlapped a tandem repeat.
Twenty-one had a length difference equal to a whole number of repeat units
for at least one overlapping repeat.

Sequence comparison was possible for 139 pairs. However, 132 contained
unknown bases (N). Only seven pairs had fully resolved sequences. Two of
these also had whole-motif differences, with repeat periods of 8 and 17 bases
and sequence similarities of 0.9200 and 0.9244, respectively.

These findings support possible repeat-length differences at some loci.
A whole-motif difference alone provides limited evidence, especially for
short repeat periods. Similarity scores involving N bases also require
caution because the inserted sequence is only partly known. The evidence
does not establish that the pairs represent the same allele.
The classification remains `diff_reason=near_same_type`.
Links, matching thresholds and concordance metrics remain unchanged.

The current analysis is implemented in `liftover/insertion_pairs.py`.
