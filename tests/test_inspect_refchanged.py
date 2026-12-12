import tempfile
import unittest
from pathlib import Path

from scripts.inspect_refchanged import IndexedFasta, allele_relation, classification_rows


class InspectRefchangedTest(unittest.TestCase):
    def test_orientation_is_explicit(self):
        source = {"ref": "A", "alt": "C"}
        self.assertEqual(allele_relation(source, "G", "-"), "swap")
        self.assertEqual(allele_relation(source, "G", "+"), "third_allele")
        self.assertEqual(allele_relation(source, "T", "-"), "undetermined")
        self.assertEqual(allele_relation(source, "C", "."), "undetermined")

    def test_symbolic_and_ambiguous_alleles_are_undetermined(self):
        self.assertEqual(allele_relation({"ref": "A", "alt": "<DEL>"}, "C"), "undetermined")
        self.assertEqual(allele_relation({"ref": "A", "alt": "C"}, "N"), "undetermined")

    def test_uses_retained_placements_and_lists_disagreement(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "hg38.fa"
            path.write_text(">chr1\nACGT\n")
            Path(str(path) + ".fai").write_text("chr1\t4\t6\t4\t5\n")
            source = {"id1": [{"ref": "A", "alt": "C", "gt": "1/1"}]}
            record = dict(ref="C", alt="A", chrom="chr1", pos="2", info={"LIFT_STRAND": "+"})
            data = {"bcftools": {"retained": {"id1": [record]}}}
            fasta = IndexedFasta(str(path))
            try:
                evidence = []
                rows = classification_rows(["id1"], {"id1": {"bcftools"}}, source, data, fasta, evidence)
                self.assertEqual(rows[0]["HG38_REF"], "swap")
                self.assertEqual(evidence[0]["ref_matches_fasta"], 1)
                data["picard"] = {"retained": {"id1": [dict(record, ref="G", pos="3")]}}
                rows = classification_rows(["id1"], {"id1": {"bcftools"}}, source, data, fasta)
                self.assertEqual(rows[0]["HG38_REF"], "undetermined")
            finally:
                fasta.close()

    def test_missing_placement_is_undetermined(self):
        rows = classification_rows(["id1"], {"id1": {"picard"}},
                                   {"id1": [{"ref": "A", "alt": "C"}]}, {}, None)
        self.assertEqual(rows[0]["HG38_REF"], "undetermined")
