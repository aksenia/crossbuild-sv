import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import classify_refchanged


class ClassifyRefchangedTest(unittest.TestCase):
    def test_writes_one_fasta_validated_classification_per_id(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            ids = root / "refchanged_ids.tsv"
            ids.write_text("id1\tbcftools\nid2\tpicard\n")

            source = root / "source.vcf.gz"
            with gzip.open(source, "wt") as handle:
                handle.write(
                    "##fileformat=VCFv4.3\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "1\t1\tid1\tA\tC\t.\tPASS\tSVTYPE=DEL\n"
                    "1\t1\tid2\tA\tG\t.\tPASS\tSVTYPE=DEL\n"
                )

            raw = root / "bcftools.raw.vcf.gz"
            with gzip.open(raw, "wt") as handle:
                handle.write(
                    "##fileformat=VCFv4.3\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t2\tid1\tC\t<DEL>\t.\tPASS\tSWAP=none;LIFT_STRAND=+\n"
                )

            fasta = root / "hg38.fa"
            fasta.write_text(">chr1\nACGTACGT\n")
            Path(f"{fasta}.fai").write_text("chr1\t8\t6\t8\t9\n")
            output = root / "merged" / "sample.HG38_REF.tsv"

            argv = [
                "classify_refchanged.py",
                "--ids", str(ids),
                "--source", str(source),
                "--raw", f"bcftools={raw}",
                "--lifted", f"bcftools={raw}",
                "--evidence", str(root / "placements.tsv"),
                "--flag-summary", str(root / "flags.tsv"),
                "--gt-summary", str(root / "gt.tsv"),
                "--disagreements", str(root / "disagreements.tsv"),
                "--hg38-fasta", str(fasta),
                "--output", str(output),
            ]
            with patch.object(sys, "argv", argv):
                classify_refchanged.main()

            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))

            self.assertEqual(
                rows,
                [
                    {"source_id": "id1", "tools": "bcftools", "HG38_REF": "swap"},
                    {"source_id": "id2", "tools": "picard", "HG38_REF": "undetermined"},
                ],
            )

    def test_no_refchanged_ids_writes_header_only_output(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            ids = root / "refchanged_ids.tsv"
            ids.write_text("")
            source = root / "source.vcf"
            source.write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            raw = root / "raw.vcf"
            raw.write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            fasta = root / "hg38.fa"
            fasta.write_text(">chr1\nACGT\n")
            Path(f"{fasta}.fai").write_text("chr1\t4\t6\t4\t5\n")
            output = root / "merged" / "sample.HG38_REF.tsv"

            argv = [
                "classify_refchanged.py",
                "--ids", str(ids),
                "--source", str(source),
                "--raw", f"bcftools={raw}",
                "--lifted", f"bcftools={raw}",
                "--evidence", str(root / "placements.tsv"),
                "--flag-summary", str(root / "flags.tsv"),
                "--gt-summary", str(root / "gt.tsv"),
                "--disagreements", str(root / "disagreements.tsv"),
                "--hg38-fasta", str(fasta),
                "--output", str(output),
            ]
            with patch.object(sys, "argv", argv):
                classify_refchanged.main()

            self.assertEqual(
                output.read_text(),
                "source_id\ttools\tHG38_REF\n",
            )


if __name__ == "__main__":
    unittest.main()
