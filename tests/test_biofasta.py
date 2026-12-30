"""Unit tests for biofasta parser, analysis functions, and CLI."""

from __future__ import annotations

import io
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from biofasta.analysis import find_motif, find_orfs, gc_content, kmer_counts, reverse_complement
from biofasta.cli import main as cli_main
from biofasta.parser import iter_fasta, iter_fastq


class TestParser(unittest.TestCase):
    def test_iter_fasta_multiline_and_comments(self) -> None:
        raw = "; comment line\n>r1 test desc\natgc\nggta\n>r2 second\nccaa\n"
        recs = list(iter_fasta(io.StringIO(raw)))
        self.assertEqual(len(recs), 2)
        self.assertEqual(recs[0].id, "r1")
        self.assertEqual(recs[0].sequence, "ATGCGGTA")
        self.assertEqual(recs[1].sequence, "CCAA")

    def test_iter_fasta_strict_rejects_bad_base(self) -> None:
        raw = ">bad\nATGXZ\n"
        with self.assertRaises(ValueError):
            list(iter_fasta(io.StringIO(raw), strict=True))

    def test_iter_fastq_valid(self) -> None:
        raw = "@read1 info\nACGT\n+\nIIII\n"
        recs = list(iter_fastq(io.StringIO(raw)))
        self.assertEqual(len(recs), 1)
        self.assertEqual(recs[0].quality, "IIII")

    def test_iter_fastq_mismatched_quality_length(self) -> None:
        raw = "@read1\nACGT\n+\nII\n"
        with self.assertRaises(ValueError):
            list(iter_fastq(io.StringIO(raw)))


class TestAnalysis(unittest.TestCase):
    def test_reverse_complement(self) -> None:
        self.assertEqual(reverse_complement("AACGTT"), "AACGTT")
        self.assertEqual(reverse_complement("ATGCN"), "NGCAT")

    def test_gc_content_ignores_ambiguous(self) -> None:
        self.assertEqual(gc_content("GGCCNNNN"), 100.0)
        self.assertEqual(gc_content("NNNN"), 0.0)
        self.assertEqual(gc_content("ACGT"), 50.0)

    def test_kmer_counts_skips_ambiguous(self) -> None:
        counts = kmer_counts("ATGNATG", k=3)
        self.assertEqual(counts["ATG"], 2)
        self.assertNotIn("TGN", counts)

    def test_find_motif_overlapping_and_both_strands(self) -> None:
        hits = find_motif("AAAA", "AA")
        self.assertEqual([h["position"] for h in hits], [1, 2, 3])
        rc_hits = find_motif("GAATTC", "GAATTC", both_strands=True)
        self.assertEqual(len(rc_hits), 2)

    def test_find_orfs_forward_and_reverse(self) -> None:
        seq = "ATG" + "GCC" * 9 + "TAA"  # 33 nt forward ORF
        orfs = find_orfs(seq, min_length_nt=30, both_strands=False)
        self.assertEqual(len(orfs), 1)
        self.assertEqual(orfs[0]["start"], 1)
        self.assertEqual(orfs[0]["end"], 33)
        self.assertEqual(orfs[0]["length_aa"], 10)

        rc_seq = reverse_complement(seq)
        rc_orfs = find_orfs(rc_seq, min_length_nt=30, both_strands=True)
        self.assertTrue(any(o["strand"] == "-" and o["length_nt"] == 33 for o in rc_orfs))


class TestCLI(unittest.TestCase):
    def test_cli_stats_json(self) -> None:
        sample = str(ROOT / "data" / "sample_ecoli_snippet.fasta")
        buf = io.StringIO()
        old = sys.stdout
        try:
            sys.stdout = buf
            rc = cli_main(["stats", sample, "--format", "json"])
        finally:
            sys.stdout = old
        self.assertEqual(rc, 0)
        data = json.loads(buf.getvalue())
        self.assertEqual(len(data), 3)
        self.assertEqual(data[0]["id"], "seq1")


if __name__ == "__main__":
    unittest.main()
