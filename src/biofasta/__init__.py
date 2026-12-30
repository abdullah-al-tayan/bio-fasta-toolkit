"""Lightweight FASTA/FASTQ sequence inspection utilities."""

from .analysis import (
    find_motif,
    find_orfs,
    gc_content,
    kmer_counts,
    reverse_complement,
    sequence_stats,
)
from .parser import SequenceRecord, iter_fasta, iter_fastq, iter_records

__all__ = [
    "SequenceRecord",
    "iter_fasta",
    "iter_fastq",
    "iter_records",
    "gc_content",
    "reverse_complement",
    "kmer_counts",
    "find_motif",
    "find_orfs",
    "sequence_stats",
]
