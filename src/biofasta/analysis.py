"""DNA sequence analysis functions: GC content, k-mers, motifs, and 6-frame ORFs."""

from __future__ import annotations

from collections import Counter
from typing import Any

from .parser import SequenceRecord

_COMPLEMENT_TABLE = str.maketrans(
    "ACGTRYKMSWBDHVN",
    "TGCAYRMKSWVHDBN",
)
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
START_CODON = "ATG"


def reverse_complement(sequence: str) -> str:
    """Return the DNA reverse complement preserving IUPAC ambiguity codes."""
    return sequence.upper().translate(_COMPLEMENT_TABLE)[::-1]


def gc_content(sequence: str) -> float:
    """Return GC percentage (0.0-100.0) over unambiguous A/C/G/T bases."""
    seq = sequence.upper()
    atgc = sum(seq.count(b) for b in ("A", "T", "G", "C"))
    if atgc == 0:
        return 0.0
    gc = seq.count("G") + seq.count("C")
    return round((gc / atgc) * 100.0, 2)


def base_counts(sequence: str) -> dict[str, int]:
    """Count A, C, G, T, and ambiguous/N bases."""
    seq = sequence.upper()
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N_other": 0}
    for ch in seq:
        if ch in {"A", "C", "G", "T"}:
            counts[ch] += 1
        else:
            counts["N_other"] += 1
    return counts


def sequence_stats(record: SequenceRecord) -> dict[str, Any]:
    """Compute summary statistics for a single SequenceRecord."""
    counts = base_counts(record.sequence)
    return {
        "id": record.id,
        "length": record.length,
        "gc_percent": gc_content(record.sequence),
        "A": counts["A"],
        "C": counts["C"],
        "G": counts["G"],
        "T": counts["T"],
        "N_other": counts["N_other"],
    }


def kmer_counts(sequence: str, k: int, skip_ambiguous: bool = True) -> Counter[str]:
    """Count overlapping k-mers of length k in a DNA sequence."""
    if k <= 0:
        raise ValueError("k must be a positive integer")
    seq = sequence.upper()
    counter: Counter[str] = Counter()
    for i in range(0, len(seq) - k + 1):
        kmer = seq[i : i + k]
        if skip_ambiguous and any(b not in "ACGT" for b in kmer):
            continue
        counter[kmer] += 1
    return counter


def find_motif(
    sequence: str,
    motif: str,
    both_strands: bool = False,
) -> list[dict[str, Any]]:
    """Find all 1-based overlapping exact occurrences of motif."""
    pattern = motif.upper().strip()
    if not pattern:
        raise ValueError("motif must not be empty")
    seq = sequence.upper()
    hits: list[dict[str, Any]] = []

    start = 0
    while True:
        idx = seq.find(pattern, start)
        if idx == -1:
            break
        hits.append({"strand": "+", "position": idx + 1, "match": pattern})
        start = idx + 1

    if both_strands:
        rc_pattern = reverse_complement(pattern)
        start = 0
        while True:
            idx = seq.find(rc_pattern, start)
            if idx == -1:
                break
            hits.append({"strand": "-", "position": idx + 1, "match": rc_pattern})
            start = idx + 1

    hits.sort(key=lambda h: (h["position"], h["strand"]))
    return hits


def _scan_frame(seq: str, frame: int, strand: str, min_len: int, orig_len: int) -> list[dict[str, Any]]:
    orfs: list[dict[str, Any]] = []
    i = frame
    while i + 3 <= len(seq):
        codon = seq[i : i + 3]
        if codon == START_CODON:
            j = i + 3
            found_stop = False
            while j + 3 <= len(seq):
                stop = seq[j : j + 3]
                if stop in STOP_CODONS:
                    orf_len = (j + 3) - i
                    if orf_len >= min_len:
                        if strand == "+":
                            start_pos = i + 1
                            end_pos = j + 3
                        else:
                            start_pos = orig_len - (j + 3) + 1
                            end_pos = orig_len - i
                        orfs.append(
                            {
                                "strand": strand,
                                "frame": f"{strand}{frame + 1}",
                                "start": start_pos,
                                "end": end_pos,
                                "length_nt": orf_len,
                                "length_aa": (orf_len // 3) - 1,
                                "sequence_preview": seq[i : min(i + 15, j + 3)],
                            }
                        )
                    i = j + 3
                    found_stop = True
                    break
                j += 3
            if not found_stop:
                break
        else:
            i += 3
    return orfs


def find_orfs(sequence: str, min_length_nt: int = 30, both_strands: bool = True) -> list[dict[str, Any]]:
    """Find non-overlapping ATG-to-stop Open Reading Frames across reading frames."""
    if min_length_nt < 6:
        raise ValueError("min_length_nt must be at least 6")
    seq = sequence.upper()
    orfs: list[dict[str, Any]] = []
    for frame in range(3):
        orfs.extend(_scan_frame(seq, frame, "+", min_length_nt, len(seq)))
    if both_strands:
        rc = reverse_complement(seq)
        for frame in range(3):
            orfs.extend(_scan_frame(rc, frame, "-", min_length_nt, len(seq)))
    orfs.sort(key=lambda o: (-o["length_nt"], o["start"], o["strand"]))
    return orfs
