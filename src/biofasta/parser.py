"""Streaming FASTA and FASTQ parsers using only the Python standard library."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO

VALID_DNA_BASES = frozenset("ACGTRYKMSWBDHVN")


@dataclass(frozen=True)
class SequenceRecord:
    """Single sequence record parsed from a FASTA or FASTQ file."""

    header: str
    sequence: str
    quality: str | None = None

    @property
    def id(self) -> str:
        return self.header.split()[0] if self.header else ""

    @property
    def length(self) -> int:
        return len(self.sequence)


def _clean_seq(raw: str, record_id: str, strict: bool) -> str:
    seq = "".join(raw.split()).upper()
    if strict:
        invalid = sorted(set(seq) - VALID_DNA_BASES)
        if invalid:
            joined = ", ".join(invalid)
            raise ValueError(f"Record '{record_id}' contains invalid DNA bases: {joined}")
    return seq


def iter_fasta(handle: TextIO, strict: bool = False) -> Iterator[SequenceRecord]:
    """Yield SequenceRecord objects from an open FASTA text stream."""
    header: str | None = None
    chunks: list[str] = []

    for line in handle:
        stripped = line.strip()
        if not stripped or stripped.startswith(";"):
            continue
        if stripped.startswith(">"):
            if header is not None:
                seq = _clean_seq("".join(chunks), header.split()[0], strict)
                yield SequenceRecord(header=header, sequence=seq)
            header = stripped[1:].strip()
            chunks = []
        else:
            if header is None:
                raise ValueError("FASTA sequence data encountered before any '>' header line")
            chunks.append(stripped)

    if header is not None:
        seq = _clean_seq("".join(chunks), header.split()[0], strict)
        yield SequenceRecord(header=header, sequence=seq)


def iter_fastq(handle: TextIO, strict: bool = False) -> Iterator[SequenceRecord]:
    """Yield SequenceRecord objects from an open 4-line FASTQ text stream."""
    while True:
        header_line = handle.readline()
        if not header_line:
            break
        header_line = header_line.strip()
        if not header_line:
            continue
        if not header_line.startswith("@"):
            raise ValueError(f"Expected FASTQ '@' header line, got: {header_line[:40]}")
        seq_line = handle.readline().strip()
        plus_line = handle.readline().strip()
        qual_line = handle.readline().strip()
        if not plus_line.startswith("+"):
            raise ValueError(f"Expected FASTQ '+' separator line for record '{header_line[1:]}'")
        if len(seq_line) != len(qual_line):
            raise ValueError(
                f"FASTQ quality length ({len(qual_line)}) does not match sequence length "
                f"({len(seq_line)}) for record '{header_line[1:]}'"
            )
        header = header_line[1:].strip()
        seq = _clean_seq(seq_line, header.split()[0], strict)
        yield SequenceRecord(header=header, sequence=seq, quality=qual_line)


def iter_records(path: str | Path, strict: bool = False) -> Iterator[SequenceRecord]:
    """Auto-detect FASTA vs FASTQ from file extension or leading character."""
    p = Path(path)
    ext = p.suffix.lower()
    with p.open("r", encoding="utf-8") as handle:
        if ext in {".fq", ".fastq"}:
            yield from iter_fastq(handle, strict=strict)
        elif ext in {".fa", ".fna", ".fasta", ".ffn"}:
            yield from iter_fasta(handle, strict=strict)
        else:
            pos = handle.tell()
            first = ""
            while True:
                line = handle.readline()
                if not line:
                    break
                if line.strip():
                    first = line.strip()
                    break
            handle.seek(pos)
            if first.startswith("@"):
                yield from iter_fastq(handle, strict=strict)
            else:
                yield from iter_fasta(handle, strict=strict)
