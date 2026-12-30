"""Command-line entry point for bio-fasta-toolkit."""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from collections import Counter
from typing import Any

from .analysis import find_motif, find_orfs, kmer_counts, sequence_stats
from .parser import iter_records


def _format_table(rows: list[dict[str, Any]]) -> str:
    if not rows:
        return "(no results)"
    cols = list(rows[0].keys())
    widths = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in cols}
    header = " | ".join(c.ljust(widths[c]) for c in cols)
    sep = "-+-".join("-" * widths[c] for c in cols)
    lines = [header, sep]
    for r in rows:
        lines.append(" | ".join(str(r.get(c, "")).ljust(widths[c]) for c in cols))
    return "\n".join(lines)


def _format_csv(rows: list[dict[str, Any]]) -> str:
    if not rows:
        return ""
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().rstrip("\r\n")


def _render(rows: list[dict[str, Any]], fmt: str) -> str:
    if fmt == "json":
        return json.dumps(rows, indent=2)
    if fmt == "csv":
        return _format_csv(rows)
    return _format_table(rows)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="biofasta",
        description="Inspect FASTA/FASTQ sequences: stats, k-mers, motifs, and 6-frame ORFs.",
    )
    sub = p.add_subparsers(dest="command", required=True)

    for name, help_text in [
        ("stats", "Summary length, GC%, and base counts per record"),
        ("kmers", "Most common overlapping k-mers across all records"),
        ("motif", "Find exact motif occurrences (1-based positions)"),
        ("orfs", "Scan reading frames for ATG-to-stop open reading frames"),
    ]:
        sp = sub.add_parser(name, help=help_text)
        sp.add_argument("input", help="Path to FASTA or FASTQ file")
        sp.add_argument("--format", choices=["table", "json", "csv"], default="table")
        sp.add_argument("--strict", action="store_true", help="Fail on unexpected DNA letters")
        if name == "kmers":
            sp.add_argument("-k", type=int, default=4, help="k-mer length (default: 4)")
            sp.add_argument("--top", type=int, default=10, help="Show top N k-mers (default: 10)")
        if name == "motif":
            sp.add_argument("pattern", help="DNA motif to search for")
            sp.add_argument("--both-strands", action="store_true", help="Also search reverse complement")
        if name == "orfs":
            sp.add_argument("--min-len", type=int, default=30, help="Minimum ORF length in nucleotides")
            sp.add_argument("--forward-only", action="store_true", help="Scan forward strand frames only")
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    records = list(iter_records(args.input, strict=args.strict))
    rows: list[dict[str, Any]] = []

    if args.command == "stats":
        rows = [sequence_stats(rec) for rec in records]
    elif args.command == "kmers":
        total: Counter[str] = Counter()
        for rec in records:
            total.update(kmer_counts(rec.sequence, args.k))
        rows = [{"kmer": kmer, "count": count} for kmer, count in total.most_common(args.top)]
    elif args.command == "motif":
        for rec in records:
            for hit in find_motif(rec.sequence, args.pattern, both_strands=args.both_strands):
                rows.append({"id": rec.id, **hit})
    elif args.command == "orfs":
        for rec in records:
            for orf in find_orfs(
                rec.sequence,
                min_length_nt=args.min_len,
                both_strands=not args.forward_only,
            ):
                rows.append({"id": rec.id, **orf})

    sys.stdout.write(_render(rows, args.format) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
