# bio-fasta-toolkit

Small command-line tool written in Python (standard library only) for inspecting FASTA and FASTQ files. I built this while starting my BSc in Artificial Intelligence to practice writing clean biological data parsers before moving toward bioinformatics coursework.

## Features

- Streaming FASTA and FASTQ parser (multi-line sequences, comment skipping, optional `--strict` IUPAC base validation).
- Per-record stats: length, GC percentage (ignoring ambiguous `N`/IUPAC letters), and A/C/G/T/other counts.
- Overlapping k-mer frequency counts across one or more records.
- Exact motif search on the forward strand or both strands (`--both-strands`), using 1-based positions.
- Six-frame Open Reading Frame (ORF) scan from `ATG` to `TAA`/`TAG`/`TGA`.
- Output as plain ASCII table, JSON, or CSV.

## Quick start

Requires Python 3.10 or newer. No external packages needed.

```bash
PYTHONPATH=src python3 -m biofasta stats data/sample_ecoli_snippet.fasta
PYTHONPATH=src python3 -m biofasta kmers data/sample_ecoli_snippet.fasta -k 4 --top 10
PYTHONPATH=src python3 -m biofasta motif data/sample_ecoli_snippet.fasta GAATTC --both-strands
PYTHONPATH=src python3 -m biofasta orfs data/sample_ecoli_snippet.fasta --min-len 30 --format json
```

On Windows PowerShell:

```powershell
$env:PYTHONPATH = "src"
python -m biofasta stats data\sample_ecoli_snippet.fasta
```

## Project layout

- `src/biofasta/parser.py`: streaming FASTA/FASTQ readers and `SequenceRecord` dataclass.
- `src/biofasta/analysis.py`: GC content, reverse complement, k-mers, motif matching, and ORF scanning.
- `src/biofasta/cli.py`: `argparse` CLI and table/JSON/CSV formatting.
- `data/sample_ecoli_snippet.fasta`: small synthetic example file (not real patient or sequencing data).
- `tests/test_biofasta.py`: `unittest` checks covering parser edge cases, analysis math, and CLI output.

## Running tests

```bash
python3 -m unittest discover -s tests -v
```

## Known limitations and lessons learned

- FASTQ parsing expects standard 4-line records; wrapped multi-line FASTQ files are not supported yet.
- ORF scanning currently stops at the first in-frame `TAA`/`TAG`/`TGA` codon and does not handle nested internal start codons (`ATG` inside another ORF).
- `gc_content` divides by unambiguous `A/C/G/T` count rather than total length after I noticed ambiguous `N` runs were dragging GC% down artificially.
- Next steps: optional amino-acid translation using the standard codon table and gzip-compressed `.fasta.gz` reading.
