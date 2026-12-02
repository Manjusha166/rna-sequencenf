#!/usr/bin/env python3
"""Build a transcript-to-gene table from a GTF annotation.

tximport needs a two-column map from transcript ID to gene ID in order to
aggregate Salmon's transcript-level estimates up to genes. Everything needed is
already in the GTF attribute column.

Deliberately written against the standard library alone: no pandas, no pyranges,
no Bioconductor. The file is a few hundred kilobytes, the work is a single pass,
and a dependency-free script is one less thing to pin in a container.

Usage:
    make_tx2gene.py annotation.gtf.gz -o tx2gene.tsv
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path

# Matches: key "value";   Values may contain spaces, so stop at the closing quote.
ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')

# Features that carry a transcript_id. Using several means the map is still built
# when an annotation lacks explicit "transcript" lines, which some GTFs do.
TRANSCRIPT_FEATURES = {"transcript", "mRNA", "exon"}


def parse_attributes(field: str) -> dict[str, str]:
    """Pull key/value pairs out of a GTF attribute column.

    Later repeats of a key overwrite earlier ones, matching how most GTF readers
    behave. Keys without a quoted value are ignored rather than raising, because
    unquoted flags such as a bare `tag` appear in real annotations.
    """
    return {m.group(1): m.group(2) for m in ATTR_RE.finditer(field)}


def open_maybe_gzip(path: Path):
    """Open a file whether or not it is gzipped, decided by content, not suffix."""
    with open(path, "rb") as probe:
        gzipped = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


def build_tx2gene(path: Path) -> list[tuple[str, str, str]]:
    """Return sorted (transcript_id, gene_id, gene_name) rows.

    Sorting makes the output byte-identical between runs, which is what lets the
    downstream task be cached and the result be compared in a test.
    """
    seen: dict[str, tuple[str, str]] = {}

    with open_maybe_gzip(path) as fh:
        for line_no, line in enumerate(fh, start=1):
            if line.startswith("#") or not line.strip():
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                print(
                    f"warning: line {line_no} has {len(parts)} columns, skipping",
                    file=sys.stderr,
                )
                continue

            if parts[2] not in TRANSCRIPT_FEATURES:
                continue

            attrs = parse_attributes(parts[8])
            tx = attrs.get("transcript_id")
            gene = attrs.get("gene_id")
            if not tx or not gene:
                continue

            # Fall back to the gene ID when no symbol is annotated, so the column
            # is never empty and downstream joins cannot silently drop rows.
            name = attrs.get("gene_name") or gene
            seen.setdefault(tx, (gene, name))

    return sorted((tx, gene, name) for tx, (gene, name) in seen.items())


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("gtf", type=Path, help="GTF annotation, optionally gzipped")
    ap.add_argument("-o", "--output", type=Path, default=Path("tx2gene.tsv"))
    ap.add_argument(
        "--no-header", action="store_true", help="omit the column header row"
    )
    args = ap.parse_args(argv)

    if not args.gtf.exists():
        ap.error(f"no such file: {args.gtf}")

    rows = build_tx2gene(args.gtf)
    if not rows:
        print(f"error: no transcripts found in {args.gtf}", file=sys.stderr)
        return 1

    with open(args.output, "w") as out:
        if not args.no_header:
            out.write("transcript_id\tgene_id\tgene_name\n")
        out.writelines("\t".join(row) + "\n" for row in rows)

    genes = len({r[1] for r in rows})
    print(f"wrote {len(rows)} transcripts across {genes} genes to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
