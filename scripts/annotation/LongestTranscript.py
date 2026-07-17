#!/usr/bin/env python3
"""
Select one representative protein-coding transcript per gene from a GTF file.

Selection rule
--------------
1. Sum the lengths of all CDS records belonging to each transcript.
2. For each gene, select the transcript with the largest cumulative CDS length.
3. If several transcripts have the same cumulative CDS length, select the
   lexicographically smallest transcript_id to make the result deterministic.
4. Genes without a transcript containing CDS records are not written.

Input/output interface is unchanged from the original script:

    python LongestTranscript.py input.gtf output.bed output.gtf

Outputs
-------
* BED6: one record for the selected transcript of each gene.
* GTF: selected gene records and all records associated with the selected
  transcripts, while preserving the original input order and comment lines.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple


TRANSCRIPT_FEATURES = {"transcript", "mRNA"}


@dataclass
class TranscriptLocation:
    """Genomic location used to produce a BED6 record."""

    chrom: str
    start: int  # GTF coordinate: 1-based inclusive
    end: int    # GTF coordinate: 1-based inclusive
    strand: str

    def extend(self, chrom: str, start: int, end: int, strand: str) -> None:
        """Expand the stored span using a transcript-associated feature."""
        if self.chrom != chrom:
            raise ValueError(
                f"A transcript occurs on multiple chromosomes: "
                f"{self.chrom!r} and {chrom!r}"
            )
        if self.strand not in {"+", "-"} and strand in {"+", "-"}:
            self.strand = strand
        self.start = min(self.start, start)
        self.end = max(self.end, end)


def parse_attributes(attributes_str: str) -> Dict[str, str]:
    """Parse the ninth column of a conventional GTF record.

    Expected examples::

        gene_id "GENE1"; transcript_id "TX1"; gene_name "ABC";

    Unquoted values are also accepted for portability.
    """
    attributes: Dict[str, str] = {}

    for raw_attribute in attributes_str.strip().split(";"):
        raw_attribute = raw_attribute.strip()
        if not raw_attribute:
            continue

        parts = raw_attribute.split(None, 1)
        if len(parts) != 2:
            continue

        key, value = parts
        value = value.strip()
        if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
            value = value[1:-1]
        attributes[key] = value

    return attributes


def parse_gtf_record(
    line: str,
    line_number: int,
) -> Optional[Tuple[List[str], Dict[str, str]]]:
    """Parse one non-comment GTF line.

    Blank and malformed records are ignored with a warning. Invalid genomic
    coordinates are treated as errors because they can change CDS lengths.
    """
    stripped = line.rstrip("\n\r")
    if not stripped:
        return None

    fields = stripped.split("\t")
    if len(fields) != 9:
        print(
            f"WARNING: skipping line {line_number}: expected 9 columns, "
            f"found {len(fields)}",
            file=sys.stderr,
        )
        return None

    try:
        start = int(fields[3])
        end = int(fields[4])
    except ValueError as exc:
        raise ValueError(
            f"Line {line_number} has non-integer coordinates: "
            f"start={fields[3]!r}, end={fields[4]!r}"
        ) from exc

    if start < 1 or end < start:
        raise ValueError(
            f"Line {line_number} has invalid coordinates: start={start}, end={end}"
        )

    attributes = parse_attributes(fields[8])
    return fields, attributes


def scan_gtf(
    gtf_file: Path,
) -> Tuple[
    Dict[str, Set[str]],
    Dict[str, int],
    Dict[str, TranscriptLocation],
]:
    """Collect gene-transcript relationships, CDS lengths and locations."""
    gene_to_transcripts: Dict[str, Set[str]] = defaultdict(set)
    cds_lengths: Dict[str, int] = defaultdict(int)
    transcript_locations: Dict[str, TranscriptLocation] = {}

    with gtf_file.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("#") or not line.strip():
                continue

            parsed = parse_gtf_record(line, line_number)
            if parsed is None:
                continue

            fields, attributes = parsed
            chrom = fields[0]
            feature = fields[2]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]
            gene_id = attributes.get("gene_id", "")
            transcript_id = attributes.get("transcript_id", "")

            # Register every transcript-associated feature. This also provides
            # a robust fallback span when an explicit transcript record is absent.
            if gene_id and transcript_id:
                gene_to_transcripts[gene_id].add(transcript_id)

                if transcript_id not in transcript_locations:
                    transcript_locations[transcript_id] = TranscriptLocation(
                        chrom=chrom,
                        start=start,
                        end=end,
                        strand=strand,
                    )
                else:
                    transcript_locations[transcript_id].extend(
                        chrom=chrom,
                        start=start,
                        end=end,
                        strand=strand,
                    )

            # An explicit transcript record should define the BED span. Replace
            # the fallback child-feature span when such a record is encountered.
            if feature in TRANSCRIPT_FEATURES and gene_id and transcript_id:
                transcript_locations[transcript_id] = TranscriptLocation(
                    chrom=chrom,
                    start=start,
                    end=end,
                    strand=strand,
                )

            if feature == "CDS" and transcript_id:
                cds_lengths[transcript_id] += end - start + 1

    return gene_to_transcripts, cds_lengths, transcript_locations


def select_longest_cds_transcripts(
    gene_to_transcripts: Dict[str, Set[str]],
    cds_lengths: Dict[str, int],
) -> Dict[str, str]:
    """Select the longest-CDS transcript for every protein-coding gene."""
    selected: Dict[str, str] = {}

    for gene_id in sorted(gene_to_transcripts):
        candidates = [
            transcript_id
            for transcript_id in gene_to_transcripts[gene_id]
            if cds_lengths.get(transcript_id, 0) > 0
        ]

        if not candidates:
            continue

        # Equivalent to the Perl script:
        #   primary key: cumulative CDS length, descending
        #   tie-breaker: transcript_id, ascending
        selected[gene_id] = min(
            candidates,
            key=lambda transcript_id: (
                -cds_lengths[transcript_id],
                transcript_id,
            ),
        )

    return selected


def write_bed6(
    selected: Dict[str, str],
    transcript_locations: Dict[str, TranscriptLocation],
    bed_file: Path,
) -> None:
    """Write selected transcript locations in standard BED6 format."""
    with bed_file.open("w", encoding="utf-8", newline="\n") as handle:
        for gene_id in sorted(selected):
            transcript_id = selected[gene_id]
            location = transcript_locations.get(transcript_id)
            if location is None:
                raise ValueError(
                    f"No genomic location was found for selected transcript "
                    f"{transcript_id!r} of gene {gene_id!r}"
                )

            # GTF is 1-based inclusive; BED is 0-based, half-open.
            bed_start = location.start - 1
            bed_end = location.end
            strand = location.strand if location.strand in {"+", "-"} else "."

            handle.write(
                "\t".join(
                    [
                        location.chrom,
                        str(bed_start),
                        str(bed_end),
                        gene_id,
                        ".",
                        strand,
                    ]
                )
                + "\n"
            )


def write_filtered_gtf(
    input_gtf: Path,
    output_gtf: Path,
    selected: Dict[str, str],
) -> None:
    """Write selected genes and all records of their selected transcripts."""
    selected_gene_ids = set(selected)
    selected_transcript_ids = set(selected.values())

    with input_gtf.open("r", encoding="utf-8") as input_handle, output_gtf.open(
        "w", encoding="utf-8", newline="\n"
    ) as output_handle:
        for line_number, line in enumerate(input_handle, start=1):
            if line.startswith("#"):
                output_handle.write(line)
                continue

            if not line.strip():
                continue

            parsed = parse_gtf_record(line, line_number)
            if parsed is None:
                continue

            fields, attributes = parsed
            feature = fields[2]
            gene_id = attributes.get("gene_id", "")
            transcript_id = attributes.get("transcript_id", "")

            keep = False
            if feature == "gene":
                keep = gene_id in selected_gene_ids
            elif transcript_id:
                # Preserve transcript, CDS, exon, UTR, start/stop codon and any
                # other feature explicitly associated with the selected transcript.
                keep = transcript_id in selected_transcript_ids
            elif gene_id:
                # Preserve gene-level records belonging to selected genes.
                keep = gene_id in selected_gene_ids

            if keep:
                output_handle.write(line if line.endswith("\n") else line + "\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "从 GTF 文件中按累计 CDS 长度为每个基因选择一个代表转录本，"
            "并输出 BED6 和过滤后的 GTF。"
        )
    )
    parser.add_argument("gtf_file", type=Path, help="输入 GTF 文件")
    parser.add_argument("bed_file", type=Path, help="输出 BED6 文件")
    parser.add_argument("gtf_out_file", type=Path, help="输出过滤后的 GTF 文件")
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if not args.gtf_file.is_file():
        parser.error(f"输入 GTF 文件不存在或不是普通文件: {args.gtf_file}")

    try:
        gene_to_transcripts, cds_lengths, transcript_locations = scan_gtf(
            args.gtf_file
        )
        selected = select_longest_cds_transcripts(
            gene_to_transcripts,
            cds_lengths,
        )

        write_bed6(selected, transcript_locations, args.bed_file)
        write_filtered_gtf(args.gtf_file, args.gtf_out_file, selected)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print(f"Selected transcripts: {len(selected)}", file=sys.stderr)
    print(f"BED6 output: {args.bed_file}", file=sys.stderr)
    print(f"Filtered GTF output: {args.gtf_out_file}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
