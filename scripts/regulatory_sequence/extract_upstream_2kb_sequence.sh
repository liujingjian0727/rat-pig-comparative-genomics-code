#!/usr/bin/env bash

set -euo pipefail

VERSION="1.0.0"
UPSTREAM_LENGTH=2000
NAME_FIELD="gene_id"
OUTPUT_PREFIX="upstream_2kb"
GTF_FILE=""
GENOME_FASTA=""

usage() {
    cat <<USAGE
Usage:
  $(basename "$0") --gtf annotation.gtf --genome genome.fasta [options]

Function:
  Extract strand-aware upstream sequences for all gene records in a GTF file.
  The default upstream length is 2000 bp.

Required arguments:
  --gtf FILE              Input annotation in GTF format
  --genome FILE           Reference genome in FASTA format

Options:
  --length INT            Upstream length in bp [default: 2000]
  --name-field FIELD      FASTA/BED identifier: gene_id or gene_name
                          [default: gene_id]
  --output-prefix PREFIX  Output prefix [default: upstream_2kb]
  --help, -h              Show this help message
  --version, -v           Show version

Outputs:
  PREFIX.genes.bed        BED6 gene coordinates extracted from the GTF
  PREFIX.chrom.sizes      Chromosome sizes derived from the FASTA index
  PREFIX.bed              Strand-aware upstream intervals
  PREFIX.fasta            Upstream sequences; FASTA headers use FIELD

Example:
  $(basename "$0") \\
    --gtf annotation.gtf \\
    --genome genome.fasta \\
    --length 2000 \\
    --name-field gene_id \\
    --output-prefix rat_upstream_2kb
USAGE
}

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

require_command() {
    command -v "$1" >/dev/null 2>&1 || fail "Required command not found in PATH: $1"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gtf)
            [[ $# -ge 2 ]] || fail "--gtf requires a file path"
            GTF_FILE=$2
            shift 2
            ;;
        --genome)
            [[ $# -ge 2 ]] || fail "--genome requires a file path"
            GENOME_FASTA=$2
            shift 2
            ;;
        --length)
            [[ $# -ge 2 ]] || fail "--length requires an integer"
            UPSTREAM_LENGTH=$2
            shift 2
            ;;
        --name-field)
            [[ $# -ge 2 ]] || fail "--name-field requires gene_id or gene_name"
            NAME_FIELD=$2
            shift 2
            ;;
        --output-prefix)
            [[ $# -ge 2 ]] || fail "--output-prefix requires a value"
            OUTPUT_PREFIX=$2
            shift 2
            ;;
        --help|-h)
            usage
            exit 0
            ;;
        --version|-v)
            echo "$(basename "$0") version ${VERSION}"
            exit 0
            ;;
        *)
            fail "Unknown argument: $1. Use --help for usage information."
            ;;
    esac
done

[[ -n "$GTF_FILE" ]] || fail "Missing required argument: --gtf"
[[ -n "$GENOME_FASTA" ]] || fail "Missing required argument: --genome"
[[ -r "$GTF_FILE" ]] || fail "GTF file is not readable: $GTF_FILE"
[[ -r "$GENOME_FASTA" ]] || fail "Genome FASTA is not readable: $GENOME_FASTA"
[[ "$UPSTREAM_LENGTH" =~ ^[1-9][0-9]*$ ]] || fail "--length must be a positive integer"
[[ "$NAME_FIELD" == "gene_id" || "$NAME_FIELD" == "gene_name" ]] || \
    fail "--name-field must be gene_id or gene_name"
[[ -n "$OUTPUT_PREFIX" ]] || fail "--output-prefix cannot be empty"

require_command awk
require_command cut
require_command sort
require_command uniq
require_command samtools
require_command bedtools

OUTPUT_DIR=$(dirname "$OUTPUT_PREFIX")
mkdir -p "$OUTPUT_DIR"

GENE_BED="${OUTPUT_PREFIX}.genes.bed"
CHROM_SIZES="${OUTPUT_PREFIX}.chrom.sizes"
UPSTREAM_BED="${OUTPUT_PREFIX}.bed"
UPSTREAM_FASTA="${OUTPUT_PREFIX}.fasta"

echo "[$(date '+%F %T')] Extracting gene coordinates from GTF..." >&2

# GTF coordinates are 1-based inclusive; BED coordinates are 0-based half-open.
# The requested identifier is parsed from the ninth GTF column without relying
# on GNU awk-specific capture groups.
awk -F '\t' -v OFS='\t' -v key="$NAME_FIELD" '
function trim(value) {
    sub(/^[[:space:]]+/, "", value)
    sub(/[[:space:]]+$/, "", value)
    return value
}
function get_attribute(text, wanted, items, n, i, item, value) {
    n = split(text, items, ";")
    for (i = 1; i <= n; i++) {
        item = trim(items[i])
        if (item ~ ("^" wanted "[[:space:]]+")) {
            value = item
            sub("^" wanted "[[:space:]]+", "", value)
            value = trim(value)
            sub(/^"/, "", value)
            sub(/"$/, "", value)
            return value
        }
    }
    return ""
}
BEGIN {
    missing = 0
}
$0 !~ /^#/ && NF == 9 && $3 == "gene" {
    identifier = get_attribute($9, key)
    if (identifier == "") {
        missing++
        next
    }

    bed_start = $4 - 1
    if (bed_start < 0) {
        bed_start = 0
    }

    strand = ($7 == "+" || $7 == "-") ? $7 : "."
    print $1, bed_start, $5, identifier, ".", strand
}
END {
    if (missing > 0) {
        print "WARNING: skipped " missing " gene records without attribute " key > "/dev/stderr"
    }
}
' "$GTF_FILE" > "$GENE_BED"

[[ -s "$GENE_BED" ]] || fail "No gene records with attribute '$NAME_FIELD' were extracted from $GTF_FILE"

DUPLICATE_COUNT=$(cut -f4 "$GENE_BED" | sort | uniq -d | awk 'END {print NR + 0}')
if [[ "$DUPLICATE_COUNT" -gt 0 ]]; then
    echo "WARNING: ${DUPLICATE_COUNT} duplicated identifiers were found in ${GENE_BED}." >&2
    echo "         Use --name-field gene_id when unique FASTA headers are required." >&2
fi

if [[ ! -s "${GENOME_FASTA}.fai" ]]; then
    echo "[$(date '+%F %T')] Indexing reference genome with samtools faidx..." >&2
    samtools faidx "$GENOME_FASTA"
fi

cut -f1,2 "${GENOME_FASTA}.fai" > "$CHROM_SIZES"
[[ -s "$CHROM_SIZES" ]] || fail "Failed to generate chromosome sizes from ${GENOME_FASTA}.fai"

# Stop early when the GTF and FASTA use incompatible chromosome names. Without
# this check, bedtools can silently omit all intervals from unmatched contigs.
MISSING_CONTIGS=$(awk '
NR == FNR {known[$1] = 1; next}
!($1 in known) {missing[$1] = 1}
END {
    for (contig in missing) {
        print contig
    }
}
' "$CHROM_SIZES" "$GENE_BED")

if [[ -n "$MISSING_CONTIGS" ]]; then
    echo "ERROR: The following GTF contigs are absent from the FASTA index:" >&2
    echo "$MISSING_CONTIGS" | sed 's/^/  /' >&2
    exit 1
fi

echo "[$(date '+%F %T')] Calculating strand-aware ${UPSTREAM_LENGTH}-bp upstream intervals..." >&2

bedtools flank \
    -i "$GENE_BED" \
    -g "$CHROM_SIZES" \
    -l "$UPSTREAM_LENGTH" \
    -r 0 \
    -s \
    > "$UPSTREAM_BED"

[[ -s "$UPSTREAM_BED" ]] || fail "bedtools flank did not produce any upstream intervals"

echo "[$(date '+%F %T')] Extracting upstream FASTA sequences..." >&2

bedtools getfasta \
    -fi "$GENOME_FASTA" \
    -bed "$UPSTREAM_BED" \
    -s \
    -nameOnly \
    -fo "$UPSTREAM_FASTA"

[[ -s "$UPSTREAM_FASTA" ]] || fail "bedtools getfasta did not produce a FASTA file"

GENE_COUNT=$(awk 'END {print NR + 0}' "$GENE_BED")
INTERVAL_COUNT=$(awk 'END {print NR + 0}' "$UPSTREAM_BED")
SEQUENCE_COUNT=$(grep -c '^>' "$UPSTREAM_FASTA" || true)

cat >&2 <<SUMMARY
[$(date '+%F %T')] Completed successfully.
  Gene records:       ${GENE_COUNT}
  Upstream intervals: ${INTERVAL_COUNT}
  FASTA sequences:    ${SEQUENCE_COUNT}
  Gene BED:           ${GENE_BED}
  Chromosome sizes:   ${CHROM_SIZES}
  Upstream BED:       ${UPSTREAM_BED}
  Upstream FASTA:     ${UPSTREAM_FASTA}
SUMMARY
