# Rat–pig comparative genomics and ATAC-seq analysis scripts

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21405030.svg)](https://doi.org/10.5281/zenodo.21405030)

Version **1.0.0 (manuscript-submission release)**

This repository contains the custom scripts and exact command records used for selected annotation, sequence-comparison, regulatory-sequence, and ATAC-seq processing steps in a comparative rat–pig skeletal-muscle study.

The submission release is intended to provide a stable, citable snapshot of the code used for the submitted manuscript. A new release will be created after acceptance to incorporate changes made during peer review without altering this archived version.

## Repository contents

| Path | Purpose |
|---|---|
| `scripts/annotation/LongestTranscript.py` | Selects one transcript per gene from GTF using the largest cumulative CDS length; outputs BED6 and filtered GTF. |
| `scripts/annotation/select_longest_cds_transcript.pl` | Equivalent longest-CDS selection for GFF3; outputs a gene–transcript map and filtered GFF3. |
| `scripts/regulatory_sequence/extract_upstream_2kb_sequence.sh` | Extracts strand-aware upstream sequences from GTF and a reference genome. |
| `scripts/sequence_comparison/genepair_multiple_alignment.pl` | Generates pairwise ortholog alignments with MAFFT, MUSCLE, ClustalW, or Clustal Omega. |
| `scripts/sequence_comparison/calculate_identity.pl` | Runs EMBOSS Needle and reports nucleotide identity for ortholog pairs. |
| `scripts/sequence_comparison/batch_distmat.pl` | Runs EMBOSS `distmat` using the Kimura two-parameter model and summarizes pairwise distances. |
| `workflows/commands_used/alignmentSieve_rat_commands.sh` | Exact rat ATAC-seq BAM filtering commands used in the study. |
| `workflows/commands_used/macs3_rat_commands.sh` | Exact rat ATAC-seq MACS3 peak-calling commands used in the study. |

## Requirements

The scripts use standard Python 3, Perl 5 and Bash, together with external bioinformatics software where indicated:

- Python 3
- Perl 5
- samtools 1.19
- bedtools
- EMBOSS 6.6.0.0 (`needle`, `distmat`)
- MAFFT, MUSCLE, ClustalW or Clustal Omega, depending on the selected alignment option
- deepTools 3.5.5 (`alignmentSieve`)
- MACS3

Versions recorded for the wider manuscript workflow are listed in `software_versions.tsv`. Entries marked `not recorded` should be replaced with the actual version from the original analysis environment before the final accepted-manuscript release.

## Installation

Clone the repository and make the scripts executable:

```bash
git clone https://github.com/liujingjian0727/rat-pig-comparative-genomics-code.git
cd rat-pig-comparative-genomics-code
chmod +x scripts/**/*.sh scripts/**/*.pl scripts/**/*.py workflows/commands_used/*.sh
```

The repository does not redistribute third-party executables or reference data.

## Usage examples

### Select longest-CDS transcripts from GTF

```bash
python3 scripts/annotation/LongestTranscript.py \
  annotation.gtf \
  longest_transcripts.bed \
  longest_transcripts.gtf
```

### Select longest-CDS transcripts from GFF3

```bash
perl scripts/annotation/select_longest_cds_transcript.pl \
  annotation.gff3 \
  longest_transcripts.tsv \
  longest_transcripts.gff3
```

### Extract upstream 2-kb sequences

```bash
bash scripts/regulatory_sequence/extract_upstream_2kb_sequence.sh \
  --gtf annotation.gtf \
  --genome genome.fasta \
  --length 2000 \
  --name-field gene_id \
  --output-prefix results/rat_upstream_2kb
```

### Align orthologous sequence pairs

```bash
perl scripts/sequence_comparison/genepair_multiple_alignment.pl \
  --tool mafft \
  --algorithm auto \
  --output results/alignments \
  ortholog_pairs.tsv rat_sequences.fasta pig_sequences.fasta
```

### Calculate global nucleotide identity

```bash
perl scripts/sequence_comparison/calculate_identity.pl \
  ortholog_pairs.tsv rat_sequences.fasta pig_sequences.fasta \
  > results/sequence_identity.tsv
```

### Calculate Kimura two-parameter distances

```bash
perl scripts/sequence_comparison/batch_distmat.pl \
  --input-dir results/alignments \
  --output-dir results/distmat \
  --position 123
```

`batch_distmat.pl` reports both the native EMBOSS value (`Distance`, substitutions per 100 sites) and `DistancePerSite` (`Distance / 100`).

## Exact ATAC-seq commands

The two files in `workflows/commands_used/` preserve the sample identifiers and parameters used in the manuscript. They contain study-specific paths and should be treated as provenance records rather than generic pipelines.

## Data

Large reference genomes, FASTQ files, BAM files and peak files are not stored in this repository. Public-data accession numbers and file sources should be reported in the manuscript and its supplementary sample table.

## Validation

Run static checks with:

```bash
bash tests/smoke_test.sh
```

These checks validate script syntax and ensure that editing artifacts such as `(@ref)` and author placeholders are absent. Full execution additionally requires the external software and relevant input data.

## Versioning and archiving

- `v1.0.0-submission`: code snapshot corresponding to the submitted manuscript.
- `v1.1.0-accepted`: recommended tag for revisions made during peer review and final acceptance.

Each release should be archived through Zenodo. Cite the DOI of the exact release used by the manuscript.

## License

Custom code in this repository is distributed under the MIT License. Third-party software is not redistributed and remains subject to its original license.

## Author

Jingjian Liu
