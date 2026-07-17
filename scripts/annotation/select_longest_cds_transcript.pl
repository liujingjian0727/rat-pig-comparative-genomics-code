#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use File::Basename qw(basename);

our $VERSION = '1.0.0';

# -----------------------------------------------------------------------------
# Select one representative transcript per gene from a GFF3 annotation.
#
# Selection rule:
#   1. Sum the lengths of all CDS records belonging to each transcript.
#   2. Select the transcript with the largest cumulative CDS length per gene.
#   3. If several CDS-containing transcripts have the same CDS length, select
#      the lexicographically smallest transcript ID deterministically.
#   4. With --include-no-cds, transcript span is used only among candidates
#      whose CDS length is zero.
#
# Outputs:
#   1. A two-column table: gene_id <TAB> selected_transcript_id
#   2. A filtered GFF3 containing the selected genes, transcripts, and their
#      CDS/exon/UTR child features.
#
# This script was written from scratch as a clean replacement for a legacy
# longest-transcript selection script. It may be distributed under the MIT
# License together with the surrounding repository.
# -----------------------------------------------------------------------------

my $help            = 0;
my $version         = 0;
my $keep_comments   = 1;
my $include_no_cds  = 0;

GetOptions(
    'help|h'           => \$help,
    'version|v'        => \$version,
    'keep-comments!'   => \$keep_comments,
    'include-no-cds!'  => \$include_no_cds,
) or usage(1);

if ($help) {
    usage(0);
}

if ($version) {
    print basename($0), " version $VERSION\n";
    exit 0;
}

@ARGV == 3 or usage(1);
my ($input_gff3, $mapping_out, $filtered_gff3_out) = @ARGV;

-r $input_gff3
    or die "ERROR: Input GFF3 file is not readable: $input_gff3\n";

# gene_id -> transcript_id -> 1
my %gene_to_transcripts;

# transcript_id -> cumulative CDS length
my %cds_length;

# transcript_id -> transcript span length; used only when --include-no-cds
my %transcript_span;

# transcript_id -> gene_id
my %transcript_to_gene;

# First pass: build gene-transcript relationships and cumulative CDS lengths.
open my $in_fh, '<', $input_gff3
    or die "ERROR: Cannot open $input_gff3: $!\n";

while (my $line = <$in_fh>) {
    last if $line =~ /^##FASTA\b/;
    next if $line =~ /^#/;
    next if $line =~ /^\s*$/;

    chomp $line;
    my @fields = split /\t/, $line, -1;
    next unless @fields == 9;

    my ($seqid, $source, $type, $start, $end, $score, $strand, $phase, $attr_text)
        = @fields;

    next unless is_positive_integer($start) && is_positive_integer($end);
    next if $end < $start;

    my %attr = parse_gff3_attributes($attr_text);

    # Ensembl GFF3 normally uses "mRNA" for protein-coding transcripts, but
    # "transcript" is also accepted to make the script more portable.
    if ($type eq 'mRNA' || $type eq 'transcript') {
        my $transcript_id = first_attribute_value($attr{ID});
        my @gene_ids      = attribute_values($attr{Parent});

        next unless defined $transcript_id && length $transcript_id;
        next unless @gene_ids;

        # A transcript should normally have one parent gene. If multiple parents
        # are present, register it under all of them rather than silently losing it.
        for my $gene_id (@gene_ids) {
            next unless length $gene_id;
            $gene_to_transcripts{$gene_id}{$transcript_id} = 1;
            $transcript_to_gene{$transcript_id} //= $gene_id;
        }

        $transcript_span{$transcript_id} = $end - $start + 1;
    }
    elsif ($type eq 'CDS') {
        my @parent_transcripts = attribute_values($attr{Parent});
        my $segment_length = $end - $start + 1;

        # A CDS can legally list more than one parent transcript.
        for my $transcript_id (@parent_transcripts) {
            next unless length $transcript_id;
            $cds_length{$transcript_id} += $segment_length;
        }
    }
}
close $in_fh;

# Select the longest CDS transcript for every gene.
my %selected_transcript;
my %selected_gene;
my %selected_transcript_id;

for my $gene_id (sort keys %gene_to_transcripts) {
    my @candidates = sort keys %{ $gene_to_transcripts{$gene_id} };

    if (!$include_no_cds) {
        @candidates = grep {
            exists $cds_length{$_} && $cds_length{$_} > 0
        } @candidates;
    }

    next unless @candidates;

    # Deterministic ranking:
    #   primary = CDS length, descending
    #   tie among CDS-containing transcripts = transcript ID, ascending
    #   tie among zero-CDS transcripts (--include-no-cds only) =
    #       transcript span, descending, then transcript ID, ascending
    @candidates = sort {
        my $a_cds = $cds_length{$a} // 0;
        my $b_cds = $cds_length{$b} // 0;

        my $cds_order = $b_cds <=> $a_cds;
        return $cds_order if $cds_order != 0;

        if ($a_cds == 0 && $b_cds == 0) {
            my $span_order = ($transcript_span{$b} // 0)
                           <=> ($transcript_span{$a} // 0);
            return $span_order if $span_order != 0;
        }

        return $a cmp $b;
    } @candidates;

    my $winner = $candidates[0];
    $selected_transcript{$gene_id} = $winner;
    $selected_gene{$gene_id} = 1;
    $selected_transcript_id{$winner} = 1;
}

# Write a backward-compatible two-column gene/transcript mapping table.
open my $map_fh, '>', $mapping_out
    or die "ERROR: Cannot create $mapping_out: $!\n";

for my $gene_id (sort keys %selected_transcript) {
    print {$map_fh} $gene_id, "\t", $selected_transcript{$gene_id}, "\n";
}
close $map_fh;

# Second pass: write the filtered GFF3.
open $in_fh, '<', $input_gff3
    or die "ERROR: Cannot reopen $input_gff3: $!\n";
open my $out_fh, '>', $filtered_gff3_out
    or die "ERROR: Cannot create $filtered_gff3_out: $!\n";

my $in_fasta_section = 0;

while (my $line = <$in_fh>) {
    if ($line =~ /^##FASTA\b/) {
        # The filtered feature annotation no longer corresponds to all sequences
        # in an embedded FASTA section, so stop before the FASTA payload.
        $in_fasta_section = 1;
        last;
    }

    if ($line =~ /^#/) {
        print {$out_fh} $line if $keep_comments;
        next;
    }

    next if $line =~ /^\s*$/;

    chomp(my $record = $line);
    my @fields = split /\t/, $record, -1;
    next unless @fields == 9;

    my $type = $fields[2];
    my %attr = parse_gff3_attributes($fields[8]);

    my $write_record = 0;

    if ($type eq 'gene') {
        my $gene_id = first_attribute_value($attr{ID});
        $write_record = 1
            if defined $gene_id && exists $selected_gene{$gene_id};
    }
    elsif ($type eq 'mRNA' || $type eq 'transcript') {
        my $transcript_id = first_attribute_value($attr{ID});
        $write_record = 1
            if defined $transcript_id
            && exists $selected_transcript_id{$transcript_id};
    }
    elsif ($type =~ /^(?:CDS|exon)$/i || $type =~ /UTR/i) {
        my @parents = attribute_values($attr{Parent});
        $write_record = 1
            if grep { exists $selected_transcript_id{$_} } @parents;
    }

    print {$out_fh} $record, "\n" if $write_record;
}

close $in_fh;
close $out_fh;

my $gene_count = scalar keys %selected_gene;
print STDERR "Completed successfully.\n";
print STDERR "Selected transcripts: $gene_count\n";
print STDERR "Mapping table: $mapping_out\n";
print STDERR "Filtered GFF3: $filtered_gff3_out\n";

exit 0;

# -----------------------------------------------------------------------------
# Subroutines
# -----------------------------------------------------------------------------

sub parse_gff3_attributes {
    my ($text) = @_;
    my %attributes;

    for my $item (split /;/, $text) {
        next if $item eq '';
        my ($key, $value) = split /=/, $item, 2;
        next unless defined $key && defined $value;

        $key   = uri_unescape($key);
        $value = uri_unescape($value);
        $attributes{$key} = $value;
    }

    return %attributes;
}

sub attribute_values {
    my ($value) = @_;
    return () unless defined $value && length $value;
    return grep { defined $_ && length $_ } split /,/, $value;
}

sub first_attribute_value {
    my ($value) = @_;
    my @values = attribute_values($value);
    return @values ? $values[0] : undef;
}

sub uri_unescape {
    my ($text) = @_;
    $text =~ s/%([0-9A-Fa-f]{2})/chr(hex($1))/eg;
    return $text;
}

sub is_positive_integer {
    my ($value) = @_;
    return defined $value && $value =~ /^\d+$/ && $value >= 1;
}

sub usage {
    my ($exit_code) = @_;
    my $program = basename($0);

    print STDERR <<"USAGE";
Usage:
  perl $program [options] input.gff3 longest_transcript.tsv filtered.gff3

Function:
  Select one transcript per gene using cumulative CDS length and write a
  filtered GFF3 containing only the selected gene models.

Positional arguments:
  input.gff3              Input annotation in GFF3 format
  longest_transcript.tsv  Two-column output: gene_id and transcript_id
  filtered.gff3           Filtered GFF3 output

Options:
  --keep-comments         Preserve GFF3 comment/directive lines [default]
  --no-keep-comments      Omit GFF3 comment/directive lines
  --include-no-cds        Allow genes without CDS records; transcript span is
                          then used as a fallback ranking criterion
  --no-include-no-cds     Skip genes for which no transcript has a CDS [default]
  --help, -h              Show this help message
  --version, -v           Show script version

Selection rule:
  1. Largest cumulative CDS length
  2. Lexicographically smallest transcript ID for equal positive CDS lengths
  3. With --include-no-cds, largest transcript span among zero-CDS candidates

Example:
  perl $program annotation.gff3 longest_transcript.tsv longest_only.gff3
USAGE

    exit $exit_code;
}
