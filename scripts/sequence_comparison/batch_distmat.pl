#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use File::Basename qw(basename fileparse);
use File::Path qw(make_path);
use File::Spec;
use POSIX qw(strftime);

our $VERSION = '1.0.0';

my $input_dir;
my $output_dir;
my $distmat_executable = 'distmat';
my $position = 123;
my $help = 0;
my $version = 0;

GetOptions(
    'input-dir|i=s'  => \$input_dir,
    'output-dir|o=s' => \$output_dir,
    'distmat|e=s'    => \$distmat_executable,
    'position=i'     => \$position,
    'help|h'         => \$help,
    'version|v'      => \$version,
) or usage(1);

usage(0) if $help;

if ($version) {
    print basename($0), " version $VERSION\n";
    exit 0;
}

usage(1) unless defined $input_dir && defined $output_dir;
-d $input_dir or die "ERROR: Input directory does not exist: $input_dir\n";
$position =~ /^(?:123|12|1|2|3)$/
    or die "ERROR: --position must be one of 123, 12, 1, 2, or 3\n";

my $distmat_path = find_executable($distmat_executable);
defined $distmat_path
    or die "ERROR: Cannot find an executable distmat program: $distmat_executable\n";

make_path($output_dir) unless -d $output_dir;

my @alignment_files = find_alignment_files($input_dir);
@alignment_files
    or die "ERROR: No supported alignment files were found in $input_dir\n";

my $summary_file = File::Spec->catfile($output_dir, 'summary_distances.txt');
open my $summary_fh, '>', $summary_file
    or die "ERROR: Cannot create $summary_file: $!\n";

# EMBOSS distmat reports substitutions per 100 sites. DistancePerSite is
# included explicitly to avoid unit ambiguity in downstream analyses.
print {$summary_fh} join(
    "\t",
    qw(GenePair Distance DistancePerSite Sequence1 Sequence2 InputFile MatrixFile Method Position)
), "\n";

my $start_time = time;
my $processed_count = 0;
my $error_count = 0;

print STDERR strftime("Start time: %Y-%m-%d %H:%M:%S\n", localtime($start_time));
print STDERR "Input directory: $input_dir\n";
print STDERR "Output directory: $output_dir\n";
print STDERR "distmat executable: $distmat_path\n";
print STDERR "Nucleotide method: Kimura two-parameter (nucmethod 2)\n";
print STDERR "Codon positions: $position\n";
print STDERR "Alignment files: ", scalar(@alignment_files), "\n\n";

FILE:
for my $input_file (@alignment_files) {
    my ($base_name) = fileparse($input_file, qr/\.[^.]+$/);
    my $matrix_file = File::Spec->catfile($output_dir, "${base_name}_dist.mat");
    my $log_file = File::Spec->catfile($output_dir, "${base_name}_dist.log");

    print STDERR "Processing: $base_name\n";

    # Remove stale output so the current result cannot be confused with a file
    # left by a failed previous run.
    unlink $matrix_file if -e $matrix_file;

    my @command = (
        $distmat_path,
        '-sequence', $input_file,
        '-nucmethod', '2',
        '-position', $position,
        '-outfile', $matrix_file,
        '-auto',
    );

    my $status = run_command_to_log($log_file, @command);

    if ($status != 0) {
        my $description = describe_wait_status($status);
        warn "  ERROR: distmat failed ($description). See $log_file\n";
        $error_count++;
        next FILE;
    }

    unless (-s $matrix_file) {
        warn "  ERROR: distmat finished without producing a non-empty matrix: $matrix_file\n";
        $error_count++;
        next FILE;
    }

    my ($distance_per_100, $sequence_1, $sequence_2);
    eval {
        ($distance_per_100, $sequence_1, $sequence_2)
            = parse_two_sequence_distmat($matrix_file);
        1;
    } or do {
        my $error = $@ || 'unknown parsing error';
        chomp $error;
        warn "  ERROR: $error\n";
        $error_count++;
        next FILE;
    };

    my $distance_per_site = $distance_per_100 / 100;

    print {$summary_fh} join(
        "\t",
        $base_name,
        format_number($distance_per_100),
        format_number($distance_per_site),
        $sequence_1,
        $sequence_2,
        $input_file,
        $matrix_file,
        'Kimura_2_parameter',
        $position,
    ), "\n";

    $processed_count++;
    print STDERR "  Success: $sequence_1 vs $sequence_2; ",
        "distance = ", format_number($distance_per_100),
        " substitutions per 100 sites (",
        format_number($distance_per_site), " per site)\n";
}

close $summary_fh
    or die "ERROR: Failed to close $summary_file: $!\n";

my $elapsed = time - $start_time;
print STDERR "\n", ('=' x 60), "\n";
print STDERR "Completed.\n";
print STDERR "Successful files: $processed_count\n";
print STDERR "Failed files: $error_count\n";
print STDERR "Summary table: $summary_file\n";
print STDERR "Elapsed time: ${elapsed} seconds\n";

exit($error_count > 0 ? 2 : 0);

sub find_alignment_files {
    my ($directory) = @_;

    opendir my $dir_fh, $directory
        or die "ERROR: Cannot open directory $directory: $!\n";

    my @files = sort map {
        File::Spec->catfile($directory, $_)
    } grep {
        /\.(?:fa|fasta|fas|fna|aln|clustalw|clw|msa)$/i
            && -f File::Spec->catfile($directory, $_)
    } readdir $dir_fh;

    closedir $dir_fh;
    return @files;
}

sub find_executable {
    my ($program) = @_;

    if (File::Spec->file_name_is_absolute($program) || $program =~ m{[/\\]}) {
        return -x $program ? $program : undef;
    }

    for my $directory (File::Spec->path()) {
        my $candidate = File::Spec->catfile($directory, $program);
        return $candidate if -x $candidate && !-d $candidate;
    }

    return undef;
}

sub run_command_to_log {
    my ($log_file, @command) = @_;

    open my $log_fh, '>', $log_file
        or die "ERROR: Cannot create log file $log_file: $!\n";

    print {$log_fh} 'Command: ', join(' ', map { display_quote($_) } @command), "\n\n";

    my $pid = fork();
    defined $pid or die "ERROR: Cannot fork: $!\n";

    if ($pid == 0) {
        open STDOUT, '>&', $log_fh
            or die "ERROR: Cannot redirect STDOUT to $log_file: $!\n";
        open STDERR, '>&', $log_fh
            or die "ERROR: Cannot redirect STDERR to $log_file: $!\n";

        exec { $command[0] } @command;
        die "ERROR: Cannot execute $command[0]: $!\n";
    }

    waitpid($pid, 0);
    my $status = $?;
    close $log_fh;
    return $status;
}

sub parse_two_sequence_distmat {
    my ($matrix_file) = @_;

    open my $matrix_fh, '<', $matrix_file
        or die "Cannot open matrix file $matrix_file: $!";

    my $number = qr/[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?/;
    my @rows;

    while (my $line = <$matrix_fh>) {
        chomp $line;

        # EMBOSS PHYLIP-style rows end with: <sequence_name> <row_number>.
        # The preceding numeric values form the upper triangular matrix.
        if ($line =~ /^\s*((?:(?:$number)\s+)+)(\S+)\s+(\d+)\s*$/) {
            my ($numeric_text, $sequence_name, $row_number)
                = ($1, $2, $3);
            my @values = ($numeric_text =~ /($number)/g);

            push @rows, {
                index  => 0 + $row_number,
                name   => $sequence_name,
                values => \@values,
            };
        }
    }

    close $matrix_fh;

    @rows = sort { $a->{index} <=> $b->{index} } @rows;

    @rows == 2
        or die "Expected exactly two sequence rows in $matrix_file, found "
            . scalar(@rows)
            . ". Each input alignment must contain one orthologous gene pair.";

    $rows[0]{index} == 1 && $rows[1]{index} == 2
        or die "Unexpected row numbering in $matrix_file";

    my ($distance, $name_1, $name_2);
    $name_1 = $rows[0]{name};
    $name_2 = $rows[1]{name};

    # Standard EMBOSS upper-triangular form:
    #   row 1: diagonal, distance(1,2)
    #   row 2: diagonal
    if (@{ $rows[0]{values} } >= 2) {
        $distance = $rows[0]{values}[1];
    }
    # Support a lower-triangular variant defensively.
    elsif (@{ $rows[1]{values} } >= 2) {
        $distance = $rows[1]{values}[0];
    }
    # Support a full 2 x 2 matrix if produced by a wrapper or alternate build.
    elsif (@{ $rows[0]{values} } == 1 && @{ $rows[1]{values} } == 1) {
        die "The matrix contains only diagonal values; no pairwise distance was found in $matrix_file";
    }

    defined $distance
        or die "No pairwise distance was found in $matrix_file";
    $distance =~ /^$number$/
        or die "Invalid distance value '$distance' in $matrix_file";

    return (0 + $distance, $name_1, $name_2);
}

sub describe_wait_status {
    my ($status) = @_;

    return "failed to execute" if $status == -1;
    return 'terminated by signal ' . ($status & 127) if $status & 127;
    return 'exit code ' . ($status >> 8);
}

sub format_number {
    my ($value) = @_;
    return sprintf('%.10g', $value);
}

sub display_quote {
    my ($value) = @_;
    return "''" if $value eq '';
    return $value if $value !~ /[^A-Za-z0-9_.,:\/+=-]/;
    $value =~ s/'/'\\''/g;
    return "'$value'";
}

sub usage {
    my ($exit_code) = @_;
    my $program = basename($0);

    print STDERR <<"USAGE";
Usage:
  perl $program --input-dir ALIGNMENTS --output-dir RESULTS [options]

Function:
  Run EMBOSS distmat on every two-sequence nucleotide alignment in a directory
  using the Kimura two-parameter model (nucmethod 2), then create a summary.

Required arguments:
  --input-dir,  -i DIR   Directory containing alignment files
  --output-dir, -o DIR   Output directory

Options:
  --distmat, -e FILE     distmat executable or path [default: distmat]
  --position INT         Codon positions: 123, 12, 1, 2, or 3 [default: 123]
  --help, -h             Show this help message
  --version, -v          Show version

Supported input suffixes:
  .fa .fasta .fas .fna .aln .clustalw .clw .msa

Outputs:
  RESULTS/<basename>_dist.mat  EMBOSS distance matrix
  RESULTS/<basename>_dist.log  Command and program log
  RESULTS/summary_distances.txt  Combined tab-delimited table

Distance units:
  The Distance column is the native EMBOSS output: substitutions per 100 sites.
  DistancePerSite is Distance divided by 100.

Example:
  perl $program \\
    --input-dir ./alignments \\
    --output-dir ./distmat_results \\
    --distmat /usr/local/emboss/bin/distmat \\
    --position 123
USAGE

    exit $exit_code;
}
