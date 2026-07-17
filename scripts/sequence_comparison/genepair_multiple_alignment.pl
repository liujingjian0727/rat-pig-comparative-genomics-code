#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;
use File::Basename;

# 使用方法说明
my $usage = <<"USAGE";
Usage: perl $0 [options] <ortholog_pairs.txt> <species1.fasta> <species2.fasta>

选项:
    --tool TOOL        指定比对工具: muscle, mafft, clustalw (默认: muscle)
    --algorithm ALG    MAFFT算法选择: auto, linsi, ginsi, einsi, fftns1, fftns2 (默认: auto)
    --output DIR       输出目录 (默认: alignment_output)
    --help            显示此帮助信息

示例:
    perl $0 ortholog_pairs.txt species1.fasta species2.fasta
    perl $0 --tool mafft --algorithm linsi ortholog_pairs.txt sp1.fasta sp2.fasta
    perl $0 --tool clustalw ortholog_pairs.txt sp1.fasta sp2.fasta

USAGE

# 解析命令行参数
my ($tool, $algorithm, $output_dir, $help);
GetOptions(
    "tool=s"      => \$tool,
    "algorithm=s" => \$algorithm,
    "output=s"    => \$output_dir,
    "help"        => \$help
);

die $usage if $help || @ARGV < 3;

# 设置默认值
$tool ||= "muscle";
$algorithm ||= "auto";
$output_dir ||= "alignment_output";

my ($pair_file, $fasta_file1, $fasta_file2) = @ARGV;

# 检查必要的文件是否存在
foreach my $file ($pair_file, $fasta_file1, $fasta_file2) {
    die "错误: 文件 '$file' 不存在!\n" unless -f $file;
}

# 创建输出目录
mkdir $output_dir unless -d $output_dir;

print "开始处理...\n";
print "比对工具: $tool\n";
print "输出目录: $output_dir\n\n";

# 步骤1: 读取FASTA序列文件
my %seq1 = read_fasta($fasta_file1);
my %seq2 = read_fasta($fasta_file2);

print "从 $fasta_file1 读取 " . scalar(keys %seq1) . " 条序列\n";
print "从 $fasta_file2 读取 " . scalar(keys %seq2) . " 条序列\n";

# 步骤2: 处理直系同源基因对
open my $PAIR, '<', $pair_file or die "无法打开文件 $pair_file: $!";

my $processed = 0;
my $successful = 0;

while (<$PAIR>) {
    chomp;
    next if /^\s*$/;  # 跳过空行
    next if /^#/;     # 跳过注释行
    
    my ($id1, $id2) = split /\s+/;
    unless ($id1 && $id2) {
        warn "警告: 跳过无效行: $_\n";
        next;
    }
    
    $processed++;
    
    # 检查基因ID是否存在
    unless (exists $seq1{$id1}) {
        warn "警告: ID '$id1' 在 $fasta_file1 中未找到\n";
        next;
    }
    unless (exists $seq2{$id2}) {
        warn "警告: ID '$id2' 在 $fasta_file2 中未找到\n";
        next;
    }
    
    # 为当前基因对创建临时FASTA文件
    my $temp_fasta = "$output_dir/temp_${id1}_${id2}.fa";
    open my $TEMP, '>', $temp_fasta or die "无法创建临时文件 $temp_fasta: $!";
    print $TEMP ">$id1\n$seq1{$id1}\n>$id2\n$seq2{$id2}\n";
    close $TEMP;
    
    # 执行多序列比对
    my $output_aln = "$output_dir/${id1}_${id2}.aln";
    my $exit_code = run_alignment($tool, $algorithm, $temp_fasta, $output_aln);
    
    if ($exit_code == 0) {
        $successful++;
        print "成功比对: $id1 vs $id2 -> $output_aln\n";
        unlink $temp_fasta;  # 删除临时文件
    } else {
        warn "错误: $tool 比对失败 ($id1 vs $id2), 退出码: $exit_code\n";
    }
}
close $PAIR;

print "\n处理完成!\n";
print "总共处理: $processed 对基因\n";
print "成功比对: $successful 对基因\n";
print "失败: " . ($processed - $successful) . " 对基因\n";

# 子程序: 执行多序列比对
sub run_alignment {
    my ($tool, $algorithm, $input_file, $output_file) = @_;
    my $command;
    
    if ($tool eq "mafft") {
        # MAFFT参数配置
        my %mafft_algorithms = (
            auto   => "--auto",           # 自动选择算法
            linsi  => "--localpair --maxiterate 1000",  # 最准确，适用于<200条序列
            ginsi  => "--globalpair --maxiterate 1000", # 序列长度相似时使用
            einsi  => "--ep 0 --genafpair --maxiterate 1000", # 含大范围非比对区
            fftns1 => "--retree 1 --maxiterate 0",     # 快速，适用于大量序列
            fftns2 => "--retree 2 --maxiterate 0"      # 快速
        );
        
        my $algo_param = $mafft_algorithms{$algorithm} || $mafft_algorithms{auto};
        $command = "mafft $algo_param --inputorder \"$input_file\" > \"$output_file\" 2>&1";
        
    } elsif ($tool eq "clustalw") {
        # CLUSTALW参数配置
        $command = "clustalw -INFILE=$input_file -OUTFILE=$output_file -OUTPUT=FASTA -QUIET 2>&1";
        
    } elsif ($tool eq "clustalo") {
        # Clustal Omega参数配置
        $command = "clustalo -i \"$input_file\" -o \"$output_file\" --outfmt=fa --force 2>&1";
        
    } else {
        # 默认使用MUSCLE
        $command = "muscle -in \"$input_file\" -out \"$output_file\" 2>&1";
    }
    
    return system($command);
}

# 子程序: 读取FASTA文件到哈希
sub read_fasta {
    my $file = shift;
    my %sequences;
    open my $FH, '<', $file or die "无法打开文件 $file: $!";
    my $current_id;
    while (<$FH>) {
        chomp;
        if (/^>(\S+)/) {
            $current_id = $1;
        } elsif ($current_id && /\S/) {
            $sequences{$current_id} .= $_;
        }
    }
    close $FH;
    return %sequences;
}