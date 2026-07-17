#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempfile);
use autodie;  # 自动处理系统调用错误

# 使用方法: perl script.pl <基因对列表> <物种1.fasta> <物种2.fasta>
# 其中基因对列表是直系同源基因对列表，每行格式如 "gene1 gene2"
# 物种1.fasta和物种2.fasta是两个物种的DNA序列FASTA文件

# 定义常量
use constant {
    NEEDLE_EXEC => 'needle',
    GAPOPEN => 10,
    GAPEXTEND => 0.5,
};

my ($pair_list, $fasta1, $fasta2) = @ARGV;
die "使用方法: $0 <基因对列表> <物种1.fasta> <物种2.fasta>\n" unless @ARGV == 3;

# 检查输入文件是否存在
foreach my $file ($pair_list, $fasta1, $fasta2) {
    die "错误: 文件 '$file' 不存在或不可读\n" unless -r $file;
}

# 检查needle命令是否可用
unless (grep { -x "$_/" . NEEDLE_EXEC } split(/:/, $ENV{PATH})) {
    die "错误: 未找到可执行的 " . NEEDLE_EXEC . " 命令，请确保EMBOSS已安装并配置在PATH中\n";
}

eval {
    # 1. 读取两个FASTA文件，存储序列到哈希
    my %seq1 = read_fasta($fasta1);
    my %seq2 = read_fasta($fasta2);
    
    # 2. 读取直系同源基因对列表
    open my $pair_fh, '<', $pair_list;
    print "Gene1\tGene2\tIdentity(%)\n";  # 输出表头

    while (my $line = <$pair_fh>) {
        chomp $line;
        next if $line =~ /^\s*$/;  # 跳过空行
        next if $line =~ /^#/;     # 跳过注释行
        
        my ($id1, $id2) = split /\s+/, $line;  # 假设用空白符分隔基因对
        
        # 验证基因ID格式
        unless (defined $id1 && defined $id2) {
            warn "警告: 行格式错误，跳过: $line\n";
            next;
        }

        # 检查序列是否存在
        unless (exists $seq1{$id1}) {
            warn "警告: 基因 '$id1' 在 '$fasta1' 中未找到，跳过\n";
            next;
        }
        unless (exists $seq2{$id2}) {
            warn "警告: 基因 '$id2' 在 '$fasta2' 中未找到，跳过\n";
            next;
        }

        # 验证序列内容（基本DNA序列检查）
        unless (is_valid_dna_sequence($seq1{$id1})) {
            warn "警告: 基因 '$id1' 的序列包含非DNA字符，跳过\n";
            next;
        }
        unless (is_valid_dna_sequence($seq2{$id2})) {
            warn "警告: 基因 '$id2' 的序列包含非DNA字符，跳过\n";
            next;
        }

        # 3. 为当前基因对创建临时FASTA文件
        my ($temp1_fh, $temp1_file) = tempfile(SUFFIX => '.fa', UNLINK => 1);
        my ($temp2_fh, $temp2_file) = tempfile(SUFFIX => '.fa', UNLINK => 1);
        
        print $temp1_fh ">$id1\n$seq1{$id1}\n";
        print $temp2_fh ">$id2\n$seq2{$id2}\n";
        close $temp1_fh;
        close $temp2_fh;

        # 4. 调用EMBOSS的needle进行全局比对
        my ($temp_out_fh, $output_file) = tempfile(SUFFIX => '.needle', UNLINK => 1);
        close $temp_out_fh;

        my $needle_cmd = NEEDLE_EXEC . 
                        " -asequence $temp1_file" .
                        " -bsequence $temp2_file" .
                        " -gapopen " . GAPOPEN .
                        " -gapextend " . GAPEXTEND .
                        " -outfile $output_file -auto";
        
        my $needle_exit_code = system($needle_cmd);
        
        if ($needle_exit_code != 0) {
            warn "警告: needle命令执行失败 (退出码: $needle_exit_code)，跳过基因对 $id1-$id2\n";
            next;
        }

        # 检查输出文件是否生成且非空
        unless (-s $output_file) {
            warn "警告: needle未生成有效输出文件，跳过基因对 $id1-$id2\n";
            next;
        }

        # 5. 解析比对结果，提取身份百分比
        my $identity = parse_needle_output($output_file);

        # 6. 输出结果
        if ($identity eq "NA") {
            warn "警告: 无法解析基因对 $id1-$id2 的比对结果\n";
            print join("\t", $id1, $id2, "Parse_Error"), "\n";
        } else {
            print join("\t", $id1, $id2, $identity), "\n";
        }
    }
    close $pair_fh;
};

if ($@) {
    die "程序执行出错: $@";
}

# 子程序：读取FASTA文件到哈希
sub read_fasta {
    my ($file) = @_;
    my %sequences;
    
    open my $fh, '<', $file;
    
    # 使用局部化的输入记录分隔符
    local $/ = ">";  # 修改输入分隔符为">"，以序列为单位读取
    <$fh>;  # 跳过第一个空元素
    
    while (my $record = <$fh>) {
        chomp $record;
        my ($id, @seq_lines) = split /\n/, $record;
        next unless $id;
        
        # 只取ID第一部分（忽略描述）
        $id = (split /\s+/, $id)[0];  
        my $seq = join '', @seq_lines;
        $seq =~ s/\s+//g;  # 移除序列中的空白符
        $seq = uc($seq);   # 转换为大写，便于处理
        
        # 检查是否重复ID
        if (exists $sequences{$id}) {
            warn "警告: 重复的序列ID '$id'，使用最新序列\n";
        }
        
        $sequences{$id} = $seq;
    }
    
    # 恢复默认分隔符（local关键字确保自动恢复）
    close $fh;
    
    # 检查是否成功读取到序列
    unless (keys %sequences) {
        warn "警告: 文件 '$file' 中未找到有效的FASTA序列\n";
    }
    
    return %sequences;
}

# 子程序：解析needle输出文件，提取Identity百分比
sub parse_needle_output {
    my ($file) = @_;
    
    open my $fh, '<', $file or return "NA";
    
    my $identity = "NA";
    my $found_identity = 0;
    
    while (my $line = <$fh>) {
        # 匹配类似 "Identity:      50/100 (50.0%)" 的行
        if ($line =~ /Identity:\s+(\d+)\/(\d+)\s+\(([\d.]+)%\)/) {
            my $matched = $1;
            my $total = $2;
            $identity = $3;
            $found_identity = 1;
            
            # 验证Identity值的合理性
            unless ($identity >= 0 && $identity <= 100) {
                warn "警告: 异常的Identity值: $identity%\n";
                $identity = "NA";
            }
            last;
        }
    }
    
    close $fh;
    
    unless ($found_identity) {
        # 尝试其他可能的格式
        open my $fh2, '<', $file or return "NA";
        while (my $line = <$fh2>) {
            if ($line =~ /Identity\s*[#:]?\s*([\d.]+)%/i) {
                $identity = $1;
                $found_identity = 1;
                last;
            }
        }
        close $fh2;
    }
    
    return $identity;
}

# 子程序：验证DNA序列
sub is_valid_dna_sequence {
    my ($seq) = @_;
    return 0 unless defined $seq && length($seq) > 0;
    
    # 允许的DNA字符：ATCGN（N代表任意碱基）和可能的间隔符（已在前面的处理中移除）
    # 这里我们检查是否包含明显的非DNA字符
    if ($seq =~ /[^ATCGNatcgn]/) {
        # 但允许全是N的情况（可能是未知序列）
        unless ($seq =~ /^N+$/i) {
            return 0;
        }
    }
    
    return 1;
}

# 添加POD文档
__END__

=head1 NAME

calculate_identity.pl - 使用EMBOSS needle计算直系同源基因对相似性

=head1 SYNOPSIS

perl calculate_identity.pl gene_pairs.txt species1.fasta species2.fasta > results.tsv

=head1 DESCRIPTION

该脚本读取直系同源基因对列表和两个FASTA格式的DNA序列文件，使用EMBOSS needle工具
进行全局比对，计算每对基因的序列相似性（以Identity百分比表示）。

=head1 AUTHOR

Jingjian Liu

=head1 VERSION

Version 1.0.0

=cut