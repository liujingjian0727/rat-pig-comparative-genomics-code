#!/usr/bin/env bash
# Exact alignmentSieve commands used for the rat ATAC-seq samples in the manuscript.
# Update relative paths only when reproducing the workflow in another directory.
# deepTools alignmentSieve version used in the study: 3.5.5.

set -u

nohup alignmentSieve --numberOfProcessors 3 --bam ../sam2bam/SRR14214431.bam --outFile alignmentSieve_filter_SRR14214431.bam --filterMetrics SRR14214431_filterMetrics.log --ignoreDuplicates --minMappingQuality 25 --samFlagExclude 260 --ATACshift --blackListFileName blacklist.bed 1>SRR14214431_alignmentSieve_filter.log 2>&1 &
nohup alignmentSieve --numberOfProcessors 3 --bam ../sam2bam/SRR14214432.bam --outFile alignmentSieve_filter_SRR14214432.bam --filterMetrics SRR14214432_filterMetrics.log --ignoreDuplicates --minMappingQuality 25 --samFlagExclude 260 --ATACshift --blackListFileName blacklist.bed 1>SRR14214432_alignmentSieve_filter.log 2>&1 &
nohup alignmentSieve --numberOfProcessors 3 --bam ../sam2bam/SRR14214433.bam --outFile alignmentSieve_filter_SRR14214433.bam --filterMetrics SRR14214433_filterMetrics.log --ignoreDuplicates --minMappingQuality 25 --samFlagExclude 260 --ATACshift --blackListFileName blacklist.bed 1>SRR14214433_alignmentSieve_filter.log 2>&1 &
nohup alignmentSieve --numberOfProcessors 3 --bam ../sam2bam/SRR14214434.bam --outFile alignmentSieve_filter_SRR14214434.bam --filterMetrics SRR14214434_filterMetrics.log --ignoreDuplicates --minMappingQuality 25 --samFlagExclude 260 --ATACshift --blackListFileName blacklist.bed 1>SRR14214434_alignmentSieve_filter.log 2>&1 &
nohup alignmentSieve --numberOfProcessors 3 --bam ../sam2bam/SRR14214435.bam --outFile alignmentSieve_filter_SRR14214435.bam --filterMetrics SRR14214435_filterMetrics.log --ignoreDuplicates --minMappingQuality 25 --samFlagExclude 260 --ATACshift --blackListFileName blacklist.bed 1>SRR14214435_alignmentSieve_filter.log 2>&1 &
