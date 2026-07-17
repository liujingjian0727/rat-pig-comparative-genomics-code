#!/usr/bin/env bash
# Exact MACS3 peak-calling commands used for the rat ATAC-seq samples in the manuscript.
# The genome-size value and relative BAM paths are study-specific.

set -u

nohup macs3 callpeak -g 2845466915 -t ../final_bam/Ratt_merged.bam --name Ratt_merged_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>Ratt_merged_macs3.log 2>&1 &
nohup macs3 callpeak -g 2845466915 -t ../final_bam/SRR14214431.bam --name SRR14214431_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>SRR14214431_macs3.log 2>&1 &
nohup macs3 callpeak -g 2845466915 -t ../final_bam/SRR14214432.bam --name SRR14214432_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>SRR14214432_macs3.log 2>&1 &
nohup macs3 callpeak -g 2845466915 -t ../final_bam/SRR14214433.bam --name SRR14214433_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>SRR14214433_macs3.log 2>&1 &
nohup macs3 callpeak -g 2845466915 -t ../final_bam/SRR14214434.bam --name SRR14214434_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>SRR14214434_macs3.log 2>&1 &
nohup macs3 callpeak -g 2845466915 -t ../final_bam/SRR14214435.bam --name SRR14214435_callpeak --format BAM --keep-dup all --qvalue 0.05 --cutoff-analysis --nomodel --shift -100 --extsize 200 --call-summits 1>SRR14214435_macs3.log 2>&1 &
