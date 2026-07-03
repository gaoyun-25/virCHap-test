#!/bin/bash

# $1=reads.fastq.gz; $2=out_file; $3=read_file_name; $4=total_coverage
seqkit fx2tab -n -l $1 | cut -f 2 > lengths.txt
#/hdd_data/gaoyun/poly/virus/data/9HCV/20260209/virtualPolyploids/rawReads/longReads/EU255989_ratio1_3_7_9_12_15_20_25_30_len6000_100X.fastq.gz

# 统计 reads 数和总长度
read_count=$(wc -l < lengths.txt)
total_bases=$(awk '{sum+=$1} END {print sum}' lengths.txt)

# 计算中位数
median=$(sort -n lengths.txt | awk -v count="$read_count" '
    NR == int((count+1)/2) {a=$1}
    NR == int((count+2)/2) {b=$1}
    END {
        if (count % 2 == 1) print a
        else print (a+b)/2
    }
')

# 计算 N50
n50=$(sort -rn lengths.txt | awk -v total="$total_bases" '
    BEGIN {cumsum=0; half=total/2}
    {
        cumsum += $1
        if (cumsum >= half && !n50) {
            n50 = $1
            print n50
            exit
        }
    }
')

echo "$read_count	$total_bases	$n50	$median	$(echo "$total_bases/$read_count" | bc -l)	$4	$3" >> $2
# echo "Read count; Total bases; N50; Median length; Mean length; read_file_name"

