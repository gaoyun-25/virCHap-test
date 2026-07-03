#!/bin/bash

ref_file=$1
reads_file=$2
threads=$3
out_bam=$4
minimap2 -a $ref_file $reads_file -t $threads | samtools view -bS - | samtools sort -o $out_bam
samtools index $out_bam
