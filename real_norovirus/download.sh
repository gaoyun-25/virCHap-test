#!/bin/bash

main_path="/hdd_data/gaoyun/poly/virus/data/7Norovirus/"
SRR_ids=(SRR13951160)
[ -d $main_path"rawData" ]| mkdir -p $main_path"rawData"
for SRR_id in ${SRR_ids[@]};do
    prefetch $SRR_id -O $main_path
    fasterq-dump  -p -e 16 --split-3 -O $main_path"rawData" $main_path$SRR_id"/"$SRR_id".sra"
    gzip $main_path"rawData/"$SRR_id".fastq" > $main_path"rawData/"$SRR_id".fastq.gz"
done

