#!/bin/bash

main_path="/hdd_data/gaoyun/poly/virus/data/SARS_HAT-24/"
SRR_ids=(SRR18680774 SRR18680775 SRR18680776 SRR18680779 SRR18680780 SRR18680781 SRR18680782 SRR18680783)
[ -d $main_path"rawData" ]| mkdir -p $main_path"rawData"
for SRR_id in ${SRR_ids[@]};do
    prefetch $SRR_id -O $main_path
    fasterq-dump  -p -e 16 --split-3 -O $main_path"rawData" $main_path$SRR_id"/"$SRR_id".sra"
    gzip -f $main_path"rawData/"$SRR_id".fastq" > $main_path"rawData/"$SRR_id".fastq.gz"
done

python /hdd_data/gaoyun/poly/virus/code/phasing/real_SARS-CoV-2/process.py /hdd_data/gaoyun/poly/virus/code/phasing/real_SARS-CoV-2/benchmarkingParameters_HAT-24.tsv
