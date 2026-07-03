import os
import sys
import subprocess
import pysam
import numpy as np
import io
import timeit
import psutil
import time


execute = True
def call(s,execute = execute, check_code = True):
    if execute:
        code = subprocess.call(s,shell=True)
        if code > 0 and check_code:
            error_string = "Return code from command %s is not zero. Exiting!" %(s)
            print(error_string)
            exit()
    else:
        print(s)

def classify_reads_base_on_haplotypes(sorted_bam_file, out_dir,speciesName,ReadPlatform,min_mapq):
    haplotypes_reads = dict()
    with pysam.AlignmentFile(sorted_bam_file,"rb") as f:
        for line in f:
            if line.is_unmapped:
                continue
            ctg_name = line.reference_name
            read_name = line.query_name
            mapq = line.mapping_quality
            is_duplicate = line.is_duplicate
            is_secondary = line.is_secondary
            sequence = line.query_sequence
            is_supplementary = line.is_supplementary

            if is_duplicate:
                continue
            if is_secondary:
                continue
            if mapq < min_mapq:
                continue
            if sequence == "*":
                continue
            if is_supplementary: continue

            haplotypes_reads.setdefault(ctg_name, set())
            haplotypes_reads[ctg_name].add(read_name)

    print("写入haplotype_reads.tsv文件")
    haplotype_reads_file = os.path.join(out_dir,speciesName+"_haplotypes_reads_name_"+ReadPlatform+".tsv")
    with open(haplotype_reads_file,"w") as f:
        for hap_name, reads_name in haplotypes_reads.items():
            f.write(">"+hap_name+"\n")
            f.write("\t".join(reads_name)+"\n")


if __name__ == "__main__":
    # 将reads比对到每个haplotypes，取主比对作为reads的分类GT
    main_path = "/hdd_data/gaoyun/poly/virus/data/5HIV"
    speciesName = "HIV"
    ref_path = os.path.join(main_path,"reference",speciesName)
    genome_files = os.path.join(ref_path, "89.6_HXB2_JRCSF_NL43_YU2.fasta")
    rawData = os.path.join(main_path,"rawData")
    read_name = "SRR961669"
    reads_fq = os.path.join(rawData,read_name+".fastq.gz")
    threads = 4
    longReadPlatform = "pacbio"
    min_mapq = 20

    sorted_bam_file = os.path.join(rawData,read_name+"_"+longReadPlatform+"_genomes.bam")
    if not os.path.exists(sorted_bam_file):
        s = "minimap2 -ax map-pb %s %s -t %s | samtools view -@ 16 -bS - | samtools sort - -@ 32 -o %s " % (genome_files, reads_fq, threads, sorted_bam_file)
        call(s)
        s = "samtools index %s" % (sorted_bam_file)
        call(s)

    start_time = time.time()
    classify_reads_base_on_haplotypes(sorted_bam_file, rawData,read_name,longReadPlatform,min_mapq)
    end_time = time.time()
    print("提取haplotype read name 时间: ", end_time-start_time)


