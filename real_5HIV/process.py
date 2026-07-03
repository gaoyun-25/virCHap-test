# -*- coding: utf-8 -*-
import os
import sys
import subprocess
import pysam
import numpy as np
import io
import timeit
import psutil
import time

# 设置标准输出的编码为UTF-8
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
def loadBenchmarkParameterFile(parameterFilePath):
    benchmarkParameters = {"mainPath": "",
                           "longReadMethod": [],
                           "reference": {},
                           "genomes": [],
                           "read_ids":[],
                           "merged_id":[],
                           "strainCoverages":[],
                           "genomeSize": 0,
                           "threads": 0,
                           "max_ID": 0,
                           "min_len": 0,
                           "min_ovl": 0,
                           "min_sim": 0,
                           "min_overlap": 0,
                           "min_ovl_len": 0,
                           "min_sim_first":0}
    benchmarkParameterFile=open(parameterFilePath,"r",encoding="utf-8")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","genomes","read_ids","merged_id","strainCoverages"}:
            for dataPoint in line[1:]:
                benchmarkParameters[line[0]].append(dataPoint)
        elif line[0] in {"reference"}:
            for dataPoint in line[1:]:
                dataPoint=dataPoint.split(":")
                benchmarkParameters[line[0]][dataPoint[0]]=dataPoint[1]
        else:
            print("Ignoring '","\t".join(line),"' because it is not recognized")
    benchmarkParameterFile.close()
    return benchmarkParameters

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

def merge_fasta(fa_paths, out_fa):
    with open(out_fa, "w") as f:
        for fa_file in fa_paths:
            if fa_file.endswith('.fasta') or fa_file.endswith('.fa'):
                with open(fa_file) as g:
                    for line in g:
                        line = line.strip()
                        if line:
                            f.write(line+"\n")

def get_snps_from_bam(bam_file,reference_fasta,output_tsv,output_vcf):
    # Open the BAM and reference genome files using pysam
    bam = pysam.AlignmentFile(bam_file, "rb")
    reference = pysam.FastaFile(reference_fasta)

    # Initialize a dictionary to hold SNPs
    snps = {}

    # Iterate over all reads in the BAM file
    for read in bam.fetch():
        # Get the aligned positions and corresponding reference positions
        for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
            if query_pos is None or ref_pos is None:
                continue

            # Get the base from the read and the reference genome
            read_base = read.query_sequence[query_pos]
            ref_base = reference.fetch(read.reference_name, ref_pos, ref_pos+1)

            # Check if there is a SNP (mismatch between read and reference)
            if read_base != ref_base:
                if ref_pos not in snps:
                    # Store the first occurrence of a SNP
                    snps[ref_pos] = {
                        'ref_base': ref_base,
                        'alt_bases': [read_base],
                        'read_count': 1
                    }
                else:
                    # Add new alternative allele to the existing SNP
                    if read_base not in snps[ref_pos]['alt_bases']:
                        snps[ref_pos]['alt_bases'].append(read_base)
                    snps[ref_pos]['read_count'] += 1

    # iterate over all reads, generate genomes snps sequences based on if reference or alternate at all snp positions
    genomes_snps = {}
    genome_names = set()
    for read in bam.fetch():
        # Initialize a list to store the genotype of the read
        chrom = bam.get_reference_name(read.reference_id)
        genomes_snps.setdefault(chrom, dict())
        # Get the aligned positions and corresponding reference positions
        for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
            if ref_pos in snps:
                if query_pos is None or ref_pos is None:
                    continue
            # Check if the reference position is a SNP
                # Get the base from the read and the reference genome
                read_base = read.query_sequence[query_pos]
                ref_base = reference.fetch(read.reference_name, ref_pos, ref_pos+1)
                # Check if the read base is the reference base
                if read_base == snps[ref_pos]['ref_base'] or read_base in snps[ref_pos]['alt_bases']:
                    genomes_snps[chrom].setdefault(ref_pos, dict())
                    genome_name = read.query_name
                    genome_names.add(genome_name)
                    genomes_snps[chrom][ref_pos][genome_name] = read_base

    genome_names_sort = sorted(genome_names)
    genome_str = "\t".join(genome_names_sort)
    genome_snps_text = ""
    for chr, pos_bases in genomes_snps.items():
        for ref_pos, genome_bases in pos_bases.items():
            ref_base = snps[ref_pos]['ref_base']
            alt_bases = snps[ref_pos]['alt_bases']
            genome_snps_text += chr+"\t"+str(ref_pos+1)+"\t"+ref_base+"\t"+",".join(alt_bases)+"\t"
            genome_snps_list = []
            for genome in genome_names_sort:
                if genome in genome_bases.keys():
                    genome_snps_list.append(genome_bases[genome])
                else:
                    genome_snps_list.append("NA")
            genome_snps_text += "\t".join(genome_snps_list)+"\n"

    with open(output_tsv, "w") as f:
        f.write("chrom\tpositions\treference base\talternate base\t"+genome_str+"\n")
        f.write(genome_snps_text)
    # Write the SNPs to a VCF file
    with open(output_vcf, 'w') as vcf_out:
        # Write VCF header
        vcf_out.write("##fileformat=VCFv4.2\n")
        vcf_out.write(f"##reference={reference_fasta}\n")
        vcf_out.write(f'##FILTER=<ID=PASS,Description="All filters passed">\n')
        vcf_out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        # Write each SNP to the VCF
        for pos, snp in sorted(snps.items()):
            chrom = bam.get_reference_name(read.reference_id)
            ref_base = snp['ref_base']
            alt_bases = ','.join(snp['alt_bases'])
            vcf_out.write(f"{chrom}\t{pos+1}\t.\t{ref_base}\t{alt_bases}\t.\t.\t.\n")

    # Close files
    bam.close()
    reference.close()

def runCommandWithTime(command_str, out_log, out_time_log):
    try:
        # 构建完整的time命令
        time_cmd = [
            "/usr/bin/time",
            "-v",
            "/bin/sh", "-c",
            command_str  # 将命令列表转换为字符串
        ]
        
        # 执行命令并捕获输出
        result = subprocess.run(
            time_cmd,
            stdout=subprocess.PIPE,     # 捕获标准输出
            stderr=subprocess.PIPE,      # 捕获标准错误（time输出）
            universal_newlines=True,
            check=True
        )

        # 将输出赋值给变量
        out_log += result.stdout       # 命令的标准输出
        out_time_log += result.stderr      # time命令的输出（统计信息）
        out_log += out_time_log

        return out_log, out_time_log

    except subprocess.CalledProcessError as e:
        # 获取命令输出和错误输出
        out_log += e.stdout or ""
        out_log += e.stderr or ""
        out_time_log += ""

        return out_log, out_time_log

def parseTimeOutput(out_time_log):
    # metrics = {}
    if out_time_log == "":
        user_time = "NA"
        system_time = "NA"
        wall_time = "NA"
        memory = "NA"
    else:
        out_time_list = out_time_log.split("\n")

        for line in out_time_list:
            if "User time (seconds):" in line:
                user_time = float(line.split(":")[1].strip())
            elif "System time (seconds):" in line:
                system_time = float(line.split(":")[1].strip())
            elif "Elapsed (wall clock) time" in line:
                time_str = line.split("):")[-1].split(":")
                if len(time_str) == 3: # HH:MM:SS
                    hours, minutes, seconds = time_str
                    wall_time = float(hours)*3600 + float(minutes)*60 + float(seconds)
                if len(time_str) == 2: # MM:SS.ss
                    minutes, seconds = time_str
                    wall_time = float(minutes)*60 + float(seconds)
                if len(time_str) == 1:
                    wall_time = float(time_str[0])
            elif "Maximum resident set size" in line:
                memory = int(line.split(":")[1].strip())

    return user_time, system_time, wall_time, memory


if __name__ == "__main__":
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)

    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    threads=benchmarkParameters["threads"]
    genomes=benchmarkParameters["genomes"]
    read_ids = benchmarkParameters["read_ids"]
    longReadMethods = benchmarkParameters["longReadMethod"]
    merged_id = benchmarkParameters["merged_id"]
    strainCoverages = benchmarkParameters["strainCoverages"]
    ngenomes = len(genomes)

    rawData = os.path.join(main_path, "rawData/")
    referencePath = os.path.join(main_path,"reference/",species)

    GTPrefix = os.path.join(main_path, "groundTruth/")
    variantCalledReads=os.path.join(main_path, "Variants/")
    mappedLongReads=os.path.join(main_path, "Mapped/")
    performanceMetricPath=os.path.join(main_path, "performanceMetrics/")

    all_paths = [GTPrefix,referencePath, variantCalledReads,mappedLongReads,performanceMetricPath]
    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    ref_path=os.path.join(referencePath,ref_name+".fasta")

    performanceMetricFile = os.path.join(performanceMetricPath, "timeAndMemoryMetrics_usrTime_map_call.txt")
    pFile = open(performanceMetricFile, "a")
    pFile.write("#User time (s)\tSystem time (s)\tElapsed (wall clock) time (s)\tMaximum resident set size (kb)\twall time (s) (default_timer))\ttestName\ttoolName or command\tstart time\n")
    pFile.close()

    s = 'samtools faidx %s' %(ref_path)
    call(s)

    s = 'bwa index %s' %(ref_path)
    call(s)

    get_vcf = True
    generate_GT = True

    longReadMethod = longReadMethods[0]

# 先比对：all比对到ref上
    # read_files = ""
    # for read_id in read_ids:
    #     read_file = os.path.join(rawData, read_id+".fastq.gz")
    #     read_files += " " + read_file
    ngenomes = len(genomes)
    read_files = os.path.join(rawData, merged_id[0]+".fastq.gz")
    longReadsMapPrefix = os.path.join(mappedLongReads,ref_name+"_"+str(ngenomes)+longReadMethod)
    reads_bam = longReadsMapPrefix+".sorted.bam"
    # if not os.path.isfile(reads_bam):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str
    out_time_log = ""
    # command_list = ["minimap2","-a",ref_path,long_reads_file, "-t",threads, "|", "samtools", "sort", "-o", longReadsMapPrefix+".sorted.bam"]
    command_str = f"minimap2 --MD -a {ref_path} {read_files} -t {threads} | samtools sort -o {reads_bam}"
    outputLog, out_time_log = runCommandWithTime(command_str, outputLog, out_time_log)
    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory,"minimap2",command_str, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    # s = "minimap2 --MD -a %s %s -t %s | samtools sort -o %s " % (ref_path, read_files, threads, reads_bam)
    # call(s)
    s = "samtools index %s " % (reads_bam)
    call(s)
    s = "samtools view -h -@ %s %s.sorted.bam -o %s.sorted.sam" % (threads, longReadsMapPrefix,longReadsMapPrefix)
    call(s)


    if get_vcf:
        ngenomes = len(genomes)
        variantsVCF = os.path.join(variantCalledReads, ref_name+"_"+str(ngenomes)+longReadMethod+".vcf")        
        # if not os.path.isfile(variantsVCF):
        longReadsMapPrefix = os.path.join(mappedLongReads,ref_name+"_"+str(ngenomes)+longReadMethod)
        start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
        outputLog = start_time_str
        out_time_log = ""
        bam_file = longReadsMapPrefix+".sorted.bam"
        command_str = f"lofreq call -B -f {ref_path} {longReadsMapPrefix}.sorted.bam -o {variantsVCF} --force-overwrite"
        outputLog, out_time_log = runCommandWithTime(command_str, outputLog, out_time_log)
        user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
        # s = "lofreq call -B -f %s %s.sorted.bam -o %s --force-overwrite" % (ref_path,longReadsMapPrefix,variantsVCF)
        # call(s)
        # # os.system("lofreq call -B -f "+ref_path+" "+longReadsMapPrefix+".sorted.bam"+" -o "+variantsVCF+" --force-overwrite")
        performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory,"lofreq",command_str, start_time_str]]) + "\n"
        pFile = open(performanceMetricFile, "a")
        pFile.write(performanceLine)
            # s = "lofreq call -B -f %s %s.sorted.bam -o %s --force-overwrite" % (ref_path,longReadsMapPrefix,variantsVCF)
            # call(s)

    if generate_GT:
        genome_files = ""
        fa_paths = []
        for genome in genomes:
            genome_file = os.path.join(referencePath, genome+".fasta")
            genome_files += " " + genome_file
            fa_paths.append(genome_file)
        
        truth_bam = os.path.join(GTPrefix, ref_name+"_"+"_".join(genomes)+".bam")
        s = "minimap2 --MD -a %s %s -t %s | samtools sort -o %s " % (ref_path, genome_files, threads, truth_bam)
        call(s)
        s = "samtools index %s " % (truth_bam)
        call(s)

        truth_vcf = os.path.join(GTPrefix,ref_name+"_"+"_".join(genomes)+".vcf")
        truth_tsv = os.path.join(GTPrefix,ref_name+"_"+"_".join(genomes)+".tsv")
        get_snps_from_bam(truth_bam,ref_path,truth_tsv,truth_vcf)

        out_fa_name = "_".join(genomes)
        out_fa = os.path.join(referencePath, out_fa_name+".fasta")
        merge_fasta(fa_paths, out_fa)