
#medaka_variant -i <reads.fastq> -r <ref.fasta>

# 1. clair3 
# medaka 推荐用clair3
# conda create -n clair3 -c conda-forge -c bioconda -y clair3
# MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

# run_clair3.sh \
#   --bam_fn=input.bam \
#   --ref_fn=ref.fa \
#   --threads=${THREADS} \
#   --platform=ont \                 ## {ont,hifi,ilmn}
#   --model_path=${CONDA_PREFIX}/bin/models/${MODEL_NAME} \
#   --output=${OUTPUT_DIR}
#   --include_all_ctgs               ## use this for non-human species
# 2. longshot
# # 这篇文章用这个call了 Two-component spike nanoparticle vaccine protects macaques from SARS-CoV-2 infection
# conda install longshot
# $ longshot [FLAGS] [OPTIONS] --bam <BAM/CRAM> --ref <FASTA> --out <VCF> --force_overwrite
import os
import sys
import subprocess
# import pysam
import numpy as np
# import timeit
# import psutil
import time

def loadBenchmarkParameterFile(parameterFilePath):
    benchmarkParameters = {"mainPath": "",
                           "longReadMethod": [],
                           "coverages": [],
                           "reference": {},
                           "genomes": [],
                           "ratio": [],
                           "lengths":[],
                           "read_identities":[],
                           "genomeSize": 0,
                           "threads": 0,
                           "max_ID": 0,
                           "min_len": 0,
                           "min_ovl": 0,
                           "min_sim": 0,
                           "min_overlap": 0,
                           "min_ovl_len": 0,
                           "min_sim_first":0,
                           "min_abundance":0,
                           "min_overlap_len_first":0,
                           "min_ovl_len_first":0,
                           "callers":[]}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance","min_overlap_len_first","min_ovl_len_first"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","genomes","lengths","callers"}:
            for dataPoint in line[1:]:
                benchmarkParameters[line[0]].append(dataPoint)
        elif line[0] in {"coverages","ratio"}:
            for dataPoint in line[1:]:
                dataPoint=dataPoint.split(",")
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
    ratio = benchmarkParameters["ratio"]
    lengths = benchmarkParameters["lengths"]
    # read_identities = benchmarkParameters["read_identities"]
    coverages = benchmarkParameters["coverages"]
    longReadMethods = benchmarkParameters["longReadMethod"]

    hybridPath=os.path.join(main_path, "virtualPolyploids/")
    GTPrefix = os.path.join(main_path, "groundTruth/")
    referencePath = os.path.join(main_path,"reference/",species)

    variantCalledReads=os.path.join(hybridPath, "Variants/")
    hybridRawReads=os.path.join(hybridPath, "rawReads/")
    hybridLongReads=os.path.join(hybridRawReads, "longReads/")
    mappedLongReads=os.path.join(hybridPath, "Mapped/longReads/")
    performanceMetricPath=os.path.join(main_path, "performanceMetrics/")

    all_paths = [hybridPath, GTPrefix,referencePath, variantCalledReads,hybridLongReads,mappedLongReads,performanceMetricPath]

    callers = benchmarkParameters["callers"]
    if "longshot" in callers:
        variantCalledReadsLongshot=os.path.join(hybridPath, "LongshotVariants/")
        all_paths.append(variantCalledReadsLongshot)
    if "clair3" in callers:
        variantCalledReadsClair3=os.path.join(hybridPath, "Clair3Variants/")
        all_paths.append(variantCalledReadsClair3)
    if "medaka" in callers:
        variantCalledReadsMedaka = os.path.join(hybridPath, "MedakaVariants/")
        all_paths.append(variantCalledReadsMedaka)

    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    ref_path=os.path.join(referencePath,ref_name+".1.fasta")

    performanceMetricFile = os.path.join(performanceMetricPath, "timeAndMemoryMetrics_usrTime_callers.txt")
    pFile = open(performanceMetricFile, "a")
    pFile.write("#User time (s)\tSystem time (s)\tElapsed (wall clock) time (s)\tMaximum resident set size (kb)\twall time (s) (default_timer))\ttestName\ttoolName or command\tstart time\n")
    pFile.close()

    s = 'samtools faidx %s' %(ref_path)
    call(s)

    s = 'bwa index %s' %(ref_path)
    call(s)

    get_vcf = True

    if get_vcf:
        for caller in callers:
            for longReadMethod in longReadMethods:
                for i in range(len(ratio)):
                    ratio_list = ratio[i]
                    coverage_ra = coverages[i]
                    for length in lengths:
                        for coverage in coverage_ra:
                            depth = int(coverage)*int(ratio_list[0])
                            virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                            variantsVCF = os.path.join(variantCalledReads, virtualName+".vcf")
                            longReadsMapPrefix = os.path.join(mappedLongReads,virtualName)
                            start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
                            outputLog = start_time_str
                            out_time_log = ""
                            bam_file = longReadsMapPrefix+".sorted.bam"
                            long_reads_file = os.path.join(hybridLongReads, virtualName + ".fastq.gz")
                            if caller == "longshot":
                                variantsVCF = os.path.join(variantCalledReadsLongshot, virtualName+".vcf")
                                if not os.path.exists(variantsVCF):
                                    command_str = f"longshot --bam {bam_file} --ref {ref_path} --out {variantsVCF} --force_overwrite --no_haps"
                                else:
                                    command_str = "variantsVCF exist!"
                            elif caller == "clair3":
                                variantsVCF = os.path.join(variantCalledReadsClair3, virtualName+".vcf")
                                command_str = f""
                            elif caller == "medaka":
                                variantsDir = os.path.join(variantCalledReadsMedaka, virtualName)
                                command_str = f"medaka_variant -i {long_reads_file} -r {ref_path} -o {variantsDir} -f -t {threads}"
                            # command_str = f"lofreq call -B -f {ref_path} {bam_file} -o {variantsVCF} --force-overwrite"
                            outputLog, out_time_log = runCommandWithTime(command_str, outputLog, out_time_log)
                            user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
                            # s = "lofreq call -B -f %s %s.sorted.bam -o %s --force-overwrite" % (ref_path,longReadsMapPrefix,variantsVCF)
                            # call(s)
                            # # os.system("lofreq call -B -f "+ref_path+" "+longReadsMapPrefix+".sorted.bam"+" -o "+variantsVCF+" --force-overwrite")
                            performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory,"lofreq", virtualName,command_str, start_time_str]]) + "\n"
                            pFile = open(performanceMetricFile, "a")
                            pFile.write(performanceLine)

#medaka vcf <reads.fastq> <ref.fasta>  <outvcf> 
# run_clair3.sh \
#   --bam_fn=input.bam \
#   --ref_fn=ref.fa \
#   --threads=${THREADS} \
#   --platform=ont \                 ## {ont,hifi,ilmn}
#   --model_path=${CONDA_PREFIX}/bin/models/${MODEL_NAME} \
#   --output=${OUTPUT_DIR}
#   --include_all_ctgs 
#   --no_phasing_for_fa
## pileup output file: ${OUTPUT_DIR}/pileup.vcf.gz
## full-alignment output file: ${OUTPUT_DIR}/full_alignment.vcf.gz
## Clair3 final output file: ${OUTPUT_DIR}/merge_output.vcf.gz
## If --include_all_ctgs, --ctg_name, --bed_fn are not used, variants in chr{1..22,X,Y} and {1..22,X,Y} are called.
