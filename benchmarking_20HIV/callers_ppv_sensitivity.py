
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
                           "diff": [],
                           "lengths":[],
                           "num_strains":[],
                           "genomeSize": 0,
                           "threads": 0,
                           "max_ID": 0,
                           "min_len": 0,
                           "min_ovl": 0,
                           "min_sim": 0,
                           "min_overlap": 0,
                           "min_ovl_len": 0,
                           "callers":[]}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","coverages","genomes","lengths","num_strains","diff","callers"}:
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


def count_ppv_sen(GT_vcf, caller_vcf, caller_name, test_name):
    GT_positions = set()
    with open(GT_vcf) as f:
        for line in f:
            if "#" not in line[0]:
                line_split = line.strip("\n").split("\t")
                chr = line_split[0]
                pos = int(line_split[1])
                chr_pos = str(chr)+":"+str(pos)
                ref_base = line_split[3]
                alt_bases = line_split[4]
                alt_bases = line[4].split(",")
                tag = 0
                if len(ref_base) == 1:
                    for alt in alt_bases:
                        if len(alt) > 1:
                            tag += 1
                            continue
                    if tag == 0:
                        GT_positions.add(chr_pos)

    caller_positions = set()
    with open(caller_vcf) as g:
        for line in g:
            if "#" not in line[0]:
                line_split = line.strip("\n").split("\t")
                chr = line_split[0]
                pos = int(line_split[1])
                chr_pos = str(chr)+":"+str(pos)
                ref_base = line_split[3]
                alt_bases = line_split[4]
                alt_bases = line[4].split(",")
                tag = 0
                if len(ref_base) == 1:
                    for alt in alt_bases:
                        if len(alt) != 1:
                            tag += 1
                            continue
                    if tag == 0:
                        caller_positions.add(chr_pos)

    # 计算ppv和sen
    TP = len(GT_positions & caller_positions)
    FN = len(GT_positions.difference(caller_positions)) # GT have
    FP = len(caller_positions.difference(GT_positions))
    ppv = round((TP/(TP + FP))*100,2)
    sensitivity = round((TP/(TP + FN))*100,2)
    denom = (2*TP)+FN+FP
    if denom == 0:
        F1 = 0
    else:
        F1 = round((2*TP)/denom,2)
    GTcount = len(GT_positions)
    callerCount = len(caller_positions)

    pFile = open(callerPpvSenFile, "a")
    pFile.write(caller_name+"\t"+test_name+"\t"+str(ppv)+"\t"+str(sensitivity)+"\t"+str(F1)+"\t"+str(TP)+"\t"+str(FP)+"\t"+str(FN)+"\t"+str(GTcount)+"\t"+str(callerCount)+"\n")
    pFile.close()

    return None


if __name__ == "__main__":
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)

    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    threads=benchmarkParameters["threads"]
    genomes=benchmarkParameters["genomes"]
    diff = benchmarkParameters["diff"]
    lengths = benchmarkParameters["lengths"]
    num_strains = benchmarkParameters["num_strains"]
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
    if "lofreq" in callers:
        variantCalledReads=os.path.join(hybridPath, "Variants/")

    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    ref_path=os.path.join(referencePath,ref_name+".1.fasta")

    accuracyMetricPath=os.path.join(main_path, "accuracyMetrics/")
    callerPpvSenFile=os.path.join(accuracyMetricPath, "ppv_sensitivity_statistic_callers.tsv")
    pFile = open(callerPpvSenFile, "a")
    pFile.write("#caller\ttest name\tppv\tsensitivity\tF1\tTP\tFP\tFN\tGTcount\tcallerCount\n")
    pFile.close()


    for caller in callers:
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                        truth_name = ref_name+"_n"+num_strain
                        truth_file = os.path.join(GTPrefix, truth_name+".vcf")

                        if caller == "longshot":
                            variantsVCF = os.path.join(variantCalledReadsLongshot, virtualName+".vcf")

                        elif caller == "medaka":
                            variantsDir = os.path.join(variantCalledReadsMedaka, virtualName)
                            variantsVCF = os.path.join(variantsDir, "medaka.annotated.vcf")

                        elif caller == "lofreq":
                            variantsVCF = os.path.join(variantCalledReads, virtualName+".vcf")

                        count_ppv_sen(truth_file, variantsVCF, caller, virtualName)


