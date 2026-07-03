# 统计reads.fastq.gz的read数、中位数、N50
import os
import subprocess
import sys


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
                           "min_sim_first":0,
                           "min_abundance":0}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance"}:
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

def compute_ref_length(ref_file):
    reference = dict()
    with open(ref_file) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()
                name = line[1:]
                reference[name] = ""
            else:
                line = line.strip()
                reference[name] += line
    statistic_data = dict()
    for name, bases in reference.items():
        statistic_data[name] = len(bases)
    
    return statistic_data

if __name__ == "__main__":
    # Load parameters
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)
    code_path = "/hdd_data/gaoyun/poly/virus/code/phasing/benchmarking_9HCV/statistic_read_info.sh"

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
    variantCalledPath=os.path.join(main_path, "Variants/")
    mappedLongReads=os.path.join(main_path, "Mapped/")

    ref_path=os.path.join(referencePath,ref_name+".fasta")

    statisticPath=os.path.join(main_path, "accuracyMetrics/table")

    all_paths = [GTPrefix,referencePath, mappedLongReads,statisticPath]
    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    statisticReadInfoFile = os.path.join(statisticPath, "statisticReadInfo.tsv")
    # pFile = open(statisticReadInfoFile, "a")
    # pFile.write("Read count\tTotal bases\tN50\tMedian length\tMean length\tTotal coverage\ttestName\n")
    # pFile.close()

    long_reads_file = os.path.join(rawData, merged_id[0] + ".fastq.gz")

    # total_cov = 0

    # s = 'bash %s %s %s %s %s' % (code_path,long_reads_file,statisticReadInfoFile,merged_id[0],total_cov)
    # call(s)

    # pFile = open(statisticReadInfoFile, "a")
    # pFile.write("Genome length\tGenome file\n")
    # pFile.close()
    # for genome in genomes:
    #     genome_file = os.path.join(referencePath, genome+".fasta")
    #     statistic_genome = compute_ref_length(genome_file)
    #     pFile = open(statisticReadInfoFile, "a")
    #     for name, length in statistic_genome.items():
    #         pFile.write(str(length)+"\t"+genome+"\n")
    #     pFile.close()

    longReadMethod = longReadMethods[0]
    # longReadsMapPrefix = os.path.join(mappedLongReads,ref_name+"_"+str(ngenomes)+longReadMethod)
    # reads_bam = longReadsMapPrefix+".sorted.bam"

    genomes_file = os.path.join(referencePath, "_".join(genomes)+".fasta")
    genome_reads_bam = os.path.join(statisticPath, "_".join(genomes)+"_"+longReadMethod+".sort.bam")
    # s = 'minimap2 -ax map-ont %s %s | samtools sort -o %s' % (genomes_file, long_reads_file, genome_reads_bam)
    # call(s)
    statisticErrorInfoFile = os.path.join(statisticPath, "statisticErrorInfo.tsv")
    s = 'NanoStat --bam %s -o %s -n %s' % (genome_reads_bam, statisticPath, statisticErrorInfoFile)
    call(s)

