# 统计reads.fastq.gz的read数、中位数、N50
import os
import subprocess
import sys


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
                           "min_ovl_len_first":0}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance","min_overlap_len_first","min_ovl_len_first"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","genomes","lengths"}:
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

    ref_path=os.path.join(referencePath,ref_name+".1.fasta")

    statisticPath=os.path.join(main_path, "accuracyMetrics/table")

    all_paths = [hybridPath, GTPrefix,referencePath, variantCalledReads,hybridLongReads,mappedLongReads,statisticPath]
    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    statisticReadInfoFile = os.path.join(statisticPath, "statisticReadInfo.tsv")
    pFile = open(statisticReadInfoFile, "a")
    pFile.write("Read count\tTotal bases\tN50\tMedian length\tMean length\tTotal coverage\ttestName\n")
    pFile.close()

    for longReadMethod in longReadMethods:
        for i in range(len(ratio)):
            ratio_list = ratio[i]
            coverage_ra = coverages[i]
            for length in lengths:
                for coverage in coverage_ra:
                    depth = int(coverage)*int(ratio_list[0])
                    virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                    long_reads_file = os.path.join(hybridLongReads, virtualName + ".fastq.gz")

                    total_cov = 0
                    for r in ratio_list:
                        total_cov += int(coverage)*int(r)

                    s = 'bash %s %s %s %s %s' % (code_path,long_reads_file,statisticReadInfoFile,virtualName,total_cov)
                    call(s)


