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
                           "ratios": [],
                           "strains":[],
                           "threads": 0,
                           "max_ID": 0,
                           "min_len": 0,
                           "min_ovl": 0,
                           "min_sim": 0,
                           "min_overlap": 0,
                           "min_ovl_len": 0}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","coverages","genomes","strains","ratios"}:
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
    ratios = benchmarkParameters["ratios"]
    strains = benchmarkParameters["strains"]
    coverages = benchmarkParameters["coverages"]
    longReadMethod = benchmarkParameters["longReadMethod"]

    hybridPath=os.path.join(main_path, "virtualPolyploids/")
    GTPrefix = os.path.join(main_path, "groundTruth/")
    referencePath = os.path.join(main_path,"reference/",species)
    GTMappedPrefix = os.path.join(main_path, "groundTruth/Mapped")

    variantCalledReads=os.path.join(hybridPath, "Variants/")
    hybridRawReads=os.path.join(hybridPath, "rawReads/")
    hybridLongReads=os.path.join(hybridRawReads, "longReads/")
    mappedLongReads=os.path.join(hybridPath, "Mapped/longReads/")

    ref_path=os.path.join(referencePath,ref_name+".fasta")

    statisticPath=os.path.join(main_path, "accuracyMetrics/table")

    all_paths = [hybridPath, GTPrefix,referencePath, variantCalledReads,hybridLongReads,mappedLongReads,statisticPath]
    for path in all_paths:
        os.makedirs(path, exist_ok=True)

    statisticReadInfoFile = os.path.join(statisticPath, "statisticReadInfo.tsv")
    # pFile = open(statisticReadInfoFile, "a")
    # pFile.write("Read count\tTotal bases\tN50\tMedian length\tMean length\tTotal coverage\ttestName\n")
    # pFile.close()

    # for i in range(len(ratios)):
    #     ra = ratios[i]
    #     cov = coverages[i]
    #     for strain in strains:
    #         strain = int(strain)
    #         virtualName = ref_name+"_strain"+str(strain)+"_ratio"+str(ra)+"_cov"+str(cov)

    #         long_reads_file = os.path.join(hybridLongReads, virtualName + ".fastq.gz")

    #         total_cov = 0
    #         for j in range(strain):
    #             total_cov += int(cov)+ j*int(ra)

    #         s = 'bash %s %s %s %s %s' % (code_path,long_reads_file,statisticReadInfoFile,virtualName,total_cov)
    #         call(s)

    pFile = open(statisticReadInfoFile, "a")
    pFile.write("Genome length\tGenome file\n")
    pFile.close()

    num_strains = 6
    for i in range(int(num_strains)):
        genome_file = os.path.join(referencePath, genomes[i]+".fasta")
        statistic_genome = compute_ref_length(genome_file)
        pFile = open(statisticReadInfoFile, "a")
        for name, length in statistic_genome.items():
            pFile.write(str(length)+"\t"+genomes[i]+"\n")
        pFile.close()


