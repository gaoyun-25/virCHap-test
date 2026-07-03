import sys
import os
import random
import io
import gzip
import subprocess
import pysam
import glob
import ot
import numpy as np
import re
from functools import partial

class FastaError(Exception):
    pass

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
                           "max_ID": [],
                           "min_len": [],
                           "min_ovl": [],
                           "min_sim": [],
                           "min_overlap": [],
                           "min_ovl_len": [],
                           "min_sim_first":[],
                           "min_abundance":[],
                           "min_overlap_len_first":[],
                           "min_ovl_len_first":[],
                           "igda_r":[],
                           "igda_l":[],
                           "igda_q":[],
                           "strainline_topk":[],
                           "strainline_minSeedLen":[],
                           "devider_preset":[],
                           "rvhaplo_mcl_inflation":[],
                           "rvhaplo_lar_cluster":[],
                           "haplodmf_w":[]}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","coverages","genomes","lengths","num_strains","diff","igda_r","igda_l","igda_q","strainline_topk","strainline_minSeedLen","devider_preset","rvhaplo_mcl_inflation","rvhaplo_lar_cluster","haplodmf_w","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance","min_overlap_len_first","min_ovl_len_first"}:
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


def loadVCFInformation(vcfFilePath):
    VCFInformation={}
    vcfFile=open(vcfFilePath,"r")
    for line in vcfFile:
        line=line.strip("\n")
        if "#" not in line:
            line=line.split("\t")
            chromosome=line[0]
            position=line[1]
            SNPs=[line[3]]+line[4].split(",")
            VCFInformation.setdefault(chromosome,{})
            VCFInformation[chromosome][position]=SNPs
    vcfFile.close()
    return VCFInformation

def loadClusteredReadName(clusterReadFile):
    # cid:rid
    ClusteredReads = dict()
    with open(clusterReadFile) as f:
        for line in f:
            line = line.strip().split("\t")
            ClusteredReads.setdefault(line[0], set())
            ClusteredReads[line[0]].add(line[1])

    return ClusteredReads

def loadnPhaseClusteredReadName(clusterReadFile):
    # cid:rid
    ClusteredReads = dict()
    with open(clusterReadFile) as f:
        for line in f:
            line = line.strip().split("\t")
            ClusteredReads.setdefault(line[0], set())
            ClusteredReads[line[0]].add(line[1].split("_VCSTTP")[0])

    return ClusteredReads


def getPhasedSNPsFromBAM(bam_file, reference_file, out_tsv):
    # bam = pysam.AlignmentFile(bam_file, "rb")
    reference = pysam.FastaFile(reference_file)

    snps = dict()
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam.fetch():
            # 只保留primary 比对
            if read.is_duplicate or read.is_unmapped or read.is_supplementary or read.is_secondary:
                continue
            for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
                if query_pos is None or ref_pos is None:
                    continue
                read_base = read.query_sequence[query_pos]
                ref_base = reference.fetch(read.reference_name, ref_pos, ref_pos+1)
                if read_base != ref_base:
                    if ref_pos not in snps:
                        snps[ref_pos] = {
                            'ref_base': ref_base,
                            'alt_bases': [read_base],
                        }
                    else:
                        if read_base not in snps[ref_pos]['alt_bases']:
                            snps[ref_pos]['alt_bases'].append(read_base)

    haplotigs_snps = {}
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam.fetch():
            if read.is_duplicate or read.is_unmapped or read.is_supplementary or read.is_secondary:
                continue
            chrom = bam.get_reference_name(read.reference_id)
            haplotig_name = read.query_name
            haplotigs_snps.setdefault(haplotig_name, dict())
            haplotigs_snps[haplotig_name].setdefault(chrom, dict())
            for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
                if ref_pos in snps:
                    if query_pos is None or ref_pos is None:
                        continue
                    read_base = read.query_sequence[query_pos]
                    ref_base = reference.fetch(read.reference_name, ref_pos, ref_pos+1)
                    if read_base == snps[ref_pos]['ref_base'] or read_base in snps[ref_pos]['alt_bases']:
                        haplotigs_snps[haplotig_name][chrom].setdefault(ref_pos, dict())
                        haplotigs_snps[haplotig_name][chrom][ref_pos] = read_base

    haplotigs_snps_text = ""
    for haplotig_name, haplotig_snps in haplotigs_snps.items():
        for chrom, SNPs in haplotig_snps.items():
            for pos, base in SNPs.items():
                haplotigs_snps_text += haplotig_name+"\t"+chrom+"\t"+str(pos+1)+"\t"+base+"\n"

    with open(out_tsv, "w") as f:
        f.write(haplotigs_snps_text)

    # Close files
    bam.close()
    reference.close()

    return None

def FAResultsTranslator(resultsFa, reference_file, AccuracyCalculationPath,virtualName, predict_tsv):
    # get predict_results.bam
    predict_sort_bam = os.path.join(AccuracyCalculationPath, virtualName+"_haplotypes.sort.bam")
    p = subprocess.run(["minimap2","--MD", "-a", reference_file, resultsFa,"|", "samtools", "sort", "-o",predict_sort_bam],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)
    p = subprocess.run(["samtools","index", predict_sort_bam],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    getPhasedSNPsFromBAM(predict_sort_bam, reference_file, predict_tsv)


def RVHaploAbundance(resultsFa):
    abundances = dict()
    with open(resultsFa) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()[1:]
                line_list = line.split("_")
                if "abundance" in line_list:
                    index = line_list.index("abundance")
                    abundances[line] = float(line_list[index+1])

    return abundances

def loadClusteredReadNameFromBam(cluster_bam):
    query_set = set()
    with pysam.AlignmentFile(cluster_bam, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            query_set.add(read.query_name)

    return query_set

def loadRVHaploClusteredReadName(PhasingReadsResultPath, abundances):
    cluster_read_files = glob.glob(os.path.join(PhasingReadsResultPath, "*_sorted.bam"))
    PhasingReadsResults = dict()
    for cluster_read_file in cluster_read_files:
        cluster_read_file_name = os.path.basename(cluster_read_file)
        cluster_id = cluster_read_file_name.split("_")[1]
        match_haplotig_name = ""
        for haplotig_name in abundances.keys():
            haplotig_id = haplotig_name.split("_")[1]
            if haplotig_id == cluster_id:
                match_haplotig_name = haplotig_name
        if match_haplotig_name != "":
            PhasingReadsResults[match_haplotig_name] = loadClusteredReadNameFromBam(cluster_read_file)

    return PhasingReadsResults


def CliqueSNVAbundance(resultFa):
    abundances = dict()
    with open(resultFa) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()[1:]
                line_list = line.split("_")
                abundances[line] = float(line_list[2])
    return abundances

def loadCliqueSNVClusteredReadName(result_reads_file):
    PhasingReadsResults = dict()
    with open(result_reads_file) as f:
        for line in f:
            line = line.strip()
            if line[0] == ">":
                cid = line[1:]
                PhasingReadsResults.setdefault(cid, set())
            else:
                PhasingReadsResults[cid].add(line)

    return PhasingReadsResults

def StrainlineAbundance(haplotypeFa):
    abundances = dict()
    with open(haplotypeFa) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()[1:]
                line_list = line.split()
                abundances[line_list[0]] = float(line_list[2].split("=")[1])

    return abundances

def deviderAbundance(resultFa):
    abundances = dict()
    with open(resultFa) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()[1:]
                line = line.split(" ")[0]
                abundance = float(line.split(',')[-2].split(':')[-1]) / 100
                abundances[line] = float(abundance)
    return abundances


def nTChapAbundance(haplotypeFa):
    abundances = dict()
    with open(haplotypeFa) as f:
        for line in f:
            if line[0] == ">":
                line = line.strip()[1:]
                abundance = line.split(',')[0].split('_')[-1]
                abundances[line] = float(abundance)
    return abundances


def loaddeviderClusteredReadName(PhasingReadsResultPath, abundances):
    PhasingReadsResults = dict()
    cids = dict()
    for cid in abundances.keys():
        cids[cid.split(",Abundance")[0]] = cid

    with open(PhasingReadsResultPath) as f:
        for line in f:
            line = line.strip().split("\t")
            tmp_cid = ",".join(line[0:3])
            read_ids = set(line[3:])
            if tmp_cid in cids:
                PhasingReadsResults[cids[tmp_cid]] = read_ids

    return PhasingReadsResults


def getTruePhases(truthTxtPath):
    referenceDict={}
    truePhaseDict={}
    heterozygosityChecker={}
    sampleNames=[]
    with open(truthTxtPath,"r") as truthTxt:
        for line in truthTxt:
            line=line.strip("\n").split("\t")
            if line[0]=="chrom":
                sampleNames = line[4:]
            else:
                chromosome=line[0]
                SNPPosition=line[1]
                refSNP=line[2]
                SNPs=line[3].split(",")
                haps = line[4:]
                for i in range(len(haps)):
                    SNP = haps[i]
                    fullSNP=chromosome+":"+SNPPosition+"="+SNP
                    truePhaseDict.setdefault(chromosome,{})
                    truePhaseDict[chromosome].setdefault(SNPPosition, {})
                    truePhaseDict[chromosome][SNPPosition].setdefault(sampleNames[i],set())
                    truePhaseDict[chromosome][SNPPosition][sampleNames[i]].add(fullSNP)
                    heterozygosityChecker.setdefault(chromosome, {})
                    heterozygosityChecker[chromosome].setdefault(SNPPosition, set())
                    heterozygosityChecker[chromosome][SNPPosition].add(SNP)

    # 得到杂合的truth
    heterozygousPhaseDict={}
    for chromosome, chromosomeData in truePhaseDict.items():
        heterozygousPhaseDict.setdefault(chromosome,{})
        for SNPPosition, haplotypeData in chromosomeData.items():
            for sampleName, sampleSNPs in haplotypeData.items():
                heterozygousPhaseDict[chromosome].setdefault(sampleName,set())
                for fullSNP in sampleSNPs:
                    if len(heterozygosityChecker[chromosome][SNPPosition])>1:
                        heterozygousPhaseDict[chromosome][sampleName].add(fullSNP)

    return heterozygousPhaseDict

#Now a function to load translated results
def loadPhasingResults(phasingResultFilePath):
    phasingResults={}
    phasingResultFile=open(phasingResultFilePath,"r")
    for line in phasingResultFile:
        line=line.strip("\n").split("\t")
        haplotigName=line[0]
        chromosome=line[1]
        position=line[2]
        SNP=line[3]
        fullSNP=chromosome+":"+position+"="+SNP
        phasingResults.setdefault(chromosome, {})
        phasingResults[chromosome].setdefault(haplotigName,set())
        phasingResults[chromosome][haplotigName].add(fullSNP)
    phasingResultFile.close()
    return phasingResults

#Now a function to compare & calculate, when given a standardized file
def calculateAccuracyMetrics(groundTruthInfo,predictedInfo,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truthAbundance,out_metaquast):
    accuracyData={"bestScore":{"Total":0},"totalTruePositives":{},"totalFalsePositives":{},"totalFalseNegatives":{},"results":{}, "readsClusterAccuracy":{}}
    #Initializing
    haplotypeNames=set()
    nContigs=0
    for chromosome, haplotypes in groundTruthInfo.items():
        for haplotypeName, SNPs in haplotypes.items():
            nContigs+=1
            haplotypeNames.add(haplotypeName)
            accuracyData["bestScore"].setdefault(haplotypeName,0)
            accuracyData["bestScore"][haplotypeName]+=len(SNPs)
            accuracyData["bestScore"]["Total"]+=len(SNPs)
            accuracyData["totalTruePositives"].setdefault(haplotypeName, 0)
            accuracyData["totalFalsePositives"].setdefault(haplotypeName,0)
            accuracyData["totalFalseNegatives"].setdefault(haplotypeName,set())
            SNPPos=set([fullSNP.split("=")[0] for fullSNP in SNPs])
            accuracyData["totalFalseNegatives"][haplotypeName]=accuracyData["totalFalseNegatives"][haplotypeName].union(SNPPos)
            accuracyData["readsClusterAccuracy"].setdefault(haplotypeName,dict())
            accuracyData["readsClusterAccuracy"][haplotypeName]["Total"] = 0
            accuracyData["readsClusterAccuracy"][haplotypeName]["nTrueReads"] = 0

    nHaplotigs=0
    for chromosome, haplotypes in predictedInfo.items():
        for predictionName, SNPs in haplotypes.items():
            nHaplotigs+=1  # 针对predict中每条染色体每个块中的snps pos都找他们跟ground truth中哪个菌株更相似，用TP/块中snps数
            closestHaplotypeName,TP,FP,FNPos=getBestMatch(SNPs,groundTruthInfo)
            if closestHaplotypeName=="None":
                closestHaplotypeName=random.choice(list(haplotypeNames))
            accuracyData["totalTruePositives"][closestHaplotypeName]+=TP
            accuracyData["totalFalsePositives"][closestHaplotypeName]+=FP
            accuracyData["totalFalseNegatives"][closestHaplotypeName].difference_update(FNPos)
            if PhasingReadsResults == None:
                continue
            if predictionName in PhasingReadsResults:
                readNameSet = PhasingReadsResults[predictionName]
                for readName in readNameSet:
                    accuracyData["readsClusterAccuracy"][closestHaplotypeName]["Total"] += 1
                    readHap = ReadsHaplotypes[readName]
                    if readHap == closestHaplotypeName:
                        accuracyData["readsClusterAccuracy"][closestHaplotypeName]["nTrueReads"] += 1

    accuracyData["results"]["nHaplotigs"]=nHaplotigs
    accuracyData["results"]["nContigs"]=nContigs
    accuracyData["results"]["nHaplotigs pre haplotype"] = round(nHaplotigs/nContigs,2)
    fullTP=0
    fullFP=0
    fullFN=0
    readsAccurTotal = 0
    readsAccurTrue = 0

    for haplotypeName in haplotypeNames:
        accuracyData["results"].setdefault(haplotypeName,{"TP":0,"FP":0,"FN":0})
        TP=accuracyData["totalTruePositives"][haplotypeName]
        FP=accuracyData["totalFalsePositives"][haplotypeName]
        FN=len(accuracyData["totalFalseNegatives"][haplotypeName])
        # total=TP+FP+FN
        fullTP+=TP
        fullFP+=FP
        fullFN+=FN
        accuracyData["totalFalseNegatives"][haplotypeName]=len(accuracyData["totalFalseNegatives"][haplotypeName])
        # accuracyData["results"][haplotypeName]["TP"]=round(TP/total*100,2)
        # accuracyData["results"][haplotypeName]["FP"]=round(FP/total*100,2)
        # accuracyData["results"][haplotypeName]["FN"]=round(FN/total*100,2)
        if TP+FP == 0:
            accuracyData["results"][haplotypeName]["precision"]=0
        else:
            accuracyData["results"][haplotypeName]["precision"]=round(TP/(TP+FP)*100,2)
        if TP+FN == 0:
            accuracyData["results"][haplotypeName]["recall"]=0
        else:
            accuracyData["results"][haplotypeName]["recall"]=round(TP/(TP+FN)*100,2)
        if PhasingReadsResults == None:
            continue
        readsAccurTotal += accuracyData["readsClusterAccuracy"][haplotypeName]["Total"]
        readsAccurTrue += accuracyData["readsClusterAccuracy"][haplotypeName]["nTrueReads"]
    # fullTotal=fullTP+fullFP+fullFN
    accuracyData["results"]["all"]={}
    # accuracyData["results"]["all"]["TP"]=round(fullTP/fullTotal*100,2)
    # accuracyData["results"]["all"]["FP"]=round(fullFP/fullTotal*100,2)
    # accuracyData["results"]["all"]["FN"]=round(fullFN/fullTotal*100,2)
    if fullTP+fullFP == 0:
        accuracyData["results"]["all"]["precision"]=0
    else:
        accuracyData["results"]["all"]["precision"]=round(fullTP/(fullTP+fullFP)*100,2)
    if fullTP+fullFN == 0:
        accuracyData["results"]["all"]["recall"]=0
    else:
        accuracyData["results"]["all"]["recall"]=round(fullTP/((fullTP+fullFN))*100,2)
    if PhasingReadsResults == None:
        readsClusterAccuracy = -1
    else:
        if readsAccurTotal != 0:
            readsClusterAccuracy = round(readsAccurTrue/readsAccurTotal*100,2)
        else:
            readsClusterAccuracy = 0

    # 计算F1分数
    denom = (2*fullTP)+fullFN+fullFP
    if denom == 0:
        F1 = 0
    else:
        F1 = round((2*fullTP)/denom,2)
    # 在此处换上(若多个haplotigs组成一个haplotype，此时hamm和abundance怎么计算---metabat2 可以)
    # devider 评价时，是每个haplotig 单独算
    hamming_acc, af, af_snps, reads_accuracy = af_and_acc(predictedInfo, groundTruthInfo, PhasingReadsResults, ReadsHaplotypes)
    if abundances == None:
        emd = -1
    else:
        emd = wasserstein_distance(predictedInfo, groundTruthInfo, abundances, truthAbundance)
    accuracyData["results"].setdefault("all",dict())
    accuracyData["results"]["all"]["hamming_error"] = hamming_acc
    accuracyData["results"]["all"]["recovered"] = af
    accuracyData["results"]["all"]["recovered_snps"] = af_snps
    accuracyData["results"]["all"]["EMD"] = emd
    accuracyData["results"]["all"]["reads_accuracy"] = reads_accuracy
    accuracyData["results"]["all"]["F1"] = F1
    indels_per_100kbp = float(out_metaquast["# indels per 100 kbp"])/100000
    mismatch_per_100kbp = float(out_metaquast["# mismatches per 100 kbp"])/100000
    ER = (indels_per_100kbp+mismatch_per_100kbp)*100
    resultTable=testInfo+[accuracyData["results"]["all"]["precision"],accuracyData["results"]["all"]["recall"],accuracyData["results"]["all"]["F1"],readsClusterAccuracy,out_metaquast["NGA50"],accuracyData["results"]["all"]["EMD"],accuracyData["results"]["nHaplotigs pre haplotype"],accuracyData["results"]["nHaplotigs"],accuracyData["results"]["nContigs"],ER]
    accuracyLine="\t".join([str(element) for element in resultTable])
    pFile = open(accuracyMetricFile, "a")
    pFile.write(accuracyLine+"\n")
    pFile.close()
    print(accuracyLine)


def getBestMatch(predictedSNPs,groundTruthInfo):
    bestScore=0
    bestScoreDetail=("None",0,0,set())
    for SNP in predictedSNPs:
        chromosome=SNP.split(":")[0]
        break
    for haplotypeName, trueSNPs in groundTruthInfo[chromosome].items():
        TPScore=len(predictedSNPs&trueSNPs)
        posSNPs=set([fullSNP.split("=")[0] for fullSNP in predictedSNPs])
        posTrueSNPs=set([fullSNP.split("=")[0] for fullSNP in trueSNPs])
        commonPos=posSNPs&posTrueSNPs
        FPScore=0
        FPCandidates=predictedSNPs.difference(trueSNPs)
        for FPCandidate in FPCandidates:
            if FPCandidate.split("=")[0] in commonPos:
                FPScore+=1
        commonPosNumber=len(commonPos)
        noiseScore = len(posSNPs.difference(posTrueSNPs))  # Sometimes there are predictions that aren't in the ground truth, not sure how to handle this
        missingScore=commonPosNumber+noiseScore-(TPScore+FPScore) #Adding noiseScore since it's not a TP, or a FP in the sense we're using it, or missing.
        # localScore=TPScore/(TPScore+FPScore+missingScore)  # 分母是针对predict的base数
        if TPScore+FPScore == 0:
            bestScoreDetail=("None",TPScore,FPScore,commonPos)
        else:
            localScore=TPScore/(TPScore+FPScore)
            if localScore>bestScore:
                bestScore=localScore
                bestScoreDetail=(haplotypeName,TPScore,FPScore,commonPos)
    return bestScoreDetail

def subsetTruePhases(groundTruthDict,subsetFile,hybridVCFPrefix):
    VCFInfo=loadVCFInformation(os.path.join(hybridVCFPrefix,subsetFile))
    subsetPositions=set()
    for chromosome, chromosomeData in VCFInfo.items():  # 模拟数据的vcf snp pos
        for SNPPosition in chromosomeData.keys():
            subsetPositions.add(chromosome+":"+SNPPosition)
    truePhaseSubset={}
    for chromosome, haplotypeData in groundTruthDict.items():  # 以模拟vcf pos为准，筛选ground truth中与其共有的pos，记录下这些pos的ground truth情况
        truePhaseSubset.setdefault(chromosome,{})
        for haplotypeName, SNPSet in haplotypeData.items():
            truePhaseSubset[chromosome].setdefault(haplotypeName,set())
            for fullSNP in SNPSet:
                if fullSNP.split("=")[0] in subsetPositions:  #fullSNP='NC_001133.9:33512=G'
                    truePhaseSubset[chromosome][haplotypeName].add(fullSNP)
    return truePhaseSubset


def loadReadsHaplotypes(longReadsFiles):

    readsHaplotypes = dict()
    for longReadsFile in longReadsFiles:
        gz = gzip.open(longReadsFile, "rb")
        handle = io.BufferedReader(gz)

        for num, line in enumerate(handle):
            line = line.strip()
            if not line:
                continue
            if num % 4 == 0:
                if line[0:1] != b"@":
                    raise FastaError("Fastq format error: {0} at line {1}".format(handle.name, num))
                line = line[1:].split()
                read_name = line[0].decode()
                haplotype_name = line[1].split(b",")[0].decode()
                # hap_1#CP048984.1
                readsHaplotypes[read_name] = haplotype_name

    return readsHaplotypes


def hamming_distance(snp_dict1, snp_dict2):
    # snp_dict1 dict --> [chr:pos]=base
    distance = 0
    for pos in snp_dict1:
        if pos in snp_dict2:
            if snp_dict1[pos] != snp_dict2[pos]:
                distance += 1
    return distance

def af_and_acc(predictedInfo, groundTruthInfo, PhasingReadsResults, ReadsHaplotypes):
    scores = []
    covered_bases = dict()
    covered_snps = dict()
    truth_position_length = dict()
    af = []
    total_reads = 0
    true_reads = dict()
    af_snps = []

    groundTruthSNPs = dict()
    for chromosome, haplotypes in groundTruthInfo.items():
        for haplotype_name, SNPs in haplotypes.items():
            truth_snps = dict()
            truth_position_length.setdefault(haplotype_name, set())
            for SNP in SNPs:
                pos_base = SNP.split("=")
                truth_snps[pos_base[0]] = pos_base[1]
                truth_position_length[haplotype_name].add(pos_base[0])
            groundTruthSNPs.setdefault(chromosome, dict())
            groundTruthSNPs[chromosome][haplotype_name] = truth_snps
            covered_bases.setdefault(haplotype_name, set())
            covered_snps.setdefault(haplotype_name, set())
            true_reads.setdefault(haplotype_name, 0)

    for chromosome, haplotigs in predictedInfo.items():
        if chromosome in groundTruthSNPs.keys():
            haplotypes = groundTruthSNPs[chromosome]
            for prediction_name, SNPs in haplotigs.items():
                predict_snps = dict()
                for SNP in SNPs:
                    pos_base = SNP.split("=")
                    predict_snps[pos_base[0]] = pos_base[1]
                best_score = sys.maxsize
                best_id = ""
                for haplotype_name, truth_snps in haplotypes.items():
                    score = hamming_distance(predict_snps, truth_snps)
                    if score < best_score:
                        best_score = score
                        best_id = haplotype_name
                for pos,base in predict_snps.items():
                    covered_bases[best_id].add(pos)
                    covered_snps[best_id].add(pos+"="+base)
                scores.append(best_score / len(haplotypes[best_id]))

                if PhasingReadsResults == None:
                    continue
                if prediction_name in PhasingReadsResults:
                    readNameSet = PhasingReadsResults[prediction_name]
                    for readName in readNameSet:
                        total_reads += 1
                        readHap = ReadsHaplotypes[readName]
                        if readHap == best_id:
                            true_reads[best_id] += 1

    af = []
    for hid, poses in covered_bases.items():
        common_pos = poses & truth_position_length[hid]
        af.append(len(common_pos)/len(truth_position_length[hid]))
    for hid, snps in covered_snps.items():
        common_snps = set()
        truth_snps = set()
        for chromosome, haplotypes in groundTruthInfo.items():
            common_snps.update(snps & haplotypes[hid])
            truth_snps.update(haplotypes[hid])
        af_snps.append(len(common_snps)/len(truth_snps))

    # 计算在hammSNP下，reads被分配的准确度
    if total_reads == 0:
        reads_accuracy = 0
    else:
        reads_accuracy = sum(true_reads.values())/total_reads*100

    af = np.sum(af)/len(af)  # sum(每个haplotig恢复的af)/truth hap个数
    af_snps = np.sum(af_snps)/len(af_snps)
    if len(scores) == 0:
        hamming_acc = 1
    else:
        hamming_acc = np.sum(scores)/len(scores)  # sum(每个haplo的hamm/tru长)/predict hap个数
    return round(hamming_acc*100,2), round(af*100,2), round(af_snps*100,2),round(reads_accuracy,2)


def wasserstein_distance(predictedInfo, groundTruthInfo, abundances, genomes_to_coverages):
    groundTruthSNPs = dict()
    for chromosome, haplotypes in groundTruthInfo.items():
        for haplotype_name, SNPs in haplotypes.items():
            truth_snps = dict()
            for SNP in SNPs:
                pos_base = SNP.split("=")
                truth_snps[pos_base[0]] = pos_base[1]
            groundTruthSNPs.setdefault(chromosome, dict())
            groundTruthSNPs[chromosome][haplotype_name] = truth_snps

    # if len(snp_vec) == 0:
    #     return None

    abundances_tmp = dict()
    for chromosome, haplotigs in predictedInfo.items():
        for name in haplotigs.keys():
            abundances_tmp[name] = abundances[name]
    abundances = abundances_tmp

    abundance_list = list(abundances.values())
    if len(abundance_list) == 0:
        return None

    M = []
    predict_names = list(abundances)
    w1 = [x/np.sum(abundance_list) for x in abundance_list]
    # 这个w1适合一个genome(即一条DNA的情况)；可以改成每条染色体的单独看(sum(d)/len(chr个数))，有必要吗？？需要的时候再改吧！
    true_qnames = list(genomes_to_coverages)
    w2 = [genomes_to_coverages[qname] for qname in true_qnames]
    for chromosome, haplotigs in predictedInfo.items():
        if chromosome in groundTruthSNPs.keys():
            haplotypes = groundTruthSNPs[chromosome]
            for predict_name in predict_names:
                SNPs = haplotigs[predict_name]
                predict_snps = dict()
                for SNP in SNPs:
                    pos_base = SNP.split("=")
                    predict_snps[pos_base[0]] = pos_base[1]
                list2 = []
                for haplotype_name in true_qnames:
                    truth_snps = haplotypes[haplotype_name]
                    list2.append(hamming_distance(predict_snps, truth_snps))
                M.append(list2)

    d = ot.emd2(w1, w2, M)
    return d

def get_abundance(PhasingResults):
    abundances = dict()
    for chromosome, cluster in PhasingResults.items():
        for cid in cluster.keys():
            ab = cid.split("_")[-1]
            abundances[cid] = float(ab)
    return abundances

def run_metaquast(haplotypes_fa, results_fa, out_dir,threads,metaquast_mincontig):

    p = subprocess.run(["metaquast.py","-r", haplotypes_fa, "--min-contig", metaquast_mincontig,"-o", out_dir, "--unique-mapping", "-t",threads, results_fa],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    haplotypes_fa_file = os.path.basename(haplotypes_fa)
    haplotypes_fa_file_name = haplotypes_fa_file.split(".")[0]
    report_tsv = os.path.join(out_dir, "runs_per_reference", haplotypes_fa_file_name,"report.tsv")
    output_stats = {"# contigs":-1,"Genome fraction (%)":-1,"N50":-1,"NGA50":-1,"NA50":-1,"NG50":-1,"Duplication ratio":-1,"# N's per 100 kbp":-1,"# mismatches per 100 kbp":-1,"# indels per 100 kbp":-1}

    if os.path.exists(report_tsv):
        with open(report_tsv) as f:
            for line in f:
                line = line.strip().split("\t")
                if line[0] in output_stats:
                    output_stats[line[0]] = (line[1])

    return output_stats

def run_metaquast_cliquesnv(haplotypes_fa, results_fa, out_dir,threads,metaquast_mincontig):
    # 将results_fa中的"-"替换成"N"
    pattern = re.compile(r'[^ACGTNacgtn]')
    replace_with_n = partial(pattern.sub, 'N')
    replace_results_fa = results_fa+".clean.fasta"
    with open(results_fa) as infile, open(replace_results_fa, 'w') as outfile:
        for line in infile:
            line = line.strip()
            if line.startswith('>'):
                outfile.write(line+"\n")
            else:
                outfile.write(replace_with_n(line)+"\n")

    p = subprocess.run(["metaquast.py","-r", haplotypes_fa, "--min-contig", metaquast_mincontig,"-o", out_dir, "--unique-mapping", "-t",threads, replace_results_fa],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)

    haplotypes_fa_file = os.path.basename(haplotypes_fa)
    haplotypes_fa_file_name = haplotypes_fa_file.split(".")[0]
    report_tsv = os.path.join(out_dir, "runs_per_reference", haplotypes_fa_file_name,"report.tsv")
    output_stats = {"# contigs":-1,"Genome fraction (%)":-1,"N50":-1,"NGA50":-1,"NA50":-1,"NG50":-1,"Duplication ratio":-1,"# N's per 100 kbp":-1,"# mismatches per 100 kbp":-1,"# indels per 100 kbp":-1}

    if os.path.exists(report_tsv):
        with open(report_tsv) as f:
            for line in f:
                line = line.strip().split("\t")
                if line[0] in output_stats:
                    output_stats[line[0]] = (line[1])

    return output_stats

def no_outputs(testInfo):
    resultTable=testInfo+["-"]*18
    accuracyLine="\t".join([str(element) for element in resultTable])
    pFile = open(accuracyMetricFile, "a")
    pFile.write(accuracyLine+"\n")
    pFile.close()

    return None

if __name__ == "__main__":
    # Load parameters
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)
    phasingMethods=sys.argv[2:]

    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    threads=benchmarkParameters["threads"]
    genomes=benchmarkParameters["genomes"]
    diff = benchmarkParameters["diff"]
    num_strains = benchmarkParameters["num_strains"]
    lengths = benchmarkParameters["lengths"]
    coverages = benchmarkParameters["coverages"]
    longReadMethods = benchmarkParameters["longReadMethod"]

    hybridPath=os.path.join(main_path, "virtualPolyploids/")
    GTPrefix = os.path.join(main_path, "groundTruth/")
    referencePath = os.path.join(main_path,"reference/",species)

    variantCalledPath=os.path.join(hybridPath, "Variants/")
    hybridRawReads=os.path.join(hybridPath, "rawReads/")
    hybridLongReads=os.path.join(hybridRawReads, "longReads/")
    hybridLongMapPrefix=os.path.join(hybridPath, "Mapped/longReads/")

    predictionPath=os.path.join(main_path, "phasingPredictions/")
    referenceFilePath=os.path.join(referencePath,ref_name+".1.fasta")
    accuracyMetricPath=os.path.join(main_path, "accuracyMetrics/")
    accuracyMetricFile=os.path.join(accuracyMetricPath, "accuracyMetrics_paras.tsv")

    accuracyCalculationPath=os.path.join(main_path, "accuracyCalculations/")

    PhasingPrefix=os.path.join(main_path, "phasingPredictions/nTChap_paras/")
    RVHaploPrefix=os.path.join(main_path, "phasingPredictions/RVHaplo_paras/")
    HaploDMFPrefix=os.path.join(main_path, "phasingPredictions/HaploDMF_paras/")
    StrainlinePrefix=os.path.join(main_path, "phasingPredictions/Strainline_paras")
    CliqueSNVPrefix=os.path.join(main_path, "phasingPredictions/CliqueSNV")
    iGDAPrefix=os.path.join(main_path, "phasingPredictions/iGDA_paras")
    deviderPrefix = os.path.join(main_path, "phasingPredictions/devider_paras")

    nPhasePrefix=os.path.join(main_path,"phasingPredictions/nPhase")

    allPaths=[accuracyMetricPath,accuracyCalculationPath]

    logPath=os.path.join(main_path, "log/")
    allPaths.append(logPath)

    for path in allPaths:
        os.makedirs(path, exist_ok=True)

    #Prepare log

    fullLogPath=os.path.join(logPath, "phasingLog.txt")
    logText=""

    pFile = open(accuracyMetricFile, "a")
    pFile.write("#tool\ttest name\tprecision (%)\trecall (%)\tF1\treadClusterAccuracy (%)\tNGA50 (bp)\tEarth mover's distance\tnHaplotigs per haplotypes\tnContigs\tnHaplotypes\tER (%)\n")
    pFile.close()

    # max_ID = benchmarkParameters["max_ID"]
    # min_len = benchmarkParameters["min_len"] 
    # min_ovl = benchmarkParameters["min_ovl"]  
    # min_sim = benchmarkParameters["min_sim"] 
    # min_overlap = benchmarkParameters["min_overlap"] 
    # min_ovl_len = benchmarkParameters["min_ovl_len"] 
    # min_sim_first = benchmarkParameters["min_sim_first"]
    # min_abundance = benchmarkParameters["min_abundance"]
    # min_overlap_len_first = benchmarkParameters["min_overlap_len_first"]
    # min_ovl_len_first = benchmarkParameters["min_ovl_len_first"]

    truePhaseDict={} #Will hold the ground truth of individual virtual strains
    allSubsets={} #Will hold the subset ground truth of individual virtual strains
    AllReadsHaplotypes= {}
    truthAbundances = dict()
    # 真实的haplotype与cov无关哎

    for j in range(len(diff)):
        d = diff[j]
        coverage = coverages[j]
        for num_strain in num_strains:
            if int(d) > 0:
                total_ab = int(num_strain)+(int(num_strain)*(int(num_strain)-1)*int(d))/2
            truthAbundance = dict()
            for i in range(int(num_strain)):
                if int(d) > 0:
                    truthAbundance[genomes[i]+".1"] = (i+1) / total_ab
                else:
                    truthAbundance[genomes[i]+".1"] = 1/int(num_strain)
            truePhaseGenotypes=[]
            truth_name = ref_name+"_n"+num_strain
            truth_file = os.path.join(GTPrefix, truth_name+".tsv")
            truePhaseDict[truth_name] = getTruePhases(truth_file)

            for length in lengths:
                for longReadMethod in longReadMethods:
                    virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                    subsetFileName=virtualName+".vcf"
                    allSubsets[subsetFileName]=subsetTruePhases(truePhaseDict[truth_name],subsetFileName,variantCalledPath)
                    truthAbundances[subsetFileName] = truthAbundance

                    longReadsPaths = list()
                    for i in range(int(num_strain)):
                        if int(d) == 0:
                            depth_read = int(coverage)
                        else:
                            depth_read = int(coverage)*(i+int(d))
                        genome = genomes[i]
                        longReadsPath = os.path.join(hybridLongReads, virtualName+"_"+genome+"_"+str(depth_read)+"X.fastq.gz")
                        longReadsPaths.append(longReadsPath)
                    AllReadsHaplotypes[subsetFileName] = loadReadsHaplotypes(longReadsPaths)

    truth_haplotypes_fa_name = "n"+num_strain
    truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
    metaquast_mincontig = "200"
    # metaquast_mincontig = "500"
    # our method
    if "ntchap" in phasingMethods:
        PhasingAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "nTChap")
        os.makedirs(PhasingAccuracyCalculationPrefix, exist_ok=True)
        max_IDs = benchmarkParameters["max_ID"]
        min_lens = benchmarkParameters["min_len"]
        min_ovls = benchmarkParameters["min_ovl"]
        min_sims = benchmarkParameters["min_sim"]
        min_overlaps = benchmarkParameters["min_overlap"]
        min_ovl_lens = benchmarkParameters["min_ovl_len"]
        min_sim_firsts = benchmarkParameters["min_sim_first"]
        min_abundances = benchmarkParameters["min_abundance"]
        min_overlap_len_firsts = benchmarkParameters["min_overlap_len_first"]
        min_ovl_len_firsts = benchmarkParameters["min_ovl_len_first"]
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        for i in range(len(max_IDs)):
                            max_ID = max_IDs[i]
                            min_sim = min_sims[i]
                            min_overlap = min_overlaps[i]
                            min_ovl_len = min_ovl_lens[i]
                            min_ovl = min_ovls[i]
                            min_len = min_lens[i]
                            min_sim_first = min_sim_firsts[i]
                            min_abundance = min_abundances[i]
                            min_overlap_len_first = min_overlap_len_firsts[i]
                            min_ovl_len_first = min_ovl_len_firsts[i]
                            para_name =str(min_ovl)+"_"+str(min_sim)+"_"+str(max_ID)+"_"+str(min_len)+"_"+str(min_overlap)+"_"+str(min_ovl_len)+"_"+str(min_sim_first)+"_"+str(min_abundance)+"_"+str(min_overlap_len_first)+"_"+str(min_ovl_len_first)
                            para_name1 =str(min_ovl)+"_"+str(min_sim)+"_"+str(max_ID)+"_"+str(min_len)+"_"+str(min_overlap)+"_"+str(min_ovl_len)+"_"+str(float(min_sim_first))+"_"+str(min_abundance)+"_"+str(min_overlap_len_first)+"_"+str(min_ovl_len_first)
                            PhasingDefaultSuffix="_"+para_name1+"_variants.tsv"
                            PhasingDefaultReadsSuffix="_"+para_name1+"_clustered_read_name.tsv"
                            PhasingDefaultFaSuffix="_"+para_name1+"_consensus.fasta"
                            virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                            truth_haplotypes_fa_name = "n"+num_strain
                            truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")

                            VCFFileName = "phased"+PhasingDefaultSuffix
                            phasingMethod="Phasing_"+para_name
                            virtualName_para = virtualName+"_"+str(min_ovl)+"_"+str(min_sim)+"_"+str(max_ID)+"_"+str(min_len)+"_"+str(min_overlap)+"_"+str(min_ovl_len)+"_"+str(min_sim_first)+"_"+str(min_abundance)+"_"+str(min_overlap_len_first)+"_"+str(min_ovl_len_first)
                            testInfo=[phasingMethod,virtualName]
                            PhasingResultPrefix = os.path.join(PhasingPrefix, virtualName_para)
                            PhasingResultPath = os.path.join(PhasingResultPrefix, "Phased/", VCFFileName)
                            PhasingReadsResultPath = os.path.join(PhasingResultPrefix, "Phased/", "phased"+PhasingDefaultReadsSuffix)
                            subsetFileName=virtualName+".vcf"
                            predict_tsv = os.path.join(PhasingAccuracyCalculationPrefix, virtualName_para+"_haplotypes.tsv")
                            haplotypeFa = os.path.join(PhasingResultPrefix, "Phased/", "phased"+PhasingDefaultFaSuffix)
                            FAResultsTranslator(haplotypeFa, referenceFilePath, PhasingAccuracyCalculationPrefix,virtualName_para, predict_tsv)
                            if not os.path.exists(haplotypeFa):
                                no_outputs(testInfo)
                                continue
                            abundances = nTChapAbundance(haplotypeFa)
                            PhasingResults = loadPhasingResults(predict_tsv)
                            PhasingReadsResults = loadClusteredReadName(PhasingReadsResultPath)
                            ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                            truth_abundance = truthAbundances[subsetFileName]
                            metaquast_outdir = os.path.join(PhasingAccuracyCalculationPrefix,"metaquast",virtualName_para)
                            os.makedirs(metaquast_outdir, exist_ok=True)
                            out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                            calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance,out_metaquast)

        print("Done calculating ntchap accuracy")

    # rvhaplo
    if "rvhaplo" in phasingMethods:
        RVHaploAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "RVHaplo")
        os.makedirs(RVHaploAccuracyCalculationPrefix, exist_ok=True)
        rvhaplo_mcl_inflations = benchmarkParameters["rvhaplo_mcl_inflation"]
        rvhaplo_lar_clusters = benchmarkParameters["rvhaplo_lar_cluster"]
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        for rvhaplo_mcl_inflation in rvhaplo_mcl_inflations:
                            for rvhaplo_lar_cluster in rvhaplo_lar_clusters:
                                rvhaplo_paras = [rvhaplo_mcl_inflation, rvhaplo_lar_cluster]
                                virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                                truth_haplotypes_fa_name = "n"+num_strain
                                truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                                phasingMethod = "RVHaplo"+"_"+"_".join(rvhaplo_paras)
                                out_name = virtualName+"_"+"_".join(rvhaplo_paras)
                                testInfo=[phasingMethod,virtualName]
                                RVHaploResultPath = os.path.join(RVHaploPrefix, out_name)
                                PhasingReadsResultPath = os.path.join(RVHaploResultPath, "clusters")
                                subsetFileName=virtualName+".vcf"
                                predict_tsv = os.path.join(RVHaploAccuracyCalculationPrefix, virtualName+"_haplotypes.tsv")
                                haplotypeFa = os.path.join(RVHaploResultPath, virtualName+"_haplotypes.fasta")
                                if not os.path.exists(haplotypeFa):
                                    no_outputs(testInfo)
                                    continue
                                FAResultsTranslator(haplotypeFa, referenceFilePath, RVHaploAccuracyCalculationPrefix,virtualName, predict_tsv)
                                abundances = RVHaploAbundance(haplotypeFa)
                                PhasingResults = loadPhasingResults(predict_tsv)
                                if len(abundances) == 1:
                                    # 所有reads被分到同一类
                                    PhasingReadsResults = dict()
                                    reads_bam = os.path.join(RVHaploResultPath, "alignment", virtualName+"_sorted.bam")
                                    for haplotig_name in abundances.keys():
                                        PhasingReadsResults[haplotig_name] = loadClusteredReadNameFromBam(reads_bam)
                                else:
                                    PhasingReadsResults = loadRVHaploClusteredReadName(PhasingReadsResultPath, abundances)
                                ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                                truth_abundance = truthAbundances[subsetFileName]
                                metaquast_outdir = os.path.join(RVHaploAccuracyCalculationPrefix,"metaquast",virtualName)
                                os.makedirs(metaquast_outdir, exist_ok=True)
                                out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                                calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance, out_metaquast)

        print("Done calculating rvhaplo accuracy")

    if "haplodmf" in phasingMethods:
        HaploDMFAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "HaploDMF")
        os.makedirs(HaploDMFAccuracyCalculationPrefix, exist_ok=True)
        haplodmf_ws = benchmarkParameters["haplodmf_w"]

        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        for haplodmf_w in haplodmf_ws:
                            virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                            truth_haplotypes_fa_name = "n"+num_strain
                            truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                            phasingMethod = "HaploDMF"+"_"+str(haplodmf_w)
                            out_name = virtualName+"_"+str(haplodmf_w)
                            testInfo=[phasingMethod,virtualName]
                            HaploDMFResultPath = os.path.join(HaploDMFPrefix, out_name)
                            PhasingReadsResultPath = os.path.join(HaploDMFResultPath, "clusters")
                            subsetFileName=virtualName+".vcf"
                            predict_tsv = os.path.join(HaploDMFAccuracyCalculationPrefix, virtualName+"_haplotypes.tsv")
                            haplotypeFa = os.path.join(HaploDMFResultPath, virtualName+"_haplotypes.fasta")
                            if not os.path.exists(haplotypeFa):
                                no_outputs(testInfo)
                                continue
                            FAResultsTranslator(haplotypeFa, referenceFilePath, HaploDMFAccuracyCalculationPrefix,virtualName, predict_tsv)
                            abundances = RVHaploAbundance(haplotypeFa)
                            PhasingResults = loadPhasingResults(predict_tsv)
                            if len(abundances) == 1:
                                # 所有reads被分到同一类
                                PhasingReadsResults = dict()
                                reads_bam = os.path.join(HaploDMFResultPath, "alignment", virtualName+"_sorted.bam")
                                for haplotig_name in abundances.keys():
                                    PhasingReadsResults[haplotig_name] = loadClusteredReadNameFromBam(reads_bam)
                            else:
                                PhasingReadsResults = loadRVHaploClusteredReadName(PhasingReadsResultPath, abundances)
                            ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                            truth_abundance = truthAbundances[subsetFileName]
                            metaquast_outdir = os.path.join(HaploDMFAccuracyCalculationPrefix,"metaquast",virtualName)
                            os.makedirs(metaquast_outdir, exist_ok=True)
                            out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                            calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance, out_metaquast)

        print("Done calculating haplodmf accuracy")


    # cliquesnv
    if "cliquesnv" in phasingMethods:
        CliqueSNVAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "CliqueSNV")
        os.makedirs(CliqueSNVAccuracyCalculationPrefix, exist_ok=True)
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                        truth_haplotypes_fa_name = "n"+num_strain
                        truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                        phasingMethod = "CliqueSNV"
                        testInfo=[phasingMethod,virtualName]
                        CliqueSNVResultPath = os.path.join(CliqueSNVPrefix, virtualName)
                        subsetFileName=virtualName+".vcf"
                        predict_tsv = os.path.join(CliqueSNVAccuracyCalculationPrefix, virtualName+"_sorted.tsv")
                        haplotypeFa = os.path.join(CliqueSNVResultPath, "sorted.fasta")
                        if not os.path.exists(haplotypeFa):
                            no_outputs(testInfo)
                            continue
                        FAResultsTranslator(haplotypeFa, referenceFilePath, CliqueSNVAccuracyCalculationPrefix,virtualName, predict_tsv)
                        PhasingResults = loadPhasingResults(predict_tsv)
                        abundances = CliqueSNVAbundance(haplotypeFa)
                        PhasingReadsResultPath = os.path.join(CliqueSNVResultPath, "sorted_read_names.txt")
                        PhasingReadsResults = loadCliqueSNVClusteredReadName(PhasingReadsResultPath)
                        ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                        truth_abundance = truthAbundances[subsetFileName]
                        metaquast_outdir = os.path.join(CliqueSNVAccuracyCalculationPrefix,"metaquast",virtualName)
                        os.makedirs(metaquast_outdir, exist_ok=True)
                        out_metaquast = run_metaquast_cliquesnv(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                        calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance,out_metaquast)

        print("Done calculating cliquesnv accuracy")

    # igda
    if "igda" in phasingMethods:
        iGDAAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "iGDA_para")
        os.makedirs(iGDAAccuracyCalculationPrefix, exist_ok=True)
        igda_rs = benchmarkParameters["igda_r"]
        igda_ls = benchmarkParameters["igda_l"]
        igda_qs = benchmarkParameters["igda_q"]
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        for igda_r in igda_rs:
                            for igda_l in igda_ls:
                                for igda_q in igda_qs:
                                    igda_paras = [igda_r,igda_l,igda_q]
                                    virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                                    truth_haplotypes_fa_name = "n"+num_strain
                                    truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                                    phasingMethod = "iGDA"+"_"+"_".join(igda_paras)
                                    # testInfo=[phasingMethod,virtualName]
                                    # iGDAResultPath = os.path.join(iGDAPrefix, virtualName)
                                    virtualName_para = virtualName+"_"+"_".join(igda_paras)
                                    iGDAResultPath = os.path.join(iGDAPrefix, virtualName_para)
                                    testInfo=[phasingMethod,virtualName]
                                    subsetFileName=virtualName+".vcf"
                                    predict_tsv = os.path.join(iGDAAccuracyCalculationPrefix, virtualName+"_contigs.tsv")
                                    haplotypeFa = os.path.join(iGDAResultPath, "phase", "contigs.fa")
                                    if not os.path.exists(haplotypeFa):
                                        no_outputs(testInfo)
                                        continue
                                    FAResultsTranslator(haplotypeFa, referenceFilePath, iGDAAccuracyCalculationPrefix,virtualName, predict_tsv)
                                    PhasingResults = loadPhasingResults(predict_tsv)
                                    abundances = None
                                    PhasingReadsResults = None
                                    ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                                    truth_abundance = truthAbundances[subsetFileName]
                                    metaquast_outdir = os.path.join(iGDAAccuracyCalculationPrefix,"metaquast",virtualName)
                                    os.makedirs(metaquast_outdir, exist_ok=True)
                                    out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                                    calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance,out_metaquast)

        print("Done calculating igda accuracy")

    # devider
    if "devider" in phasingMethods:
        deviderAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "devider")
        os.makedirs(deviderAccuracyCalculationPrefix, exist_ok=True)
        # 用haplotype.fa与ref比对，找出pos:snps,此为predict haplotype snps；clusters/ 有read clusters，看bam
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                        truth_haplotypes_fa_name = "n"+num_strain
                        truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                        phasingMethod = "devider"
                        testInfo=[phasingMethod,virtualName]
                        deviderResultPath = os.path.join(deviderPrefix, virtualName)
                        PhasingReadsResultPath = os.path.join(deviderResultPath, "ids.txt")
                        subsetFileName=virtualName+".vcf"
                        predict_tsv = os.path.join(deviderAccuracyCalculationPrefix, virtualName+"_haplotypes.tsv")
                        haplotypeFa = os.path.join(deviderResultPath, "majority_vote_haplotypes.fasta")
                        if not os.path.exists(haplotypeFa):
                            no_outputs(testInfo)
                            continue
                        FAResultsTranslator(haplotypeFa, referenceFilePath, deviderAccuracyCalculationPrefix,virtualName, predict_tsv)
                        abundances = deviderAbundance(haplotypeFa)
                        PhasingResults = loadPhasingResults(predict_tsv)
                        PhasingReadsResults = loaddeviderClusteredReadName(PhasingReadsResultPath, abundances)
                        ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                        truth_abundance = truthAbundances[subsetFileName]
                        metaquast_outdir = os.path.join(deviderAccuracyCalculationPrefix,"metaquast",virtualName)
                        os.makedirs(metaquast_outdir, exist_ok=True)
                        out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                        calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance,out_metaquast)

        print("Done calculating devider accuracy")


    # strainline
    if "strainline" in phasingMethods:
        StrainlineAccuracyCalculationPrefix = os.path.join(accuracyCalculationPath, "Strainline_para")
        os.makedirs(StrainlineAccuracyCalculationPrefix, exist_ok=True)
        strainline_topks = benchmarkParameters["strainline_topk"]
        strainline_minSeedLens = benchmarkParameters["strainline_minSeedLen"]
        for j in range(len(diff)):
            d = diff[j]
            coverage = coverages[j]
            for length in lengths:
                for num_strain in num_strains:
                    for longReadMethod in longReadMethods:
                        for strainline_topk in strainline_topks:
                            for strainline_minSeedLen in strainline_minSeedLens:
                                strainline_paras = [strainline_topk,strainline_minSeedLen]
                                virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X_"+str(longReadMethod)
                                truth_haplotypes_fa_name = "n"+num_strain
                                truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")
                                phasingMethod = "Strainline"+"_"+"_".join(strainline_paras)
                                # testInfo=[phasingMethod,virtualName]
                                virtualName_para = virtualName+"_"+"_".join(strainline_paras)
                                StrainlineResultPath = os.path.join(StrainlinePrefix, virtualName_para)
                                testInfo=[phasingMethod,virtualName]
                                # StrainlineResultPath = os.path.join(StrainlinePrefix, virtualName)
                                subsetFileName=virtualName+".vcf"
                                predict_tsv = os.path.join(StrainlineAccuracyCalculationPrefix, virtualName+"_sorted.tsv")
                                haplotypeFa = os.path.join(StrainlineResultPath, "haplotypes.final.fa")
                                if not os.path.exists(haplotypeFa):
                                    no_outputs(testInfo)
                                    continue
                                FAResultsTranslator(haplotypeFa, referenceFilePath, StrainlineAccuracyCalculationPrefix,virtualName, predict_tsv)
                                PhasingResults = loadPhasingResults(predict_tsv)
                                # 这里的haplotigs name 很可能是空格前面的 hap1 ...，需要测试
                                abundances = StrainlineAbundance(haplotypeFa)
                                # 没有reads是如何分配的信息
                                PhasingReadsResults = None
                                ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                                truth_abundance = truthAbundances[subsetFileName]
                                metaquast_outdir = os.path.join(StrainlineAccuracyCalculationPrefix,"metaquast",virtualName)
                                os.makedirs(metaquast_outdir, exist_ok=True)
                                out_metaquast = run_metaquast(truth_haplotypes_fa, haplotypeFa, metaquast_outdir,threads,metaquast_mincontig)
                                calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance,out_metaquast)

        print("Done calculating strainline accuracy")

    # our method
    if "nphase" in phasingMethods:
        nPhaseDefaultSuffix="_0.1_0.01_0.01_0_variants.tsv"
        nPhaseDefaultReadsSuffix="_0.1_0.01_0.01_0_clusterReadNames.tsv"
        for d in diff:
            for length in lengths:
                for coverage in coverages:
                    for num_strain in num_strains:
                        virtualName = ref_name+"n"+num_strain+"_d_"+d+"_len"+str(length)+"_"+str(coverage)+"X"
                        truth_haplotypes_fa_name = "n"+num_strain
                        truth_haplotypes_fa = os.path.join(referencePath, truth_haplotypes_fa_name+".fasta")

                        VCFFileName = virtualName+nPhaseDefaultSuffix
                        phasingMethod="nphase"
                        testInfo=[phasingMethod,virtualName]
                        PhasingResultPath = os.path.join(nPhasePrefix, virtualName, "Phased/", VCFFileName)
                        PhasingReadsResultPath = os.path.join(nPhasePrefix, virtualName, "Phased/", virtualName+nPhaseDefaultReadsSuffix)
                        subsetFileName=virtualName+".vcf"
                        PhasingResults = loadPhasingResults(PhasingResultPath)
                        abundances = None
                        PhasingReadsResults = loadnPhaseClusteredReadName(PhasingReadsResultPath)
                        ReadsHaplotypes = AllReadsHaplotypes[subsetFileName]
                        truth_abundance = truthAbundances[subsetFileName]
                        calculateAccuracyMetrics(allSubsets[subsetFileName],PhasingResults,PhasingReadsResults,ReadsHaplotypes,testInfo,accuracyMetricFile,abundances, truth_abundance)

        print("Done calculating nphase accuracy")

    print("Done calculating accuracy metrics")
