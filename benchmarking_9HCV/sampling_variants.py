# 两种衡量变异vcf的指标
# 宽松，基于变异位点的 (1) sensitivity=TP/(TP+FN); PPV=TP/(TP+FP); F1=2TP/(2TP+FP+FN)
#    TP: GT_pos=predict_pos; FN: 有GTpos, 无predict pos; FP: 无GT pos, 有predict pos
# 严格，基于变异base (2) 基因型一致性Genotype Concordance=基因型正确的TP数/(匹配的等位基因位点即TP)
#     评估 caller 不仅检出变异位置正确，而且对等位基因基因型AAB的判定也正确。

# 已知GT variants：GT haplotypes比对可以获得
# 验证：同一模拟reads下，(i)不同callers软件或者(ii)不同“准确度”的vcf对分型软件的影响
# (ii) vcf变化：
#    (a) 位点变化：减少位点，在GT中随机选择位点，去掉，--> TP，FN ；增加位点，在ref pos中随机增加非GT pos，--> FP.
#  （先不做（2）的指标的变化）  (b) 等位base变化：在GT中改变位点的，减少


# 为了更好控制，控制变量：固定positions的总个数=GT posiyions个数，通过减少GT pos，增加错误，来改变recall和ppv的值
# (i) recall不变，ppv 100%, 90%，80%，70%
# (ii) ppv不变，recall 90%，80%，70%
# (iii) recall ppv 90%，80%，70%
import os
import random
import subprocess
import sys

def updateLog(logFilePath,logText):
    logFile=open(logFilePath,"a")
    logFile.write(logText)
    logFile.close()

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
                           "ppv": [],
                           "sensitivity": []}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance","min_overlap_len_first","min_ovl_len_first"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","genomes","lengths","ppv","sensitivity"}:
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


# 从GTvcf中减少位点，在GT中随机选择位点，去掉，--> TP，FN;recall
def change_variant_positions(GT_vcf,out_path, out_name, ref_file=None, reads_bam=None, ppv=1, sen=1):
    outputLog = "command: change_variant_positions"+"\t"+ GT_vcf+"\t"+out_path+"\t"+out_name+"\t"+ref_file+"\t"+reads_bam+"\t"+str(ppv)+"\t"+str(sen)+"\n"
    # keep_true_percentage = float(keep_true_percentage)
    # add_false_percentage = float(add_false_percentage)
    # m个GTpos, k=x, sen=x=p1, a=y, ppv=p2, 则y=(1/p2 - 1)*x
    # ppv=1, k=1, 
    # sen=1, a=0, 
    GT_positions = set()
    GT_variants = dict()
    vcf_header = ""
    with open(GT_vcf) as f:
        for line in f:
            if "#" in line[0]:
                vcf_header += line
            else:
                line_split = line.strip("\n").split("\t")
                chr = line_split[0]
                pos = int(line_split[1])
                chr_pos = str(chr)+":"+str(pos)
                ref_base = line_split[3]
                alt_bases = line_split[4]
                alt_bases = set(alt_bases.split(","))
                GT_positions.add(chr_pos)
                GT_variants.setdefault(chr,dict())
                GT_variants[chr].setdefault(pos,{"ref":ref_base,"alts":set()})
                GT_variants[chr][pos]["alts"].update(alt_bases)
    # 随机采样减少位点
    keep_variants = dict()
    nKeepPos = len(GT_positions)*float(sen)
    if float(sen) < 1:
        GT_positions = list(GT_positions)
        random.shuffle(GT_positions)

        # 保留多少GTpos
        i = 0
        for chr_pos in GT_positions:
            if i >= nKeepPos:
                break
            # vcf_txt += "".join(GT_variants[chr_pos])
            chr_pos = chr_pos.split(":")
            chr = chr_pos[0]
            pos = int(chr_pos[1])
            keep_variants.setdefault(chr,dict())
            keep_variants[chr].setdefault(pos,set())
            keep_variants[chr][pos] = GT_variants[chr][pos]
            i = i + 1
    else:
        keep_variants = GT_variants
        GT_variants = ""
    sensitivity = round(nKeepPos/len(GT_positions),4)
    outputLog += "sensitivity = "+str(sensitivity)+"\n"
    print("sensitivity = ", sensitivity)

    # 加入错误的positions
    # 计算每个位点的比对上的base信息
    # add_false_variants = dict()
    if float(ppv) > 0:
        nFalsePos = nKeepPos*(1/float(ppv) -1)
    if float(ppv) < 1:
        bam_name = reads_bam.split(".bam")[0]
        countBase_txt = bam_name+".counts.txt"
        if not os.path.isfile(countBase_txt):
            os.system("bam-readcount -f "+ref_file+" "+reads_bam+" > "+countBase_txt)
        # 随机采样加入ref长度的位点；可从bam文件中知道每个位点的碱基有哪些
        all_positions_info = dict()
        with open(countBase_txt) as f:
            for line in f:
                line = line.strip("\n").split("\t")
                chr = line[0]
                pos = line[1]
                chr_pos = chr+":"+str(pos)
                ref_base = line[2]
                alts = line[5:]
                alt_bases = set()
                for alt_info in alts:
                    alt_info = alt_info.split(":")
                    alt_base = alt_info[0]
                    nalt = int(alt_info[1])
                    if nalt > 0:
                        if alt_base[0] == "+" or alt_base[0] == "-":
                            alt_base = alt_base[1:]
                        if ref_base == alt_base:
                            continue
                        alt_bases.add(alt_base)
                if alt_bases == set():
                    alt_bases.add("N")
                all_positions_info[chr_pos] = {"ref":ref_base,"alts":alt_bases}

        # 随机添加不是GT pos的位点作为false variant positions
        all_positions = list(all_positions_info.keys())
        random.shuffle(all_positions)
        j = 0
        for chr_pos in all_positions:
            if chr_pos in GT_positions:
                continue
            if j >= nFalsePos:
                break
            chr = chr_pos.split(":")[0]
            pos = int(chr_pos.split(":")[1])
            keep_variants.setdefault(chr,dict())
            keep_variants[chr].setdefault(pos,set())
            keep_variants[chr][pos] = all_positions_info[chr_pos]
            j = j+1
    ppv_1 = round(nKeepPos/(nKeepPos+nFalsePos),4)
    print("ppv = ", ppv_1)
    outputLog += "ppv = "+str(ppv_1)+"\n"

    # 写入vcf
    out_name = out_name+"_ppv_"+ str(ppv) +"_sen_" + str(sen)
    out_vcf = os.path.join(out_path, out_name+".vcf")
    with open(out_vcf, "w") as f:
        f.write(vcf_header) 
        for chr, vinfos in keep_variants.items():
            for pos in sorted(vinfos.keys()):
                variants = vinfos[pos]
                ref_base = variants["ref"]
                alt_bases = ','.join(variants["alts"])
                f.write(f"{chr}\t{pos}\t.\t{ref_base}\t{alt_bases}\t.\t.\t.\n")

    outputLog += "Output vcf: "+out_vcf+"\n"
    return outputLog

if __name__ == "__main__":
    # Load parameters
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)
    phasingMethods=sys.argv[2:]

    # Handle paths
    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    threads=benchmarkParameters["threads"]
    genomes=benchmarkParameters["genomes"]
    ratio = benchmarkParameters["ratio"]
    lengths = benchmarkParameters["lengths"]
    coverages = benchmarkParameters["coverages"]
    longReadMethods = benchmarkParameters["longReadMethod"]
    ppvs = benchmarkParameters["ppv"]
    sensitivities = benchmarkParameters["sensitivity"]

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
    accuracyMetricFile=os.path.join(accuracyMetricPath, "accuracyMetrics.tsv")

    accuracyCalculationPath=os.path.join(main_path, "accuracyCalculations/")

    PhasingPrefix=os.path.join(main_path, "phasingPredictions/nTChap/")
    RVHaploPrefix=os.path.join(main_path, "phasingPredictions/RVHaplo/")
    HaploDMFPrefix=os.path.join(main_path, "phasingPredictions/HaploDMF/")
    StrainlinePrefix=os.path.join(main_path, "phasingPredictions/Strainline")
    CliqueSNVPrefix=os.path.join(main_path, "phasingPredictions/CliqueSNV")
    iGDAPrefix=os.path.join(main_path, "phasingPredictions/iGDA")
    deviderPrefix = os.path.join(main_path, "phasingPredictions/devider")

    simulatedVariantPrefix = os.path.join(hybridPath, "SimulatedVariants/")
    allPaths=[simulatedVariantPrefix]

    logPath=os.path.join(main_path, "log/")
    allPaths.append(logPath)

    for path in allPaths:
        os.makedirs(path, exist_ok=True)

    fullLogPath=os.path.join(logPath, "simulate_vcf.txt")

    truth_name = ref_name+"_g_"+"_".join(genomes)
    truth_vcf = os.path.join(GTPrefix, truth_name+".vcf")
    for i in range(len(ppvs)):
        ppv = ppvs[i]
        sen = sensitivities[i]
        for longReadMethod in longReadMethods:
            for i in range(len(ratio)):
                ratio_list = ratio[i]
                coverage_ra = coverages[i]
                for length in lengths:
                    for coverage in coverage_ra:
                        depth = int(coverage)*int(ratio_list[0])
                        virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                        mappedLR = os.path.join(hybridLongMapPrefix, virtualName + ".sorted.bam")

                        vcf_name = virtualName+"_ppv_"+ str(ppv) +"_sen_" + str(sen)
                        vcfFile = os.path.join(simulatedVariantPrefix, vcf_name+".vcf")
                        if not os.path.exists(vcfFile):
                            outputLog = change_variant_positions(truth_vcf,simulatedVariantPrefix, virtualName, referenceFilePath, mappedLR, ppv, sen)
                            updateLog(fullLogPath, outputLog)
