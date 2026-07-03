import sys
import os
import subprocess
import timeit
import psutil
import time
import glob
import re
import tempfile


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
                           "sensitivity": [],
                           "callers":[]}
    benchmarkParameterFile=open(parameterFilePath,"r")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first","min_abundance","min_overlap_len_first","min_ovl_len_first"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"longReadMethod","genomes","lengths","ppv","sensitivity","callers"}:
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

def launchFunction(functionName,parameters):
    if functionName=="cliquesnv":
        mappedLR=parameters[0]
        outputFolder=parameters[1]
        threads=parameters[2]
        tf=parameters[3]
        testName=parameters[4]
        outputLog, systemMessage=launchCliqueSNV(mappedLR,outputFolder,threads,tf,testName)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="strainline":
        longReadsPath=parameters[0]
        outputFolder=parameters[1]
        readMethod=parameters[2]
        threads=parameters[3]
        testName=parameters[4]
        outputLog, systemMessage=launchStrainline(longReadsPath,outputFolder,readMethod,threads,testName)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="rvhaplo":
        mappedLR=parameters[0]
        referenceFilePath=parameters[1]
        outPath=parameters[2]
        testName = parameters[3]
        threads=parameters[4]
        outputLog, systemMessage=launchRVHaplo(mappedLR,referenceFilePath,outPath,testName,threads)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="haplodmf":
        mappedLR=parameters[0]
        referenceFilePath=parameters[1]
        outPath=parameters[2]
        testName = parameters[3]
        threads=parameters[4]
        outputLog, systemMessage=launchHaploDMF(mappedLR,referenceFilePath,outPath,testName,threads)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="ntchap":
        mappedLR=parameters[0]
        vcfFile=parameters[1]
        PhasingPath=parameters[2]
        referenceFilePath=parameters[3]
        threads=parameters[4]
        testName=parameters[5]
        max_ID = parameters[6]
        min_len = parameters[7] 
        min_ovl = parameters[8] 
        min_sim = parameters[9]
        min_overlap = parameters[10]
        min_ovl_len = parameters[11]
        min_sim_first = parameters[12]
        min_abundance = parameters[13]
        min_overlap_len_first = parameters[14]
        min_ovl_len_first = parameters[15]
        outputLog, systemMessage=launchnTChap(mappedLR, vcfFile, PhasingPath, referenceFilePath, threads, testName, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len,min_sim_first,min_abundance,min_overlap_len_first,min_ovl_len_first)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="igda":
        referenceFilePath=parameters[0]
        referenceCleanedTempFilePath=parameters[1]
        referenceCleanedFilePath=parameters[2]
        mappedLR=parameters[3]
        threads=parameters[4]
        igda_sam=parameters[5]
        igda_bam = parameters[6]
        outDetectPath = parameters[7] 
        outPhasePath = parameters[8] 
        testName = parameters[9]
        readMethod = parameters[10]
        contextmodel = parameters[11]
        outputLog, systemMessage=launchiGDA(referenceFilePath,referenceCleanedTempFilePath,referenceCleanedFilePath,mappedLR,threads,igda_sam,igda_bam,outDetectPath,outPhasePath,testName,readMethod,contextmodel)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="nphase":
        virtualName=parameters[0]
        referenceFilePath=parameters[1]
        nPhaseDir=parameters[2]
        longReadFile=parameters[3]
        vcfFile=parameters[4]
        mappedLR=parameters[5]
        threads=parameters[6]
        outputLog, systemMessage=launchnPhase(virtualName,referenceFilePath,nPhaseDir,longReadFile,vcfFile,mappedLR,threads)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)
    elif functionName=="devider":
        mappedLR=parameters[0]
        vcfFile=parameters[1]
        PhasingPath=parameters[2]
        referenceFilePath=parameters[3]
        threads=parameters[4]
        testName=parameters[5]
        outputLog, systemMessage=launchndevider(mappedLR, vcfFile, PhasingPath, referenceFilePath, threads, testName)
        print(systemMessage)
        updateLog(fullLogPath, outputLog)


def executeAndMonitor(command_list, outputLog):
    maxRSS_mem = 0
    maxVMS_mem = 0
    
    start = timeit.default_timer()
    p = subprocess.Popen(command_list, stderr=subprocess.PIPE, stdout=subprocess.PIPE, universal_newlines=True)

    try:
        poll = p.poll()
    except:
        poll = "Done"
    while poll is None:
        monitorP = psutil.Process(p.pid)
        children = list(monitorP.children(recursive=True))
        children = children + [monitorP]
        RSS_mem = 0
        VMS_mem = 0
        for child in children:
            mem_info = child.memory_info()
            RSS_mem += mem_info[0]
            VMS_mem += mem_info[1]
            if RSS_mem > maxRSS_mem:
                maxRSS_mem = RSS_mem
            if VMS_mem > maxVMS_mem:
                maxVMS_mem = VMS_mem
        time.sleep(0.05)
        try:
            poll = p.poll()
        except:
            poll = "Done"


    stop = timeit.default_timer()
    RunTime = stop - start

    if p.stderr != "" or p.stdout != "":
        outputLog += "STDERR:\n\n" + p.stderr.read() + "\n\nSTDOUT:\n\n" + p.stdout.read() + "\n\n"

    return RunTime, maxRSS_mem, maxVMS_mem, outputLog

def runCommandWithTime(command_list, out_log, out_time_log):
    try:
        # 构建完整的time命令
        time_cmd = [
            "/usr/bin/time",
            "-v",
            "/bin/sh", "-c",
            " ".join(command_list)  # 将命令列表转换为字符串
        ]
        
        # 执行命令并捕获输出
        result = subprocess.run(
            time_cmd,
            stdout=subprocess.PIPE,     # 捕获标准输出
            stderr=subprocess.PIPE,      # 捕获标准错误（time输出）
            text=True,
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


def launchnPhase(virtualName,referenceFilePath,nPhaseDir,longReadFile,vcfFile,mappedLR,threads):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["nphase", "partial", "--sampleName", virtualName, "--reference", referenceFilePath, "--output",
                        nPhaseDir, "--longReads", longReadFile, "--vcf", vcfFile, "--mappedLongReads",
                        mappedLR, "--threads", threads, "--maxID", "0.01"]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,virtualName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "nphase ran successfully"


def launchnTChap(mappedLR, vcfFile, PhasingPath, referenceFilePath, threads, testName, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len,min_sim_first,min_abundance,min_overlap_len_first,min_ovl_len_first):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_py = "/hdd_data/gaoyun/poly/virus/code/phasing/phase_pipeline_vcf_chr_nx_info_no.py"
    command_list = ["python3",command_py,"--bam",mappedLR,"--vcf",vcfFile,"-o",PhasingPath,"-r",referenceFilePath,"-t",threads,"--sample",testName,"--maxID",max_ID,"--minLen",min_len,"--minOvl",min_ovl,"--minSim",min_sim,"--minOverlapLen",min_overlap,"--minOvlLen",min_ovl_len, "--min_sim_first", min_sim_first,"--minAbundance",min_abundance,"--minOverlapLenFirst",min_overlap_len_first,"--minOvlLenFirst",min_ovl_len_first]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "ntchap ran successfully"


def launchRVHaplo(mappedLR,referenceFilePath,outPath,testName,threads):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["rvhaplo.sh","-i",mappedLR, "-r", referenceFilePath, "-o", outPath, "-p", testName, "-t", threads]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "rvhaplo ran successfully"

def launchHaploDMF(mappedLR,referenceFilePath,outPath,testName,threads):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["haplodmf.sh","-i",mappedLR, "-r", referenceFilePath, "-o", outPath, "-p", testName, "-t", threads]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "haplodmf ran successfully"


def launchCliqueSNV(mappedLR,outputFolder,threads,tf,testName):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["cliquesnv", "-m", "snv-pacbio", "-in", mappedLR, "-outDir", outputFolder, "-threads", threads, "-tf", tf, "-rn"]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "cliquesnv ran successfully"

def launchStrainline(longReadsPath,outputFolder,readMethod,threads,testName):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["strainline.sh", "-i", longReadsPath, "-o", outputFolder, "-p", readMethod, "--threads", threads]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "strainline ran successfully"

def launchiGDA(referenceFilePath,referenceCleanedTempFilePath,referenceCleanedFilePath,mappedLR,threads,igda_sam,igda_bam,outDetectPath,outPhasePath,testName,readMethod,contextmodel):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""

    command_list = ["fasta2upper",referenceFilePath,referenceCleanedTempFilePath,";","fastaclean",referenceCleanedTempFilePath,referenceCleanedFilePath,";","igda_align_ont",mappedLR,referenceCleanedFilePath,igda_sam,threads,";","sam2bam",igda_sam,igda_bam,";","igda_pipe_detect","-m",readMethod,igda_bam,referenceCleanedFilePath,contextmodel,outDetectPath,";","igda_pipe_phase","-m",readMethod,"-n",threads,outDetectPath,referenceCleanedFilePath,outPhasePath]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()

    return outputLog, "iga ran successfully"


def launchndevider(mappedLR, vcfFile, PhasingPath, referenceFilePath, threads, testName):
    start_time_str = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime())
    outputLog = start_time_str + "\t"
    out_time_log = ""
    command_list = ["devider","-b",mappedLR,"-v",vcfFile,"-o",PhasingPath,"-r",referenceFilePath,"-t",threads,"--overwrite"]
    command = " ".join(command_list)
    outputLog += command+"\n"
    start_time = timeit.default_timer()
    outputLog, out_time_log = runCommandWithTime(command_list, outputLog, out_time_log)
    end_time = timeit.default_timer()

    user_time, system_time, wall_time, memory = parseTimeOutput(out_time_log)
    wall_time_default_timer = end_time-start_time
    print("This took", wall_time_default_timer, "seconds to run.")
    performanceLine = "\t".join([str(x) for x in [user_time, system_time, wall_time, memory, wall_time_default_timer,testName, command, start_time_str]]) + "\n"
    pFile = open(performanceMetricFile, "a")
    pFile.write(performanceLine)
    pFile.close()
    return outputLog, "devider ran successfully"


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
    mappedLongReads=os.path.join(hybridPath, "Mapped/longReads/")

    predictionPath=os.path.join(main_path, "phasingPredictions/")
    referenceFilePath=os.path.join(referencePath,ref_name+".1.fasta")
    performanceMetricPath=os.path.join(main_path, "performanceMetrics/")

    simulatedVariantPrefix = os.path.join(hybridPath, "SimulatedVariants/")

    allPaths=[predictionPath,performanceMetricPath,simulatedVariantPrefix]

    if "ntchap" in phasingMethods:
        PhasingPath = os.path.join(predictionPath, "nTChap/")
        allPaths.append(PhasingPath)
    if "rvhaplo" in phasingMethods:
        RVHaploPath = os.path.join(predictionPath, "RVHaplo/")
        allPaths.append(RVHaploPath)
    if "haplodmf" in phasingMethods:
        HaploDMFPath = os.path.join(predictionPath, "HaploDMF/")
        allPaths.append(HaploDMFPath)
    if "cliquesnv" in phasingMethods:
        CliqueSNVPath = os.path.join(predictionPath, "CliqueSNV/")
        allPaths.append(CliqueSNVPath)
    if "strainline" in phasingMethods:
        StrainlinePath = os.path.join(predictionPath, "Strainline/")
        allPaths.append(StrainlinePath)
    if "igda" in phasingMethods:
        iGDAPath = os.path.join(predictionPath, "iGDA/")
        allPaths.append(iGDAPath)
    if "nphase" in phasingMethods:
        nPhasePath = os.path.join(predictionPath, "nPhase/")
        allPaths.append(nPhasePath)
    if "devider" in phasingMethods:
        deviderPath = os.path.join(predictionPath, "devider/")
        allPaths.append(deviderPath)

    callers = benchmarkParameters["callers"]
    if "longshot" in callers:
        variantCalledReadsLongshot=os.path.join(hybridPath, "LongshotVariants/")
    if "clair3" in callers:
        variantCalledReadsClair3=os.path.join(hybridPath, "Clair3Variants/")
    if "medaka" in callers:
        variantCalledReadsMedaka = os.path.join(hybridPath, "MedakaVariants/")

    logPath=os.path.join(main_path,"log/")
    allPaths.append(logPath)
    
    for path in allPaths:
        os.makedirs(path, exist_ok=True)

    #Prepare log

    fullLogPath=os.path.join(logPath, "phasingLog_callers.txt")
    logText=""

    #Prepare performance metrics file
    performanceMetricFile=os.path.join(performanceMetricPath, "timeAndMemoryMetrics_usrTime_callers.txt")
    pFile = open(performanceMetricFile, "a")
    pFile.write("#User time (s)\tSystem time (s)\tElapsed (wall clock) time (s)\tMaximum resident set size (kb)\twall time (s) (default_timer))\ttestName\ttoolName or command\tstart time\n")
    pFile.close()
    threads=benchmarkParameters["threads"]

    # run our method
    if "ntchap" in phasingMethods:
        max_ID = benchmarkParameters["max_ID"]
        min_len = benchmarkParameters["min_len"]
        min_ovl = benchmarkParameters["min_ovl"]
        min_sim = benchmarkParameters["min_sim"]
        min_overlap = benchmarkParameters["min_overlap"]
        min_ovl_len = benchmarkParameters["min_ovl_len"]
        min_sim_first = benchmarkParameters["min_sim_first"]
        min_abundance = benchmarkParameters["min_abundance"]
        min_overlap_len_first = benchmarkParameters["min_overlap_len_first"]
        min_ovl_len_first = benchmarkParameters["min_ovl_len_first"]
        for caller in callers:
            for longReadMethod in longReadMethods:
                for i in range(len(ratio)):
                    ratio_list = ratio[i]
                    coverage_ra = coverages[i]
                    for length in lengths:
                        for coverage in coverage_ra:
                            depth = int(coverage)*int(ratio_list[0])
                            virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                            mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.sam")
                            if caller == "longshot":
                                vcfFile = os.path.join(variantCalledReadsLongshot, virtualName+".vcf")
                            elif caller == "medaka":
                                variantsDir = os.path.join(variantCalledReadsMedaka, virtualName)
                                vcfFile = os.path.join(variantsDir, "medaka.annotated.vcf")
                            out_name = virtualName+"_"+caller

                            para_name =str(min_ovl)+"_"+str(min_sim)+"_"+str(max_ID)+"_"+str(min_len)+"_"+str(min_overlap)+"_"+str(min_ovl_len)+"_"+str(min_sim_first)+"_"+str(min_abundance)+"_"+str(min_overlap_len_first)+"_"+str(min_ovl_len_first)
                            PhasingDefaultSuffix="_"+para_name+"_variants.tsv"
                            VCFFileName = "phased"+PhasingDefaultSuffix
                            PhasingResultPath = os.path.join(PhasingPath, out_name, "Phased/", VCFFileName)
                            if not os.path.exists(PhasingResultPath):
                                launchFunction("ntchap", [mappedLR, vcfFile, PhasingPath, referenceFilePath, threads, out_name, max_ID, min_len, min_ovl, min_sim, min_overlap, min_ovl_len,min_sim_first,min_abundance,min_overlap_len_first,min_ovl_len_first])
        print("Done with all ntchap")

    if "rvhaplo" in phasingMethods:
        for longReadMethod in longReadMethods:
            for i in range(len(ratio)):
                ratio_list = ratio[i]
                coverage_ra = coverages[i]
                for length in lengths:
                    for coverage in coverage_ra:
                        depth = int(coverage)*int(ratio_list[0])
                        virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                        mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.bam")
                        RVHaploDir = os.path.join(RVHaploPath, virtualName)
                        os.makedirs(RVHaploDir, exist_ok=True)
                        launchFunction("rvhaplo", [mappedLR, referenceFilePath, RVHaploDir, virtualName, threads])
        print("Done with all rvhaplo")

    if "haplodmf" in phasingMethods:
        for longReadMethod in longReadMethods:
            for i in range(len(ratio)):
                ratio_list = ratio[i]
                coverage_ra = coverages[i]
                for length in lengths:
                    for coverage in coverage_ra:
                        depth = int(coverage)*int(ratio_list[0])
                        virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                        mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.bam")
                        HaploDMFDir = os.path.join(HaploDMFPath, virtualName)
                        os.makedirs(HaploDMFDir, exist_ok=True)
                        launchFunction("haplodmf", [mappedLR, referenceFilePath, HaploDMFDir, virtualName, threads])
        print("Done with all haplodmf")


    if "cliquesnv" in phasingMethods:
        for ra in ratio:
            ratio_list = ra.split(",")
            for length in lengths:
                for coverage in coverages:
                    tf = "0.0025"
                    depth = int(coverage)*int(ratio_list[0])
                    virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X"
                    CliqueSNVDir = os.path.join(CliqueSNVPath, virtualName)
                    os.makedirs(CliqueSNVDir, exist_ok=True)
                    mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.bam")
                    launchFunction("cliquesnv", [mappedLR, CliqueSNVDir,threads, tf, virtualName])
        print("Done with all cliquesnv")

    if "igda" in phasingMethods:
        for longReadMethod in longReadMethods:
            for i in range(len(ratio)):
                ratio_list = ratio[i]
                coverage_ra = coverages[i]
                for length in lengths:
                    for coverage in coverage_ra:
                        depth = int(coverage)*int(ratio_list[0])
                        virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)

                        igdaDir = os.path.join(iGDAPath, virtualName)
                        os.makedirs(igdaDir, exist_ok=True)
                        sequencePath = os.path.join(igdaDir, "sequence/")
                        os.makedirs(sequencePath, exist_ok=True)
                        referenceCleanedTempFilePath = os.path.join(sequencePath, ref_name+".1.fasta.clean")
                        referenceCleanedFilePath = os.path.join(sequencePath, ref_name+".1.fasta.clean.fasta")
                        mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.bam")
                        igda_sam = os.path.join(sequencePath, virtualName+".sam")
                        igda_bam = os.path.join(sequencePath, virtualName+".bam")
                        outDetectPath = os.path.join(igdaDir, "detect")
                        outPhasePath = os.path.join(igdaDir, "phase")
                        if longReadMethod == "hifi" or longReadMethod == "clr":
                            readMethod = "pb"
                            contextmodel = "/home/gaoyun/poly/virus/softwares/igda_contextmodel-1.0.1/pacbio/qv12_NCTC_P6_C4"
                        elif longReadMethod == "ont":
                            readMethod = "ont"
                            contextmodel = "/home/gaoyun/poly/virus/softwares/igda_contextmodel-1.0.1/ont/ont_context_effect_read_qv_12_base_qv_12"
                        launchFunction("igda", [referenceFilePath,referenceCleanedTempFilePath,referenceCleanedFilePath,mappedLR,threads,igda_sam,igda_bam,outDetectPath,outPhasePath,virtualName,readMethod,contextmodel])
                        # rm -r sequencePath outDetectPath
        print("Done with all igda")

    #Run all devider
    if "devider" in phasingMethods:
        for caller in callers:
            for longReadMethod in longReadMethods:
                for i in range(len(ratio)):
                    ratio_list = ratio[i]
                    coverage_ra = coverages[i]
                    for length in lengths:
                        for coverage in coverage_ra:
                            depth = int(coverage)*int(ratio_list[0])
                            virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X_"+str(longReadMethod)
                            if caller == "longshot":
                                vcfFile = os.path.join(variantCalledReadsLongshot, virtualName+".vcf")
                                vcfGZ = os.path.join(variantCalledReadsLongshot, virtualName+".vcf.gz")
                            elif caller == "medaka":
                                variantsDir = os.path.join(variantCalledReadsMedaka, virtualName)
                                vcfFile = os.path.join(variantsDir, "medaka.annotated.vcf")
                                vcfGZ = os.path.join(variantsDir, "medaka.annotated.vcf.gz")
                            out_name = virtualName+"_"+caller
                            if not os.path.isfile(vcfGZ):
                                p = subprocess.run(["bgzip","-k",vcfFile],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)
                                p = subprocess.run(["bcftools","tabix","-f",vcfGZ],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)
                            mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.bam")
                            deviderDir = os.path.join(deviderPath, out_name)
                            launchFunction("devider", [mappedLR, vcfGZ, deviderDir, referenceFilePath, threads, out_name])
        print("Done with all devider")

    if "strainline" in phasingMethods:
        for ra in ratio:
            ratio_list = ra.split(",")
            for length in lengths:
                for coverage in coverages:
                    depth = int(coverage)*int(ratio_list[0])
                    virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X"
                    # reads必须是fasta格式！
                    longReadsFAPath = os.path.join(hybridLongReads, virtualName + ".fasta")
                    longReadsFQPath = os.path.join(hybridLongReads, virtualName + ".fastq.gz")
                    if not os.path.isfile(longReadsFAPath):
                        p = subprocess.run(["seqkit","fq2fa",longReadsFQPath,"-o",longReadsFAPath],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)
                    StrainlineDir = os.path.join(StrainlinePath, virtualName)
                    os.makedirs(StrainlineDir, exist_ok=True)
                    launchFunction("strainline", [longReadsFAPath, StrainlineDir,longReadMethod[0],threads, virtualName])
        print("Done with all strainline")

    #Run all nPhase
    if "nphase" in phasingMethods:
        for ra in ratio:
            ratio_list = ra.split(",")
            for length in lengths:
                for coverage in coverages:
                    depth = int(coverage)*int(ratio_list[0])
                    virtualName = ref_name+"_ratio"+"_".join(ratio_list)+"_len"+str(length)+"_"+str(depth)+"X"
                    vcfFile=os.path.join(variantCalledPath, virtualName+".vcf")
                    mappedLR = os.path.join(mappedLongReads, virtualName + ".sorted.sam")
                    longReadFile=os.path.join(hybridLongReads, virtualName+".fastq.gz")
                    launchFunction("nphase", [virtualName,referenceFilePath,nPhasePath,longReadFile,vcfFile,mappedLR,threads])
        print("Done with all nphase")

    print("All datasets phased with all tools")




