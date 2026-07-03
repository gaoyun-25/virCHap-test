# haplodmf_time
import os

log_name = "phasingLog.txt"
# log_name = "phasingLog_clr_hifi.txt"

data_path = "/hdd_data/gaoyun/poly/virus/data/VZV/log"
code_path = "/hdd_data/gaoyun/poly/virus/code/phasing/benchmarking_VZV/figure"

input_file = os.path.join(code_path,"runtime.tsv")
out_file = os.path.join(code_path,"haplodmf_time.tsv")
log_file = os.path.join(data_path,log_name)

commands = dict()
with open(input_file) as f:
    next(f)
    for line in f:
        line = line.strip().split("\t")
        testName = line[5]
        command = line[6]
        date = line[7].split(" ")[0].split("/")
        if len(date[1]) == 1:
            date[1] = "0"+date[1]
        tmp_time = line[7].split(" ")[1]
        time = "-".join(date)+" "+tmp_time
        commands[command] = {"time":time,"testName":testName}

tmp_timed_dict = dict()
tag = 0
with open(log_file) as g:
    for line in g:
        line = line.strip().split("\t")
        if tag == 1:
            if "Command being timed:" in line[0]:
                tag =2
            continue
                    # 运行命令
        elif tag == 2:              
            tmp_timed_dict[tmp_name].append(line[0])
            if "Exit status:" in line[0]:
                tag = 0
            continue
        elif len(line) <2:
            continue
        command_log = line[1]
        if "haplodmf.sh" in command_log:
        # if command_log in commands:
            tmp_time = line[0].split(":")
            time_log = tmp_time[0]+":"+tmp_time[1]
            # if time_log == commands[command_log]["time"]:
                # 运行时刻
            tag = 1
            tmp_name = time_log+"@@"+command_log
            tmp_timed_dict[tmp_name] = []
     # 存


with open(out_file,"a+") as f:
    f.write("#User time (s)\tSystem time (s)\tElapsed (wall clock) time (s)\tMaximum resident set size (kb)\ttestName\ttoolName or command\tstart time\n")
    for time_comm, out_time_list in tmp_timed_dict.items():
        time = time_comm.split("@@")[0]
        command = time_comm.split("@@")[1]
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
        f.write(str(user_time)+"\t"+str(system_time)+"\t"+str(wall_time)+"\t"+str(memory)+"\t"+str(commands[command]["testName"])+"\t"+command+"\t"+str(time)+"\n")


