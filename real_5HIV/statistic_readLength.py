import gzip
from collections import defaultdict
import matplotlib.pyplot as plt
from Bio import SeqIO
import numpy as np
import os

def plot_read_length_distribution(fastq_gz_file, outPath, out_name):
    outputSVG = os.path.join(outPath, out_name + ".svg")
    outputPNG = os.path.join(outPath, out_name + ".png")
    # 统计reads长度
    length_count = defaultdict(int)
    total_reads = 0
    
    # 读取fastq.gz文件
    with gzip.open(fastq_gz_file, "rt") as handle:
        for record in SeqIO.parse(handle, "fastq"):
            read_length = len(record.seq)
            length_count[read_length] += 1
            total_reads += 1
    
    # 打印基本信息
    print(f"总reads数: {total_reads}")
    print(f"不同长度种类: {len(length_count)}")
    
    # 准备绘图数据
    lengths = sorted(length_count.keys())
    counts = [length_count[length] for length in lengths]
    percentages = [count/total_reads*100 for count in counts]
    
    # 创建图表
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
    
    # 柱状图
    ax1.bar(lengths, counts, color='skyblue', edgecolor='black', alpha=0.7)
    ax1.set_xlabel('Read Length')
    ax1.set_ylabel('Count')
    ax1.set_title('Read Length Distribution (Count)')
    ax1.grid(True, alpha=0.3)
    
    # 累积分布图
    cumulative_percent = np.cumsum(percentages)
    ax2.plot(lengths, cumulative_percent, marker='o', linestyle='-', color='orange')
    ax2.set_xlabel('Read Length')
    ax2.set_ylabel('Cumulative Percentage (%)')
    ax2.set_title('Cumulative Read Length Distribution')
    ax2.grid(True, alpha=0.3)
    ax2.set_ylim(0, 100)
    
    plt.tight_layout()
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    # plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    
    return length_count

# 使用示例
if __name__ == "__main__":
    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "5HIV"
    fastq_name = "SRR961669"
    fastq_file = os.path.join(inputdir, species_name,"rawData",fastq_name+".fastq.gz")
    out_path = os.path.join(inputdir,species_name,"accuracyMetrics/table/")
    os.makedirs(out_path,exist_ok=True)
    out_name = fastq_name+"_read_length_distribution"
    length_stats = plot_read_length_distribution(fastq_file,out_path,out_name)

