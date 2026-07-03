import gzip
from collections import defaultdict
import matplotlib.pyplot as plt
from Bio import SeqIO
import numpy as np
import os
import sys
import pysam
from matplotlib.ticker import FuncFormatter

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
                           "min_sim_first":0}
    benchmarkParameterFile=open(parameterFilePath,"r",encoding="utf-8")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath","genomeSize","threads","max_ID","min_len","min_ovl","min_sim","min_overlap","min_ovl_len","min_sim_first"}:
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


def simple_read_length_histogram(fastq_gz_file, outPath, out_name,bin_width=1):
    """
    简化的reads长度直方图绘制
    
    Parameters:
    -----------
    fastq_gz_file : str
        FASTQ.GZ文件路径
    bin_width : int
        bin宽度
    output_file : str, optional
        输出图像文件路径
    """
    print(f"分析文件: {fastq_gz_file}")

    outputSVG = os.path.join(outPath, out_name + ".svg")
    outputPNG = os.path.join(outPath, out_name + ".png")
    # 统计reads长度
    read_lengths = []
    
    with gzip.open(fastq_gz_file, 'rt') as f:
        line_count = 0
        for line in f:
            line_count += 1
            if line_count % 4 == 2:  # 序列行
                read_lengths.append(len(line.strip()))
    
    total_reads = len(read_lengths)
    print(f"总reads数: {total_reads:,}")
    
    if total_reads == 0:
        print("没有找到reads数据")
        return
    
    # 创建图形
    plt.figure(figsize=(12, 6))
    
    # 绘制直方图
    plt.hist(read_lengths, bins=range(min(read_lengths), max(read_lengths) + bin_width, bin_width),
             edgecolor='black', alpha=0.7, color='steelblue')
    
    # 添加统计信息
    mean_len = np.mean(read_lengths)
    median_len = np.median(read_lengths)
    
    plt.axvline(mean_len, color='red', linestyle='--', linewidth=2, 
                label=f'Mean: {mean_len:.1f} bp')
    plt.axvline(median_len, color='green', linestyle='--', linewidth=2,
                label=f'Median: {median_len:.1f} bp')
    
    plt.xlabel('Read Length (bp)', fontsize=12)
    plt.ylabel('Number of Reads', fontsize=12)
    # plt.title(f'Read Length Distribution\nTotal Reads: {total_reads:,}', 
    #          fontsize=14, fontweight='bold')
    plt.title('Read Length Distribution', 
             fontsize=14)
    plt.legend()
    plt.grid(True, alpha=0.3, linestyle='--')
    
    # # 添加文本统计信息
    # stats_text = (f'Min: {min(read_lengths)} bp\n'
    #              f'Max: {max(read_lengths)} bp\n'
    #              f'Std: {np.std(read_lengths):.1f} bp')
    
    # plt.text(0.98, 0.98, stats_text, transform=plt.gca().transAxes,
    #          verticalalignment='top', horizontalalignment='right',
    #          bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
    #          fontsize=10)
    
    # 保存图像
    plt.tight_layout()
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    
    # 打印简要统计
    print(f"\n简要统计:")
    print(f"平均长度: {mean_len:.2f} bp")
    print(f"中位数长度: {median_len:.2f} bp")
    print(f"长度范围: {min(read_lengths)} - {max(read_lengths)} bp")
    
    return read_lengths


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

    # max()
    
    # 准备绘图数据
    lengths = sorted(length_count.keys())
    counts = [length_count[length] for length in lengths]
    # percentages = [count/total_reads*100 for count in counts]
    
    # 创建图表
    fig, ax1 = plt.subplots(figsize=(15, 6))
    
    # 柱状图
    ax1.bar(lengths, counts, color='blue', edgecolor='black', alpha=0.7)
    ax1.set_xlabel('Read Length')
    ax1.set_ylabel('Count')
    ax1.set_title('Read Length Distribution (Count)')
    ax1.grid(True, alpha=0.3)
    
    # # 累积分布图
    # cumulative_percent = np.cumsum(percentages)
    # ax2.plot(lengths, cumulative_percent, marker='o', linestyle='-', color='orange')
    # ax2.set_xlabel('Read Length')
    # ax2.set_ylabel('Cumulative Percentage (%)')
    # ax2.set_title('Cumulative Read Length Distribution')
    # ax2.grid(True, alpha=0.3)
    # ax2.set_ylim(0, 100)
    
    plt.tight_layout()
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    
    return length_count


def plot_coverage_histogram(bam_file, ref_length, out_path,out_name, bin_size=100, ref_name=None):
    """
    绘制 BAM 文件在参考序列上的覆盖度直方图
    
    Parameters:
    -----------
    bam_file : str
        BAM 文件路径
    ref_length : int
        参考序列长度（29kb = 29000）
    bin_size : int
        统计的窗口大小（默认100bp）
    ref_name : str, optional
        参考序列名称，如果为None则使用第一个参考序列
    """
    outputSVG = os.path.join(out_path, out_name + ".svg")
    outputPNG = os.path.join(out_path, out_name + ".png")
    # 打开 BAM 文件
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    # 如果没有指定参考序列名称，使用第一个
    if ref_name is None:
        ref_name = bam.references[0]
    
    # 创建覆盖度数组
    coverage = np.zeros(ref_length, dtype=int)
    
    # 统计每个位置的覆盖度
    for read in bam.fetch(ref_name):
        if not read.is_unmapped:
            # 获取比对位置
            start = read.reference_start
            end = read.reference_end
            
            # 确保位置在参考序列范围内
            if start is not None and end is not None:
                start = max(0, start)
                end = min(ref_length, end)
                coverage[start:end] += 1
    
    bam.close()
    
    # 创建柱状图的 bins
    num_bins = ref_length // bin_size + (1 if ref_length % bin_size else 0)
    bin_edges = np.arange(0, ref_length + bin_size, bin_size)
    
    # 计算每个 bin 的平均覆盖度
    bin_means = []
    for i in range(len(bin_edges) - 1):
        start = bin_edges[i]
        end = min(bin_edges[i+1], ref_length)
        if start < ref_length:
            bin_mean = np.mean(coverage[start:end]) if end > start else 0
            bin_means.append(bin_mean)
    
    # 创建图形
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15, 10), 
                                   gridspec_kw={'height_ratios': [3, 1]})
    
    # 绘制柱状图（主要覆盖度图）
    x_positions = bin_edges[:-1] + bin_size/2
    bars = ax1.bar(x_positions[:len(bin_means)], bin_means, 
                   width=bin_size*0.8, align='center', 
                   edgecolor='black', linewidth=0.5)
    
    # 设置坐标轴标签和标题
    ax1.set_xlabel('Reference Position (bp)', fontsize=12)
    ax1.set_ylabel(f'Average Coverage per {bin_size}bp', fontsize=12)
    ax1.set_title(f'Coverage Histogram for {ref_name} (Length: {ref_length:,} bp)', 
                  fontsize=14, fontweight='bold')
    
    # 添加网格
    ax1.grid(True, alpha=0.3, linestyle='--')
    
    # 格式化x轴，显示千位分隔符
    def format_func(x, pos):
        return f'{int(x):,}'
    
    ax1.xaxis.set_major_formatter(FuncFormatter(format_func))
    
    # 添加统计信息文本
    mean_cov = np.mean(coverage)
    median_cov = np.median(coverage)
    max_cov = np.max(coverage)
    zero_cov = np.sum(coverage == 0)
    zero_percent = zero_cov / ref_length * 100
    
    stats_text = (f'Mean coverage: {mean_cov:.2f}\n'
                  f'Median coverage: {median_cov:.2f}\n'
                  f'Max coverage: {max_cov}\n'
                  f'Zero-coverage positions: {zero_cov:,} ({zero_percent:.1f}%)')
    
    ax1.text(0.98, 0.98, stats_text, transform=ax1.transAxes,
             verticalalignment='top', horizontalalignment='right',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
             fontsize=10)
    
    # 绘制整个参考序列的覆盖度曲线（子图）
    ax2.plot(np.arange(ref_length), coverage, color='blue', alpha=0.7, linewidth=0.5)
    ax2.fill_between(np.arange(ref_length), 0, coverage, alpha=0.3, color='blue')
    ax2.set_xlabel('Reference Position (bp)', fontsize=12)
    ax2.set_ylabel('Coverage', fontsize=12)
    ax2.set_title('Coverage Along Entire Reference', fontsize=12)
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.set_xlim(0, ref_length)
    ax2.xaxis.set_major_formatter(FuncFormatter(format_func))
    
    # 自动调整布局
    plt.tight_layout()

    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    
    # 显示图像
    plt.show()
    
    # 返回覆盖度数据供进一步分析
    return coverage, bin_means

def plot_simple_histogram(bam_file, ref_length, out_path,out_name, bin_size=100, ref_name=None):
    outputSVG = os.path.join(out_path, out_name + ".svg")
    outputPNG = os.path.join(out_path, out_name + ".png")
    """
    简化版的覆盖度直方图
    """
    # 打开 BAM 文件
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    if ref_name is None:
        ref_name = bam.references[0]
    
    # 创建覆盖度数组
    coverage = np.zeros(ref_length, dtype=int)
    
    # 统计覆盖度
    for read in bam.fetch(ref_name):
        if not read.is_unmapped:
            start = read.reference_start
            end = read.reference_end
            if start is not None and end is not None:
                start = max(0, start)
                end = min(ref_length, end)
                coverage[start:end] += 1
    
    bam.close()
    
    # 计算 bin 统计
    num_bins = ref_length // bin_size + (1 if ref_length % bin_size else 0)
    bin_counts = []
    bin_positions = []
    
    for i in range(num_bins):
        start = i * bin_size
        end = min((i + 1) * bin_size, ref_length)
        bin_cov = np.sum(coverage[start:end])
        bin_counts.append(bin_cov)
        bin_positions.append(start + bin_size/2)
    
    # 绘图
    plt.figure(figsize=(14, 6))
    
    # 柱状图
    plt.bar(bin_positions, bin_counts, width=bin_size*0.8, 
            align='center', edgecolor='black', linewidth=0.5,
            color='skyblue', alpha=0.8)
    
    plt.xlabel('Reference Position (bp)', fontsize=12)
    plt.ylabel(f'Total Reads per {bin_size}bp Window', fontsize=12)
    plt.title(f'Reads Coverage for {ref_name} (Length: {ref_length:,} bp)', 
              fontsize=14, fontweight='bold')
    
    plt.grid(True, alpha=0.3, linestyle='--', axis='y')
    
    # 添加参考线
    mean_count = np.mean(bin_counts)
    plt.axhline(y=mean_count, color='red', linestyle='--', 
                linewidth=1, label=f'Mean: {mean_count:.1f}')
    
    plt.legend()
    plt.tight_layout()
    
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    print(f"总比对reads数: {np.sum(coverage)}")
    print(f"平均覆盖深度: {np.mean(coverage):.2f}")
    
    return coverage, bin_counts

# 使用示例
if __name__ == "__main__":
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)

    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    threads=benchmarkParameters["threads"]
    genomes=benchmarkParameters["genomes"]
    read_ids = benchmarkParameters["read_ids"]
    longReadMethods = benchmarkParameters["longReadMethod"]
    merged_id = benchmarkParameters["merged_id"][0]
    strainCoverages = benchmarkParameters["strainCoverages"]
    ngenomes = len(genomes)

    rawData = os.path.join(main_path, "rawData/")
    referencePath = os.path.join(main_path,"reference/",species)

    out_path = os.path.join(main_path,"accuracyMetrics/table/")
    os.makedirs(out_path,exist_ok=True)
    # for read_id in read_ids:
    fastq_file = os.path.join(main_path,"rawData",merged_id+".fastq.gz")
    out_name = merged_id+"_read_length_distribution1"
    # length_stats = plot_read_length_distribution(fastq_file,out_path,out_name)
    simple_read_length_histogram(fastq_file, out_path, out_name, bin_width=5)

    # # 设置参数
    # bam_file = os.path.join(main_path,"Mapped",ref_name+"_"+merged_id+".sorted.bam")
    # reference_length = 29903  # 29kb = 29000bp
    # window_size = 100  # 统计窗口大小
    
    # # 方法1：绘制详细的双子图
    # out_name = ref_name+"_"+merged_id+"coverage_histogram"
    # print("绘制详细覆盖度图...")
    # coverage1, bin_means1 = plot_coverage_histogram(
    #     bam_file, reference_length, out_path,out_name, bin_size=window_size
    # )
    
    # # 方法2：绘制简化版
    # out_name = ref_name+"_"+merged_id+"simple_coverage"
    # print("\n绘制简化版覆盖度图...")
    # coverage2, bin_counts2 = plot_simple_histogram(
    #     bam_file, reference_length, out_path,out_name,bin_size=window_size
    # )

