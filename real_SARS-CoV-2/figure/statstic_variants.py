import matplotlib.pyplot as plt
import os
import numpy as np

def plot_simple_histogram(vcf, ref_length, out_path,out_name, bin_size=100, ref_name="NC_045512.2"):
    outputSVG = os.path.join(out_path, out_name + ".svg")
    outputPNG = os.path.join(out_path, out_name + ".png")

    positions = set()
    with open(vcf) as f:
        for line in f:
            if line[0] == "#":
                continue
            line = line.strip().split("\t")
            pos = int(line[1])
            positions.add(pos)
    positions = list(positions)

    # 计算 bin 统计
    num_bins = ref_length // bin_size + (1 if ref_length % bin_size else 0)
    bin_counts = []
    bin_positions = []
    
    for i in range(num_bins):
        start = i * bin_size
        end = min((i + 1) * bin_size, ref_length)
        bin_cov = 0
        for pos in positions:
            if pos >= start and pos < end:
                bin_cov += 1
        bin_counts.append(bin_cov)
        bin_positions.append(start + bin_size/2)
    
    # 绘图
    plt.figure(figsize=(14, 6))
    
    # 柱状图
    plt.bar(bin_positions, bin_counts, width=bin_size*0.8, 
            align='center', edgecolor='black', linewidth=0.5,
            color='steelblue', alpha=0.95)
    
    plt.xlabel('Reference Position (bp)', fontsize=16)
    plt.ylabel(f'Total Varinat Sites per {bin_size}bp Window', fontsize=16)
    plt.title(f'Varinat Sites Count for {ref_name} (Length: {ref_length:,} bp)', 
              fontsize=17, fontweight='bold')
    
    plt.grid(True, alpha=0.3, linestyle='--', axis='y')
    
    # 添加参考线
    # mean_count = np.mean(bin_counts)
    # plt.axhline(y=mean_count, color='red', linestyle='--', 
    #             linewidth=1, label=f'Mean: {mean_count:.1f}')
    
    plt.legend()
    plt.tight_layout()
    
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()
    
    return 

main_path = "/hdd_data/gaoyun/poly/virus/data/SARS_HAT-24"
vcf = os.path.join(main_path,"groundTruth/GCF_009858895.2_ASM985889v3_genomic_Beta_Eta_Lambda_Omicron_Kappa_Epsilon.vcf")
bin_width = 100
ref_length = 29903  # 29kb = 29000bp
out_path = os.path.join(main_path,"accuracyMetrics/table/")
out_name = "GT_variants_coverage_histogram_"+str(bin_width)
plot_simple_histogram(vcf, ref_length, out_path,out_name, bin_width)
