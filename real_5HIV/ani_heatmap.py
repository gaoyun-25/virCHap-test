import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import sys
import os
import subprocess

def loadBenchmarkParameterFile(parameterFilePath):
    benchmarkParameters = {"mainPath": "",
                           "reference": {},
                           "genomes": []}
    benchmarkParameterFile=open(parameterFilePath,"r",encoding="utf-8")
    for line in benchmarkParameterFile:
        line=line.strip("\n").split("\t")
        if line[0] in {"mainPath"}:
            benchmarkParameters[line[0]]=line[1]
        elif line[0] in {"genomes"}:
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

def compute_ani(referencePath,genomes,genomes_list,genomes_ani_genomes_tsv):
    with open(genomes_list,"w") as f:
        for genome in genomes:
            genomes_file = os.path.join(referencePath,genome+".fasta")
            f.write(genomes_file+"\n")

    p=subprocess.run(["fastANI","--ql",genomes_list,"--rl",genomes_list,"-o",genomes_ani_genomes_tsv],stderr=subprocess.PIPE,stdout=subprocess.PIPE, universal_newlines=True)


def ani_heatmap(genomes_ani_genomes_tsv, out_path,out_name):
    strain_divergence = dict()
    min_v = 100
    max_v = 100
    with open(genomes_ani_genomes_tsv) as f:
        for line in f:
            line = line.strip().split("\t")
            s1 = line[0].split("/")[-1].split(".fa")[0]
            strain_divergence.setdefault(s1, dict())
            s2 = line[1].split("/")[-1].split(".fa")[0]
            ani = float(line[2])
            strain_divergence[s1][s2] = ani
            if ani <= min_v:
                min_v = ani

    min_v = int(min_v)

    # outputSVG = os.path.join(out_path, out_name + ".svg")
    # outputPNG = os.path.join(out_path, out_name + ".png")
   # 设置绘图样式
    # plt.rcParams['font.sans-serif'] = ['Arial']
    # plt.rcParams['axes.unicode_minus'] = False
    # sns.set_style("whitegrid")

    strain_names = list(strain_divergence.keys())
    num_strains = len(strain_names)
    ani_matrix = np.zeros((num_strains, num_strains))
    i = 0
    for strain_name1 in strain_names:
        j = 0
        for strain_name2 in strain_names:
            ani_matrix[i, j] = strain_divergence[strain_name1][strain_name2]
            j += 1
        i += 1

    # 创建图形
    fig, ax = plt.subplots(figsize=(8, 8))

    # 颜色映射
    cmap = plt.cm.Blues

    # 绘制热图
    im = ax.imshow(ani_matrix, cmap=cmap,vmin=min_v, vmax=max_v)

    # 添加文本标签
    for i in range(num_strains):
        for j in range(num_strains):
            text = ax.text(j, i, f'{ani_matrix[i, j]:.1f}',
                        ha="center", va="center", 
                        color="black" if ani_matrix[i, j] < 95 else "white",
                        fontsize=11, fontweight='bold')

    # 设置坐标轴
    ax.set_xticks(np.arange(num_strains))
    ax.set_yticks(np.arange(num_strains))
    ax.set_xticklabels(strain_names, fontsize=12,rotation=45)
    ax.set_yticklabels(strain_names, fontsize=12)

    # # 设置标题和标签
    # ax.set_title('Pairwise Average Nucleotide Identity (ANI) - E. coli Strains', 
    #             fontsize=14, fontweight='bold', pad=15)
    # ax.set_xlabel('Strain', fontsize=12, fontweight='bold')
    # ax.set_ylabel('Strain', fontsize=12, fontweight='bold')

    # 添加网格线
    ax.set_xticks(np.arange(num_strains+1)-0.5, minor=True)
    ax.set_yticks(np.arange(num_strains+1)-0.5, minor=True)
    ax.grid(which="minor", color="gray", linestyle='-', linewidth=0.5)
    ax.tick_params(which="minor", size=0)

    # # 添加颜色条
    # cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    # cbar.set_label('ANI (%)', fontsize=12, fontweight='bold')
    # cbar.ax.tick_params(labelsize=10)

    plt.tight_layout()

    outputPNG = os.path.join(out_path, out_name + ".png")
    output_tiff = os.path.join(out_path, f"{out_name}.tiff")
    output_eps = os.path.join(out_path, f"{out_name}.eps")
    outputJPEG = os.path.join(out_path, out_name + ".jpg")
    outputPDF = os.path.join(out_path, out_name + ".pdf")

    plt.savefig(outputPDF, dpi=300, bbox_inches="tight")
    plt.savefig(outputJPEG, dpi=300, bbox_inches="tight")
    plt.savefig(outputPNG, dpi=300, bbox_inches="tight")    
    plt.savefig(output_tiff, dpi=300, bbox_inches="tight")
    plt.savefig(output_eps, format='eps', bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    benchmarkParameterFilePath = sys.argv[1]
    benchmarkParameters = loadBenchmarkParameterFile(benchmarkParameterFilePath)

    main_path=benchmarkParameters["mainPath"]
    species=benchmarkParameters["reference"]["speciesName"]
    ref_name = benchmarkParameters["reference"]["refName"]
    genomes=benchmarkParameters["genomes"]

    referencePath = os.path.join(main_path,"reference/",species)


    genomes_list = os.path.join(referencePath,"genomes_list.txt")
    genomes_ani_genomes_tsv = os.path.join(referencePath,"genomes_ani_genomes.tsv")
    compute_ani(referencePath,genomes,genomes_list,genomes_ani_genomes_tsv)

    out_path = os.path.join(main_path,"accuracyMetrics/table/")
    os.makedirs(out_path,exist_ok=True)
    out_name = "genomes_ani_heatmap"

    ani_heatmap(genomes_ani_genomes_tsv, out_path,out_name)
