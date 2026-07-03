import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
from matplotlib.patches import Patch

def loadAccuracyBenchmarkMerge(benchmark_file, outPath, out_name, bench_keys, COLORS, tags, hatches):
    outputSVG = os.path.join(outPath, out_name + ".svg")
    outputPNG = os.path.join(outPath, out_name + ".png")
    
    # 读取数据文件
    df = pd.read_csv(benchmark_file, sep="\t")
    
    # 获取唯一的方法列表
    methods = df['#tool'].unique()
    methods.sort()
    
    # 设置绘图参数 - 调整长宽比为4:3，增加子图间距
    fig, axes = plt.subplots(3, 3, figsize=(24, 18), constrained_layout=True)  # 24:18 = 4:3
    axes = axes.flatten()  # 将2x3的axes数组展平为1维数组
    
    for i, metric in enumerate(bench_keys):
        ax = axes[i]
        
        # 设置柱状图的位置 - 对于水平柱状图，y轴表示方法
        y = np.arange(len(methods))  # 方法的位置（y轴）
        height = 0.4  # 柱子的高度（宽度）
        
        # 判断是否为需要整数格式的指标
        is_integer_metric = False
        if metric in ['NGA50 (bp)', 'nContigs']:
            is_integer_metric = True
        
        # 为每个tag绘制柱子
        for j, tag in enumerate(tags):
            # 获取当前tag的数据
            tag_data = df[df['tag'] == tag]
            # 确保数据按方法顺序排列
            values = []
            raw_values = []  # 保存原始值用于判断是否为"None"或空
            skip_methods = []  # 记录需要跳过的方法索引
            
            for k, method in enumerate(methods):
                method_data = tag_data[tag_data['#tool'] == method]
                if not method_data.empty:
                    val = method_data[metric].values[0]
                    raw_values.append(val)
                    
                    # 检查是否为空值（空字符串或NaN）
                    if pd.isna(val) or (isinstance(val, str) and val.strip() == ''):
                        # 值为空，记录跳过此方法
                        skip_methods.append(k)
                        values.append(0)  # 占位值，不会被绘制
                    # 检查是否为"None"
                    elif isinstance(val, str) and val.strip().lower() == 'n':
                        values.append(0)  # 高度设为0
                    else:
                        # 确保值是数值类型
                        try:
                            if is_integer_metric:
                                values.append(int(float(val)))
                            else:
                                values.append(float(val))
                        except:
                            values.append(0)
                else:
                    # 没有数据，视为空值
                    raw_values.append(None)
                    skip_methods.append(k)
                    values.append(0)  # 占位值，不会被绘制
            
            # 绘制柱状图（只绘制非空值）
            # 创建过滤后的数据
            filtered_y = []
            filtered_values = []
            filtered_raw_values = []
            
            for k in range(len(methods)):
                if k not in skip_methods:
                    filtered_y.append(y[k])
                    filtered_values.append(values[k])
                    filtered_raw_values.append(raw_values[k])
            
            if filtered_values:  # 如果有数据才绘制
                # 计算柱子的y位置
                bar_y = np.array(filtered_y) + j*height - height/2
                bars = ax.barh(bar_y, filtered_values, height,
                             label=tag, color=COLORS[j], edgecolor='black',
                             linewidth=0.5, alpha=0.95)  # , hatch=hatches[j]
                
                # 为每个柱子添加标签
                for bar_idx, (bar, raw_val) in enumerate(zip(bars, filtered_raw_values)):
                    width = bar.get_width()
                    # 检查原始值是否为"None"
                    if raw_val is not None and isinstance(raw_val, str) and raw_val.strip().lower() == 'n':
                        # 在柱子末端添加"None"标签
                        ax.text(width + 0.01,  # 稍微向右偏移
                               bar.get_y() + bar.get_height()/2., 
                               'None', 
                               ha='left', va='center', 
                               fontsize=21, color='black')
                    elif width > 0:  # 只对宽度大于0的柱子添加数值标签
                        # 添加数值标签，根据指标类型决定格式
                        if is_integer_metric:
                            label_text = f'{int(width)}'
                        else:
                            label_text = f'{width:.2f}'
                        
                        ax.text(width + 0.01,  # 稍微向右偏移
                               bar.get_y() + bar.get_height()/2., 
                               label_text, 
                               ha='left', va='center', 
                               fontsize=22)
        
        # 设置子图属性
        ax.set_xlabel(metric, fontsize=30)  # 原来纵坐标变为横坐标
        # 设置x轴刻度标签字体大小
        ax.tick_params(axis='x', labelsize=22)
        ax.set_yticks(y)
        ax.tick_params(axis='y', labelsize=22)
        ax.set_yticklabels(methods, fontsize=30, ha='right')  # 方法名称显示在y轴
        
        
        # 设置坐标轴样式
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(True)
        ax.spines['left'].set_visible(True)
        
        # # 添加网格线（如果需要水平网格线）
        # ax.yaxis.grid(
        #     True,
        #     color="white",
        #     linestyle="-",
        #     linewidth=0.8,
        #     alpha=0.9,
        #     zorder=0
        # )
        
        # 设置x轴范围，避免"None"标签被截断
        x_min, x_max = ax.get_xlim()
        ax.set_xlim(0, x_max * 1.1)  # 留出10%的空间给标签
    
    # 创建图例句柄
    legend_elements = []
    for i in range(len(tags)):
        legend_elements.append(Patch(facecolor=COLORS[i], edgecolor='black',
                                    alpha=0.95, label=tags[i]))  # alpha=0.8, hatch=hatches[i]
    
    # 添加图例到主图顶部
    fig.legend(legend_elements,
               tags,
               loc='upper center',
               ncol=len(tags),
               fontsize=30,
               title_fontsize=30,
               bbox_to_anchor=(0.5, 0.99),
               frameon=True,
               fancybox=True,
               shadow=True)
    
    # 调整布局 - 增加子图之间的间距
    plt.tight_layout(rect=[0, 0, 1, 0.92], h_pad=3.0, w_pad=2.0)  # 增加水平和垂直间距
    
    # 保存图像
    plt.savefig(outputPNG, dpi=300, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()


if __name__ == "__main__":

    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "SARS_HAT-24"
    benchmark_file = os.path.join(inputdir,species_name,"accuracyMetrics","accuracyMetrics_plot.tsv")
    # bench_keys = ["precision (%)","recall (%)","readsClusterAccuracy (%)","Hamming SNP error (%)","Fraction recovered (%)","Fraction recovered snps(%)","Genome fraction (%)","Earth mover's distance","readsClusteredAccuracyRate (%)","NGA50","N50","NG50","NA50","nHaplotigs","nContigs","#contigs"]
    bench_keys = ["precision (%)","recall (%)","readClusterAccuracy (%)","NGA50 (bp)","Earth mover's distance","nContigs","CPU time (min)","Elapsed time (min)","Memory (GB)"]
    out_path = os.path.join(inputdir,species_name,"accuracyMetrics/table/")
    os.makedirs(out_path,exist_ok=True)

    COLORS = ['#235977','#dc843f']
    tags = ["whole","spike"]
    hatches = ['//','\\\\']
    #'#235977', '#3d8c95','#f0c645','#d48c3f','#f84914'
    out_name = "5all_accuracy_time_MB_bar_hor"
    loadAccuracyBenchmarkMerge(benchmark_file, out_path, out_name, bench_keys, COLORS, tags,hatches)



            # bars1 = ax.bar(x - width/2, overall_scores, width,
            #             color='#2E86AB', edgecolor='black',
            #             alpha=0.8, hatch='//')
            # bars2 = ax.bar(x + width/2, local_scores, width,
            #             color='#A23B72', edgecolor='black',
            #             alpha=0.8, hatch='\\\\')
