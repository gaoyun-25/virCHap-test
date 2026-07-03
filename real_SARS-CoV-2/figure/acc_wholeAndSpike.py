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
    
    # 设置绘图参数
    fig, axes = plt.subplots(3, 3, figsize=(20, 16), constrained_layout=True)
    axes = axes.flatten()  # 将2x3的axes数组展平为1维数组
    
    for i, metric in enumerate(bench_keys):
        ax = axes[i]
        
        # 设置柱状图的位置
        x = np.arange(len(methods))  # 方法的位置
        width = 0.4  # 柱子的宽度
        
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
            filtered_x = []
            filtered_values = []
            filtered_raw_values = []
            
            for k in range(len(methods)):
                if k not in skip_methods:
                    filtered_x.append(x[k])
                    filtered_values.append(values[k])
                    filtered_raw_values.append(raw_values[k])
            
            if filtered_values:  # 如果有数据才绘制
                # 计算柱子的x位置
                bar_x = np.array(filtered_x) + j*width - width/2
                bars = ax.bar(bar_x, filtered_values, width,
                             label=tag, color=COLORS[j], edgecolor='black',
                             linewidth=0.5, alpha=0.9)#, hatch=hatches[j]
                
                # 为每个柱子添加标签
                for bar_idx, (bar, raw_val) in enumerate(zip(bars, filtered_raw_values)):
                    height = bar.get_height()
                    # 检查原始值是否为"None"
                    if raw_val is not None and isinstance(raw_val, str) and raw_val.strip().lower() == 'n':
                        # 在柱子顶部添加"None"标签
                        ax.text(bar.get_x() + bar.get_width()/2., 
                               height + 0.01,  # 稍微向上偏移
                               'None', 
                               ha='center', va='bottom', 
                               fontsize=12, color='black')
                    elif height > 0:  # 只对高度大于0的柱子添加数值标签
                        # 添加数值标签，根据指标类型决定格式
                        if is_integer_metric:
                            label_text = f'{int(height)}'
                        else:
                            label_text = f'{height:.2f}'
                        
                        ax.text(bar.get_x() + bar.get_width()/2., 
                               height + 0.01,  # 稍微向上偏移
                               label_text, 
                               ha='center', va='bottom', 
                               fontsize=13)
        
        # 设置子图属性
        ax.set_ylabel(metric, fontsize=18)
        ax.set_xticks(x)
        ax.tick_params(axis='x', labelsize=13)
        ax.set_xticklabels(methods,fontsize=18, rotation=45, ha='center')
        ax.tick_params(axis='y', labelsize=13)
        
        # 设置坐标轴样式
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(True)
        ax.spines['left'].set_visible(True)
        
        # # 添加网格线
        # ax.xaxis.grid(
        #     True,
        #     color="white",
        #     linestyle="-",
        #     linewidth=0.8,
        #     alpha=0.9,
        #     zorder=0
        # )
        
        # 设置y轴范围，避免"None"标签被截断
        y_min, y_max = ax.get_ylim()
        ax.set_ylim(0, y_max * 1.1)  # 留出10%的空间给标签
    
    # 创建图例句柄
    legend_elements = []
    for i in range(len(tags)):
        legend_elements.append(Patch(facecolor=COLORS[i], edgecolor='black', 
                                     alpha=0.9,label=tags[i]))#alpha=0.8,, hatch=hatches[i]
    
    # 添加图例到主图顶部
    fig.legend(legend_elements,
               tags,
               loc='upper center',
               ncol=len(tags),
               fontsize=22,
               title_fontsize=22,
               bbox_to_anchor=(0.5, 1.0),
               frameon=True,
               fancybox=True,
               shadow=True)
    
    # 调整布局
    plt.tight_layout(rect=[0, 0, 1, 0.92])  # 为顶部标题留出空间
    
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
    out_name = "5all_accuracy_time_MB_bar"
    loadAccuracyBenchmarkMerge(benchmark_file, out_path, out_name, bench_keys, COLORS, tags,hatches)



            # bars1 = ax.bar(x - width/2, overall_scores, width,
            #             color='#2E86AB', edgecolor='black',
            #             alpha=0.8, hatch='//')
            # bars2 = ax.bar(x + width/2, local_scores, width,
            #             color='#A23B72', edgecolor='black',
            #             alpha=0.8, hatch='\\\\')
