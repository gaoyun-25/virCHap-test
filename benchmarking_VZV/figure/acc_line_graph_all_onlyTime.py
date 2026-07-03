import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
import os
import math
import matplotlib.colors as mcolors

def loadAccuracyBenchmarkMerge(benchmark_file, outPath, out_name, bench_keys, COLORS, markers,x_label):
    outputSVG = os.path.join(outPath, out_name + ".svg")
    outputPNG = os.path.join(outPath, out_name + ".png")
    
    # 读取数据文件
    df = pd.read_csv(benchmark_file, sep="\t")
    
    # 获取唯一的方法列表
    methods = df['#tool'].unique()
    methods.sort()
    
    # 如果方法数量超过8种，循环使用这些形状
    if len(methods) > 8:
        markers = markers * (len(methods) // 8 + 1)
    
    # 计算总子图数（常规指标+组合指标）
    total_plots = len(bench_keys)
    ncol = 3
    nrow = math.ceil(total_plots / ncol)
    
    # 设置子图的宽度和高度比为3:2
    subplot_width = 5  # 单个子图的宽度
    subplot_height = subplot_width * 3 / 4  # 单个子图的高度，保持3:2比例
    
    # 计算整体图表尺寸
    fig_width = subplot_width * ncol + 2  # 额外留出边距
    fig_height = subplot_height * nrow + 2  # 额外留出边距
    
    fig = plt.figure(figsize=(fig_width, fig_height), dpi=100)
    
    # 使用GridSpec创建更灵活的布局
    gs = plt.GridSpec(nrow, ncol, figure=fig, hspace=0.3, wspace=0.25)
    
    if len(methods) <= 7:
        COLORS = COLORS
    # 使用tab20色板（最多支持20种颜色）
    elif len(methods) <= 20:
        base_colors = plt.cm.tab20(np.linspace(0, 1, len(methods)))
        # 转换为十六进制颜色代码
        COLORS = [mcolors.rgb2hex(color) for color in base_colors]
    # 超过20种方法时使用彩虹色系
    else:
        base_colors = plt.cm.rainbow(np.linspace(0, 1, len(methods)))
        # 转换为十六进制颜色代码
        COLORS = [mcolors.rgb2hex(color) for color in base_colors]
    
    # 创建自定义图例元素 - 修改为包含形状信息
    legend_elements = [
        plt.Line2D([0], [0], color=COLORS[i], marker=markers[i % len(markers)],
                   linestyle='-', markersize=14, lw=4, label=method)
        for i, method in enumerate(methods)
    ]
    
    # 处理常规指标
    for ax_idx, metric in enumerate(bench_keys):
        row = ax_idx // ncol
        col = ax_idx % ncol
        ax = fig.add_subplot(gs[row, col])
        
        # 设置子图的宽度和高度比为3:2
        ax.set_aspect('auto')  # 保持自动比例
        ax.set_box_aspect(3/4)  # 设置宽高比为3:2（高度:宽度 = 2:3）
        
        # 收集所有有效数值用于确定纵坐标范围
        valid_values = []
        
        # 检查是否为CPU或Ela指标，如果是则应用分段变换
        apply_break = metric[0:3] == "CPU" or metric[0:7] == "Elapsed" or metric[0:6] == "Memory"
        
        # 为每个子图单独定义变换函数和格式化器
        linear_break = None
        break_formatter = None
        split_time = None
        max_value = None
        ratio = 0.5
        
        if apply_break:
            # 首先收集当前子图的所有数据以确定最大值
            all_values = []
            for method in methods:
                method_df = df[df['#tool'] == method]
                metric_values = method_df[metric]
                if (metric_values == -1).all():
                    continue
                numeric_mask = metric_values != "-"
                numeric_values = metric_values[numeric_mask].astype(float)
                all_values.extend(numeric_values.tolist())
            
            if all_values:
                max_value = max(all_values)
                
                # 为每个子图单独设置分割点
                if metric[0:3] == "CPU":
                    # CPU指标使用自己的分割点
                    split_time = 40  # CPU分割点为30分钟
                elif metric[0:7] == "Elapsed":
                    # Elapsed指标使用自己的分割点
                    split_time = 10  # Elapsed分割点为20分钟
                elif metric[0:6] == "Memory":
                    split_time = 6
                
                # 确保分割点不超过最大值
                split_time = min(split_time, max_value * 0.9)
                
                # 为当前子图定义线性分段函数
                def linear_break(y):
                    if y <= split_time:
                        return y * ratio / split_time
                    else:
                        return ratio + (y - split_time) * (1 - ratio) / (max_value - split_time)
                
                # 为当前子图定义自定义y轴刻度位置
                # 创建主要刻度位置（显示实际数值）
                y_ticks = []
                y_tick_labels = []
                
                # 0到split_time之间的刻度
                step1 = int(int(split_time)/5)
                for tick in range(0, int(split_time) + step1, step1):
                    if tick <= split_time:
                        y_ticks.append(tick * ratio / split_time)
                        y_tick_labels.append(str(tick))
                
                # split_time到max_value之间的刻度
                step2 = int((int(max_value)-int(split_time))/5)
                for tick in range(int(split_time), int(max_value) + 10, step2):
                    if tick <= max_value:
                        y_ticks.append(ratio + (tick - split_time) * (1 - ratio) / (max_value - split_time))
                        y_tick_labels.append(str(tick))
                
                # 设置y轴刻度和标签
                ax.set_yticks(y_ticks)
                ax.set_yticklabels(y_tick_labels)
        
        for method_idx, method in enumerate(methods):
            method_df = df[df['#tool'] == method]
            
            metric_values = method_df[metric]
            # 检查该tool在当前指标中的所有值是否为-1
            if (metric_values == -1).all():
                continue  # 跳过该tool，不绘制折线
            
            # 过滤掉"-"值，只保留数值用于绘图
            numeric_mask = metric_values != "-"
            numeric_values = metric_values[numeric_mask].astype(float)
            numeric_tags = method_df['tag'][numeric_mask]
            
            # 收集有效数值
            valid_values.extend(numeric_values.tolist())
            
            # 应用分段变换（如果是CPU或Ela指标）
            if apply_break and linear_break is not None:
                transformed_values = [linear_break(y) for y in numeric_values]
                plot_values = transformed_values
            else:
                plot_values = numeric_values
            
            ax.plot(
                numeric_tags,
                plot_values,
                color=COLORS[method_idx],
                marker=markers[method_idx % len(markers)],  # 使用不同的点形状
                markersize=12,  # 稍微增大点的大小以便区分
                linewidth=3,
                linestyle='--'
            )
        
        # 如果是分段变换的图表，添加分隔线
        if apply_break and split_time is not None:
            ax.axhline(y=ratio, color='gray', linestyle='--', alpha=0.7, linewidth=1)
            ax.text(0.02, 0.48, str(int(split_time)), transform=ax.transAxes, color='red',
                   verticalalignment='top', fontsize=10)
        
        ax.set_ylabel(metric, fontsize=18)
        ax.tick_params(axis='x', rotation=45,labelsize=13)
        ax.set_xlabel(x_label, fontsize=18)
        ax.tick_params(axis='y', labelsize=13)
        
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(True)
        ax.spines['left'].set_visible(True)
        
        ax.xaxis.grid(
            True,
            color="white",
            linestyle="-",
            linewidth=0.8,
            alpha=0.9,
            zorder=0
        )
    
    # 隐藏多余子图（如果总子图数为奇数）
    if total_plots % ncol != 0:
        for j in range(total_plots, nrow * ncol):
            row = j // ncol
            col = j % ncol
            fig.add_subplot(gs[row, col]).axis('off')
    
    # 放置图例
    legend = fig.legend(
        handles=legend_elements,
        loc='upper center',
        bbox_to_anchor=(0.5, 0.95),
        ncol=len(methods),
        fontsize=20,
    )
    
    plt.subplots_adjust(
        left=0.07,
        right=0.95,
        bottom=0.05,
        top=0.88,
        hspace=0.4,
        wspace=0.25
    )
    
    # 保存图像
    plt.savefig(outputPNG, bbox_inches='tight')
    plt.savefig(outputSVG, bbox_inches='tight')
    plt.close()


if __name__ == "__main__":
    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "VZV"
    benchmark_file = os.path.join(inputdir,species_name,"accuracyMetrics","accuracyMetrics_plot.tsv")
    bench_keys = ["CPU time (min)","Elapsed time (min)","Memory (GB)"]
    out_path = os.path.join(inputdir,species_name,"accuracyMetrics/table/")
    os.makedirs(out_path,exist_ok=True)

    COLORS = ["#006633","#006699", "#FF9900", "#9F2B68", "#808000", "#CC0033","#5D478B"]
    markers = ['o', '^', 'D', 'v', 'p', 's','*','P']  # 圆形、正方形、上三角形、菱形、下三角形、五边形、五角星、加号(fill)
    x_label = "(Number of strains, div or uni)"

    out_name = "all_accuracy"
    loadAccuracyBenchmarkMerge(benchmark_file,out_path,out_name,bench_keys,COLORS,markers,x_label)
