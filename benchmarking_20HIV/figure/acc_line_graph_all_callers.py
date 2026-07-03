import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
import os
import math
import matplotlib.colors as mcolors

# 需要加上时间内存

def loadAccuracyBenchmarkMerge(benchmark_file, outPath, out_name, bench_keys, COLORS, markers, x_label, platform):
    """
    按照指定测序平台筛选数据，并使用tags作为横坐标绘制折线图
    特别处理NGA50等可能包含"-"值的指标
    """
    
    # 读取数据文件
    tbl = pd.read_csv(benchmark_file, sep="\t")
    
    # 按照tag列筛选指定测序平台的数据
    df = tbl[tbl['tag'] == platform]
    
    # 获取唯一的方法列表
    methods = df['caller'].unique()
    methods.sort()
    
    # 获取所有唯一的tags，按照它们在原始数据中出现的顺序
    # 首先获取第一个方法的所有tags作为参考顺序
    first_method_df = df[df['caller'] == methods[0]]
    all_tags = first_method_df['tags'].tolist()
    
    
    # 计算总子图数（常规指标+组合指标）
    total_plots = len(bench_keys)
    ncol = 2
    nrow = math.ceil(total_plots / ncol)
    
    # 设置子图的宽度和高度比为3:2
    subplot_width = 15 # 单个子图的宽度
    subplot_height = subplot_width * 3 / 5 # 单个子图的高度，保持3:2比例
    
    # 计算整体图表尺寸
    fig_width = subplot_width * ncol
    fig_height = subplot_height * nrow
    
    fig = plt.figure(figsize=(fig_width, fig_height), dpi=100)
    
    # 使用GridSpec创建更灵活的布局
    gs = plt.GridSpec(nrow, ncol, figure=fig, hspace=0.4, wspace=0.2)
    
    
    # 创建自定义图例元素
    legend_elements = [
        plt.Line2D([0], [0], color=COLORS[i], marker=markers[i % len(markers)],
                  linestyle='-', markersize=20, lw=6, label=method)
        for i, method in enumerate(methods)
    ]
    
    # 处理常规指标
    for ax_idx, metric in enumerate(bench_keys):
        row = ax_idx // ncol
        col = ax_idx % ncol
        ax = fig.add_subplot(gs[row, col])
        
        # 设置子图的宽度和高度比为3:2
        ax.set_aspect('auto')
        ax.set_box_aspect(3/5)
        
        # 收集所有有效数值用于确定纵坐标范围
        valid_values = []
        
        for method_idx, method in enumerate(methods):
            method_df = df[df['caller'] == method]
            
            # 对于每个tag，获取对应的指标值
            x_values = []
            y_values = []
            
            for tag_idx, tag in enumerate(all_tags):
                # 获取该tag对应的指标值
                try:
                    value = method_df[method_df['tags'] == tag][metric].iloc[0]
                except (IndexError, KeyError):
                    # 如果该tag不存在于当前方法中，跳过
                    continue
                
                # **特别处理NGA50等可能包含"-"的指标**
                if metric == "NGA50 (bp)" or metric == "NGA50":
                    # 对于NGA50，检查是否为"-"或非数值
                    if pd.isna(value) or value == "-" or value == -1:
                        # 跳过该点，不添加到连线中
                        continue
                    
                    # 尝试转换为数值
                    try:
                        y_val = float(value)
                        x_values.append(tag_idx)  # 使用索引而不是标签
                        y_values.append(y_val)
                        valid_values.append(y_val)
                    except (ValueError, TypeError):
                        # 如果无法转换为数值，跳过该点
                        continue
                else:
                    # 对于其他指标，正常处理
                    if pd.isna(value) or value == "-" or value == -1:
                        continue
                    
                    try:
                        y_val = float(value)
                        x_values.append(tag_idx)  # 使用索引而不是标签
                        y_values.append(y_val)
                        valid_values.append(y_val)
                    except (ValueError, TypeError):
                        continue
            
            # 只有当有有效数据点时才绘制
            if len(x_values) > 0:
                # 对x_values进行排序，确保连线按顺序连接
                sorted_indices = np.argsort(x_values)
                x_sorted = [x_values[i] for i in sorted_indices]
                y_sorted = [y_values[i] for i in sorted_indices]
                
                # 绘制连线
                ax.plot(
                    x_sorted,
                    y_sorted,
                    color=COLORS[method_idx],
                    marker=markers[method_idx % len(markers)],
                    markersize=12,
                    linewidth=3,
                    linestyle='--',
                    zorder=2
                )
        
        # 设置纵坐标范围（如果有有效数值）
        if valid_values:
            min_val = min(valid_values)
            max_val = max(valid_values)
            # 添加一些边距
            margin = (max_val - min_val) * 0.1 if max_val != min_val else 0.1
            ax.set_ylim(min_val - margin, max_val + margin)
        
        # # 设置x轴刻度为所有tags
        # ax.set_xticks(range(len(all_tags)))
        # ax.set_xticklabels(all_tags, rotation=45, ha='right', fontsize=18)

        # 显示所有tags但每隔一个显示标签
        ax.set_xticks(range(len(all_tags)))
        ax.set_xticklabels([tag if i % 2 == 0 else '' for i, tag in enumerate(all_tags)], rotation=45, ha='right', fontsize=12)

        if metric == "readClusterAccuracy (%)":
            ylabs = "RCA (%)"
        elif metric == "Earth mover's distance":
            ylabs = "EMD"
        else:
            ylabs = metric

        ax.set_ylabel(ylabs, fontsize=33)
        ax.tick_params(axis='x', rotation=45, labelsize=20)
        ax.set_xlabel(x_label, fontsize=32)
        ax.tick_params(axis='y', labelsize=30)

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(True)
        ax.spines['left'].set_visible(True)
        
        ax.xaxis.grid(True, color="white", linestyle="-", linewidth=0.8, alpha=0.9, zorder=0)
    
    # # 在最后一个子图位置（第2行第4列）创建图例子图
    # legend_ax = fig.add_subplot(gs[nrow-1, ncol-1])  # 最后一行最后一列
    # # 隐藏图例子图的坐标轴
    # legend_ax.axis('off')

    # legend_ax.set_title(platform, fontsize=40, y=0.5)  # y 值越小，标题越靠下
    # # 在图例子图中添加图例
    # # 添加图例（调整位置避免与标题重叠）
    # legend = legend_ax.legend(
    #     handles=legend_elements,
    #     loc='lower center',          # 将图例放在下方
    #     fontsize=38,
    #     frameon=True,
    #     facecolor='white',
    #     edgecolor='gray'
    # )
    # # 隐藏多余子图（如果有的话，除了图例子图）
    # # 由于我们已经将最后一个位置用于图例，所以不需要再隐藏
    # plt.subplots_adjust(
    #     left=0.07,
    #     right=0.95,
    #     bottom=0.05,
    #     top=0.95,  # 调整顶部空间
    #     hspace=0.4,
    #     wspace=0.25
    # )
    
    # ===== 在顶部添加左对齐的 title（在图例上方） =====
    fig.text(
        0.07, 0.95,                     # x=0.07（左对齐），y=0.93（在图例上方）
        platform,
        fontsize=35,
        fontweight='bold',
        ha='left',                      # 水平左对齐
        va='bottom',                    # 垂直底部对齐（文字底部在 y=0.93 处）
        transform=fig.transFigure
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
        bbox_to_anchor=(0.5, 0.96),
        ncol=len(methods),
        fontsize=35,
    )
    plt.subplots_adjust(
        left=0.07,
        right=0.95,
        bottom=0.05,
        top=0.9,
        hspace=0.4,
        wspace=0.2
    )
    # 保存图像
    outputPNG = os.path.join(outPath, out_name + ".png")
    output_tiff = os.path.join(outPath, f"{out_name}.tiff")
    output_eps = os.path.join(outPath, f"{out_name}.eps")
    outputJPEG = os.path.join(outPath, out_name + ".jpg")
    outputPDF = os.path.join(outPath, out_name + ".pdf")
    
    # plt.savefig(outputPDF, dpi=300, bbox_inches="tight", facecolor='white')
    plt.savefig(outputJPEG, dpi=300, bbox_inches="tight", facecolor='white')
    # plt.savefig(outputPNG, dpi=300, bbox_inches="tight", facecolor='white')    
    # plt.savefig(output_tiff, dpi=300, bbox_inches="tight", facecolor='white')
    # plt.savefig(output_eps, format='eps', bbox_inches="tight", facecolor='white')

    plt.close()


if __name__ == "__main__":
    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "20HIV"
    benchmark_file = os.path.join(inputdir, species_name, "accuracyMetrics", "accuracyMetrics_callers_plot.tsv")
    out_path = os.path.join(inputdir, species_name, "accuracyMetrics/table/")
    os.makedirs(out_path, exist_ok=True)
    
    bench_keys = ["precision (%)", "recall (%)", "F1", "ER (%)","readClusterAccuracy (%)",
                  "NGA50 (bp)", "Earth mover's distance", "nContigs"]
    
    COLORS = ["#006633", "#006699", "#FF9900", "#9F2B68", "#808000", "#CC0033", "#5D478B"]
    markers = ['o', '^', 'D', 'v', 'p', 's', '*', 'P']
    x_label = "tags"
    platforms = ["PacBio HiFi", "PacBio CLR", "ONT"]
    # platforms = ["PacBio HiFi"]

    
    # 为每个测序平台生成单独的图表
    for platform in platforms:
        out_name = f"accuracy_line_{platform}_callers_e"
        loadAccuracyBenchmarkMerge(benchmark_file, out_path, out_name, bench_keys,
                                  COLORS, markers, x_label, platform)
# 后面加上时间内存在重新跑一下

