import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
import os
import math
import matplotlib.colors as mcolors

# 时间内存图还是跟之前一样

def loadAccuracyBenchmarkMerge(benchmark_file, outPath, out_name, bench_keys, COLORS, markers, x_label):  
    # 读取数据文件
    tbl = pd.read_csv(benchmark_file, sep="\t")
    titles = tbl['title'].unique()

    for title in titles:

        # 按照tag列筛选指定测序平台的数据
        df = tbl[tbl['title'] == title]
        
        # 获取唯一的方法列表
        methods = df['tag'].unique()
        methods.sort()
    
        # # 获取所有唯一的tags，按照它们在原始数据中出现的顺序
        # # 首先获取第一个方法的所有tags作为参考顺序
        # first_method_df = df[df['#tool'] == methods[0]]
        # all_tags = first_method_df['tags'].tolist()
        
        # # 如果方法数量超过8种，循环使用这些形状
        # if len(methods) > 8:
        #     markers = markers * (len(methods) // 8 + 1)
        
        # 计算总子图数（常规指标+组合指标）
        total_plots = len(bench_keys)
        ncol = 4
        nrow = math.ceil(total_plots / ncol)
        
        # 设置子图的宽度和高度比为3:2
        subplot_width = 5  # 单个子图的宽度
        subplot_height = subplot_width * 3 / 4  # 单个子图的高度，保持3:2比例
        
        # 计算整体图表尺寸
        fig_width = subplot_width * ncol + 2  # 额外留出边距
        fig_height = subplot_height * nrow + 2  # 额外留出边距
        
        fig = plt.figure(figsize=(fig_width, fig_height), dpi=100)
        
        # 使用GridSpec创建更灵活的布局
        gs = plt.GridSpec(nrow, ncol, figure=fig, hspace=0.3, wspace=0.3)
        
        # 创建自定义图例元素 - 修改为包含形状信息
        legend_elements = [
            plt.Line2D([0], [0], color=COLORS[i], marker=markers[i % len(markers)],
                    linestyle='-', markersize=14, lw=4, label=method)
            for i, method in enumerate(methods)
        ]
        
        # 处理常规指标（从组合指标之后的位置开始）
        for ax_idx, metric in enumerate(bench_keys):
            row = ax_idx // ncol
            col = ax_idx % ncol
            ax = fig.add_subplot(gs[row, col])
            
            # 设置子图的宽度和高度比为3:2
            ax.set_aspect('auto')  # 保持自动比例
            ax.set_box_aspect(3.5/4)  # 设置宽高比为3:2（高度:宽度 = 2:3）
            
            # 收集所有有效数值用于确定纵坐标范围
            valid_values = []
            
            for method_idx, method in enumerate(methods):
                method_df = df[df['tag'] == method]

                metric_values = method_df[metric]
                # 检查该tool在当前指标中的所有值是否为-1
                if (metric_values == -1).all():
                    continue  # 跳过该tool，不绘制折线
                
                # 过滤掉"-"值，只保留数值用于绘图
                numeric_mask = metric_values != "-"
                numeric_values = metric_values[numeric_mask].astype(float)
                numeric_tags = method_df['tags'][numeric_mask]
                
                # 收集有效数值
                valid_values.extend(numeric_values.tolist())
                
                ax.plot(
                    numeric_tags,
                    numeric_values,
                    color=COLORS[method_idx],
                    marker=markers[method_idx % len(markers)],  # 使用不同的点形状
                    markersize=12,  # 稍微增大点的大小以便区分
                    linewidth=3,
                    linestyle='--'
                )
            
            # 设置纵坐标范围（如果有有效数值）
            if valid_values:
                min_val = min(valid_values)
                max_val = max(valid_values)
                # 添加一些边距
                margin = (max_val - min_val) * 0.1 if max_val != min_val else 0.1
                ax.set_ylim(min_val - margin, max_val + margin)
            
            if metric == "readClusterAccuracy (%)":
                ylabs = "RCA (%)"
            elif metric == "Earth mover's distance":
                ylabs = "EMD"
            else:
                ylabs = metric
            ax.set_ylabel(ylabs, fontsize=24)
            ax.tick_params(axis='x', labelsize=20)
            ax.set_xlabel(x_label, fontsize=24)
            ax.tick_params(axis='y', labelsize=20)
            
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)
            ax.spines['bottom'].set_visible(True)
            ax.spines['left'].set_visible(True)
            
            ax.xaxis.grid(True, color="white", linestyle="-", linewidth=0.8, alpha=0.9, zorder=0)
        
        # # 在最后一个子图位置（第2行第4列）创建图例子图
        # legend_ax = fig.add_subplot(gs[nrow-1, ncol-1])  # 最后一行最后一列
        # # 隐藏图例子图的坐标轴
        # legend_ax.axis('off')

        # legend_ax.set_title(title, fontsize=28, y=0.6)  # y 值越小，标题越靠下
        # # 在图例子图中添加图例
        # # 添加图例（调整位置避免与标题重叠）
        # legend = legend_ax.legend(
        #     handles=legend_elements,
        #     loc='lower center',          # 将图例放在下方
        #     fontsize=27,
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
            0.07, 0.98,                     # x=0.07（左对齐），y=0.93（在图例上方）
            title,
            fontsize=28,
            fontweight='bold',
            ha='left',                      # 水平左对齐
            va='bottom',                    # 垂直底部对齐（文字底部在 y=0.93 处）
            transform=fig.transFigure
        )

        # 放置图例（标题下方居中）
        legend = fig.legend(
            handles=legend_elements,
            loc='upper center',
            bbox_to_anchor=(0.5, 0.96),
            ncol=len(methods),
            fontsize=26,
        )

        plt.subplots_adjust(
            left=0.07,
            right=0.95,
            bottom=0.05,
            top=0.82,
            hspace=0.4,
            wspace=0.25
        )

        # 保存图像
        tmp_out_name = out_name+"_"+title
        outputPNG = os.path.join(outPath, tmp_out_name + ".png")
        output_tiff = os.path.join(out_path, f"{tmp_out_name}.tiff")
        output_eps = os.path.join(out_path, f"{tmp_out_name}.eps")
        outputJPEG = os.path.join(outPath, tmp_out_name + ".jpg")
        outputPDF = os.path.join(outPath, tmp_out_name + ".pdf")

        # plt.savefig(outputPDF, dpi=300, bbox_inches="tight", facecolor='white')
        plt.savefig(outputJPEG, dpi=300, bbox_inches="tight", facecolor='white')
        # plt.savefig(outputPNG, dpi=300, bbox_inches="tight", facecolor='white')    
        # plt.savefig(output_tiff, dpi=300, bbox_inches="tight", facecolor='white')
        # plt.savefig(output_eps, format='eps', bbox_inches="tight", facecolor='white')

        plt.close()


if __name__ == "__main__":

    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "20HIV"
    benchmark_file = os.path.join(inputdir,species_name,"accuracyMetrics","accuracyMetrics_vcf_plot.tsv")
    out_path = os.path.join(inputdir, species_name, "accuracyMetrics/table/")
    os.makedirs(out_path, exist_ok=True)

    bench_keys = ["precision (%)", "recall (%)", "F1", "ER (%)","readClusterAccuracy (%)",
                  "NGA50 (bp)", "Earth mover's distance", "nContigs"]
    
    COLORS = ["#006633", "#006699", "#FF9900", "#9F2B68", "#808000", "#CC0033", "#5D478B"]
    markers = ['o', '^', 'D', 'v', 'p', 's', '*', 'P']
    x_label = "ppv/sen"
    
    # 为每个测序平台生成单独的图表
    out_name = f"accuracy_vcf_e"
    loadAccuracyBenchmarkMerge(benchmark_file, out_path, out_name, bench_keys,
                                COLORS, markers, x_label)
