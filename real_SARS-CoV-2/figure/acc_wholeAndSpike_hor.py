import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
from matplotlib.patches import Patch

def loadAccuracyBenchmarkMerge(benchmark_file, outPath, out_name, bench_keys, COLORS, tags, hatches):
    # 读取数据文件
    df = pd.read_csv(benchmark_file, sep="\t")

    # 获取唯一的方法列表
    methods = df['#tool'].unique()
    methods.sort()

    # 设置绘图参数 - 3行4列
    fig, axes = plt.subplots(3, 4, figsize=(34, 24))  # 调整高度以容纳更多行
    axes = axes.flatten()  # 展平为1维数组，共12个

    # 遍历前11个指标（索引0-10）
    for i, metric in enumerate(bench_keys):
        ax = axes[i]

        # 设置柱状图的位置 - 对于水平柱状图，y轴表示方法
        y = np.arange(len(methods))
        height = 0.4

        # 判断是否为需要整数格式的指标
        is_integer_metric = False
        if metric in ['NGA50 (bp)', 'nContigs']:
            is_integer_metric = True

        # 为每个tag绘制柱子
        for j, tag in enumerate(tags):
            tag_data = df[df['tag'] == tag]
            values = []
            raw_values = []
            skip_methods = []

            for k, method in enumerate(methods):
                method_data = tag_data[tag_data['#tool'] == method]
                if not method_data.empty:
                    val = method_data[metric].values[0]
                    raw_values.append(val)

                    if pd.isna(val) or (isinstance(val, str) and val.strip() == ''):
                        skip_methods.append(k)
                        values.append(0)
                    elif isinstance(val, str) and val.strip().lower() == 'n':
                        values.append(0)
                    else:
                        try:
                            if is_integer_metric:
                                values.append(int(float(val)))
                            else:
                                values.append(float(val))
                        except:
                            values.append(0)
                else:
                    raw_values.append(None)
                    skip_methods.append(k)
                    values.append(0)

            # 过滤有效数据
            filtered_y = []
            filtered_values = []
            filtered_raw_values = []

            for k in range(len(methods)):
                if k not in skip_methods:
                    filtered_y.append(y[k])
                    filtered_values.append(values[k])
                    filtered_raw_values.append(raw_values[k])

            if filtered_values:
                bar_y = np.array(filtered_y) + j * height - height / 2
                bars = ax.barh(bar_y, filtered_values, height,
                               label=tag, color=COLORS[j], edgecolor='black',
                               linewidth=0.5, alpha=0.95)

                # 为每个柱子添加标签
                for bar_idx, (bar, raw_val) in enumerate(zip(bars, filtered_raw_values)):
                    width = bar.get_width()
                    if raw_val is not None and isinstance(raw_val, str) and raw_val.strip().lower() == 'n':
                        ax.text(width + 0.01,
                                bar.get_y() + bar.get_height() / 2.,
                                'None',
                                ha='left', va='center',
                                fontsize=29, color='black')
                    elif width > 0:
                        if is_integer_metric:
                            label_text = f'{int(width)}'
                        else:
                            label_text = f'{width:.2f}'
                        ax.text(width + 0.01,
                                bar.get_y() + bar.get_height() / 2.,
                                label_text,
                                ha='left', va='center',
                                fontsize=30)

        # 设置子图属性
        if metric == "readClusterAccuracy (%)":
            xlabs = "RCA (%)"
        elif metric == "Earth mover's distance":
            xlabs = "EMD"
        else:
            xlabs = metric
        ax.set_xlabel(xlabs, fontsize=42)
        ax.tick_params(axis='x', labelsize=28)
        ax.set_yticks(y)
        ax.tick_params(axis='y', labelsize=24)
        ax.set_yticklabels(methods, fontsize=40, ha='right')

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_visible(True)
        ax.spines['left'].set_visible(True)

        # 设置x轴范围，避免标签被截断
        x_min, x_max = ax.get_xlim()
        ax.set_xlim(0, x_max * 1.1)

    # 隐藏第12个子图（索引11）的坐标轴，用于放置图例
    legend_ax = axes[11]
    legend_ax.axis('off')

    # 创建图例句柄
    legend_elements = []
    for i in range(len(tags)):
        legend_elements.append(Patch(facecolor=COLORS[i], edgecolor='black',
                                     alpha=0.95, label=tags[i]))

    # 在最后一个子图中添加图例
    legend_ax.legend(handles=legend_elements,
                     loc='center',
                     fontsize=45,
                     frameon=True,
                     fancybox=True,
                     shadow=True)

    # 调整布局 - 增加子图之间的间距
    plt.tight_layout(rect=[0, 0, 1, 0.95], h_pad=6, w_pad=2)

    # 保存图像
    outputPNG = os.path.join(outPath, out_name + ".png")
    output_tiff = os.path.join(outPath, f"{out_name}.tiff")
    output_eps = os.path.join(outPath, f"{out_name}.eps")
    outputJPEG = os.path.join(outPath, out_name + ".jpg")
    outputPDF = os.path.join(outPath, out_name + ".pdf")

    plt.savefig(outputJPEG, dpi=300, bbox_inches="tight", facecolor='white')
    # 如需其他格式，取消注释
    # plt.savefig(outputPNG, dpi=300, bbox_inches="tight", facecolor='white')
    # plt.savefig(outputPDF, dpi=300, bbox_inches="tight", facecolor='white')
    # plt.savefig(output_tiff, dpi=300, bbox_inches="tight", facecolor='white')
    # plt.savefig(output_eps, format='eps', bbox_inches="tight", facecolor='white')

    plt.close()


if __name__ == "__main__":
    inputdir = "/hdd_data/gaoyun/poly/virus/data/"
    species_name = "SARS_HAT-24"
    benchmark_file = os.path.join(inputdir, species_name, "accuracyMetrics", "accuracyMetrics_plot.tsv")
    bench_keys = ["precision (%)", "recall (%)", "F1", "ER (%)", "readClusterAccuracy (%)",
                  "NGA50 (bp)", "Earth mover's distance", "nContigs",
                  "CPU time (min)", "Elapsed time (min)", "Memory (GB)"]

    out_path = os.path.join(inputdir, species_name, "accuracyMetrics/table/")
    os.makedirs(out_path, exist_ok=True)

    COLORS = ['#235977', '#dc843f']
    tags = ["whole", "spike"]
    hatches = ['//', '\\\\']

    out_name = "accuracy_time_MB_bar_hor_e"
    loadAccuracyBenchmarkMerge(benchmark_file, out_path, out_name, bench_keys, COLORS, tags, hatches)