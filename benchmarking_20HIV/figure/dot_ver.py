import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba

def calculate_quantiles(x):
    # 过滤掉NaN值
    x_clean = x.dropna()

    # 如果数据为空，返回NaN
    if len(x_clean) == 0:
        return pd.Series({
            'q1': np.nan,
            'median': np.nan,
            'q3': np.nan
        })

    return pd.Series({
        'q1': np.quantile(x_clean, 0.25),
        'median': np.median(x_clean),
        'q3': np.quantile(x_clean, 0.75)
    })


def dot_fig(benchmark_file, outPath, out_name, bench_keys, y_labels, y_groups, colors_list, label_name='tag', group_name='#tool'):

    # 读取数据
    tbl = pd.read_csv(benchmark_file, sep="\t")

    # 数据清洗：将"-"和"-1"替换为NaN
    for col in tbl.columns:
        if col in bench_keys:
            # 转换为字符串，然后替换
            tbl[col] = pd.to_numeric(tbl[col].replace(['-', '-1'], np.nan), errors='coerce')

    df = tbl
    y_lable1 = y_labels[0]

    box_height = 0.15
    # 为每个y标签和组分配y位置
    for y_label_idx, y_label in enumerate(y_labels):
        for group in y_groups:
            condition = (tbl[label_name] == y_label) & (tbl[group_name] == group)
            value = y_label_idx + (y_groups.index(group)-1)*box_height
            tbl.loc[condition, "y_pos"] = value

    # 创建大画布：2行4列
    fig, axes = plt.subplots(2, 4, figsize=(24, 15), facecolor='white')
    # 调整布局，为顶部图例预留空间
    fig.subplots_adjust(hspace=0.25, wspace=0.3, top=0.88)

    # 展平axes数组以便遍历
    axes_flat = axes.flatten()

    for i in range(len(bench_keys)):  # 所有8个子图均用于数据
        ax = axes_flat[i]
        bench_key = bench_keys[i]
        if bench_key == "readClusterAccuracy (%)":
            ylabs = "RCA (%)"
        elif bench_key == "Earth mover's distance":
            ylabs = "EMD"
        else:
            ylabs = bench_key

        # 计算分位数统计
        stats = df.groupby([label_name, group_name])[bench_key].apply(calculate_quantiles).unstack().reset_index()

        colors = dict()
        for j, group in enumerate(y_groups):
            colors[group] = colors_list[j]

        # 绘制散点图（跳过NaN值）
        for (y_label, group), group_df in df.groupby([label_name, group_name]):
            # 过滤掉NaN值
            valid_data = group_df[['y_pos', bench_key]].dropna()
            if not valid_data.empty:
                ax.scatter(
                    y=valid_data['y_pos'],
                    x=valid_data[bench_key],
                    color=colors[group],
                    s=50,
                    edgecolor='white',
                    alpha=1,
                    label=group if y_label == y_lable1 else "",
                    zorder=3
                )

        # 绘制统计箱型图
        for (y_label, group), stats_row in stats.groupby([label_name, group_name]):
            # 检查是否有有效数据
            q1_val = stats_row['q1'].values[0]
            q3_val = stats_row['q3'].values[0]
            median_val = stats_row['median'].values[0]

            if pd.isna(q1_val) or pd.isna(q3_val) or pd.isna(median_val):
                continue

            y_label_idx = y_labels.index(y_label)
            group_idx = y_groups.index(group)
            y_center = y_label_idx + (group_idx - 1)*box_height

            edge_color = colors[group]
            face_color = to_rgba(edge_color, alpha=0.4)

            # 绘制IQR箱体
            rect = plt.Rectangle(
                (q1_val, y_center - box_height/2),
                q3_val - q1_val,
                box_height,
                facecolor=face_color,
                linewidth=2,
                zorder=2
            )
            ax.add_patch(rect)

            # 绘制中位线
            ax.vlines(
                median_val,
                y_center - box_height/2,
                y_center + box_height/2,
                colors=edge_color,
                linewidths=2,
                zorder=2
            )

        # 坐标轴优化
        ax.set_yticks(np.arange(len(y_labels))+0.1)
        ax.set_yticklabels(y_labels, fontsize=24)
        ax.set_ylim(-0.35, len(y_labels)-0.3 + 0.1)
        ax.set_xlabel(ylabs, fontsize=24)
        ax.tick_params(axis='x', labelsize=20)
        ax.yaxis.grid(False)

        # 绘制水平参考线
        original_yticks = np.arange(len(y_labels)) + 0.22
        adjusted_ticks = original_yticks + 0.5

        for y in adjusted_ticks:
            ax.axhline(
                y,
                color='white',
                linestyle='--',
                linewidth=1,
                alpha=0.9,
                zorder=0
            )

        ax.xaxis.grid(
            True,
            color="white",
            linestyle="-",
            linewidth=0.8,
            alpha=0.9,
            zorder=0
        )

        # 去除四周边框线
        for spine in ax.spines.values():
            spine.set_visible(False)

        # 去除刻度线
        ax.tick_params(axis='both', which='both', length=0, width=0)

        # 去除每个子图的图例（后续统一添加）
        if ax.legend_:
            ax.legend_.remove()

        ax.set_facecolor('#eeeeee')

    # 在整张图的上方居中位置添加统一图例（作为标题）
    legend_elements = [
        Line2D([0], [0], marker='o', color='w',
               markerfacecolor=colors_list[i],
               markersize=14, label=y_groups[i])
        for i in range(len(y_groups))
    ]

    fig.legend(
        handles=legend_elements,
        loc='upper center',
        bbox_to_anchor=(0.5, 0.97),  # 上方居中
        ncol=len(y_groups),          # 水平排列
        fontsize=25,
        frameon=True,
        facecolor='white',
        edgecolor='gray'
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
    benchmark_file = os.path.join(inputdir,species_name,"accuracyMetrics","accuracyMetrics_sort_plot.tsv")
    out_path = os.path.join(inputdir,species_name,"accuracyMetrics/table/")
    os.makedirs(out_path, exist_ok=True)
    
    bench_keys = ["precision (%)", "recall (%)", "F1", "ER (%)","readClusterAccuracy (%)",
                  "NGA50 (bp)", "Earth mover's distance", "nContigs"]

    methods = ["HaploDMF", "RVHaplo", "Strainline", "devider", "iGDA", "virCHap"]
    colors_list = ["#006633", "#006699", "#FF9900", "#9F2B68", "#808000", "#CC0033"]
    platforms = ["hifi", "clr", "ont"]
    out_name = "6all_accuracy_dot_0624_e"
    
    dot_fig(benchmark_file, out_path, out_name, bench_keys, platforms, methods, colors_list, "tag", "#tool")
