# -*- coding: utf-8 -*-
"""
第一章第一节：重复、随机化与区组（Blocking）原则可视化
数据来源：data/ch1_sec1_principles_demo.csv
输出：scripts/ch1_sec1_principles_plot.png（600 DPI）
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# 中文字体与负号防乱码配置
sns.set_theme(style="ticks", font_scale=1.08)
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'Noto Sans CJK JP', 'Droid Sans Fallback', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42


def read_csv_safe(filepath):
    """兼容 UTF-8 与 GBK 编码的安全读取函数"""
    try:
        return pd.read_csv(filepath, encoding='utf-8')
    except UnicodeDecodeError:
        return pd.read_csv(filepath, encoding='gbk')


def main():
    df = read_csv_safe("data/ch1_sec1_principles_demo.csv")

    # 1. 技术重复求均值，得到代表独立生物学重复的乳酸产量
    df['Lactic_Acid_Mean'] = df[['Tech_Rep1', 'Tech_Rep2', 'Tech_Rep3']].mean(axis=1)

    # 2. 生成完全随机化的上机检测顺序号
    np.random.seed(42)
    df['Random_Test_Order'] = np.random.permutation(np.arange(1, len(df) + 1))

    # 3. 绘图
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=150)

    # 左图：按处理组对比，散点按原料批次着色
    sns.boxplot(
        data=df, x='Group', y='Lactic_Acid_Mean', ax=axes[0],
        palette=['#4C72B0', '#DD8452'], width=0.45, boxprops=dict(alpha=0.75)
    )
    sns.stripplot(
        data=df, x='Group', y='Lactic_Acid_Mean', hue='Batch', ax=axes[0],
        palette='Set1', size=8, jitter=0.12, dodge=False, edgecolor='black', linewidth=0.8
    )
    axes[0].set_title("A. 按处理组对比 (不同颜色点代表不同原料批次)", fontsize=11, fontweight='bold')
    axes[0].set_xlabel("氮源处理分组 (Group)", fontsize=10.5)
    axes[0].set_ylabel("乳酸产量 Lactic Acid (g/L)", fontsize=10.5)
    axes[0].legend(title='Batch', loc='upper left', frameon=True)

    # 右图：按原料批次区组分层展示
    sns.barplot(
        data=df, x='Batch', y='Lactic_Acid_Mean', hue='Group', ax=axes[1],
        palette=['#4C72B0', '#DD8452'], capsize=0.08, err_kws={'linewidth': 1.2},
        edgecolor='black'
    )
    axes[1].set_title("B. 区组化（Blocking）剥离原料批次背景波动", fontsize=11, fontweight='bold')
    axes[1].set_xlabel("原料批次区组 (Batch Block)", fontsize=10.5)
    axes[1].set_ylabel("乳酸产量 Lactic Acid (g/L)", fontsize=10.5)
    axes[1].set_ylim(0, 40)
    axes[1].legend(title='Group', loc='upper left', frameon=True)

    for ax in axes:
        sns.despine(ax=ax, top=True, right=True)

    plt.tight_layout()
    out_png = "outputs/ch1_sec1_principles_plot.png"
    plt.savefig(out_png, dpi=600, bbox_inches='tight')
    plt.close()
    print(f"[成功] 图表已保存至: {out_png} (600 DPI)")


if __name__ == '__main__':
    os.makedirs("outputs", exist_ok=True)
    main()
