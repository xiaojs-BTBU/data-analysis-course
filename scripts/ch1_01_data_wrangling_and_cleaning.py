# -*- coding: utf-8 -*-
"""
================================================================================
《实验设计与数据处理》配套代码 —— 第一章 课后作业
脚本名称：ch1_01_data_wrangling_and_cleaning.py
数据来源：data/ch1_hw_sec1_replicates.csv     —— 第一节：重复、随机化与区组
          data/ch1_hw_sec2_wide_table.csv     —— 第二节：宽表转长表再转回宽表
          data/ch1_hw_sec3_dirty_data.csv     —— 第三节：缺失值插补与离群值判别
输出位置：全部产出统一保存到 homework/ 文件夹（运行脚本时自动创建）
适用对象：食品科学与工程、生物工程及相关专业零编程基础硕士研究生
================================================================================
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")             # 无界面绘图后端：只导出图片文件，不弹窗、不依赖图形界面
import matplotlib.pyplot as plt
import seaborn as sns

# 全部产物统一输出到 outputs 文件夹
OUT_DIR = "outputs"

# 跨平台中文字体与负号防乱码配置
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


# ==============================================================================
# 第一节：生物学重复识别、随机化上机次序与区组（DO_Level）效应可视化
# ==============================================================================
def run_section1_principles():
    print("\n" + "=" * 72)
    print(">>> 第一章第一节：重复与随机化原则 + 区组（DO_Level）效应 <<<")
    print("=" * 72)

    df_sec1 = read_csv_safe("data/ch1_hw_sec1_replicates.csv")
    print("[原始数据预览 (每个 Well_ID 为一次独立测定)]：\n", df_sec1.head(4))

    # 1. 重复类型的判定
    #    本表不含 Tech_Rep1~3 这类酶标仪技术重复列，每一行就是一个独立的生物学重复，
    #    因此无需再做“技术重复求平均”这一步，样本量 n 直接等于行数。
    print(f"\n[1] 样本行数 = {len(df_sec1)}，每行为 1 个独立生物学重复（表内无技术重复列，无需合并）")
    print("[1] 处理分组 Group 与区组因素 DO_Level 的交叉计数：\n",
          df_sec1.groupby(['Group', 'DO_Level']).size().to_string())

    # 2. 生成完全随机化的仪器测定先后顺序（防止仪器预热或时间漂移带来的系统偏倚）
    np.random.seed(42)  # 固定随机种子，保证每次运行生成的随机顺序完全可复现
    df_sec1['Random_Test_Order'] = np.random.permutation(np.arange(1, len(df_sec1) + 1))

    # 导出加上随机顺序号后的表格（utf-8-sig 保证中文 Excel 双击打开不乱码）
    out_csv = f"{OUT_DIR}/ch1_hw_sec1_replicates_out.csv"
    df_sec1.to_csv(out_csv, index=False, encoding='utf-8-sig')
    print("\n[2] 规整后数据预览 (含随机上机顺序号)：\n",
          df_sec1[['Well_ID', 'Group', 'DO_Level', 'IL_6', 'Random_Test_Order']].head(6))
    print(f"[2] 已导出: {out_csv}")

    # 3. 绘制“处理效应”与“区组效应”的对比图（以 IL_6 为例，该指标无极端异常值干扰）
    metric = 'IL_6'
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=150)

    # 左图：只按处理组对比，散点按 DO_Level 着色
    sns.boxplot(
        data=df_sec1, x='Group', y=metric, ax=axes[0],
        palette=['#4C72B0', '#DD8452'], width=0.45, boxprops=dict(alpha=0.75)
    )
    sns.stripplot(
        data=df_sec1, x='Group', y=metric, hue='DO_Level', ax=axes[0],
        palette='Set1', size=8, jitter=0.12, dodge=False, edgecolor='black', linewidth=0.8
    )
    axes[0].set_title("A. 按处理组对比 (点的颜色 = 溶氧区组)", fontsize=11, fontweight='bold')
    axes[0].set_xlabel("处理分组 (Group)", fontsize=10.5)
    axes[0].set_ylabel("IL-6 含量 (pg/mL)", fontsize=10.5)

    # 右图：按区组 (DO_Level) 分组展示，观察区组内部处理效应是否稳定
    sns.barplot(
        data=df_sec1, x='DO_Level', y=metric, hue='Group', ax=axes[1],
        palette=['#4C72B0', '#DD8452'], capsize=0.08, err_kws={'linewidth': 1.2},
        edgecolor='black', dodge=False
    )
    axes[1].set_title("B. 按溶氧区组 (DO_Level) 分层展示", fontsize=11, fontweight='bold')
    axes[1].set_xlabel("溶氧水平区组 (DO_Level Block)", fontsize=10.5)
    axes[1].set_ylabel("IL-6 含量 (pg/mL)", fontsize=10.5)

    for ax in axes:
        sns.despine(ax=ax, top=True, right=True)
    plt.tight_layout()
    out_png = f"{OUT_DIR}/ch1_hw_sec1_principles_plot.png"
    plt.savefig(out_png, dpi=600, bbox_inches='tight')
    plt.close()
    print(f"[成功] 第一节图表已保存至: {out_png} (600 DPI)")


# ==============================================================================
# 第二节：Tidy Data 宽表 → 长表（melt）→ 再还原回宽表（pivot）
# ==============================================================================
def run_section2_tidy_data():
    print("\n" + "=" * 72)
    print(">>> 第一章第二节：宽表转长表（melt）与长表还原宽表（pivot） <<<")
    print("=" * 72)

    df_wide = read_csv_safe("data/ch1_hw_sec2_wide_table.csv")
    print("[原始宽表 (Wide Format) 前 3 行]：\n", df_wide.head(3))

    # 1. 宽表 → 长表
    # 参数详解：
    #   - frame      : 待转换的宽表 df_wide
    #   - id_vars    : 保持不动的标识列与分组列 ['Tea_ID', 'Tea_Type']
    #   - value_vars : 需要被折叠合并的 6 个儿茶素组分列
    #   - var_name   : 新生成的“指标名称列”的列名，设为 'Component'
    #   - value_name : 新生成的“观测数值列”的列名，设为 'Value'
    df_long = pd.melt(
        frame=df_wide,
        id_vars=['Tea_ID', 'Tea_Type'],
        value_vars=['EGCG', 'EGC', 'ECG', 'EC', 'C', 'GCG'],
        var_name='Component',
        value_name='Value'
    )
    out_long = f"{OUT_DIR}/ch1_hw_sec2_long_out.csv"
    df_long.to_csv(out_long, index=False, encoding='utf-8-sig')
    print("\n[1] 转换后的标准 Tidy 长表 (Long Format) 前 6 行：\n", df_long.head(6))
    print(f"[1] 长表已导出: {out_long}  (形状: {df_long.shape})")

    # 2. 长表 → 宽表（melt 的逆操作）
    df_pivoted = df_long.pivot(
        index=['Tea_ID', 'Tea_Type'], columns='Component', values='Value'
    ).reset_index()
    out_wide = f"{OUT_DIR}/ch1_hw_sec2_wide_restored.csv"
    df_pivoted.to_csv(out_wide, index=False, encoding='utf-8-sig')
    print("\n[2] 长表还原得到的宽表前 2 行：\n", df_pivoted.head(2))
    print(f"[2] 宽表已导出: {out_wide}  (形状: {df_pivoted.shape})")

    # 3. 基于 Tidy 长表一键分面绘图
    #   - x='Tea_Type'    : 每个子图横轴按茶类分组比较（绿茶 / 乌龙茶 / 红茶）
    #   - col='Component' : 按组分列自动拆分为 6 个并排子图（分面 Facet）
    #   - sharey=False    : 各子图独立纵轴，因为 EGCG(几十) 与 GCG(几) 量纲差异大
    g = sns.catplot(
        data=df_long, x='Tea_Type', y='Value', col='Component',
        kind='box', sharey=False, height=3.6, aspect=0.78,
        palette=['#55A868', '#C44E52', '#4C72B0'], width=0.45,
        boxprops=dict(alpha=0.7)
    )
    # 在每个分面子图上叠加真实个体散点
    g.map_dataframe(
        sns.stripplot, x='Tea_Type', y='Value',
        color='black', alpha=0.7, jitter=0.15, size=6
    )
    g.set_titles("{col_name}", fontweight='bold', size=11)
    g.set_axis_labels("茶类 (Tea_Type)", "测定值 (独立量纲)")
    # 横轴标签倾斜 45 度并右对齐，避免 3 个茶类名称在窄子图里相互重叠
    for ax in g.axes.flat:
        for label in ax.get_xticklabels():
            label.set_rotation(45)
            label.set_ha('right')
            label.set_rotation_mode('anchor')
    plt.subplots_adjust(top=0.82)
    g.fig.suptitle("基于 Tidy Data 长表一键生成的 6 项儿茶素组分分面箱线散点图",
                   fontsize=12.5, fontweight='bold')
    out_fig = f"{OUT_DIR}/ch1_hw_sec2_tidy_facet.png"
    g.savefig(out_fig, dpi=600, bbox_inches='tight')
    plt.close()
    print(f"[成功] 第二节分面图已保存至: {out_fig} (600 DPI)")


# ==============================================================================
# 第三节：缺失值组内中位数插补与 3σ vs IQR 离群值判别对比
# ==============================================================================
def run_section3_data_cleaning():
    print("\n" + "=" * 72)
    print(">>> 第一章第三节：缺失值组内中位数插补与 3σ / IQR 离群点判别 <<<")
    print("=" * 72)

    df_raw = read_csv_safe("data/ch1_hw_sec3_dirty_data.csv")
    metrics = ['Pesticide_A', 'Pesticide_B', 'Nitrate_mg_kg']

    # 1. 缺失值统计与组内中位数稳健插补
    print("[1] 各指标缺失值 (NaN) 统计：\n", df_raw[metrics].isnull().sum())
    df_imputed = df_raw.copy()
    for col in metrics:
        # groupby('Group')[col].transform('median') 会自动算出每个样本所属组的组内中位数
        group_medians = df_imputed.groupby('Group')[col].transform('median')
        df_imputed[col] = df_imputed[col].fillna(group_medians)

    # 2. 对比 3σ 原则 与 1.5*IQR 箱线图法则对离群点的检出灵敏度
    outlier_records = []
    for col in metrics:
        for grp in df_imputed['Group'].unique():
            sub = df_imputed[df_imputed['Group'] == grp]
            vals = sub[col]

            # (a) 3σ 原则边界: Mean ± 3 * SD
            mu, sd = vals.mean(), vals.std(ddof=1)
            low_3sigma, high_3sigma = mu - 3 * sd, mu + 3 * sd

            # (b) 箱线图 IQR 原则边界: [Q1 - 1.5*IQR, Q3 + 1.5*IQR]
            q1, q3 = vals.quantile(0.25), vals.quantile(0.75)
            iqr = q3 - q1
            low_iqr, high_iqr = q1 - 1.5 * iqr, q3 + 1.5 * iqr

            for idx, row in sub.iterrows():
                v = row[col]
                flag_iqr = (v < low_iqr) or (v > high_iqr)
                flag_3sigma = (v < low_3sigma) or (v > high_3sigma)
                if flag_iqr or flag_3sigma:
                    outlier_records.append({
                        "Veg_ID": row['Veg_ID'], "Group": grp, "Metric": col, "Value": v,
                        "IQR_Bounds": f"[{low_iqr:.1f}, {high_iqr:.1f}]",
                        "Detected_by_IQR": "是 (Yes)" if flag_iqr else "否 (No)",
                        "3Sigma_Bounds": f"[{low_3sigma:.1f}, {high_3sigma:.1f}]",
                        "Detected_by_3Sigma": "是 (Yes)" if flag_3sigma else "否 (漏检!)"
                    })

    df_outliers = pd.DataFrame(outlier_records)
    print("\n[2] 3σ 原则 vs 箱线图 IQR 准则离群点检出对比表：\n",
          df_outliers.to_string(index=False))
    out_report = f"{OUT_DIR}/ch1_hw_sec3_outlier_report.csv"
    out_clean = f"{OUT_DIR}/ch1_hw_sec3_cleaned_out.csv"
    df_outliers.to_csv(out_report, index=False, encoding='utf-8-sig')
    df_imputed.to_csv(out_clean, index=False, encoding='utf-8-sig')
    print(f"[2] 离群点报告已导出: {out_report}")
    print(f"[2] 插补后数据已导出: {out_clean}")

    # 3. 绘制离群点清洗诊断可视化图
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=150)

    # 左图：含极端离群点的 Pesticide_A 分布
    sns.boxplot(data=df_imputed, x='Group', y='Pesticide_A', ax=axes[0], width=0.4,
                palette=['#E41A1C', '#377EB8'], boxprops=dict(alpha=0.6))
    sns.stripplot(data=df_imputed, x='Group', y='Pesticide_A', ax=axes[0],
                  color='black', size=7, jitter=0.12)
    axes[0].annotate("进样异常极端离群点 (W06: 495.0)\n被 IQR 法精准捕获!", xy=(0, 495), xytext=(0.25, 430),
                     arrowprops=dict(facecolor='red', shrink=0.08, width=1.5, headwidth=6),
                     fontsize=9.5, fontweight='bold', color='darkred',
                     bbox=dict(boxstyle='round,pad=0.3', facecolor='#FFF3CD', edgecolor='red'))
    axes[0].set_title("A. 离群点诊断前：极端异常值严重拉偏坐标轴", fontsize=11, fontweight='bold')
    axes[0].set_xlabel("处理分组 (Group)", fontsize=10.5)
    axes[0].set_ylabel("农药 A 残留量 (μg/kg)", fontsize=10.5)

    # 右图：核查实验记录确认为进样故障后，剔除该点后的真实分布
    df_fixed = df_imputed[df_imputed['Pesticide_A'] < 400]
    sns.boxplot(data=df_fixed, x='Group', y='Pesticide_A', ax=axes[1], width=0.4,
                palette=['#E41A1C', '#377EB8'], boxprops=dict(alpha=0.7))
    sns.stripplot(data=df_fixed, x='Group', y='Pesticide_A', ax=axes[1],
                  color='black', size=7, jitter=0.12)
    axes[1].set_title("B. 排查仪器故障剔除异常点后：组间差异清晰呈现", fontsize=11, fontweight='bold')
    axes[1].set_xlabel("处理分组 (Group)", fontsize=10.5)
    axes[1].set_ylabel("农药 A 残留量 (μg/kg)", fontsize=10.5)

    for ax in axes:
        sns.despine(ax=ax, top=True, right=True)
    plt.tight_layout()
    out_fig = f"{OUT_DIR}/ch1_hw_sec3_outlier_check.png"
    plt.savefig(out_fig, dpi=600, bbox_inches='tight')
    plt.close()
    print(f"[成功] 第三节清洗诊断图已保存至: {out_fig} (600 DPI)")


if __name__ == '__main__':
    os.makedirs(OUT_DIR, exist_ok=True)   # 在工作目录下创建 outputs 文件夹（已存在则不报错）
    run_section1_principles()
    run_section2_tidy_data()
    run_section3_data_cleaning()
    print("\n" + "=" * 72)
    print(f">>> 全部作业产物已输出至 {OUT_DIR}/ 文件夹 <<<")
    print("=" * 72)
