# -*- coding: utf-8 -*-
"""
================================================================================
《实验设计与数据处理》配套代码 —— 第一章 第二节 课后作业
脚本名称：ch1_02_hw_tea_tidy_long_facet.py
代码目的：参考第二节 Tidy Data 代码，把桌面上的 tea.csv 宽表转换成长表（melt），
          并基于长表一键分面绘图，最后把长表还原回宽表以校验转换的可逆性。
数据来源：C:/Users/waq00/Desktop/tea.csv（33 个茶样 × 11 项成分指标）
输出位置：全部产物统一保存到 homework/ 文件夹（运行脚本时自动创建）
适用对象：食品科学与工程、生物工程及相关专业零编程基础硕士研究生
================================================================================
"""

import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")             # 无界面绘图后端：只导出图片文件，不弹窗、不依赖图形界面
import matplotlib.pyplot as plt
import seaborn as sns

# 全部产物统一输出到 outputs 文件夹
OUT_DIR = "outputs"
IN_CSV = "C:/Users/waq00/Desktop/tea.csv"

# 跨平台中文字体与负号防乱码配置（必须写在 sns.set_theme() 之后）
sns.set_theme(style="ticks", font_scale=1.08)
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'Noto Sans CJK JP', 'Droid Sans Fallback', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42

# 11 项待折叠的成分指标列（保持原表的列顺序，便于阅读）
VALUE_VARS = ['GA', 'COCO', 'EGC', 'C', 'EGCG', 'CAF', 'EC', 'ECG', '总酚', '总氨基酸', '总多糖']

# 种类编码 → 中文茶类名称（原表 1 = 绿茶，2 = 乌龙茶，3 = 红茶）
TYPE_MAP = {1: '绿茶', 2: '乌龙茶', 3: '红茶'}


def read_csv_safe(filepath):
    """兼容 UTF-8 与 GBK 编码的安全读取函数"""
    try:
        return pd.read_csv(filepath, encoding='utf-8')
    except UnicodeDecodeError:
        return pd.read_csv(filepath, encoding='gbk')


def main():
    print("=" * 72)
    print(">>> 第一章第二节作业：tea.csv 宽表 → 长表 → 分面绘图 <<<")
    print("=" * 72)

    df_wide = read_csv_safe(IN_CSV)
    print(f"[0] 原始宽表形状: {df_wide.shape}")
    print("[0] 原始宽表前 3 行：\n", df_wide.head(3))

    # 1. 轻度整理：品牌名去除首尾多余空格（原表存在 '龙井 ' 这类带空格的重复名称），
    #    并把数字编码 种类 转成可读的中文茶类
    df_wide['品牌名'] = df_wide['品牌名'].astype(str).str.strip()
    df_wide['茶类'] = df_wide['种类'].map(TYPE_MAP)

    # 2. 宽表 → 长表
    #   - frame      : 待转换的宽表 df_wide
    #   - id_vars    : 保持不动的标识列与分组列 ['NO.', '茶类', '品牌名']
    #   - value_vars : 需要被折叠合并的 11 个成分指标列
    #   - var_name   : 新生成的“指标名称列”的列名，设为 'Component'
    #   - value_name : 新生成的“观测数值列”的列名，设为 'Value'
    df_long = pd.melt(
        frame=df_wide,
        id_vars=['NO.', '茶类', '品牌名'],
        value_vars=VALUE_VARS,
        var_name='Component',
        value_name='Value'
    )
    # 保持分面顺序与原表列顺序一致（melt 默认按原列顺序，这里显式固定，防止版本差异）
    df_long['Component'] = pd.Categorical(df_long['Component'], categories=VALUE_VARS, ordered=True)
    df_long = df_long.sort_values(['NO.', 'Component'], kind='stable').reset_index(drop=True)

    out_long = f"{OUT_DIR}/ch1_02_tea_long_out.csv"
    df_long.to_csv(out_long, index=False, encoding='utf-8-sig')
    print(f"\n[1] 转换后的标准 Tidy 长表前 6 行：\n{df_long.head(6).to_string(index=False)}")
    print(f"[1] 长表已导出: {out_long}  (形状: {df_long.shape})")

    # 3. 长表 → 宽表（melt 的逆操作），用于验证转换无损可逆
    df_pivoted = df_long.pivot(
        index=['NO.', '茶类', '品牌名'], columns='Component', values='Value'
    ).reset_index()
    df_pivoted.columns.name = None
    df_pivoted = df_pivoted[['NO.', '茶类', '品牌名'] + VALUE_VARS]
    out_wide = f"{OUT_DIR}/ch1_02_tea_wide_restored.csv"
    df_pivoted.to_csv(out_wide, index=False, encoding='utf-8-sig')
    print(f"\n[2] 长表还原得到的宽表前 2 行：\n{df_pivoted.head(2).to_string(index=False)}")
    print(f"[2] 宽表已导出: {out_wide}  (形状: {df_pivoted.shape})")

    # 4. 基于 Tidy 长表一键分面绘图
    #   - x='茶类'         : 每个子图横轴按茶类分组比较（绿茶 / 乌龙茶 / 红茶）
    #   - col='Component'  : 按成分列自动拆分并排子图（分面 Facet）
    #   - col_wrap=4       : 每行最多 4 个子图，11 项指标排成 3 行更紧凑
    #   - sharey=False     : 各子图独立纵轴，因为 EGCG、总酚、CAF 之间量纲差异很大
    #   - sharex=False     : 每个子图都保留自己的横轴茶类标签，单独看任意一格也不会失去分组信息
    g = sns.catplot(
        data=df_long, x='茶类', y='Value', hue='茶类', col='Component', col_wrap=4,
        kind='box', sharey=False, sharex=False, legend=False,
        height=3.4, aspect=0.85,
        palette=['#55A868', '#C44E52', '#4C72B0'], width=0.5,
        boxprops=dict(alpha=0.7)
    )
    # 在每个分面子图上叠加真实个体散点，避免箱线图掩盖小样本（红茶仅 n = 4）的分布形态
    g.map_dataframe(
        sns.stripplot, x='茶类', y='Value',
        color='black', alpha=0.7, jitter=0.15, size=6
    )
    g.set_titles("{col_name}", fontweight='bold', size=11)
    # 横轴刻度本身已写明“红茶 / 绿茶 / 乌龙茶”，故不再重复添加 “茶类” 轴标题，图面更清爽
    g.set_axis_labels("", "测定值 (独立量纲)")
    for ax in g.axes.flat:
        sns.despine(ax=ax, top=True, right=True)
        for label in ax.get_xticklabels():
            label.set_rotation(30)
            label.set_ha('right')
            label.set_rotation_mode('anchor')
    plt.subplots_adjust(top=0.90, hspace=0.55)   # hspace 加大行间距，防止上一行的刻度文字压住下一行的分面标题
    g.fig.suptitle("tea.csv 宽表转长表后的 11 项成分分面箱线散点图（按茶类比较）",
                   fontsize=13, fontweight='bold')
    out_fig = f"{OUT_DIR}/ch1_02_tea_facet_boxplot.png"
    g.savefig(out_fig, dpi=600, bbox_inches='tight')
    plt.close()
    print(f"\n[成功] 分面图已保存至: {out_fig} (600 DPI)")

    print("\n" + "=" * 72)
    print(f">>> 本次作业全部产物已输出至 {OUT_DIR}/ 文件夹 <<<")
    print("=" * 72)


if __name__ == '__main__':
    os.makedirs(OUT_DIR, exist_ok=True)   # 在工作目录下创建 outputs 文件夹（已存在则不报错）
    main()
