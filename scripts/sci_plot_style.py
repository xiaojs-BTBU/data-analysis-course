# -*- coding: utf-8 -*-
"""
================================================================================
科研绘图统一样式模块（通用可复用）
文件名称：sci_plot_style.py
模块定位：所有分析脚本的绘图入口。只负责“样式 + 保存 + 标注”，不掺入任何业务数据，
          因此可以跨章节、跨项目直接 import 复用。
核心能力：
    1. setup()            —— 一行完成中文字体、负号、字号、线宽、配色、导出格式的全局设置
    2. save_figure()      —— 统一按 600 DPI 导出 PNG / PDF，自动建目录、自动裁白边
    3. sig_stars() / format_p()      —— 统一显著性星号与 p 值文本格式
    4. add_p_bracket()    —— 在指定两组之间画显著性括号
    5. panel_letter()     —— 给子图加 A / B / C 编号
    6. despine() / tidy_facets()     —— 统一去除多余边框、整理分面图刻度
    7. OKABE_ITO / FIG_SIZES         —— 色盲友好色板、单栏/双栏标准图幅
适用对象：食品科学与工程、生物工程及相关专业零编程基础硕士研究生
================================================================================

最简用法（三步）：
    from sci_plot_style import setup, save_figure, OKABE_ITO
    setup()                                   # 脚本开头调用一次即可
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ...
    save_figure(fig, "fig1.png")              # 自动 600 DPI + 紧密裁剪
"""

import os
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")             # 无界面后端：只导出文件，不弹窗，适合批量脚本与服务器
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import seaborn as sns

# 中文字体回退顺序：Windows 自带 → 开源思源/Noto → 跨平台全字符集 → 英文兜底
CJK_FONT_CANDIDATES = [
    "SimHei",              # Windows 黑体（最常用）
    "Microsoft YaHei",     # Windows 微软雅黑
    "Noto Sans CJK SC",    # Linux 常见中文字体
    "Source Han Sans SC",  # 思源黑体简体
    "WenQuanYi Zen Hei",   # Linux 文泉驿
    "Arial Unicode MS",    # macOS 全字符集
    "DejaVu Sans",         # 英文兜底（不含中文字形，仅防止完全无字体可用）
]

# 色盲友好配色（Okabe-Ito）：红绿色盲也能区分，适合期刊与答辩投影
OKABE_ITO = {
    "orange":      "#E69F00",
    "skyblue":     "#56B4E9",
    "green":       "#009E73",
    "yellow":      "#F0E442",
    "blue":        "#0072B2",
    "vermillion":  "#D55E00",
    "purple":      "#CC79A7",
    "grey":        "#999999",
}
OKABE_ITO_LIST = list(OKABE_ITO.values())

# 标准图幅（英寸）：单栏 / 1.5 栏 / 双栏，投稿时按期刊栏宽选
FIG_SIZES = {
    "single":   (3.5, 2.8),
    "onehalf":  (5.2, 3.6),
    "double":   (7.2, 4.6),
    "square":   (4.0, 4.0),
}


def find_cjk_font(candidates=None):
    """返回当前系统实际安装的第一个中文字体名；一个都没有时返回 None。

    注意：不能直接假定 'SimHei' 存在。不同系统（Windows / macOS / Linux）默认字体
    完全不同，先检测再回退，才能避免图上出现“方框豆腐块”。
    """
    candidates = candidates or CJK_FONT_CANDIDATES
    installed = {f.name for f in fm.fontManager.ttflist}
    for name in candidates:
        if name in installed:
            return name
    return None


def setup(style="ticks", context="paper", font_scale=1.0, palette=None,
          dpi=150, verbose=True):
    """全局绘图样式初始化。脚本开头调用一次即可。

    参数说明：
      - style      : "ticks" 白底带刻度（最接近 SCI 期刊风格），"white" 全白，"whitegrid" 带网格
      - context    : "paper" 投稿小字号（默认，基准 9.6 pt），"notebook" 屏幕阅读，
                     "talk" 答辩投影，按图幅大小与用途切换即可
      - font_scale : 字号整体缩放系数，1.0 为基准，图偏大时可调到 1.1~1.2
      - palette    : 全局离散色板名；None 用 seaborn 默认
      - dpi        : 屏幕预览与默认保存分辨率（最终导出仍由 save_figure 指定 600 DPI）
      - verbose    : 是否打印命中的中文字体与版本号，便于排查乱码问题

    返回值：dict，包含实际命中的中文字体名与关键库版本号，可写入日志留档。
    """
    font = find_cjk_font()

    sns.set_theme(context=context, style=style, font_scale=font_scale,
                  palette=palette or "deep")

    # 字体族：把实际命中的中文字体放最前，其余按候选顺序回退
    fallback = [f for f in CJK_FONT_CANDIDATES if f != font] if font else CJK_FONT_CANDIDATES
    plt.rcParams["font.sans-serif"] = ([font] if font else []) + fallback
    plt.rcParams["font.family"] = "sans-serif"

    # 负号：切换中文字体后必须关闭 Unicode 减号，否则负数变方框
    plt.rcParams["axes.unicode_minus"] = False

    # 矢量导出嵌入 TrueType 字体，保证 PDF 里的中文可编辑、不丢失
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42

    # 图幅与导出
    plt.rcParams["figure.dpi"] = dpi
    plt.rcParams["savefig.bbox"] = "tight"
    plt.rcParams["savefig.pad_inches"] = 0.02

    # 线宽与刻度：偏细的边框更接近期刊排版，避免“粗黑框”
    plt.rcParams["axes.linewidth"] = 0.8
    plt.rcParams["xtick.major.width"] = 0.8
    plt.rcParams["ytick.major.width"] = 0.8
    plt.rcParams["xtick.direction"] = "out"
    plt.rcParams["ytick.direction"] = "out"
    plt.rcParams["legend.frameon"] = False

    # 中文字体通常没有独立粗体字形，matplotlib 会反复提示“找不到 bold 字重”。
    # 这是正常的回退行为，不是错误，这里降低日志等级避免刷屏。
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

    info = {
        "cjk_font": font,
        "matplotlib": matplotlib.__version__,
        "seaborn": sns.__version__,
    }
    if verbose:
        if font is None:
            print("[警告] 未检测到任何中文字体，图中中文可能显示为方框，请安装黑体/思源黑体/Noto CJK。")
        else:
            print(f"[绘图样式] 中文字体命中: {font} | Matplotlib {info['matplotlib']} | Seaborn {info['seaborn']}")
    return info


def figsize(kind="single", scale=1.0):
    """按标准图幅取 figsize 元组。kind 取 FIG_SIZES 的键，scale 可整体缩放。"""
    w, h = FIG_SIZES[kind]
    return (w * scale, h * scale)


def save_figure(fig, filename, outdir=".", dpi=600, formats=("png",), close=True):
    """统一保存图片：自动创建输出目录、按指定格式与 DPI 导出。

    参数说明：
      - fig      : matplotlib 的 Figure 对象（不是 Axes）
      - filename : 文件名（可带 .png 后缀，也可只写主名）
      - outdir   : 输出目录，不存在会自动创建
      - dpi      : 分辨率，期刊位图建议 600
      - formats  : 导出格式元组，如 ("png",) 或 ("png", "pdf")；投稿建议同时给 pdf
      - close    : 保存后是否关闭 figure，批量出图时设为 True 可防内存累积

    返回值：实际生成的绝对路径列表。
    """
    out_dir = Path(outdir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = Path(filename).stem
    paths = []
    for fmt in formats:
        p = out_dir / f"{stem}.{fmt}"
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=0.02)
        paths.append(str(p.resolve()))
    if close:
        plt.close(fig)
    return paths


def sig_stars(p, alpha=0.05):
    """把 p 值转成显著性星号：*** p<0.001，** p<0.01，* p<alpha，ns 不显著。"""
    if p is None:
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < alpha:
        return "*"
    return "ns"


def format_p(p, digits=3):
    """把 p 值格式化为规范文本：p < 0.001 或 p = 0.032，避免出现 p = 0.000 这种错误写法。"""
    if p is None:
        return ""
    if p < 0.001:
        return "p < 0.001"
    return f"p = {p:.{digits}f}"


def add_p_bracket(ax, x1, x2, y, text=None, h=None, lw=1.0,
                  color="black", fontsize=None, tip=0.02):
    """在 ax 上 x1 与 x2 两个位置之间画显著性括号（含两端下垂短线）。

    参数说明：
      - x1, x2 : 两组在横轴上的数值位置（分类轴按 0,1,2… 传入）
      - y      : 括号横线的高度（数据坐标）
      - text   : 括号上方文字，如 "***" 或 "p = 0.012"；None 时用星号由调用方决定
      - h      : 括号两端下垂高度；None 时按纵轴范围的 3% 自动计算
      - tip    : 文字与横线的间距占纵轴范围的比例
    """
    lo, hi = ax.get_ylim()
    span = hi - lo
    h = span * 0.03 if h is None else h
    ax.plot([x1, x1, x2, x2], [y - h, y, y, y - h],
            lw=lw, color=color, clip_on=False)
    if text:
        ax.text((x1 + x2) / 2, y + span * tip, text,
                ha="center", va="bottom", color=color,
                fontsize=fontsize if fontsize is not None else plt.rcParams["font.size"])
    return ax


def panel_letter(ax, letter, dx=0, dy=6, fontsize=11, fontweight="bold", ha="left"):
    """给子图加 A / B / C 编号，默认放在坐标区左上角上方，不与刻度数字重叠。

    参数说明：
      - dx, dy : 相对坐标区左上角的偏移（单位：点），默认略微上移
      - ha     : 水平对齐方式，宽图可改 "right" 让编号落在坐标区外侧
    """
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction",
                xytext=(dx, dy), textcoords="offset points",
                fontsize=fontsize, fontweight=fontweight,
                va="bottom", ha=ha)


def despine(axes, top=True, right=True, left=False, bottom=False):
    """统一去边框。参数可以是单个 Axes、Axes 数组，或 seaborn 的 FacetGrid。"""
    if hasattr(axes, "axes") and not isinstance(axes, plt.Axes):
        ax_list = list(axes.axes.flat)
    elif isinstance(axes, (list, tuple)) or hasattr(axes, "flat"):
        ax_list = list(getattr(axes, "flat", axes))
    else:
        ax_list = [axes]
    for ax in ax_list:
        sns.despine(ax=ax, top=top, right=right, left=left, bottom=bottom)


def tidy_facets(grid, rotation=30, title_size=11, drop_xticklabels=False):
    """分面图统一整理：去边框、倾斜刻度、加粗分面标题。

    参数说明：
      - grid            : seaborn 的 FacetGrid / PairGrid 对象（catplot 的返回值）
      - rotation        : 横轴刻度文字倾斜角度，0 表示不倾斜
      - title_size      : 分面标题字号
      - drop_xticklabels: 是否删除横轴刻度文字（仅当你已在外层另加轴标题时使用）
    """
    for ax in grid.axes.flat:
        sns.despine(ax=ax, top=True, right=True)
        for label in ax.get_xticklabels():
            label.set_rotation(rotation)
            if rotation:
                label.set_ha("right")
                label.set_rotation_mode("anchor")
            if drop_xticklabels:
                label.set_visible(False)
    grid.set_titles("{col_name}", fontweight="bold", size=title_size)
    return grid


if __name__ == "__main__":
    # 自检演示：确认样式模块本身可正常运行（含中文、负号、显著性括号）
    import tempfile
    import numpy as np

    info = setup()
    rng = np.random.default_rng(42)
    demo = {"对照": rng.normal(10, 1.5, 20), "处理": rng.normal(13, 1.5, 20)}

    fig, ax = plt.subplots(figsize=figsize("single"))
    data = [demo["对照"], demo["处理"]]
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False)
    for patch, c in zip(bp["boxes"], [OKABE_ITO["blue"], OKABE_ITO["vermillion"]]):
        patch.set_facecolor(c)
        patch.set_alpha(0.75)
    for i, arr in enumerate(data, start=1):
        ax.scatter(np.full(len(arr), i) + rng.uniform(-0.08, 0.08, len(arr)), arr,
                   s=16, color="black", alpha=0.7, zorder=3)
    ax.set_xticks([1, 2], ["对照 (Control)", "处理 (Treatment)"])
    ax.set_ylabel("酶活 (U/mL)")
    ax.set_ylim(6, 18)
    add_p_bracket(ax, 1, 2, 16.5, "**")
    panel_letter(ax, "A")
    despine(ax)

    out_dir = tempfile.mkdtemp(prefix="sci_style_demo_")
    paths = save_figure(fig, "style_demo", outdir=out_dir, formats=("png", "pdf"))
    print("\n[自检通过] 演示图已生成：")
    for p in paths:
        print("  ", p)
    print(f"\n命中字体: {info['cjk_font']}（若显示为方框，请安装 SimHei / 思源黑体 / Noto CJK）")
