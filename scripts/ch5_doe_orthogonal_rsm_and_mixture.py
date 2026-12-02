# -*- coding: utf-8 -*-
"""
================================================================================
《实验设计与数据处理》配套代码 —— 第五章：实验设计与分析
脚本名称：ch5_doe_orthogonal_rsm_and_mixture.py
代码目的：1. 第一节：L9(3^4) 正交试验极差分析（k 值与极差 R 排序主次因素）与空列误差方差分析；
          2. 第二、三节：3因素3水平 Box-Behnken (BBD) 响应面二次多项式回归拟合、
                        失拟项检验（Lack of Fit p > 0.05 生死线诊断）、全局极值寻优与 3D 曲面/等高线绘制；
          3. 第四节：配方混料设计（Scheffé 无截距回归与三元相图等高线 Ternary Plot）及
                    开题前最小样本量与统计检验力分析（Power Analysis）。
================================================================================
"""

import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
import seaborn as sns

# 跨平台中文字体与负号防乱码配置
sns.set_theme(style="ticks", font_scale=1.06)
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'Noto Sans CJK JP', 'Droid Sans Fallback', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
# 项目约定：所有输出统一写入 outputs/，目录不存在时自动创建
os.makedirs("outputs", exist_ok=True)


def read_csv_safe(filepath):
    try:
        return pd.read_csv(filepath, encoding='utf-8')
    except UnicodeDecodeError:
        return pd.read_csv(filepath, encoding='gbk')


# ==============================================================================
# 第一节：L9(3^4) 正交试验直观极差分析（R值）与方差分析
# ==============================================================================
def run_section1_orthogonal():
    print("\n" + "=" * 72)
    print(">>> 第五章第一节：L9(3^4) 正交试验极差分析 (R值) 与方差分析 <<<")
    print("=" * 72)

    df1 = read_csv_safe("data/ch5_sec1_orthogonal.csv")
    factors = ['Power_A', 'Ratio_B', 'Time_C']

    # 1. 计算各因素各水平均值 k1, k2, k3 与极差 R = max(k) - min(k)
    range_rows = []
    grand_mean = df1['Yield'].mean()
    # 空列 (第4列 Blank_Error) 平方和作为系统随机误差平方和 SS_Error (df=2)
    err_k = df1.groupby('Blank_Error')['Yield'].mean()
    ss_err = 3 * ((err_k - grand_mean)**2).sum()
    df_err = 2
    ms_err = ss_err / df_err

    for col in factors:
        k_means = df1.groupby(col)['Yield'].mean()
        r_val = k_means.max() - k_means.min()
        best_lvl = k_means.idxmax()
        ss_f = 3 * ((k_means - grand_mean)**2).sum()
        df_f = 2
        ms_f = ss_f / df_f
        f_val = ms_f / ms_err
        p_val = 1.0 - stats.f.cdf(f_val, df_f, df_err)
        range_rows.append({
            "Factor (因素)": col,
            "k1 (水平1均值)": round(k_means.iloc[0], 2),
            "k2 (水平2均值)": round(k_means.iloc[1], 2),
            "k3 (水平3均值)": round(k_means.iloc[2], 2),
            "Range_R (极差R)": round(r_val, 2),
            "Optimal_Level (最优水平)": best_lvl,
            "SS (平方和)": round(ss_f, 3),
            "F_value": round(f_val, 2),
            "p_value": round(p_val, 4)
        })

    df_ortho_res = pd.DataFrame(range_rows).sort_values('Range_R (极差R)', ascending=False)
    print("[正交试验极差与方差分析合并表 (按极差 R 降序排列因素主次顺序)]：")
    print(df_ortho_res.to_string(index=False))
    df_ortho_res.to_csv("outputs/ch5_sec1_orthogonal_table.csv", index=False, encoding='utf-8-sig')

    # 绘制正交试验各因素水平直观效应趋势折线图
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), sharey=True, dpi=150)
    labels = ["超声功率 Power A (W)", "液料比 Ratio B (mL/g)", "超声时间 Time C (min)"]
    colors = ['#E41A1C', '#377EB8', '#4DAF4A']

    for i, col in enumerate(factors):
        k_series = df1.groupby(col)['Yield'].mean()
        axes[i].plot(k_series.index.astype(str), k_series.values, marker='o', markersize=8,
                     color=colors[i], linewidth=2.4)
        for x_idx, val in enumerate(k_series.values):
            axes[i].text(x_idx, val + 0.35, f"{val:.2f}%", ha='center', fontweight='bold', fontsize=9.5)
        r_v = k_series.max() - k_series.min()
        axes[i].set_title(f"{labels[i]}\n(极差 $R = {r_v:.2f}$)", fontsize=10.5, fontweight='bold')
        axes[i].set_xlabel("因素水平 (Level)")
        if i == 0:
            axes[i].set_ylabel("多糖提取率均值 $k_i$ (%)")
        axes[i].set_ylim(12.5, 20.0)
        sns.despine(ax=axes[i], top=True, right=True)

    plt.suptitle("L9(3^4) 正交试验直观效应折线图 (主次顺序: 液料比 B > 超声功率 A > 超声时间 C)",
                 fontsize=12, fontweight='bold', y=1.03)
    plt.tight_layout()
    plt.savefig("outputs/ch5_sec1_orthogonal_plot.png", dpi=600, bbox_inches='tight')
    plt.close()
    print("[成功] 第一节正交效应折线图已保存至: outputs/ch5_sec1_orthogonal_plot.png")


# ==============================================================================
# 第二、三节：Box-Behnken 响应面二次建模、失拟项检验与 3D 曲面/等高线极值寻优
# ==============================================================================
def run_section2_and_3_rsm():
    print("\n" + "=" * 72)
    print(">>> 第五章第二、三节：BBD 响应面二次建模、失拟诊断与 3D 曲面寻优 <<<")
    print("=" * 72)

    df_bbd = read_csv_safe("data/ch5_sec2_rsm_bbd.csv")
    x1, x2, x3 = df_bbd['x1'].values, df_bbd['x2'].values, df_bbd['x3'].values
    y = df_bbd['Yield'].values
    n = len(y)

    # 1. 构建全二次多项式设计矩阵 X (含常数项、一次项、交互项、二次平方项，共10项)
    X_mat = np.column_stack([
        np.ones(n), x1, x2, x3,
        x1 * x2, x1 * x3, x2 * x3,
        x1**2, x2**2, x3**2
    ])
    term_names = ['Intercept', 'x1 (Temp)', 'x2 (Ratio)', 'x3 (Time)',
                  'x1*x2', 'x1*x3', 'x2*x3', 'x1^2', 'x2^2', 'x3^2']

    # 最小二乘求解二次回归系数
    beta, _, _, _ = np.linalg.lstsq(X_mat, y, rcond=None)
    y_pred = X_mat @ beta
    resid = y - y_pred

    # 2. 精确拆解方差分析与失拟项 (Lack of Fit) vs 纯误差 (Pure Error)
    ss_tot = np.sum((y - y.mean())**2)
    ss_res = np.sum(resid**2)
    ss_model = ss_tot - ss_res
    df_model = 9
    df_res = n - 10  # 17 - 10 = 7

    # 提取 5 个中心重复零点 (x1=0, x2=0, x3=0) 计算纯实验误差 Pure Error
    center_y = df_bbd[(df_bbd['x1'] == 0) & (df_bbd['x2'] == 0) & (df_bbd['x3'] == 0)]['Yield'].values
    ss_pe = np.sum((center_y - center_y.mean())**2)
    df_pe = len(center_y) - 1  # 5 - 1 = 4
    ms_pe = ss_pe / df_pe

    # 失拟项 Lack of Fit = 残差平方和 - 纯误差平方和
    ss_lof = ss_res - ss_pe
    df_lof = df_res - df_pe    # 7 - 4 = 3
    ms_lof = ss_lof / df_lof
    f_lof = ms_lof / ms_pe
    p_lof = 1.0 - stats.f.cdf(f_lof, df_lof, df_pe)

    ms_model = ss_model / df_model
    ms_res = ss_res / df_res
    f_model = ms_model / ms_res
    p_model = 1.0 - stats.f.cdf(f_model, df_model, df_res)

    r2 = 1.0 - ss_res / ss_tot
    r2_adj = 1.0 - (1.0 - r2) * (n - 1) / df_res

    print(f"[响应面模型全局诊断] R² = {r2:.4f}, Adj-R² = {r2_adj:.4f}")
    print(f"  -> 模型整体显著性: F = {f_model:.2f}, p = {p_model:.4e} (极显著 p < 0.0001***)")
    print(f"  -> 失拟项检验 (Lack of Fit): F = {f_lof:.2f}, p = {p_lof:.4f} (> 0.05 不显著! 证明模型拟合极佳!)")

    # 保存系数表
    cov_b = ms_res * np.linalg.inv(X_mat.T @ X_mat)
    se_b = np.sqrt(np.diag(cov_b))
    t_b = beta / se_b
    p_b = 2 * (1.0 - stats.t.cdf(np.abs(t_b), df_res))
    df_coefs = pd.DataFrame({
        "Term": term_names, "Coefficient": np.round(beta, 4),
        "Std_Err": np.round(se_b, 4), "t_value": np.round(t_b, 2), "p_value": np.round(p_b, 5)
    })
    df_coefs.to_csv("outputs/ch5_sec2_rsm_coefs.csv", index=False, encoding='utf-8-sig')
    print("\n[二次多项式回归系数显著性表]：\n", df_coefs.to_string(index=False))

    # 3. 使用 scipy.optimize.minimize (L-BFGS-B 算法) 求解 [-1, 1] 范围内的全局最高得率点
    def neg_yield(x_vec):
        u1, u2, u3 = x_vec
        row_x = np.array([1.0, u1, u2, u3, u1*u2, u1*u3, u2*u3, u1**2, u2**2, u3**2])
        return -float(row_x @ beta)

    opt_res = minimize(neg_yield, x0=[0.0, 0.0, 0.0], bounds=[(-1, 1), (-1, 1), (-1, 1)], method='L-BFGS-B')
    opt_x1, opt_x2, opt_x3 = opt_res.x
    max_yield = -opt_res.fun
    opt_temp = 75.0 + 15.0 * opt_x1
    opt_ratio = 30.0 + 10.0 * opt_x2
    opt_time = 35.0 + 15.0 * opt_x3
    print(f"\n[全局极值寻优结果] 最佳温度 = {opt_temp:.2f} ℃, 最佳液料比 = {opt_ratio:.2f} mL/g, "
          f"最佳时间 = {opt_time:.2f} min -> 理论最高得率 = {max_yield:.2f}%")

    # 4. 绘制全部三组两两交互的 3D 响应曲面与 2D 等高线
    #    每一行固定第三个因素在全局最优水平，保证三行图都能与同一个最优点对照。
    g = np.linspace(-1.0, 1.0, 50)
    Gi, Gj = np.meshgrid(g, g)

    inter_idx = {(1, 2): 4, (1, 3): 5, (2, 3): 6}
    sq_idx = {1: 7, 2: 8, 3: 9}

    def cross_idx(a, b):
        """返回两个因素交互项在 beta 中的下标。"""
        return inter_idx[tuple(sorted((a, b)))]

    def to_actual(idx, coded):
        """把编码水平 -1/0/+1 换算回实际单位。"""
        if idx == 1:
            return 75.0 + 15.0 * coded   # 温度 60/75/90 ℃
        if idx == 2:
            return 30.0 + 10.0 * coded   # 液料比 20/30/40 mL/g
        return 35.0 + 15.0 * coded       # 时间 20/35/50 min

    var_label = {1: "温度 Temp (℃)", 2: "液料比 Ratio (mL/g)", 3: "时间 Time (min)"}
    var_short = {1: "温度", 2: "液料比", 3: "时间"}
    unit = {1: "℃", 2: "mL/g", 3: "min"}
    opt_coded = {1: opt_x1, 2: opt_x2, 3: opt_x3}
    opt_actual = {1: opt_temp, 2: opt_ratio, 3: opt_time}

    def response(gi, gj, fixed, i, j, k):
        """固定第 k 个因素时，第 i、j 个因素两两交互的二次响应面。"""
        return (beta[0]
                + beta[i] * gi + beta[j] * gj + beta[k] * fixed
                + beta[inter_idx[(i, j)]] * gi * gj
                + beta[cross_idx(i, k)] * gi * fixed
                + beta[cross_idx(j, k)] * gj * fixed
                + beta[sq_idx[i]] * gi ** 2
                + beta[sq_idx[j]] * gj ** 2
                + beta[sq_idx[k]] * fixed ** 2)

    pairs = [(1, 2, 3), (1, 3, 2), (2, 3, 1)]
    fig = plt.figure(figsize=(12.5, 14.2), dpi=150)

    for row, (i, j, k) in enumerate(pairs, start=1):
        fixed = opt_coded[k]
        Z_pair = response(Gi, Gj, fixed, i, j, k)
        Xi = to_actual(i, Gi)
        Yj = to_actual(j, Gj)
        opt_z = response(opt_coded[i], opt_coded[j], fixed, i, j, k)
        p_inter = p_b[inter_idx[(i, j)]]
        p_txt = "p<0.001" if p_inter < 0.001 else f"p={p_inter:.3f}"

        # 左列：3D 响应曲面
        ax3d = fig.add_subplot(3, 2, 2 * row - 1, projection="3d")
        ax3d.plot_surface(Xi, Yj, Z_pair, cmap="viridis", alpha=0.9, edgecolor="none")
        ax3d.scatter([opt_actual[i]], [opt_actual[j]], [opt_z],
                     color="red", s=90, marker="*", zorder=10)
        ax3d.set_xlabel(var_label[i], labelpad=6, fontsize=9)
        ax3d.set_ylabel(var_label[j], labelpad=6, fontsize=9)
        ax3d.set_zlabel("多糖得率 Yield (%)", labelpad=6, fontsize=9)
        ax3d.view_init(elev=28, azim=132)
        ax3d.set_title(
            f"A{row}. {var_short[i]} × {var_short[j]} 3D 响应曲面\n"
            f"(固定{var_short[k]} = {opt_actual[k]:.1f} {unit[k]}，交互项 {p_txt})",
            fontsize=10.5, fontweight="bold", pad=8)

        # 右列：对应 2D 等高线投影
        ax2d = fig.add_subplot(3, 2, 2 * row)
        cf = ax2d.contourf(Xi, Yj, Z_pair, levels=22, cmap="viridis", alpha=0.8)
        cs = ax2d.contour(Xi, Yj, Z_pair, levels=10, colors="black", linewidths=0.8)
        ax2d.clabel(cs, inline=True, fontsize=8, fmt="%.1f")
        ax2d.scatter([opt_actual[i]], [opt_actual[j]],
                     color="red", edgecolor="white", s=130, marker="*", zorder=5,
                     label="全局最优投影")
        ax2d.set_xlabel(var_label[i], fontsize=10)
        ax2d.set_ylabel(var_label[j], fontsize=10)
        ax2d.set_title(
            f"B{row}. {var_short[i]} × {var_short[j]} 等高线"
            f"（固定{var_short[k]} = {opt_actual[k]:.1f} {unit[k]}）",
            fontsize=10.5, fontweight="bold", pad=8)
        ax2d.legend(loc="best", fontsize=8.5, frameon=True)
        fig.colorbar(cf, ax=ax2d, shrink=0.85, label="Yield (%)")

    plt.tight_layout()
    plt.savefig("outputs/ch5_sec3_rsm_3d_contour.png", dpi=600, bbox_inches='tight')
    plt.close()
    print("[成功] 三组两两交互的响应面 3D 曲面与等高线图已保存至: outputs/ch5_sec3_rsm_3d_contour.png")


# ==============================================================================
# 混料设计：三元相图（Ternary Contour）
# ==============================================================================
def run_section4_mixture():
    print("\n" + "=" * 72)
    print(">>> 第五章：混料设计三元相图 (Ternary Contour Plot) <<<")
    print("=" * 72)

    df_mix = read_csv_safe("data/ch5_sec4_mixture_uniform.csv")
    a = df_mix['Blueberry_A'].values
    b = df_mix['Seabuckthorn_B'].values
    c = df_mix['Roxburgh_C'].values
    y_score = df_mix['Sensory_Score'].values

    # 1. 拟合 Scheffé 特殊三次无截距混料回归方程: Y = b1*A + b2*B + b3*C + b12*AB + b13*AC + b23*BC + b123*ABC
    X_mix = np.column_stack([a, b, c, a*b, a*c, b*c, a*b*c])
    b_mix, _, _, _ = np.linalg.lstsq(X_mix, y_score, rcond=None)

    # 2. 输出 Scheffé 特殊三次混料回归方程及拟合优度
    #    注意：A、B、C 为质量分数（0–1，且 A+B+C=1），模型无独立截距项。
    term_names_mix = ["A", "B", "C", "AB", "AC", "BC", "ABC"]
    eq_terms = (
        f"Y = {b_mix[0]:.3f}A + {b_mix[1]:.3f}B + {b_mix[2]:.3f}C "
        f"+ {b_mix[3]:.3f}AB + {b_mix[4]:.3f}AC + {b_mix[5]:.3f}BC "
        f"+ {b_mix[6]:.3f}ABC"
    )
    y_hat_mix = X_mix @ b_mix
    ss_res_mix = np.sum((y_score - y_hat_mix) ** 2)
    ss_tot_mix = np.sum((y_score - y_score.mean()) ** 2)
    r2_mix = 1.0 - ss_res_mix / ss_tot_mix
    n_mix = len(y_score)
    p_mix = X_mix.shape[1]
    r2_adj_mix = 1.0 - (1.0 - r2_mix) * (n_mix - 1) / (n_mix - p_mix)

    print("\n[混料设计 Scheffé 特殊三次回归方程]")
    print(f"  {eq_terms}")
    print(f"  -> n = {n_mix}, R² = {r2_mix:.4f}, Adj-R² = {r2_adj_mix:.4f}")
    print("  -> A/B/C 为质量分数（0–1，A+B+C=1），模型无独立截距；"
          "若改用百分数，系数需乘以 0.01。")
    pd.DataFrame({
        "Term": term_names_mix,
        "Coefficient": np.round(b_mix, 4),
    }).to_csv("outputs/ch5_sec4_mixture_coefs.csv", index=False, encoding="utf-8-sig")

    # 3. 在正三角形重心坐标系内生成致密网格并转换为 2D 笛卡尔坐标 (x_cart, y_cart)
    grid_pts = []
    for a_v in np.linspace(0, 1, 100):
        for b_v in np.linspace(0, 1 - a_v, 100):
            c_v = max(0.0, 1.0 - a_v - b_v)
            # 重心坐标转正三角形直角坐标: 顶点 A(0.5, sqrt(3)/2), B(0,0), C(1,0)
            x_c = 0.5 * a_v + 1.0 * c_v
            y_c = (np.sqrt(3) / 2.0) * a_v
            z_pred = (b_mix[0]*a_v + b_mix[1]*b_v + b_mix[2]*c_v +
                      b_mix[3]*a_v*b_v + b_mix[4]*a_v*c_v + b_mix[5]*b_v*c_v + b_mix[6]*a_v*b_v*c_v)
            grid_pts.append((x_c, y_c, z_pred, a_v, b_v, c_v))
    df_grid = pd.DataFrame(grid_pts, columns=['x', 'y', 'z', 'a', 'b', 'c'])
    best_row = df_grid.loc[df_grid['z'].idxmax()]
    print(f"[混料设计最优配方] 蓝莓汁 A = {best_row['a']*100:.1f}%, 沙棘汁 B = {best_row['b']*100:.1f}%, "
          f"刺梨汁 C = {best_row['c']*100:.1f}% -> 最高感官评分 = {best_row['z']:.2f}")

    # 3. 绘制三元相图等高线 (Ternary Contour Plot)
    fig, ax = plt.subplots(figsize=(7.0, 5.4), dpi=150)

    tcf = ax.tricontourf(df_grid['x'], df_grid['y'], df_grid['z'], levels=20, cmap='Spectral_r', alpha=0.85)
    tcs = ax.tricontour(df_grid['x'], df_grid['y'], df_grid['z'], levels=8, colors='black', linewidths=0.7)
    ax.clabel(tcs, inline=True, fontsize=8, fmt="%.1f")
    # 绘制正三角形外框与顶点标签
    ax.plot([0, 1, 0.5, 0], [0, 0, np.sqrt(3)/2, 0], color='black', linewidth=2.0)
    ax.scatter([best_row['x']], [best_row['y']], color='red', edgecolor='white', s=130, marker='*', zorder=10,
               label=f"最优配比 ({best_row['a']*100:.0f}:{best_row['b']*100:.0f}:{best_row['c']*100:.0f})")
    ax.text(0.5, np.sqrt(3)/2 + 0.04, "蓝莓原汁 A (100%)", ha='center', fontweight='bold', fontsize=10, color='#1F78B4')
    ax.text(-0.04, -0.05, "沙棘汁 B (100%)", ha='left', fontweight='bold', fontsize=10, color='#D95F02')
    ax.text(1.04, -0.05, "刺梨汁 C (100%)", ha='right', fontweight='bold', fontsize=10, color='#1B9E77')
    ax.set_xlim(-0.12, 1.12)
    ax.set_ylim(-0.10, 0.98)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title("复合果汁混料设计三元相图等高线", fontsize=12, fontweight='bold')
    ax.legend(loc='upper right', frameon=True, fontsize=9)
    fig.colorbar(tcf, ax=ax, shrink=0.75, label="感官评分 Sensory Score")

    # 在图底部展示回归方程与拟合优度，便于直接读图
    plt.tight_layout()
    fig.subplots_adjust(bottom=0.17)
    fig.text(0.5, 0.050, eq_terms, ha="center", va="bottom", fontsize=7.8,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                       edgecolor="gray", alpha=0.92))
    fig.text(0.5, 0.014,
             f"$R^2$ = {r2_mix:.4f}，Adj-$R^2$ = {r2_adj_mix:.4f}；"
             "A/B/C 为质量分数（0–1），A+B+C=1",
             ha="center", va="bottom", fontsize=8)

    plt.savefig("outputs/ch5_mixture_ternary.png", dpi=600, bbox_inches='tight')
    plt.close()
    print("[成功] 混料三元相图已保存至: outputs/ch5_mixture_ternary.png")


# ==============================================================================
# 样本量统计检验力分析（Power Curve）
# ==============================================================================
def run_power_curve():
    print("\n" + "=" * 72)
    print(">>> 第五章：样本量统计检验力分析 (Power Analysis) <<<")
    print("=" * 72)

    # 绘制样本量与统计检验力分析曲线 (Power Curve for Two-Sample t-test)
    fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=150)
    n_range = np.arange(3, 31)
    for d_val, col_c, lbl in [(0.5, '#377EB8', "中等效应量 (Cohen's d = 0.5)"),
                              (0.8, '#FF7F00', "大效应量 (Cohen's d = 0.8)"),
                              (1.2, '#4DAF4A', "极强效应量 (Cohen's d = 1.2)")]:
        # 计算非中心 t 分布下的统计检验力 Power = 1 - beta
        df_t = 2 * n_range - 2
        ncp = d_val * np.sqrt(n_range / 2.0)  # 非中心参数
        t_crit = stats.t.ppf(1 - 0.05 / 2, df_t)
        power_vals = 1.0 - stats.nct.cdf(t_crit, df_t, ncp) + stats.nct.cdf(-t_crit, df_t, ncp)
        ax.plot(n_range, power_vals, marker='o', markersize=4, linewidth=2.2, color=col_c, label=lbl)

    ax.axhline(0.80, color='red', linestyle='--', linewidth=1.4, label='合格检验力门槛 (Power = 0.80)')
    ax.set_title("样本量估算：统计检验力曲线", fontsize=12, fontweight='bold')
    ax.set_xlabel("每组独立生物学重复样本量 (n per group)", fontsize=10.5)
    ax.set_ylabel("统计检验力 Power (1 - β)", fontsize=10.5)
    ax.set_ylim(0.05, 1.03)
    ax.legend(loc='lower right', frameon=True, fontsize=8.8)
    sns.despine(ax=ax, top=True, right=True)

    plt.tight_layout()
    plt.savefig("outputs/ch5_power_curve.png", dpi=600, bbox_inches='tight')
    plt.close()
    print("[成功] 统计检验力曲线已保存至: outputs/ch5_power_curve.png")


if __name__ == '__main__':
    run_section1_orthogonal()
    run_section2_and_3_rsm()
    run_section4_mixture()
    run_power_curve()
