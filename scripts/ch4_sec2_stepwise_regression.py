# -*- coding: utf-8 -*-
"""
================================================================================
《实验设计与数据处理》配套代码 —— 第四章第二节补充：逐步回归
脚本名称：ch4_sec2_stepwise_regression.py
参考脚本：ch4_correlation_regression_and_kinetics.py

相对参考脚本的改进：
  1. 用“双向逐步回归”替代手工删除 Catechin_Deriv，选变量过程自动化、可复现；
  2. 每一步都记录加入/剔除的变量、该变量 p 值、AIC、BIC、调整 R² 与 RMSE，
     完整呈现选择路径，而不是只给最终模型；
  3. 最终模型补齐回归四项前提审计：残差正态、同方差、独立性、线性，
     并报告 VIF、Cook's D、杠杆值与 LOOCV 误差；
  4. 与全变量模型做对比，说明逐步回归到底改善了哪里。

选择准则说明：
  - 进入阈值 α_enter = 0.05，剔除阈值 α_remove = 0.10（经典 p 值双向逐步法）；
  - p 值准则只用于筛选变量，最终结论同时参考调整 R²、AIC/BIC 与 LOOCV，
    避免“只看 p 值选模型”。逐步回归得到的 p 值偏乐观，属探索性结果。
================================================================================
"""

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import OLSInfluence, variance_inflation_factor
from statsmodels.stats.stattools import durbin_watson

# ============================== 参数集中配置 ==============================
DATA_PATH = Path("data/ch4_sec2_regression_vif.csv")
OUT_DIR = Path("outputs")
Y_COL = "DPPH_Rate"
X_COLS = ["Total_Phenols", "Flavonoids", "Catechin_Deriv",
          "Polysaccharides", "Reducing_Sugar"]
ALPHA_ENTER = 0.05   # 前向进入阈值
ALPHA_REMOVE = 0.10  # 后向剔除阈值
ALPHA = 0.05         # 显著性水平（前提审计与结论判断）

OUT_DIR.mkdir(parents=True, exist_ok=True)


def read_csv_safe(filepath):
    """先 UTF-8，失败再回退 GBK，避免中文 CSV 读入报错。"""
    try:
        return pd.read_csv(filepath, encoding="utf-8")
    except UnicodeDecodeError:
        return pd.read_csv(filepath, encoding="gbk")


def fit_ols(df, x_cols):
    """拟合 OLS；空变量集时只保留截距（零模型）。"""
    X = sm.add_constant(df[x_cols], has_constant="add")
    return sm.OLS(df[Y_COL], X).fit()


def model_metrics(model):
    """提取每一步用于比较的模型指标。"""
    resid = np.asarray(model.resid)
    return {
        "AIC": model.aic,
        "BIC": model.bic,
        "R2": model.rsquared,
        "Adj_R2": model.rsquared_adj,
        "RMSE": float(np.sqrt(np.mean(resid ** 2))),
    }


def stepwise_selection(df):
    """
    双向逐步回归（p 值准则）。
    每一步先尝试前向加入 p 值最小的变量，若没有变量满足 α_enter，
    再尝试后向剔除 p 值最大的变量；直到既不能加也不能删为止。
    """
    selected = []
    records = []
    zero = fit_ols(df, selected)
    records.append({"Step": 0, "Action": "起始", "Variable": "(仅截距)",
                    "p_value": np.nan, "Model": "空模型", **model_metrics(zero)})

    step = 0
    while True:
        # ---------- 前向：在未入选变量中找 p 值最小者 ----------
        candidates = []
        for col in X_COLS:
            if col in selected:
                continue
            m = fit_ols(df, selected + [col])
            candidates.append((float(m.pvalues[col]), col, m))
        if candidates:
            p_best, col_best, m_best = min(candidates, key=lambda item: item[0])
            if p_best < ALPHA_ENTER:
                selected.append(col_best)
                step += 1
                records.append({
                    "Step": step, "Action": "加入", "Variable": col_best,
                    "p_value": p_best, "Model": " + ".join(selected),
                    **model_metrics(m_best),
                })
                continue

        # ---------- 后向：在当前模型中找 p 值最大者 ----------
        if selected:
            m_current = fit_ols(df, selected)
            worst = max(selected, key=lambda c: float(m_current.pvalues[c]))
            p_worst = float(m_current.pvalues[worst])
            if p_worst > ALPHA_REMOVE:
                selected.remove(worst)
                step += 1
                m_after = fit_ols(df, selected)
                records.append({
                    "Step": step, "Action": "剔除", "Variable": worst,
                    "p_value": p_worst,
                    "Model": " + ".join(selected) if selected else "(仅截距)",
                    **model_metrics(m_after),
                })
                continue

        break

    return selected, pd.DataFrame(records)


def vif_table(model):
    """VIF 只对自变量计算，截距项跳过。"""
    exog = np.asarray(model.model.exog)
    names = list(model.model.exog_names)
    rows = []
    for i, name in enumerate(names):
        if name == "const":
            continue
        rows.append({"Term": name,
                     "VIF": float(variance_inflation_factor(exog, i))})
    return pd.DataFrame(rows)


def loocv_rmse(model):
    """留一交叉验证 RMSE，用帽子矩阵精确计算（PRESS）。"""
    resid = np.asarray(model.resid)
    leverage = np.asarray(OLSInfluence(model).hat_matrix_diag)
    press = (resid / (1.0 - leverage)) ** 2
    return float(np.sqrt(np.mean(press)))


def run():
    df = read_csv_safe(DATA_PATH)
    n = len(df)

    print("=" * 78)
    print("第四章第二节补充：DPPH 清除率多元线性回归的逐步回归（双向，p 值准则）")
    print("=" * 78)
    print(f"数据：{DATA_PATH}，n = {n}，因变量 = {Y_COL}，候选自变量 = {len(X_COLS)} 个")
    print(f"进入阈值 α_enter = {ALPHA_ENTER}，剔除阈值 α_remove = {ALPHA_REMOVE}")

    # ---------------- 逐步回归路径 ----------------
    selected, history = stepwise_selection(df)
    print("\n[逐步回归路径]")
    show = history.copy()
    show["p_value"] = show["p_value"].map(
        lambda v: "<0.001" if pd.notna(v) and v < 0.001 else ("-" if pd.isna(v) else f"{v:.3f}"))
    for c in ["AIC", "BIC", "R2", "Adj_R2", "RMSE"]:
        show[c] = show[c].map(lambda v: f"{v:.3f}")
    print(show[["Step", "Action", "Variable", "p_value", "AIC", "BIC",
                "Adj_R2", "RMSE", "Model"]].to_string(index=False))

    # ---------------- 最终模型 ----------------
    final = fit_ols(df, selected)
    full = fit_ols(df, X_COLS)

    print("\n[最终模型系数]")
    conf = final.conf_int()
    coef_rows = []
    for term in final.params.index:
        if term == "const":
            continue
        beta = final.params[term]
        sd_x = df[term].std(ddof=1)
        sd_y = df[Y_COL].std(ddof=1)
        coef_rows.append({
            "Term": term,
            "β": beta,
            "SE": final.bse[term],
            "t": final.tvalues[term],
            "p": final.pvalues[term],
            "95% CI 下限": conf.loc[term, 0],
            "95% CI 上限": conf.loc[term, 1],
            "标准化 β": beta * sd_x / sd_y,
        })
    coef_df = pd.DataFrame(coef_rows)
    coef_show = coef_df.copy()
    coef_show["p"] = coef_show["p"].map(
        lambda v: "<0.001" if v < 0.001 else f"{v:.3f}")
    for c in ["β", "SE", "t", "95% CI 下限", "95% CI 上限", "标准化 β"]:
        coef_show[c] = coef_show[c].map(lambda v: f"{v:.3f}")
    print(coef_show.to_string(index=False))
    print(f"截距 = {final.params['const']:.3f}，"
          f"R² = {final.rsquared:.3f}，Adj-R² = {final.rsquared_adj:.3f}，"
          f"F({int(final.df_model)}, {int(final.df_resid)}) = {final.fvalue:.3f}，"
          f"p = {final.f_pvalue:.3e}")

    # ---------------- 前提审计 ----------------
    shap = stats.shapiro(final.resid)
    bp = het_breuschpagan(final.resid, final.model.exog)
    dw = durbin_watson(final.resid)
    vif_df = vif_table(final)
    infl = OLSInfluence(final)
    cooks = np.asarray(infl.cooks_distance[0])
    lev = np.asarray(infl.hat_matrix_diag)
    lev_threshold = 2.0 * (final.df_model + 1) / n
    epv = n / max(1, len(selected))

    print("\n[前提审计与模型诊断]")
    print(f"残差 Shapiro-Wilk：W = {shap.statistic:.3f}，p = {shap.pvalue:.3f}")
    print(f"Breusch-Pagan 同方差：LM = {bp[0]:.3f}，p = {bp[1]:.3f}")
    print(f"Durbin-Watson：{dw:.3f}（数据无时间顺序，仅作参考）")
    print(f"最大 Cook's D = {cooks.max():.3f}（经验阈值 1.0）；"
          f"最大杠杆值 = {lev.max():.3f}（阈值 2p/n = {lev_threshold:.3f}）")
    print(f"每变量样本量 EPV = {epv:.1f}（建议 ≥ 10–15）")
    print("[最终模型 VIF]")
    print(vif_df.round(3).to_string(index=False))

    # ---------------- 与全模型对比 ----------------
    print("\n[全变量模型 vs 逐步回归模型]")
    compare = pd.DataFrame([
        {"Model": "全变量（5 个）", "变量数": len(X_COLS),
         "Adj_R2": full.rsquared_adj, "AIC": full.aic, "BIC": full.bic,
         "LOOCV_RMSE": loocv_rmse(full)},
        {"Model": "逐步回归（%d 个）" % len(selected), "变量数": len(selected),
         "Adj_R2": final.rsquared_adj, "AIC": final.aic, "BIC": final.bic,
         "LOOCV_RMSE": loocv_rmse(final)},
    ])
    print(compare.round(3).to_string(index=False))

    # ---------------- 输出文件 ----------------
    history.to_csv(OUT_DIR / "ch4_sec2_stepwise_history.csv",
                   index=False, encoding="utf-8-sig")
    coef_df.to_csv(OUT_DIR / "ch4_sec2_stepwise_final_table.csv",
                   index=False, encoding="utf-8-sig")
    diag_rows = [
        {"Indicator": "n", "Value": n},
        {"Indicator": "Shapiro_W", "Value": shap.statistic},
        {"Indicator": "Shapiro_p", "Value": shap.pvalue},
        {"Indicator": "BreuschPagan_LM", "Value": bp[0]},
        {"Indicator": "BreuschPagan_p", "Value": bp[1]},
        {"Indicator": "Durbin_Watson", "Value": dw},
        {"Indicator": "Max_Cooks_D", "Value": cooks.max()},
        {"Indicator": "Max_Leverage", "Value": lev.max()},
        {"Indicator": "EPV", "Value": epv},
        {"Indicator": "LOOCV_RMSE_final", "Value": loocv_rmse(final)},
        {"Indicator": "LOOCV_RMSE_full", "Value": loocv_rmse(full)},
    ]
    pd.DataFrame(diag_rows).to_csv(
        OUT_DIR / "ch4_sec2_stepwise_diagnostics.csv",
        index=False, encoding="utf-8-sig")

    print("\n[已保存]")
    print("  outputs/ch4_sec2_stepwise_history.csv")
    print("  outputs/ch4_sec2_stepwise_final_table.csv")
    print("  outputs/ch4_sec2_stepwise_diagnostics.csv")

    # ---------------- 结论 ----------------
    terms = "、".join(selected)
    r_cat = df["Catechin_Deriv"].corr(df["Total_Phenols"])
    vif_max = vif_table(full)["VIF"].max()
    print("\n[结论]")
    print(f"在 α = {ALPHA} 下，逐步回归保留 {terms} 共 {len(selected)} 个自变量，"
          f"模型解释 DPPH 清除率变异的 {final.rsquared_adj * 100:.1f}%"
          f"（Adj-R² = {final.rsquared_adj:.3f}）。")
    print(f"Catechin_Deriv 与 Total_Phenols 的相关系数 r = {r_cat:.3f}，"
          f"全模型最大 VIF = {vif_max:.1f}，因此未被纳入；"
          "这属于共线性下的变量冗余，不代表它单独没有预测能力。")
    print("逐步回归的 p 值与系数区间偏乐观，结论为探索性；"
          "若需确认变量重要性，应结合独立验证集或交叉验证。")


if __name__ == "__main__":
    run()
