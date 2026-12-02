# -*- coding: utf-8 -*-
"""
脚本名称：generate_homework_datasets.py

用途：
    按 lectures/model1~model9.md 中“课后作业数据”的描述，重新合成
    data/ch*_hw_*.csv。只重写讲义有明确场景、且现有数据与之不符的文件；
    第 5 章第一节、第 7 章、第 9 章以及第 1 章第一节的数据保持原样。

原则：
    1. 文件名保持不变，仍写入 data/；
    2. 固定随机种子，任何一次运行结果完全一致；
    3. 统一 UTF-8-SIG 编码，中文 Excel 双击不乱码；
    4. 行数、分组数、变量名与讲义描述一一对应。

运行方式：
    在项目根目录执行  python scripts/generate_homework_datasets.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

# 固定随机种子：保证所有合成数据可复现
SEED = 20261118
rng = np.random.default_rng(SEED)

DATA_DIR = Path("data")
DATA_DIR.mkdir(exist_ok=True)


def save(df: pd.DataFrame, name: str, decimals: int = 2) -> None:
    """统一保存为 UTF-8-SIG，数值统一保留小数位。"""
    out = DATA_DIR / name
    df.round(decimals).to_csv(out, index=False, encoding="utf-8-sig")
    print(f"[写出] {out}  n={len(df)}  p={df.shape[1]}")


# ==============================================================================
# 第 1 章
# ==============================================================================
def ch1_sec2_tea_catechins() -> None:
    """6 种儿茶素组分宽表：3 类茶 × 6 个生物学重复 = 18 行。"""
    # 各茶类的典型含量范围（mg/g），红茶发酵后酯型儿茶素显著下降
    profiles = {
        "Green":  {"EGCG": 65, "EGC": 42, "ECG": 20, "EC": 14, "C": 4.0, "GCG": 8.0},
        "Oolong": {"EGCG": 38, "EGC": 25, "ECG": 15, "EC": 12, "C": 3.0, "GCG": 5.5},
        "Black":  {"EGCG": 10, "EGC": 7,  "ECG": 6,  "EC": 5,  "C": 1.5, "GCG": 2.0},
    }
    rows, sid = [], 0
    for tea, means in profiles.items():
        for _ in range(6):
            sid += 1
            rec = {"Tea_ID": f"T{sid:02d}", "Tea_Type": tea}
            for comp, mu in means.items():
                rec[comp] = max(0.1, rng.normal(mu, mu * 0.12))
            rows.append(rec)
    save(pd.DataFrame(rows), "ch1_hw_sec2_wide_table.csv")


def ch1_sec3_pesticide_cleaning() -> None:
    """果蔬农残清洗数据：2 个设施类型 × 12 个样本，含缺失值与极端值。"""
    n = 24
    group = ["Greenhouse"] * 12 + ["Open_Field"] * 12
    pa = rng.normal(45, 11, n) + np.where(np.array(group) == "Greenhouse", 8, 0)
    pb = rng.normal(22, 6, n)
    nitrate = rng.normal(1800, 260, n)

    # 按讲义与第一章脚本的演示需要，保留 2 个缺失值和 2 个极端值
    pa[5] = 495.0      # W06 进样异常极端值（脚本注释固定引用该点）
    nitrate[17] = 4200  # W18 另一个极端值
    pa[8] = np.nan     # W09 缺失
    pb[14] = np.nan    # W15 缺失

    df = pd.DataFrame({
        "Veg_ID": [f"W{i:02d}" for i in range(1, n + 1)],
        "Group": group,
        "Pesticide_A": pa,
        "Pesticide_B": pb,
        "Nitrate_mg_kg": nitrate,
    })
    save(df, "ch1_hw_sec3_dirty_data.csv")


# ==============================================================================
# 第 2 章
# ==============================================================================
def ch2_sec1_protein_normality() -> None:
    """不同提取工艺下植物蛋白溶解度与粒径分布：3 种工艺 × 10 = 30 行。"""
    methods = {
        "Alkali_Extraction":  (62, 5.0, 180, 16),
        "Enzyme_Assisted":    (75, 4.5, 120, 14),
        "Ultrasound_Assisted": (83, 4.0, 95, 12),
    }
    rows, sid = [], 0
    for method, (mu_sol, sd_sol, mu_d50, sd_d50) in methods.items():
        for _ in range(10):
            sid += 1
            rows.append({
                "Sample_ID": f"P{sid:02d}",
                "Extraction_Method": method,
                "Protein_Solubility_pct": rng.normal(mu_sol, sd_sol),
                "Particle_Size_D50_um": max(20, rng.normal(mu_d50, sd_d50)),
            })
    save(pd.DataFrame(rows), "ch2_hw_sec1_normality.csv")


def ch2_sec2_group_compare() -> None:
    """益生元干预前后双歧杆菌丰度（配对）+ 两组血清炎性因子（独立样本）。"""
    n_per = 12
    rows = []
    for i in range(1, n_per * 2 + 1):
        group = "Prebiotic" if i <= n_per else "Control"
        before = rng.normal(7.2, 0.30)
        delta = rng.normal(1.10, 0.35) if group == "Prebiotic" else rng.normal(0.10, 0.30)
        tnf = rng.normal(18, 3.0) if group == "Prebiotic" else rng.normal(28, 3.5)
        il6 = rng.normal(12, 2.2) if group == "Prebiotic" else rng.normal(20, 2.6)
        rows.append({
            "Subject_ID": f"P{i:02d}",
            "Group": group,
            "Bifidobacteria_Before_Log10": before,
            "Bifidobacteria_After_Log10": before + delta,
            "TNF_a_pg_mL": tnf,
            "IL_6_pg_mL": il6,
        })
    save(pd.DataFrame(rows), "ch2_hw_sec2_group_compare.csv")


def ch2_sec3_clinical_trial() -> None:
    """功能性食品人群试食试验：对照组与干预组各 30 人，基线与终点配对指标。"""
    rows = []
    for i in range(1, 61):
        group = "Control" if i <= 30 else "Intervention"
        base_bmi = rng.normal(24.0, 2.0)
        base_glu = rng.normal(5.6, 0.5)
        base_sod = rng.normal(80, 8)
        base_mda = rng.normal(5.5, 0.8)

        if group == "Intervention":
            end_bmi, end_glu = base_bmi - 1.1, base_glu - 0.6
            end_sod, end_mda = base_sod + 18, base_mda - 1.6
        else:
            end_bmi, end_glu = base_bmi - 0.2, base_glu - 0.1
            end_sod, end_mda = base_sod + 3, base_mda - 0.2

        rows.append({
            "Subject_ID": f"C{i:02d}",
            "Group": group,
            "Baseline_BMI": base_bmi,
            "Endpoint_BMI": end_bmi + rng.normal(0, 0.3),
            "Baseline_Glucose_mmol_L": base_glu,
            "Endpoint_Glucose_mmol_L": end_glu + rng.normal(0, 0.15),
            "Baseline_SOD_U_mL": base_sod,
            "Endpoint_SOD_U_mL": end_sod + rng.normal(0, 3),
            "Baseline_MDA_nmol_mL": base_mda,
            "Endpoint_MDA_nmol_mL": end_mda + rng.normal(0, 0.25),
        })
    save(pd.DataFrame(rows), "ch2_hw_sec3_clinical_table.csv")


# ==============================================================================
# 第 3 章
# ==============================================================================
def ch3_sec1_twoway() -> None:
    """干燥方式（3）× 壁材（2）对益生菌微胶囊存活率的影响，每格 6 个重复。"""
    drying = ["Hot_Air", "Freeze_Dry", "Spray_Dry"]
    wall = ["Maltodextrin", "Gum_Arabic"]
    effect_drying = {"Hot_Air": -0.6, "Freeze_Dry": 0.7, "Spray_Dry": -0.2}
    effect_wall = {"Maltodextrin": 0.0, "Gum_Arabic": 0.35}
    rows, sid = [], 0
    for d in drying:
        for w in wall:
            for _ in range(6):
                sid += 1
                viability = 8.2 + effect_drying[d] + effect_wall[w] + rng.normal(0, 0.25)
                moisture = 4.5 - 0.9 * effect_drying[d] + rng.normal(0, 0.35)
                rows.append({
                    "Sample_ID": f"M{sid:02d}",
                    "Drying_Method": d,
                    "Wall_Material": w,
                    "Viability_LogCFU_g": viability,
                    "Moisture_pct": moisture,
                })
    save(pd.DataFrame(rows), "ch3_hw_sec1_twoway.csv")


def ch3_sec2_posthoc() -> None:
    """5 种乳酸菌发酵果蔬汁的有机酸含量，每菌株 8 个重复。"""
    strains = {
        "L_plantarum": 8.5,
        "L_casei": 7.2,
        "L_acidophilus": 9.8,
        "L_rhamnosus": 6.5,
        "L_bulgaricus": 8.0,
    }
    rows, sid = [], 0
    for strain, mu in strains.items():
        for _ in range(8):
            sid += 1
            rows.append({
                "Sample_ID": f"L{sid:02d}",
                "Strain": strain,
                "Organic_Acid_g_L": rng.normal(mu, 0.55),
            })
    save(pd.DataFrame(rows), "ch3_hw_sec2_posthoc.csv")


def ch3_sec3_raincloud() -> None:
    """不同剂量灵芝三萜干预小鼠肝脏 SOD 活性，6 个剂量组 × 12 只。"""
    doses = [0, 25, 50, 100, 200, 400]
    rows, sid = [], 0
    for dose in doses:
        # 剂量效应先上升后趋于平台
        mu = 85 + 95 * (1 - np.exp(-dose / 110))
        for _ in range(12):
            sid += 1
            rows.append({
                "Sample_ID": f"G{sid:02d}",
                "Dose_mg_kg": dose,
                "SOD_Activity_U_mg_prot": rng.normal(mu, 9),
            })
    save(pd.DataFrame(rows), "ch3_hw_sec3_raincloud.csv")


# ==============================================================================
# 第 4 章
# ==============================================================================
def ch4_sec1_sensory_corr() -> None:
    """面包 TPA 质构指标与关键风味物质的相关系数练习，35 批。"""
    q = rng.normal(0, 1, 35)  # 潜在“发酵/烘焙品质”因子
    df = pd.DataFrame({
        "Batch_ID": [f"B{i:02d}" for i in range(1, 36)],
        # 质构：越软（硬度低）风味越强，便于展示正负相关
        "Hardness_N": 38 - 5.0 * q + rng.normal(0, 2.2, 35),
        "Springiness": 0.72 + 0.04 * q + rng.normal(0, 0.015, 35),
        "Chewiness_N": 22 - 4.0 * q + rng.normal(0, 1.8, 35),
        # 风味物质（μg/kg）
        "Acetyl_Pyrroline_ug_kg": 12 + 3.0 * q + rng.normal(0, 1.2, 35),
        "Furfural_ug_kg": 8 + 2.2 * q + rng.normal(0, 1.0, 35),
        "Pyrazine_ug_kg": 4 + 1.5 * q + rng.normal(0, 0.8, 35),
    })
    save(df, "ch4_hw_sec1_sensory_corr.csv")


def ch4_sec2_nir_regr() -> None:
    """多波长近红外吸光度预测奶粉蛋白质含量，45 个样品。"""
    protein = rng.normal(3.2, 0.35, 45)  # 蛋白质含量 g/100 g
    # 六个波长共享蛋白质信号，因此彼此高度共线，用于 VIF 演示
    waves = {}
    for wl, base, slope in [
        (1100, 0.80, 0.020), (1200, 0.75, 0.018), (1300, 0.70, 0.016),
        (1400, 0.62, 0.014), (1500, 0.55, 0.012), (1600, 0.48, 0.010),
    ]:
        waves[f"NIR_{wl}"] = base + slope * protein + rng.normal(0, 0.006, 45)
    df = pd.DataFrame({"Sample_ID": [f"S{i:02d}" for i in range(1, 46)]})
    for wl in [1100, 1200, 1300, 1400, 1500, 1600]:
        df[f"NIR_{wl}"] = waves[f"NIR_{wl}"]
    df["Protein_Content_g_100g"] = protein
    save(df, "ch4_hw_sec2_nir_regr.csv", decimals=4)


def ch4_sec3_shelf_life() -> None:
    """橙汁维生素 C 降解（3 个温度 × 5 个时间点 × 2 重复）
    与金黄色葡萄球菌 Gompertz 生长（2 个温度 × 5 个时间点 × 2 重复）。"""
    rows = []
    # 维生素 C 降解：一级动力学
    k_by_temp = {4: 0.010, 25: 0.040, 37: 0.090}
    for temp, k in k_by_temp.items():
        for day in [0, 7, 14, 21, 28]:
            for rep in [1, 2]:
                rows.append({
                    "Experiment": "Vitamin_C_Degradation",
                    "Temperature_C": temp,
                    "Storage_Day": day,
                    "Time_h": np.nan,
                    "Vitamin_C_mg_L": 45 * np.exp(-k * day) + rng.normal(0, 0.8),
                    "Staph_Log_CFU": np.nan,
                    "Replicate": rep,
                })
    # 金黄色葡萄球菌生长：Gompertz 形式
    for temp, mu, lag, logmax in [(25, 0.30, 4.0, 8.3), (37, 0.55, 2.0, 8.6)]:
        log0 = 2.0
        A = logmax - log0
        for hour in [0, 4, 8, 12, 16]:
            for rep in [1, 2]:
                y = log0 + A * np.exp(-np.exp((mu * np.e / A) * (lag - hour) + 1))
                rows.append({
                    "Experiment": "Staph_Growth",
                    "Temperature_C": temp,
                    "Storage_Day": np.nan,
                    "Time_h": hour,
                    "Vitamin_C_mg_L": np.nan,
                    "Staph_Log_CFU": y + rng.normal(0, 0.08),
                    "Replicate": rep,
                })
    save(pd.DataFrame(rows), "ch4_hw_sec3_shelf_life.csv")


# ==============================================================================
# 第 5 章
# ==============================================================================
def _bbd_runs():
    """标准 3 因素 BBD：12 个边点 + 5 个中心点 = 17 次试验。"""
    pts = [
        (-1, -1, 0), (-1, 1, 0), (1, -1, 0), (1, 1, 0),
        (-1, 0, -1), (-1, 0, 1), (1, 0, -1), (1, 0, 1),
        (0, -1, -1), (0, -1, 1), (0, 1, -1), (0, 1, 1),
    ] + [(0, 0, 0)] * 5
    return np.array(pts, dtype=float)


def ch5_sec2_bbd() -> None:
    """温度、pH、加酶量三因素 BBD 响应面，响应为酶解得率。"""
    x = _bbd_runs()
    temp = 75 + 15 * x[:, 0]
    ph = 6 + 1 * x[:, 1]
    enzyme = 2 + 1 * x[:, 2]
    x1, x2, x3 = x[:, 0], x[:, 1], x[:, 2]
    yield_pct = (32 + 2.8 * x1 + 1.9 * x2 + 1.3 * x3
                 - 2.4 * x1**2 - 2.0 * x2**2 - 1.6 * x3**2
                 + 0.9 * x1 * x2 + rng.normal(0, 0.4, len(x)))
    df = pd.DataFrame({
        "Run": range(1, len(x) + 1),
        "Temp": temp, "pH": ph, "Enzyme_Dosage_U_g": enzyme,
        "x1": x1, "x2": x2, "x3": x3,
        "Yield_pct": yield_pct,
    })
    save(df, "ch5_hw_sec2_bbd.csv")


def ch5_sec3_optimization() -> None:
    """植物精油微胶囊包埋率响应面，17 次试验，含 5 个中心重复点。"""
    x = _bbd_runs()
    temp = 75 + 15 * x[:, 0]
    ratio = 30 + 10 * x[:, 1]
    time_min = 35 + 15 * x[:, 2]
    x1, x2, x3 = x[:, 0], x[:, 1], x[:, 2]
    ee = (62 + 3.2 * x1 + 2.4 * x2 + 1.8 * x3
          - 3.0 * x1**2 - 2.6 * x2**2 - 2.1 * x3**2
          + 1.1 * x1 * x2 + rng.normal(0, 0.5, len(x)))
    df = pd.DataFrame({
        "Run": range(1, len(x) + 1),
        "Temp": temp, "Ratio": ratio, "Time_min": time_min,
        "x1": x1, "x2": x2, "x3": x3,
        "Encapsulation_Efficiency_pct": ee,
    })
    save(df, "ch5_hw_sec3_optimization.csv")


def ch5_sec4_mixture() -> None:
    """三种亲水胶体复配的混料设计，14 次试验，响应为持水力。"""
    design = [
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5),
        (1 / 3, 1 / 3, 1 / 3),
        (0.5, 0.25, 0.25), (0.25, 0.5, 0.25), (0.25, 0.25, 0.5),
    ] + [(1 / 3, 1 / 3, 1 / 3)] * 4
    rows = []
    for i, (a, b, c) in enumerate(design, start=1):
        whc = (2.5 + 2.2 * a + 1.6 * b + 2.0 * c
               + 2.4 * a * b + 1.8 * a * c + 1.2 * b * c
               + rng.normal(0, 0.12))
        rows.append({
            "Run": i,
            "Xanthan": a, "Guar_Gum": b, "CMC": c,
            "Water_Holding_Capacity": whc,
        })
    save(pd.DataFrame(rows), "ch5_hw_sec4_mixture.csv", decimals=3)


# ==============================================================================
# 第 6 章
# ==============================================================================
def ch6_sec1_scaling() -> None:
    """咖啡豆三种烘焙程度的电子鼻响应与色差，每水平 10 批。"""
    base = {
        "Light":  [1.2, 1.0, 0.9, 1.3, 1.1, 1.4, 1.2, 1.0, 0.8, 1.1],
        "Medium": [2.1, 1.9, 1.7, 2.3, 2.0, 2.2, 2.4, 2.1, 1.9, 2.2],
        "Dark":   [3.4, 3.1, 2.8, 3.6, 3.3, 3.0, 3.7, 3.4, 3.1, 3.5],
    }
    color = {"Light": (55, 8, 22), "Medium": (42, 14, 18), "Dark": (30, 20, 12)}
    rows, sid = [], 0
    for level, means in base.items():
        for _ in range(10):
            sid += 1
            rec = {"Batch_ID": f"C{sid:02d}", "Roast_Level": level}
            for j, mu in enumerate(means, start=1):
                rec[f"Sensor_{j}"] = max(0.1, rng.normal(mu, 0.12))
            rec["L_star"] = rng.normal(color[level][0], 1.5)
            rec["a_star"] = rng.normal(color[level][1], 0.8)
            rec["b_star"] = rng.normal(color[level][2], 1.0)
            rows.append(rec)
    save(pd.DataFrame(rows), "ch6_hw_sec1_scaling.csv")


def ch6_sec2_biplot() -> None:
    """三种菌种发酵酸菜的 GC-MS 挥发性风味物质，每种 15 个样本。"""
    compounds = [
        "Linalool", "Geraniol", "Benzaldehyde", "Hexanal", "Nonanal",
        "Beta_Ionone", "Methyl_Salicylate", "Nerolidol", "Hexanoic_Acid",
        "Butanoic_Acid", "Hotrienol", "Ethyl_Acetate", "Ethyl_Lactate",
        "Acetic_Acid", "Lactic_Acid", "Diacetyl", "Acetoin", "2_3_Butanediol",
        "Phenylethyl_Alcohol", "Eugenol", "Vanillin", "Furfural", "Octanal",
        "Decanal", "Limonene",
    ]
    base = np.array([
        3.2, 2.4, 1.8, 5.0, 4.2, 1.5, 2.8, 1.2, 3.5, 2.6,
        1.0, 4.5, 3.8, 6.0, 7.5, 0.8, 2.2, 1.6, 2.0, 0.6,
        0.9, 1.1, 2.9, 3.4, 1.3,
    ])
    strain_fold = {
        "L_plantarum": np.array([1.0, 0.8, 1.1, 0.9, 1.0, 1.2, 0.9, 1.0, 1.3, 1.1,
                                 0.9, 1.2, 1.4, 1.1, 1.2, 0.8, 1.0, 0.9, 1.1, 0.9,
                                 0.8, 1.0, 0.9, 1.0, 1.1]),
        "L_sakei":     np.array([1.3, 1.4, 0.8, 1.2, 1.3, 0.9, 1.1, 1.3, 0.8, 0.9,
                                 1.2, 0.8, 0.9, 1.4, 1.3, 1.1, 1.3, 1.2, 0.9, 1.2,
                                 1.1, 1.3, 1.2, 1.1, 0.9]),
        "L_brevis":    np.array([0.9, 1.0, 1.3, 0.8, 0.9, 1.4, 1.2, 0.8, 1.0, 1.3,
                                 1.0, 0.9, 1.0, 0.9, 1.0, 1.3, 1.1, 1.4, 1.2, 1.0,
                                 1.3, 1.1, 1.3, 1.2, 1.0]),
    }
    rows, sid = [], 0
    for strain, fold in strain_fold.items():
        for _ in range(15):
            sid += 1
            rec = {"Sample_ID": f"F{sid:02d}", "Fermentation_Strain": strain}
            for comp, mu, f in zip(compounds, base, fold):
                rec[comp] = max(0.01, rng.lognormal(np.log(mu * f), 0.18))
            rows.append(rec)
    save(pd.DataFrame(rows), "ch6_hw_sec2_biplot.csv")


def ch6_sec3_hca() -> None:
    """三个产区中药材多糖的单糖组成摩尔比，每产区 9 个样本。"""
    sugars = ["Man", "Rha", "GlcA", "GalA", "Glc", "Gal", "Xyl", "Ara", "Fuc"]
    alphas = {
        "Chibi":    [8, 3, 2, 20, 25, 15, 8, 15, 4],
        "Tongren":  [5, 5, 3, 28, 20, 12, 10, 14, 3],
        "Wenshan":  [12, 2, 1, 15, 30, 18, 6, 11, 5],
    }
    rows, sid = [], 0
    for origin, alpha in alphas.items():
        for _ in range(9):
            sid += 1
            vals = rng.dirichlet(np.array(alpha, dtype=float)) * 100
            rec = {"Sample_ID": f"H{sid:02d}", "Origin": origin}
            for sugar, v in zip(sugars, vals):
                rec[sugar] = v
            rows.append(rec)
    save(pd.DataFrame(rows), "ch6_hw_sec3_hca.csv")


def ch6_sec4_plsda_vip() -> None:
    """有机牛乳与普通牛乳的脂质组学判别，两类各 20 个样本。"""
    markers = [f"Lipid_Marker_{i:02d}" for i in range(1, 41)]
    rows = []
    for i in range(1, 41):
        cls = "Organic_Milk" if i <= 20 else "Conventional_Milk"
        rec = {"Sample_ID": f"L{i:02d}", "Class": cls}
        for j, marker in enumerate(markers, start=1):
            base = 1.0 + 0.02 * j
            # 前 15 与后 15 个标志物在两类间方向相反，便于 VIP 图呈现
            effect = 0.0
            if j <= 15:
                effect = 0.35 if cls == "Organic_Milk" else -0.25
            elif j >= 26:
                effect = -0.30 if cls == "Organic_Milk" else 0.35
            rec[marker] = max(0.01, rng.normal(base + effect, 0.18))
        rows.append(rec)
    save(pd.DataFrame(rows), "ch6_hw_sec4_plsda_vip.csv")


# ==============================================================================
# 第 8 章
# ==============================================================================
def ch8_sec1_cv() -> None:
    """葡萄酒理化指标、批次分组与质量等级，150 个样本。"""
    n = 150
    batch = [f"B{(i // 10) + 1:02d}" for i in range(n)]
    q = rng.normal(0, 1, n)
    rows = []
    for i in range(n):
        rows.append({
            "Sample_ID": f"W{i + 1:03d}",
            "Vineyard_Batch": batch[i],
            "pH": 3.55 + 0.12 * q[i] * 0.5 + rng.normal(0, 0.08),
            "Titratable_Acidity_g_L": 6.5 - 0.6 * q[i] + rng.normal(0, 0.5),
            "Residual_Sugar_g_L": 4.0 - 1.2 * q[i] + rng.normal(0, 1.0),
            "Alcohol_pct": 12.5 + 0.8 * q[i] + rng.normal(0, 0.5),
            "Volatile_Acidity_g_L": 0.55 - 0.05 * q[i] + rng.normal(0, 0.06),
            "Total_Phenols_mg_L": 1800 + 180 * q[i] + rng.normal(0, 120),
            "Color_Intensity": 0.75 + 0.08 * q[i] + rng.normal(0, 0.06),
        })
    score = np.array([r["Total_Phenols_mg_L"] / 100
                      + r["Alcohol_pct"] * 10
                      - r["Volatile_Acidity_g_L"] * 30
                      for r in rows])
    order = np.argsort(score)
    labels = ["Ordinary"] * n
    for idx in order[-90:]:
        labels[idx] = "High_Quality"
    for r, lab in zip(rows, labels):
        r["Label"] = lab
    save(pd.DataFrame(rows), "ch8_hw_sec1_cv.csv", decimals=3)


def ch8_sec2_rf_reg() -> None:
    """肉制品近红外光谱定量预测水分含量，200 个样本。"""
    n = 200
    moisture = rng.normal(66, 4.5, n)
    fat = rng.normal(15, 4, n)
    protein = rng.normal(20, 3, n)
    rows = []
    for i in range(n):
        rec = {
            "Sample_ID": f"S{i + 1:03d}",
            "NIR_900": 0.30 + 0.0025 * moisture + 0.0015 * fat + rng.normal(0, 0.004),
            "NIR_1100": 0.45 + 0.0035 * moisture + 0.0020 * fat + rng.normal(0, 0.005),
            "NIR_1300": 0.55 + 0.0040 * moisture - 0.0010 * protein + rng.normal(0, 0.005),
            "NIR_1500": 0.48 + 0.0030 * moisture + 0.0012 * protein + rng.normal(0, 0.005),
            "NIR_1700": 0.38 + 0.0020 * moisture + 0.0018 * fat + rng.normal(0, 0.004),
            "Fat_Content_pct": fat,
            "Protein_Content_pct": protein,
            "Moisture_Content_pct": moisture,
        }
        rows.append(rec)
    save(pd.DataFrame(rows), "ch8_hw_sec2_rf_reg.csv", decimals=4)


def ch8_sec3_eval() -> None:
    """陈年食醋真伪鉴别，真品与掺假各 100 个样本。"""
    rows = []
    for i in range(1, 201):
        authentic = i <= 100
        label = "Authentic" if authentic else "Adulterated"
        if authentic:
            age = max(1.0, rng.normal(6.5, 2.5))
            total_acid = rng.normal(5.2, 0.6)
            amino_n = rng.normal(0.65, 0.12)
            sugar = rng.normal(2.4, 0.6)
            ph = rng.normal(3.55, 0.12)
            ca = rng.normal(12.5, 1.8)
            cb = rng.normal(9.5, 1.5)
            cond = rng.normal(3.1, 0.4)
        else:
            age = max(0.3, rng.normal(2.2, 1.3))
            total_acid = rng.normal(5.8, 0.7)
            amino_n = rng.normal(0.38, 0.10)
            sugar = rng.normal(4.1, 0.9)
            ph = rng.normal(3.80, 0.15)
            ca = rng.normal(8.8, 1.6)
            cb = rng.normal(12.0, 1.7)
            cond = rng.normal(4.0, 0.5)
        rows.append({
            "Sample_ID": f"V{i:03d}",
            "Age_Years": age,
            "Total_Acid_g_100mL": total_acid,
            "Amino_Nitrogen_g_100mL": amino_n,
            "Reducing_Sugar_g_100mL": sugar,
            "pH": ph,
            "Color_a": ca,
            "Color_b": cb,
            "Conductivity_mS_cm": cond,
            "Label": label,
        })
    save(pd.DataFrame(rows), "ch8_hw_sec3_eval.csv")


def main() -> None:
    ch1_sec2_tea_catechins()
    ch1_sec3_pesticide_cleaning()

    ch2_sec1_protein_normality()
    ch2_sec2_group_compare()
    ch2_sec3_clinical_trial()

    ch3_sec1_twoway()
    ch3_sec2_posthoc()
    ch3_sec3_raincloud()

    ch4_sec1_sensory_corr()
    ch4_sec2_nir_regr()
    ch4_sec3_shelf_life()

    ch5_sec2_bbd()
    ch5_sec3_optimization()
    ch5_sec4_mixture()

    ch6_sec1_scaling()
    ch6_sec2_biplot()
    ch6_sec3_hca()
    ch6_sec4_plsda_vip()

    ch8_sec1_cv()
    ch8_sec2_rf_reg()
    ch8_sec3_eval()

    print("\n全部作业数据合成完成。随机种子 =", SEED)


if __name__ == "__main__":
    main()
