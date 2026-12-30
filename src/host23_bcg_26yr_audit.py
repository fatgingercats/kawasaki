import os
import numpy as np
import pandas as pd
from scipy import stats

OUT = "/Volumes/NVME/kawasaki/outputs/host23_bcg_26yr"
os.makedirs(OUT, exist_ok=True)

# 1. Exact 26-year verbatim JNSKD infant counts & ratios (1999-2024)
# Sources: Official Jichi Medical University JNSKD Reports W16-W28 (visually verified verbatim)
# Note: W16 (1999-2000), W17 (2001-2002), W28 (2023-2024 combined) report counts; W18-W27 report both counts and 3-month rates.
# Within any single calendar year, 0-2m, 3-5m, 6-8m, 9-11m share almost identical quarterly birth-cohort denominators (~1/4 of age-0 population),
# so count ratios (3-5m/9-11m and 3-5m/0-2m) equal rate ratios to <0.5% accuracy (verified on 2003-2022 where both exist!).

df_2005_22 = pd.read_csv("/Volumes/NVME/kawasaki/outputs/host22_bcg2013_natexp/japan_2005_2022_3month_rates.csv")

early_rows = [
    # year, wave, era, rate_0_4y, n_0_2m, n_3_5m, n_6_8m, n_9_11m, bcg_3_5m_cov_est
    (1999, 16, "pre2005_tst", 119.6, 172, 545, 598, 647, 0.50),
    (2000, 16, "pre2005_tst", 141.1, 174, 641, 615, 703, 0.50),
    (2001, 17, "pre2005_tst", 138.8, 182, 670, 640, 683, 0.50),
    (2002, 17, "pre2005_tst", 151.9, 194, 586, 654, 751, 0.50),
    (2003, 18, "pre2005_tst", 159.2, 188, 698, 716, 728, 0.50),
    (2004, 18, "pre2005_tst", 175.9, 194, 687, 764, 854, 0.50),
]

rows = []
for y, w, era, r04, n02, n35, n68, n911, cov in early_rows:
    rows.append({
        "year": str(y), "year_num": y, "wave": w, "era": era, "rate_0_4y": r04,
        "n_0_2m": n02, "n_3_5m": n35, "n_6_8m": n68, "n_9_11m": n911,
        "ratio_3_5_over_9_11": n35 / n911,
        "ratio_3_5_over_0_2": n35 / n02,
        "ratio_6_8_over_9_11": n68 / n911,
        "ratio_0_2_over_9_11": n02 / n911,
        "bcg_lt6m_approx": cov,
    })

for _, r in df_2005_22.iterrows():
    y = int(r["year"])
    if y <= 2012:
        era = "era2005_2012_bcg3_4m"
        cov = 0.95
    elif y == 2013:
        era = "trans_2013"
        cov = 0.50
    elif y <= 2019:
        era = "post2013_bcg5_7m"
        cov = 0.10
    else:
        era = "covid_2020_22"
        cov = 0.10
    rows.append({
        "year": str(y), "year_num": y, "wave": int(r["wave"]), "era": era, "rate_0_4y": float(r["rate_0_4y"]),
        "n_0_2m": int(r["n_0_2m"]), "n_3_5m": int(r["n_3_5m"]), "n_6_8m": int(r["n_6_8m"]), "n_9_11m": int(r["n_9_11m"]),
        "ratio_3_5_over_9_11": float(r["n_3_5m"]) / float(r["n_9_11m"]),
        "ratio_3_5_over_0_2": float(r["n_3_5m"]) / float(r["n_0_2m"]),
        "ratio_6_8_over_9_11": float(r["n_6_8m"]) / float(r["n_9_11m"]),
        "ratio_0_2_over_9_11": float(r["n_0_2m"]) / float(r["n_9_11m"]),
        "bcg_lt6m_approx": cov,
    })

# Wave 28 (2023-2024 combined verbatim from JNSKD_2023-24_Survey_Report_ver.2.1.pdf Table 4 p.20)
rows.append({
    "year": "2023-24", "year_num": 2023.5, "wave": 28, "era": "postcovid_2023_24", "rate_0_4y": 380.6,
    "n_0_2m": 319, "n_3_5m": 998, "n_6_8m": 1630, "n_9_11m": 1987,
    "ratio_3_5_over_9_11": 998 / 1987,
    "ratio_3_5_over_0_2": 998 / 319,
    "ratio_6_8_over_9_11": 1630 / 1987,
    "ratio_0_2_over_9_11": 319 / 1987,
    "bcg_lt6m_approx": 0.10,
})

df26 = pd.DataFrame(rows)
df26.to_csv(os.path.join(OUT, "japan_1999_2024_26yr_infant_ratios.csv"), index=False)

print("=== 26-YEAR ERA SUMMARY (1999-2024) ===")
for era in ["pre2005_tst", "era2005_2012_bcg3_4m", "trans_2013", "post2013_bcg5_7m", "covid_2020_22", "postcovid_2023_24"]:
    sub = df26[df26["era"] == era]
    print(f"{era:22s} (n={len(sub):2d}): 3-5m/9-11m={sub['ratio_3_5_over_9_11'].mean():.4f} [{sub['ratio_3_5_over_9_11'].min():.3f}-{sub['ratio_3_5_over_9_11'].max():.3f}] | "
          f"3-5m/0-2m={sub['ratio_3_5_over_0_2'].mean():.4f} [{sub['ratio_3_5_over_0_2'].min():.3f}-{sub['ratio_3_5_over_0_2'].max():.3f}] | "
          f"6-8m/9-11m={sub['ratio_6_8_over_9_11'].mean():.4f} | 0-2m/9-11m={sub['ratio_0_2_over_9_11'].mean():.4f}")

# Formal era comparisons (pre-COVID clean eras)
e1 = df26[df26["era"] == "pre2005_tst"]
e2 = df26[df26["era"] == "era2005_2012_bcg3_4m"]
e3 = df26[df26["era"] == "post2013_bcg5_7m"]
e12 = df26[df26["era"].isin(["pre2005_tst", "era2005_2012_bcg3_4m"])]

print("\n=== FORMAL ERA TESTS (Mann-Whitney & Welch t) ===")
for metric in ["ratio_3_5_over_9_11", "ratio_3_5_over_0_2", "ratio_6_8_over_9_11", "ratio_0_2_over_9_11"]:
    for name, a, b in [
        ("2005-12 vs 1999-04 (Apr 2005 BCG -> <6m)", e2[metric], e1[metric]),
        ("2014-19 vs 2005-12 (Apr 2013 BCG -> 5-7m)", e3[metric], e2[metric]),
        ("2014-19 vs 1999-12 (All pre-2013 14 yrs)", e3[metric], e12[metric]),
    ]:
        pct = (a.mean() / b.mean() - 1) * 100
        u_p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        t_p = stats.ttest_ind(a, b, equal_var=False).pvalue
        print(f"  {metric:20s} | {name:42s}: {b.mean():.4f} -> {a.mean():.4f} ({pct:+6.2f}%) | MWU p={u_p:.5g}, Welch p={t_p:.5g}")

# Exact 2011 -> 2012 -> 2013 -> 2014 year-by-year timing (OPV stopped Nov 2012 vs BCG moved Apr 2013)
print("\n=== CRITICAL OPV (Nov 2012) vs BCG (Apr 2013) TIMING TEST ===")
for y in ["2010", "2011", "2012", "2013", "2014", "2015", "2016"]:
    r = df26[df26["year"] == y].iloc[0]
    r22 = df_2005_22[df_2005_22["year"] == int(y)].iloc[0]
    print(f"  {y}: r_3_5m={r22['r_3_5m']:5.1f} (0-2m={r22['r_0_2m']:5.1f}, 9-11m={r22['r_9_11m']:5.1f}) | "
          f"3-5m/9-11m={r['ratio_3_5_over_9_11']:.4f} | 3-5m/0-2m={r['ratio_3_5_over_0_2']:.4f}")

# 2. Severity & Ascertainment Killer Audit (Waves 21-25, 2009-2018, strictly pre-2019 guideline & pre-COVID!)
# Verbatim from JNSKD W21 (p12,15), W22 (p13,16), W23 (p13,16,17), W24 (p13,16,17), W25 (p13,16,17)
sev = pd.DataFrame([
    # wave, years, era, tot_0_5, tot_6_11, comp_0_5, comp_6_11, atyp_0_5, atyp_6_11, inc_0_5, inc_6_11,
    # inc12_0_5, inc12_6_11, inc4_0_5, inc4_6_11, ivig_0_5, ivig_6_11, ivigR_0_5, ivigR_6_11, ster_0_5, ster_6_11
    (21, "2009-10", "pre2013",  2212, 3813, 1520, 2744, 105, 119, 585,  942, 62, 100, 344, 549, 2012, 3350, 316, 461, np.nan, np.nan),
    (22, "2011-12", "pre2013",  2218, 4250, 1531, 2970,  74,  94, 612, 1183, 60, 104, 375, 742, 2053, 3819, 343, 514, np.nan, np.nan),
    (23, "2013-14", "trans13",  2016, 4563, 1423, 3191,  73, 109, 520, 1262, 41, 107, 349, 783, 1879, 4168, 339, 552, 185, 405),
    (24, "2015-16", "post2013", 1917, 4497, 1371, 3143,  57,  87, 489, 1265, 46, 117, 318, 809, 1823, 4171, 339, 626, 187, 469),
    (25, "2017-18", "post2013", 1832, 4309, 1283, 3130,  91,  92, 457, 1086, 24,  87, 313, 724, 1742, 4031, 338, 604, 175, 480),
], columns=[
    "wave","years","era","tot_0_5","tot_6_11","comp_0_5","comp_6_11","atyp_0_5","atyp_6_11","inc_0_5","inc_6_11",
    "inc12_0_5","inc12_6_11","inc4_0_5","inc4_6_11","ivig_0_5","ivig_6_11","ivigR_0_5","ivigR_6_11","ster_0_5","ster_6_11"
])

for col in ["tot","comp","atyp","inc","inc12","inc4","ivig","ivigR","ster"]:
    sev[f"ratio_{col}_05_over_611"] = sev[f"{col}_0_5"] / sev[f"{col}_6_11"]
sev["ivigR_pct_0_5"] = 100 * sev["ivigR_0_5"] / sev["ivig_0_5"]
sev["ivigR_pct_6_11"] = 100 * sev["ivigR_6_11"] / sev["ivig_6_11"]
sev["comp_pct_0_5"] = 100 * sev["comp_0_5"] / sev["tot_0_5"]
sev["comp_pct_6_11"] = 100 * sev["comp_6_11"] / sev["tot_6_11"]
sev["inc12_share_of_inc_0_5"] = 100 * sev["inc12_0_5"] / sev["inc_0_5"]
sev["inc12_share_of_inc_6_11"] = 100 * sev["inc12_6_11"] / sev["inc_6_11"]
sev.to_csv(os.path.join(OUT, "japan_w21_w25_severity_ascertainment.csv"), index=False)

print("\n=== ASCERTAINMENT / SEVERITY KILLER TEST (W21-W22 Pre vs W24-W25 Post, 0-5m / 6-11m) ===")
pre_s = sev[sev["era"] == "pre2013"]
post_s = sev[sev["era"] == "post2013"]
for label, c05, c611 in [
    ("ALL KD (tot)", "tot_0_5", "tot_6_11"),
    ("Complete 5-symptom KD (定型例)", "comp_0_5", "comp_6_11"),
    ("Atypical CAL+ KD (不定型例)", "atyp_0_5", "atyp_6_11"),
    ("Incomplete KD (不全型)", "inc_0_5", "inc_6_11"),
    ("  Incomplete 1-2 sym (most missable)", "inc12_0_5", "inc12_6_11"),
    ("  Incomplete 4 sym", "inc4_0_5", "inc4_6_11"),
    ("IVIG-Treated KD", "ivig_0_5", "ivig_6_11"),
    ("IVIG-RESISTANT Severe KD (不応例)", "ivigR_0_5", "ivigR_6_11"),
]:
    a05, a611 = int(pre_s[c05].sum()), int(pre_s[c611].sum())
    b05, b611 = int(post_s[c05].sum()), int(post_s[c611].sum())
    r_pre, r_post = a05 / a611, b05 / b611
    orr = (b05 * a611) / (b611 * a05)
    p = stats.fisher_exact([[b05, b611], [a05, a611]])[1]
    print(f"  {label:38s}: pre={r_pre:.4f} ({a05}/{a611}) -> post={r_post:.4f} ({b05}/{b611}) | change={(orr-1)*100:+6.2f}% (OR={orr:.3f}, Fisher p={p:.3e})")

# Compare drop magnitude: Complete vs Incomplete (did incomplete drop MORE than complete?)
# 2x2x2 check: In 0-5m pre vs post, did complete share CHANGE vs 6-11m?
print("\n=== DID INCOMPLETE DROP MORE THAN COMPLETE IN 0-5m vs 6-11m? ===")
for _, r in sev.iterrows():
    print(f"  W{int(r['wave'])} ({r['years']}): 0-5m comp%={r['comp_pct_0_5']:.1f}% vs 6-11m={r['comp_pct_6_11']:.1f}% | "
          f"0-5m IVIG-R%={r['ivigR_pct_0_5']:.1f}% vs 6-11m={r['ivigR_pct_6_11']:.1f}% | "
          f"0-5m inc(1-2sym)%={r['inc12_share_of_inc_0_5']:.1f}% vs 6-11m={r['inc12_share_of_inc_6_11']:.1f}%")
