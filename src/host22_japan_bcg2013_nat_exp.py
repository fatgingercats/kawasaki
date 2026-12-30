#!/usr/bin/env python3
"""
host22_japan_bcg2013_nat_exp.py (Priority 3):
Formal Interrupted Time Series (ITS), Difference-in-Differences (DiD), and Placebo-Year
Natural Experiment Audit of Japan's April 2013 Routine BCG Schedule Shift
(from <6m [predominantly 3-4m] -> 5-7m) across 15 consecutive pre-COVID years (2005-2019)
plus post-COVID 2020-2022, transcribed 100% verbatim from official JNSKD Table 2/3 PDFs
(Waves 19-27, ~210,000+ registered Japanese KD cases).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind
import statsmodels.api as sm

OUT = Path("/Volumes/NVME/kawasaki/outputs/host22_bcg2013_natexp")
OUT.mkdir(parents=True, exist_ok=True)

# 100% verbatim annual incidence rates per 100,000 population from official JNSKD Table 2/3:
# Waves 19 (2005-06), 20 (2007-08), 21 (2009-10), 22 (2011-12), 23 (2013-14),
# 24 (2015-16), 25 (2017-18), 26 (2019-20), 27 (2021-22)
DATA = [
    # year, wave, bcg_era, rate_0_4y, r_0_2m, r_3_5m, r_6_8m, r_9_11m, r_12_14m, r_15_17m, r_18_20m, r_21_23m, n_0_2m, n_3_5m, n_6_8m, n_9_11m
    (2005, 19, "pre_2013",  181.0,  68.2, 267.4, 321.5, 326.9, 244.1, 230.8, 228.9, 193.5, 179,  702,  844,  858),
    (2006, 19, "pre_2013",  188.1,  75.4, 294.9, 321.1, 297.1, 235.6, 228.6, 206.1, 215.7, 198,  774,  843,  780),
    (2007, 20, "pre_2013",  215.3,  81.7, 285.4, 363.4, 378.6, 284.1, 280.7, 272.8, 242.4, 221,  772,  983, 1024),
    (2008, 20, "pre_2013",  218.6,  80.6, 303.9, 384.5, 380.0, 297.6, 315.2, 263.8, 236.8, 218,  822, 1040, 1028),
    (2009, 21, "pre_2013",  206.2,  90.6, 306.4, 332.6, 319.5, 248.9, 258.9, 215.2, 205.6, 242,  818,  888,  853),
    (2010, 21, "pre_2013",  239.6,  97.8, 333.7, 391.0, 385.0, 309.3, 314.4, 287.4, 235.2, 261,  891, 1044, 1028),
    (2011, 22, "pre_2013",  243.1,  88.3, 337.4, 388.7, 405.7, 313.8, 323.5, 294.1, 249.3, 234,  894, 1030, 1075),
    (2012, 22, "pre_2013",  264.8,  80.8, 330.6, 395.5, 414.0, 376.0, 334.3, 315.7, 310.7, 214,  876, 1048, 1097),
    (2013, 23, "trans_2013",302.5,  88.1, 320.5, 416.3, 466.0, 405.8, 388.0, 368.2, 334.0, 227,  826, 1073, 1201),
    (2014, 23, "post_2013", 308.0,  98.9, 274.7, 393.4, 494.7, 396.5, 387.6, 365.9, 346.8, 255,  708, 1014, 1275),
    (2015, 24, "post_2013", 330.2, 108.4, 303.0, 457.0, 503.8, 458.7, 430.8, 407.5, 400.4, 257,  718, 1083, 1194),
    (2016, 24, "post_2013", 309.0, 109.7, 287.8, 406.8, 530.0, 457.9, 454.9, 401.7, 383.8, 260,  682,  964, 1256),
    (2017, 25, "post_2013", 313.6,  89.1, 296.5, 400.4, 472.2, 411.0, 425.2, 377.3, 342.7, 211,  702,  948, 1118),
    (2018, 25, "post_2013", 359.1,  93.3, 294.8, 445.2, 502.2, 425.6, 445.1, 436.1, 398.8, 221,  698, 1054, 1189),
    (2019, 26, "post_2013", 370.8, 104.0, 325.1, 506.6, 600.5, 520.6, 500.7, 470.4, 433.7, 228,  713, 1111, 1317),
    (2020, 26, "covid",     238.8, 104.9, 272.2, 336.5, 388.5, 298.8, 313.0, 304.8, 308.7, 230,  597,  738,  852),
    (2021, 27, "covid",     269.3,  95.1, 300.0, 356.7, 445.8, 383.0, 414.3, 373.1, 356.1, 193,  609,  724,  905),
    (2022, 27, "covid",     239.9,  90.6, 270.9, 351.7, 364.0, 349.8, 328.3, 293.7, 282.1, 184,  550,  714,  739),
]
cols = ["year", "wave", "bcg_era", "rate_0_4y", "r_0_2m", "r_3_5m", "r_6_8m", "r_9_11m",
        "r_12_14m", "r_15_17m", "r_18_20m", "r_21_23m", "n_0_2m", "n_3_5m", "n_6_8m", "n_9_11m"]
df = pd.DataFrame(DATA, columns=cols)

# Key normalized ratios (canceling secular overall KD trend!)
df["ratio_3_5_over_9_11"] = (df["r_3_5m"] / df["r_9_11m"]).round(4)
df["ratio_3_5_over_0_2"]  = (df["r_3_5m"] / df["r_0_2m"]).round(4)
df["ratio_3_5_over_0_4y"] = (df["r_3_5m"] / df["rate_0_4y"]).round(4)
df["ratio_6_8_over_9_11"] = (df["r_6_8m"] / df["r_9_11m"]).round(4)
df["ratio_0_2_over_9_11"] = (df["r_0_2m"] / df["r_9_11m"]).round(4)
df["ratio_12_14_over_9_11"] = (df["r_12_14m"] / df["r_9_11m"]).round(4)
df.to_csv(OUT / "japan_2005_2022_3month_rates.csv", index=False)

# Pre-COVID clean window: 2005-2019 (n=15 years)
pre_cov = df[df["year"] <= 2019].copy()
pre = pre_cov[pre_cov["bcg_era"] == "pre_2013"]
pos = pre_cov[pre_cov["bcg_era"] == "post_2013"]

print("=== 1. PRE-2013 (2005-2012, n=8) vs POST-2013 PRE-COVID (2014-2019, n=6) ===")
for m in ["r_3_5m", "r_0_2m", "r_6_8m", "r_9_11m", "ratio_3_5_over_9_11", "ratio_3_5_over_0_2",
          "ratio_3_5_over_0_4y", "ratio_6_8_over_9_11", "ratio_0_2_over_9_11", "ratio_12_14_over_9_11"]:
    u, pmwu = mannwhitneyu(pre[m], pos[m], alternative="two-sided")
    pct_chg = 100.0 * (pos[m].mean() - pre[m].mean()) / pre[m].mean()
    print(f"  {m:22s}: pre={pre[m].mean():7.3f} [{pre[m].min():.3f}-{pre[m].max():.3f}] -> post={pos[m].mean():7.3f} [{pos[m].min():.3f}-{pos[m].max():.3f}] | chg={pct_chg:+6.1f}% | MWU p={pmwu:.5f}")

# 2. Formal Interrupted Time Series (ITS) controlling for linear calendar trend (2005-2019)!
# Model: log(y) ~ 1 + t + step_post2013 (where step=0 for 2005-2012, 0.75 for 2013 [Apr-Dec], 1.0 for 2014-2019)
pre_cov["t"] = pre_cov["year"] - 2013.0
pre_cov["step"] = pre_cov["year"].map(lambda y: 0.0 if y <= 2012 else (0.75 if y == 2013 else 1.0))

print("\n=== 2. INTERRUPTED TIME SERIES (2005-2019, CONTROLLING FOR LINEAR SECULAR TREND) ===")
its_rows = []
for age_col in ["r_0_2m", "r_3_5m", "r_6_8m", "r_9_11m", "r_12_14m", "r_15_17m", "r_18_20m", "r_21_23m",
                "ratio_3_5_over_9_11", "ratio_3_5_over_0_2", "ratio_3_5_over_0_4y"]:
    y = np.log(pre_cov[age_col].values)
    X = sm.add_constant(pre_cov[["t", "step"]])
    fit = sm.OLS(y, X).fit(cov_type="HC3")
    step_pct = 100.0 * (np.exp(fit.params["step"]) - 1.0)
    its_rows.append({
        "series": age_col,
        "trend_pct_per_yr": round(100.0 * (np.exp(fit.params["t"]) - 1.0), 2),
        "trend_p": round(float(fit.pvalues["t"]), 4),
        "step_apr2013_pct": round(step_pct, 2),
        "step_t_stat": round(float(fit.tvalues["step"]), 2),
        "step_p_HC3": round(float(fit.pvalues["step"]), 5),
    })
its_df = pd.DataFrame(its_rows)
its_df.to_csv(OUT / "japan_2013_its_all_age_bins.csv", index=False)
print(its_df.to_string(index=False))

# 3. Placebo-Year Sweep (test EVERY year from 2008 to 2017 as fake shift year on log(r_3_5m / r_9_11m) and log(r_3_5m / r_0_2m)!)
print("\n=== 3. PLACEBO-YEAR STRUCTURAL BREAK SWEEP (2008-2017) ON log(3-5m / 9-11m) & log(3-5m / 0-2m) ===")
pl_rows = []
for cut in range(2008, 2018):
    s_fake = (pre_cov["year"] >= cut).astype(float)
    X = sm.add_constant(pd.DataFrame({"t": pre_cov["t"].values, "step": s_fake.values}))
    f1 = sm.OLS(np.log(pre_cov["ratio_3_5_over_9_11"].values), X).fit(cov_type="HC3")
    f2 = sm.OLS(np.log(pre_cov["ratio_3_5_over_0_2"].values), X).fit(cov_type="HC3")
    f3 = sm.OLS(np.log(pre_cov["r_3_5m"].values), X).fit(cov_type="HC3")
    pl_rows.append({
        "cutoff_year": cut,
        "r35_step_pct": round(100*(np.exp(f3.params["step"])-1), 1), "r35_p": round(float(f3.pvalues["step"]), 4), "r35_R2": round(float(f3.rsquared), 3),
        "rat_9_11_pct": round(100*(np.exp(f1.params["step"])-1), 1), "rat_9_11_p": round(float(f1.pvalues["step"]), 4), "rat_9_11_R2": round(float(f1.rsquared), 3),
        "rat_0_2_pct": round(100*(np.exp(f2.params["step"])-1), 1), "rat_0_2_p": round(float(f2.pvalues["step"]), 4), "rat_0_2_R2": round(float(f2.rsquared), 3),
    })
pl_df = pd.DataFrame(pl_rows)
pl_df.to_csv(OUT / "japan_2013_placebo_years.csv", index=False)
print(pl_df.to_string(index=False))

# 4. Panel Difference-in-Differences (age_bin x year, 8 infant 3-month age bins x 15 years = 120 cells!)
# Treatment = age_bin == "r_3_5m" x post_2013, controlling for age_bin FE + year FE + age-specific linear trend!
panel = []
for _, r in pre_cov.iterrows():
    for ab in ["r_0_2m", "r_3_5m", "r_6_8m", "r_9_11m", "r_12_14m", "r_15_17m", "r_18_20m", "r_21_23m"]:
        panel.append({
            "year": int(r["year"]), "t": r["t"], "age_bin": ab,
            "is_3_5m": int(ab == "r_3_5m"), "step": r["step"],
            "treat_x_post": int(ab == "r_3_5m") * r["step"],
            "log_rate": np.log(r[ab]),
        })
pdf = pd.DataFrame(panel)
# Model A: Age FE + Year FE + treat_x_post
XA = pd.concat([pdf[["treat_x_post"]], pd.get_dummies(pdf["age_bin"], drop_first=True, dtype=float),
                pd.get_dummies(pdf["year"], drop_first=True, dtype=float)], axis=1)
fA = sm.OLS(pdf["log_rate"], sm.add_constant(XA)).fit(cov_type="HC3")
# Model B: Age FE + Year FE + Age-specific linear trends + treat_x_post (ultra-strict!)
trend_cols = pd.DataFrame({f"t_{ab}": pdf["t"] * (pdf["age_bin"] == ab).astype(float)
                           for ab in ["r_0_2m", "r_3_5m", "r_6_8m", "r_9_11m", "r_12_14m", "r_15_17m", "r_18_20m"]})
XB = pd.concat([XA, trend_cols], axis=1)
fB = sm.OLS(pdf["log_rate"], sm.add_constant(XB)).fit(cov_type="HC3")
print("\n=== 4. PANEL DIFFERENCE-IN-DIFFERENCES (8 INFANT AGE BINS x 15 YEARS = 120 CELLS) ===")
print(f"  Model A (Age FE + Year FE):                3-5m x post2013 = {100*(np.exp(fA.params['treat_x_post'])-1):+.2f}% (t={fA.tvalues['treat_x_post']:.2f}, HC3 p={fA.pvalues['treat_x_post']:.3e})")
print(f"  Model B (+ Age-specific linear trends!!):  3-5m x post2013 = {100*(np.exp(fB.params['treat_x_post'])-1):+.2f}% (t={fB.tvalues['treat_x_post']:.2f}, HC3 p={fB.pvalues['treat_x_post']:.3e})")
