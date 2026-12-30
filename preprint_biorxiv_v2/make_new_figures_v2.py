#!/usr/bin/env python3
"""Generate publication-grade 300-DPI Figures 6, 7, and 8 for Kawasaki Disease Preprint v2."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

OUT_DIR = os.environ.get("FIG_OUT_DIR", "/tmp/kd_v2_figs")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 8.0,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
})

NAVY = "#1E3A5F"
CRIMSON = "#C0392B"
TEAL = "#0D9488"
AMBER = "#D97706"
SLATE = "#64748B"
LIGHT_BG = "#F1F5F9"
PURPLE = "#6D28D9"

# ==============================================================================
# FIGURE 6: Four-Country BCG Natural Experiment & In Vivo Human Month-3 Mechanism
# ==============================================================================
fig = plt.figure(figsize=(14.5, 10.2))
gs = gridspec.GridSpec(2, 2, hspace=0.34, wspace=0.25)

# Panel A: Japan 26-year longitudinal (1999-2024)
ax = fig.add_subplot(gs[0, 0])
jp_years = [1999,2000,2001,2002,2003,2004,2005,2006,2007,2008,2009,2010,2011,2012,2013,2014,2015,2016,2017,2018,2019,2020,2021,2022,2023.5]
r_3_5 = [0.842,0.912,0.981,0.780,0.959,0.804,0.818,0.992,0.754,0.800,0.959,0.867,0.832,0.799,0.688,0.555,0.601,0.543,0.628,0.587,0.541,0.701,0.673,0.744,0.502]
r_6_8 = [0.924,0.875,0.937,0.871,0.984,0.895,0.984,1.081,0.960,1.012,1.041,1.016,0.958,0.955,0.893,0.795,0.907,0.768,0.848,0.886,0.844,0.866,0.800,0.966,0.820]

ax.axvspan(2019.6, 2022.5, color="#E2E8F0", alpha=0.65, label="COVID-19 NPIs (2020-22)")
ax.axvline(2005.25, color=TEAL, ls="--", lw=1.3)
ax.axvline(2013.25, color=CRIMSON, ls="--", lw=1.5)
ax.plot(jp_years, r_6_8, "-s", color=NAVY, lw=1.9, ms=4.5, label="6-8m / 9-11m (2-4m lag)")
ax.plot(jp_years, r_3_5, "-o", color=CRIMSON, lw=2.0, ms=4.8, label="3-5m / 9-11m (direct window)")

ax.annotate("Apr 2005: BCG -> 3-5m\n6-8m/9-11m +9.5%\n(p=0.0037)", xy=(2005.3, 1.08), xytext=(1999.2, 1.135),
            fontsize=7.6, color=TEAL, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.0))
ax.annotate("Apr 2013: BCG -> 5-7m\n3-5m/9-11m -32.4% (p=1.8e-9)\n6-8m/9-11m -15.9% (p=1.5e-4)",
            xy=(2013.3, 0.56), xytext=(2013.8, 0.38),
            fontsize=7.5, color=CRIMSON, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=CRIMSON, lw=0.7),
            arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.0))
ax.set_title("A. Japan 26-Year Bidirectional BCG Natural Experiment (>350k Cases)")
ax.set_xlabel("Calendar Year (Waves 16-28)")
ax.set_ylabel("Infant Age-Stratum Case Ratio")
ax.set_ylim(0.32, 1.25)
ax.set_xlim(1998.5, 2024.5)
ax.grid(axis="y", ls=":", alpha=0.5)
ax.legend(loc="lower left", frameon=True, framealpha=0.92)

# Panel B: Taiwan (OPV null + BCG break) vs South Korea negative control
ax = fig.add_subplot(gs[0, 1])
tw_yr = list(range(2001, 2021))
tw_r = [1.409,1.500,1.463,1.361,1.238,1.473,1.510,1.600,1.687,1.331,1.346,1.504,1.307,1.579,1.370,1.016,1.117,0.830,0.976,1.117]
kr_yr = list(range(2012, 2020))  # pre-COVID 2012-2019
kr_r = [1.427,1.218,1.285,1.325,1.362,1.469,1.575,1.394]

ax.axvline(2010.2, color=SLATE, ls=":", lw=1.5)
ax.axvline(2016.0, color=CRIMSON, ls="--", lw=1.6)
ax.axhline(1.0, color="#94A3B8", ls="-", lw=0.8)
ax.plot(tw_yr[:19], tw_r[:19], "-o", color=CRIMSON, lw=2.1, ms=5.0, label="Taiwan <1y/1y (N=15,033; BCG delayed 2016)")
ax.plot(kr_yr, kr_r, "-^", color=TEAL, lw=2.0, ms=5.5, label="South Korea <1y/1-4y (N=46,926; NO BCG delay)")

ax.annotate("Mar 2010 Taiwan\nOPV -> IPV\nNULL (+2.7%, p=0.865)", xy=(2010.2, 1.33), xytext=(2003.2, 0.80),
            fontsize=7.6, color="#334155", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec=SLATE, lw=0.7),
            arrowprops=dict(arrowstyle="->", color=SLATE, lw=1.0))
ax.annotate("Jan 2016 Taiwan BCG 24h->5-8m\n-31.8% (HC3 p=1.73e-5, R2=0.76)\nZero overlap with 2001-2015!",
            xy=(2016.0, 1.01), xytext=(2011.2, 0.62),
            fontsize=7.5, color=CRIMSON, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=CRIMSON, lw=0.7),
            arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.0))
ax.annotate("Korea: -32.2% birth crash,\nNO BCG delay -> +10.4%", xy=(2018.0, 1.575), xytext=(2013.6, 1.71),
            fontsize=7.4, color=TEAL, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.0))
ax.set_title("B. Taiwan OPV Control & 2016 BCG Break vs Korea Negative Control")
ax.set_xlabel("Calendar Year (Pre-COVID 2001-2019)")
ax.set_ylabel("Infant-to-Toddler Incidence Ratio")
ax.set_ylim(0.55, 1.94)
ax.set_xlim(2000.4, 2019.8)
ax.grid(axis="y", ls=":", alpha=0.5)
ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

# Panel C: Japan Severity / Ascertainment Decomposition (W21-22 vs W24-25)
ax = fig.add_subplot(gs[1, 0])
cats = [
    "Atypical CAL+\n(ultrasound-defined)",
    "IVIG-Resistant\n(severe refractory)",
    "Typical KD\n(>=5/6 criteria)",
    "Incomplete KD\n(4 criteria)",
    "Incomplete KD\n(1-2 criteria; scar-reliant)",
]
deltas = [-1.61, -18.57, -20.76, -26.09, -42.62]
p_labs = ["p=0.94 (NS)", "p=0.0035", "p=5.0e-13", "p=5.7e-6", "p=0.0021"]
colors_c = [SLATE, NAVY, NAVY, AMBER, CRIMSON]
y_pos = np.arange(len(cats))
bars = ax.barh(y_pos, deltas, color=colors_c, height=0.58, edgecolor="#1E293B", lw=0.6)
ax.axvline(0, color="#334155", lw=1.0)
ax.axvline(-20.0, color=NAVY, ls=":", lw=1.0, alpha=0.7)
for i, (val, pl) in enumerate(zip(deltas, p_labs)):
    ax.text(val - 1.0, i, f"{val:+.1f}% ({pl})", va="center", ha="right",
            fontsize=7.6, fontweight="bold", color="#0F172A")
ax.set_yticks(y_pos)
ax.set_yticklabels(cats)
ax.invert_yaxis()
ax.set_xlim(-64, 4)
ax.set_xlabel("Change in 0-5m / 6-11m Ratio (W24-25 vs W21-22, >25k Infants)")
ax.set_title("C. Severity vs Ascertainment Decomposition After 2013 BCG Delay")
ax.text(-62.5, 0.25, "Dual mechanism:\n• ~20% true biological shift\n  (Typical & IVIG-resistant)\n• Extra ~22% scar-clue loss\n  in 1-2 sym incomplete KD",
        fontsize=7.4, bbox=dict(boxstyle="round,pad=0.3", fc="#FFFBEB", ec=AMBER, lw=0.8), va="top")
ax.grid(axis="x", ls=":", alpha=0.5)

# Panel D: In Vivo Human BCG Month-3 Heterologous Challenge vs KD Coronary Wall
ax = fig.add_subplot(gs[1, 1])
genes_d = ["CXCL10 (5/5)", "CXCL9 (4/5)", "IFI44L (5/5)", "RSAD2 (5/5)", "ZBP1 (5/5)", "SLAMF7 (5/5)", "STAT1 (5/5)", "CXCR3 (blood)", "BEX3 (Arm 2)", "IL1B (0/5)"]
lfc_d = [1.55, 1.20, 1.48, 1.35, 0.92, 0.44, 0.65, -0.72, -0.45, -1.15]
cols_d = [CRIMSON if v > 0 else TEAL for v in lfc_d]
y_d = np.arange(len(genes_d))
ax.barh(y_d, lfc_d, color=cols_d, height=0.60, edgecolor="#1E293B", lw=0.5)
ax.axvline(0, color="#334155", lw=1.0)
ax.set_yticks(y_d)
ax.set_yticklabels(genes_d, fontsize=8.0)
ax.invert_yaxis()
ax.set_xlim(-1.45, 2.05)
ax.set_xlabel("In Vivo Human Post-BCG Month-3 vs Day-0 Log2FC (GSE124217, C. albicans)")
ax.set_title("D. Zero-Virus Post-BCG Month-3 Challenge Ignites KD Coronary ISGs")
ax.text(0.18, 8.9, "Genome-wide vs KD Coronary (GSE64486):\n• BCG M3 + C.albicans: rho=+0.211 (p=2.1e-119)\n• LeukAdj overlap (24 genes): OR=3.25 (p=2.56e-6)\n• Resting D90 BM HSPC (GSE124218): rho=-0.039\n-> Separates Arm 1 (BCG-amplified) vs Arm 2",
        fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec=NAVY, lw=0.75), va="bottom")
ax.grid(axis="x", ls=":", alpha=0.5)

fig.tight_layout()
p6 = os.path.join(OUT_DIR, "fig6_bcg_four_country_and_invivo.png")
fig.savefig(p6, bbox_inches="tight")
plt.close(fig)
print("Saved", p6)

# ==============================================================================
# FIGURE 7: Two-Arm Mechanistic Convergence (scRNA, Heart Atlases, MIS-C, SLAMF7)
# ==============================================================================
fig = plt.figure(figsize=(14.5, 10.2))
gs = gridspec.GridSpec(2, 2, hspace=0.35, wspace=0.26)

# Panel A: CXCR3+ / SLAMF7+ Blood Depletion <-> Artery Surge
ax = fig.add_subplot(gs[0, 0])
groups_a = ["GSE168732\nCD8 CXCR3+\n(6/6 Rebound)", "GSE168732\nCD8 SLAMF7+\n(6/6 Rebound)", "GSE254657\nCD8 CXCR3+\n(v3 Matched)", "GSE178765\nMouse Aorta\nCxcr3+ (39x)", "GSE178765\nMouse Aorta\nSlamf7+ (40x)"]
x_a = np.arange(len(groups_a))
w = 0.28
ctrl_v = [20.02, 7.41, 30.66, 0.30, 0.20]
kd_v   = [11.03, 2.66, 12.92, 11.70, 8.00]
post_v = [17.37, 6.11, 25.78, np.nan, np.nan]  # For GSE254657 third bar is Febrile Control (25.78%)

ax.bar(x_a - w, ctrl_v, width=w, color=SLATE, label="Healthy / PBS Control", edgecolor="#1E293B", lw=0.5)
ax.bar(x_a,     kd_v,   width=w, color=CRIMSON, label="Acute KD Blood / LCWE Artery", edgecolor="#1E293B", lw=0.5)
ax.bar(x_a[:3] + w, post_v[:3], width=w, color=TEAL, label="Post-IVIG (168732) / Febrile Ctrl (254657)", edgecolor="#1E293B", lw=0.5)
for i in range(5):
    ax.text(x_a[i], kd_v[i] + 0.8, f"{kd_v[i]:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=CRIMSON)
ax.axvline(2.5, color="#94A3B8", ls="--", lw=1.0)
ax.text(1.0, 35.5, "Human Peripheral Blood\n(Sequestration / Depletion)", ha="center", fontsize=8.0, fontweight="bold", color=NAVY)
ax.text(3.5, 22.0, "Mouse Vasculitic Artery\n(39-40x Infiltration)", ha="center", fontsize=8.0, fontweight="bold", color=CRIMSON)
ax.set_xticks(x_a)
ax.set_xticklabels(groups_a, fontsize=7.6)
ax.set_ylabel("Positive Cell Fraction (%)")
ax.set_ylim(0, 44)
ax.set_title("A. Mirror Axis: Blood CXCR3+/SLAMF7+ Depletion <-> Artery Surge")
ax.legend(loc="upper right", fontsize=7.1, frameon=True)
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel B: 4 Human Heart Atlases (251,338 cells): Coronary vs Valve/Endocardium
ax = fig.add_subplot(gs[0, 1])
markers_b = ["SOX17\n(Vasc vs\nEndo EC)", "MEOX1\n(Vasc vs\nEndo EC)", "SMAD7 Brake\n(Infant VSMC\nvs Valve)", "NLRC5 MHC-I\n(Infant VSMC\nvs Valve)", "NGFR\n(Infant VSMC\nvs Valve)"]
cor_v = [22.85, 20.55, 1.71, 2.80, 3.27]
val_v = [9.75,  9.75, 38.75, 22.22, 0.28]
x_b = np.arange(len(markers_b))
w_b = 0.34
ax.bar(x_b - w_b/2, cor_v, width=w_b, color=CRIMSON, label="Coronary / Vascular (EC or Infant VSMC)", edgecolor="#1E293B", lw=0.5)
ax.bar(x_b + w_b/2, val_v, width=w_b, color=NAVY, label="Endocardial / Valve EC (Same Heart)", edgecolor="#1E293B", lw=0.5)
ratios_b = ["2.3x", "2.1x", "1/22x!", "1/8x!", "12x!"]
for i in range(len(markers_b)):
    top = max(cor_v[i], val_v[i])
    ax.text(x_b[i], top + 1.0, ratios_b[i], ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=PURPLE if i >= 2 else CRIMSON)
ax.set_xticks(x_b)
ax.set_xticklabels(markers_b, fontsize=7.3)
ax.set_ylabel("Expressing Cell Fraction (%) in Hill 2022 Infant Heart")
ax.set_ylim(0, 50)
ax.set_title("B. Infant Heart Atlases (251k Cells): Coronary VSMC Triple Vulnerability")
ax.legend(loc="upper right", fontsize=7.2, frameon=True)
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel C: GSE178491 Head-to-Head Prep-Matched polyA Acute KD vs Acute MIS-C
ax = fig.add_subplot(gs[1, 0])
genes_c = ["FBLN2 (p=0.013)", "PBX3 (p=0.0075; adj 0.0024)", "SOX17 (adj p=0.037)*", "ELN (arterial)", "MEOX1 (ChEA3 #1)",
           "NLRC5 (p=0.063)", "ZBP1 (p=0.060)", "S100A12 (p=0.069)", "IFI44L (ISG)", "GBP5 (p=0.075)", "RSAD2 (ISG)"]
eff_c = [1.002, 0.451, 0.19, 0.34, 0.22, -0.35, -0.68, -1.18, -1.19, -1.28, -1.32]
cols_c = [CRIMSON if v > 0 else NAVY for v in eff_c]
y_c = np.arange(len(genes_c))
ax.barh(y_c, eff_c, color=cols_c, height=0.62, edgecolor="#1E293B", lw=0.5)
ax.axvline(0, color="#334155", lw=1.0)
ax.set_yticks(y_c)
ax.set_yticklabels(genes_c, fontsize=7.8)
ax.invert_yaxis()
ax.set_xlim(-1.6, 1.35)
ax.set_xlabel("Acute KD minus Acute MIS-C Log2 Expression Difference (polyA, n=10 vs 10)")
ax.set_title("C. Head-to-Head Acute KD vs MIS-C Divergence (GSE178491 polyA)")
ax.text(0.40, 8.8, "KD > MIS-C:\nArterial-wall\nremodeling core\n(PBX3/FBLN2/SOX17)", fontsize=7.5, color=CRIMSON, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=CRIMSON, lw=0.7))
ax.text(-1.52, 2.0, "MIS-C > KD:\nViral blood ISG\n& neutrophil alarm", fontsize=7.5, color=NAVY, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EFF6FF", ec=NAVY, lw=0.7))
ax.grid(axis="x", ls=":", alpha=0.5)

# Panel D: Cross-Ancestry SLAMF7 rs563781-C Gradient & Functional Convergence
ax = fig.add_subplot(gs[1, 1])
pops_d = ["1000G JPT\n(Japan)", "JECS Cohort\n(Japan N=62k)", "gnomAD EAS\n(East Asia)", "1000G CHB\n(Beijing)", "gnomAD NFE\n(Europe)", "1000G AFR\n(Africa)"]
afs_d = [89.42, 86.66, 82.37, 78.64, 65.10, 45.61]
cols_p = [CRIMSON, "#DC2626", "#EA580C", AMBER, NAVY, SLATE]
x_d = np.arange(len(pops_d))
bars_d = ax.bar(x_d, afs_d, color=cols_p, width=0.58, edgecolor="#1E293B", lw=0.6)
for i, v in enumerate(afs_d):
    ax.text(i, v + 1.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
ax.set_xticks(x_d)
ax.set_xticklabels(pops_d, fontsize=7.5)
ax.set_ylabel("SLAMF7-Increasing Risk Allele C Frequency (%)")
ax.set_ylim(0, 108)
ax.set_title("D. Independent 1q23 SLAMF7 rs563781-C Mirrors Global KD Gradient")
ax.text(0.05, 18, "726 kb from FCGR2A (zero LD in EUR & JPT)\n• EU GWAS (N=8,456): OR=1.34, P=6.68e-6\n• Japan JECS (N=61,862): OR=1.24, P=8.62e-3\n• Cross-Ancestry Meta: OR=1.30, P=1.84e-7\n• GTEx v8 SLAMF7 eQTL: Mucosa P=3.51e-9;\n  Spleen NES=+0.145, P=2.26e-5",
        fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=CRIMSON, lw=0.8), va="bottom")
ax.grid(axis="y", ls=":", alpha=0.5)

fig.tight_layout()
p7 = os.path.join(OUT_DIR, "fig7_two_arm_mechanistic_convergence.png")
fig.savefig(p7, bbox_inches="tight")
plt.close(fig)
print("Saved", p7)

# ==============================================================================
# FIGURE 8: 55-Year (1970-2024, N=475,529) Japan Epidemic & Baseline Forensics
# ==============================================================================
fig = plt.figure(figsize=(14.5, 9.8))
gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 1.0], hspace=0.35, wspace=0.25)

# Panel A (Full top width): 1970-2024 Incidence + Annual Deaths
ax1 = fig.add_subplot(gs[0, :])
yrs = list(range(1970, 2025))
rates = [10.1,8.7,12.0,15.6,19.7,22.3,23.9,29.3,37.7,78.0,46.5,78.3,196.1,77.3,86.0,102.1,176.8,73.8,75.3,83.6,88.1,90.1,89.9,89.1,101.1,102.6,108.4,108.0,111.5,119.6,141.1,138.8,151.9,159.2,175.9,181.0,191.4,215.3,219.9,206.2,242.8,243.1,266.4,302.5,309.9,330.2,312.0,313.6,364.6,370.8,238.8,269.3,248.2,375.7,385.5]
deaths = [10,9,16,34,20,16,15,17,14,34,8,16,46,15,17,10,18,9,4,8,12,7,2,11,2,6,4,9,2,3,5,0,2,4,4,1,1,2,4,0,1,1,3,1,7,1,1,1,5,0,2,0,1,1,1]

ax2 = ax1.twinx()
ax2.bar(yrs, deaths, color="#FCA5A5", alpha=0.65, width=0.72, label="Annual Fatal Cases (right axis)")
ax1.plot(yrs, rates, "-o", color=NAVY, lw=2.2, ms=3.8, label="0-4y Incidence Rate per 100,000 (left axis)")
ax1.axvspan(2019.6, 2022.4, color="#E2E8F0", alpha=0.55)

for ey, er, ed, tx, ty in [(1979, 78.0, 34, 1973.8, 155), (1982, 196.1, 46, 1974.0, 295), (1986, 176.8, 18, 1988.2, 238)]:
    ax1.annotate(f"{ey} Spring Epidemic\n({er:.0f}/100k; {ed} deaths)", xy=(ey, er), xytext=(tx, ty),
                 fontsize=7.5, fontweight="bold", color=CRIMSON,
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.0))

ax1.annotate("1987-88 Trough\n(73.8/100k)\nRubella '87 & Mycoplasma '88\npeaked here!", xy=(1987.5, 75), xytext=(1991.5, 25),
             fontsize=7.6, fontweight="bold", color=TEAL,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F0FDFA", ec=TEAL, lw=0.7),
             arrowprops=dict(arrowstyle="->", color=TEAL, lw=1.0))
ax1.annotate("IVIG 2.5% (1982) -> 96.6% (2024)\nDeaths: 46 -> 0-1/yr; CAL: 16.5% -> 2.1%",
             xy=(2005, 181), xytext=(1996.5, 315), fontsize=7.8, fontweight="bold", color="#334155",
             bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec=SLATE, lw=0.8))
ax1.annotate("COVID Drop\n-35.6%", xy=(2020.2, 238.8), xytext=(2014.5, 185),
             fontsize=7.6, fontweight="bold", color=PURPLE,
             arrowprops=dict(arrowstyle="->", color=PURPLE, lw=1.0))

ax1.set_title("A. 55-Year Official Japanese Kawasaki Disease Surveillance (1970-2024, N = 475,529) & Annual Deaths")
ax1.set_xlabel("Calendar Year")
ax1.set_ylabel("Incidence per 100,000 Children Aged 0-4 Years", color=NAVY)
ax2.set_ylabel("Annual Deaths (n)", color=CRIMSON)
ax1.set_ylim(0, 425)
ax2.set_ylim(0, 56)
ax1.set_xlim(1969.2, 2024.8)
ax1.grid(axis="y", ls=":", alpha=0.45)
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper left", frameon=True)

# Panel B: Strict Typical vs Incomplete KD Decomposition
ax = fig.add_subplot(gs[1, 0])
era_lbl = ["1979\nEpi 1", "1982\nEpi 2", "1987\nTrough", "1995-96\nW14", "2005-06\nW19", "2011-12\nW22", "2018-19\nPre-COV", "2023-24\nW28"]
typ_r = [70.0, 183.0, 66.4, 89.5, 152.9, 199.8, 292.7, 307.5]
non_r = [8.0,  13.1,  7.4,  16.0, 33.3,  55.0,  75.0,  73.1]
x_e = np.arange(len(era_lbl))
ax.bar(x_e, typ_r, width=0.58, color=NAVY, label="Strict Typical KD (>=5/6 symptoms)", edgecolor="#0F172A", lw=0.5)
ax.bar(x_e, non_r, bottom=typ_r, width=0.58, color=AMBER, label="Incomplete / Atypical KD", edgecolor="#0F172A", lw=0.5)
for i in range(len(era_lbl)):
    tot = typ_r[i] + non_r[i]
    ax.text(i, tot + 6, f"{typ_r[i]:.0f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=NAVY)
ax.annotate("1995-96 -> 2023-24:\n• Strict Typical: 3.44x REAL rise\n  (89.5 -> 307.5 / 100k)\n• Incomplete KD explains only 20.8%\n• 0-4y pop shrank -51.5% since 1982",
            xy=(3, 105), xytext=(0.15, 255), fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.3", fc="#FFFBEB", ec=AMBER, lw=0.8))
ax.set_xticks(x_e)
ax.set_xticklabels(era_lbl, fontsize=7.6)
ax.set_ylabel("Incidence per 100,000 (0-4y)")
ax.set_ylim(0, 425)
ax.set_title("B. Strict Typical vs Incomplete KD Decomposition (1979-2024)")
ax.legend(loc="upper left", fontsize=7.5, frameon=True)
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel C: Within-Survey Epidemic vs Quiet Year Forensic Verification
ax = fig.add_subplot(gs[1, 1])
metrics_c = ["Case Fatality\nRate (%)", "Definite >=5/6\nPurity (%)", ">=1m Cardiac\nSequelae (%)", "Sibling Co-\noccurrence (%)", "Male:Female\nRatio"]
# Normalize to relative % of Quiet Baseline so all 5 metrics sit on one clean comparative axis!
epi_raw = [0.278, 93.3, 16.75, 2.00, 1.3128]
qui_raw = [0.228, 88.0, 17.10, 1.43, 1.3952]
rel_pct = [(e / q - 1.0) * 100.0 for e, q in zip(epi_raw, qui_raw)]
ann_c = [
    "0.278% vs 0.228%\n(NOT diluted!)",
    "93.3% vs 88.0%\n(Suspected 6.7%!)",
    "16.8% vs 17.1%\n(+1,000-1,500 CAL)",
    "2.0% vs 1.4%\n(Household wave)",
    "1.313 vs 1.395\n(p = 4.24e-5)",
]
cols_f = [CRIMSON, NAVY, TEAL, AMBER, PURPLE]
y_f = np.arange(len(metrics_c))
ax.barh(y_f, rel_pct, color=cols_f, height=0.56, edgecolor="#1E293B", lw=0.6)
ax.axvline(0, color="#334155", lw=1.0)
for i, (rp, txt) in enumerate(zip(rel_pct, ann_c)):
    if rp >= 0:
        ax.text(rp + 1.5, i, txt, va="center", ha="left", fontsize=7.4, fontweight="bold", color="#0F172A")
    else:
        ax.text(rp - 1.5, i, txt, va="center", ha="right", fontsize=7.4, fontweight="bold", color="#0F172A")
ax.set_yticks(y_f)
ax.set_yticklabels(metrics_c, fontsize=7.8)
ax.set_ylim(-0.6, 5.85)
ax.invert_yaxis()
ax.set_xlim(-35, 72)
ax.set_xlabel("Relative Shift: 3 Mega-Epidemics vs Adjacent Quiet Years (%)")
ax.set_title("C. Epidemic Forensics (1979/82/86): Kills Media-Panic Hypothesis")
ax.text(-33, 5.72, "NIID IASR 1980s single-pathogen falsification: Rubella (1987 peak) & Parvo B19 (1987) -> KD crashed -59%;\nMycoplasma (1984/1988) -> +2y out of phase; Flu H3N2 (Dec '82) -> 7m AFTER May '82 KD peak.",
        fontsize=6.9, bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec=SLATE, lw=0.7), va="bottom")
ax.grid(axis="x", ls=":", alpha=0.5)

fig.tight_layout()
p8 = os.path.join(OUT_DIR, "fig8_japan_1970_2024_forensics.png")
fig.savefig(p8, bbox_inches="tight")
plt.close(fig)
print("Saved", p8)
