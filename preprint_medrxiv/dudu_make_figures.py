#!/usr/bin/env python3
"""Generate 5 publication-grade multi-panel figures covering the COMPLETE Kawasaki Disease study
(M1 Genetics -> M2/M4 Epidemiology -> M3 Blood Omics -> M5/BlindSpots/M7 10-Project Sequencing ->
Host04-06 Surveys -> M6 5-Atlas Heart Development) with all host06 precision guardrails applied.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

OUT = Path("/home/dmin/kawasaki/preprint_figs")
OUT.mkdir(parents=True, exist_ok=True)
M6 = Path("/home/dmin/kawasaki/m6_heart/out")
M7G = Path("/home/dmin/kawasaki/m7_hitandrun/gse168732/out")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "legend.fontsize": 7.8,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

NAVY = "#0072B2"
RED = "#D55E00"
TEAL = "#009E73"
AMBER = "#E69F00"
SKY = "#56B4E9"
GRAY = "#6B7280"
DARK = "#1F2937"


def make_fig1_epi_gen_blood():
    """NEW Fig 1: Complete M1-M4 + host06 Overview (Epidemiology, Genetics, Blood Transcriptomics)."""
    fig = plt.figure(figsize=(14.2, 9.8))
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.46)

    # Panel A: COVID-19 Age-Specific Shift (Japan & Korea 2020 drop + Japan 2023-24 vs 2019 overshoot)
    ax = fig.add_subplot(gs[0, 0])
    ages = ["0y", "1y", "2y", "3y", "4y", "5–9y"]
    overshoot = [0.8966, 0.9716, 0.9200, 1.124, 1.091, 1.266]
    drop2020 = [1 - 0.2826, 1 - 0.3636, 1 - 0.4072, 1 - 0.3624, 1 - 0.3543, 1 - 0.3662]
    x = np.arange(len(ages))
    w = 0.36
    ax.bar(x - w/2, drop2020, width=w, color=SKY, label="2020 vs 2019 Ratio (COVID-19 Drop)")
    ax.bar(x + w/2, overshoot, width=w, color=[NAVY if v < 1.0 else RED for v in overshoot],
           label="2023–24 vs 2019 Ratio (Red ≥ 1.0)")
    ax.axhline(1.0, color=DARK, linestyle="--", linewidth=1.0)
    for i, v in enumerate(overshoot):
        ax.text(x[i] + w/2, v + 0.03, f"{v:.2f}×", ha="center", fontsize=7.5,
                fontweight="bold", color=RED if v >= 1.0 else NAVY)
    ax.set_xticks(x); ax.set_xticklabels(ages)
    ax.set_ylabel("Incidence Ratio Relative to 2019 Baseline")
    ax.set_ylim(0, 1.88)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2)
    box = (
        "Cross-Country 2020 Drop (<1y vs 1–4y):\n"
        "• Japan: −28.3% vs −37.5%\n"
        "• Korea: −20.7% vs −50.4%\n"
        "• 47-pref. 2020–22: 0.701× -> 2023–24: 1.002×"
    )
    ax.text(0.98, 0.98, box, transform=ax.transAxes, va="top", ha="right", fontsize=6.9,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_title("A. M2/M4 Epidemiology: COVID-19 Drop & Age Overshoot", loc="left", pad=8)

    # Panel B: 47-Prefecture TWFE (0/19 pathogens) & 22-Year Regional Contrast (host06)
    ax = fig.add_subplot(gs[0, 1])
    comps = [
        "Okinawa / Kinki (6)",
        "Okinawa / Rest (45)",
        "Tohoku (6) / Kinki (6)",
        "6 High-JAS / Other 39",
        "Within-Region Perm.",
    ][::-1]
    ratios = [0.584, 0.636, 0.826, 0.866, 0.891][::-1]
    notes = ["0/22 yrs >1", "0/22 yrs >1", "0/22 yrs >1", "0/22 yrs >1", "perm p=0.470"][::-1]
    y = np.arange(len(comps))
    ax.barh(y, ratios, color=[GRAY, NAVY, NAVY, RED, RED], alpha=0.82, height=0.58)
    ax.axvline(1.0, color=DARK, linestyle="--", linewidth=1.0)
    for i, (r, nt) in enumerate(zip(ratios, notes)):
        ax.text(r + 0.02, i, f"{r:.3f}× ({nt})", va="center", fontsize=7.5, color=DARK)
    ax.set_yticks(y); ax.set_yticklabels(comps, fontsize=7.8)
    ax.set_xlabel("22-Year (2003–2024) Reporting Rate Ratio (0–4y per 100k)")
    ax.set_xlim(0, 1.52); ax.set_ylim(-1.95, 4.65)
    ax.text(0.50, 0.04, "47-Prefecture × 19 IDWR Pathogens TWFE (2019–24):\n0 / 19 primary coefficients FDR-significant (min q = 0.960) | 2023–24 rebound: 0 / 18 FDR",
            transform=ax.transAxes, va="bottom", ha="center", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF7ED", edgecolor="#FDBA74"))
    ax.set_title("B. 47-Prefecture Pathogen TWFE Null & 22-Year Regional Contrast", loc="left", pad=8)

    # Panel C: M1/Host05 Genetics (MR, Coloc, EUR-EUR Block Replication, Hawaii 15x Ancestry Gap)
    ax = fig.add_subplot(gs[1, 0])
    labels = [
        "Hawaii Japanese vs White\nObserved Incidence Gap",
        "6 Known GWAS Loci\n(Simplified Max Upper Bound)",
        "6 Known GWAS Loci\n(Shared-Effect Scenario)",
        "ORAI1 rs3741596 Alone\n(Max Weight Ratio)",
    ][::-1]
    vals = [15.0, 4.072, 1.152, 1.071][::-1]
    cols = [RED, AMBER, NAVY, SKY][::-1]
    y = np.arange(len(labels))
    ax.barh(y, vals, color=cols, alpha=0.88, height=0.56)
    ax.axvline(1.0, color=DARK, linestyle="--", linewidth=0.9)
    for i, v in enumerate(vals):
        ax.text(v + 0.25, i, f"{v:.2f}×", va="center", fontsize=8.4, fontweight="bold", color=cols[i])
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlabel("Relative Risk / Incidence Ratio")
    ax.set_xlim(0, 17.8)
    gbox = (
        "M1 & Host05 Genetic Audits:\n"
        "• 2-Sample MR (6 traits -> EUR KD): 0 / 6 FDR (min q=0.128)\n"
        "  (3/12 negative-control BMD tests raw p<0.05)\n"
        "• eQTL/pQTL Colocalization: 0 / 42 PP.H4>0.8 (max 0.180)\n"
        "• EUR-EUR 2-Mb block sign-flip (132k SNPs): Holm p=0.753"
    )
    ax.text(0.98, 0.06, gbox, transform=ax.transAxes, va="bottom", ha="right", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_title("C. M1/Host05 Genetics: MR/Coloc Null & Unexplained 15× Gap", loc="left", pad=8)

    # Panel D: M3 Blood Transcriptomics — Activating FcγR/FCGR2B Attenuation & IL-1 Non-Specificity
    ax = fig.add_subplot(gs[1, 1])
    contrasts = [
        "GSE255555\nKD vs MIS-C",
        "GSE255555\nKD vs Viral",
        "GSE73461\nKD vs Viral",
        "GSE73461\nKD vs Bacterial",
    ]
    raw_b = [0.755, 0.539, 0.526, 0.432]
    adj_b = [0.143, -0.158, -0.008, 0.172]
    x = np.arange(len(contrasts))
    w = 0.35
    ax.bar(x - w/2, raw_b, width=w, color=RED, label="Unadjusted OLS β (all raw p < 0.005)")
    ax.bar(x + w/2, adj_b, width=w, color=NAVY, label="Myeloid/Neutrophil-Adjusted β (0/4 FDR)")
    ax.axhline(0.0, color=DARK, linewidth=0.9)
    for i in range(len(contrasts)):
        ax.text(x[i] + w/2, adj_b[i] + (0.03 if adj_b[i]>=0 else -0.065), f"NS\n({adj_b[i]:+.2f})",
                ha="center", fontsize=7.2, color=NAVY, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(contrasts, fontsize=7.8)
    ax.set_ylabel("Activating FcγR − FCGR2B Log-Ratio β")
    ax.set_ylim(-0.32, 1.38)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2)
    ax.text(0.98, 0.98, "M3 Additional Audits:\n• IL-1 vs Infections: AUC 0.40–0.51\n• GSE73463 = GSE63881 (cos 0.959)\n• Age×CAL plasma: q=0.019 -> 0.075",
            transform=ax.transAxes, va="top", ha="right", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF2F2", edgecolor="#FCA5A5"))
    ax.set_title("D. M3 Blood Transcriptomics: FcγR Cell-Composition Attenuation", loc="left", pad=8)

    fig.savefig(OUT / "fig1_epi_gen_blood.png")
    plt.close(fig)
    print("Saved fig1_epi_gen_blood.png")


def make_fig2_pathogen_herv_map():
    """Fig 2 (updated from old Fig 1 with host06 fixes!): 10 Projects (11 Compartment Datasets)."""
    fig = plt.figure(figsize=(13.6, 9.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.18, 1.0], hspace=0.38, wspace=0.30)

    # Panel A: Clean Status Matrix (NO misleading uniform bar lengths!)
    ax = fig.add_subplot(gs[0, 0])
    ax.axis("off")
    ax.set_xlim(0, 11.4); ax.set_ylim(-1.1, 12.2)
    rows = [
        ("GSE178491", "Blood RNA (14v14)", "EBV, HHV-6B", "0 / 150 sp; 0 RdRp"),
        ("GSE64486", "Coronary FFPE (8v7)", "Polyclonal IgG/IgA", "0 / 277 sp; 0 viral"),
        ("DRP006594", "Serum DNA/RNA (36)", "EIAV = RT plasmid*", "0 causal hits"),
        ("SRP229553", "Plasma DNA/RNA (14)", "HAdV-C 8kb frag*", "0 recurring RNA"),
        ("DRP000446", "Throat + LN (14)", "Strep SPE in ctrl", "0 / 245 sp; 0 toxin"),
        ("PRJDB7117 (NP)", "Viral-enrich NP (6)", "RSV, Flu A in ctrl", "0 PalmDB RdRp"),
        ("PRJDB7117 (Stool)", "Stool RNA+DNA (2)", "Rota A, Noro, RSV", "0 human virus/RdRp"),
        ("ERP189738", "Pharynx WGS (8v8)", "HAdV-B (41k reads)", "0 / 208 sp; 0 RdRp"),
        ("PRJNA1370643", "Stool WGS (5v7)**", "Gut phages/dysb.", "0 DNA virus; p=0.64"),
        ("SRP594059", "Blood BCR (22)", "Index-hopping*", "0 / 8 public perm"),
        ("GSE168732", "scBCR/scTCR (9 don)", "PB burst / VDJdb", "0 shared PB; 0/15"),
    ]
    ax.add_patch(mpatches.Rectangle((0.0, 11.15), 11.4, 0.78, facecolor="#1E3A5F"))
    ax.text(0.14, 11.54, "Project / Dataset", color="white", fontsize=7.3, fontweight="bold", va="center")
    ax.text(2.85, 11.54, "Compartment (n)", color="white", fontsize=7.3, fontweight="bold", va="center")
    ax.text(5.75, 11.54, "Positive Control", color="white", fontsize=7.3, fontweight="bold", va="center")
    ax.text(8.55, 11.54, "KD FDR Hits", color="white", fontsize=7.3, fontweight="bold", va="center")
    for idx, (acc, comp, ctrl, res) in enumerate(rows):
        y = 10.25 - idx * 0.94
        bg = "#F8FAFC" if idx % 2 == 0 else "#FFFFFF"
        ax.add_patch(mpatches.Rectangle((0.0, y - 0.38), 11.4, 0.86, facecolor=bg, edgecolor="#E5E7EB", linewidth=0.5))
        ax.text(0.14, y + 0.04, acc, fontsize=7.2, fontweight="bold", color=DARK, va="center")
        ax.text(2.85, y + 0.04, comp, fontsize=7.1, color=DARK, va="center")
        ax.text(5.75, y + 0.04, ctrl, fontsize=7.1, color=NAVY, va="center")
        ax.text(8.55, y + 0.04, res, fontsize=7.1, fontweight="bold", color=TEAL, va="center")
    ax.text(0.0, -0.50, "*Falsified artifacts. **PRJNA1370643 n=5 KD (0/5 one-sided 95% upper prev. ~45.1%).\nPRJDB7117 shares one Japanese study project across NP aspirates and feces.",
            fontsize=6.7, color=GRAY, va="top")
    ax.set_title("A. 10 Public Projects (11 Tissue Datasets): Forensic Audit Matrix", loc="left", pad=6)

    # Panel B: HERV-K18 Falsification + 27,750-locus Telescope HERV Null
    ax = fig.add_subplot(gs[0, 1])
    x = np.arange(2); w = 0.34
    ax.bar(x - w/2, [17.0, 0.0], width=w, color=RED, alpha=0.85, label="Kawasaki Disease")
    ax.bar(x + w/2, [16.5, 1.0], width=w, color=NAVY, alpha=0.85, label="Febrile / Non-KD Control")
    ax.text(0, 18.2, "p = 0.52 (NS)\n(vs same-prep febrile ctrl)", ha="center", fontsize=8.0, color=DARK, fontweight="bold")
    ax.text(1, 2.2, "p = 1.00 (NS)\n(coronary wall)", ha="center", fontsize=8.0, color=DARK, fontweight="bold")
    box_txt = (
        "Genome-Wide Telescope HERV/L1 Scan\n"
        "(27,750 GRCh38 loci + HERV-K113/K115)\n"
        "• Acute blood families: 0 / 68 (min q = 0.962)\n"
        "• Acute blood loci: 0 / 1,670 (min q = 0.501)\n"
        "• Coronary families: 0 / 66 (min q = 0.271)\n"
        "• Coronary loci: 0 / 2,102 (min q = 0.900)\n"
        "• Sole nominal overlap MER34B_1q23.3a\n"
        "  = intronic read-through inside FCGR2A"
    )
    ax.text(0.42, 0.96, box_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.42", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_xticks(x)
    ax.set_xticklabels(["Acute Whole Blood\n(GSE178491)\nHML2_1q23.3", "Coronary Artery Wall\n(GSE64486)\nHML2_1q23.3"], fontsize=8.2)
    ax.set_ylabel("Median Mapped Reads per 500k Spots")
    ax.set_ylim(0, 24.5); ax.set_xlim(-0.55, 2.25)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.42), frameon=True, facecolor="white", edgecolor="#E5E7EB")
    ax.set_title("B. Falsification of HERV-K18 & 27,750-Locus HERV Null", loc="left", pad=8)

    # Panel C: GSE168732 8,356 KD Pure Plasmablasts (9 Donors, 15 Libraries)
    ax = fig.add_subplot(gs[1, 0])
    samps = ["P1", "P2", "P3", "P4", "P5", "P6"]
    pre_exp = [8.0, 2.1, 2.2, 6.4, 1.2, 8.1]
    post_exp = [2.5, 20.0, 0.0, 96.8, 90.9, 94.5]
    x = np.arange(len(samps)); w = 0.36
    ax.bar(x - w/2, pre_exp, width=w, color=AMBER, label="Pre-IVIG Acute KD (n=1,210 PB)")
    ax.bar(x + w/2, post_exp, width=w, color=RED, label="Post-IVIG Paired KD (n=7,146 PB)")
    ax.axhline(4.6, color=NAVY, linestyle="--", linewidth=1.2, label="Healthy Control Mean (3 donors, 4.6%)")
    ax.set_xticks(x); ax.set_xticklabels(samps)
    ax.set_ylabel("Clonally Expanded Plasmablasts (%)")
    ax.set_ylim(0, 122)
    ax.legend(loc="upper left", frameon=False, fontsize=7.4)
    ann = (
        "GSE168732 (9 donors / 15 libraries; 8,356 KD PB)\n"
        "• Paired PB% sign-flip: p = 0.125 (P4–P6 = 75.1% PB)\n"
        "• Exact & fuzzy (≥80%) shared expanded PB: 0\n"
        "• Rowley IGHV3-74: 3.09% pre / 3.81% post\n"
        "  vs 2.58% HC (q = 1.00, 0 shared CDR3s)"
    )
    ax.text(0.03, 0.74, ann, transform=ax.transAxes, va="top", ha="left", fontsize=7.3,
            bbox=dict(boxstyle="round,pad=0.38", facecolor="#FFF7ED", edgecolor="#FDBA74"))
    ax.set_title("C. GSE168732 Purified Plasmablasts: Private Bursts, 0 Shared Clones", loc="left", pad=8)

    # Panel D: VDJdb-2026 Known-Virus TCR Null
    ax = fig.add_subplot(gs[1, 1])
    vdf = pd.read_csv(M7G / "clean_vdjdb_species_enrichment.csv")
    top_sp = ["EBV", "CMV", "SARS-CoV-2", "InfluenzaA", "InfluenzaB", "HBV", "HCV", "DENV"]
    vsub = vdf[vdf["antigen_species"].isin(top_sp)].set_index("antigen_species").reindex(top_sp).dropna()
    y = np.arange(len(vsub)); h = 0.27
    ax.barh(y + h, vsub["kd_pre_per1k"], height=h, color=RED, label="KD Pre-IVIG")
    ax.barh(y, vsub["kd_post_per1k"], height=h, color=AMBER, label="KD Post-IVIG")
    ax.barh(y - h, vsub["hc_per1k"], height=h, color=NAVY, label="Healthy Control")
    ax.set_yticks(y); ax.set_yticklabels(vsub.index)
    ax.set_xlabel("Matched TCRβ Clones per 1,000 T Cells (VDJdb-2026)")
    ax.set_xlim(0, 1.55)
    ax.legend(loc="lower right", frameon=False)
    ax.text(0.98, 0.96, "VDJdb-2026 (19,531 TRB, 51 pathogens):\n0 / 15 species enriched (min q = 0.992)\nTRBV superantigen skew: 0 / 39 (TRBV11-2 p=0.55)",
            transform=ax.transAxes, va="top", ha="right", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F0FDF4", edgecolor="#86EFAC"))
    ax.set_title("D. VDJdb-2026 Viral TCR Matching & TRBV Superantigen Null", loc="left", pad=8)

    fig.savefig(OUT / "fig2_pathogen_herv_map.png")
    plt.close(fig)
    print("Saved fig2_pathogen_herv_map.png")


def make_fig3_surveys():
    """Fig 3: Japanese Nationwide Surveys <1y Coronary-vs-Valve Paradox & Bounds."""
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3), gridspec_kw={"wspace": 0.34})

    ax = axes[0]
    waves = ["2019–20\n(<2 vs ≥2y)", "2021–22\n(<2 vs ≥2y)", "2023–24\n(<1 vs 1–4y)"]
    rr_obs = [1.378, 1.959, 2.408]
    rr_lb = [1.378, 1.959, 1.643]
    holmp = ["Holm p=0.025", "Holm p<1e-6", "Holm p=0.016"]
    x = np.arange(3); w = 0.35
    ax.bar(x - w/2, rr_obs, width=w, color=RED, label="Observed RR ratio")
    ax.bar(x + w/2, rr_lb, width=w, color=AMBER, label="Worst-case missing bound")
    ax.axhline(1.0, color=DARK, linestyle="--", linewidth=1.0)
    for i in range(3):
        ax.text(x[i] - w/2, rr_obs[i] + 0.06, f"{rr_obs[i]:.2f}×", ha="center", fontsize=8.2, fontweight="bold", color=RED)
        ax.text(x[i], max(rr_obs[i], rr_lb[i]) + 0.25, holmp[i], ha="center", fontsize=7.5, color=DARK)
    ax.set_xticks(x); ax.set_xticklabels(waves)
    ax.set_ylabel("Age Risk-Ratio Contrast\n(Coronary Small Aneurysm ÷ Valve Lesion)")
    ax.set_ylim(0, 3.05)
    ax.legend(loc="upper left", frameon=False)
    ax.set_title("A. 3 Japanese Surveys: Coronary vs Valve", loc="left", pad=8)

    ax = axes[1]
    outcomes = ["1-Month CAL", "Acute Mod/Giant\nAneurysm", "Acute Any CAL", "Initial CAL", "Acute Valvular\nLesion (Same Heart)"]
    rrs = [3.24, 3.09, 2.08, 1.88, 0.80]
    lo = [2.72, 2.43, 1.89, 1.64, 0.61]
    hi = [3.85, 3.93, 2.28, 2.15, 1.06]
    cols = [RED, RED, RED, AMBER, NAVY]
    y = np.arange(len(outcomes))[::-1]
    for i in range(len(outcomes)):
        ax.errorbar(rrs[i], y[i], xerr=[[rrs[i]-lo[i]], [hi[i]-rrs[i]]], fmt="o", color=cols[i],
                    markersize=7, capsize=4, linewidth=2.0)
        ax.text(hi[i] + 0.08, y[i], f"{rrs[i]:.2f}×", va="center", fontsize=8.4, fontweight="bold", color=cols[i])
    ax.axvline(1.0, color=DARK, linestyle="--", linewidth=1.0)
    ax.set_yticks(y); ax.set_yticklabels(outcomes)
    ax.set_xlabel("Relative Risk (<1y Infants vs 1–4y Children)")
    ax.set_xlim(0.3, 4.55)
    ax.set_title("B. Wave 28 (n=29,841): Spared Valves", loc="left", pad=8)

    ax = axes[2]
    Ks = [0, 50, 100, 200, 400, 500]
    lbs = [1.599, 1.488, 1.391, 1.231, 1.0006, 0.90]
    ax.plot(Ks, lbs, marker="o", color=NAVY, linewidth=2.2, markersize=6)
    ax.axhline(1.0, color=RED, linestyle="--", linewidth=1.1)
    ax.axvline(401, color=RED, linestyle=":", linewidth=1.3)
    ax.fill_between([0, 401], 1.0, 1.72, color="#FEF2F2", alpha=0.5)
    ax.text(200, 1.62, "Infant (<1y) baseline-negative\nexcess persists (≥259 cases)", ha="center", fontsize=7.6, color=RED, fontweight="bold")
    ax.text(408, 1.26, "Reversal requires\nK ≥ 401 (63.7% of\n1–4y baseline+)", ha="left", fontsize=7.4, color=DARK)
    ax.set_xlabel("Allowed Baseline+ → Acute− Reversals (K)")
    ax.set_ylabel("Conservative RR Lower Bound\n(Baseline-Negative <1y vs 1–4y)")
    ax.set_ylim(0.82, 1.75); ax.set_xlim(-15, 610)
    ax.set_title("C. Baseline-Negative Partial-ID Bound", loc="left", pad=8)

    fig.savefig(OUT / "fig3_epidemiology_paradox.png")
    plt.close(fig)
    print("Saved fig3_epidemiology_paradox.png")


def make_fig4_heart():
    """Fig 4: Early-Life Cardiac VSMC ELN Elevation & Endocardial PROCR Contrast (host06-tightened!)."""
    pb_h = pd.read_csv(M6 / "hill2022_pseudobulk.csv.gz", index_col=0)
    meta_h = pd.read_csv(M6 / "hill2022_meta.csv")
    pb_n = pd.read_csv(M6 / "fetal_adult_normal_pseudobulk.csv.gz", index_col=0)
    meta_n = pd.read_csv(M6 / "fetal_adult_normal_meta.csv")
    pb_s = pd.read_csv(M6 / "sim2021_normal_pseudobulk.csv.gz", index_col=0)
    meta_s = pd.read_csv(M6 / "sim2021_normal_meta.csv")
    pb_r = pd.read_csv(M6 / "spatial_rca_pseudobulk.csv.gz", index_col=0)
    all_t = pd.read_csv(M6 / "m6_all_donor_pseudobulk_tests.csv.gz")

    fig = plt.figure(figsize=(13.6, 9.8))
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.28)

    def plot_timeline(ax, gene, title, stats_text):
        stages = ["Normal\nFetal\n(n=7)", "Infant\n<1y (CHD)\n(2–8mo, n=4)", "Child\n3–17y (CHD/CM)\n(n=7–8)", "Normal\nChild 4–14y\n(Sim, n=3)", "Normal\nAdult\n(n=6 + RCA)"]
        vsmc_pts = [
            pb_n.loc[gene, meta_n[(meta_n["age_bin"]=="developing_normal") & (meta_n["comp"]=="VSMC")]["_grp"]].values,
            pb_h.loc[gene, meta_h[(meta_h["age_bin"]=="infant_<1y") & (meta_h["comp"]=="vascular associated smooth muscle cell")]["_grp"]].values,
            pb_h.loc[gene, meta_h[(meta_h["age_bin"]=="child_3_17y") & (meta_h["comp"]=="vascular associated smooth muscle cell")]["_grp"]].values,
            pb_s.loc[gene, meta_s[(meta_s["age_bin"]=="child_4_14y") & (meta_s["cell_type"]=="smooth muscle cell")]["_grp"]].values,
            pb_n.loc[gene, meta_n[(meta_n["age_bin"]=="adult_normal") & (meta_n["comp"]=="VSMC")]["_grp"]].values,
        ]
        endo_pts = [
            pb_n.loc[gene, meta_n[(meta_n["age_bin"]=="developing_normal") & (meta_n["comp"]=="endocardial_EC")]["_grp"]].values,
            pb_h.loc[gene, meta_h[(meta_h["age_bin"]=="infant_<1y") & (meta_h["comp"]=="endocardial cell")]["_grp"]].values,
            pb_h.loc[gene, meta_h[(meta_h["age_bin"]=="child_3_17y") & (meta_h["comp"]=="endocardial cell")]["_grp"]].values,
            None,
            pb_n.loc[gene, meta_n[(meta_n["age_bin"]=="adult_normal") & (meta_n["comp"]=="endocardial_EC")]["_grp"]].values,
        ]
        rng = np.random.default_rng(42)
        v_means, e_means, e_xs = [], [], []
        for i, vals in enumerate(vsmc_pts):
            jit = rng.uniform(-0.10, 0.10, size=len(vals))
            ax.scatter(np.full(len(vals), i - 0.14) + jit, vals, color=RED, alpha=0.82, s=36, zorder=4, label="Cardiac Vascular SMC (VSMC)" if i==0 else None)
            v_means.append(np.mean(vals))
            if endo_pts[i] is not None:
                ev = endo_pts[i]
                jit2 = rng.uniform(-0.10, 0.10, size=len(ev))
                ax.scatter(np.full(len(ev), i + 0.14) + jit2, ev, color=NAVY, alpha=0.78, marker="s", s=32, zorder=4, label="Same-Heart Endocardium" if i==0 else None)
                e_means.append(np.mean(ev)); e_xs.append(i + 0.14)
        ax.plot(np.arange(5) - 0.14, v_means, color=RED, linewidth=2.2, zorder=3)
        ax.plot(e_xs, e_means, color=NAVY, linewidth=2.0, linestyle="--", zorder=3)
        if gene in pb_r.index:
            rca_val = float(pb_r.loc[gene, "RCA|blood vessel smooth muscle cell"])
            ax.scatter([4.22], [rca_val], color=AMBER, edgecolor=DARK, marker="*", s=160, zorder=6, label="Adult Spatial RCA VSMC")
        ax.axvspan(0.55, 1.45, color="#FEF3C7", alpha=0.45, zorder=1)
        ax.set_xticks(range(5)); ax.set_xticklabels(stages, fontsize=7.6)
        ax.set_ylabel("Donor Pseudobulk log₂(CPM + 1)")
        ax.set_title(title, loc="left", pad=8)
        ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.88, fontsize=7.4)
        ax.text(0.98, 0.97, stats_text, transform=ax.transAxes, va="top", ha="right", fontsize=7.3,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", alpha=0.92))

    plot_timeline(
        fig.add_subplot(gs[0, 0]), "ELN",
        "A. ELN: Elevated Early-Life Cardiac VSMC Relative Expression",
        "Paired VSMC − Endocardium:\n• Hill <1y vs 3–17y: +3.44, exact perm p=0.00303\n• CHD-only 4v4 exact p=0.0286 (LOO +3.20..+3.73)\n• Normal Fetal/Adult: +3.01, q=0.0035, AUC=1.00"
    )

    plot_timeline(
        fig.add_subplot(gs[0, 1]), "PROCR",
        "B. PROCR (EPCR): High Endocardial, Low Early-Life VSMC Transcript",
        "Paired VSMC − Endocardium:\n• Hill <1y vs 3–17y: −3.83, q=0.0251, AUC=0.00\n• CHD-only p=0.00197, n_cells-adj p=0.00008\n• Normal Fetal/Adult: −4.25, q=0.0004 (mRNA only)"
    )

    ax = fig.add_subplot(gs[1, 0])
    pways = [
        ("O-linked glycosylation (ADAMTS8/18/L4)", 0.00105, RED),
        ("TSR O-glycosylation (ADAMTS proteases)", 0.00134, RED),
        ("Extracellular matrix organization (8 genes)", 0.00280, RED),
        ("Degradation of the ECM (5 genes)", 0.00343, RED),
        ("Molecules assoc. with elastic fibres (ELN/FBLN5/EFEMP1)", 0.00747, RED),
        ("Elastic fibre formation (Normal whole-pathway maxT p=0.025*)", 0.01039, RED),
        ("PLC beta / G-protein mediated events", 0.01690, AMBER),
        ("VEGFA-VEGFR2 signaling (Endo-high / VSMC-low)", 0.00406, NAVY),
        ("Muscle contraction maturity (VSMC-low in <1y)", 0.01020, NAVY),
    ][::-1]
    y = np.arange(len(pways))
    vals = [-np.log10(p[1]) for p in pways]
    cols = [p[2] for p in pways]
    ax.barh(y, vals, color=cols, alpha=0.85, height=0.66)
    ax.axvline(-np.log10(0.05), color=DARK, linestyle="--", linewidth=1.0)
    for i, (nm, qv, c) in enumerate(pways):
        ax.text(vals[i] + 0.05, i, f"q={qv:.4f}", va="center", fontsize=7.5, color=DARK)
    ax.set_yticks(y); ax.set_yticklabels([p[0] for p in pways], fontsize=7.5)
    ax.set_xlabel("−log₁₀(FDR q-value; Replicated Gene-Set Enrichment)")
    ax.set_xlim(0, 3.85)
    p1 = mpatches.Patch(color=RED, label="Higher in Young VSMC − Endo")
    p2 = mpatches.Patch(color=NAVY, label="Lower in Young VSMC − Endo")
    ax.legend(handles=[p1, p2], loc="center right", bbox_to_anchor=(0.99, 0.28), frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.4)
    ax.set_title("C. Reactome Enrichment (*Hill whole-pathway perm p=0.815)", loc="left", pad=8)

    ax = fig.add_subplot(gs[1, 1])
    h_ve = all_t[(all_t["dataset"]=="hill2022") & (all_t["test"]=="interaction_infant_vs_child__VSMC_minus_Endo")].set_index("gene")
    n_ve = all_t[(all_t["dataset"]=="fetal_adult_normal") & (all_t["test"]=="interaction_dev_vs_adult__VSMC_minus_Endo")].set_index("gene")
    common = h_ve.index.intersection(n_ve.index)
    ax.scatter(h_ve.loc[common, "log2fc"].values, n_ve.loc[common, "log2fc"].values, color="#D1D5DB", s=5, alpha=0.35, rasterized=True)
    ax.axhline(0, color=GRAY, linewidth=0.8, linestyle=":")
    ax.axvline(0, color=GRAY, linewidth=0.8, linestyle=":")
    highlights = [
        ("ELN", RED, (6, 4)), ("FBLN5", RED, (6, -2)), ("SKIL", RED, (6, 4)), ("TNS3", RED, (6, -8)),
        ("PROCR", NAVY, (-46, -10)), ("NT5E", NAVY, (7, -11)), ("ITGA8", NAVY, (6, -10)), ("PLAAT3", NAVY, (-48, 8)),
        ("FCGRT", GRAY, (-42, 6)), ("ITPKC", GRAY, (6, 4)), ("IL1R1", GRAY, (6, 4)), ("CXCL12", GRAY, (6, 4)),
    ]
    for g, col, off in highlights:
        if g in common:
            gx, gy = float(h_ve.loc[g, "log2fc"]), float(n_ve.loc[g, "log2fc"])
            mk = "o" if col != GRAY else "X"
            ax.scatter([gx], [gy], color=col, edgecolor="white" if col!=GRAY else DARK, s=62 if col!=GRAY else 52, marker=mk, zorder=6)
            ax.annotate(g, (gx, gy), xytext=off, textcoords="offset points", fontsize=8.0,
                        fontweight="bold" if col!=GRAY else "normal", color=col if col!=GRAY else DARK)
    ax.set_xlabel("Hill 2022 (<1y Infant vs 3–17y Child)\nPaired (VSMC − Endocardium) log₂FC")
    ax.set_ylabel("100% Normal Heart (Fetal vs Adult)\nPaired (VSMC − Endocardium) log₂FC")
    ax.set_xlim(-6.8, 6.8); ax.set_ylim(-7.5, 7.5)
    l1 = plt.Line2D([0],[0], marker="o", color="w", markerfacecolor=RED, markersize=7, label="Replicated Young VSMC − Endo UP")
    l2 = plt.Line2D([0],[0], marker="o", color="w", markerfacecolor=NAVY, markersize=7, label="Replicated Endocardial-High / VSMC-Low")
    l3 = plt.Line2D([0],[0], marker="X", color="w", markerfacecolor=GRAY, markeredgecolor=DARK, markersize=7, label="Non-Replicated Pre-Specified Axis (<1y NS)")
    ax.legend(handles=[l1, l2, l3], loc="upper left", frameon=True, facecolor="white", fontsize=7.2)
    ax.set_title("D. Cross-Atlas Replication (N=12,532; Fisher UP p=1.9e-5)", loc="left", pad=8)

    fig.savefig(OUT / "fig4_heart_developmental_window.png")
    plt.close(fig)
    print("Saved fig4_heart_developmental_window.png")


def make_fig5_roadmap():
    """Fig 5: Two-Axis Developmental Hypothesis & Prospective Clinical Blueprint."""
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.2), gridspec_kw={"wspace": 0.12})

    def box(ax, x, y, w, h, title, body, fc, ec, tc=DARK, tsize=8.5, bsize=7.4):
        p = mpatches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.22", facecolor=fc, edgecolor=ec, linewidth=1.5)
        ax.add_patch(p)
        ax.text(x + w/2, y + h - 0.28, title, ha="center", va="top", fontsize=tsize, fontweight="bold", color=tc, linespacing=1.2)
        gap = 1.22 if "\n" in title else 0.88
        ax.text(x + w/2, y + h - gap, body, ha="center", va="top", fontsize=bsize, color=DARK, linespacing=1.35)

    ax = axes[0]
    ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    ax.set_title("A. Hypothesis: <1y Cardiac Vascular vs Endocardial Contrast", loc="left", pad=6)

    box(ax, 0.3, 7.6, 9.4, 2.0, "Two Unexcluded Etiologic Triggers -> Acute KD Inflammatory Storm",
        "(1) Rapid Day 1–3 'hit-and-run' single mucosal pathogen  OR  (2) Multiple common triggers\n(COVID-19 drop 28–50% in JP/KR; polyclonal arterial plasma cells + arterial IFN-I MX1)",
        "#FEF2F2", RED, RED, tsize=8.2, bsize=7.3)
    box(ax, 0.3, 2.9, 4.4, 3.9, "<1y Cardiac Vascular Wall\n(Coronary CAL RR 2.08–3.24×)",
        "• Elevated cardiac VSMC elastogenesis\n  ELN (+3.44, exact perm p=0.0030),\n  FBLN5, SKIL (pan-arterial vs\n  coronary specificity untested*)\n• Low VSMC mRNA (PROCR, NT5E)\n→ Candidate fragility hypothesis",
        "#FFF7ED", RED, RED, tsize=8.0, bsize=7.2)
    box(ax, 5.3, 2.9, 4.4, 3.9, "<1y Endocardium & Valves\n(Valvular RR 0.80× in Same Heart)",
        "• Stable baseline ELN expression\n  (6.89 vs 7.36 across childhood)\n• High endocardial mRNA for\n  PROCR (4.56–8.44) & NT5E (5.05–6.17)\n  (protein/functional barrier untested*)\n→ Relative sparing hypothesis",
        "#EFF6FF", NAVY, NAVY, tsize=8.0, bsize=7.2)
    box(ax, 0.3, 0.25, 9.4, 2.05, "Refuted Artifacts & Null Public-Data Layers (M1–M4, M6, Host07)",
        "EIAV = pol plasmid; HERV-K18 = febrile null; SRP594059 = index hopping; TWFE 0/19; MR 0/6;\nBlood FcγR 0/5 cell-adj; IL-1 AUC 0.40–0.51; Okinawa/JAS gap attenuated by response rate & TFR",
        "#F3F4F6", GRAY, DARK, tsize=8.1, bsize=7.0)
    # Dashed arrows explicitly labeled as Hypotheses (NOT proven causal links!)
    ax.annotate("", xy=(2.5, 7.02), xytext=(4.0, 7.55), arrowprops=dict(arrowstyle="->", color=RED, lw=1.8, linestyle="--"))
    ax.annotate("", xy=(7.5, 7.02), xytext=(6.0, 7.55), arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.8, linestyle="--"))
    ax.text(5.0, 7.18, "Hypothesized links\n(observational)", ha="center", va="center", fontsize=6.8, style="italic", color=DARK,
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="#E5E7EB"))

    ax = axes[1]
    ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    ax.set_title("B. Public-Data Closure & 4 Prospective Hit-and-Run Tests", loc="left", pad=6)

    box(ax, 0.3, 7.2, 9.4, 2.4, "NO REPRODUCIBLE SIGNAL in Existing Public Cohorts (10 Projects)",
        "• Known/dark-matter RNA or DNA viruses across blood, artery, throat, NP & stool\n• Acute blood or coronary HERV-K18 / 27,750-locus retroelement activation\n• Classical superantigen TRBV skewing (0/39; TRBV11-2 p=0.55)\n• Shared blood/plasmablast public BCR or VDJdb-2026 viral TCR (0/15)",
        "#F0FDF4", TEAL, TEAL, tsize=8.1, bsize=7.2)
    box(ax, 0.3, 0.3, 9.4, 6.3, "4 DECISIVE NEW-DATA DESIGNS NEEDED TO BREAK THE CEILING",
        "1. Paired Day 3 vs Day 30 IgA VirScan / PhIP-Seq Seroconversion\n"
        "   → IgA avoids IVIG IgG flooding to detect cleared Day 1–3 hit-and-run viruses.\n\n"
        "2. Household Contacts & Day 1–3 Pre-IVIG Nasopharyngeal RNA + Mucosal IgA\n"
        "   → Siblings/parents of Day 5 KD cases may be at Day 1–2 peak shedding.\n\n"
        "3. Pre-Onset Longitudinal Birth-Cohort Biobanks (e.g., Japan JECS, 100k babies)\n"
        "   → Sequence frozen swabs/stool collected 1–4 weeks BEFORE KD onset.\n\n"
        "4. Age-Matched Non-KD Infant Arteritis Tissue & East Asian Rare-Variant WGS\n"
        "   → Tests KD specificity & protein-level ELN/PROCR + resolves 15× ancestry gap.",
        "#EFF6FF", NAVY, NAVY, tsize=8.2, bsize=7.2)

    fig.savefig(OUT / "fig5_model_and_roadmap.png")
    plt.close(fig)
    print("Saved fig5_model_and_roadmap.png")


if __name__ == "__main__":
    make_fig1_epi_gen_blood()
    make_fig2_pathogen_herv_map()
    make_fig3_surveys()
    make_fig4_heart()
    make_fig5_roadmap()
    print("ALL 5 END-TO-END FIGURES GENERATED!")
