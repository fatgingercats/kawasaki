#!/usr/bin/env python3
"""
M8A Cross-Atlas Integration & Strict Devil's Advocate Audit:
  1) Airway Anatomy (Madissoon paired bronchus vs trachea/parenchyma; Bronchial vs Nasal mucosa)
  2) Pediatric Lung Age (LungMAP 31w / 3y / 31y across ciliated, macrophage_mono, SMC, vascular_EC, T_NK, B_cell)
  3) Infant Heart Atlases (Hill 2022, Normal Fetal/Adult, Sim 2021, Spatial RCA, GSE64486 KD coronary wall)
  4) JECS 61,862-child Japanese GWAS & European GWAS proximity check (outputs/host07/)
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_rel, ttest_ind, fisher_exact
from statsmodels.stats.multitest import multipletests

ROOT = Path("/Volumes/NVME/kawasaki")
M8A = ROOT / "outputs/m8_niche/m8a_out"
M6 = ROOT / "outputs/m6_heart"
H7 = ROOT / "outputs/host07"
OUT = ROOT / "outputs/m8_niche"

SPOTLIGHT = {
    "Neurotropic_Rabies": [
        "NGFR", "NGF", "NTF3", "NTRK1", "NTRK2", "NTRK3", "NCAM1", "GRM2",
        "CHRNA1", "GFRA1", "GFRA2", "RET", "S100B", "SOX10", "DYNC1H1",
    ],
    "Viral_Entry_Trojan": [
        "AXL", "TYRO3", "MERTK", "EGFR", "ANPEP", "ACE2", "DPP4", "CDHR3", "CXADR",
        "NECTIN1", "NECTIN2", "NECTIN4", "PVR", "SLAMF1", "ICAM1", "LDLR", "EFNB2",
        "SIGLEC1", "CD209", "CLEC4M", "TFRC", "NPC1", "SCARB2", "NRP1", "NRP2",
        "CD46", "CD55", "CD59", "BSG", "ST3GAL1", "ST3GAL4", "ST6GAL1",
    ],
    "Immune_Evasion_MHC_IFN": [
        "PSMB9", "PSMB8", "ISG15", "MX1", "OAS1", "NLRC5", "TAP1", "TAP2", "TAPBP",
        "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-DRA", "CIITA",
        "STAT1", "STAT2", "IRF7", "IFIH1", "DDX58", "MAVS", "CGAS", "STING1",
        "CD47", "CD274", "LGALS9", "VSIR", "CD200", "TGFB1", "SOCS1", "USP18",
    ],
    "Elastogenesis_Barrier": ["ELN", "FBLN5", "SKIL", "PROCR", "NT5E", "NOX4"],
}
ALL_SPOT = [g for lst in SPOTLIGHT.values() for g in lst]


def main():
    print("=" * 80)
    print("M8A CROSS-ATLAS INTEGRATION & STRICT DEVIL'S ADVOCATE AUDIT")
    print("=" * 80)

    # ------------------------------------------------------------------
    # 1. MADISSOON PAIRED WITHIN-DONOR BRONCHUS vs TRACHEA / PARENCHYMA
    # ------------------------------------------------------------------
    pb_mad = pd.read_csv(M8A / "madissoon_pb.csv.gz", index_col=0)
    m_mad = pd.read_csv(M8A / "madissoon_meta.csv")
    cil_m = m_mad[m_mad["ct_grp"] == "ciliated"]

    paired_res = []
    for comp_name, a_an, b_an in [("bronchus_vs_trachea", "bronchus", "trachea"),
                                   ("bronchus_vs_parenchyma", "bronchus", "parenchyma_lobe")]:
        da = cil_m[cil_m["anat"] == a_an].set_index("donor_id")
        db = cil_m[cil_m["anat"] == b_an].set_index("donor_id")
        shared = sorted(set(da.index) & set(db.index))
        A = pb_mad[da.loc[shared, "_grp"].tolist()].values
        B = pb_mad[db.loc[shared, "_grp"].tolist()].values
        diff = A - B
        mean_d = diff.mean(axis=1)
        t_s, p_r = ttest_rel(A, B, axis=1)
        p_r = np.where(np.isfinite(p_r), p_r, 1.0)
        df = pd.DataFrame({
            "gene": pb_mad.index,
            "mean_a": np.round(A.mean(axis=1), 3),
            "mean_b": np.round(B.mean(axis=1), 3),
            "paired_diff": np.round(mean_d, 3),
            "n_pos": (diff > 0).sum(axis=1),
            "n_pairs": len(shared),
            "p_paired": p_r,
            "contrast": comp_name,
        })
        df["q_paired"] = multipletests(df["p_paired"], method="fdr_bh")[1]
        paired_res.append(df)
        print(f"\n[Madissoon Paired Ciliated] {comp_name} (n_pairs={len(shared)}, donors={shared}):")
        print(f"  q<0.05: {(df['q_paired']<0.05).sum()} | p<0.01: {(df['p_paired']<0.01).sum()} | |diff|>1 & 4/4 consistent: {((df['paired_diff'].abs()>1) & ((df['n_pos']==4)|(df['n_pos']==0))).sum()}")
        top_up = df[(df["paired_diff"] > 0.8) & (df["n_pos"] == len(shared))].sort_values("p_paired").head(12)
        print("  Top bronchus-enriched (4/4 donors same sign, diff>0.8):")
        print(top_up[["gene", "mean_a", "mean_b", "paired_diff", "p_paired"]].to_string(index=False))

    paired_df = pd.concat(paired_res, ignore_index=True)
    paired_df.to_csv(OUT / "m8a_madissoon_paired_ciliated.csv.gz", index=False, compression="gzip")

    # Check spotlight genes across airway anatomy
    print("\n[Spotlight Genes Across Airway Anatomy (Ciliated)]")
    anat_spot = pd.read_csv(M8A / "m8a_airway_anatomy_spotlight.csv")
    nb_de = pd.read_csv(M8A / "m8a_all_airway_de.csv.gz")
    nb_only = nb_de[nb_de["contrast"] == "mucosa_ciliated__bronchial_vs_nasal"].set_index("gene")
    p_bt = paired_res[0].set_index("gene")
    p_bp = paired_res[1].set_index("gene")

    rows = []
    for cat, glist in SPOTLIGHT.items():
        for g in glist:
            r = {"category": cat, "gene": g}
            if g in p_bt.index:
                r["mad_bronch"] = p_bt.loc[g, "mean_a"]
                r["mad_trach"] = p_bt.loc[g, "mean_b"]
                r["bt_diff"] = p_bt.loc[g, "paired_diff"]
                r["bt_p"] = round(float(p_bt.loc[g, "p_paired"]), 4)
            if g in p_bp.index:
                r["mad_paren"] = p_bp.loc[g, "mean_b"]
                r["bp_diff"] = p_bp.loc[g, "paired_diff"]
                r["bp_p"] = round(float(p_bp.loc[g, "p_paired"]), 4)
            if g in nb_only.index:
                r["bronch_muc"] = nb_only.loc[g, "mean_a"]
                r["nasal_muc"] = nb_only.loc[g, "mean_b"]
                r["bn_lfc"] = nb_only.loc[g, "log2fc"]
                r["bn_q"] = round(float(nb_only.loc[g, "q_welch"]), 4)
            rows.append(r)
    anat_tbl = pd.DataFrame(rows)
    anat_tbl.to_csv(OUT / "m8a_audit_airway_spotlight.csv", index=False)
    sig_anat = anat_tbl[(anat_tbl.get("bt_p", 1) < 0.05) | (anat_tbl.get("bp_p", 1) < 0.05) | (anat_tbl.get("bn_q", 1) < 0.05)]
    print(sig_anat.to_string(index=False))

    # ------------------------------------------------------------------
    # 2. LUNGMAP PEDIATRIC (31w & 3y vs 31y) IMMUNE-EVASION & NEUROTROPIC AUDIT
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("2. LUNGMAP PEDIATRIC LUNG AGE AUDIT (31w Fetal / 3y Toddler / 31y Adult)")
    print("=" * 80)
    pb_lm = pd.read_csv(M8A / "lungmap_pb.csv.gz", index_col=0)
    m_lm = pd.read_csv(M8A / "lungmap_meta.csv")
    print("LungMAP donor-celltype counts (n_cells per donor):")
    piv_nc = m_lm.pivot_table(index=["age_grp", "donor_id"], columns="ct_grp", values="n_cells", fill_value=0)
    print(piv_nc[["ciliated", "macrophage_mono", "SMC", "vascular_EC", "alveolar_epi", "T_NK", "B_cell"]].to_string())

    # Exact donor-level audit for key immune-evasion & neurotropic genes in 3y vs 31y AND 31w vs 31y
    key_genes = [
        "NGFR", "NGF", "NTF3", "NTRK2", "AXL", "ELN", "FBLN5", "SIGLEC1", "CDHR3", "NRP1", "NRP2",
        "PSMB9", "PSMB8", "ISG15", "MX1", "OAS1", "NLRC5", "TAP1", "TAP2", "B2M",
        "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-DRA", "CIITA", "STAT1", "IFIH1", "IRF7",
        "CD47", "CD274", "LGALS9", "CD200", "TGFB1",
    ]
    lm_audit_rows = []
    for ct in ["ciliated", "macrophage_mono", "SMC", "vascular_EC", "alveolar_epi", "T_NK", "B_cell"]:
        sub = m_lm[m_lm["ct_grp"] == ct]
        c_f = sub[sub["age_grp"] == "infant_fetal"]["_grp"].tolist()
        c_3 = sub[sub["age_grp"] == "toddler_3y"]["_grp"].tolist()
        c_a = sub[sub["age_grp"] == "adult_31y"]["_grp"].tolist()
        for g in key_genes:
            if g not in pb_lm.index:
                continue
            vf = pb_lm.loc[g, c_f].values if c_f else np.array([])
            v3 = pb_lm.loc[g, c_3].values if c_3 else np.array([])
            va = pb_lm.loc[g, c_a].values if c_a else np.array([])
            vp = np.concatenate([vf, v3])
            p_ped = float(ttest_ind(vp, va, equal_var=False).pvalue) if (len(vp) >= 2 and len(va) >= 2) else np.nan
            p_3y = float(ttest_ind(v3, va, equal_var=False).pvalue) if (len(v3) >= 2 and len(va) >= 2) else np.nan
            lm_audit_rows.append({
                "cell_type": ct, "gene": g,
                "fetal_31w": round(float(vf.mean()), 2) if len(vf) else np.nan,
                "toddler_3y": round(float(v3.mean()), 2) if len(v3) else np.nan,
                "adult_31y": round(float(va.mean()), 2) if len(va) else np.nan,
                "diff_3y_vs_31y": round(float(v3.mean() - va.mean()), 2) if (len(v3) and len(va)) else np.nan,
                "diff_ped_vs_31y": round(float(vp.mean() - va.mean()), 2) if (len(vp) and len(va)) else np.nan,
                "p_3y_vs_31y": round(p_3y, 4) if np.isfinite(p_3y) else np.nan,
                "p_ped_vs_31y": round(p_ped, 4) if np.isfinite(p_ped) else np.nan,
                "n_f": len(vf), "n_3y": len(v3), "n_31y": len(va),
                "nz_3y": int((v3 > 0).sum()), "nz_31y": int((va > 0).sum()),
            })
    lm_audit = pd.DataFrame(lm_audit_rows)
    lm_audit.to_csv(OUT / "m8a_audit_lungmap_pediatric_spotlight.csv", index=False)

    print("\n[LungMAP Pediatric Immune-Evasion & Neurotropic Signals (|diff_3y_vs_31y| >= 0.8 or p_ped < 0.05)]")
    for ct in ["ciliated", "macrophage_mono", "SMC", "vascular_EC", "T_NK", "B_cell"]:
        sub = lm_audit[(lm_audit["cell_type"] == ct) & ((lm_audit["p_ped_vs_31y"] < 0.05) | (lm_audit["p_3y_vs_31y"] < 0.05) | (lm_audit["diff_3y_vs_31y"].abs() >= 1.2))]
        print(f"\n  --- {ct} ---")
        if len(sub):
            print(sub[["gene", "fetal_31w", "toddler_3y", "adult_31y", "diff_3y_vs_31y", "p_3y_vs_31y", "p_ped_vs_31y", "nz_3y", "nz_31y"]].sort_values("diff_3y_vs_31y").to_string(index=False))
        else:
            print("  (none)")

    # ------------------------------------------------------------------
    # 3. SPATIAL RCA + HEART ATLASES CHECK FOR NGFR / NEUROTROPIC / IMMUNE-EVASION
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("3. SPATIAL RIGHT CORONARY ARTERY (RCA) + HEART ATLASES REPLICATION")
    print("=" * 80)
    sp_rca = pd.read_csv(M6 / "spatial_rca_pseudobulk.csv.gz", index_col=0)
    print("Spatial RCA columns:", list(sp_rca.columns))
    sp_sub = sp_rca.loc[[g for g in key_genes if g in sp_rca.index]].round(2)
    sp_sub.to_csv(OUT / "m8a_audit_spatial_rca_spotlight.csv")
    print(sp_sub.to_string())

    # ------------------------------------------------------------------
    # 4. UNBIASED GENOME-WIDE CROSS-ORGAN CONVERGENCE:
    #    Heart Infant VSMC (Hill 2022 + Normal) x Lung Pediatric SMC / Vascular EC / Ciliated / Macrophage
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("4. UNBIASED GENOME-WIDE CROSS-ORGAN CONVERGENCE (HEART x LUNG)")
    print("=" * 80)
    m6_all = pd.read_csv(M6 / "m6_all_donor_pseudobulk_tests.csv.gz")
    print("M6 contrasts available:", m6_all["contrast"].unique().tolist() if "contrast" in m6_all.columns else m6_all.columns.tolist())

    # Load replicated VSMC age & interaction from M6
    rep_vsmc = pd.read_csv(M6 / "replicated_VSMC_age.csv")
    rep_int = pd.read_csv(M6 / "replicated_VSMC_minus_Endo_interaction.csv")
    gse_cor = pd.read_csv(M6 / "gse64486_coronary_de_full.csv.gz")
    print(f"M6 replicated VSMC age genes: {len(rep_vsmc)} | replicated VSMC-Endo interaction: {len(rep_int)}")
    print("rep_vsmc cols:", list(rep_vsmc.columns))
    print("rep_int cols:", list(rep_int.columns))
    print("gse_cor cols:", list(gse_cor.columns))

    # Cross-organ Fisher overlap between LungMAP ped_vs_adult (p<0.05) and Heart replicated VSMC age
    gcol_r = "gene" if "gene" in rep_vsmc.columns else rep_vsmc.columns[0]
    lfc_col = [c for c in rep_vsmc.columns if "hill" in c.lower() and ("diff" in c.lower() or "lfc" in c.lower() or "log" in c.lower())]
    lfc_c = lfc_col[0] if lfc_col else [c for c in rep_vsmc.columns if "diff" in c.lower() or "lfc" in c.lower()][0]
    heart_up = set(rep_vsmc[rep_vsmc[lfc_c] > 0][gcol_r])
    heart_dn = set(rep_vsmc[rep_vsmc[lfc_c] < 0][gcol_r])

    ov_rows = []
    for ct in ["SMC", "vascular_EC", "ciliated", "macrophage_mono", "T_NK", "B_cell"]:
        for tag in ["pediatric_vs_adult", "3y_vs_31y"]:
            de_ct = nb_de[nb_de["contrast"] == f"lungmap_{ct}__{tag}"]
            if not len(de_ct): continue
            univ = set(de_ct["gene"]) & set(pb_mad.index)
            l_up = set(de_ct[(de_ct["log2fc"] > 1.0) & (de_ct["p_welch"] < 0.05)]["gene"]) & univ
            l_dn = set(de_ct[(de_ct["log2fc"] < -1.0) & (de_ct["p_welch"] < 0.05)]["gene"]) & univ
            h_u = heart_up & univ
            h_d = heart_dn & univ
            for direction, a_set, b_set in [("BOTH_YOUNG_UP", l_up, h_u), ("BOTH_YOUNG_DN", l_dn, h_d)]:
                k = len(a_set & b_set)
                table = [[k, len(a_set - b_set)], [len(b_set - a_set), len(univ - a_set - b_set)]]
                odds, pval = fisher_exact(table, alternative="greater")
                ov_rows.append({
                    "lung_ct": ct, "age_contrast": tag, "direction": direction,
                    "lung_n": len(a_set), "heart_n": len(b_set), "overlap_n": k,
                    "odds_ratio": round(odds, 2), "p_fisher": pval,
                    "sample_genes": ",".join(sorted(a_set & b_set)[:15]),
                })
    ov_df = pd.DataFrame(ov_rows)
    ov_df.to_csv(OUT / "m8a_cross_organ_convergence.csv", index=False)
    print(ov_df.to_string(index=False))

    # Also check UNBIASED overlap: Bronchus-enriched ciliated (Madissoon paired diff > 0.5 & 4/4 OR Bronchial>Nasal q<0.05)
    # x Replicated Heart VSMC-Endo interaction UP
    gcol_i = "gene" if "gene" in rep_int.columns else rep_int.columns[0]
    ilfc_c = [c for c in rep_int.columns if "hill" in c.lower() and ("diff" in c.lower() or "lfc" in c.lower() or "log" in c.lower())]
    ilfc_c = ilfc_c[0] if ilfc_c else [c for c in rep_int.columns if "diff" in c.lower() or "lfc" in c.lower()][0]
    heart_int_up = set(rep_int[rep_int[ilfc_c] > 0][gcol_i])
    mad_b_up = set(paired_res[0][(paired_res[0]["paired_diff"] > 0.5) & (paired_res[0]["n_pos"] == 4)]["gene"])
    bn_up = set(nb_only[(nb_only["log2fc"] > 1.0) & (nb_only["q_welch"] < 0.05)].index)
    print(f"\n[Unbiased Entry-Portal (Bronchus Ciliated) x Target-Organ (Infant Heart VSMC-Endo UP)]")
    print(f"  Heart VSMC-Endo UP (n={len(heart_int_up)}) ∩ Madissoon Bronchus>Trachea 4/4 (n={len(mad_b_up)}): {sorted(heart_int_up & mad_b_up)}")
    print(f"  Heart VSMC-Endo UP (n={len(heart_int_up)}) ∩ Bronchial>Nasal q<0.05 (n={len(bn_up)}): {sorted(heart_int_up & bn_up)}")

    # ------------------------------------------------------------------
    # 5. JECS 61,862-CHILD JAPANESE GWAS & EUROPEAN GWAS PROXIMITY CHECK
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("5. JECS 61,862-CHILD JAPANESE GWAS + EUROPEAN GWAS LOCUS CHECK")
    print("=" * 80)
    for fn in ["significant.csv", "comparison.csv", "jp_leads.csv", "eu_leads.csv"]:
        p = H7 / fn
        if p.exists():
            df = pd.read_csv(p)
            print(f"\n[{fn}] shape={df.shape}, cols={list(df.columns)}")
            print(df.head(15).to_string(index=False))

    # Check exact chr6 MHC region (PSMB9=32.84Mb, TAP1=32.84Mb, PSMB8=32.84Mb, TAP2=32.82Mb, HLA-DOB=32.81Mb in hg38; hg19 ~32.78-32.82Mb)
    # and NGFR (chr17: 49.49Mb hg38 / 47.57Mb hg19), NGF (chr1: 115.3Mb), ISG15 (chr1: 1.01Mb), MX1 (chr21: 41.4Mb), SIGLEC1 (chr20: 3.68Mb)
    jp_path = H7 / "jp.tsv"
    if jp_path.exists():
        jp = pd.read_csv(jp_path, sep="\t")
        print(f"\n[JECS jp.tsv] shape={jp.shape}, cols={list(jp.columns)}")
        chr_c = [c for c in jp.columns if "chr" in c.lower()][0]
        pos_c = [c for c in jp.columns if "pos" in c.lower() or "bp" in c.lower()][0]
        p_c = [c for c in jp.columns if c.lower() in ("p", "pval", "p_value", "p_bolt_lmm_inf") or "p" == c.lower()][0]
        # Check GRCh37/38 coordinate span around each candidate gene (+/- 250kb)
        loci = [
            ("PSMB9/PSMB8/TAP1/TAP2 (MHC-II/III)", 6, 32600000, 33100000),
            ("HLA-A/B/C/E (MHC-I)", 6, 29700000, 31600000),
            ("NGFR (p75NTR, chr17)", 17, 47300000, 49800000),
            ("NGF (chr1)", 1, 115000000, 116100000),
            ("NTF3 (chr12)", 12, 5300000, 5800000),
            ("NTRK2 (chr9)", 9, 84400000, 88000000),
            ("ISG15 (chr1)", 1, 700000, 1300000),
            ("MX1 (chr21)", 21, 41100000, 43100000),
            ("SIGLEC1 (chr20)", 20, 3400000, 4000000),
            ("AXL (chr19)", 19, 41000000, 42000000),
            ("ELN (chr7)", 7, 73200000, 74300000),
            ("FBLN5 (chr14)", 14, 91600000, 92600000),
        ]
        gwas_rows = []
        for name, chrom, lo, hi in loci:
            sub = jp[(jp[chr_c].astype(str).str.replace("chr", "") == str(chrom)) & (jp[pos_c] >= lo) & (jp[pos_c] <= hi)]
            if len(sub):
                best = sub.loc[sub[p_c].idxmin()]
                gwas_rows.append({
                    "locus": name, "chr": chrom, "n_snps": len(sub),
                    "min_p_jp": float(best[p_c]), "best_pos": int(best[pos_c]),
                    "n_p_lt_1e4": int((sub[p_c] < 1e-4).sum()),
                    "n_p_lt_5e8": int((sub[p_c] < 5e-8).sum()),
                })
            else:
                gwas_rows.append({"locus": name, "chr": chrom, "n_snps": 0, "min_p_jp": np.nan, "best_pos": np.nan, "n_p_lt_1e4": 0, "n_p_lt_5e8": 0})
        gdf = pd.DataFrame(gwas_rows)
        gdf.to_csv(OUT / "m8a_jecs_gwas_locus_check.csv", index=False)
        print("\n[JECS 61,862-child Japanese GWAS Lookup at M8 Candidate Loci]")
        print(gdf.to_string(index=False))


if __name__ == "__main__":
    main()
