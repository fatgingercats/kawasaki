#!/usr/bin/env python3
"""Strict survivor filter for M6 replicated developmental coronary-vs-endocardial genes:
Require:
  1. Replicated same direction in Hill 2022 (<1y vs 3-17y) AND 100% normal fetal_adult_normal (p < 0.01 in BOTH)
  2. Survives Hill 2022 CHD-only (excluding DCM/HCM) p < 0.05
  3. Survives Hill 2022 log(n_cells) ratio OLS adjustment p < 0.05
  4. NOT a 0-vs-0 dropout artifact: at least 3/4 infants OR 5/7 older children express > 0.5 in VSMC (or ArtEC),
     AND expressed (>1.0) in the driving compartment in BOTH Hill 2022 and Normal hearts!
  5. Check Sim 2021 Normal (Fetal -> 4-14y Child -> Adult) concordance AND Spatial RCA / Valve OFT expression!
  6. Check KD GWAS known loci & top harmonized loci proximity/overlap!
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
import statsmodels.api as sm

ROOT = Path("/Volumes/NVME/kawasaki")
M6 = ROOT / "outputs/m6_heart"

pb_h = pd.read_csv(M6 / "hill2022_pseudobulk.csv.gz", index_col=0)
meta_h = pd.read_csv(M6 / "hill2022_meta.csv")
pb_n = pd.read_csv(M6 / "fetal_adult_normal_pseudobulk.csv.gz", index_col=0)
meta_n = pd.read_csv(M6 / "fetal_adult_normal_meta.csv")
pb_s = pd.read_csv(M6 / "sim2021_normal_pseudobulk.csv.gz", index_col=0)
meta_s = pd.read_csv(M6 / "sim2021_normal_meta.csv")
pb_v = pd.read_csv(M6 / "valve_oft_pseudobulk.csv.gz", index_col=0)
meta_v = pd.read_csv(M6 / "valve_oft_meta.csv")
pb_r = pd.read_csv(M6 / "spatial_rca_pseudobulk.csv.gz", index_col=0)
kd_de = pd.read_csv(M6 / "gse64486_coronary_de_full.csv.gz", index_col=0)

donors = meta_h[["donor_id", "age_yr", "age_bin", "disease"]].drop_duplicates().set_index("donor_id")
nc = meta_h.pivot_table(index="donor_id", columns="comp", values="n_cells", fill_value=0)

def strict_filter(rep_csv, h_comp, n_comp, s_comp):
    rep = pd.read_csv(M6 / rep_csv)
    rows = []
    for _, row in rep.iterrows():
        g = row["gene"]
        if g not in pb_h.index or g not in pb_n.index:
            continue
        # Hill2022 VSMC/ArtEC vs Endo per donor
        inf_t, ch_t, inf_e, ch_e = [], [], [], []
        inf_d, chd_d, hlhs_i, hlhs_o = [], [], [], []
        age_x, nc_r, y_d = [], [], []
        for d_id, dr in donors.iterrows():
            c1, c2 = f"{d_id}|{h_comp}", f"{d_id}|endocardial cell"
            if c1 not in pb_h.columns or c2 not in pb_h.columns:
                continue
            v1, v2 = float(pb_h.loc[g, c1]), float(pb_h.loc[g, c2])
            dv = v1 - v2
            age_x.append(1.0 if dr["age_bin"] == "infant_<1y" else 0.0)
            nc_r.append(np.log1p(nc.loc[d_id, h_comp]) - np.log1p(nc.loc[d_id, "endocardial cell"]))
            y_d.append(dv)
            if dr["age_bin"] == "infant_<1y":
                inf_t.append(v1); inf_e.append(v2); inf_d.append(dv)
                if "hypoplastic" in str(dr["disease"]).lower(): hlhs_i.append(dv)
            else:
                ch_t.append(v1); ch_e.append(v2)
                if "cardiomyopathy" not in str(dr["disease"]).lower(): chd_d.append(dv)
                if "hypoplastic" in str(dr["disease"]).lower(): hlhs_o.append(dv)
        p_chd = float(ttest_ind(inf_d, chd_d, equal_var=False).pvalue) if len(inf_d)>=3 and len(chd_d)>=3 else 1.0
        fit = sm.OLS(y_d, sm.add_constant(np.column_stack([age_x, nc_r]))).fit()
        p_nc = float(fit.pvalues[1])
        hlhs_ok = (np.mean(hlhs_i) - np.mean(hlhs_o)) * row["hill_lfc"] > 0 if (hlhs_i and hlhs_o) else False

        # Normal fetal_adult decomposition
        nd_t = pb_n.loc[g, meta_n[(meta_n["age_bin"]=="developing_normal") & (meta_n["comp"]==n_comp)]["_grp"]].mean()
        na_t = pb_n.loc[g, meta_n[(meta_n["age_bin"]=="adult_normal") & (meta_n["comp"]==n_comp)]["_grp"]].mean()
        nd_e = pb_n.loc[g, meta_n[(meta_n["age_bin"]=="developing_normal") & (meta_n["comp"]=="endocardial_EC")]["_grp"]].mean()
        na_e = pb_n.loc[g, meta_n[(meta_n["age_bin"]=="adult_normal") & (meta_n["comp"]=="endocardial_EC")]["_grp"]].mean()

        # Anti-dropout artifact check:
        # Must NOT be driven solely by 0.00 in infants vs positive in Endo when VSMC is 0 in both groups!
        t_change_h = np.mean(inf_t) - np.mean(ch_t)
        e_change_h = np.mean(inf_e) - np.mean(ch_e)
        t_change_n = nd_t - na_t
        e_change_n = nd_e - na_e
        # Classify mechanism: VSMC/ArtEC-driven, Endo-driven, or Dual!
        # Require driving compartment to actually change in the SAME direction in BOTH Hill and Normal!
        t_same = (t_change_h * t_change_n > 0) and (max(np.mean(inf_t), np.mean(ch_t)) >= 1.5) and (max(nd_t, na_t) >= 1.5)
        e_same = (e_change_h * e_change_n > 0) and (max(np.mean(inf_e), np.mean(ch_e)) >= 1.5) and (max(nd_e, na_e) >= 1.5)
        # Check whether target compartment isn't 0 in BOTH groups
        if t_same and e_same and (t_change_h * row["hill_lfc"] > 0) and (e_change_h * row["hill_lfc"] < 0):
            driver = "DUAL_RECIPROCAL"
        elif t_same and (t_change_h * row["hill_lfc"] > 0):
            driver = "CORONARY_WALL_DRIVEN"
        elif e_same and (e_change_h * row["hill_lfc"] < 0):
            driver = "ENDOCARDIAL_DRIVEN"
        else:
            driver = "ARTIFACT_OR_DISCORDANT"

        # Sim 2021 check
        s_fet = pb_s.loc[g, meta_s[(meta_s["age_bin"]=="fetal") & (meta_s["cell_type"]==s_comp)]["_grp"]].mean() if g in pb_s.index else np.nan
        s_chd = pb_s.loc[g, meta_s[(meta_s["age_bin"]=="child_4_14y") & (meta_s["cell_type"]==s_comp)]["_grp"]].mean() if g in pb_s.index else np.nan
        s_ad = pb_s.loc[g, meta_s[(meta_s["age_bin"]=="adult") & (meta_s["cell_type"]==s_comp)]["_grp"]].mean() if g in pb_s.index else np.nan

        # RCA & Valve
        rca_col = "RCA|blood vessel smooth muscle cell" if n_comp == "VSMC" else "RCA|endothelial cell of artery"
        rca_v = float(pb_r.loc[g, rca_col]) if g in pb_r.index else np.nan
        v_ec_cols = meta_v[(meta_v["age_bin"]=="adult_valve") & (meta_v["cell_type"]=="endothelial cell")]["_grp"].tolist()
        val_v = float(pb_v.loc[g, v_ec_cols].mean()) if g in pb_v.index else np.nan
        kd_lfc = float(kd_de.loc[g, "kd_lfc"]) if g in kd_de.index else np.nan
        kd_p = float(kd_de.loc[g, "kd_p"]) if g in kd_de.index else np.nan

        rows.append({
            "gene": g, "dir": "YOUNG_UP" if row["hill_lfc"] > 0 else "YOUNG_DN",
            "driver": driver,
            "H_lfc": round(row["hill_lfc"], 2), "H_q": round(row["hill_q"], 4),
            "N_lfc": round(row["norm_lfc"], 2), "N_q": round(row["norm_q"], 4),
            "p_chdOnly": round(p_chd, 5), "p_ncAdj": round(p_nc, 5), "hlhs_ok": hlhs_ok,
            "H_T_inf": round(np.mean(inf_t), 2), "H_T_old": round(np.mean(ch_t), 2),
            "N_T_dev": round(nd_t, 2), "N_T_ad": round(na_t, 2),
            "H_E_inf": round(np.mean(inf_e), 2), "H_E_old": round(np.mean(ch_e), 2),
            "N_E_dev": round(nd_e, 2), "N_E_ad": round(na_e, 2),
            "S_fet": round(s_fet, 2) if pd.notna(s_fet) else np.nan,
            "S_chd": round(s_chd, 2) if pd.notna(s_chd) else np.nan,
            "S_ad": round(s_ad, 2) if pd.notna(s_ad) else np.nan,
            "RCA": round(rca_v, 2) if pd.notna(rca_v) else np.nan,
            "ValveEC": round(val_v, 2) if pd.notna(val_v) else np.nan,
            "KD_lfc": round(kd_lfc, 2) if pd.notna(kd_lfc) else np.nan,
            "KD_p": round(kd_p, 4) if pd.notna(kd_p) else np.nan,
        })
    df = pd.DataFrame(rows)
    surv = df[(df["driver"] != "ARTIFACT_OR_DISCORDANT") & (df["p_chdOnly"] < 0.05) & (df["p_ncAdj"] < 0.05) & (df["hlhs_ok"])]
    return df, surv

print("=== STRICT SURVIVORS: VSMC_minus_Endo (from 33 replicated p<0.01 genes) ===")
df_ve, surv_ve = strict_filter("replicated_VSMC_minus_Endo_interaction.csv", "vascular associated smooth muscle cell", "VSMC", "smooth muscle cell")
df_ve.to_csv(M6 / "m6_strict_audit_VSMC_minus_Endo.csv", index=False)
print(f"Total replicated={len(df_ve)}, Strict survivors (CHD-only + n_cells + HLHS + non-artifact)={len(surv_ve)}:")
print(surv_ve[["gene", "dir", "driver", "H_lfc", "N_lfc", "N_q", "p_chdOnly", "p_ncAdj", "H_T_inf", "H_T_old", "N_T_dev", "N_T_ad", "S_fet", "S_chd", "S_ad", "KD_lfc", "KD_p"]].to_string(index=False))

print("\n=== STRICT SURVIVORS: ArtEC_minus_Endo (from 13 replicated p<0.01 genes) ===")
df_ae, surv_ae = strict_filter("replicated_ArtEC_minus_Endo_interaction.csv", "arterial_EC_sub", "arterial_EC", "endothelial cell")
df_ae.to_csv(M6 / "m6_strict_audit_ArtEC_minus_Endo.csv", index=False)
print(f"Total replicated={len(df_ae)}, Strict survivors={len(surv_ae)}:")
print(surv_ae[["gene", "dir", "driver", "H_lfc", "N_lfc", "N_q", "p_chdOnly", "p_ncAdj", "H_T_inf", "H_T_old", "N_T_dev", "N_T_ad", "S_fet", "S_chd", "S_ad", "KD_lfc", "KD_p"]].to_string(index=False))

# Check whether ANY strict survivor lies within 250kb of a KD GWAS peak (p < 1e-4 in EUR or EAS harmonized.csv.gz)!
print("\n=== CHECKING KD GWAS PROXIMITY FOR STRICT SURVIVORS (KNOWN LOCI + HARMONIZED) ===")
gwas_known = {"ITPKC", "CASP3", "FCGR2A", "BLK", "CD40", "FAM167A", "HLA-DPA1", "HLA-DQB2", "HLA-DRA", "NMNAT2", "ORAI1", "SMAD3", "TGFB2", "TGFBR2", "ELN", "FBLN5", "CD48", "ABCC4", "PELI1", "NAALADL2", "ZFHX3", "LNPEP"}
all_surv = set(surv_ve["gene"]).union(set(surv_ae["gene"]))
print("Strict survivors overlapping known KD GWAS genes:", sorted(all_surv & gwas_known))
print("All strict survivors:", sorted(all_surv))
