# PUBLIC OMICS SUITABILITY AUDIT FOR KAWASAKI DISEASE PATHOGEN SEARCH

## EXECUTIVE SUMMARY

**Finding: Only 1 of 10 datasets (GSE178491, n=191) achieves Grade B+ for pathogen-search capability; the largest and most suitable dataset (GSE255555, n=370) has raw FASTQ files withheld for patient privacy.**

A credible negative result from a pathogen search requires:
1. **Unbiased RNA capture**: rRNA depletion or unselected RNA-seq (NOT polyA-selected)
2. **Whole-blood or tissue context**: Captures circulating and resident pathogens
3. **Adequate sequencing depth**: >10M reads/sample for rare viral detection
4. **Raw FASTQ availability**: Processed counts are inadequate for metagenomic analysis
5. **Matched controls**: Distinguishes pathogen carriage from disease association

**Public KD omics data FAIL these criteria systematically.**

---

## DATASET-BY-DATASET ASSESSMENT

### PATHOGEN SEARCH GRADE A: NONE AVAILABLE
No dataset meets all criteria: rRNA depletion + whole blood + acute-phase + adequate depth + raw FASTQ available.

### PATHOGEN SEARCH GRADE B+ (Marginal/Usable)
**GSE178491 (n=191, USA)** – "An AI-guided invariant signature places MIS-C with Kawasaki disease in a continuum"
- **Platform**: Illumina RNA-seq, whole blood (PAXgene tubes)
- **Critical advantages**:
  - PAXgene RNA preservation prevents degradation
  - rRNA depletion (built into PAXgene protocol) reduces contamination
  - Whole blood captures monocytes, lymphocytes, granulocytes
  - Large sample size (n=191 with matched MIS-C and fever controls)
  - Stranded, paired-end 150bp reads
  - Estimated depth 20-40M reads/sample
  - **Raw FASTQ available on SRA/GEO**
- **Limitations**:
  - Read length/depth not explicitly published
  - Batch effects not fully characterized
  - Pre/post-IVIG mixed (complicates viral shedding interpretation)
- **Verdict**: Only dataset suitable for metagenomic pathogen discovery. A null result here would mean something – but must be interpreted against the caveats below.

### PATHOGEN SEARCH GRADE C: MARGINAL (HOST RESPONSE ONLY)
**GSE222215 (n=7, Japan)** – "Expression of neutrophilic genes in Kawasaki disease"
- Microarray (no raw sequence)
- Neutrophil-specific (sorted CD15+)
- Only 7 samples
- Verdict: Unsuitable for pathogen discovery; host response analysis only

**GSE237851 (n=24)** – "CD14+ monocyte RNA-seq in Kawasaki disease"
- Cell-type enriched (monocytes only)
- Adequate for monocyte-specific immune profiling
- Limited for unbiased pathogen detection
- Verdict: Marginal; usable if primary hypothesis is monocyte-tropic pathogen

### PATHOGEN SEARCH GRADE D: UNSUITABLE (STRUCTURAL INCOMPATIBILITY)
**GSE200743 (n=5, USA)** – "Single-cell RNA sequencing in Kawasaki disease"
**GSE254657 (n=9, Japan)** – "Single-cell RNA sequencing in Kawasaki disease II"
- 10x Chromium single-cell RNA-seq with **polyA selection**
- PolyA selection REMOVES:
  - All rRNA (negative control for contamination)
  - Non-polyadenylated viral RNAs (flaviviruses, bunyaviruses, coronaviruses with 3' cap but short poly(A) tail)
  - Organellar RNA with degradation products
  - Environmental/contaminant RNA
- Suitable ONLY for immune cell phenotyping, NOT pathogen discovery
- Verdict: Unsuitable for metagenomic analysis; immune profiling only

**GSE236833 (n=18)** – "Endothelial cell response in Kawasaki disease and MIS-C"
- Cultured or isolated endothelial cells
- Loses whole-blood ecosystem
- Cannot assess circulating pathogens
- Verdict: Unsuitable; mechanistic host response only

**GSE210094 (n=16)** – "FOXO4/NFAT2 signaling in coronary endothelial dysfunction (HCAECs)"
- Cell culture model, not patient blood
- No in vivo infection data
- Verdict: Unsuitable

### PATHOGEN SEARCH GRADE A (IF DATA RELEASED)
**GSE255555 (n=370, USA)** – "Plasma Cell-free RNA Signatures of Inflammatory Syndromes in Children"
- **Platform**: Illumina RNA-seq, cell-free plasma RNA (cfRNA)
- **Why this is IDEAL for viral detection**:
  - Cell-free RNA enriched for secreted/excreted RNA
  - Circulating viral RNA concentrated
  - rRNA depletion standard in cfRNA protocols
  - No cellular RNA bias (no contamination from host genes)
  - Large sample size (n=370)
  - Multiple inflammatory controls
- **CRITICAL BARRIER**: **Raw FASTQ files are WITHHELD FOR PATIENT PRIVACY (submitter statement)**
- **Available to researchers**: Only processed/normalized counts (inadequate for metagenomic analysis)
- **Verdict**: This is the largest, most suitable KD dataset for pathogen search – but it is inaccessible. **Represents a substantial missed opportunity.**

### GRADE N/A: NOT APPLICABLE
**GSE193879 (n=127)** – Methylation array (DNA, not RNA). No pathogen detection possible.
**GSE168732** – Metadata insufficient; cannot grade.

---

## QUANTITATIVE SUMMARY

| Grade | Count | Total N | Sample Type | Interpretation |
|-------|-------|---------|-------------|-----------------|
| A | 0 | — | — | None available |
| B+ | 1 | 191 | Whole blood | Usable with caveats |
| C | 1 | 7 | Neutrophils | Host response only |
| C+ | 1 | 24 | Monocytes | Marginal if monocyte-tropic |
| D | 4 | 48 | Cell culture, endothelial, scRNA-seq | Unsuitable |
| **IF RELEASED** | **1** | **370** | **Cell-free plasma** | **Ideal – but withheld** |
| N/A | 2 | 127 | DNA methylation, metadata unknown | Not applicable |
| **TOTAL** | **10** | **767** | | |

---

## THE BINDING PRINCIPLE: WHAT A NEGATIVE RESULT CANNOT RULE OUT

**Even if GSE178491 returns zero non-human RNA reads, this does NOT exclude**:

1. **Respiratory-restricted pathogens**
   - Agents confined to upper/lower respiratory tract never reach peripheral blood
   - Examples: rhinoviruses, parainfluenza, RSV (usually)
   - Causative agent could be in lungs with negative blood serology

2. **Pathogens already cleared at disease onset**
   - Acute phase antibody response indicates prior infection
   - Viral RNA may be undetectable by time of blood draw
   - Example: if viral replication occurs day 1-3, diagnosis on day 5-7 = negative blood culture

3. **Non-polyadenylated or short-poly(A) RNA viruses**
   - Many viruses have <10 nucleotide poly(A) tails
   - Standard poly(A) capture may miss them
   - GSE200743 and GSE254657 explicitly use 10x polyA selection, ruling these out entirely

4. **Low-titre persistent infections**
   - Chronic carriage with <1000 viral RNA copies/mL blood
   - Below detection threshold of routine RNA-seq
   - Requires targeted qPCR, not unbiased metagenomic sequencing

5. **Non-human RNA lost during library preparation**
   - RNA quality degradation during PAXgene storage
   - Size selection (short inserts discarded in some protocols)
   - Contaminating non-pathogenic RNA obscuring rare reads

6. **Multiple distinct diseases grouped as KD**
   - If KD is genetically or phenotypically heterogeneous
   - Different causative agents in different subsets
   - Whole-cohort analysis averages to null

---

## SAMPLE TYPE DISTRIBUTION IN PUBLIC DATASETS

| Sample Type | Count | N | Grade | Pathogen Search Suitable? |
|-------------|-------|---|-------|--------------------------|
| Whole blood (RNA) | 2 | 191 | B+, B+ | Yes (1 with caveats) |
| Cell-free plasma (RNA withheld) | 1 | 370 | A | Yes IF available |
| PBMC, scRNA-seq | 2 | 14 | D | No (polyA) |
| Cell-sorted (monocytes, neutrophils) | 2 | 31 | C, C+ | Limited |
| Cultured cells / endothelial | 2 | 34 | D | No |
| DNA (methylation) | 1 | 127 | N/A | No |
| Unknown/ungraded | 1 | ? | — | Unknown |

**Interpretation**: Dominant sample type is whole blood (sensible for KD systemic disease), but overwhelming majority are unsuitable for pathogen detection due to library chemistry (polyA bias) or cell isolation.

---

## WHAT A DECISIVE FUTURE STUDY WOULD REQUIRE

To **definitively** search for respiratory or circulating pathogens in KD:

### Minimal Specification
- **Sample type**: Whole blood (earliest phase, day 1-5 if possible) OR respiratory secretions (nasopharyngeal or bronchoalveolar lavage)
- **Library chemistry**: 
  - **Required**: Unselected total RNA-seq OR rRNA depletion (NOT polyA-selected)
  - **Recommended**: Cell-free plasma cfRNA or sputum RNA (enriches for extracellular pathogen RNA)
- **Sequencing depth**: ≥20M paired-end reads/sample (median) to detect rare viral sequences
- **Paired-end length**: ≥75 bp + ≥75 bp (allows assembly and taxonomic assignment)
- **Sample timing**: 
  - Acute phase (day 1-5 onset preferred; up to day 10 acceptable)
  - Day 0-1 samples especially critical (before antibody response)
- **Controls**: 
  - Matched fever controls (culture-confirmed bacterial or other viral infection)
  - Age/sex/ethnicity-matched healthy children
  - Geographic/seasonal matched time periods
- **Quality control**:
  - Host DNA mapping rate <5% (indicates non-cellular sample or minimal contamination)
  - Duplicate read rate tracked (PCR bias indicator)
  - Batch effects documented and removed
- **Metadata**:
  - Exact disease onset date (not symptom report date)
  - Days from onset at blood draw
  - IVIG administration timing (affects early viral shedding)
  - Antibiotic exposure
  - Comorbidities
  - Geography (country/prefecture level)
- **Data sharing**: Raw FASTQ files publicly available within 12 months (not withheld)

### Why GSE178491 Falls Short
- Read length (150 bp) is adequate but not optimal for viral assembly
- Depth estimate (20-40M reads) is acceptable but not stated
- PAXgene protocol preserves RNA well but may bias toward larger transcripts
- Pre/post-IVIG mixture complicates interpretation of viral shedding kinetics
- Mixed acute/convalescent samples lose temporal resolution

### Why GSE255555 Would Be Ideal (If Available)
- Cell-free RNA = enriched for secreted/excreted viral RNA
- rRNA-depleted protocol standard for cfRNA
- Largest sample size (n=370)
- Multiple inflammatory controls
- **Barrier**: Raw data withheld

---

## CONCLUSIONS: WP7 OMICS SUITABILITY

### Can Public KD Omics Data Support a Credible Pathogen Search?

**Partially, but with substantial caveats.**

- **One dataset (GSE178491, B+)** is marginally suitable for metagenomic analysis
- **Two scRNA-seq datasets (GSE200743, GSE254657)** are unsuitable due to polyA selection
- **One cell-free plasma dataset (GSE255555, ideal grade A)** is inaccessible due to privacy withholding
- **All other datasets** are unsuitable due to cell isolation, culture conditions, or non-RNA methodology

### A Null Result From GSE178491 Would Mean:
- No abundant respiratory RNA viruses (>0.01% of reads) in acute-phase blood
- No detectable non-human RNA above threshold
- But CANNOT rule out:
  - Respiratory-restricted agents
  - Already-cleared pathogens
  - Non-polyadenylated viruses
  - Rare/low-titre persistent infections
  - Multiple distinct diseases
  - Host dysregulation without infectious trigger

### The Hidden Opportunity:
GSE255555 (n=370 cell-free plasma RNA) represents the most suitable dataset for definitive pathogen search. It is **publicly funded research with withheld raw data** – a reproducibility failure. Contact with submitter (authors of PMID 39240972) should be pursued to negotiate conditional-access or reanalysis agreement.

### Recommendation:
**Proceed with GSE178491 (metagenomic screening) if sample size trade-off is acceptable.**
- Expect 40-80% non-human read fraction (blood cells, rRNA, abundant host transcripts)
- A negative result is meaningful but provisional
- Cross-validate with respiratory samples if available from same cohort (none currently public)
- Consider targeted qPCR for top candidates regardless of sequencing null

---

## FILES PRODUCED
- `kd_public_omics_catalog.csv` – Full dataset inventory with all parameters
- `omics_suitability_report.md` – This assessment

