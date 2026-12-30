# medRxiv Submission Guide — Kawasaki Disease Preprint Package

## Package Contents
- **`Kawasaki_Disease_Preprint_medRxiv.pdf`**: Ready-to-upload main manuscript PDF covering the entire end-to-end study (M1 Genetics, M2/M4 Epidemiology & 47-prefecture TWFE & 22-year regional contrasts, M3 Multi-cohort blood transcriptomics, M5/BlindSpots/M7 10-project sequencing forensics, Host04–06 Japanese survey bounds, and M6 5-atlas heart development), with embedded 300 DPI Figures 1–5, Tables 1–4, mandatory medRxiv declarations, and 25 PubMed-verified references.
- **`manuscript_medrxiv.md`**: Editable Markdown source (edit author name, affiliation, email, ORCID, funding, and GitHub/Zenodo link here, then re-run `build_medrxiv_pdf.py` to rebuild the PDF in 2 seconds).
- **`manuscript_medrxiv.html`**: Styled HTML version of the manuscript.
- **`figures/`**: Standalone 300 DPI PNGs (`fig1_epi_gen_blood.png` through `fig5_model_and_roadmap.png`) in case you also want to upload separate figure files or post to journals later.
- **`Supplementary_Table_S1_Negative_Null_Ledger.csv`**: Full auditable negative-and-null ledger (62 structured records across M1–M7) ready to upload to medRxiv as a Supplementary File.
- **`build_medrxiv_pdf.py`**: One-command local PDF rebuilder (`./.venv/bin/python preprint_medrxiv/build_medrxiv_pdf.py`).

## 5-Minute Checklist Before Clicking Submit on medRxiv
1. **Fill in Author Metadata** in `manuscript_medrxiv.md` (lines 5–9 & Declarations):
   - `[First Author Name]`
   - `[Department / Institution / Independent Researcher, City, Country]`
   - `[email@domain.com]` and `[0000-0000-0000-0000]` (ORCID — medRxiv requires a valid ORCID for the corresponding author)
   - `[GitHub / Zenodo repository URL upon posting]` (create a quick public GitHub repo or Zenodo record with `src/` + `Supplementary_Table_S1_Negative_Null_Ledger.csv` so reviewers/readers can reproduce everything!)
2. **Rebuild PDF** after editing metadata:
   ```bash
   /Volumes/NVME/kawasaki/.venv/bin/python /Volumes/NVME/kawasaki/preprint_medrxiv/build_medrxiv_pdf.py
   ```
3. **Recommended medRxiv Category:**
   - Primary Subject Area: **Pediatrics** (or **Infectious Diseases (except HIV/AIDS)** / **Cardiovascular Medicine**)
   - Article Type: **Original Research**
4. **Files to Upload on medRxiv (`submit.medrxiv.org`):**
   - **Manuscript:** `Kawasaki_Disease_Preprint_medRxiv.pdf` (single merged PDF with figures & tables inline — medRxiv's preferred format!)
   - **Supplementary Material:** `Supplementary_Table_S1_Negative_Null_Ledger.csv`
5. **medRxiv Screening Tips (Already Satisfied in Our Draft):**
   - Ethics/IRB statement explicitly notes 100% secondary analysis of public de-identified datasets (no human subjects recruited).
   - Funding, Competing Interests, Data Availability (with all accession IDs), and AI Assistance Disclosure are all included.
   - No clinical treatment recommendations or unverified causal claims (every confounder and limitation is explicitly declared).
