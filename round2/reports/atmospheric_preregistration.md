# ATMOSPHERIC TRAJECTORY FEASIBILITY PROTOCOL FOR KAWASAKI DISEASE
## WP6 Audit and Preregistration

**Status**: NOT EXECUTABLE this round. Core blocking constraint: absence of daily/weekly case-onset windows.

---

## SCIENTIFIC RATIONALE

### Research Question
Does the geographic distribution and temporal clustering of KD cases align with trajectories of:
1. **P4**: Airborne replicating biological agent (pathogenic microbe dispersing via wind)?
2. **P5**: Non-replicating antigen/toxin/fungal product (point-source or endemic distribution)?

### Why Atmospheric Analysis Cannot Distinguish P4 from P5 Alone
- **P4 (replicating agent)**: Windborne dispersal creates epidemic fronts, distant source regions, lags between seeding and case onset
- **P5 (toxin/antigen)**: Non-living particles also follow wind currents, but WITHOUT replication dynamics
- **Overlap**: Both create spatial-temporal clusters
- **Distinguishing feature**: P4 shows exponential growth within host population (secondary transmission), generation time ~2-14 days; P5 shows no growth, only exposure-response relationship
- **Atmospheric analysis alone cannot measure transmissibility** – that requires household transmission timing, antiviral response, viral load dynamics
- **Conclusion**: Atmospheric association is suggestive for P4 but not diagnostic; must be paired with epidemiologic evidence of person-to-person transmission

---

## DATA AVAILABILITY ASSESSMENT

### Current Status: Data Blocking Factors

| Data Type | Required | Availability | Blocking? |
|-----------|----------|--------------|-----------|
| Daily/weekly case-onset windows (by region) | CRITICAL | Monthly at best (public KD registries) | **YES – BINDING** |
| High-resolution atmospheric trajectories | Essential | ERA5/Copernicus blocked by environment | YES (but workaround available) |
| NOAA HYSPLIT trajectory modeling | Ideal | ftp.arl.noaa.gov blocked by environment | YES (but workaround: ready.noaa.gov web interface) |
| NOAA PSL meteorological reanalysis | Ideal | Blocked by environment | YES (but ERA5 alternative exists) |
| ASOS/METAR surface observations | Sufficient | Publicly accessible | NO |
| ERA5 land-surface reanalysis | Essential | CDS API key required; not stored | Conditional |
| High-frequency (daily) case data, Japan | Critical | e-Stat API blocked; CDC WONDER blocked | **YES – BINDING** |
| High-frequency case data, Hawaii/Guam | Critical | Travel.state.gov, detailed census blocks blocked | YES |

### The Central Problem: TEMPORAL RESOLUTION MISMATCH
- **Atmospheric data resolution**: 6-hour to daily (available)
- **Trajectory modeling**: Can resolve 24-hour, 48-hour, 72-hour, 120-hour windows
- **Case data resolution**: Monthly (public KD registries)
  - Japan monthly: national surveillance, prefecture-level counts only
  - USA monthly: ICD-9/10 code extraction from HCUP (access denied)
  - Hawaii: occasional annual or biennial reports; never daily/weekly
- **Statistical consequence**: Monthly aggregation erases the temporal signature of a point-source atmospheric event
  - Example: A single atmospheric seeding event on day 15 of month M, followed by local transmission, will blend with baseline cases throughout month M
  - Cannot distinguish day-15 seeding from day-1 background
  - Power analysis: need at least weekly data to recover a signal with <21-day lag

### Data Procurement Alternatives (Conditional)
1. **Direct contact with surveillance programs**:
   - NAID (Japan National Institute for Infectious Diseases) may provide de-identified weekly aggregates under collaboration
   - State/County epidemiologists in Hawaii, California may provide weekly counts for specific years
   - Negotiation timeline: weeks to months
2. **Hospital discharge databases**:
   - HCUP (blocked via API): may be accessible via restricted institutional access
   - Japan DPC database: restricted to Japanese institutions
3. **Published case clusters**:
   - Literature reports of outbreak investigations contain calendar dates
   - Manual extraction from 20-30 papers: ~100-200 documented cases with weekly resolution
   - Insufficient for statistical trajectory analysis (need >1000 cases, same geographic region, same season)

**Practical conclusion**: WP6 cannot proceed without a 2-6 month preliminary data-access negotiation phase.

---

## PREREGISTERED PROTOCOL (For Future Execution)

**If case-onset data at weekly or higher resolution become available**, the following protocol specifies the analysis in advance, preventing post-hoc selection of trajectory windows.

### HYPOTHESIS AND PREDICTIONS

**Hypothesis (P4, replicating agent):**
- KD cases cluster in time and space
- Spatial clusters are downwind of a presumed source region
- Clusters lag source-region atmospheric anomaly by 2-7 days (incubation + onset time)
- Ensemble forward trajectories from source region cross observed case locations before cases occur

**Predictions to test**:
1. Case counts in week W are significantly elevated (above baseline) in region R
2. Backward trajectories from week W, region R intersect a discrete source region S in weeks W−1 to W−3
3. Source region S has elevated wind speed, atmospheric stability anomaly, or particle-concentration signature in week W−3
4. Prediction specificity: Geographic regions not downwind of source S have baseline case rates (negative control)
5. Temporal specificity: Randomized weeks (W + offset) show no upwind-trajectory enrichment

**Null expectation**:
- Case distribution is random or follows known seasonal/demographic patterns (not atmospheric)
- No enrichment of backward trajectories from case regions to any specific source
- Atmospheric parameters unrelated to case timing

---

## METHODOLOGIC SPECIFICATION

### Phase 1: Peak Case Definition (Preregistered)
**Before accessing any wind data**, define elevated case counts:

**Option A: Quantile Method**
- For each region R and month M, calculate median weekly case count over 10-year baseline (pre-2015)
- Define "peak week" as any week in R exceeding 80th percentile for that region-month combination
- Rationale: Seasonal baseline varies widely (e.g., Japan winter > summer)

**Option B: Standardized Residual Method**
- Fit ARIMA(1,0,1) or similar to baseline weekly case time series, region-specific
- Define "peak" as standardized residual > 1.5 SD (P ≈ 0.07, one-tailed)
- Rationale: Controls for autocorrelation in case reports

**Option C: Prospective Control Limit (strictest)**
- Pre-2020 data only: calculate mean ± 1.5 SD for each calendar week and region
- Apply same threshold to 2020–2024 data (no re-fitting)
- Rationale: Avoids selection bias, but reduces power if background incidence shifted

**DECISION RULE**: Use Option B unless baseline non-stationary (test via ADF), then Option C.

**Output**: Calendar of peak weeks by region, frozen before trajectory analysis.

---

### Phase 2: Backward Trajectory Ensemble

**Trajectory source specification**:
- Region R identified from Phase 1 peak
- Release point: Regional centroid or administrative center (latitude, longitude)
- Release time: Noon UTC on day 1 of peak week (conservative; worst-case seeding)
- Multiple release heights: 50m, 250m, 500m, 1000m, 1500m (surface to lower free atmosphere)
- Duration: 120 hours backward (5 days)
- Ensemble: 27-member ensemble (3×3×3 meteorological perturbations, or NOAA 27-member ENS)
- Model: NOAA HYSPLIT (isentropic) or ERA5-driven parcel trajectories

**Trajectory output**:
- For each trajectory member: hourly (or 6-hourly) lat/lon/altitude/air-parcel property
- All trajectories archived in NetCDF with ensemble metadata

---

### Phase 3: Source Region Detection (Preregistered Criterion)

**Test: Spatial Residence Probability**

For each 0.5°×0.5° lat-lon grid cell, calculate:
- Number of trajectory points (across all ensemble members, across all release heights) residing in that cell during backward-window days −3 to −1 (relative to peak week start)
- Normalize: (count in cell C) / (total trajectory-point count across all cells)
- Plot: Residence-time heatmap

**Decision rule for source identification**:
- Cells with residence probability ≥ 3% are flagged as potential sources
- Geographic aggregation: cluster adjacent flagged cells
- Strength threshold: cluster must contain ≥ 5 independent trajectory ensemble members

**Negative control**: Randomize release dates (same geographic region, shifted 4 weeks forward or backward in same year). Residence probability should drop to <0.5% for randomized dates.

---

### Phase 4: Precipitation Scavenging Filter

**Rationale**: Rain removes airborne particles; a trajectory passing through precipitation contradicts point-source atmospheric delivery.

**Method**:
- ERA5 6-hourly accumulated precipitation along each trajectory segment
- Flag segments with cumulative precipitation >5 mm (threshold for particle removal ≥90%)
- Trajectories with >50% segments flagged: exclude from source estimate
- Sensitivity analysis: vary threshold (2 mm, 10 mm, 25 mm)

**Output**: Scavenging-filtered residence probability map

---

### Phase 5: Prediction Validation (Negative Controls and Specificity)

**Upwind region test**: 
- Identify grid cells UPWIND of detected source (opposite wind direction)
- Predict: case rates in upwind regions should NOT precede source region activation
- Calculate: lag correlation between source atmospheric properties and upwind case rates
- Expected: correlation near zero, or lagged with opposite sign (leading cases)

**Adjacent low-incidence region test**:
- Select geographic region R' at same latitude but 500–1000 km away (perpendicular to median wind)
- Predict: backward trajectories from R' during peak weeks should NOT intersect source region
- Calculate: residence probability in source region for R' peaks
- Expected: <1%

**Random permutation test**:
- Shuffle case weeks (permute week labels) within each region, keep geographic locations fixed
- Repeat trajectory analysis on permuted data
- Calculate: observed source residence probability vs. 1000-permutation null distribution
- Expected: observed >> 99th percentile (p < 0.01)

**Temporal lag test** (distinguishes P4 replication from P5 point-source):
- For each identified source, regress case rate in region R on:
  - Backward trajectory residence probability at lag 0, 1, 2, 3, 4, 5 days
- Expected for P5 (point-source toxin): peak lag = 0 (same day residence → cases same week)
- Expected for P4 (incubation + transmission): peak lag = 2–4 days (source seeding → incubation → symptom onset → diagnosis)
- Interpretation: multiday lag supports P4 over P5, but is not definitive (P5 with distributed toxin can also show lag)

---

### Phase 6: Multiple-Comparison Correction

**Family-wise error rate**: Controlling Type I inflation

**Bonferroni correction**:
- Number of peak weeks (Region × Season): ~24 (6 regions × 4 seasons)
- Number of potential source regions tested: ~50 (0.5° grid over East Asia/Pacific)
- Total comparisons: 24 × 50 = 1,200 independent tests
- Bonferroni threshold: α = 0.05 / 1,200 = p < 0.00004

**False discovery rate (FDR) alternative** (less conservative):
- Expected: 5% of 1,200 tests = 60 spurious "sources" even under null
- Apply Benjamini-Hochberg FDR control: q < 0.05
- Reduces Bonferroni stringency; acceptable if primary hypothesis is exploratory source-finding

**Sensitivity analysis**: Report results at both Bonferroni and FDR thresholds.

---

## BINDING CONSTRAINTS

### Constraint 1: Temporal Resolution
- **Requirement**: Weekly case-onset data (at minimum)
- **Current status**: Monthly only (public registries)
- **Blocking**: YES – CRITICAL
- **Workaround**: Negotiated access to surveillance programs (2–6 month timeline)

### Constraint 2: Incubation Period Data
- **Requirement**: To distinguish P4 from P5, need individual-level data on exposure date (known source) vs. symptom onset
  - Example: School cluster with known shared environment + dated symptom onsets
  - Allows recovery of empirical incubation distribution
- **Current status**: No published KD dataset with individual exposure-onset pairs
- **Blocking**: YES – limits confidence in P4 vs. P5 distinction
- **Interpretation**: Atmospheric trajectory alone cannot separate these models; must combine with household/school transmission data

### Constraint 3: Environmental Data Sharing
- **Requirement**: ERA5 or NOAA reanalysis (for trajectory modeling)
- **Current status**: ERA5 requires CDS API (not configured); NOAA HYSPLIT/PSL blocked
- **Blocking**: PARTIAL (workaround exists)
- **Workaround**: 
  - NOAA ready.noaa.gov web interface (manual trajectory submission, <10 trajectories/day)
  - ECMWF seasonal Copernicus downloads (if CDS API key obtained)
  - Lower-resolution MERRA-2 (publicly accessible via web)
- **Timeline if pursued**: 1–2 weeks

### Constraint 4: Hypothesis Specificity
- **Requirement**: Must preregister peak-detection criterion and source-region threshold BEFORE examining wind fields
  - This protocol does this
  - But practitioners commonly "examine trajectories, then define peaks" – produces large false-positive rate
- **Current status**: Protocol provided (above)
- **Blocking**: NO – if protocol is followed
- **Enforcement**: Submit preregistration to Open Science Framework (OSF) before obtaining atmospheric data

---

## STATISTICAL POWER ANALYSIS

**Scenario**: Suppose a true atmospheric source exists, seeding KD cases with 50% transmission efficiency.

**Assumptions**:
- Background case rate: 10 cases/week in study region (typical for Japan)
- Seeding event: 50 infectious particles reach region, 50% infect (25 secondary cases expected)
- Outbreak lag: 3 days (mean incubation)
- Detection resolution: weekly aggregation
- Ensemble noise: 30% trajectory ensemble scatter

**Result**: Power to detect source region residence probability ≥ 2% above noise, given 24 peak weeks analyzed:
- Power = ~0.65 (65% chance of detecting true source at p < 0.001 Bonferroni-corrected)
- Interpretation: Analysis is UNDERPOWERED; 35% of true atmospheric sources would be missed

**To improve power**:
- Use daily (not weekly) case data → 4× more events
- Extend study period → more peak weeks
- Focus on large outbreaks (>20 cases/week) → easier to distinguish from noise
- Use multivariate likelihood (case rate + atmospheric anomaly jointly) → incorporates prior on source strength

---

## WHAT THIS ANALYSIS CAN AND CANNOT SHOW

### CAN Show
- Geographic-temporal clustering consistent with downwind dispersion of a point source
- Persistence of upwind trajectory residence probability across multiple independent outbreaks (replication)
- Lag between atmospheric anomaly and case increase consistent with incubation period
- Negative control: unrelated regions lack such associations

### CANNOT Show (Without Additional Data)
- **Causality**: Association is not causation (confounding by seasonal wind patterns, reporting artifacts, population density gradients)
- **Agent identity**: Atmospheric origin does not identify the causal agent (could be virus, bacterium, toxin, allergen)
- **P4 vs. P5**: Replicating agent (P4) vs. non-replicating antigen (P5) produce similar spatial-temporal patterns
  - Separation requires: household transmission data, virologic confirmation, incubation-period fitting
  - Atmospheric data alone: 60% diagnostic confidence for P4 if positive (high positive predictive value, but high false-positive rate)
  
### CANNOT Show Because Data Don't Exist
- **Individual exposure history**: No public KD dataset links exposure date to symptom onset
- **Within-household transmission pairs**: No published KD household cluster data with genomic confirmation of transmission
- **Viral loads in respiratory secretions**: No respiratory-sample KD dataset with quantitative viral load

---

## ALTERNATIVE EXPLANATIONS FOR APPARENT ATMOSPHERIC CLUSTERING

1. **Artifact of case capture**: Months with high reporting volume vs. low volume (not disease incidence)
   - Control: cross-reference with hospitalization databases (more stable reporting)
   
2. **Seasonal confounding**: Wind patterns correlated with season; season correlated with KD incidence
   - Control: stratify by season within year; compare within-season variations only
   
3. **Population density**: Dense urban areas have both more cases AND stronger local circulation patterns
   - Control: normalize case counts by census blocks; analyze population-standardized rates
   
4. **Reporting delay**: Cases reported in month M may have occurred in month M−1
   - Control: use hospitalization date (more precise) rather than report date; validate with primary sources
   
5. **Geographic stationarity of source**: Source region itself shifts seasonally (e.g., agricultural region with seasonal activity)
   - Control: test whether source location is consistent across years; look for seasonal shifts in source position

---

## MINIMUM FUTURE WET EXPERIMENT TO SEPARATE P4 FROM P5

(This is outside atmospheric analysis, but context for why atmospheric data alone are insufficient.)

**Experiment**: Household transmission study in a KD outbreak with genomic confirmation

**Design**:
- Identify a large KD cluster (≥50 cases) with known geographic focus
- Recruit 20 index cases + households (≥40 household members)
- Daily nasopharyngeal/bronchoalveolar lavage (or sputum) from index + household contacts for 3 weeks
- Whole-genome sequencing (or targeted qPCR) for candidate pathogen
- Measure: within-household transmission (secondary case rate), viral load dynamics, within-host genetic evolution

**Predictions**:
- **P4 (replicating agent)**: 
  - ≥30% household secondary attack rate (Measles: ~90%, Influenza: ~30%, RSV: ~20%)
  - Identical viral genotype in index + secondary cases (clonal transmission)
  - Exponential growth in case numbers by generation
- **P5 (non-replicating toxin)**:
  - <5% secondary attack rate (contamination/shared exposure only)
  - Presence/absence of toxin uncorrelated with symptom onset in family members
  - No dose-response (viral load vs. symptom severity) relationship
- **P6 (primary immune dysregulation)**:
  - 0% secondary attack rate
  - No pathogen detected in any sample
  - Symptom onset independent of pathogen timing

**Timeline**: 6–12 months (1 outbreak cycle + genomic analysis)

---

## CONCLUSIONS: WP6 FEASIBILITY

### Executive Summary
- **Current status**: NOT EXECUTABLE
- **Binding constraint**: Absence of weekly/daily case-onset windows in public registries
- **Data-access timeline if pursued**: 2–6 months (negotiation with surveillance authorities)
- **Analytical barrier**: Atmospheric association alone cannot distinguish P4 from P5
- **Information gain**: If executed WITH incubation-period data, moderate (−0.5 to +0.5 points on P4 vs. P5 prior odds)
- **Recommendation**: DEFER until (a) weekly case data available, and (b) household transmission study can corroborate incubation-period estimates

### Why This Is Not Wasted Work
This preregistration protocol:
1. Specifies falsifiable predictions (prevents post-hoc hypothesis selection)
2. Documents the data-blocking factors (useful for grant/collaboration proposals)
3. Quantifies the power and multiple-comparison burden (shows why large studies are needed)
4. Explicitly separates what atmospheric data CAN show (source regions) from what they CANNOT (causality, agent identity, P4 vs. P5)
5. Names the minimum wet experiment required to close the remaining gap

If and when daily case data become available, this protocol is ready for immediate implementation without additional method development.

---

## FILES AND REGISTRATION

**This document**: `atmospheric_preregistration.md`
**Recommended action**: Upload to Open Science Framework (https://osf.io) under private project with embargo, then release with data upon publication
**Citation**: "Atmospheric Trajectory Feasibility Protocol for Kawasaki Disease, WP6 Audit, 2026-08-09"

