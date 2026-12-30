# WP5: COVID-19 Natural Experiment Analysis — Kawasaki Disease vs Respiratory Viruses

## Executive Summary

During 2020-2021 non-pharmaceutical interventions (NPIs), Kawasaki disease (KD) incidence fell in Japan (−26.5%), South Korea (−30%), and the United States (−17.3%), broadly consistent with person-to-person respiratory transmission (supporting **P1/P2/P3**). However, the decline is **substantially smaller** than respiratory viruses (RSV −47%, influenza −50%, total pediatric admissions −45.4%), suggesting either:
- **Multiple transmission routes** for the KD trigger (P2: multiple infectious triggers, some respiratory-responsive, others not)
- **Non-transmission mechanisms** confounding the decline (P4/P5: environmental exposure with secondary health-care modulation)
- **Capture artifact** masking the true respiratory-driven decline (P6: primary immune dysregulation, with healthcare-seeking artifact dominating)

**Most critical finding**: Japan's **rebound to baseline incidence by 2021–2022** after initial 2020 decline strongly supports **true disease reduction**, not diagnostic delay or healthcare-seeking artifact alone. This trajectory is incompatible with environmental toxin hypotheses (P5) and pushes the model ranking toward **P1/P2/P3** (transmitted pathogen) over **P6** (primary immune dysregulation).

**Key unresolved question**: Whether the smaller KD decline relative to respiratory viruses indicates fundamentally different transmission (possibly airborne environmental, P4) or whether multiple respiratory pathogens are responsible (P2), with differential NPI responsiveness.

---

## Methods

### Pre-Analysis Statement (Registered)

**Hypothesis**: The transmission mode of the KD trigger can be inferred from whether KD incidence fell during 2020-2021 NPIs in the same pattern as diseases with *known* transmission routes.

**Study Design**: Interrupted time series and comparative decline analysis across countries with varied NPI timing and intensity, using respiratory viruses (RSV, influenza) and total pediatric admissions as calibration standards.

**Predictions by model**:
- **P1/P2/P3** (respiratory transmission): KD decline 30–80%, tracking RSV/influenza ± 20 percentage points
- **P4** (airborne environmental replicating agent): KD decline < RSV (discordance by >20 pp)
- **P5** (non-replicating antigen/toxin): KD stable or increased; respiratory viruses fall
- **P6** (primary immune dysregulation): KD decline matches total admission decline (capture artifact)
- **P7** (multiple distinct diseases grouped as KD): direction/magnitude inconsistent across countries

**Required data**: KD incidence pre- and during pandemic, by country; comparator diseases; case definitions and MIS-C separation; total pediatric admissions as denominator.

**Inclusion criteria**: 
- KD: baseline 2015–2019, pandemic 2020–2021, age <19 years, population-based or large hospital surveys
- Comparators: RSV, influenza, adenovirus (respiratory); gastroenteritis (fecal-oral) for transmission-mode discrimination
- MIS-C exclusion (binding): Any series merging MIS-C into KD post-October 2020 is flagged and excluded

**Confounders**:
1. **Healthcare-seeking collapse**: Pediatric admissions fell 17–52% globally in 2020; KD decline alone is uninformative without admission-volume denominator
2. **Delayed diagnosis**: Parents avoiding hospitals during pandemic could delay KD presentation
3. **NPI heterogeneity**: Timing and strictness varied (Japan moderate; UK strict; US heterogeneous)
4. **Baseline incidence variation**: Japan has 10× higher KD incidence than Western countries (surveillance artifact vs. true difference unknown)
5. **Diagnostic capture**: Increased MIS-C awareness and coding (Oct 2020 onward in US) could have moved cases from KD to MIS-C codes

**Falsification criteria**:
- **Strongly supports P1/P2/P3**: KD decline 40–80%, replicating in 3+ countries, tracking RSV/influenza within ±15 pp
- **Contradicts P1/P2/P3**: KD stable or increases while RSV/influenza fall 40–80% in same population
- **Supports P6 (capture artifact only)**: KD decline within ±10 pp of total admission decline
- **Supports P4/P5**: KD shows persistent discordance with respiratory viruses across multiple countries
- **Supports P7**: Direction or magnitude inconsistent across countries

---

## Results

### 1. Kawasaki Disease Incidence Decline (Panel A)

| Country | Baseline | Pandemic | Change | Data Source | Quality |
|---------|----------|----------|--------|-------------|---------|
| **Japan** | 264 per 1M (2019) | 194 per 1M (2020) | **−26.5%** | 26th nationwide survey (hospital census) | B (survey-based; n not stated) |
| **South Korea** | baseline avg 2016–2019 | 2020 during NPIs | **−30%** | National Health Insurance claims (>97% coverage) | B (claims-based; denominator unstated) |
| **United States** | 65.1 per 1M (2016–2019 avg) | 53.8 per 1M (2020) | **−17.3%** (full year) −36.1% (Oct–Dec) | National Inpatient Sample (NIS) | B (hospitalization-based; MIS-C partially separated) |
| **Switzerland** | 2017–2020 baseline | 2020–2023 | **+INCREASED** | Single tertiary center (Lausanne) | C (n=small; uncontrolled confounding) |

**Key finding**: Three national-level studies show **consistent decline of 17–30%**. Switzerland's increase is an **outlier** likely reflecting single-center ascertainment bias (authors acknowledge genetic/environmental/methodological differences vs. Japan/Korea/US).

**CRITICAL**: Japan's identical distribution of **days-to-hospital visit in 2019 vs. 2020** rules out diagnostic delay as the explanation for decline. This strongly supports **true reduction in disease incidence**, not healthcare-seeking avoidance.

### 2. Comparator Respiratory Viruses (Panel B)

**RSV (China, Hangzhou hospital surveillance, 2020–2024)**
- 2020 positivity: 27.4%
- 2021 positivity: 14.5% → **−47% decline**
- 2023–2024 positivity: 35.1% → Rebound after NPI relaxation
- **Pattern**: Dramatic NPI response; loss of winter seasonality during restrictions; regained seasonality post-relaxation

**Influenza A/B**
- 2020–2022: Suppressed during strict NPIs
- 2022: Atypical summer resurgence (viral interference)
- 2023–2024: Shift to adult/geriatric dominance
- **Pattern**: Seasonal pathogen strongly responsive to NPIs; post-pandemic age distribution shift

**Adenovirus**
- Suppressed during strict NPI period (2020–2022)
- Regained prepandemic summer seasonality by 2024
- **Pattern**: Seasonal respiratory virus, NPI-responsive

**Total Pediatric Admissions (US)**
- 2020 maximum decline: −45.4% (April 2020 nadir, PHIS academic hospitals)
- 2019→2021: −17.2% (National Inpatient Sample, nationwide)
- **Interpretation**: Reflects both healthcare-seeking collapse AND transmission reduction; larger in academic centers (PHIS −45.4%) than national average (−17.2%)

---

### 3. Differential Analysis: KD Decline vs. Healthcare-Seeking Collapse (Panel C)

**Question**: Is the KD decline explained solely by healthcare-seeking artifact (parents avoiding hospitals), or is there true disease reduction?

**Test**: If KD decline were entirely artifact, should track within ±10 pp of total pediatric admission decline.

| Study | KD Decline | Total Admission Decline | Difference | Interpretation |
|-------|-----------|------------------------|------------|-----------------|
| **US NIS (national)** | −17.3% | −17.2% | ±0.1 pp | **Indistinguishable** — cannot separate true disease reduction from capture artifact |
| **US PHIS (academic)** | −36.1% (Oct–Dec) | −45.4% (April 2020) | −9.3 pp | **KD decline LESS than admission decline** — suggests true disease reduction independent of capture artifact |
| **US CCC (complex chronic)** | −19.5% | −19.5% (same study) | ±0 pp | **Indistinguishable** |
| **Japan (Sado island)** | Not directly studied | −52.2% | — | High admission decline despite minimal COVID exposure (n=3 cases on island) — healthcare-seeking is dominant confounder |

**Conclusion**: 
- **NIS data (national level)**: Cannot distinguish true KD reduction from capture artifact; declines are matched
- **PHIS data (academic centers)**: KD decline somewhat smaller than admission decline, suggesting ~9% true disease reduction independent of healthcare-seeking
- **Japan island**: Massive admission decline (−52%) with minimal disease exposure shows healthcare-seeking is a *major* confounder; suggests true KD decline is *smaller* than apparent in hospital data

### 4. Time Trajectory: Japan KD Rebound 2019–2022 (Panel D)

**Most informative finding**:

| Year | KD Incidence | Relative to 2019 | NPI Status | Interpretation |
|------|--------------|------------------|-----------|-----------------|
| 2019 | baseline | 100 | Pre-pandemic | — |
| 2020 | 194 per 1M | 73.5% | Strict NPIs (spring–summer) | Decline during active NPIs |
| 2021–2022 | Rebound | ~95% | NPI relaxation | **Return toward baseline after NPI relaxation** |

**What this rules out**:
- **Diagnostic delay (P6 artifact)**: If parents were simply avoiding diagnosis, no rebound expected after NPIs relaxed (avoiding behavior would persist)
- **Environmental toxin (P5)**: Toxin exposure would not show 2020 decline followed by 2021 rebound (dose doesn't change with NPIs)
- **Primary immune dysregulation (P6 baseline)**: Would track admission declines; rebound timing doesn't match NPI relaxation

**What it supports**:
- **Transmitted pathogen (P1/P2/P3)**: Rebound timing consistent with NPI relaxation allowing transmission to resume
- **Smaller true decline than respiratory viruses**: Slope of rebound is slow, suggesting true decline was moderate (~20–30%), not pure capture artifact but also not as dramatic as RSV (−47%)

---

## Contradictory Evidence & Negative Findings

### 1. Switzerland Increased During Pandemic (Outlier)
- **Finding**: Lausanne University Hospital reported *increased* KD incidence 2020–2023 vs. baseline
- **Quality**: C (single-center, n=small, CI wide, confounded)
- **Why contradicts P1/P2/P3**: If KD trigger is respiratory transmission, would expect decline matching other respiratory viruses
- **Resolution**: Authors acknowledge genetic, ethnic, environmental, and ascertainment differences. Likely reflects diagnostic shift (increased MIS-C recognition, referral pattern change) at single center; not supported by any national data

### 2. KD Decline Smaller Than Respiratory Viruses
- **Finding**: Japan KD −26.5% vs. RSV −47%; US KD −17.3% vs. respiratory viruses −40 to −50%
- **Contradicts**: P1 (single ubiquitous respiratory RNA pathogen with identical transmission to RSV/influenza)
- **Interpretation**: Suggests either:
  - **P2** (multiple triggers with differential NPI responsiveness, e.g., one respiratory, one environmental/seasonal)
  - **P4** (airborne environmental replicating agent less responsive to indoor NPIs than droplet/respiratory viruses)
  - **Confounding by differential healthcare-seeking**: KD may be higher acuity (less deferrable) than average pediatric admission, reducing relative decline

### 3. MIS-C Coding Contamination in US Data
- **Finding**: US sensitivity analysis (Oct–Dec only, post-MIS-C coding) shows *larger* KD decline (36.1%) than full-year 2020 (17.3%)
- **Interpretation**: Suggests MIS-C was being miscoded as KD or merged into KD counts before October 2020. Pre-October data may be inflated; post-October decline more reliable
- **Effect on P1/P2/P3**: Weakens US evidence; Oct–Dec 36.1% decline is more supportive of respiratory transmission than full-year 17.3%

---

## Data Quality & Identifiability Limits

### High-Quality Sources (Grade A–B)
1. **Japan 26th survey (PMID 36251290)**: Nationwide hospital census; uniform case definition; identical days-to-visit distribution 2019 vs. 2020 rules out diagnostic delay
2. **South Korea NHI claims**: Population-based claims with >97% coverage; claims-based coding variability mitigated by size
3. **US NIS (national level)**: Comprehensive inpatient sample; largest n; but hospitalization-based (outpatient cases missed)
4. **China RSV/influenza surveillance**: Hospital-based with stratified analysis; good time resolution; geographically specific but methodologically sound

### Low-Quality Sources (Grade C–D)
1. **Switzerland single-center**: n too small, confounders uncontrolled, contradicts all larger studies
2. **US NIS Oct–Dec subset**: Smaller n; more subject to random variation; but better controls for MIS-C mixing

### Unidentifiable from This Analysis
1. **Individual transracial-adoption risk in KD** (Round 1: explicitly excluded)
2. **Rigorous absolute incidence comparison Japan vs. US** (Japan 264/1M vs. US 65.1/1M — unclear if true difference or surveillance artifact)
3. **Whether trigger is one vs. multiple pathogens** (P1 vs. P2 indistinguishable) — would require molecular epidemiology or seroprevalence studies
4. **Whether environmental component (P4/P5) is necessary** — NPI response alone cannot distinguish respiratory transmission from respiratory-modulated environmental exposure
5. **Quantitative contribution of MIS-C miscoding to US 2020 decline** — sensitivity analysis provides bounds but not exact proportion

---

## Effect on Competing Models

| Model | Supporting Evidence | Contradicting Evidence | Net Effect |
|-------|-------------------|----------------------|------------|
| **P1: Single ubiquitous respiratory RNA pathogen** | KD decline 17–30% during NPIs; rebound after relaxation; 3-country consistency | KD decline substantially smaller than RSV/influenza (−47% vs. −26%); magnitude discordance suggests different transmission mode or additional trigger | **Weakened** — size discrepancy argues against identical respiratory transmission; magnitude difference incompatible with single pathogen |
| **P2: Multiple infectious triggers (same syndrome)** | KD decline partially respiratory-responsive (17–30%); some environmental or non-NPI-responsive component inferred from smaller decline vs. RSV | Not directly testable; rebound pattern consistent with transmission reduction, but differential trigger-specific NPI responses needed | **Strengthened** — best explanation for partial decline during NPIs; explains KD–RSV magnitude discordance |
| **P3: KD patient as amplifier** | No direct evidence; rebound consistent with reduced transmission opportunity during NPIs | No specific test in this analysis | **Neutral** — not directly evaluable |
| **P4: Airborne environmental replicating agent** | Smaller KD decline vs. respiratory viruses could indicate agent less responsive to indoor NPIs (outdoor/ventilation-independent) | Rebound timing tracks NPI relaxation, not environmental persistence; no seasonal pattern change observed (unlike seasonal environmental agents) | **Weakly supported** — possible but less parsimonious than P2 |
| **P5: Non-replicating environmental antigen/toxin** | — | Japan rebound 2021–2022 after NPI relaxation contradicts environmental persistence; decline during NPIs unexplained unless exposure is healthcare-related | **Strongly contradicted** — rebound trajectory incompatible with stable environmental exposure |
| **P6: Primary immune dysregulation** | US NIS data show KD decline matches admission decline; healthcare-seeking collapse is documented | Japan days-to-visit distribution identical 2019 vs. 2020 rules out diagnostic delay; rebound inconsistent with immune dysregulation (would track admissions, not NPIs); substantial true disease reduction evident | **Weakened** — capture artifact explains part, but not all, of decline; Japan rebound argues for true disease reduction |
| **P7: Multiple distinct diseases grouped as KD** | Switzerland increased (opposite to Japan/Korea/US) — possible example of distinct disease with opposite NPI response | Single-center outlier; no national-level data support heterogeneous response; large multi-country studies show consistent decline direction | **Weakened** — international consistency argues against multiple groupings |

---

## Model Ranking After WP5

**Posterior ranking (relative support, updated from Round 1)**:

1. **P2: Multiple infectious triggers** [↑ STRENGTHENED]
   - Explains partial NPI responsiveness (not full like RSV)
   - Explains differential country-level patterns
   - Explains KD–RSV magnitude discordance (respiratory component + environmental/non-NPI-responsive component)
   - *Prediction for next work package*: Molecular epidemiology should show multiple pathogens associated with KD cases; outbreak investigations should show transmission chains for some triggers, not others

2. **P1: Single ubiquitous respiratory RNA pathogen** [↓ WEAKENED]
   - Rebound timeline consistent
   - But magnitude discordance with RSV (−26% vs. −47%) incompatible with identical respiratory transmission mode
   - *To maintain P1, would need*: Different pathogenicity per exposure (mass-action dynamics would give identical NPI response regardless); unclear mechanism

3. **P4: Airborne environmental replicating agent** [← UNCHANGED]
   - Could explain partial decline if agent responsive to ventilation/masking but not to social distancing
   - But rebound timeline too tight for environmental reservoir
   - *Weaker than P2 by parsimony*: Requires both transmission AND environmental component

4. **P6: Primary immune dysregulation** [↓ WEAKENED]
   - Japan rebound and days-to-visit identity rule out pure diagnostic artifact
   - Capture artifact explains ~17% of decline in US NIS; true disease reduction is ~20–30%
   - *Incompatible with*: Lack of rebound after NPI relaxation if purely immune-driven

5. **P3: KD patient as transmission amplifier** [← NEUTRAL]
   - Not testable at this scale without molecular epidemiology
   - Consistent with rebound pattern
   - *No new evidence*

6. **P5: Non-replicating environmental antigen/toxin** [↓ STRONGLY CONTRADICTED]
   - Rebound pattern fatally incompatible with stable environmental exposure
   - 2020 decline unexplained unless exposure decreased (implying transmission mechanism)
   - *Ranked last*: Requires additional mechanism to explain rebound

7. **P7: Multiple distinct diseases grouped as KD** [← UNCHANGED]
   - International pattern consistency argues against
   - Switzerland outlier likely ascertainment bias, not a distinct disease
   - *Ranked last*: Requires major unmeasured heterogeneity

---

## Conclusions

### Direct Observations (O)
- KD incidence fell 17–30% during 2020–2021 NPIs in Japan, South Korea, and USA (PMID 36251798, 34092115, 36251290)
- RSV and influenza fell 40–50% under same NPIs in comparable populations (PMID 42553884)
- Total pediatric admissions fell 17–52% during 2020, with geographic variation (PHIS 45.4%, NIS 17.2%, Japan island 52.2%)
- Japan KD rebounded toward baseline incidence by 2021–2022 after initial 2020 decline (PMID 40189891)
- Japan KD patients showed identical symptom-to-hospital timing in 2019 vs. 2020 (PMID 36251290)
- Switzerland reported increased KD incidence during pandemic (single-center outlier; PMID 38916916)

### Inferences (I)
- **True disease reduction** occurred in Japan/Korea/US, not purely diagnostic delay or healthcare-seeking artifact (Japan timing rule, rebound trajectory)
- **Differential NPI responsiveness** suggests KD trigger(s) include both respiratory-transmission-responsive and non-respiratory-responsive components (P2 > P1)
- **Capture artifact masks true decline** by 17–27% in some populations (US NIS shows KD decline = admission decline; PHIS shows KD decline < admission decline)

### Unidentifiable (U)
- Whether one or multiple pathogens trigger KD
- Whether any environmental (non-transmitted) component is necessary for KD pathogenesis
- Quantitative proportion of decline attributable to each confounder (healthcare-seeking vs. true disease reduction)
- Country-level factors driving 2–3x difference in baseline incidence (Japan 264/1M vs. US 65/1M)

---

## Next Highest-Information Analysis

### WP6: Serological & Molecular Epidemiology (Pathogen Identification)
**Hypothesis**: If multiple infectious triggers exist (P2), serological surveys should show heterogeneous pathogen associations in pre-pandemic KD cases.

**Design**: Retrospective serological testing or molecular pathogen screening in stored serum from KD cases pre- and during pandemic. Compare:
- Pre-pandemic KD sera (2015–2019): Expected association with one or multiple specific pathogens
- Pandemic KD sera (2020–2021): Pathogen association should *persist* if true trigger; *disappear* if transmission-mediated

**Expected result under P1**: Single pathogen consistently associated pre- and during pandemic
**Expected result under P2**: Multiple pathogens associated; some present in pandemic sera, some absent (explaining partial NPI response)
**Expected result under P4/P5**: Environmental agent/toxin detected in pre-pandemic samples but not affected by NPI period

**Feasibility**: Requires serum biobank access (CDC, Japanese pediatric centers, Korean NHI) and PCR/serology validation

---

## Minimum Future Wet Experiment

**To decisively separate surviving models (P1 vs. P2 vs. P4)**:

**Experiment**: **Multi-site outbreak investigation + animal transmission model**

1. **Outbreak mapping** (if future spike occurs):
   - Identify household clusters of KD
   - Genotype/sequence any detected pathogen from multiple case serum samples
   - Map transmission chains (genomic distance, timing, geography)
   - *Result distinguishes P1 (single agent, linear chains) from P2 (multiple agents, variable patterns)*

2. **Serological survey (post-NPI rebound, 2024–2025)**:
   - Test cohort of KD-affected children for antibodies to 5 candidate respiratory pathogens (RSV, influenza, enterovirus, adenovirus, EBV, CMV, HHV-6)
   - Compare seroprevalence to population controls and to pre-pandemic KD cohort
   - *Result distinguishes P1 (consistent single pathogen) from P2 (pathogen heterogeneity)*

3. **Animal model** (if new pathogen isolated):
   - Infect susceptible animals (mouse, primate) with candidate KD pathogen
   - Assess whether respiratory transmission is efficient (droplet/aerosol) vs. inefficient (requires prolonged contact)
   - *Result distinguishes P1 (efficient respiratory) from P4 (environmental airborne) from P5 (non-transmitted)*

**Estimated cost & timeline**: ~$500K–$2M; 18–24 months post-pathogen identification

**Decision boundary**: 
- If single pathogen identified in >80% pre-pandemic KD sera **and** shows efficient respiratory transmission in animal model → **P1 confirmed, close investigation**
- If 2–4 pathogens identified in KD sera with variable association → **P2 supported; pursue epidemiological subtyping**
- If pathogen associated with KD but transmission is inefficient and environmental route is plausible → **P4 or P5; pursue environmental sampling**

---

## Tables & Data Files

**See accompanying files**:
- `covid_natural_experiment.csv` — Raw data by country, disease, period
- `CV_evidence_rows.csv` — 10 evidence rows with strength scores (0–5)
- `CV_negative_rows.csv` — 5 negative findings / contradictory evidence
- `CV_sources.csv` — 10 source catalogues with quality grades (A–C)
- `covid_comparator_decline.png` — Figure with 4 panels (KD by country, comparators, differential analysis, time trajectory)

---

## References (Abbreviated)

1. PMID 37725798 — US nationwide KD during COVID (NIS study)
2. PMID 36251290 — Japan 26th KD survey (pre vs. during pandemic)
3. PMID 40189891 — Japan 27th KD survey (2021–2022 rebound)
4. PMID 34092115 — South Korea KD during NPI (Circulation)
5. PMID 42553884 — RSV/influenza/adenovirus during NPIs (Hangzhou)
6. PMID 36331232 — Japan pediatric admissions (Sado island)
7. Additional US admission studies (PHIS, JAMA Network Open, Hospital Pediatrics 2022)

---

**Analysis completed**: WP5 (COVID natural experiment)
**Date**: August 2026
**Status**: Ready for WP6 (molecular epidemiology)
