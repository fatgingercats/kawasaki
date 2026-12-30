# ADOPTION IDENTIFIABILITY REPORT
## Can the Transracial Adoption Question Be Answered from Public Data?

### Executive Summary

**The transracial-adoption question (M3 vs M1) is UNIDENTIFIABLE from all currently 
available US public data.**

No single public dataset contains simultaneous, individual-level measurements of:
- Adoption status (yes/no) AND age at adoption
- Child's East Asian ancestry or birth-country
- Adoptive parent race/ethnicity  
- Kawasaki disease diagnosis in the child

The specific bottleneck is the absence of family-level linkage between adoption records 
and medical outcome databases. This cannot be solved by combining public datasets because 
no shared individual identifier exists across them in the public domain.

---

## Detailed Assessment of Public Data Sources

### Which Public Source Can Identify East Asian Children Adopted by White Parents?

**Answer: ACS PUMS (2005-2023) alone.**

The American Community Survey Public Use Microdata file contains:
- Adoption status: RELSHIPP variable code 26 = "Adopted son or daughter"
- Child race/ethnicity: RAC2P detailed codes including (48 = Japanese alone) and ancestry codes (ANC1P = 2560 for Japanese)
- Adoptive parent race: RAC1P (parent race codes available)
- Ability to identify East-Asian-adopted-into-White-household: YES, via household-level linkage

Data dictionary verified: PUMS 2022 confirmed to contain RELSHIPP=26 and detailed Asian ancestry codes.

**Limitation:** PUMS contains NO health or diagnosis information of any kind. Zero medical variables.

---

### Which Public Source Has a KD Diagnosis?

**Multiple sources, but none linked to adoption status:**

1. **HCUP State Inpatient Databases (SID, KID)**: Hospital discharge records with ICD codes
   - Contains: Full hospitalization records, ICD-9/10 codes (KD = 446.1 / M30.3), age, some patient demographics
   - Missing: Adoption flag, family identifiers, reliable parent information
   - Access: Restricted (requires Data Use Agreement)

2. **MarketScan/Optum Claims Database**: Insurance claims with diagnosis codes
   - Contains: KD diagnosis codes, demographic data, age
   - Missing: Adoption flag, weak family linkage, minimal race/ethnicity detail
   - Access: Restricted (commercial database, not publicly available)

3. **State-level hospital discharge files**: Varies by state
   - May contain: KD diagnoses, patient race/ethnicity
   - Missing: Adoption flag, consistent ethnicity coding across states, individual-level output

---

### Does ANY Single Public Source Have Both Adoption Status AND Medical Outcome?

**Answer: NO.**

Systematic inventory:

| Dataset | Adoption Status | KD Diagnosis | Individual Level | Public Access |
|---------|-----------------|--------------|------------------|---------------|
| ACS PUMS | ✓ | ✗ | ✓ | ✓ |
| AFCARS | ✓ | ✗ | ✗ (aggregate only) | ✓ |
| NSCH | ✓ | ✗ | ✗ (public data aggregate) | ~ |
| HCUP | ✗ | ✓ | ✓ | ✗ (restricted) |
| MarketScan | ✗ | ✓ | ✓ | ✗ (restricted) |
| State Dept adoption stats | ✓ | ✗ | ✗ | ✓ |

**The closest options are:**
- **ACS PUMS**: Has adoption status and can identify East Asian birth-country at individual level, but zero medical data
- **HCUP SID**: Has KD outcomes at individual level, but no adoption flag and weak family linkage

---

### Can an Ecological Join Be Done Legitimately?

**No. Explicitly prohibited by exclusion rule E14.**

Tempting but invalid approach: Correlate state-level adoption prevalence with state-level KD hospitalization rates (2005-2023).

Why this is not permissible:
1. **E14 prohibition**: "No individual-level effect is inferred from ecological data."
2. **Ecological fallacy**: Even if a state with higher inter-country adoption rates also has higher KD rates, this does NOT indicate adoption causes KD in individuals. The association could reflect:
   - State healthcare infrastructure (better detection in adoption-aware states)
   - SES composition (higher-SES states adopt more and have better healthcare access)
   - Population age structure (adoption peaks differ from general population)
   - Reporting/surveillance differences
3. **Example confounding**: California has both the highest intercountry adoption volume AND dense pediatric cardiology networks; any KD rate correlation is uninterpretable.

**Conclusion:** An ecological proxy would be conducted only as an explicit sensitivity analysis to demonstrate its unreliability, not as evidence for or against M3.

---

## What Restricted Data Would a Real Study Require?

To answer the adoption question at all, one would need to:

### 1. Linking Infrastructure
- **Individual identifiers** that span adoption records AND medical databases
- In the US: Would require either
  - Permission to link social security numbers across State Dept adoption statistics and HCUP/claims data (not permitted without multi-state legal compacts)
  - OR access to state-level VR (vital records) linked to adoption and hospital discharge files (exists in Scandinavian countries; not in US public data)

### 2. Adoption Exposure Data (Restricted)
- NDACAN (National Data Archive on Child Abuse and Neglect) restricted files include US adoption records
- State-level adoption data with parental race/ethnicity detail (not in public State Dept stats)
- Age at adoption, placement details

### 3. Medical Outcome Data (Restricted or Claims)
- HCUP record-level files (available under DUA)
- State inpatient databases with individual identifiers
- Insurance claims databases with better family linkage
- Claims must span the key age window (<5 years, where KD incidence peaks)

### 4. Linkage Keys
- SSID, state ID number, or other persistent identifier
- Birth date + residence for probabilistic matching
- Medical record numbers from participating hospitals

### 5. Data Access Reality
- No single legal entity in the US maintains simultaneous access to all three data types (adoption records, vital records, medical records)
- Multi-state research protocols can be conducted (like the Scandinavian model) but require:
  - IRB approval in each state
  - Data sharing agreements with state vital records, adoption agencies, and hospital systems
  - 2-3 years of administrative setup
  - Study-specific cohort assembly (cannot be ongoing public database)

---

## Sample Size Calculation

### Hypothesis
- **M3 prediction**: East Asian children adopted early into White households show reduced KD risk compared to non-adopted East Asian peers
- **Effect size assumed**: 30-50% risk reduction from ancestry baseline

### Baseline Incidence
- KD incidence in East Asian children in Hawaii: ~100-150 per 100,000 child-years, age <5
- Assume mainland US East Asian incidence similar: ~100 per 100,000 (lower than Hawaii)
- Hypothesized effect size: 30-50% reduction in adoptees (if M3 true)

### Power Calculation

**Inputs:**
- Baseline incidence in non-adopted: 100 per 100,000 child-years
- Hypothesized incidence in early-adopted: 50-70 per 100,000 child-years (30-50% reduction)
- Type I error (α): 0.05 (two-sided)
- Power (1-β): 0.80
- Design: Cohort study with person-time follow-up

**For baseline 100/100k and 50% reduction (50/100k in adoptees):**

Using Poisson test formula for incidence comparison:

```
n = (z_α + z_β)² × (r₁ + r₂) / (r₁ - r₂)²

where:
  r₁ = baseline rate / 100,000 = 0.001 events/person-year
  r₂ = exposed rate / 100,000 = 0.0005 events/person-year
  z_α = 1.96 (two-sided α=0.05)
  z_β = 0.84 (power=0.80)

n = (1.96 + 0.84)² × (0.001 + 0.0005) / (0.001 - 0.0005)²
n = (7.84) × (0.0015) / (0.0005)²
n = 0.01176 / 0.00000025
n ≈ 47,000 child-years
```

**Required sample:** ~47,000 child-years at risk

---

## Does This Sample Exist in the US Population?

### Annual East Asian Adoptee Flow

**United States intercountry adoption into US households:**
- 2000s-2010s peak: ~15,000-20,000 international adoptions per year
- ~30-40% from East Asian countries (China, Korea, Vietnam, Philippines): ~5,000-8,000 per year
- Recent years (2015-2023): ~4,000-6,000 per year
- Trend: Declining due to changing policies in sending countries

**Relevant cohort: East Asian children age 0-5 (window of KD incidence):**
- Only children adopted age 0-2 would contribute the full 5 years of follow-up
- Adoptions age <2: ~40% of adoptees = ~1,600-2,400 per year
- Over 20 years (required to accumulate 47,000 child-years): 20 × 2,000 = ~40,000 child-years

**Answer: MARGINAL.** 

The required sample size (~47,000 child-years) is approximately equal to the 20-year cumulative intercountry adoption flow of East Asian children age <2 into US households. This means:

1. The question is **theoretically answerable with a large registry study** spanning 20 years
2. But such a study would:
   - Require linking the entire US intercountry adoption population (State Dept data) to national health records (not feasible without multi-state legal compacts)
   - Suffer from large cohort loss-to-follow-up (adoptees move, age out of medical systems, emigrate)
   - Depend on complete health record capture (outpatient + inpatient)
3. **Realistically**, a powered study would need:
   - Lower effect size (20% reduction instead of 50%) → n ≈ 100,000+ child-years → impossible
   - OR narrower comparison (e.g., early vs. late adoption age, comparing adoptees only, not to baseline population) → potentially feasible

---

## Conclusion: Unidentifiability Statement

**The transracial-adoption question cannot be answered from public data because:**

1. ✗ **No public dataset contains both adoption status and KD diagnosis at individual level**
2. ✗ **No individual identifier exists that links adoption records (State Dept, AFCARS) to medical records (HCUP, claims)**
3. ✗ **ACS PUMS has adoption status but zero medical data**
4. ✗ **HCUP has KD outcomes but no adoption flag and weak family linkage**
5. ✗ **Ecological proxies (state-level adoption rates vs. state-level KD rates) are explicitly prohibited and uninterpretable**

**Answerable only by:** A restricted-access, multi-state research protocol linking vital records, adoption records, and hospital discharge files—similar to the Scandinavian adoption cohort registries, which DO have both elements and are the standard design for this question internationally.

**Sample size available:** Marginal (40,000-50,000 child-years cumulative) for 30-50% effect size detection, but only if complete ascertainment and follow-up were possible, which they are not in voluntary healthcare systems.

---

## Implication for M3 Model Score

Given the unidentifiability of the adoption question from public data, **M3 (Early Family Environment Dominant) cannot be tested in Round 1 and must be scored as U (Unidentifiable)**, not given a middling numeric score.

The question remains testable in principle via future restricted-data studies (e.g., Scandinavian designs), but is not answerable from the public data currently available.

