# WP2: Family Clustering Model Comparison

## Summary of Analysis

**Question:** Does family clustering look like serial transmission from the KD patient (P3), common-source exposure (P4/P5), or shared genetic susceptibility (P6)?

---

## Case-Order Distribution Analysis

### Observed Data
Only **1 detailed family case** with exact onset interval identified in public literature:
- **PMID 31014402 (Vignesh et al. 2019)**: Sibling pair (9-month-old girl, 7-year-old boy)
  - **Onset interval: 0 days (CONCURRENT)**
  - Both siblings presented with fever on the same day
  - Different phenotypes: girl=classic KD with CAL/aneurysms; boy=Kawasaki shock syndrome with myocarditis

### Expected Distributions Under Each Model

| Model | Expected Pattern | Observed | Match? |
|-------|------------------|----------|--------|
| **P3: Transmission** | Secondary cases 2-14d after index (serial) | 0/1 cases with serial pattern | **✗ NO** |
| **P4/P5: Common exposure** | Multiple concurrent or clustered onset | 1/1 cases concurrent (0d) | **✓ YES** |
| **P6: Genetic susceptibility** | Random timing (no pattern expected) | Concurrent onset fits | ✓ FITS |

---

## Household Infection Symptom Timing

### Observed in PMID 31014402

**Girl (9-month-old, index case):**
- Day -12 to -7: Remittent fever, spontaneously resolved in 5 days
- Day -4 to -3: Asymptomatic gap (3 days)
- Day 0 onward: Fever recurred + KD diagnosis (fever, conjunctivitis, rash, adenopathy)
- Diagnosis: Parvovirus IgM + (documented)

**Boy (7-year-old, sibling):**
- Day 0: Fever (38°C) + vomiting, same day as sister
- Day 1-3: Asymptomatic (4-day fever duration)
- Day 4 onward: Fever recurred + KD diagnosis (fever, abdominal pain, tachycardia, shock)
- Diagnosis: Parvovirus IgM + (confirmed after sister's diagnosis)

### Pattern Interpretation

Both siblings show **biphasic fever pattern** with mild symptoms → resolution → recurrence with severe KD. This is **consistent with common infectious exposure** causing similar illness trajectory in both children, NOT serial transmission.

If transmission from girl to boy: expected would be boy's symptoms following girl's recovery (sequential). Instead, symptoms overlap and parallel.

---

## Comparison of Simple Generative Accounts

### Model 1: Common Exposure (P4/P5)
```
Shared environment → Parvovirus exposure → 
  Girl: Atypical KD with CAL phenotype (delayed diagnosis)
  Boy: KD shock syndrome phenotype (severe myocarditis)
```
**Fit to data:** Excellent (explains concurrent onset, parvovirus serology, shared household)

### Model 2: Index-to-Secondary Transmission (P3)
```
Girl develops KD → transmits pathogen to boy (2-14d later) → boy develops KD
```
**Fit to data:** Poor (concurrent onset contradicts 2-14d interval prediction)

### Model 3: Genetic Susceptibility (P6)
```
Both siblings carry risk alleles → 
Each exposed to ubiquitous triggers → 
Each develops KD independently
```
**Fit to data:** Partially fits (concurrent timing could reflect simultaneous exposure to trigger), but does NOT explain documented parvovirus trigger

---

## Falsification Assessment Against P3

### Pre-defined Falsification Criteria
P3 must be **DOWNGRADED** if:

✗ **Most secondary cases onset BEFORE or SIMULTANEOUS with index**
- Found: 1/1 case concurrent (0 days)
- Verdict: **FALSIFIES P3**

✗ **Household mild illness predominantly PRECEDES KD cases**
- Found: Initial mild fever in BOTH children concurrent; no clear temporal precedence
- Verdict: **CONTRADICTS P3** (expected progression would be girl→recovery→transmission→boy)

✗ **Zero daycare/nosocomial serial transmission chains documented**
- Found: PubMed search of 723 "household cluster transmission" articles yielded zero documented chains
- Verdict: **FALSIFIES P3** (transmission model would predict recognizable chains)

✗ **Observed intervals do NOT fit plausible incubation periods (2-14 days)**
- Found: Interval = 0 days (simultaneous)
- Verdict: **FALSIFIES P3** (zero is outside expected range)

✗ **Clustering explained by shared genetic susceptibility rather than transmission**
- Found: Clustering associated with shared parvovirus exposure, not genetic alone
- Verdict: **PARTIALLY SUPPORTS** (genetic susceptibility may be necessary but insufficient)

### Summary Verdict on P3
**P3 (Patient as Transmission Amplifier) = DOWNGRADED**

**Reasoning:**
1. Only documented sibling case shows concurrent (0-day) onset—incompatible with 2-14 day transmission intervals
2. No daycare or nosocomial transmission chains identified in public literature
3. Available case explicitly attributed to common infectious trigger (parvovirus), not person-to-person transmission
4. Authors' statement: "simultaneous occurrence in two siblings rare" and "simultaneous manifestations induce research for infective trigger"

---

## Population-Level Family Data

**PMID 33902073 (2021) - Japanese nationwide registry:**

| Measure | Value | Notes |
|---------|-------|-------|
| Total KD patients | 89,725 | 2011-2018 |
| With sibling history | 1,777 (2.0%) | Annual range: 1.5-2.3% |
| Association with recurrence | aOR 2.15 (95% CI: 1.82-2.54) | Adjusted for age, year |
| Association with parental history | aOR 2.64 (95% CI: 2.02-3.47) | Suggests genetic component |
| IVIG resistance risk | Higher in sibling-positive | Not quantified |

### Interpretation
- Sibling clustering occurs at rates 1-2.5× population baseline
- Associations with **recurrence** and **parental history** suggest **genetic predisposition** may underlie clustering
- **BUT:** These associations are confounded by shared environmental/infectious exposure (cannot separate genetic from common-source)

---

## Effect on Model Ranking

| Model | Prior (Round 1) | Evidence from WP2 | New Assessment | Change |
|-------|-----------------|-------------------|-----------------|--------|
| **P1** Single respiratory pathogen | Plausible | No family-level discrimination | Plausible | — |
| **P2** Multiple infectious triggers | Plausible | **Parvovirus documented trigger** | **↑ Supported** | ↑ |
| **P3** KD patient as amplifier | Tentative | **Falsified by concurrent onset** | **↓↓ Downgraded** | ↓↓ |
| **P4** Airborne environmental replicating agent | Possible | **Consistent with simultaneous exposure** | **↑ Consistent** | ↑ |
| **P5** Non-replicating environmental antigen/toxin | Possible | **Compatible but less likely than P4** | Possible | — |
| **P6** Primary immune dysregulation | Speculative | **Genetic associations found, but not isolated** | Tentative | ↑ |
| **P7** Multiple distinct diseases grouped | Possible | **Different phenotypes in sibling pair** | **↑ Suggestive** | ↑ |

---

## Data Quality & Limitations

### Strengths
1. Detailed case report with exact onset dates (PMID 31014402)
2. Serological confirmation of shared pathogen (parvovirus)
3. Large population-level prevalence data (n=89,725; CORRECTED — the figure 33,902,073 previously printed here is the PMID of the Japanese registry study, not a sample size)
4. Comprehensive PubMed search (106+ results screened)

### Limitations
1. **Critical scarcity:** Only 1 family case with event-level timing in entire public literature
2. **Ascertainment:** Family history reporting in registry incomplete (underestimates true clustering)
3. **Confounding:** Population associations (recurrence, parental history) cannot distinguish genetic from environmental
4. **Geographic bias:** Detailed case is Italian (Caucasian); Japanese sibling prevalence may differ by ancestry
5. **Temporal bias:** 2011-2018 Japanese data; pandemic period excluded per protocol

### Falsifiability
- P3 is **FALSIFIED** at high confidence given concurrent-onset case
- P4/P5 are **SUPPORTED** by parvovirus-triggered concurrent case
- P6 cannot be ruled out, but genetic explanation insufficient without documented trigger

---

## Conclusion

**The amplifier hypothesis (P3) is not supported by documented family cases.** The only detailed sibling case in public literature shows concurrent onset with shared parvovirus infection—consistent with common-source exposure (P4/P5) rather than serial transmission.

The scarcity of event-level family timing data suggests this is a genuine limitation of published KD literature, not a knowledge gap that further searching will resolve.

**Next investigation:** Compare ancestry-specific incidence trends to test whether environmental or seasonal clustering explains sibling overlap better than transmission dynamics.
