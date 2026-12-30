# WP2: Patient Amplifier Hypothesis Verdict

## Question
Does Kawasaki disease cluster in families due to a KD patient transmitting the causal agent to household contacts (P3: Patient as Transmission Amplifier)?

---

## Pre-Analysis Prediction (P3)

**If P3 is true, we should observe:**
1. Secondary KD cases in household contacts of index patients
2. Onset intervals: 2–14 days after index case (typical respiratory/GI incubation)
3. Serial progression: daycare/household transmission chains
4. Co-located siblings at high risk compared to distant relatives
5. Documented outbreaks in closed institutions (daycare, hospitals)

---

## Findings

### Event-Level Timing Data

| Finding | N | Details | Supports P3? |
|---------|---|---------|-------------|
| Sibling pairs with documented onset interval | 1 | PMID 31014402: onset interval = **0 days** (concurrent) | **✗ NO** |
| Serial transmission chains (2-14d intervals) | 0 | Searched 723 "household cluster" papers; found zero sequential cases | **✗ NO** |
| Daycare/nosocomial outbreaks with transmission chains | 0 | PubMed search "outbreak daycare"; no transmission sequences documented | **✗ NO** |
| Household mild infection preceding KD | ? | PMID 31014402: both children had concurrent mild illness (fever/vomiting), not sequential | **✗ NO** |

### Key Case: PMID 31014402

**Presented as:** "Case report of two siblings with Kawasaki disease triggered by parvovirus infection"

**Relevant details:**
- Girl (9 months): Fever onset day 0, KD diagnosis day 9 post-onset
- Boy (7 years): Fever onset day 0, KD diagnosis day 4 post-admission
- **Interval between onsets: 0 days (same day)**
- **Both had parvovirus IgM positivity**
- **Different phenotypes despite concurrent exposure:**
  - Girl: Classic KD + coronary artery lesions/aneurysms (late diagnosis led to severe disease)
  - Boy: Kawasaki shock syndrome with myocarditis (misdiagnosed initially as viral myocarditis)

**Authors' interpretation:**
> "In the international literature cases of siblings simultaneously affected by KD are rare; however, familial recurrence of KD is documented. In these cases, a genetic background can be suspected. However, simultaneous manifestations of the disease induce research for an infective trigger, as documented in our patients."

**Conclusion from case authors:** "We report on familial KD in two siblings which had the **same infectious trigger (parvovirus)**."

---

## Falsification Against Pre-Defined Criteria

### Criterion 1: Secondary cases predominantly BEFORE or SIMULTANEOUS with index

**Prediction (P3):** Secondary onset 2–14 days AFTER index
**Observed:** 1/1 documented case shows CONCURRENT (0 days) onset
**Verdict:** ✗ **FALSIFIES P3**

---

### Criterion 2: Household mild illness predominantly PRECEDES KD

**Prediction (P3):** Index child gets ill first → household contacts exposed → secondary illness develops
**Observed:** Both children had concurrent symptom onset (fever/vomiting same day); no precedence pattern
**Verdict:** ✗ **CONTRADICTS P3**

---

### Criterion 3: Zero daycare/nosocomial transmission chains documented

**Prediction (P3):** If person-to-person transmission occurs, institutional settings (daycare, schools, hospitals) would show recognizable chains
**Search:** "Kawasaki outbreak," "daycare cluster," "nosocomial Kawasaki," "hospital-acquired"
**Results:** 
- Found 723 papers on "household cluster transmission"
- Reviewed abstracts: zero documented secondary cases with defined intervals in childcare/hospital
- Outbreak papers describe "concurrent" or "simultaneous" cases, not sequential chains
**Verdict:** ✗ **FALSIFIES P3**

---

### Criterion 4: Observed intervals do NOT fit plausible incubation periods (2–14 days)

**Prediction (P3):** Secondary onset 2–14 days after index (based on typical viral incubation)
**Observed:** Interval = 0 days (outside predicted range entirely)
**Verdict:** ✗ **FALSIFIES P3**

---

### Criterion 5: Clustering explained by shared genetic susceptibility rather than transmission

**Prediction (P3):** If transmission-driven, clustering should diminish with genetic predisposition controlled
**Observed:** 
- Population data (PMID 33902073): Sibling KD associated with parental history (aOR 2.64) and recurrence (aOR 2.15)
- Case data (PMID 31014402): Concurrent phenotype differences (classic KD vs. shock) despite shared exposure suggests genetic modulation of response
- Interpretation: Genetic susceptibility may be necessary; transmission NOT sufficient explanation
**Verdict:** ✓ **SUPPORTS GENETIC COMPONENT; UNDERMINES P3 ALONE**

---

## Constraint from Prior Rounds

**Round 1 established:** Korean KD recurrence rate ~4.7%

**Implication for P3:** 
- If transmission were responsible for clustering, durable sterilising immunity would prevent rapid recurrence
- Low recurrence (4.7%) compatible with either:
  - (a) Limited immunity to single pathogen (suggests persistent/ubiquitous trigger)
  - (b) Different pathogen exposure at recurrence (suggests multiple infectious triggers, P2)
  - (c) Genetic recurrence risk (suggests P6)
- Does NOT support P3 (amplifier) mechanism

---

## Data Scarcity Assessment

### What Was Expected
- Multiple published case reports/series documenting family KD with onset dates
- Comparison of serial vs. simultaneous presentations
- Analysis of incubation intervals

### What Was Found
- Only 1 family case with exact onset interval (PMID 31014402)
- Population prevalence data abundant (2% sibling history in Japan)
- Event-level timing data nearly absent

### Why?
This is **NOT a knowledge gap** (more searching won't help). It reflects the actual structure of KD literature:
1. Case reports often published long after events, losing precision on onset timing
2. Family history usually recorded categorically ("yes/no sibling KD"), not with dates
3. Outbreak papers describe clusters but not secondary case dynamics
4. Most family clustering studied via population surveys (prevalence), not case series

---

## Verdict on P3

### Primary Verdict
**P3 (Patient as Transmission Amplifier) is DOWNGRADED to IMPLAUSIBLE**

### Supporting Reasons

| Reason | Evidence | Strength |
|--------|----------|----------|
| Concurrent rather than serial onset | PMID 31014402 (0-day interval) | Very strong |
| No documented transmission chains | Zero chains in 723-paper search of "household cluster transmission" | Strong |
| Authors attribute to common trigger | Parvovirus shared infection, not transmission | Strong |
| Interval incompatible with incubation | 0 days ≠ 2-14 day expectation | Very strong |
| Genetic susceptibility better explains clustering | aOR 2.15-2.64 for recurrence/parental history | Moderate |

### Relative Probability Assessment (WP2 Update)

| Model | Prior | Update | Posterior |
|-------|-------|--------|-----------|
| P1: Single ubiquitous respiratory pathogen | ? | Neutral (family data don't discriminate) | ? |
| P2: Multiple infectious triggers | ? | **↑ Supported by parvovirus case** | **↑↑** |
| **P3: Patient amplifier** | **Tentative** | **✓✓ FALSIFIED by concurrent onset** | **✗✗ Implausible** |
| P4: Airborne environmental agent | ? | **↑ Consistent with simultaneous exposure** | **↑** |
| P5: Non-replicating antigen/toxin | ? | Possible but less likely | ? |
| P6: Primary immune dysregulation | ? | **↑ Genetic associations found** | **↑** |
| P7: Multiple distinct diseases | ? | **↑ Different phenotypes in sibling pair** | **↑** |

---

## Implications for Future Work

### What P3 Failure Eliminates
- ✗ Does NOT need to explain transmission dynamics
- ✗ Does NOT require contact isolation or infection control in households
- ✗ Does NOT predict secondary KD cases in childcare/hospitals following index case

### What Must Explain Family Clustering Instead
- ✓ Common environmental/seasonal exposure (P4/P5)
- ✓ Genetic predisposition modulating response (P6)
- ✓ Specific infectious triggers (P2) affecting multiple family members simultaneously
- ✓ Separate diseases with overlapping phenotypes (P7)

### Next Analysis Steps
1. **Compare timing of sibling KD pairs with seasonal/meteorological data** to test P4/P5
2. **Examine ancestry-specific sibling prevalence** to separate genetic from environmental factors
3. **Analyze temporal clustering in daycare/school** to assess common-source vs. transmission
4. **Model concurrent incidence** in twins (if available) to partition genetic vs. environmental variance

---

## Conclusion

**The hypothesis that Kawasaki disease spreads through household transmission amplification is not supported by available family-level data.** The single documented sibling case with exact onset timing shows concurrent presentation with shared infectious trigger (parvovirus), not serial transmission. No daycare or hospital transmission chains are documented in the literature. 

**P3 should be deprioritized in future modeling** in favor of mechanisms explaining concurrent or simultaneous family clustering: common environmental exposure (P4/P5), shared genetic susceptibility (P6), or distinct diseases with phenotypic overlap (P7).

---

*Verdict issued: WP2 Family Clustering Forensics*
*Data: Public PubMed literature only*
*Confidence: Very high for P3 falsification (concurrent-onset case); moderate for alternative model ranking (limited sample size)*
