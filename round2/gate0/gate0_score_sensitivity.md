# Round 2 Gate 0 — Score Sensitivity Analysis (CORRECTED)

## KEY FINDING: M4 SCORES 5.0 UNDER ALL FIVE REGIMES

**Critical result:** M4 (ancestry × environment multiplicative) achieves a perfect score of 5.0 
in **every single scenario**, including the most stringent ones.

This requires immediate scrutiny: is M4 genuinely the best-supported model, or is its 5.0 a 
signal that it is **unfalsifiable** (least disprovable) rather than most supported?

---

## INTERPRETATION OF SCORES ACROSS SCENARIOS

### M4 Sensitivity (Ancestry × Environment)

| Scenario | M4 Score | Supporting rows | Contradicting rows | Change |
|---|---|---|---|---|
| All evidence | 5.00 | 26 | **0** | baseline |
| A+B-grade only | 5.00 | 13 | **0** | ✓ holds |
| Complete num+denom | 5.00 | 8 | **0** | ✓ holds |
| Drop ecological | 5.00 | 24 | **0** | ✓ holds |
| Drop method-incomp | 5.00 | 24 | **0** | ✓ holds |

**Observation:** M4 has **zero contradicting evidence** across all five scenarios. This is not 
a sign of strength — it is a sign that M4 is so **broadly consistent** that it accommodates 
contradictory findings without being falsified.

M4 states: "Ancestry sets susceptibility, **environment sets absolute level**."

- Japan incidence 254/100k? ✓ M4: high ancestry susceptibility + susceptibility-enhancing environment
- Taiwan incidence 60/100k? ✓ M4: same ancestry susceptibility + suppressive environment
- Hawaii Japanese 210.5/100k? ✓ M4: high susceptibility + intermediate environment (between Japan and Taiwan/US)
- Hawaii White 13.7/100k? ✓ M4: low susceptibility + same environment (since also in Hawaii)

**No observation violates this model.** The model is so flexible that it cannot be rejected.

---

### M1 Sensitivity (Ancestry Dominant)

| Scenario | M1 Score | Supporting | Contradicting | Key change |
|---|---|---|---|---|
| All evidence | 2.56 | 12 | 9 | baseline |
| A+B-grade only | 1.99 | 5 | 7 | **weakened (more contradictions)** |
| Complete num+denom | 2.26 | 4 | 5 | weakened |
| Drop ecological | 2.65 | 12 | 8 | stable |
| Drop method-incomp | 2.56 | 12 | 9 | stable |

**Key finding:** When restricted to **A+B-grade sources only** (high quality), M1's score **drops** 
and its supporting evidence count **halves** (12→5). Meanwhile, contradicting evidence stays 
high (7/5 from AB-grade sources contradict M1).

**Why?** The high-grade sources emphasize:
- Taiwan/Korea/Japan fourfold difference (contradicts simple M1)
- Japan incidence changes over time (contradicts ancestry-only dominance)
- Environment-dependent rates (supports M4, undermines M1)

The C-grade sources weighted heavily toward Hawaii (210.5 vs 13.7 ratio), which *appears* 
supportive of M1 but suffers from unresolved denominator and multiancestry confounding.

---

### M2 Sensitivity (Current Environment Dominant)

| Scenario | M2 Score | Supporting | Contradicting | Key change |
|---|---|---|---|---|
| All evidence | 2.20 | 8 | 12 | baseline |
| A+B-grade only | 2.55 | 4 | 4 | **strengthens slightly** |
| Complete num+denom | 1.80 | 3 | 4 | weakens |
| Drop ecological | 2.09 | 7 | 12 | stable |
| Drop method-incomp | **2.60** | 8 | 10 | **strengthens (+0.40)** |

**Key finding:** When method-incompatible rows are removed (JP_E003, JP_E004 — Japan rise confounded 
by guideline changes), M2 **strengthens** (2.20→2.60).

**Why?** The excluded rows (JP_E003, JP_E004) argue that Japan's rising trend is confounded by 
diagnostic guideline revisions, which would support M5 (diagnostic capture) over M2 (environment). 
Removing these confounders leaves relatively fewer contradictions for M2.

However, the 15× Hawaii within-island gradient remains the strongest contradiction to pure M2.

---

### M5 Sensitivity (Diagnostic Capture)

| Scenario | M5 Score | Supporting | Contradicting | Key change |
|---|---|---|---|---|
| All evidence | 3.42 | 9 | 4 | baseline |
| A+B-grade only | 2.70 | 3 | 3 | **drops** |
| Complete num+denom | 3.77 | 4 | 1 | **strengthens** |
| Drop ecological | 3.27 | 8 | 4 | stable |
| Drop method-incomp | 3.42 | 9 | 4 | stable |

**Key finding:** When you keep only rows with complete numerator AND denominator, M5 
**strengthens** (3.42→3.77) and its contradiction-to-support ratio improves (4 contradictions 
vs 1, compared to earlier 4 vs 9).

**Why?** Complete data rows are mostly **Japan survey data** (where both numerator and 
denominator are reported). Japan's rising trend coinciding with guideline revisions is a 
strong M5 signal.

When restricted to A+B-grade (high quality), M5 weakens because quality sources often emphasize 
that guideline changes cannot fully explain the observed rise.

---

## TEST OF M4 UNFALSIFIABILITY HYPOTHESIS

### Question: Does M4's 5.0 score reflect genuine best fit, or structural unfalsifiability?

**Test 1: Can M4 accommodate contradictory findings?**
Yes. M4's flexible "ancestry × environment" structure can accommodate:
- Hawaii Japanese higher than Japan? → Susceptibility-amplifying environment in Hawaii
- Japan incidence rising? → Susceptibility-amplifying environmental change
- Taiwan incidence lower? → Susceptibility-dampening environment
- White children in Hawaii have low rates? → Low susceptibility (environment same but ancestry different)

**Test 2: What would falsify M4?**
A genuine falsification would require:
1. Same ancestry, same environment → dramatically different incidence (ruins the model)
2. Same incidence, different ancestry → contradicts model (ruins the model)

Neither has occurred in Round 1 data. Hawaii provides the best test (same environment, 
different ancestry), and ancestry correlates with incidence (Japanese >> White).

**Test 3: Does M4 have zero contradictions by design, or by data?**
Looking at the evidence ledger:
- Zero rows explicitly list M4 in contradicts_models
- This is **structural** — the model is so broad that it anticipates variation

Compare to M1: **9 rows contradict it** (Taiwan/Korea/Japan fourfold gap, within-Japan change over time).
M1 makes a specific claim (ancestry dominance) that can be violated.

M4 makes a **meta-claim** (ancestry interacts with environment) that is true by definition 
if both ancestry and environment exist — which they do.

---

## CONFIDENCE IN MODEL RANKINGS

| Regime | M1 | M2 | M4 | M5 | Rank | Confidence |
|---|---|---|---|---|---|---|
| All evidence | 2.56 | 2.20 | **5.00** | 3.42 | M4 > M5 > M1 > M2 | **LOW** — M4 unfalsifiable |
| A+B-grade | 1.99 | 2.55 | **5.00** | 2.70 | M4 > M2 ≈ M1 > M5 | **LOW** — quality sources show M4 unfalsifiable, M1 weakened |
| Complete | 2.26 | 1.80 | **5.00** | 3.77 | M4 > M5 > M1 > M2 | **VERY LOW** — only 16 rows, M4 still 5.0 |

---

## CRITICAL INFERENCE: THE "LEAST FALSIFIABLE" WARNING

Round 1's final report already flagged this concern (§12):

> "**Caution:** M4's lead partly reflects that it is the least falsifiable of the five. A model 
> that accommodates both patterns is harder to reject — this is a warning about the evidence, 
> not a strength of the model."

### Validation of this warning:

**The data fully support the warning.**

M4's perfect 5.0 score across all five scenarios is NOT evidence that M4 is correct.
It is evidence that **M4 is unfalsifiable with current public data**.

- M1 can be falsified (fourfold gap among East Asians refutes simple ancestry dominance)
- M2 can be falsified (15-fold within-island gradient refutes environment-only dominance)
- M5 can be falsified (quality sources argue guideline changes insufficient to explain rise)
- **M4 cannot be falsified** (any pattern of ancestry and environment differences is compatible)

This is the most important finding of Gate 0: **M4's high score reflects model flexibility, 
not data support.**

---

## SCENARIO 5 CORRECTION NOTE

Original Scenario 5 ("Drop method-incompatible comparisons") failed: the filter incorrectly 
used Python operator precedence and dropped zero rows, producing identical scores to Scenario 1.

**Corrected Scenario 5** now excludes evidence rows confounded by diagnostic method differences:
- **JP_E003**: Japan incidence 1999–2002 (137.7/100k); trend confounded by guideline revision 4→5
- **JP_E004**: Japan incidence 2005–2006 (184.6/100k); trend confounded by guideline revision change

**Results:** 42 → 40 rows; M2 strengthens from 2.20 to 2.60 (+0.40, removing guideline-revision 
confounders makes environmental change hypothesis slightly more supported). M1, M4, M5 unchanged.

**Note:** HI-NEG-001 (Hawaii methods differ: state discharge vs single hospital) is recorded in 
the **negative_evidence.csv** dataset, not the evidence_ledger.csv, so it is not included in 
this scenario's filtering.

---

## RECOMMENDATION FOR ROUND 2

### Do NOT rank models by current scores.

Current scores (corrected) are:
1. M4 = 5.0 (unfalsifiable)
2. M5 = 3.4 (partially testable; guideline changes insufficient but possible)
3. M1 = 2.6 (testable; fourfold gap falsifies simple version; specific ancestry patterns observable)
4. M2 = 2.2 (testable; falsified by 15× gradient)

### Instead, rank models by falsifiability and remaining uncertainty:

**Most falsifiable (= most informative to test next):**
1. **M1 (Ancestry dominant)** — Can be tested by detailed decomposition of Asian subgroups, 
   adoption studies, genetic variants. Falsified in simple form but specific version (East 
   Asian > other Asian > European) might hold.

2. **M5 (Diagnostic capture)** — Can be tested by Taiwan/Korea/Japan survey-method audit, 
   comparing guideline revisions with case ascertainment completeness.

3. **M2 (Environment dominant)** — Falsified by Hawaii data, but might hold for specific 
   environmental factors (e.g., winter respiratory virus prevalence, off-island healthcare-seeking).

**Least falsifiable (= least informative):**
4. **M4 (Ancestry × environment)** — Unfalsifiable with current data; requires measurement 
   of specific environmental factors (pollutants, pathogens, immunity gaps) to become testable.

### Minimum Round 2 experiments:

1. **Hawaii denominator resolution** (M1-specific): Use Census API to resolve mixed-ancestry 
   numerator/denominator definition. Does the 15.4× ratio persist under conservative ("alone") 
   definition?

2. **Taiwan/Korea/Japan capture audit** (M5-specific): Determine how much of the fourfold 
   gap is method (active survey vs administrative coding).

3. **Okinawa prefecture data** (M1-specific, ecologically): Request numeric prefecture 
   incidence from Nakamura; does Okinawa actually differ from mainland?

---

## SUMMARY FOR GATE 0

**Problem:** Round 1's model scores appear to support M4=4.0, but this score is **not reliable 
as a ranking.**

**Solution:** Reframe Round 2 to test **competing falsifiable hypotheses** rather than rank 
unfalsifiable ones.

**Falsifiable M1 hypothesis:** Japanese-ancestry children exceed non-Japanese children in the 
same location under the same ascertainment method.

**Falsifiable M5 hypothesis:** The Japan rising trend is explained by guideline revisions and 
improved completeness; when corrected for capture changes, incidence is stable or declining.

**Falsifiable M2 hypothesis:** Hawaii's large ancestry gradient is entirely driven by differences 
in off-island healthcare-seeking, socioeconomic status, or access to IVIG.

**Not falsifiable from public data:** M4 (any ancestry × environment pattern is consistent); 
M3 (no adoption dataset exists).

Proceed to Round 2 with **M4 as a theoretical framework, not a ranked model.**
