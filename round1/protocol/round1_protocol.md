# Round 1 Protocol — Kawasaki Disease Public-Data Investigation

Version 1.0. Public data only. No wet experiments, no restricted-data applications,
no patient-level record linkage.

## 1. Purpose

Round 1 does **not** attempt to name a pathogen or establish a transmission mode.
It establishes an auditable evidence base and determines which comparisons are
identifiable at all from public data.

Five deliverable questions:

1. Build an auditable evidence ledger.
2. Test whether elevated Kawasaki disease (KD) risk in overseas Japanese-ancestry
   children is real and stable.
3. Compare Japan nationwide, Hawaii, and Okinawa as an intra-Japan ecological proxy.
4. Decide whether the transracial-adoption question is answerable from public data.
5. Decompose the post-2000 New Zealand KD increase into population composition
   versus within-group rate/diagnostic change.

## 2. Competing models carried in Round 1

| ID | Model | Core claim |
|----|-------|-----------|
| M1 | Ancestry dominant | Japanese/specific East Asian ancestry carries high risk regardless of residence |
| M2 | Current environment dominant | Risk converges across ancestries within a shared residence environment |
| M3 | Early family environment / lifestyle dominant | Ancestry is a proxy for household culture, diet, childcare, microbiome, early infection |
| M4 | Ancestry × environment multiplicative | Ancestry sets susceptibility; environment sets exposure/trigger |
| M5 | Diagnostic capture dominant | Observed differences arise from case definition, ascertainment and healthcare access |

Models are scored 0–5 at the end of the round. A model that Round 1 cannot
discriminate is marked **unidentifiable**, not given a middling score.

## 3. Evidence typing

Every conclusion is tagged:

- **O** — direct observation, present in a source as reported
- **I** — inference drawn by this investigation from one or more observations
- **H** — hypothesis, not yet tested
- **U** — unidentifiable from available public data

An O row must be traceable to a `source_id` and reproduce the source's own numbers.
Any transformation (rate ratio, CI, decomposition) is at minimum **I**.

## 4. Numeric metadata contract

No incidence, case count or risk ratio enters any table without all of:

numerator · denominator · age range · location · study years · case definition ·
source · major bias

If a source publishes a rate without a case count, the row is flagged
`numerator unavailable`; without a population, `denominator unavailable`.
Back-calculating a missing numerator from a published rate is permitted **only**
as an explicitly labelled derived value with evidence_type `I`, and never
written into a numerator field as if observed.

## 5. Ethnicity rule

"Asian" is never used as a single ancestry when detail exists. Preferred strata:
Japanese, Chinese, Korean, Filipino, Vietnamese, South Asian, Southeast Asian,
Pacific, Native Hawaiian, White, Black, Hispanic, Mixed.

Where a source reports only aggregate "Asian", the row records
`ethnicity_granularity = aggregate_asian` and this is treated as a limitation
that weakens any inference about ancestry ordering.

Okinawa Prefecture is an **ecological proxy** for a population with a higher
proportion of Ryukyuan ancestry. It is never described as "the incidence in
Ryukyuan people".

## 6. Pre-analysis statement requirement

Before each analysis the executing track states, in writing:

1. the hypothesis
2. its prediction
3. the required public data
4. the main confounders
5. the result that would weaken or reject it

Analyses whose falsification criterion is written after seeing the result are
invalid and must be re-stated.

## 7. Negative evidence

Any result that fails to support an ancestry effect, a regional effect or an
adoption effect is written to `negative_evidence.csv`. Absence of a negative-evidence
row for a track is treated as a reporting failure, not as absence of negative evidence.

## 8. Quality scoring (0–2 per dimension, 8 dimensions, max 16)

| Dimension | 0 | 1 | 2 |
|-----------|---|---|---|
| Case capture | single centre / unclear | regionally reasonably complete | national or explicitly complete coverage |
| Case definition | unclear | ICD or clinical criteria | chart-verified / strict (e.g. IVIG-confirmed) |
| Denominator | none | estimated | official age × ethnicity denominator |
| Ethnicity detail | aggregate Asian only | partly disaggregated | Japanese/Chinese/etc. detailed |
| Time consistency | single point | multi-year, definition changed | multi-year, consistent definition |
| Data openness | conclusions only | tables readable | raw data downloadable |
| Underdiagnosis risk | high | medium | low |
| Comparability | poor | medium | high |

Grades: 13–16 = A · 9–12 = B · 5–8 = C · 0–4 = lead only.

## 9. Access classification

Each source and dataset is assigned an `access_class`:

- `open_download` — machine-readable data retrievable now
- `paper_table` — numbers exist only inside a publication's tables/text
- `abstract_only` — only the abstract is reachable
- `key_gated` — public but requires registration/API key not held
- `blocked` — endpoint unreachable from this environment
- `restricted` — not public; requires a data-use agreement

## 10. Round 1 exclusions

Deferred to Round 2: pathogen family ranking, RNA-seq reanalysis, HYSPLIT air-mass
back-trajectories, Japan–Korea monthly lead-lag, formal three-year periodicity tests,
family transmission timelines, Brazil DATASUS modelling, novel sequence search,
final Bayesian adjudication.

## 11. Success criteria

Round 1 succeeds if it produces reusable standard tables, identifies at least three
high-quality natural experiments, resolves whether the adoption question is
answerable, judges the feasibility of the New Zealand decomposition, surfaces at
least five substantive counterexamples or limitations, gives M1–M5 a transparent
initial score, and names one highest-information Round 2 question.

Success is **not** conditional on supporting the working hypothesis.
