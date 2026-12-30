# Round 1 Final Report

Kawasaki disease (KD) public-data investigation. Public sources only.
Evidence tags: **O** observation · **I** inference · **H** hypothesis · **U** unidentifiable.

---

## 1. Executive finding

Within a single island healthcare system and a single case-ascertainment method, Japanese-ancestry
children in Hawaii had roughly 15 times the KD incidence of White children (210.5 vs 13.7 per
100,000 children <5, 1996–2006). That gradient is the strongest result of the round and is
difficult to explain by healthcare access, since both groups were captured by the same state
discharge system under one coding scheme.

But the ancestry story does not survive in simple form. Three East Asian populations in their own
countries differ roughly fourfold: Taiwan ~60, South Korea ~197, Japan ~254 per 100,000 (<5 years).
"East Asian ancestry" is therefore not a single susceptibility stratum. The pattern that fits both
facts is **ancestry × environment (M4)**: ancestry sets susceptibility, setting sets absolute level.

Two results are negative and consequential. First, the transracial-adoption question — the cleanest
natural test separating ancestry from family environment — is **formally unidentifiable** from
public data: no public dataset contains both adoption status and a KD diagnosis, and no public
linkage key exists. Second, New Zealand's rising KD count **cannot** be a Japanese-ancestry
composition effect: the Japanese child population is far too small (at most ~2–11 of ~56 annual
cases even at Japan-level rates).

Diagnostic capture (M5) cannot be excluded from any cross-country comparison, because active
hospital surveys (Japan, Korea) and administrative coding (Taiwan, NZ, England, US) are never
directly comparable.

---

## 2. Data successfully obtained

| Domain | Obtained | Access |
|---|---|---|
| Hawaii ethnic-specific incidence | 5 ethnic strata, 1996–2006, plus 1994–1997 Hawaii/Connecticut with case counts | paper tables/abstracts |
| Japan nationwide | Survey-wave incidence 1997–2012, guideline versions, response rates | paper tables |
| Korea / Taiwan nationwide | Case counts + incidence, 1996–2017 | abstracts |
| US mainland | KID/NIS national rates by broad race, San Diego, Connecticut | paper tables |
| New Zealand | 1008 cases 2000–2017; 12.2 → 19.5 per 100,000; NZPSU 2001–02 | abstracts |
| England | 8.39 per 100,000 <5, ecological ethnicity | abstract |
| ACS PUMS structure | RELSHIPP=26 adopted child; RAC2P=48 Japanese alone; ANC1P; POBP | full data dictionary downloaded |

23 unique sources scored: 13 B-grade, 6 C-grade, 4 lead-only. **No A-grade source exists** —
nothing in Round 1 combined national capture, verified case definition, official ethnic
denominators and downloadable raw data.

## 3. Data not publicly obtainable

- **Prefecture-level Japanese KD counts including Okinawa.** They exist (Nakamura 2013, PLoS ONE,
  47 prefectures 1979–2010) but only as a **colour map**, not machine-readable values. The Okinawa
  comparison is therefore **U** in Round 1. (Not fabricated from the figure — see §10.)
- **Stats NZ child population by detailed ethnicity.** Bulk portal blocked; the NZ decomposition
  could not be run and was **not** run on invented shares.
- **Census/e-Stat denominators.** API-key gated; all rates are as published.
- **Any dataset linking adoption to diagnosis.** Does not exist publicly in any country examined.

---

## 4. Hawaii ancestry experiment

**Prediction tested (M1):** Japanese-ancestry children in Hawaii exceed local White children;
gradient stable across periods.

**Observation (O)** — Holman 2010, Hawaii State Inpatient Data, children <5, 1996–2006:

| Ethnicity | Incidence /100k |
|---|---|
| Japanese | 210.5 |
| Native Hawaiian | 86.9 |
| Other Asian | 84.9 |
| Chinese | 83.2 |
| White | 13.7 |
| Overall | 50.4 (range 45.5–56.5) |

Denominators and stratum case counts were not published; numerator/denominator are recorded as
**unavailable** and no exact CI is computable. Total 528 patients <18; 84% were <5; API children
were 92% of <5 cases.

**Inference (I):** Japanese-vs-White rate ratio ≈ **15.4**. Ordering Japanese > Native Hawaiian ≈
other Asian ≈ Chinese > White is consistent across strata.

**Replication (O):** Hawaii 1994–1997 — 175 hospitalisations <5, rate 47.7/100k, infants 83.2 vs
1–4y 39.0. Connecticut 1993–1996 — 171 hospitalisations, 18.8/100k. Same country, same method,
different ancestry mix.

**Contradiction:** the Kapiolani single-hospital series (1996–2018) gives 32/100k overall versus
50.4 from state discharge data — a ~1.6× discrepancy **within one state**, which is an M5 point.

**Unresolved (U):** Hawaii has very high multiracial identification. If the numerator counted
any-part-Japanese children while the denominator counted Japanese-alone, the 210.5 is inflated by
an unknown factor. Mixed-ancestry handling is unstated in the source. **This single unknown is the
largest threat to the headline result** and cannot be resolved from public data.

## 5. Hawaii Japanese vs Japan mainland

| Period | Location | Incidence /100k <5 |
|---|---|---|
| 1996–2006 | Hawaii Japanese | 210.5 |
| 1997–1998 | Japan nationwide | 109.9 |
| 1999–2002 | Japan nationwide | 137.7 |
| 2005–2006 | Japan nationwide | 184.6 |
| 2007–2008 | Japan nationwide | 216.9 |
| 2011–2012 | Japan nationwide | 254.0 |

**Observation (O):** Hawaii Japanese-ancestry incidence over 1996–2006 exceeded Japan's
contemporaneous nationwide rate (137.7–184.6) and is comparable to Japan's 2007–2008 level.

**Inference (I):** dense residence among other Japanese children is **not necessary** for high
risk. This weakens any model requiring within-community transmission density as the primary driver.

**Comparability grade: B/C.** Japan uses an active nationwide hospital questionnaire survey;
Hawaii uses inpatient discharge records. The mixed-ancestry denominator problem (§4) applies. The
statement "Hawaii Japanese exceed Japan" is therefore **not safe**; the defensible statement is
that they are of the **same order**, which is itself informative.

## 6. Okinawa ecological comparison

**Result: U — not identifiable in Round 1.** Prefecture-level incidence for 1979–2010 exists in
Nakamura 2013 only as a colour map. Reading values off a figure and treating them as data is
prohibited by protocol, so `okinawa_kyushu_kd.csv` is intentionally sparse.

**Structural limit (O):** the Japanese census does not enumerate Ryukyuan ancestry at all. Even
with perfect prefecture data, Okinawa is only an **ecological proxy** for a higher Ryukyuan-ancestry
share; no individual-ancestry inference is available from any public Japanese source.

**Incidental finding (O):** Nakamura 2013 reports KD incidence and mean onset age inversely
correlated with total fertility rate across prefectures — a household-composition/sibling-exposure
signal worth Round 2 attention, and equally compatible with an infectious trigger and with
healthcare-seeking behaviour.

## 7. Adoption identifiability

**Verdict: U — structurally unidentifiable from public data.**

| Dataset | Adoption status | Detailed ancestry | KD diagnosis |
|---|---|---|---|
| ACS PUMS | yes (RELSHIPP=26) | yes (RAC2P=48, ANC1P, POBP) | **no** |
| HCUP KID/NIS/SID | no | often aggregate Asian only | yes |
| AFCARS | yes (mostly domestic foster adoption) | partial | no |
| State Dept intercountry stats | counts only | country of origin | no |
| NSCH | yes | limited | no KD item |

No public source has both columns, and no public linkage key joins them.

**Power (corrected this session).** Poisson two-group, α=0.05 two-sided, 80% power, baseline
100/100,000 child-years:

| Risk reduction | Child-years **per group** |
|---|---|
| 50% | ~47,000 |
| 40% | ~78,000 |
| 30% | ~148,000 |
| 20% | ~353,000 |

Against ~1,600–2,400 East Asian children adopted at <2 years annually contributing ~3.5 child-years
each, a 20-year cohort yields roughly 112,000–168,000 exposed child-years. **Sample size is
therefore not the binding constraint for a ≥40% effect — linkage is.** (An earlier draft
mis-stated this as marginal by comparing per-group requirements to a total accrual computed at one
child-year per adoptee; corrected here.)

Only Scandinavian-style national registry linkage could answer this. **Nothing in Round 1 can move
M3 in either direction.**

## 8. New Zealand population decomposition

**The decomposition could not be run** — no census denominators by detailed ethnicity were
obtainable. It was **not** run on assumed shares. (A previous attempt that did so produced a 121%
composition share, an arithmetic impossibility that correctly signalled inconsistent inputs.)

**Bound that survives (I):** NZ Japanese children aged 0–4 number roughly 1,200–3,750. Even at
Japan-level incidence (200–300/100k) they would generate **2–11 cases per year** against ~56
observed annually (1008 cases / 18 years). Japanese ancestry cannot explain New Zealand's rise.
The increase must arise from other Asian groups, within-group rate change, or capture.

**Also (O):** Gee 2023 reports Asian 51.2 and Pacific 26.1 per 100,000 without case counts or
group denominators; NZPSU prospective (8.0/100k, 2001–02) and ICD-coded hospitalisation series are
**not concatenable**.

## 9. US mainland replication

**Partial replication; ancestry ordering unresolvable (U).**

| Population | Period | Incidence /100k <5 |
|---|---|---|
| Asian/Pacific Islander (national) | 2006 | 30.3 (95% CI 20.2–…) |
| Asian/Pacific Islander (national) | 2000 | 39.0 |
| All children (national) | 2006 | 20.8 (95% CI 18.5–23.1) |
| Black children | 2000 | 19.7 |
| Connecticut, all | 1993–96 | 18.8 |
| San Diego County, all | 1994–98 | 8.0–15.4 |

**Observation (O):** the Asian > non-Asian direction replicates nationally. **But** mainland
studies almost universally collapse Asian subgroups, so the Japanese > Chinese > Filipino ordering
seen in Hawaii **cannot be tested** on the mainland.

**Inference (I):** mainland API ~30 vs Hawaii Japanese 210.5 is consistent either with real
environmental modulation (M4) or with aggregation artefact — Hawaii's Asian population is heavily
Japanese while the mainland aggregate is dominated by Chinese, Indian, Filipino and Vietnamese
children. These cannot be separated with published data.

**Severity signal (O):** Filipino children in San Diego had higher coronary Z-scores and aneurysm
rates than other Asian and non-Asian children — a severity, not incidence, finding.

---

## 10. Negative and contradictory evidence

1. **Taiwan vs Korea vs Japan differ ~4-fold** (60 / 197 / 254 per 100,000) among East Asian
   populations at home. Directly contradicts M1 in its simple form.
2. **New Zealand's rise cannot be Japanese-ancestry composition** (2–11 of ~56 annual cases).
3. **Hawaii's own two estimates disagree 1.6-fold** (50.4 state discharge vs 32 single hospital).
4. **England's ethnicity signal is ecological only** — area composition and deprivation are
   confounded; no individual ancestry effect is estimable.
5. **Adoption is unidentifiable**, so M3 remains untested rather than disfavoured.
6. **Okinawa data exist but only as a figure**, so the intra-Japan ancestry proxy failed.
7. **Korea's recurrence rate 4.7%** constrains models requiring durable sterilising immunity.
8. **Seasonality is inconsistent**: Japan winter/summer, Korea bimodal Jun–Jul and Dec–Jan,
   Taiwan May peak, Hawaii none. A single agent with one seasonal driver is not supported.

## 11. Bias and data-quality ranking

Ranked by threat to Round 1 conclusions:

1. **Mixed-ancestry numerator/denominator mismatch (Hawaii)** — could inflate the headline 15×.
2. **Ascertainment method incomparability** — active survey vs claims vs discharge, across every
   international comparison.
3. **Aggregate "Asian" reporting** — destroys ancestry resolution on the US mainland and in NZ.
4. **Missing denominators** — most rates are published without numerators or populations.
5. **Guideline revisions over time** — Japan's rising trend partly tracks definition changes.
6. **Single-centre capture** — Kapiolani, San Diego.
7. **Ecological ethnicity** — England.

Mean quality score 7.7/16. No A-grade source.

## 12. M1–M5 score update

| Model | Score | Status |
|---|---|---|
| M1 Ancestry dominant | **3.0** | supported, but not as a single "East Asian" stratum |
| M2 Current environment dominant | **1.5** | weakened by the 15× within-island gradient |
| M3 Early family environment | **U** | unidentifiable — not scored |
| M4 Ancestry × environment | **4.0** | best supported |
| M5 Diagnostic capture | **3.0** | cannot be excluded from any cross-setting contrast |

M4 leads because it is the only model consistent with *both* the persistent within-setting ancestry
gradient *and* the large between-setting variation in absolute rates.

**Caution:** M4's lead partly reflects that it is the least falsifiable of the five. A model that
accommodates both patterns is harder to reject — this is a warning about the evidence, not a
strength of the model.

## 13. What remains unidentifiable

- **U1** Individual effect of early adoption into a different household environment (M3).
- **U2** Ryukyuan ancestry versus Okinawan residence.
- **U3** Whether Japanese > Chinese > Filipino ordering holds outside Hawaii.
- **U4** Whether Hawaii Japanese truly exceed Japan nationwide, or whether the mixed-ancestry
  denominator explains it.
- **U5** How much of the Japan/Korea vs Taiwan gap is biology versus capture.
- **U6** New Zealand's compositional share, absent census denominators.

## 14. Recommended Round 2 tasks

**Highest information gain: resolve the Hawaii denominator.** Every headline number depends on it.
Obtain Census "Japanese alone" *and* "alone or in combination" child denominators for Hawaii
(2000/2010/2020) and recompute 210.5 under both conventions. If the rate ratio survives the
conservative convention, M1's core observation is secure; if it collapses, the round's strongest
result was partly an artefact. This requires only a free Census API key.

**Second: the Taiwan–Korea–Japan capture audit.** Determine how much of the fourfold gap is method.
This is the cleanest available test separating M4 from M5, using existing published surveys.

**Third: Nakamura 2013 prefecture data.** Request tabular values from the authors, or find a
successor publication with numeric tables, to make the Okinawa comparison identifiable.

**Minimum decisive future wet experiment.** No wet experiment can separate M1/M2/M4/M5 — these are
epidemiological. The one experiment that would decisively separate **ancestry-genetic susceptibility
from shared early-environment exposure** is a **prospective birth-cohort study of genetically East
Asian children raised in non-East-Asian households** (adoptees or children of one East Asian
parent), with dense serial sampling of nasopharyngeal virome, household dust and serum, genotyped
for known KD susceptibility loci (*ITPKC*, *CASP3*, *FCGR2A*, *BLK*), followed to age 5. Effect
sizes above imply ~80,000+ child-years — feasible only as an international registry-linked
consortium, most plausibly Scandinavian. Nothing smaller separates these hypotheses.

---

### Round 1 success assessment

Round 1 succeeded on its own terms: standard tables built, three natural experiments identified
(Hawaii within-island, Hawaii-vs-Japan, Taiwan-vs-Korea-vs-Japan), the adoption question definitively
resolved as unidentifiable, the New Zealand decomposition judged infeasible with a useful bound
recovered anyway, eight substantive counterexamples logged, and transparent M1–M5 scores assigned.

The most important output is not what was found but what turned out never to have been recorded in
identifiable form: **no public health system anywhere links a child's ancestry, household
environment and Kawasaki disease outcome in a way that could distinguish inheritance from upbringing.**


---

## Appendix: post-review corrections

Corrections applied after independent review of the track outputs. Recorded here rather than
silently patched, since several concern numbers that had already been written into tables.

1. **1982 Japan epidemic case count removed.** A figure of ~15,000 cases had been entered in
   `japan_national_kd_timeseries.csv` attributed to a "literature summary" but was not verified
   against any retrieved source. Nakamura 2013 presents temporal and prefecture data as colour
   maps and contains no raw annual counts. The cell is now `numerator unavailable`; the 1979/1982/
   1986 epidemics remain documented qualitatively only.
2. **1979-1980 survey response rate removed** — it had been carried over from a later survey wave.
3. **Attribution of the 254.0/100k (2011-2012) endpoint** corrected to Makino et al 2014, not
   Nakamura 2013.
4. **`us_ethnicity_comparison.png` deleted.** It plotted four Hawaii values (Japanese 140, other
   East Asian 60, White 35, Black/Hispanic 40 per 100,000) captioned as available stratified
   literature data. Three were approximations generated in code, and they contradict the verified
   Holman 2010 values used throughout this report (210.5 / 83.2 / 13.7). The figure was removed
   rather than patched. `cross_population_incidence.png` carries only verified values.
5. **Adoption power calculation corrected** (see §7). The earlier version compared a per-group
   child-year requirement against a total accrual computed at one child-year per adoptee,
   understating available exposure by roughly 3.5x and wrongly implying the study was
   size-limited. Linkage, not sample size, is the binding constraint for effects of 40% or more.
6. **All 17 catalogued PMIDs re-verified** against PubMed; every accession resolves to a real
   record whose title matches the catalogue entry.
7. **New Zealand composition bound.** Intermediate track files quoted both ~1.0 and ~1.3 per
   100,000 for the compositional upper bound under different scenario assumptions. Both are far
   below the observed 7.3 per 100,000 rise, so the conclusion is unchanged; the report quotes the
   population-based bound (2-11 of ~56 annual cases) rather than either scenario term, since that
   bound does not depend on assumed population shares.

Known remaining inconsistency: intermediate per-track CSVs (`NZ_*`, `JP_*`, `HI_*`, `US_*`) retain
their original values and are superseded by the merged `evidence_ledger.csv`,
`negative_evidence.csv` and `sources.csv` where they disagree.
