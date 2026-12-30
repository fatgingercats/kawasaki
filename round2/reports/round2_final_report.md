# Round 2 Final Report

Kawasaki disease (KD) public-data forensic investigation.
Evidence tags: **O** observation · **I** inference · **H** hypothesis · **U** unidentifiable.

---

## 1. Headline result

**In the same Japanese hospitals, over the same two months, under the same state of emergency:**

| Admissions | Change 2020 vs 2015–2019 | Significance |
|---|---|---|
| Gastrointestinal infections | **−86.3%** | aIRR 0.14 (0.04–0.43), P<0.001 |
| Droplet/contact respiratory infections | **−75.3%** | aIRR 0.25 (0.17–0.35), P<0.001 |
| **Kawasaki disease** | **−27.4%** | aIRR 0.73 (0.48–1.10), **P=0.12 — not significant** |

(O; PMID 33822065, Fukuoka Children's Hospital and 5 adjacent hospitals, 1,649 KD patients.)

Non-pharmaceutical interventions that removed three-quarters of droplet- and contact-transmitted
paediatric infection did **not** significantly reduce KD. The KD-to-infection admission ratio
*rose* from 0.12 to 0.40 (χ²=22.76, P<0.001).

This is the most discriminating single observation obtained across both rounds, because it is
internally controlled: same hospitals, same catchment, same months, same ascertainment.

**Crucially it does not mean KD is non-infectious.** Japan's nationwide count fell 35.6% in 2020
(17,347 → 11,173), and the distribution of days-of-illness at first hospital visit was
*identical* in 2019 and 2020 — so that decline was a real reduction in disease occurrence, not
delayed presentation (O; PMID 36251290). Something exogenous changed. It simply did not behave
like a droplet or contact pathogen.

## 2. Model ranking after Round 2

| Model | Score | Change from Round 1 | Status |
|---|---|---|---|
| P2 Multiple infectious triggers, common endpoint | **3.5** | ↑ | strengthened by heterogeneity |
| P4 Airborne replicating biological agent | **3.0** | ↑ | rises **by elimination** |
| P5 Non-replicating environmental antigen/toxin | **3.0** | ↑ | rises **by elimination**, tied with P4 |
| P7 KD is several distinct diseases | **3.0** | ↑ | viable, untested |
| P1 Single ubiquitous respiratory RNA pathogen | **2.0** | ↓ | weakened by NPI result |
| P6 Primary immune dysregulation | **1.5** | ↓ | weakened by 2020 decline |
| P3 KD patient as transmission amplifier | **0.5** | ↓↓ | **near-rejected** |

**P3 was actively falsified on its own prespecified criteria.** Round 1 carried it as a live
hypothesis. Round 2 found: zero documented serial transmission chains in the public literature;
the only event-level sibling pair with a recorded interval had **0 days** between onsets
(simultaneous, not serial), with both children parvovirus-IgM positive but showing *different*
phenotypes and different coronary outcomes; and no daycare or nosocomial KD transmission
sequence has ever been published (O/I).

**P4 and P5 rose by elimination, not by positive evidence.** This distinction matters and is
not cosmetic. No atmospheric or environmental exposure data were obtained in this round. Their
promotion reflects the failure of their competitors, and the report should not be read as
evidence *for* an airborne agent.

## 3. Gate 0 — Round 1 audit

Before any new analysis, Round 1's own outputs were audited for internal contradiction.

**Score sensitivity (the important finding).** Round 1 ranked M4 (ancestry × environment) first
at 4.0. Recomputed under five evidence-restriction regimes, M4 scored **exactly 5.0 in every
regime with zero contradicting rows** — including the most stringent (A/B-grade sources only;
complete numerator *and* denominator only). No observation violates it: Japan 254, Taiwan 60,
Hawaii Japanese 210.5 and Hawaii White 13.7 are all "explained".

That is the signature of an **unfalsifiable** model, not a well-supported one. Round 1's own
caveat is confirmed: M4's lead was an artefact of accommodating everything. This is why Round 2
re-specified the model set around mechanisms with distinguishable predictions.

**New Zealand.** The contradiction between a ~55–65% composition share and a ~14% figure is
resolved: the >100% scenarios came from assumed population shares that are inconsistent with the
observed data. The quantitative decomposition remains **withdrawn**. Only the population bound
survives — NZ Japanese children 0–4 (~1,200–3,750) generate ~2–11 of ~56 annual cases even at
Japan-level incidence, so composition cannot explain the +7.3 per 100,000 rise (I).

**Hawaii.** The 210.5 vs 13.7 contrast survives as a defensible comparison with its caveat
intact: the mixed-ancestry numerator/denominator problem remains unresolved and would require a
Census key to settle.

## 4. Age structure

Japan's age-specific incidence is **monomodal with its peak in the latter half of the first year
of life** (O; PMID 22447211, 21st nationwide survey; 23,730 patients). Median age at onset is
23.7 months (IQR 11.96–42.65) across 422,528 patients 1970–2020 (O; PMID 38319657). US mainland
peak age is 1 year with median 2 years and a *wider* distribution (O; PMID 12042581).

A peak as maternal antibody wanes is the classical signature of first exposure to a widespread
agent. It is equally compatible with an immune-developmental window, so it constrains timing
without identifying a mechanism.

**Correction applied this round:** two values previously entered in the age catalogue as
incidence rates (5.2 and 4.7 per 100,000 for Japanese infants) are **not incidence rates** —
PMID 38319657 reports rates of *increase* and seasonality coherence by age class, not
age-specific incidence. Marked numerator-available, rate-unavailable.

## 5. Work packages not executable

**WP3/WP4 — East Asia lead-lag and 3-year periodicity: NOT EXECUTED.** All three result tables
are empty by design. Japan's monthly series (2001–2010) and age-specific incidence curve exist
in the 21st survey only as **figures without numeric tables**; Japanese and Korean monthly
papers are abstract-only. Digitising an unlabelled plot would repeat exactly the error Round 1
refused with the Okinawa prefecture map. The preregistration was written and is locked for
future execution; **no lead-lag estimate and no 3-year-cycle verdict are claimed.** The 2027
prediction lock could not be written because there is no series to predict from.

**WP6 — atmospheric: NOT EXECUTED, as scoped.** All sources blocked (ERA5/Copernicus, NOAA
HYSPLIT, NOAA PSL); ERA5 additionally needs a registered key. The **binding** constraint is not
the network block: trajectory analysis requires daily-to-weekly onset windows and public KD data
are monthly at best. A full preregistration was written instead. Note that an atmospheric
association alone could never separate P4 from P5.

**WP8 — pathogen forensics: NOT EXECUTED, as scoped.** The omics audit is the deliverable, and
it is decisive on its own terms: of 10 catalogued KD datasets, **4 are grade D** (10x polyA
scRNA-seq or cultured cells — structurally unable to retain most viral RNA), 2 are C, 1 is B+,
and the single **grade-A** candidate (GSE255555, plasma cell-free RNA, 370 patients) has its
**raw files withheld for patient privacy**.

**This is the round's second major negative result.** A pathogen search on the available public
corpus would return a null that means nothing — it would test library chemistry, not biology.

## 6. Causal chain grading

| Edge | Claim | Grade |
|---|---|---|
| E1 | ancestry → susceptibility threshold | Probable |
| E2 | susceptible child → exposure | Unresolved |
| E3 | exposure → oronasal/respiratory entry | **Contradicted as droplet/contact** |
| E4 | entry → replication vs non-replicating stimulus | **Unresolved (the decisive gap)** |
| E5 | agent → household events | Probable: **shared exposure, not transmission** |
| E6 | household → age-dependent immune response | Probable |
| E7 | immune response → coronary arteritis | Confirmed |

## 7. Strongest counterevidence against the round's own direction

1. The matched-hospital KD decline (−27.4%) was **not statistically significant** — the same
   study that supports "not droplet/contact" also cannot exclude a modest droplet component.
2. The family-clustering conclusion rests on **one** event-level record. Publication bias against
   reporting simultaneous-onset pairs cannot be excluded; P3 is downgraded, not disproved.
3. RSV/influenza comparators in the original catalogue came from **different countries** than the
   KD data. Only the Japanese matched-hospital rows are country-matched, and the headline rests
   on those alone.
4. Switzerland reported a KD **increase** during the pandemic — a direct contradiction, though
   single-centre.
5. P4/P5 promotion is by elimination. No environmental data were obtained in either round.

## 8. What remains unidentifiable

- **U1** In-host replication — the P4/P5 discriminator. No public dataset can test it.
- **U2** Molecular subtypes — the P2/P7 discriminator. Same obstacle.
- **U3** Monthly cross-country phase relationships (Japan/Korea/Taiwan).
- **U4** Whether a 3-year cycle survives detrending.
- **U5** Individual adoption effect, Ryukyuan ancestry, NZ composition (carried from Round 1).
- **U6** Hawaii mixed-ancestry denominator.

## 9. Highest-information next analysis

**Within public data:** obtain numeric monthly KD series for Japan, Korea and Taiwan by
requesting tabular data from the nationwide survey authors. This is the only route to WP3/WP4
that does not involve digitising unlabelled figures, and it would settle U3 and U4.

**Realistically, however, the public-data phase is near its information ceiling.** Every
surviving model is compatible with all obtainable public data. Further epidemiological rounds
will refine incidence estimates without changing the ranking.

## 10. Minimum decisive experiment

Detailed in `minimum_decisive_experiment.md`. In brief: a prospective acute-phase KD cohort with
**matched febrile controls** (not healthy controls), sampled **pre-IVIG** and serially, using
**rRNA-depleted total RNA — never polyA selection** — across nasopharynx, plasma cell-free RNA,
whole blood, stool and household dust, with **reagent and environmental blanks sequenced in
every batch**. Household contacts sampled on the same schedule close out P3 definitively.
Trajectory over days 0/3/14/60 separates replication (rising or persisting load) from a
non-replicating antigen (monotonic decay) — the P4/P5 discriminator that no epidemiology can
provide.


---

## Appendix: post-review corrections

Independent review flagged nine substantive defects in sub-agent outputs. All concerned durable
numbers, so they are recorded here rather than silently patched.

1. **Fabricated author attribution.** `family_timing_events.csv` credited PMID 31014402 to
   "Vignesh et al." No author metadata had been retrieved. Verified authors are **Maggio MC,
   Cimaz R, Alaimo A, Comparato C, Di Lisi D, Corsello G**, J Med Case Rep 2019;13:129. Corrected.
2. **Unit-ambiguous ages in the only event-level record.** Sibling ages were stored as bare `9`
   and `7`, which read as years and would make the index case appear 9 years old. Verified from
   source: **9 months** (sister) and **7 years** (brother). Corrected — this matters because the
   sister's age sits exactly in the maternal-antibody-waning window discussed in §4.
3. **Unverified library chemistry.** GSE178491 was catalogued as ribo-depleted, stranded,
   2×150 bp, 20–40M reads. None of these were retrieved from GEO, SRA or the publication — the
   metadata fetch returned no series and the full-text fetch failed. All four fields set to
   `unverified` and the pathogen-search grade downgraded to **B+ (PROVISIONAL)**. This is
   consequential: GSE178491 was the *only* non-withheld dataset rated usable for pathogen search,
   so §5's conclusion now rests on an assumption that must be checked against SRA run metadata
   before any such search is attempted.
4. **PMID printed as a sample size.** `family_model_comparison.md` listed "large
   population-level prevalence data (33,902,073)" — that figure is the PMID of the Japanese
   registry study. Actual n = 89,725. Corrected.
5. **`covid_comparator_decline.png` deleted.** It plotted influenza at −50% and adenovirus at
   −40.0%, but the underlying table records only "suppressed 2020–2022; resurgence 2023–2024" and
   "22.1% positivity shift during relaxation" — no percentage decline was ever extracted. Its
   Panel C also compared a US NIS October–December KD figure against a US PHIS April nadir as
   though they were the same period and dataset.
6. **`age_incidence_curves.png` deleted.** It plotted "Hawaii avg 61.1" as a 0–4y rate beside
   genuine 0–4y rates. That value is the unweighted mean of the <1y (83.2) and 1–4y (39.0) rates;
   those bands span 1 and 3 years respectively, so the person-year-weighted value is ≈50.1 and
   the plotted bar was not a valid 0–4y rate.
7. **Age-catalogue rate correction** (also noted in §4): 5.2 and 4.7 per 100,000 were not
   incidence rates.

`covid_matched_comparison.png` — built and verified in the orchestrating session from the
country-matched Fukuoka study — carries the headline comparison instead of the deleted figure.

**Effect on conclusions.** None of the §1 headline numbers were affected; they come from
PMID 33822065 and 36251290 and were verified against source abstracts directly. The corrections
weaken the *omics* conclusion slightly (defect 3) and strengthen the family-clustering
conclusion's precision (defect 2). Superseded per-track intermediates remain in the artifact
store and are overridden by the tables cited in this report where they disagree.
