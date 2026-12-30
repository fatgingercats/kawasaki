# Exclusion Rules

## Source inclusion

A source enters `sources.csv` if it reports **either** (a) KD case counts or
incidence with an identifiable population and period, **or** (b) a population
denominator usable for KD rate construction, **or** (c) dataset documentation
relevant to the adoption-identifiability audit.

## Source exclusion

Excluded from quantitative tables (may be retained as context with
`source_type = narrative`):

- E1. Reviews or commentaries reporting no primary numerator or denominator.
- E2. Case reports and case series without a defined source population.
- E3. Studies whose case definition cannot be determined even at ICD level.
- E4. Studies reporting only proportions among cases (e.g. "38% of cases were
  Japanese") with no denominator — these describe case composition, not risk,
  and must never be presented as incidence.
- E5. Duplicate reports of the same survey wave — the primary report is retained,
  the duplicate recorded with `notes = duplicate_of:<source_id>`.
- E6. MIS-C / PIMS-TS cohorts from 2020 onward, unless KD is separated from MIS-C.
  MIS-C is a distinct post-infectious entity and mixing it corrupts both the age
  distribution and the ethnicity signal.

## Period handling

- E7. Cross-period comparison requires overlapping years. Non-overlapping periods
  may be compared only with `comparability_grade = C` and an explicit note.
- E8. Japanese nationwide survey waves are treated as discrete two-year windows,
  not interpolated to annual values.
- E9. The 1979, 1982 and 1986 Japanese epidemic years are always flagged; including
  or excluding them changes baseline estimates materially and must be stated.
- E10. 2020–2022 is analysed separately everywhere. Pandemic non-pharmaceutical
  interventions changed both KD incidence and healthcare-seeking, so pooling these
  years with earlier baselines is prohibited.

## Ethnicity handling

- E11. If a study assigns mixed-ancestry children to a single group, the rule used
  is recorded. If the rule is unknown, `mixed_ancestry_handling = unknown` and the
  row cannot support a fine-grained ancestry-ordering claim.
- E12. Numerator and denominator ethnicity classifications must come from
  compatible schemes. An ethnic group counted "alone or in combination" in the
  numerator and "alone" in the denominator inflates the rate; such rows are marked
  `notes = numerator_denominator_ethnicity_mismatch` and excluded from primary
  rate ratios.
- E13. New Zealand prioritised ethnicity and total-response ethnicity are not
  interchangeable; each series states which is used.

## Inference prohibitions

- E14. No individual-level effect is inferred from ecological data. State-level
  adoption prevalence correlated with state-level KD rates cannot be reported as
  an adoption effect on risk.
- E15. Okinawa Prefecture residence is not individual Ryukyuan ancestry.
- E16. A rate difference is not attributed to biology until diagnostic capture has
  been explicitly considered and either excluded or acknowledged as unresolved.
- E17. Missing data are not imputed to favour any model. A gap is reported as a gap.
- E18. Synchrony between two regions' time series is not evidence of a shared
  transmissible agent by itself; shared seasonality, shared reporting cycles and
  shared diagnostic guideline changes are competing explanations of equal standing
  in Round 1.
