# PERIODICITY ANALYSIS PREREGISTRATION (WP4)
## Written BEFORE spectral analysis or data inspection

**Date locked**: 2026-08-09
**Investigator**: Kawasaki disease forensic pathogen investigation, Round 2

---

## Objective

Determine whether Kawasaki disease incidence exhibits a statistically significant ~3-year
cycle that is:
1. Independent of long-term trend
2. Independent of change points
3. Robust to diagnostic change
4. Replicable across multiple time series (Japan, Korea, Taiwan)

---

## Hypotheses (pre-specified)

### H_period_0 (Null): No significant periodic cycle
- KD incidence follows long-term trend + noise
- Apparent 3-year peaks are regression to mean or artifacts of annual aggregation
- Spectral power is evenly distributed across frequencies

### H_period_3yr: Significant 3-year cycle
- Power spectrum has significant peak at period = 3 years
- Peak is stable in time (rolling-window analysis)
- Peak is independent of long-term trend and change points
- 3-year periodicity survives deseasonalisation and detrending

### H_period_other: Significant cycle at different period
- Power spectrum peak at 2-year, 6-year, or other period
- Excludes the nominal 3-year cycle (or finds it non-significant)
- Suggests alternative mechanism (e.g., biennial oscillation in environmental trigger,
  6-year ecological recharge cycle)

### H_period_lunar: Calendar/lunar synchrony
- If 3-year peak exists, it aligns with Gregorian calendar (e.g., phases of La Niña,
  Asiatic monsoon index phase) or lunar calendar (e.g., Chinese Zodiac cycles)
- Synchrony index tested via harmonic regression at specific lunar/solar alignments

---

## Primary Analysis Series (pre-specified)

**Series ranking by quality & length**:
1. **Japan nationwide** (preferred): Longest record with stable definition; use full available range
2. **South Korea** (equivalent quality): Same-insurance-code definition; use full range
3. **Taiwan national** (equivalent): NHIRD with consistent ICD-9; use full range
4. **Hawaii long series** (if obtainable): Out-of-region control (no shared environmental trigger)

If a series has documented change point in case definition (e.g., Japan 2012 echocardiography
guideline change), analyse separately before and after, then combine with explicit adjustment.

---

## Data Preparation Pipeline (IMMUTABLE - locked before spectral analysis)

```
RAW MONTHLY SERIES
       ↓
[Step 1] CHANGE POINT DETECTION
         - Method: Binary Segmentation (Binseg), asymptotic test
         - Test periods: 2008-2019 only (pandemic separate)
         - Min segment length: 12 months
         - Detect breaks at α=0.05
         - Output: Change points if detected
       ↓
[Step 2] DETRENDING (conditional on change points)
         - If NO change point detected: Polynomial fit (order 2, cubic if strong curvature)
         - If change point detected: Piecewise linear (segment-wise trend removal)
         - Residual = observed - fitted trend
         - Output: Detrended series
       ↓
[Step 3] DESEASONALISATION
         - Remove calendar seasonality: 12-month moving average and subtract
         - Preserve seasonal anomalies (e.g., winter vs summer baseline shift)
         - Output: Seasonally adjusted series (detrended + deseasonalised)
       ↓
[Step 4] STANDARDISATION
         - z-score: (x - μ) / σ where μ, σ computed on full 2008-2019 series
         - Output: Standardised series, μ=0, SD=1
       ↓
[Step 5] SPECTRAL ANALYSIS
         - See next section
```

**Rationale for pipeline order**: 
- Trend removal BEFORE deseasonalisation prevents overfitting seasonal model to trend
- Change points detected on raw series to avoid bias from trend removal
- Piecewise detrending (if breaks present) preserves amplitude shifts as real process

---

## Spectral Analysis Methods (pre-specified)

### Method 1: Lomb-Scargle Periodogram (for irregular sampling)
- Normalised power spectrum
- Test at nominal periods: 2.0, 3.0, 3.5, 4.0, 6.0, 12.0 years
- Significance threshold: False Alarm Probability (FAP) = 0.05 via 1000 bootstrap permutations
- Output: Power at each period, p-value, 95% CI

### Method 2: Wavelet Power Spectrum (for time-localized oscillations)
- Continuous wavelet transform with Morlet mother wavelet (ω₀ = 6)
- Cone of influence: ignore edge effects
- Significance testing: surrogates (phase randomization, preserve autocorrelation structure)
- Report 2D power matrix (time vs period) and integrated power by period
- Output: Power contours, global wavelet spectrum (time-integrated), p-values

### Method 3: Autocorrelation Function (ACF)
- Report ACF to lag 60 months
- Significant autocorrelation at lags 36±6 months (i.e., 30-42 month band) supports 3-year cycle
- Lags 24±6 months, 48±6 months test for 2-year and 4-year alternatives
- Output: ACF plot, 95% CI, p-values for specified lags

### Method 4: Harmonic Regression (parametric test)
- Fit sinusoids at each candidate period (2, 3, 3.5, 4, 6, 12 years)
- Period p tested as: y(t) = A·sin(2π·t/p + φ) + noise
- Report amplitude (A), phase (φ), R² for each period
- Test significance: F-test, α=0.05
- Multiple comparison correction: Bonferroni on 6 period tests → α = 0.05/6 = 0.0083
- Output: Amplitude ± SE, phase ± SE, F-stat, p-value

### Method 5: Block Bootstrap Confidence Interval
- Bootstrap samples: 1000 replicates with block size = 12 months (preserve autocorrelation)
- Re-estimate period and amplitude on each replicate
- Report 95% CI on period estimate
- Tests robustness to sampling variability

### Method 6: Permutation Testing (null distribution)
- Permute the seasonal residuals (break temporal order)
- Recompute Lomb-Scargle spectrum on 1000 permutations
- Report: observed power, p-value as proportion of permutations with ≥ observed power at each period
- Null hypothesis: no true cycle, only noise

### Method 7: Rolling-Window Phase Stability (if series ≥96 months)
- 48-month window, step size 12 months
- Estimate phase at 3-year period in each window
- If phase stable (SD < 45°), supports sustained oscillation
- If phase drifts or reverses, suggests transient or amplitude-modulated cycle
- Output: Phase time series, SD estimate

---

## Calendar & Lunar Synchrony Testing (if 3-year power is significant)

**Hypothesis H_period_lunar requires explicit testing:**

If 3-year power is significant, test whether peaks align with:
1. **Gregorian calendar**: Peaks at specific calendar year (e.g., every 3rd year in same month)
   - Harmonic regression at 1-year frequency: y = A·sin(2π·t/12 + φ)
   - Test if phase aligns with Jan 1, Apr 1, July 1, Oct 1 (4 alignments to test)
   
2. **Lunar calendar**: Peaks aligned with Chinese zodiac 3-year animal cycle
   - Map outbreak months to lunar calendar
   - Test phase alignment with Gregorian → lunar phase shift (~11 days/year)
   
3. **Environmental indices** (if accessible):
   - La Niña/El Niño phase (ENSO index, 2-7 year cycle)
   - Asiatic monsoon index (annual + 3-year variance component)
   - Measure cross-wavelet coherence with KD series

**Multiple comparison correction**: 
- If testing K calendar alignments, apply Bonferroni: α = 0.05/K
- REPORT: number of tests actually performed, correction method, adjusted α threshold

**IMPORTANT**: Do NOT compute calendar alignment statistics after observing the power spectrum.
This section locked here; execute ONLY if 3-year power is significant at FAP < 0.05.

---

## Primary Outcome Measures

1. **Period estimate** (months): Central frequency of spectral peak; report ± 95% CI
2. **Spectral power at 3-year period**: Normalised power (0-1 scale); report p-value
3. **FAP-adjusted p-value**: False Alarm Probability for 3-year peak significance
4. **Amplitude (if significant)**: A ± 95% CI in original units (cases/month)
5. **Phase stability**: SD of phase over rolling windows (if series permits)
6. **Decomposition**: Trend + seasonal + residual + oscillatory components

---

## Series-Specific Preprocessing Rules

**Japan nationwide**:
- If echocardiography guideline change documented (2012): split pre/post, report separately and combined
- If month-level aggregation exists, use directly
- If only weekly reported, aggregate to months

**South Korea**:
- Use same-definition insurance records only (NHIS enrollment cohort preferred)
- If case definition changed, document inflection point and analyse pre/post

**Taiwan**:
- NHIRD ICD-9 codes for KD: extract 446.1; verify no code migration across study period
- If diagnosis rate jumps (e.g., new guideline), treat as change point

---

## Decision Rules for Interpretation

**3-year cycle is SIGNIFICANT if**:
- Lomb-Scargle power at 36-month period: FAP < 0.05
- AND wavelet power time-integrated: p < 0.05
- AND harmonic regression: F-stat significant at α=0.0083 (Bonferroni-corrected)
- AND amplitude ≥ 10% of baseline incidence (real effect size, not statistical noise)

**3-year cycle is SUSTAINED (not transient) if**:
- Rolling-window phase SD < 60° over 2008-2019
- AND power is consistent across century splits (first 50%, second 50% of data)

**3-year cycle is INDEPENDENT OF TREND if**:
- Lomb-Scargle on detrended residuals confirms peak still significant
- AND removing trend does not create artificial periodicities (compare raw vs detrended spectra)

**3-year cycle is INDEPENDENT OF SEASONALITY if**:
- Deseasonalised series shows same spectral peak as raw series
- AND seasonal amplitude ≠ 3-year amplitude (they don't confound)

**Alternative period (2-year, 6-year, etc.) is SIGNIFICANT if**:
- Spectral power exceeds 3-year power
- AND the alternative period itself meets significance threshold

---

## Falsification & Negative Result Protocol

**If spectral analysis finds NO significant peak at 3-year period**:
- This is a MAJOR FINDING, not a failure
- Report: (a) power at 3-year period, (b) FAP for that power, (c) highest power period
- State plainly: "the 3-year cycle observed in historical summaries is not statistically
  significant in monthly nationwide data after trend and seasonal removal"
- Discuss: could historical 3-year reports reflect (i) counting artifacts from annual
  aggregation, (ii) observer bias (scientists noting peaks they expected), or
  (iii) real cycles present in prefectural data but averaged away at national level
- List as null result with full power (negative evidence against H_period_3yr)

---

## Output Data & Files

**Quantitative outputs**:
- `periodicity_results.csv`: Period, power, FAP p-value, amplitude, phase, confidence intervals
- `spectral_diagnostics.csv`: Lomb-Scargle power at each test period; wavelet integrated power;
  harmonic F-stats and p-values
- `rolling_window_phase.csv`: Time, phase (if applicable), SD, confidence interval

**Visualisations**:
- `periodicity_spectrum.png`: Multi-panel figure showing (a) detrended + deseasonalised time series,
  (b) Lomb-Scargle spectrum with significance threshold, (c) wavelet power contours,
  (d) ACF with lag bands of interest
- Apply figure-style skill: publication grade, clear axes, significance lines labeled

**Narrative**:
- `three_year_cycle_verdict.md`: Plain-language interpretation of results; statement of whether
  H_period_3yr is supported, rejected, or indeterminate
- `prediction_2027_locked.md`: Explicit 2027 prediction (see next section)

---

## Post-hoc Analysis (if needed)

If results suggest a cycle at non-3-year period (e.g., 2-year or 6-year):
- Report it plainly
- Do NOT reframe as "it's really 3 years but phase-shifted" or "it's harmonic"
- Instead: discuss biological mechanism for the observed period
- Update model support assessment (e.g., "2-year biennial cycle supports P4 environmental
  trigger with 2-year ecological recharge; 3-year cycle is rejected")

---

## CRITICAL: No data peeking before pipeline lock

This preregistration was completed on 2026-08-09, BEFORE:
- Inspecting monthly KD time series plots
- Computing any power spectra
- Testing for calendar alignments
- Estimating periods

The pipeline above is IMMUTABLE. Any deviation from this pipeline must be explicitly
documented as a post-hoc analysis and labelled as such.

---

END PERIODICITY PREREGISTRATION
