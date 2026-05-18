# 🫁 Lung Cancer Survival Analysis

<div align="center">

![Python](https://img.shields.io/badge/Python-3.8%2B-3776AB?style=flat-square&logo=python&logoColor=white)
![lifelines](https://img.shields.io/badge/lifelines-0.27%2B-1D9E75?style=flat-square)
![sklearn](https://img.shields.io/badge/scikit--learn-1.0%2B-F7931E?style=flat-square&logo=scikit-learn&logoColor=white)
![Status](https://img.shields.io/badge/Status-Research%20%2F%20Educational-blue?style=flat-square)
![Domain](https://img.shields.io/badge/Domain-Oncology%20%7C%20RWE%20%7C%20Survival-e74c3c?style=flat-square)
![Methods](https://img.shields.io/badge/Methods-KM%20%7C%20Cox%20PH%20%7C%20AFT-7F77DD?style=flat-square)

**End-to-end survival analysis on the NCCTG Lung Cancer dataset — Kaplan-Meier estimation, log-rank testing, Cox Proportional Hazards modelling, and Weibull AFT — with clinical interpretations throughout.**

*For research and educational use only. Not validated for clinical decision-making.*

</div>

---

## 📋 Table of Contents

- [Clinical Context](#-clinical-context)
- [Dataset](#-dataset)
- [Analysis Pipeline](#-analysis-pipeline)
- [Key Results](#-key-results)
- [Methods Overview](#-methods-overview)
- [Project Structure](#-project-structure)
- [Quick Start](#-quick-start)
- [Methodology Deep-Dive](#-methodology-deep-dive)
- [Preprocessing Decisions](#-preprocessing-decisions)
- [Limitations & Caveats](#-limitations--caveats)
- [Next Steps](#-next-steps)

---

## 🏥 Clinical Context

Survival analysis is the standard statistical framework for analysing **time-to-event data** in oncology — whether that event is death, disease progression, relapse, or treatment response. Unlike binary classification, survival analysis correctly handles **censored observations**: patients who were lost to follow-up, withdrew from the study, or were still alive when the study ended.

This notebook analyses **overall survival (OS)** in advanced lung cancer patients, stratified by clinical and demographic covariates. Methodology maps directly to what you would find in:
- Phase II/III clinical trial OS analyses
- Real-World Evidence (RWE) studies from EHR or claims data
- Regulatory submissions (FDA, EMA) requiring OS/PFS endpoints

---

## 📊 Dataset

**Source:** NCCTG Lung Cancer dataset (`lung.csv`) — originally from the North Central Cancer Treatment Group, also available as `lung` in R's `survival` package.

| Feature | Description | Type | Used in Model |
|---------|-------------|------|---------------|
| `time` | Survival/follow-up time (days) | Continuous | ✅ Outcome |
| `status` | Event indicator: 2=dead, 1=censored → recoded to 1=event, 0=censored | Binary | ✅ Outcome |
| `age` | Patient age at entry | Continuous | ✅ |
| `sex` | 1=Male, 2=Female → recoded to 0=Male, 1=Female (numeric, permanent) | Binary | ✅ |
| `ph.ecog` | ECOG performance status (0–4, 0=asymptomatic) | Ordinal | ✅ |
| `ph.karno` | Karnofsky score (physician-rated, 0–100) | Continuous | ✅ |
| `pat.karno` | Karnofsky score (patient-rated, 0–100) | Continuous | ✅ |
| `meal.cal` | Calories consumed at meals | Continuous | ✅ |
| `wt.loss` | Weight loss last 6 months (kg) | Continuous | ✅ |
| `inst` | Institution code | Nominal ID | ❌ Dropped — not a clinical predictor |

**Sample size:** 228 patients → 226 after dropping 2 rows with missing `ph.ecog`

> **Censoring:** ~28% of patients are censored. Verified as likely non-informative via covariate comparison between censored and event groups (see [Preprocessing Decisions](#-preprocessing-decisions)).

---

## 🔄 Analysis Pipeline

```
Raw lung.csv
      │
      ▼
┌──────────────────────────┐
│  Encoding & Cleaning      │  ← recode status/sex (numeric, permanent);
│                           │    drop inst; median imputation (clinical cols only);
│                           │    dropna ph.ecog; informative censoring check
└──────────────────────────┘
      │
      ▼
┌─────────────────────┐
│  Distribution EDA    │  ← histplot, KDE of survival times; event vs censored
└─────────────────────┘
      │
      ├──────────────────────────────────────────────┐
      ▼                                              ▼
┌──────────────────┐                    ┌────────────────────────┐
│  Non-Parametric  │                    │  Semi-Parametric       │
│  ─────────────── │                    │  ─────────────────────  │
│  Kaplan-Meier    │                    │  Cox Proportional      │
│  Nelson-Aalen    │                    │  Hazards Model         │
│  Log-rank test   │                    │  (multivariable)       │
└──────────────────┘                    └────────────────────────┘
      │                                              │
      ▼                                              ▼
┌──────────────────┐                    ┌────────────────────────┐
│  Stratified KM   │                    │  PH Assumption Check   │
│  curves by sex   │                    │  (Schoenfeld residuals)│
│  + at-risk table │                    │  CV C-index (5-fold)   │
└──────────────────┘                    └────────────────────────┘
                                                     │
                                                     ▼
                                        ┌────────────────────────┐
                                        │  Weibull AFT (optional)│
                                        │  Parametric comparator │
                                        └────────────────────────┘
```

---

## 📈 Key Results

| Analysis | Result | Interpretation |
|----------|--------|----------------|
| Median OS (overall) | ~310 days | Half of patients die within ~10 months |
| Log-rank test (Male vs Female) | p < 0.05 | Statistically significant survival difference by sex |
| Cox PH — sex (HR) | HR < 1 for Female | Women have lower hazard (better survival), adjusting for all covariates |
| Cox PH — ph.ecog (HR) | HR > 1 | Higher ECOG score = worse survival |
| Apparent C-index (in-sample) | ~0.64 | Optimistic — trained and evaluated on same data; reported for reference only |
| Cross-validated C-index (5-fold) | reported at runtime | Unbiased discrimination estimate |
| PH assumption | Not violated | Schoenfeld residuals: hazard ratios stable over time |
| Informative censoring | Likely non-informative | Censored/event covariate means broadly comparable |

> Exact values vary by environment. Re-run the notebook for live results.

---

## 🔬 Methods Overview

### Non-Parametric

| Method | Purpose | Key Output |
|--------|---------|------------|
| **Kaplan-Meier** | Estimate survival function S(t) | Survival curve + median OS + 95% CI |
| **Nelson-Aalen** | Estimate cumulative hazard H(t) | Hazard accumulation over time |
| **Log-rank test** | Compare survival between groups | p-value; most powerful under proportional hazards |

### Semi-Parametric

| Method | Purpose | Key Output |
|--------|---------|------------|
| **Cox PH** | Multivariable hazard modelling | Hazard ratios per covariate |
| **Schoenfeld residuals** | Test PH assumption | Pass/fail per covariate |
| **Apparent C-index** | In-sample discrimination (reference only) | 0.5 = random, 1.0 = perfect |
| **Cross-validated C-index** | Unbiased discrimination estimate | 5-fold CV mean ± std |

### Parametric (Optional / Educational)

| Method | Purpose | Key Output |
|--------|---------|------------|
| **Weibull AFT** | Parametric survival model | Acceleration factor per covariate |

---

## 📁 Project Structure

```
lung-cancer-survival-analysis/
│
├── Lung_cancer_Survival_analysis_fixed.ipynb   # Reviewed & corrected notebook
├── lung.csv                                     # NCCTG dataset
├── README.md                                    # This file
└── requirements.txt                             # Dependencies
```

---

## ⚡ Quick Start

### Install dependencies

```bash
pip install lifelines pandas numpy matplotlib seaborn scikit-learn jupyter
```

Or via requirements file:

```bash
pip install -r requirements.txt
```

### Run

```bash
jupyter notebook "Lung_cancer_Survival_analysis_fixed.ipynb"
```

### Minimal survival analysis

```python
import pandas as pd
from lifelines import KaplanMeierFitter, CoxPHFitter

df = pd.read_csv("lung.csv", index_col=0)

# Encode once, keep numeric throughout
df['status'] = df['status'].map({2: 1, 1: 0})     # 1=event, 0=censored
df['sex']    = df['sex'].map({1: 0, 2: 1})         # 0=Male, 1=Female
df.drop(columns=['inst'], inplace=True)             # nominal ID, not a predictor

# Impute clinical numeric columns only
clinical_cols = ['ph.karno', 'pat.karno', 'meal.cal', 'wt.loss']
df[clinical_cols] = df[clinical_cols].fillna(df[clinical_cols].median())
df.dropna(subset=['ph.ecog'], inplace=True)

# Kaplan-Meier
kmf = KaplanMeierFitter()
kmf.fit(df['time'], df['status'])
print("Median OS:", kmf.median_survival_time_)

# Cox PH
cph = CoxPHFitter()
cph.fit(df, duration_col='time', event_col='status')
cph.print_summary()
print("Apparent C-index:", cph.concordance_index_)
```

---

## 🔬 Methodology Deep-Dive

### 1. Encoding

Two recodings are mandatory before any survival analysis:

```python
# NCCTG uses 2=dead, 1=censored — lifelines expects 1=event, 0=censored
df['status'] = df['status'].map({2: 1, 1: 0})

# sex: encoded once, stays numeric throughout the entire notebook
df['sex'] = df['sex'].map({1: 0, 2: 1})   # 0=Male, 1=Female
```

Getting status encoding wrong silently inverts all survival estimates — the most dangerous preprocessing error in survival analysis. `sex` is encoded once and stays numeric; string labels are used only inline at plot time, never by mutating the column.

### 2. Missing Value & Feature Strategy

| Column | Strategy | Rationale |
|--------|----------|-----------|
| `ph.karno`, `pat.karno`, `meal.cal`, `wt.loss` | Median imputation | Right-skewed numeric; median is robust to outliers |
| `ph.ecog` | Drop rows (2 removed) | Primary performance covariate; imputing ordinal clinical scores introduces systematic bias |
| `inst` | **Dropped entirely** | Nominal institution ID — not a clinical predictor; median-imputing it is meaningless and including it in Cox PH imposes a false linear ordering across hospitals, biasing all other coefficient estimates |
| `time`, `status` | Never imputed | Define the outcome — imputing them manufactures data |

### 3. Informative Censoring Check

Before modelling, covariate means are compared between censored (status=0) and event (status=1) patients across age, ECOG, Karnofsky scores, weight loss, and meal calories. Both KM and Cox PH assume censoring is **non-informative** — patients who exit early are representative of those who remain in terms of future risk. Systematic differences between groups require this assumption to be flagged.

```python
censoring_check = df.groupby('status')[
    ['age', 'ph.ecog', 'ph.karno', 'pat.karno', 'wt.loss', 'meal.cal']
].mean().round(2)
censoring_check.index = ['Censored (0)', 'Event / Dead (1)']
print(censoring_check)
```

### 4. Kaplan-Meier Estimator

`S(t) = ∏ᵢ: tᵢ ≤ t (1 − dᵢ / nᵢ)`

Where dᵢ = events at time tᵢ, nᵢ = subjects at risk. Non-parametric — makes no distributional assumption. Handles censoring correctly by updating the risk set at each event time.

**Key outputs:**
- `kmf.survival_function_` — S(t) at each event time
- `kmf.median_survival_time_` — time where S(t) crosses 0.5
- `kmf.cumulative_density_` — F(t) = 1 − S(t), probability event has occurred by time t
- Cumulative hazard H(t) — estimated via `NelsonAalenFitter` (`naf.plot()`), not KM

### 5. Stratified KM + Log-Rank Test

Separate KM fit per group using numeric sex masks — no string mutations:

```python
M = (df['sex'] == 0)   # Male
F = (df['sex'] == 1)   # Female

from lifelines.statistics import logrank_test
results = logrank_test(T[M], T[F], E[M], E[F])
print(results.summary)
```

At-risk table added via `add_at_risk_counts` — standard in published oncology papers and regulatory OS readouts. The log-rank test is most powerful when hazard ratios are proportional over time. If curves cross, use Fleming-Harrington or RMST instead.

### 6. Cox Proportional Hazards Model

`h(t|X) = h₀(t) · exp(β₁X₁ + β₂X₂ + ... + βₚXₚ)`

- **h₀(t):** baseline hazard — unspecified (semi-parametric; no distributional assumption)
- **exp(βᵢ):** hazard ratio (HR) — HR > 1 = increased risk, HR < 1 = reduced risk
- **95% CI for HR:** if the interval excludes 1.0 → statistically significant at α = 0.05

Fitted on a clean df (inst dropped, all covariates numeric). PH assumption tested via `cph.check_assumptions(df, p_value_threshold=0.05, show_plots=True)`.

### 7. C-index (Concordance Index)

Two values are always reported:

| C-index | Method | Use |
|---------|--------|-----|
| **Apparent** | `cph.concordance_index_` on training data | Reference only — optimistic |
| **Cross-validated** | 5-fold KFold + `concordance_index()` on held-out folds | Primary reportable metric |

```python
from lifelines.utils import concordance_index
from sklearn.model_selection import KFold
import numpy as np

c_scores = []
for train_idx, test_idx in KFold(n_splits=5, shuffle=True, random_state=42).split(df):
    cph_cv = CoxPHFitter()
    cph_cv.fit(df.iloc[train_idx], duration_col='time', event_col='status')
    ci = concordance_index(
        df.iloc[test_idx]['time'],
        -cph_cv.predict_partial_hazard(df.iloc[test_idx]),
        df.iloc[test_idx]['status']
    )
    c_scores.append(ci)
print(f"CV C-index: {np.mean(c_scores):.4f} +/- {np.std(c_scores):.4f}")
```

### 8. Weibull AFT (Optional / Educational)

Parametric alternative — models log(T) directly: `log(T) = μ + γᵀX + σε`. Outputs an **acceleration factor** rather than a hazard ratio — exp(γ) > 1 means the covariate lengthens time-to-event. Preferred in HTA cost-effectiveness models requiring extrapolation beyond the observed follow-up window.

---

## ⚠️ Limitations & Caveats

- **`inst` excluded from analysis.** Institution code is a nominal ID with no meaningful clinical interpretation as a continuous variable. In a formal multi-site study, a stratified Cox PH (stratifying on institution) would be the appropriate adjustment approach.
- **Single-arm observational data.** No treatment randomisation — sex comparisons are observational and subject to unmeasured confounding.
- **Median imputation for clinical scores.** Imputing `pat.karno` and `ph.karno` with population medians can attenuate covariate effect estimates. Multiple imputation (MICE) is more principled for formal analyses.
- **ECOG dropped rather than imputed.** 2 rows removed — minimal impact here. In studies with higher ECOG missingness, imputation or sensitivity analysis should be considered.
- **PH assumption.** Schoenfeld residual tests have limited power in small samples (~226 patients). Biological evidence for time-varying HRs should override a statistical non-rejection.
- **Apparent C-index is optimistic.** Always report the cross-validated C-index as the primary discrimination metric. The apparent C-index is included as a reference point only.
- **External validity.** NCCTG data is from the 1990s. Modern lung cancer OS (EGFR/ALK inhibitors, PD-L1 checkpoint blockade) looks substantially different — do not benchmark these estimates against contemporary trial results.

---

## 🚀 Next Steps

```
Statistical enhancements
├── Competing risks analysis (Fine-Gray model) — if non-cancer death is relevant
├── Time-varying covariates in Cox PH — for treatments that change post-baseline
├── Multiple imputation (MICE) — replace median imputation for Karnofsky scores
└── Restricted Mean Survival Time (RMST) — robust alternative when PH is marginal

Model extensions
├── Stratified Cox PH by inst — if multi-site adjustment is required
├── Random survival forests — non-parametric, handles interactions and non-linearity
└── Deep learning: DeepSurv, DRSA — for high-dimensional or imaging feature sets

Clinical applications
├── Biomarker subgroup analyses (TMB, PD-L1 if available)
├── Propensity score matching — for cleaner observational group comparisons
└── External validation on TCGA or SEER lung cancer cohort
```

---

## 📦 Requirements

```
lifelines>=0.27
pandas>=1.3
numpy>=1.21
matplotlib>=3.4
seaborn>=0.11
scikit-learn>=1.0
jupyter>=1.0
```

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.

---

## 🙏 Acknowledgements

- **Dataset:** Loprinzi CL et al. — *Prospective evaluation of prognostic variables from patient-completed questionnaires*, Journal of Clinical Oncology, 1994.
- **Library:** Davidson-Pilon C — *lifelines: survival analysis in Python*, JOSS, 2019.

---

<div align="center">

**⚕️ For research and educational use only.**  
**All clinical interpretations must be validated by qualified medical and statistical professionals.**

</div>
