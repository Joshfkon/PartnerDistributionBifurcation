# Replication Materials

## The Concentration Mechanism: Male Partner Distribution Bifurcation and the Collapse of the Moderate Middle

**Author:** Joshua Konstantinos  
**Date:** January 2025

---

## Overview

This repository contains replication code for the paper "The Concentration Mechanism: Male Partner Distribution Bifurcation and the Collapse of the Moderate Middle."

The paper documents a post-2012 shift in the male partner distribution among never-married young adults, characterized by a collapse of the "moderate middle" (3-5 lifetime partners) with bifurcation into both exclusion (1-2 partners) and modest concentration (6-9 partners).

---

## Data Requirements

### Primary Data Source
**National Survey of Family Growth (NSFG)** - Public-use data files from the CDC

Download from: https://www.cdc.gov/nchs/nsfg/nsfg_questionnaires.htm

### Required Waves
| Wave | Format | Files Needed |
|------|--------|--------------|
| 2006-2010 | Stata (.dta) | Female Respondent, Male Respondent |
| 2011-2013 | Stata (.dta) | Female Respondent, Male Respondent |
| 2013-2015 | Stata (.dta) | Female Respondent, Male Respondent |
| 2015-2017 | Stata (.dta) | Female Respondent, Male Respondent |
| 2022-2023 | SAS (.sas7bdat) | Female Respondent, Male Respondent (optional) |

### Data Setup
1. Download all NSFG respondent files from the CDC website
2. Place files in a single directory (e.g., `~/NSFG_Data/`)
3. Update the `data_dir` path in `replication_paper2.R`

---

## Software Requirements

### R Version
R 4.0.0 or higher recommended

### Required Packages
```r
install.packages(c(
  "tidyverse",   # Data manipulation and visualization
  "survey",      # Survey-weighted analyses
  "broom",       # Tidy model outputs
  "haven",       # Read Stata/SAS files
  "quantreg",    # Quantile regression
  "MASS"         # Ordered logistic regression
))
```

---

## File Structure

```
├── README.md                    # This file
├── replication_paper2.R         # Main replication script
└── output/                      # Generated results (created by script)
    ├── paper2_results.rds       # All results as R object
    ├── table1_distribution.csv  # Partner distribution by wave/sex
    ├── table1_did_estimates.csv # DiD estimates by category
    ├── tableS1_sample_robustness.csv
    └── tableS3_composition.csv
```

---

## Running the Replication

### Quick Start
```r
# 1. Open R/RStudio
# 2. Set your data directory in the script
# 3. Run the entire script:
source("replication_paper2.R")
```

### Step-by-Step
1. **Modify data path**: Edit line ~30 of `replication_paper2.R`:
   ```r
   data_dir <- "~/NSFG_Data"  # Change to your data location
   ```

2. **Run script**: The script will:
   - Load and merge all NSFG waves
   - Create analysis samples
   - Run all analyses
   - Save results to the output directory

3. **Review output**: Results are saved as both `.rds` (R object) and `.csv` (tables)

---

## Analyses Replicated

The script replicates all main analyses from the paper:

| Section | Analysis | Output |
|---------|----------|--------|
| Table 1 | Partner distribution by wave and sex | `table1_distribution.csv` |
| Table 1 | DiD estimates by category | `table1_did_estimates.csv` |
| Table A1 | 10+ decomposition (10-14, 15-19, 20+) | Console output |
| Appendix R | Specification curve analysis | Console output |
| Appendix R1 | Ordered logit robustness | Console output |
| Appendix R2 | Quantile regression | Console output |
| Appendix S | Sample restriction robustness | `tableS1_sample_robustness.csv` |
| Table S2 | Upper tail decomposition | Console output |
| Table S3 | Demographic composition | `tableS3_composition.csv` |
| — | Gini coefficient analysis | Console output |
| — | Tail-share tests (Pr≥15, Pr≥20) | Console output |

---

## Key Variables

### Outcome Variables
| Variable | Definition |
|----------|------------|
| `lifprtnr` | Lifetime number of opposite-sex partners |
| `cat_1_2` | Binary: 1-2 lifetime partners |
| `cat_3_5` | Binary: 3-5 lifetime partners |
| `cat_6_9` | Binary: 6-9 lifetime partners |
| `cat_10plus` | Binary: 10+ lifetime partners |

### Sample Restrictions
| Variable | Definition |
|----------|------------|
| `sexually_experienced` | HADSEX == 1 (has had vaginal intercourse) |
| `never_married` | MARSTAT == 6 (never married) |
| Age range | 25-34 years old |
| Waves | 2006-2010 (pre) vs. 2015-2017 (post) |

### Treatment Variables
| Variable | Definition |
|----------|------------|
| `male` | 1 = Male, 0 = Female |
| `post` | 1 = 2015-2017, 0 = 2006-2010 |
| `male:post` | DiD interaction term |

---

## Main Findings Summary

### Primary Result (Table 1)
Among never-married, sexually experienced adults aged 25-34:

| Category | Male Change | Female Change | DiD | p-value |
|----------|-------------|---------------|-----|---------|
| 1-2 partners | +4.4 pp | −3.1 pp | +7.5 pp | .058 |
| **3-5 partners** | **−8.8 pp** | **−0.6 pp** | **−8.2 pp** | **.097** |
| 6-9 partners | +5.7 pp | +5.2 pp | +0.5 pp | .916 |
| 10+ partners | −1.3 pp | −1.5 pp | +0.2 pp | .969 |

### Key Interpretation
- The "moderate middle" (3-5 partners) collapsed by 8.8 pp among men
- This loss bifurcated: +4.4 pp to exclusion (1-2), +4.4 pp to concentration (6+)
- Concentration occurred in the 6-9 range, NOT the extreme upper tail (10+)
- Women's distribution remained stable

---

## Robustness Checks

### Sample Restriction Tests (Appendix S, Table S1)
The 3-5 collapse persists across alternative sample definitions:
- All sexually experienced 25-34: DiD = −5.5 pp (p = .052)
- Never-married main sample: DiD = −8.2 pp (p = .097)
- Never-married including virgins: DiD = −6.7 pp (p = .131)

### Upper Tail Tests (Table S2)
No evidence of extreme concentration:
- 10-14 partners: DiD = −0.9 pp (p = .79)
- 15-19 partners: DiD = +0.8 pp (p = .75)
- 20+ partners: DiD = +0.3 pp (p = .94)
- Pr(≥15): DiD = +1.1 pp (p = .80)
- Pr(≥20): DiD = +0.3 pp (p = .94)

### Gini Coefficient
- Gini DiD ≈ +0.01 (p = .78)
- Confirms Gini is insensitive to left-tail (exclusion) changes

---

## Notes on Reproducibility

### Random Seed
Bootstrap procedures use R's default random seed. For exact replication:
```r
set.seed(42)  # Add at top of script
```

### Survey Weights
All analyses use NSFG-provided survey weights with Taylor-series linearization for variance estimation:
```r
options(survey.lonely.psu = "adjust")
```

### Missing Data
- Observations with missing `lifprtnr`, `weight`, or key covariates are excluded
- The 2022-2023 wave has EDUCAT missing; education controls unavailable for that wave

---

## Citation

If you use this code or data, please cite:

```
Konstantinos, J. (2025). The Concentration Mechanism: Male Partner Distribution 
Bifurcation and the Collapse of the Moderate Middle. [Manuscript in preparation].
```

---

## Contact

For questions about the replication materials:
- GitHub: https://github.com/Joshfkon
- Issues: Please open an issue on this repository

---

## License

This code is provided for academic research purposes. The NSFG data are public-use files available from the CDC subject to their terms of use.
