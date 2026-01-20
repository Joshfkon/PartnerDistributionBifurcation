# =============================================================================
# REPLICATION CODE FOR:
# "The Concentration Mechanism: Male Partner Distribution Bifurcation 
#  and the Collapse of the Moderate Middle"
# =============================================================================
#
# Author: Joshua Konstantinos
# Last Updated: January 2025
#
# This script replicates all analyses in the paper using NSFG public-use data.
#
# DATA REQUIREMENTS:
# - NSFG 2006-2010, 2011-2013, 2013-2015, 2015-2017 (Stata format from CDC)
# - NSFG 2022-2023 (SAS format from CDC)
# Download from: https://www.cdc.gov/nchs/nsfg/nsfg_questionnaires.htm
#
# REQUIRED PACKAGES:
# tidyverse, survey, broom, haven, quantreg
#
# =============================================================================

# -----------------------------------------------------------------------------
# SETUP
# -----------------------------------------------------------------------------

library(tidyverse)
library(survey)
library(broom)
library(haven)
library(quantreg)

# Set your data directory path here
data_dir <- "~/NSFG_Data"  # MODIFY THIS TO YOUR DATA LOCATION

# Output directory for tables/figures
output_dir <- "~/Paper2_Output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Set survey options
options(survey.lonely.psu = "adjust")

# -----------------------------------------------------------------------------
# HELPER FUNCTIONS
# -----------------------------------------------------------------------------

# Safe variable extraction (handles missing variables)
safe_get <- function(df, varname) {
  if (varname %in% names(df)) {
    return(df[[varname]])
  } else {
    return(rep(NA, nrow(df)))
  }
}

# Run DiD model and extract interaction term
run_did <- function(data, outcome_var, weight_var = "weight") {
  if (nrow(data) < 50) return(NULL)
  
  formula <- as.formula(paste(outcome_var, "~ male * post + age_bin"))
  svy <- svydesign(ids = ~1, weights = as.formula(paste0("~", weight_var)), data = data)
  
  model <- tryCatch({
    svyglm(formula, design = svy, family = gaussian())
  }, error = function(e) NULL)
  
  if (is.null(model)) return(NULL)
  
  tidy(model, conf.int = TRUE) %>%
    filter(term == "male:post") %>%
    mutate(
      estimate_pp = estimate * 100,
      conf.low_pp = conf.low * 100,
      conf.high_pp = conf.high * 100
    )
}

# =============================================================================
# SECTION 1: DATA LOADING AND PREPARATION
# =============================================================================

message("\n", strrep("=", 70))
message("LOADING NSFG DATA")
message(strrep("=", 70))

# -----------------------------------------------------------------------------
# Load 2006-2017 waves (Stata format)
# -----------------------------------------------------------------------------

load_stata_wave <- function(fem_path, male_path, wave_name, weight_var) {
  
  if (!file.exists(fem_path) || !file.exists(male_path)) {
    message("  Files not found for ", wave_name)
    return(NULL)
  }
  
  fem <- read_dta(fem_path)
  male <- read_dta(male_path)
  
  names(fem) <- toupper(names(fem))
  names(male) <- toupper(names(male))
  
  bind_rows(
    fem %>%
      mutate(
        age = safe_get(., "AGER"),
        lifprtnr = safe_get(., "LIFPRTNR"),
        partners = safe_get(., "PARTS1YR"),
        hadsex = safe_get(., "HADSEX"),
        weight = safe_get(., weight_var),
        marstat = coalesce(safe_get(., "MARSTAT"), safe_get(., "FMARIT")),
        educat = safe_get(., "EDUCAT"),
        hisprace2 = safe_get(., "HISPRACE2"),
        laborfor = safe_get(., "LABORFOR"),
        sex = "Female",
        wave = wave_name
      ) %>%
      select(age, lifprtnr, partners, hadsex, marstat, educat, 
             hisprace2, laborfor, weight, sex, wave),
    
    male %>%
      mutate(
        age = safe_get(., "AGER"),
        lifprtnr = safe_get(., "LIFPRTNR"),
        partners = safe_get(., "PARTS1YR"),
        hadsex = safe_get(., "HADSEX"),
        weight = safe_get(., weight_var),
        marstat = coalesce(safe_get(., "MARSTAT"), safe_get(., "FMARIT")),
        educat = safe_get(., "EDUCAT"),
        hisprace2 = safe_get(., "HISPRACE2"),
        laborfor = safe_get(., "LABORFOR"),
        sex = "Male",
        wave = wave_name
      ) %>%
      select(age, lifprtnr, partners, hadsex, marstat, educat, 
             hisprace2, laborfor, weight, sex, wave)
  )
}

# Define file paths (adjust these to match your file names)
waves_config <- list(
  list(
    fem = file.path(data_dir, "2006_2010_FemRespData.dta"),
    male = file.path(data_dir, "2006_2010_MaleRespData.dta"),
    wave = "2006-2010",
    weight = "WGTQ1Q16"
  ),
  list(
    fem = file.path(data_dir, "2011_2013_FemRespData.dta"),
    male = file.path(data_dir, "2011_2013_MaleRespData.dta"),
    wave = "2011-2013",
    weight = "WGT2011_2013"
  ),
  list(
    fem = file.path(data_dir, "2013_2015_FemRespData.dta"),
    male = file.path(data_dir, "2013_2015_MaleRespData.dta"),
    wave = "2013-2015",
    weight = "WGT2013_2015"
  ),
  list(
    fem = file.path(data_dir, "2015_2017_FemRespData.dta"),
    male = file.path(data_dir, "2015_2017_MaleRespData.dta"),
    wave = "2015-2017",
    weight = "WGT2015_2017"
  )
)

# Load all Stata waves
all_waves <- map_dfr(waves_config, function(cfg) {
  message("  Loading ", cfg$wave, "...")
  load_stata_wave(cfg$fem, cfg$male, cfg$wave, cfg$weight)
})

message("  Loaded ", nrow(all_waves), " observations from Stata files")

# -----------------------------------------------------------------------------
# Load 2022-2023 wave (SAS format) - optional
# -----------------------------------------------------------------------------

fem_2223_path <- file.path(data_dir, "NSFG-2022-2023-FemRespPUFData.sas7bdat")
male_2223_path <- file.path(data_dir, "NSFG-2022-2023-MaleRespPUFData.sas7bdat")

if (file.exists(fem_2223_path) && file.exists(male_2223_path)) {
  message("  Loading 2022-2023 from SAS files...")
  
  fem_2223 <- read_sas(fem_2223_path)
  male_2223 <- read_sas(male_2223_path)
  
  names(fem_2223) <- toupper(names(fem_2223))
  names(male_2223) <- toupper(names(male_2223))
  
  data_2223 <- bind_rows(
    fem_2223 %>%
      mutate(
        age = safe_get(., "AGER"),
        lifprtnr = safe_get(., "LIFPRTNR"),
        partners = safe_get(., "PARTS1YR"),
        hadsex = safe_get(., "HADSEX"),
        weight = safe_get(., "WGT2022_2023"),
        marstat = coalesce(safe_get(., "MARSTAT"), safe_get(., "FMARIT")),
        educat = safe_get(., "EDUCAT"),
        hisprace2 = coalesce(safe_get(., "HISPRACE2"), safe_get(., "HISPRACE")),
        laborfor = safe_get(., "LABORFOR"),
        sex = "Female",
        wave = "2022-2023"
      ) %>%
      select(age, lifprtnr, partners, hadsex, marstat, educat, 
             hisprace2, laborfor, weight, sex, wave),
    
    male_2223 %>%
      mutate(
        age = safe_get(., "AGER"),
        lifprtnr = safe_get(., "LIFPRTNR"),
        partners = safe_get(., "PARTS1YR"),
        hadsex = safe_get(., "HADSEX"),
        weight = safe_get(., "WGT2022_2023"),
        marstat = coalesce(safe_get(., "MARSTAT"), safe_get(., "FMARIT")),
        educat = safe_get(., "EDUCAT"),
        hisprace2 = coalesce(safe_get(., "HISPRACE2"), safe_get(., "HISPRACE")),
        laborfor = safe_get(., "LABORFOR"),
        sex = "Male",
        wave = "2022-2023"
      ) %>%
      select(age, lifprtnr, partners, hadsex, marstat, educat, 
             hisprace2, laborfor, weight, sex, wave)
  )
  
  all_data <- bind_rows(all_waves, data_2223)
  message("  Added 2022-2023: ", nrow(data_2223), " observations")
} else {
  all_data <- all_waves
  message("  2022-2023 files not found - continuing with 2006-2017 only")
}

message("  Total observations: ", nrow(all_data))

# -----------------------------------------------------------------------------
# Create derived variables
# -----------------------------------------------------------------------------

message("\nCreating derived variables...")

all_data <- all_data %>%
  mutate(
    # Binary indicators
    male = as.numeric(sex == "Male"),
    
    # Sexually experienced (HADSEX: 1 = yes, 2 = no/virgin)
    sexually_experienced = as.numeric(hadsex == 1),
    
    # Never married (MARSTAT: 6 = never married in most waves)
    never_married = as.numeric(marstat %in% c(5, 6)),
    
    # Period indicators
    post = as.numeric(wave %in% c("2015-2017", "2022-2023")),
    
    # Age bins
    age_bin = case_when(
      age %in% 25:29 ~ "25-29",
      age %in% 30:34 ~ "30-34",
      TRUE ~ NA_character_
    ),
    
    # Partner count bins (main analysis)
    partner_bin = case_when(
      is.na(lifprtnr) ~ NA_character_,
      lifprtnr == 0 ~ "0",
      lifprtnr %in% 1:2 ~ "1-2",
      lifprtnr %in% 3:5 ~ "3-5",
      lifprtnr %in% 6:9 ~ "6-9",
      lifprtnr >= 10 ~ "10+",
      TRUE ~ NA_character_
    ),
    
    # Binary indicators for each category
    cat_0 = as.numeric(!is.na(lifprtnr) & lifprtnr == 0),
    cat_1_2 = as.numeric(!is.na(lifprtnr) & lifprtnr %in% 1:2),
    cat_3_5 = as.numeric(!is.na(lifprtnr) & lifprtnr %in% 3:5),
    cat_6_9 = as.numeric(!is.na(lifprtnr) & lifprtnr %in% 6:9),
    cat_10plus = as.numeric(!is.na(lifprtnr) & lifprtnr >= 10),
    
    # Detailed upper tail
    cat_10_14 = as.numeric(!is.na(lifprtnr) & lifprtnr %in% 10:14),
    cat_15_19 = as.numeric(!is.na(lifprtnr) & lifprtnr %in% 15:19),
    cat_20plus = as.numeric(!is.na(lifprtnr) & lifprtnr >= 20),
    cat_15plus = as.numeric(!is.na(lifprtnr) & lifprtnr >= 15),
    
    # Demographics
    # EDUCAT is years of education (9-19): 12=HS, 16=BA
    college_ba = as.numeric(!is.na(educat) & educat >= 16),
    some_college = as.numeric(!is.na(educat) & educat >= 13),
    hs_or_more = as.numeric(!is.na(educat) & educat >= 12),
    less_than_hs = as.numeric(!is.na(educat) & educat < 12),
    white = as.numeric(!is.na(hisprace2) & hisprace2 == 3),
    employed = as.numeric(!is.na(laborfor) & laborfor == 1)
  )

# =============================================================================
# SECTION 2: CREATE ANALYSIS SAMPLES
# =============================================================================

message("\n", strrep("=", 70))
message("CREATING ANALYSIS SAMPLES")
message(strrep("=", 70))

# Primary sample: Never-married, sexually experienced, ages 25-34
sample_main <- all_data %>%
  filter(
    age >= 25 & age <= 34,
    sexually_experienced == 1,
    never_married == 1,
    wave %in% c("2006-2010", "2015-2017"),
    !is.na(lifprtnr),
    !is.na(weight),
    weight > 0
  )

message("Primary sample (never-married, sexually experienced, 25-34):")
message("  N = ", nrow(sample_main))
message("  By wave and sex:")
print(table(sample_main$wave, sample_main$sex))

# Broader sample: All sexually experienced 25-34
sample_all_sexexp <- all_data %>%
  filter(
    age >= 25 & age <= 34,
    sexually_experienced == 1,
    wave %in% c("2006-2010", "2015-2017"),
    !is.na(lifprtnr),
    !is.na(weight),
    weight > 0
  )

message("\nBroader sample (all sexually experienced, 25-34):")
message("  N = ", nrow(sample_all_sexexp))

# Survey design objects
svy_main <- svydesign(ids = ~1, weights = ~weight, data = sample_main)

# =============================================================================
# SECTION 3: MAIN RESULTS - PARTNER DISTRIBUTION DiD (TABLE 1)
# =============================================================================

message("\n", strrep("=", 70))
message("MAIN RESULTS: PARTNER DISTRIBUTION DiD (TABLE 1)")
message(strrep("=", 70))

# Descriptive shares by wave and sex
distribution_table <- sample_main %>%
  group_by(wave, sex) %>%
  summarise(
    n = n(),
    share_1_2 = weighted.mean(cat_1_2, weight, na.rm = TRUE) * 100,
    share_3_5 = weighted.mean(cat_3_5, weight, na.rm = TRUE) * 100,
    share_6_9 = weighted.mean(cat_6_9, weight, na.rm = TRUE) * 100,
    share_10plus = weighted.mean(cat_10plus, weight, na.rm = TRUE) * 100,
    .groups = "drop"
  )

message("\nPartner Distribution by Wave and Sex (%):")
print(distribution_table)

# DiD estimates for each category
categories <- c("cat_1_2", "cat_3_5", "cat_6_9", "cat_10plus")
did_results <- list()

for (cat in categories) {
  formula <- as.formula(paste(cat, "~ male * post + age_bin"))
  model <- svyglm(formula, design = svy_main, family = gaussian())
  
  did_results[[cat]] <- tidy(model, conf.int = TRUE) %>%
    filter(term == "male:post") %>%
    mutate(
      category = cat,
      estimate_pp = estimate * 100,
      se_pp = std.error * 100,
      conf.low_pp = conf.low * 100,
      conf.high_pp = conf.high * 100
    )
}

did_table <- bind_rows(did_results)

message("\nDiD Estimates by Partner Category:")
print(did_table %>% select(category, estimate_pp, se_pp, p.value, conf.low_pp, conf.high_pp))

# =============================================================================
# SECTION 4: DETAILED 10+ DECOMPOSITION (TABLE A1 / APPENDIX)
# =============================================================================

message("\n", strrep("=", 70))
message("10+ DECOMPOSITION")
message(strrep("=", 70))

# Descriptive shares
shares_10plus <- sample_main %>%
  group_by(wave, sex) %>%
  summarise(
    share_6_9 = weighted.mean(cat_6_9, weight, na.rm = TRUE) * 100,
    share_10_14 = weighted.mean(cat_10_14, weight, na.rm = TRUE) * 100,
    share_15_19 = weighted.mean(cat_15_19, weight, na.rm = TRUE) * 100,
    share_20plus = weighted.mean(cat_20plus, weight, na.rm = TRUE) * 100,
    .groups = "drop"
  )

message("\n10+ Subcategory Shares (%):")
print(shares_10plus)

# DiD for subcategories
detailed_cats <- c("cat_10_14", "cat_15_19", "cat_20plus")
detailed_results <- list()

for (cat in detailed_cats) {
  formula <- as.formula(paste(cat, "~ male * post + age_bin"))
  model <- svyglm(formula, design = svy_main, family = gaussian())
  
  detailed_results[[cat]] <- tidy(model, conf.int = TRUE) %>%
    filter(term == "male:post") %>%
    mutate(category = cat, estimate_pp = estimate * 100)
}

message("\nDiD for 10+ Subcategories:")
print(bind_rows(detailed_results) %>% select(category, estimate_pp, p.value))

# =============================================================================
# SECTION 5: TAIL-SHARE TESTS
# =============================================================================

message("\n", strrep("=", 70))
message("TAIL-SHARE TESTS")
message(strrep("=", 70))

# DiD for Pr(>=15) and Pr(>=20)
tail_cats <- c("cat_15plus", "cat_20plus")
tail_results <- list()

for (cat in tail_cats) {
  formula <- as.formula(paste(cat, "~ male * post + age_bin"))
  model <- svyglm(formula, design = svy_main, family = gaussian())
  
  tail_results[[cat]] <- tidy(model, conf.int = TRUE) %>%
    filter(term == "male:post") %>%
    mutate(category = cat, estimate_pp = estimate * 100)
}

message("\nDiD for Tail Shares:")
print(bind_rows(tail_results) %>% select(category, estimate_pp, p.value))

# =============================================================================
# SECTION 6: SAMPLE RESTRICTION ROBUSTNESS (APPENDIX S)
# =============================================================================

message("\n", strrep("=", 70))
message("SAMPLE RESTRICTION ROBUSTNESS (APPENDIX S)")
message(strrep("=", 70))

run_did_by_category_sample <- function(data, sample_label) {
  if (nrow(data) < 50) return(NULL)
  
  svy <- svydesign(ids = ~1, weights = ~weight, data = data)
  results <- list()
  
  for (cat in c("cat_1_2", "cat_3_5", "cat_6_9", "cat_10plus")) {
    formula <- as.formula(paste(cat, "~ male * post + age_bin"))
    model <- tryCatch({
      svyglm(formula, design = svy, family = gaussian())
    }, error = function(e) NULL)
    
    if (!is.null(model)) {
      results[[cat]] <- tidy(model, conf.int = TRUE) %>%
        filter(term == "male:post") %>%
        mutate(category = cat, sample = sample_label, estimate_pp = estimate * 100)
    }
  }
  bind_rows(results)
}

# 1. All sexually experienced 25-34
results_all <- run_did_by_category_sample(sample_all_sexexp, "All sexually experienced 25-34")

# 2. Never-married (main sample)
results_nm <- run_did_by_category_sample(sample_main, "Never-married (main)")

# 3. Never-married including virgins
sample_nm_virgins <- all_data %>%
  filter(
    age >= 25 & age <= 34,
    never_married == 1,
    wave %in% c("2006-2010", "2015-2017"),
    !is.na(lifprtnr), !is.na(weight), weight > 0
  )
results_nm_v <- run_did_by_category_sample(sample_nm_virgins, "Never-married (incl. virgins)")

sample_restriction_results <- bind_rows(results_all, results_nm, results_nm_v)

message("\nSample Restriction Robustness:")
print(sample_restriction_results %>% 
        select(sample, category, estimate_pp, p.value) %>%
        pivot_wider(names_from = category, values_from = c(estimate_pp, p.value)))

# =============================================================================
# SECTION 7: DEMOGRAPHIC COMPOSITION (TABLE S3)
# =============================================================================

message("\n", strrep("=", 70))
message("DEMOGRAPHIC COMPOSITION (TABLE S3)")
message(strrep("=", 70))

composition_table <- sample_main %>%
  group_by(wave, sex) %>%
  summarise(
    n = n(),
    mean_age = weighted.mean(age, weight, na.rm = TRUE),
    pct_college_ba = weighted.mean(college_ba, weight, na.rm = TRUE) * 100,
    pct_some_college = weighted.mean(some_college, weight, na.rm = TRUE) * 100,
    pct_hs_or_more = weighted.mean(hs_or_more, weight, na.rm = TRUE) * 100,
    pct_less_than_hs = weighted.mean(less_than_hs, weight, na.rm = TRUE) * 100,
    pct_white = weighted.mean(white, weight, na.rm = TRUE) * 100,
    pct_employed = weighted.mean(employed, weight, na.rm = TRUE) * 100,
    .groups = "drop"
  )

message("\nDemographic Composition by Wave and Sex:")
print(composition_table)

# Calculate composition DiD
comp_wide <- composition_table %>%
  pivot_wider(
    id_cols = sex,
    names_from = wave,
    values_from = c(pct_college_ba, pct_some_college, pct_hs_or_more, 
                    pct_less_than_hs, pct_white, pct_employed)
  )

message("\nComposition change summary calculated.")

# =============================================================================
# SECTION 8: GINI COEFFICIENT ANALYSIS
# =============================================================================

message("\n", strrep("=", 70))
message("GINI COEFFICIENT ANALYSIS")
message(strrep("=", 70))

# Function to calculate weighted Gini
weighted_gini <- function(x, w) {
  # Remove NAs
  valid <- !is.na(x) & !is.na(w) & w > 0
  x <- x[valid]
  w <- w[valid]
  
  if (length(x) < 2) return(NA)
  
  # Sort by x
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  
  # Cumulative weight and weighted sum
  cum_w <- cumsum(w) / sum(w)
  cum_wx <- cumsum(w * x) / sum(w * x)
  
  # Gini = 1 - 2 * area under Lorenz curve
  n <- length(x)
  gini <- 1 - sum((cum_w[-1] - cum_w[-n]) * (cum_wx[-1] + cum_wx[-n]))
  
  return(gini)
}

gini_results <- sample_main %>%
  filter(lifprtnr > 0) %>%  # Exclude zeros for Gini
  group_by(wave, sex) %>%
  summarise(
    gini = weighted_gini(lifprtnr, weight),
    .groups = "drop"
  )

message("\nGini Coefficients by Wave and Sex:")
print(gini_results)

# Gini DiD
gini_wide <- gini_results %>%
  pivot_wider(names_from = c(wave, sex), values_from = gini)

if (all(c("2006-2010_Male", "2006-2010_Female", "2015-2017_Male", "2015-2017_Female") %in% names(gini_wide))) {
  gini_did <- (gini_wide$`2015-2017_Male` - gini_wide$`2015-2017_Female`) - 
              (gini_wide$`2006-2010_Male` - gini_wide$`2006-2010_Female`)
  message("\nGini DiD (Male change - Female change): ", round(gini_did, 4))
}

# Bootstrap CI for Gini DiD
message("\nBootstrapping Gini DiD confidence interval (1000 reps)...")

bootstrap_gini_did <- function(data, n_boot = 1000) {
  did_boot <- numeric(n_boot)
  
  for (i in 1:n_boot) {
    # Resample within wave-sex strata
    boot_sample <- data %>%
      group_by(wave, sex) %>%
      slice_sample(prop = 1, replace = TRUE) %>%
      ungroup()
    
    gini_boot <- boot_sample %>%
      filter(lifprtnr > 0) %>%
      group_by(wave, sex) %>%
      summarise(gini = weighted_gini(lifprtnr, weight), .groups = "drop") %>%
      pivot_wider(names_from = c(wave, sex), values_from = gini)
    
    if (all(c("2006-2010_Male", "2006-2010_Female", "2015-2017_Male", "2015-2017_Female") %in% names(gini_boot))) {
      did_boot[i] <- (gini_boot$`2015-2017_Male` - gini_boot$`2015-2017_Female`) - 
                     (gini_boot$`2006-2010_Male` - gini_boot$`2006-2010_Female`)
    } else {
      did_boot[i] <- NA
    }
  }
  
  list(
    mean = mean(did_boot, na.rm = TRUE),
    se = sd(did_boot, na.rm = TRUE),
    ci_low = quantile(did_boot, 0.025, na.rm = TRUE),
    ci_high = quantile(did_boot, 0.975, na.rm = TRUE),
    p_value = 2 * min(mean(did_boot >= 0, na.rm = TRUE), mean(did_boot <= 0, na.rm = TRUE))
  )
}

gini_boot <- bootstrap_gini_did(sample_main, 1000)
message("  Gini DiD: ", round(gini_boot$mean, 4), 
        " (95% CI: ", round(gini_boot$ci_low, 4), " to ", round(gini_boot$ci_high, 4), ")",
        ", p = ", round(gini_boot$p_value, 3))

# =============================================================================
# SECTION 9: QUANTILE REGRESSION (APPENDIX R2)
# =============================================================================

message("\n", strrep("=", 70))
message("QUANTILE REGRESSION (APPENDIX R2)")
message(strrep("=", 70))

# Quantile regression for 25-34 never-married
quantiles <- c(0.10, 0.25, 0.50, 0.75, 0.90)

qr_results <- map_dfr(quantiles, function(q) {
  model <- rq(lifprtnr ~ male * post + age_bin, 
              tau = q, 
              data = sample_main,
              weights = weight)
  
  # Use bootstrap for SEs
  boot_se <- tryCatch({
    summary(model, se = "boot", R = 500)$coefficients
  }, error = function(e) {
    summary(model)$coefficients
  })
  
  if ("male:post" %in% rownames(boot_se)) {
    tibble(
      quantile = q,
      estimate = boot_se["male:post", "Value"],
      se = boot_se["male:post", "Std. Error"],
      p.value = 2 * (1 - pnorm(abs(boot_se["male:post", "Value"] / boot_se["male:post", "Std. Error"])))
    )
  } else {
    tibble(quantile = q, estimate = NA, se = NA, p.value = NA)
  }
})

message("\nQuantile Regression Results (Male × Post coefficient):")
print(qr_results)

# =============================================================================
# SECTION 10: SPECIFICATION CURVE ANALYSIS (APPENDIX R)
# =============================================================================

message("\n", strrep("=", 70))
message("SPECIFICATION CURVE ANALYSIS")
message(strrep("=", 70))

# Define specification options
spec_options <- expand_grid(
  outcome = c("cat_3_5"),  # Focus on main finding
  age_control = c("none", "continuous", "bins"),
  sample = c("main", "all_sexexp"),
  weighted = c(TRUE, FALSE)
)

run_specification <- function(outcome, age_control, sample_type, weighted) {
  
  if (sample_type == "main") {
    data <- sample_main
  } else {
    data <- sample_all_sexexp
  }
  
  # Build formula
  if (age_control == "none") {
    formula <- as.formula(paste(outcome, "~ male * post"))
  } else if (age_control == "continuous") {
    formula <- as.formula(paste(outcome, "~ male * post + age"))
  } else {
    formula <- as.formula(paste(outcome, "~ male * post + age_bin"))
  }
  
  if (weighted) {
    svy <- svydesign(ids = ~1, weights = ~weight, data = data)
    model <- tryCatch({
      svyglm(formula, design = svy, family = gaussian())
    }, error = function(e) NULL)
  } else {
    model <- tryCatch({
      lm(formula, data = data)
    }, error = function(e) NULL)
  }
  
  if (is.null(model)) return(NULL)
  
  tidy(model) %>%
    filter(term == "male:post") %>%
    mutate(
      outcome = outcome,
      age_control = age_control,
      sample = sample_type,
      weighted = weighted,
      estimate_pp = estimate * 100
    )
}

spec_results <- pmap_dfr(spec_options, run_specification)

message("\nSpecification Curve Results:")
message("  N specifications: ", nrow(spec_results))
message("  All positive: ", all(spec_results$estimate_pp < 0))  # Should be negative for 3-5
message("  Range: ", round(min(spec_results$estimate_pp), 1), " to ", round(max(spec_results$estimate_pp), 1), " pp")
message("  Significant (p<.05): ", sum(spec_results$p.value < 0.05), "/", nrow(spec_results))

print(spec_results %>% select(sample, weighted, age_control, estimate_pp, p.value))

# =============================================================================
# SECTION 11: ORDERED LOGIT ROBUSTNESS (APPENDIX R1)
# =============================================================================

message("\n", strrep("=", 70))
message("ORDERED LOGIT ROBUSTNESS")
message(strrep("=", 70))

library(MASS)

# Create ordered factor
sample_main <- sample_main %>%
  mutate(
    partner_cat_ordered = factor(
      case_when(
        lifprtnr %in% 1:2 ~ "1-2",
        lifprtnr %in% 3:5 ~ "3-5",
        lifprtnr >= 6 ~ "6+"
      ),
      levels = c("1-2", "3-5", "6+"),
      ordered = TRUE
    )
  )

ologit <- polr(partner_cat_ordered ~ male * post + age_bin, 
               data = sample_main %>% filter(!is.na(partner_cat_ordered)),
               weights = weight,
               Hess = TRUE)

message("\nOrdered Logit Results:")
print(summary(ologit))

# =============================================================================
# SECTION 12: SAVE RESULTS
# =============================================================================

message("\n", strrep("=", 70))
message("SAVING RESULTS")
message(strrep("=", 70))

# Create results list
results <- list(
  distribution_table = distribution_table,
  did_table = did_table,
  shares_10plus = shares_10plus,
  sample_restriction_results = sample_restriction_results,
  composition_table = composition_table,
  gini_results = gini_results,
  gini_bootstrap = gini_boot,
  quantile_results = qr_results,
  specification_curve = spec_results
)

# Save as RDS
saveRDS(results, file.path(output_dir, "paper2_results.rds"))

# Save main tables as CSV
write_csv(distribution_table, file.path(output_dir, "table1_distribution.csv"))
write_csv(did_table, file.path(output_dir, "table1_did_estimates.csv"))
write_csv(composition_table, file.path(output_dir, "tableS3_composition.csv"))
write_csv(sample_restriction_results, file.path(output_dir, "tableS1_sample_robustness.csv"))

message("\nResults saved to: ", output_dir)
message("\nReplication complete!")

# =============================================================================
# SESSION INFO
# =============================================================================

message("\n", strrep("=", 70))
message("SESSION INFO")
message(strrep("=", 70))
print(sessionInfo())
