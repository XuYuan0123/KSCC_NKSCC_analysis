
###############################################################################
# 01_SEER_data_preparation.R
###############################################################################

required_packages <- c("dplyr", "stringr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}


input_file <- file.path("data", "SEER_export.csv")
if (!file.exists(input_file)) {
  stop(
    "SEER input file not found: ", input_file,
    "\nPlace the authorized SEER case-listing export at data/SEER_export.csv."
  )
}

# check.names = TRUE reproduces the syntactic column names used in the original
# analysis script after read.csv().
seer_raw <- read.csv(
  input_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = TRUE
)

required_columns <- c(
  "First.malignant.primary.indicator",
  "Diagnostic.Confirmation",
  "Survival.months.flag",
  "Survival.months",
  "Vital.status.recode..study.cutoff.used.",
  "ICD.O.3.Hist.behav",
  "Race.recode..White..Black..Other.",
  "Grade.Recode..thru.2017.",
  "Grade.Pathological..2018..",
  "Derived.EOD.2018.Stage.Group.Recode..2018..",
  "Derived.AJCC.Stage.Group..7th.ed..2010.2015.",
  "Derived.AJCC.Stage.Group..6th.ed..2004.2015.",
  "Derived.EOD.2018.T.Recode..2018..",
  "Derived.AJCC.T..7th.ed..2010.2015.",
  "Derived.AJCC.T..6th.ed..2004.2015.",
  "Derived.EOD.2018.N.Recode..2018..",
  "Derived.AJCC.N..7th.ed..2010.2015.",
  "Derived.AJCC.N..6th.ed..2004.2015.",
  "Derived.EOD.2018.M.Recode..2018..",
  "Derived.AJCC.M..7th.ed..2010.2015.",
  "Derived.AJCC.M..6th.ed..2004.2015.",
  "RX.Summ..Surg.Prim.Site..1998..",
  "Chemotherapy.recode..yes..no.unk.",
  "Radiation.recode",
  "Age.recode.with.single.ages.and.90.",
  "Marital.status.at.diagnosis",
  "Sex"
)

missing_columns <- setdiff(required_columns, names(seer_raw))
if (length(missing_columns) > 0) {
  stop(
    "The SEER export is missing required columns:\n",
    paste0(" - ", missing_columns, collapse = "\n"),
    "\n\nThe variable labels may differ in your SEER*Stat release/export."
  )
}

# -----------------------------------------------------------------------------
# 1. Analysis-level eligibility filters
# -----------------------------------------------------------------------------

dat <- seer_raw |>
  dplyr::filter(
    First.malignant.primary.indicator == "Yes",
    Diagnostic.Confirmation == "Positive histology",
    Survival.months.flag ==
      "Complete dates are available and there are more than 0 days of survival"
  ) |>
  dplyr::filter(
    as.character(Survival.months) != "0000",
    as.character(Survival.months) != "Unknown"
  ) |>
  dplyr::mutate(
    Survival_Months = suppressWarnings(
      as.numeric(as.character(Survival.months))
    ),
    Status_OS = ifelse(
      Vital.status.recode..study.cutoff.used. == "Dead", 1L, 0L
    )
  ) |>
  dplyr::filter(
    !is.na(Survival_Months),
    Survival_Months > 0
  )

# -----------------------------------------------------------------------------
# 2. Histological subtype
#    KSCC  = ICD-O-3 8071/3
#    NKSCC = ICD-O-3 8072/3 or 8073/3
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Subtype = dplyr::case_when(
      grepl("8071", ICD.O.3.Hist.behav) ~ "Keratinizing",
      grepl("8072|8073", ICD.O.3.Hist.behav) ~ "Non-keratinizing",
      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(Subtype))

# -----------------------------------------------------------------------------
# 3. Race
#    This reproduces the grouping used in the original analysis:
#    White, Black, and all remaining values grouped as Other.
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Race_Group = dplyr::case_when(
      Race.recode..White..Black..Other. == "White" ~ "White",
      Race.recode..White..Black..Other. == "Black" ~ "Black",
      TRUE ~ "Other"
    )
  )

# -----------------------------------------------------------------------------
# 4. Histological grade
#    Prefer the 2018+ pathological-grade variable; otherwise use the
#    pre-2018 grade recode.
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Grade_Final = dplyr::case_when(
      Grade.Pathological..2018.. == "1" ~ "G1",
      Grade.Pathological..2018.. == "2" ~ "G2",
      Grade.Pathological..2018.. == "3" ~ "G3",
      Grade.Pathological..2018.. == "4" ~ "G4",
      Grade.Recode..thru.2017. == "Well differentiated; Grade I" ~ "G1",
      Grade.Recode..thru.2017. == "Moderately differentiated; Grade II" ~ "G2",
      Grade.Recode..thru.2017. == "Poorly differentiated; Grade III" ~ "G3",
      Grade.Recode..thru.2017. ==
        "Undifferentiated; anaplastic; Grade IV" ~ "G4",
      TRUE ~ "Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 5. Overall TNM stage
#    Priority: EOD 2018 stage -> AJCC 7th -> AJCC 6th.
#    Summary Stage is not used to back-fill overall TNM stage.
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Stage_Final = dplyr::case_when(
      grepl("^1", Derived.EOD.2018.Stage.Group.Recode..2018..) ~ "I",
      grepl("^2", Derived.EOD.2018.Stage.Group.Recode..2018..) ~ "II",
      grepl("^3", Derived.EOD.2018.Stage.Group.Recode..2018..) ~ "III",
      grepl("^4", Derived.EOD.2018.Stage.Group.Recode..2018..) ~ "IV",

      grepl("^IA|^IB", Derived.AJCC.Stage.Group..7th.ed..2010.2015.) ~ "I",
      grepl("^IIA|^IIB|^II$",
            Derived.AJCC.Stage.Group..7th.ed..2010.2015.) ~ "II",
      grepl("^IIIA|^IIIB|^IIIC|^III$",
            Derived.AJCC.Stage.Group..7th.ed..2010.2015.) ~ "III",
      grepl("^IV", Derived.AJCC.Stage.Group..7th.ed..2010.2015.) ~ "IV",

      grepl("^IA|^IB", Derived.AJCC.Stage.Group..6th.ed..2004.2015.) ~ "I",
      grepl("^IIA|^IIB",
            Derived.AJCC.Stage.Group..6th.ed..2004.2015.) ~ "II",
      grepl("^IIIA|^IIIB",
            Derived.AJCC.Stage.Group..6th.ed..2004.2015.) ~ "III",
      grepl("^IV", Derived.AJCC.Stage.Group..6th.ed..2004.2015.) ~ "IV",

      TRUE ~ "Unknown"
    )
  )

# Staging source corresponding to the selected overall-stage variable.
# Priority is consistent with Stage_Final: EOD 2018 -> AJCC 7th -> AJCC 6th.
# This variable is used only in the prespecified sensitivity analyses.
dat <- dat |>
  dplyr::mutate(
    Stage_Source = dplyr::case_when(
      grepl("^[1-4]", Derived.EOD.2018.Stage.Group.Recode..2018..) ~ "EOD 2018",

      grepl(
        "^IA|^IB|^IIA|^IIB|^II$|^IIIA|^IIIB|^IIIC|^III$|^IV",
        Derived.AJCC.Stage.Group..7th.ed..2010.2015.
      ) ~ "AJCC 7th",

      grepl(
        "^IA|^IB|^IIA|^IIB|^IIIA|^IIIB|^IV",
        Derived.AJCC.Stage.Group..6th.ed..2004.2015.
      ) ~ "AJCC 6th",

      TRUE ~ NA_character_
    )
  )

# -----------------------------------------------------------------------------
# 6. T stage
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    T_Final = dplyr::case_when(
      grepl("^T1", Derived.EOD.2018.T.Recode..2018..) ~ "T1",
      grepl("^T2", Derived.EOD.2018.T.Recode..2018..) ~ "T2",
      grepl("^T3", Derived.EOD.2018.T.Recode..2018..) ~ "T3",
      grepl("^T4", Derived.EOD.2018.T.Recode..2018..) ~ "T4",

      grepl("^T1", Derived.AJCC.T..7th.ed..2010.2015.) ~ "T1",
      grepl("^T2", Derived.AJCC.T..7th.ed..2010.2015.) ~ "T2",
      grepl("^T3", Derived.AJCC.T..7th.ed..2010.2015.) ~ "T3",
      grepl("^T4", Derived.AJCC.T..7th.ed..2010.2015.) ~ "T4",

      grepl("^T1", Derived.AJCC.T..6th.ed..2004.2015.) ~ "T1",
      grepl("^T2", Derived.AJCC.T..6th.ed..2004.2015.) ~ "T2",
      grepl("^T3", Derived.AJCC.T..6th.ed..2004.2015.) ~ "T3",
      grepl("^T4", Derived.AJCC.T..6th.ed..2004.2015.) ~ "T4",

      TRUE ~ "Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 7. N stage
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    N_Final = dplyr::case_when(
      Derived.EOD.2018.N.Recode..2018.. %in%
        c("N0", "N1", "N2", "N3") ~
        as.character(Derived.EOD.2018.N.Recode..2018..),

      Derived.AJCC.N..7th.ed..2010.2015. %in%
        c("N0", "N1", "N2", "N3") ~
        as.character(Derived.AJCC.N..7th.ed..2010.2015.),

      Derived.AJCC.N..6th.ed..2004.2015. %in%
        c("N0", "N1", "N2", "N3") ~
        as.character(Derived.AJCC.N..6th.ed..2004.2015.),

      TRUE ~ "Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 8. M stage
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    M_Final = dplyr::case_when(
      Derived.EOD.2018.M.Recode..2018.. == "M0" ~ "M0",
      grepl("^M1", Derived.EOD.2018.M.Recode..2018..) ~ "M1",

      Derived.AJCC.M..7th.ed..2010.2015. == "M0" ~ "M0",
      grepl("^M1", Derived.AJCC.M..7th.ed..2010.2015.) ~ "M1",

      Derived.AJCC.M..6th.ed..2004.2015. == "M0" ~ "M0",
      Derived.AJCC.M..6th.ed..2004.2015. == "M1" ~ "M1",

      TRUE ~ "Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 9. Treatment variables
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Surgery = dplyr::case_when(
      RX.Summ..Surg.Prim.Site..1998.. == "0" ~ "No/Unknown",
      RX.Summ..Surg.Prim.Site..1998.. %in% c("Blank(s)", "99") ~
        "No/Unknown",
      TRUE ~ "Yes"
    ),

    Chemo = dplyr::case_when(
      Chemotherapy.recode..yes..no.unk. == "Yes" ~ "Yes",
      TRUE ~ "No/Unknown"
    ),

    Radiation = dplyr::case_when(
      Radiation.recode %in% c(
        "Beam radiation",
        "Combination of beam with implants or isotopes",
        "Radioactive implants (includes brachytherapy) (1988+)",
        "Radiation, NOS  method or source not specified"
      ) ~ "Yes",
      Radiation.recode == "Refused (1988+)" ~ "No/Unknown",
      TRUE ~ "No/Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 10. Age and marital status
# -----------------------------------------------------------------------------

dat <- dat |>
  dplyr::mutate(
    Age_Numeric = suppressWarnings(
      as.numeric(
        stringr::str_extract(
          Age.recode.with.single.ages.and.90.,
          "\\d+"
        )
      )
    ),
    Age_Group_65 = ifelse(Age_Numeric < 65, "<65", ">=65"),

    Marital_Status = dplyr::case_when(
      Marital.status.at.diagnosis ==
        "Married (including common law)" ~ "Married",
      TRUE ~ "No/Unknown"
    )
  )

# -----------------------------------------------------------------------------
# 11. Complete-key-variable analysis cohort
# -----------------------------------------------------------------------------

data_strict <- dat |>
  dplyr::filter(
    T_Final != "Unknown",
    N_Final != "Unknown",
    M_Final != "Unknown",
    Grade_Final != "Unknown",
    Stage_Final != "Unknown"
  )

# -----------------------------------------------------------------------------
# 12. Explicit factor coding/reference levels
#
# Cox-reference categories match Supplementary Table S1:
# KSCC, age <65, female, Black race, married, grade I, stage I,
# T1, N0, M0, no/unknown treatment.
# -----------------------------------------------------------------------------

data_strict <- data_strict |>
  dplyr::mutate(
    Subtype = factor(
      Subtype,
      levels = c("Keratinizing", "Non-keratinizing")
    ),
    Age_Group_65 = factor(
      Age_Group_65,
      levels = c("<65", ">=65")
    ),
    Sex = factor(
      Sex,
      levels = c("Female", "Male")
    ),
    Race_Group = factor(
      Race_Group,
      levels = c("Black", "White", "Other")
    ),
    Marital_Status = factor(
      Marital_Status,
      levels = c("Married", "No/Unknown")
    ),
    Grade_Final = factor(
      Grade_Final,
      levels = c("G1", "G2", "G3", "G4")
    ),
    Stage_Final = factor(
      Stage_Final,
      levels = c("I", "II", "III", "IV")
    ),
    Stage_Source = factor(
      Stage_Source,
      levels = c("AJCC 6th", "AJCC 7th", "EOD 2018")
    ),
    T_Final = factor(
      T_Final,
      levels = c("T1", "T2", "T3", "T4")
    ),
    N_Final = factor(
      N_Final,
      levels = c("N0", "N1", "N2", "N3")
    ),
    M_Final = factor(
      M_Final,
      levels = c("M0", "M1")
    ),
    Chemo = factor(
      Chemo,
      levels = c("No/Unknown", "Yes")
    ),
    Radiation = factor(
      Radiation,
      levels = c("No/Unknown", "Yes")
    ),
    Surgery = factor(
      Surgery,
      levels = c("No/Unknown", "Yes")
    ),
    Group_ID = ifelse(Subtype == "Keratinizing", 1L, 0L)
  )

# -----------------------------------------------------------------------------
# 13. Manuscript-level verification
# -----------------------------------------------------------------------------

cat("\n===== CLEAN SEER COHORT =====\n")
cat("Total N =", nrow(data_strict), "\n")
print(table(data_strict$Subtype, useNA = "ifany"))
cat("Deaths =", sum(data_strict$Status_OS == 1, na.rm = TRUE), "\n")
cat("Censored =", sum(data_strict$Status_OS == 0, na.rm = TRUE), "\n")

expected_n <- 6397L
expected_kscc <- 3921L
expected_nkscc <- 2476L
expected_deaths <- 3925L

observed_counts <- table(data_strict$Subtype)

if (nrow(data_strict) != expected_n ||
    unname(observed_counts["Keratinizing"]) != expected_kscc ||
    unname(observed_counts["Non-keratinizing"]) != expected_nkscc ||
    sum(data_strict$Status_OS == 1, na.rm = TRUE) != expected_deaths) {
  warning(
    "The cleaned cohort does not match the manuscript counts. ",
    "Check the SEER release/export and case-selection settings."
  )
}

saveRDS(
  data_strict,
  file.path("results", "SEER_clean_analysis_dataset.rds")
)



###############################################################################
# 02_SEER_PSM_and_balance.R
#
# Purpose:
#   Reproduce the final main propensity-score model, 1:1 matching,
#   standardized balance assessment, and manuscript Table 1.
#
# Input:
#   results/SEER_clean_analysis_dataset.rds
#
# Output:
#   results/PSM_clinical_model.rds
#   results/SEER_PSM_dataset.rds
#   results/SEER_PSM_dataset.csv
#   results/Table1_SEER_pre_post_PSM.csv
#   results/Table1_SMD_summary.csv
#   results/PSM_balance_cobalt_standardized.csv
###############################################################################

required_packages <- c("dplyr", "MatchIt", "cobalt", "tableone")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

input_file <- file.path("results", "SEER_clean_analysis_dataset.rds")
if (!file.exists(input_file)) {
  stop("Run R/01_SEER_data_preparation.R first.")
}

data_strict <- readRDS(input_file)

# -----------------------------------------------------------------------------
# 1. Main propensity-score matching
#
# Saved final model specification verified from the original MatchIt object:
# Group_ID ~ Age_Group_65 + Sex + Race_Group + Marital_Status +
#            Stage_Final + Surgery + Chemo + Radiation
#
# Important:
# - Grade and T/N/M are NOT separate PSM covariates.
# - Logistic regression estimates propensity scores.
# - 1:1 greedy nearest-neighbor matching without replacement.
# - Caliper = 0.05 SD of the estimated propensity score.
# - m.order = "largest" is explicitly stated; this is the MatchIt default
#   when a propensity score is estimated.
# -----------------------------------------------------------------------------

PSM_clinical_model <- MatchIt::matchit(
  Group_ID ~
    Age_Group_65 +
    Sex +
    Race_Group +
    Marital_Status +
    Stage_Final +
    Surgery +
    Chemo +
    Radiation,
  data = data_strict,
  method = "nearest",
  distance = "glm",
  link = "logit",
  caliper = 0.05,
  std.caliper = TRUE,
  ratio = 1,
  replace = FALSE,
  discard = "none",
  m.order = "largest"
)

SEER_PSM_dataset <- MatchIt::match_data(
  PSM_clinical_model,
  data = data_strict,
  drop.unmatched = TRUE
)

# Ensure Cox reference levels remain exactly as specified in script 01.
SEER_PSM_dataset$Subtype <- factor(
  as.character(SEER_PSM_dataset$Subtype),
  levels = c("Keratinizing", "Non-keratinizing")
)

# -----------------------------------------------------------------------------
# 2. Match verification
# -----------------------------------------------------------------------------

cat("\n===== FINAL PSM MODEL =====\n")
print(PSM_clinical_model$call)

cat("\n===== MATCHED SAMPLE SIZE =====\n")
print(table(SEER_PSM_dataset$Subtype, useNA = "ifany"))
cat("Total matched N =", nrow(SEER_PSM_dataset), "\n")
cat(
  "Matched pairs =",
  length(unique(SEER_PSM_dataset$subclass)),
  "\n"
)

cat("\n===== CALIPER CHECK =====\n")
cat("Stored caliper on propensity-score scale =",
    PSM_clinical_model$caliper, "\n")
cat("SD of estimated propensity score =",
    sd(PSM_clinical_model$distance), "\n")
cat(
  "Stored caliper / SD(PS) =",
  unname(PSM_clinical_model$caliper /
           sd(PSM_clinical_model$distance)),
  "\n"
)

matched_counts <- table(SEER_PSM_dataset$Subtype)
if (nrow(SEER_PSM_dataset) != 4952L ||
    unname(matched_counts["Keratinizing"]) != 2476L ||
    unname(matched_counts["Non-keratinizing"]) != 2476L ||
    length(unique(SEER_PSM_dataset$subclass)) != 2476L) {
  warning(
    "Matched cohort does not reproduce 2,476 matched pairs. ",
    "Check data order, software version, and source SEER export."
  )
}

# -----------------------------------------------------------------------------
# 3. Cobalt standardized balance
# -----------------------------------------------------------------------------

bal_std <- cobalt::bal.tab(
  PSM_clinical_model,
  un = TRUE,
  binary = "std",
  thresholds = c(m = 0.1)
)

balance_detail <- as.data.frame(bal_std$Balance)
balance_detail$Term <- rownames(balance_detail)
rownames(balance_detail) <- NULL
balance_detail <- balance_detail |>
  dplyr::select(Term, dplyr::everything())


# -----------------------------------------------------------------------------
# 4. Reconstruct manuscript Table 1
# -----------------------------------------------------------------------------

matching_vars <- c(
  "Age_Group_65",
  "Sex",
  "Race_Group",
  "Marital_Status",
  "Stage_Final",
  "Surgery",
  "Chemo",
  "Radiation"
)

table_vars <- c(
  "Age_Group_65",
  "Sex",
  "Race_Group",
  "Marital_Status",
  "Grade_Final",
  "Stage_Final",
  "T_Final",
  "N_Final",
  "M_Final",
  "Chemo",
  "Radiation",
  "Surgery"
)

display_names <- c(
  Age_Group_65 = "Age",
  Sex = "Sex",
  Race_Group = "Race",
  Marital_Status = "Marital status",
  Grade_Final = "Grade",
  Stage_Final = "TNM stage",
  T_Final = "T stage",
  N_Final = "N stage",
  M_Final = "M stage",
  Chemo = "Chemotherapy",
  Radiation = "Radiation",
  Surgery = "Surgery"
)

display_levels <- list(
  Age_Group_65 = c("<65", ">=65"),
  Sex = c("Male", "Female"),
  Race_Group = c("White", "Black", "Other"),
  Marital_Status = c("Married", "No/Unknown"),
  Grade_Final = c("G1", "G2", "G3", "G4"),
  Stage_Final = c("I", "II", "III", "IV"),
  T_Final = c("T1", "T2", "T3", "T4"),
  N_Final = c("N0", "N1", "N2", "N3"),
  M_Final = c("M0", "M1"),
  Chemo = c("Yes", "No/Unknown"),
  Radiation = c("Yes", "No/Unknown"),
  Surgery = c("Yes", "No/Unknown")
)

format_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

get_p_test <- function(x, group) {
  keep <- !is.na(x) & !is.na(group)
  x <- droplevels(as.factor(x[keep]))
  group <- droplevels(as.factor(group[keep]))
  tab <- table(x, group)

  chi <- suppressWarnings(chisq.test(tab))

  if (any(chi$expected < 5)) {
    out <- tryCatch(
      list(p = fisher.test(tab)$p.value, method = "Fisher"),
      error = function(e) {
        set.seed(12345)
        list(
          p = fisher.test(
            tab,
            simulate.p.value = TRUE,
            B = 100000
          )$p.value,
          method = "Fisher"
        )
      }
    )
  } else {
    out <- list(p = chi$p.value, method = "Chi-square")
  }

  out
}

# Calculate overall SMDs for ALL baseline variables, not only PSM covariates.
# This follows the final revised manuscript table: grade and individual T/N/M
# components are also described with pre- and post-matching SMDs.
extract_overall_smd <- function(dat, vars) {
  tab1 <- tableone::CreateTableOne(
    vars = vars,
    strata = "Subtype",
    data = dat,
    factorVars = vars,
    test = FALSE
  )
  smd <- tableone::ExtractSmd(tab1)
  if (is.matrix(smd)) smd <- smd[, 1]
  smd <- abs(as.numeric(smd))
  names(smd) <- vars
  smd
}

smd_pre <- extract_overall_smd(data_strict, table_vars)
smd_post <- extract_overall_smd(SEER_PSM_dataset, table_vars)

SMD_summary <- data.frame(
  Variable = table_vars,
  Factor = unname(display_names[table_vars]),
  SMD_Pre = round(smd_pre[table_vars], 3),
  SMD_Post = round(smd_post[table_vars], 3),
  row.names = NULL
)


make_descriptive_table <- function(dat, vars, calculate_p = TRUE) {
  out <- list()

  group <- factor(
    as.character(dat$Subtype),
    levels = c("Keratinizing", "Non-keratinizing"),
    labels = c("KSCC", "NKSCC")
  )

  for (v in vars) {
    levs <- display_levels[[v]]
    x <- factor(as.character(dat[[v]]), levels = levs)

    keep <- !is.na(x) & !is.na(group)
    x2 <- x[keep]
    g2 <- group[keep]

    # Retain the prespecified display levels so pre- and post-matching
    # tables have identical row structures, including zero-count categories.
    tab <- table(x2, g2)
    pct <- prop.table(tab, margin = 2) * 100

    ptest <- if (calculate_p) get_p_test(x2, g2) else
      list(p = NA_real_, method = "")

    out[[v]] <- data.frame(
      Variable = v,
      Factor = c(
        unname(display_names[v]),
        rep("", nrow(tab) - 1)
      ),
      Level = rownames(tab),
      KSCC = sprintf(
        "%d (%.1f%%)",
        tab[, "KSCC"],
        pct[, "KSCC"]
      ),
      NKSCC = sprintf(
        "%d (%.1f%%)",
        tab[, "NKSCC"],
        pct[, "NKSCC"]
      ),
      P_value = c(
        format_p(ptest$p),
        rep("", nrow(tab) - 1)
      ),
      Test = c(
        ptest$method,
        rep("", nrow(tab) - 1)
      ),
      stringsAsFactors = FALSE
    )
  }

  dplyr::bind_rows(out)
}

# Between-group P values are calculated only before matching.
pre_table <- make_descriptive_table(data_strict, table_vars, calculate_p = TRUE)
post_table <- make_descriptive_table(
  SEER_PSM_dataset,
  table_vars,
  calculate_p = FALSE
)

Table1_final <- data.frame(
  Variable = pre_table$Variable,
  Factor = pre_table$Factor,
  Level = pre_table$Level,
  Pre_KSCC = pre_table$KSCC,
  Pre_NKSCC = pre_table$NKSCC,
  Pre_P = pre_table$P_value,
  SMD_Pre = "",
  Post_KSCC = post_table$KSCC,
  Post_NKSCC = post_table$NKSCC,
  SMD_Post = "",
  stringsAsFactors = FALSE
)

for (v in table_vars) {
  first_row <- which(Table1_final$Variable == v)[1]
  Table1_final$SMD_Pre[first_row] <- sprintf("%.3f", smd_pre[v])
  Table1_final$SMD_Post[first_row] <- sprintf("%.3f", smd_post[v])
}


cat("\n===== POST-PSM OVERALL SMD =====\n")
print(SMD_summary, row.names = FALSE)

stage_smd <- unname(smd_post["Stage_Final"])
cat("\nPost-PSM overall TNM-stage SMD =", stage_smd, "\n")
if (is.finite(stage_smd) && abs(stage_smd - 0.175) > 0.01) {
  warning(
    "Post-PSM TNM-stage SMD differs materially from the manuscript value (~0.175)."
  )
}

# -----------------------------------------------------------------------------
# 5. Save model/data objects
# -----------------------------------------------------------------------------

saveRDS(
  PSM_clinical_model,
  file.path("results", "PSM_clinical_model.rds")
)

saveRDS(
  SEER_PSM_dataset,
  file.path("results", "SEER_PSM_dataset.rds")
)



###############################################################################
# 03_SEER_survival_analysis.R
#
# Purpose:
#   Reproduce SEER survival analyses and Supplementary Table S1.
#
# Includes:
#   - Reverse Kaplan-Meier follow-up
#   - Kaplan-Meier and log-rank tests before/after PSM
#   - Cluster-robust univariable Cox models in matched pairs
#   - Cluster-robust multivariable Cox model in matched pairs
#   - Schoenfeld proportional-hazards tests
#
# Inputs:
#   results/SEER_clean_analysis_dataset.rds
#   results/SEER_PSM_dataset.rds
###############################################################################

required_packages <- c("survival", "broom", "dplyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

pre_file <- file.path("results", "SEER_clean_analysis_dataset.rds")
post_file <- file.path("results", "SEER_PSM_dataset.rds")

if (!file.exists(pre_file) || !file.exists(post_file)) {
  stop("Run scripts 01 and 02 before the survival-analysis script.")
}

data_strict <- readRDS(pre_file)
SEER_PSM_dataset <- readRDS(post_file)

# -----------------------------------------------------------------------------
# 1. Explicit Cox reference levels
# -----------------------------------------------------------------------------

set_survival_levels <- function(dat) {
  dat |>
    dplyr::mutate(
      Subtype = factor(
        as.character(Subtype),
        levels = c("Keratinizing", "Non-keratinizing")
      ),
      Age_Group_65 = factor(
        as.character(Age_Group_65),
        levels = c("<65", ">=65")
      ),
      Sex = factor(
        as.character(Sex),
        levels = c("Female", "Male")
      ),
      Race_Group = factor(
        as.character(Race_Group),
        levels = c("Black", "White", "Other")
      ),
      Marital_Status = factor(
        as.character(Marital_Status),
        levels = c("Married", "No/Unknown")
      ),
      Grade_Final = factor(
        as.character(Grade_Final),
        levels = c("G1", "G2", "G3", "G4")
      ),
      Stage_Final = factor(
        as.character(Stage_Final),
        levels = c("I", "II", "III", "IV")
      ),
      T_Final = factor(
        as.character(T_Final),
        levels = c("T1", "T2", "T3", "T4")
      ),
      N_Final = factor(
        as.character(N_Final),
        levels = c("N0", "N1", "N2", "N3")
      ),
      M_Final = factor(
        as.character(M_Final),
        levels = c("M0", "M1")
      ),
      Chemo = factor(
        as.character(Chemo),
        levels = c("No/Unknown", "Yes")
      ),
      Radiation = factor(
        as.character(Radiation),
        levels = c("No/Unknown", "Yes")
      ),
      Surgery = factor(
        as.character(Surgery),
        levels = c("No/Unknown", "Yes")
      )
    )
}

data_strict <- set_survival_levels(data_strict)
SEER_PSM_dataset <- set_survival_levels(SEER_PSM_dataset)

# -----------------------------------------------------------------------------
# 2. Reverse Kaplan-Meier median follow-up
# -----------------------------------------------------------------------------

reverse_km_all <- survival::survfit(
  survival::Surv(
    Survival_Months,
    1 - Status_OS
  ) ~ 1,
  data = data_strict
)

followup_table <- summary(reverse_km_all)$table
median_followup <- unname(followup_table["median"])
followup_lcl <- unname(followup_table["0.95LCL"])
followup_ucl <- unname(followup_table["0.95UCL"])

cat("\n===== REVERSE KM FOLLOW-UP =====\n")
cat(
  "Median follow-up =",
  median_followup,
  "months (95% CI ",
  followup_lcl, "-",
  followup_ucl, ")\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# 3. Kaplan-Meier and log-rank tests
# -----------------------------------------------------------------------------

km_pre <- survival::survfit(
  survival::Surv(Survival_Months, Status_OS) ~ Subtype,
  data = data_strict
)

logrank_pre <- survival::survdiff(
  survival::Surv(Survival_Months, Status_OS) ~ Subtype,
  data = data_strict
)

km_post <- survival::survfit(
  survival::Surv(Survival_Months, Status_OS) ~ Subtype,
  data = SEER_PSM_dataset
)

logrank_post <- survival::survdiff(
  survival::Surv(Survival_Months, Status_OS) ~ Subtype,
  data = SEER_PSM_dataset
)

logrank_p <- function(x) {
  stats::pchisq(
    x$chisq,
    df = length(x$n) - 1L,
    lower.tail = FALSE
  )
}

km_pre_table <- as.data.frame(summary(km_pre)$table)
km_pre_table$Stratum <- rownames(km_pre_table)
rownames(km_pre_table) <- NULL

km_post_table <- as.data.frame(summary(km_post)$table)
km_post_table$Stratum <- rownames(km_post_table)
rownames(km_post_table) <- NULL



# -----------------------------------------------------------------------------
# 4. Matched-cohort univariable Cox regression
#
# Every matched-cohort Cox model uses cluster(subclass) to account for
# within-pair dependence. Overall TNM stage is included here (univariable)
# but is not entered into the multivariable model.
# -----------------------------------------------------------------------------

univariable_vars <- c(
  "Subtype",
  "Age_Group_65",
  "Sex",
  "Race_Group",
  "Marital_Status",
  "Grade_Final",
  "Stage_Final",
  "T_Final",
  "N_Final",
  "M_Final",
  "Chemo",
  "Radiation",
  "Surgery"
)

fit_univariable <- function(v) {
  f <- stats::as.formula(
    paste0(
      "survival::Surv(Survival_Months, Status_OS) ~ ",
      v,
      " + cluster(subclass)"
    )
  )

  fit <- survival::coxph(
    f,
    data = SEER_PSM_dataset,
    ties = "efron"
  )

  tt <- broom::tidy(
    fit,
    exponentiate = TRUE,
    conf.int = TRUE
  )

  tt$Variable <- v
  tt
}

univariable_cox <- dplyr::bind_rows(
  lapply(univariable_vars, fit_univariable)
)


# -----------------------------------------------------------------------------
# 5. Matched-cohort multivariable Cox regression
#
# Current manuscript model:
# subtype + age + sex + marital status + grade + T + N + M +
# surgery + chemotherapy + radiotherapy
#
# Race and overall TNM stage are not included in this multivariable model.
# -----------------------------------------------------------------------------

cox_post_adjusted <- survival::coxph(
  survival::Surv(
    Survival_Months,
    Status_OS
  ) ~
    Subtype +
    Age_Group_65 +
    Sex +
    Marital_Status +
    Grade_Final +
    T_Final +
    N_Final +
    M_Final +
    Surgery +
    Chemo +
    Radiation +
    cluster(subclass),
  data = SEER_PSM_dataset,
  ties = "efron"
)

multivariable_cox <- broom::tidy(
  cox_post_adjusted,
  exponentiate = TRUE,
  conf.int = TRUE
)


# -----------------------------------------------------------------------------
# 6. Proportional-hazards assumption
# -----------------------------------------------------------------------------

ph_test <- survival::cox.zph(cox_post_adjusted)

ph_table <- as.data.frame(ph_test$table)
ph_table$Term <- rownames(ph_table)
rownames(ph_table) <- NULL
ph_table <- ph_table |>
  dplyr::select(Term, dplyr::everything())


# -----------------------------------------------------------------------------
# 7. Manuscript-level validation summary
# -----------------------------------------------------------------------------

get_median_by_stratum <- function(km_object, pattern) {
  tab <- summary(km_object)$table
  idx <- grep(pattern, rownames(tab), fixed = TRUE)
  if (length(idx) != 1L) return(NA_real_)
  unname(tab[idx, "median"])
}

subtype_multiv <- multivariable_cox |>
  dplyr::filter(grepl("^Subtype", term))

subtype_univ <- univariable_cox |>
  dplyr::filter(
    Variable == "Subtype",
    grepl("^Subtype", term)
  )

ph_subtype <- ph_table |>
  dplyr::filter(Term == "Subtype")

ph_global <- ph_table |>
  dplyr::filter(Term == "GLOBAL")

validation_summary <- data.frame(
  Metric = c(
    "Original cohort N",
    "Deaths",
    "Matched cohort N",
    "Matched pairs",
    "Median follow-up (months)",
    "Pre-PSM KSCC median OS",
    "Pre-PSM NKSCC median OS",
    "Post-PSM KSCC median OS",
    "Post-PSM NKSCC median OS",
    "Pre-PSM log-rank P",
    "Post-PSM log-rank P",
    "Matched univariable subtype HR",
    "Matched univariable subtype CI low",
    "Matched univariable subtype CI high",
    "Matched multivariable subtype HR",
    "Matched multivariable subtype CI low",
    "Matched multivariable subtype CI high",
    "Matched multivariable subtype P",
    "Schoenfeld subtype P",
    "Schoenfeld GLOBAL P"
  ),
  Value = c(
    nrow(data_strict),
    sum(data_strict$Status_OS == 1),
    nrow(SEER_PSM_dataset),
    length(unique(SEER_PSM_dataset$subclass)),
    median_followup,
    get_median_by_stratum(km_pre, "Subtype=Keratinizing"),
    get_median_by_stratum(km_pre, "Subtype=Non-keratinizing"),
    get_median_by_stratum(km_post, "Subtype=Keratinizing"),
    get_median_by_stratum(km_post, "Subtype=Non-keratinizing"),
    logrank_p(logrank_pre),
    logrank_p(logrank_post),
    subtype_univ$estimate[1],
    subtype_univ$conf.low[1],
    subtype_univ$conf.high[1],
    subtype_multiv$estimate[1],
    subtype_multiv$conf.low[1],
    subtype_multiv$conf.high[1],
    subtype_multiv$p.value[1],
    ph_subtype$p[1],
    ph_global$p[1]
  )
)


cat("\n===== KEY SEER RESULTS =====\n")
print(validation_summary, row.names = FALSE)

# Soft checks against the manuscript.
check_close <- function(actual, expected, tolerance, label) {
  if (length(actual) == 0L || !is.finite(actual) ||
      abs(actual - expected) > tolerance) {
    warning(
      label,
      " differs from the manuscript check (expected approximately ",
      expected, ")."
    )
  }
}

check_close(median_followup, 51, 0.01, "Median follow-up")
check_close(
  subtype_univ$estimate[1],
  0.88,
  0.02,
  "Matched univariable subtype HR"
)
check_close(
  subtype_multiv$estimate[1],
  0.8014,
  0.01,
  "Matched multivariable subtype HR"
)
check_close(
  ph_subtype$p[1],
  0.9412,
  0.01,
  "Schoenfeld subtype P"
)



###############################################################################
# 04_SEER_sensitivity_analyses.R
#
# Purpose:
#   Reproduce the finalized SEER sensitivity analyses reported in the
#   manuscript and response to reviewers.
#
# Analyses:
#   A. Matched-cohort multivariable Cox model excluding histological grade.
#   B. Matched-cohort stratified Cox model for covariates violating PH.
#   C. Exact matching on overall TNM stage, followed by matched Cox analysis.
#   D. Unmatched-cohort models without grade or post-diagnosis treatments:
#      - adjustment for sex, race, and marital status;
#      - additional adjustment for staging source;
#      - stratification by age group, overall TNM stage, and staging source.
#
# Inputs:
#   results/SEER_clean_analysis_dataset.rds
#   results/SEER_PSM_dataset.rds
#
# Outputs:
#   CSV summaries and RDS objects in results/.
###############################################################################

required_sensitivity_packages <- c("survival", "MatchIt", "cobalt", "broom", "dplyr")
missing_sensitivity_packages <- required_sensitivity_packages[
  !vapply(
    required_sensitivity_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]
if (length(missing_sensitivity_packages) > 0) {
  stop(
    "Missing packages for SEER sensitivity analyses: ",
    paste(missing_sensitivity_packages, collapse = ", ")
  )
}

# Re-load the saved analysis datasets to make this section independently auditable.
data_strict <- readRDS(
  file.path("results", "SEER_clean_analysis_dataset.rds")
)
SEER_PSM_dataset <- readRDS(
  file.path("results", "SEER_PSM_dataset.rds")
)

set_sensitivity_levels <- function(dat) {
  dat |>
    dplyr::mutate(
      Subtype = factor(
        as.character(Subtype),
        levels = c("Keratinizing", "Non-keratinizing")
      ),
      Age_Group_65 = factor(
        as.character(Age_Group_65),
        levels = c("<65", ">=65")
      ),
      Sex = factor(
        as.character(Sex),
        levels = c("Female", "Male")
      ),
      Race_Group = factor(
        as.character(Race_Group),
        levels = c("Black", "White", "Other")
      ),
      Marital_Status = factor(
        as.character(Marital_Status),
        levels = c("Married", "No/Unknown")
      ),
      Grade_Final = factor(
        as.character(Grade_Final),
        levels = c("G1", "G2", "G3", "G4")
      ),
      Stage_Final = factor(
        as.character(Stage_Final),
        levels = c("I", "II", "III", "IV")
      ),
      Stage_Source = factor(
        as.character(Stage_Source),
        levels = c("AJCC 6th", "AJCC 7th", "EOD 2018")
      ),
      T_Final = factor(
        as.character(T_Final),
        levels = c("T1", "T2", "T3", "T4")
      ),
      N_Final = factor(
        as.character(N_Final),
        levels = c("N0", "N1", "N2", "N3")
      ),
      M_Final = factor(
        as.character(M_Final),
        levels = c("M0", "M1")
      ),
      Surgery = factor(
        as.character(Surgery),
        levels = c("No/Unknown", "Yes")
      ),
      Chemo = factor(
        as.character(Chemo),
        levels = c("No/Unknown", "Yes")
      ),
      Radiation = factor(
        as.character(Radiation),
        levels = c("No/Unknown", "Yes")
      )
    )
}

data_strict <- set_sensitivity_levels(data_strict)
SEER_PSM_dataset <- set_sensitivity_levels(SEER_PSM_dataset)

# Manuscript consistency checks are warnings, not forced substitutions.
check_sensitivity_value <- function(actual, expected, tolerance, label) {
  if (
    length(actual) != 1L ||
    is.na(actual) ||
    !is.finite(actual) ||
    abs(actual - expected) > tolerance
  ) {
    warning(
      label,
      " differs from the manuscript anchor (approximately ",
      expected,
      "). Review data/version and model specification."
    )
  }
}

# Common extraction function: HR is for NKSCC versus KSCC.
extract_subtype_result <- function(fit, model_label) {
  sm <- summary(fit)
  term_index <- grep(
    "^SubtypeNon-keratinizing$",
    rownames(sm$coefficients)
  )

  if (length(term_index) != 1L) {
    stop(
      "Could not uniquely identify the NKSCC-versus-KSCC coefficient in: ",
      model_label
    )
  }

  data.frame(
    Model = model_label,
    N = fit$n,
    Deaths = fit$nevent,
    HR = unname(sm$conf.int[term_index, "exp(coef)"]),
    CI_lower = unname(sm$conf.int[term_index, "lower .95"]),
    CI_upper = unname(sm$conf.int[term_index, "upper .95"]),
    P_value = unname(sm$coefficients[term_index, "Pr(>|z|)"]),
    stringsAsFactors = FALSE
  )
}

extract_ph_result <- function(fit, model_label) {
  zph <- survival::cox.zph(fit)
  tab <- as.data.frame(zph$table)
  tab$Term <- rownames(tab)
  rownames(tab) <- NULL
  tab$Model <- model_label
  tab |>
    dplyr::select(Model, Term, dplyr::everything())
}

# ---------------------------------------------------------------------------
# A. Matched-cohort multivariable Cox model excluding histological grade
# ---------------------------------------------------------------------------

cox_matched_no_grade <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Age_Group_65 +
    Sex +
    Marital_Status +
    T_Final +
    N_Final +
    M_Final +
    Surgery +
    Chemo +
    Radiation +
    cluster(subclass),
  data = SEER_PSM_dataset,
  ties = "efron"
)

no_grade_result <- extract_subtype_result(
  cox_matched_no_grade,
  "Matched multivariable Cox: excluding histological grade"
)


# ---------------------------------------------------------------------------
# B. Matched-cohort stratified Cox model
#
# Age group, T, N, M, and surgery are stratification factors because these
# variables showed evidence of non-proportional hazards in the primary model.
# Subtype, sex, marital status, grade, chemotherapy, and radiotherapy remain
# covariates. Matched-pair dependence is addressed using cluster(subclass).
# ---------------------------------------------------------------------------

cox_matched_stratified <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Sex +
    Marital_Status +
    Grade_Final +
    Chemo +
    Radiation +
    strata(
      Age_Group_65,
      T_Final,
      N_Final,
      M_Final,
      Surgery
    ) +
    cluster(subclass),
  data = SEER_PSM_dataset,
  ties = "efron"
)

matched_stratified_result <- extract_subtype_result(
  cox_matched_stratified,
  "Matched stratified Cox: age, T, N, M, and surgery strata"
)

matched_ph_primary <- extract_ph_result(
  cox_post_adjusted,
  "Primary matched multivariable Cox"
)
matched_ph_stratified <- extract_ph_result(
  cox_matched_stratified,
  "Matched stratified Cox"
)

# ---------------------------------------------------------------------------
# C. Exact matching on overall TNM stage
#
# The original PSM remains the primary analysis. Exact stage matching is a
# sensitivity analysis; all other propensity-score covariates and matching
# settings are retained.
# ---------------------------------------------------------------------------

PSM_exact_stage_model <- MatchIt::matchit(
  Group_ID ~
    Age_Group_65 +
    Sex +
    Race_Group +
    Marital_Status +
    Stage_Final +
    Surgery +
    Chemo +
    Radiation,
  data = data_strict,
  method = "nearest",
  distance = "glm",
  link = "logit",
  caliper = 0.05,
  std.caliper = TRUE,
  ratio = 1,
  replace = FALSE,
  discard = "none",
  m.order = "largest",
  exact = ~ Stage_Final
)

SEER_exact_stage_dataset <- MatchIt::match_data(
  PSM_exact_stage_model,
  data = data_strict,
  drop.unmatched = TRUE
)
SEER_exact_stage_dataset <- set_sensitivity_levels(SEER_exact_stage_dataset)

exact_counts <- table(SEER_exact_stage_dataset$Subtype)
exact_pairs <- length(unique(SEER_exact_stage_dataset$subclass))

cat("\n===== EXACT TNM-STAGE MATCHING =====\n")
print(exact_counts)
cat("Exact-stage matched pairs =", exact_pairs, "\n")

if (
  nrow(SEER_exact_stage_dataset) != 4914L ||
  exact_pairs != 2457L ||
  unname(exact_counts["Keratinizing"]) != 2457L ||
  unname(exact_counts["Non-keratinizing"]) != 2457L
) {
  warning(
    "Exact-stage matching did not reproduce the manuscript target of ",
    "2,457 pairs. Check the source SEER export, MatchIt version, and data order."
  )
}

exact_balance <- cobalt::bal.tab(
  PSM_exact_stage_model,
  un = TRUE,
  binary = "std",
  thresholds = c(m = 0.1)
)

exact_balance_df <- as.data.frame(exact_balance$Balance)
exact_balance_df$Term <- rownames(exact_balance_df)
rownames(exact_balance_df) <- NULL
exact_balance_df <- exact_balance_df |>
  dplyr::select(Term, dplyr::everything())


# Overall SMDs for all baseline variables in the exact-matched cohort.
exact_smd <- extract_overall_smd(
  SEER_exact_stage_dataset,
  table_vars
)

exact_smd_summary <- data.frame(
  Variable = table_vars,
  Factor = unname(display_names[table_vars]),
  SMD_Exact_Matched = round(exact_smd[table_vars], 3),
  stringsAsFactors = FALSE
)

# Expected balance anchors from the final manuscript:
# overall-stage SMD = 0.000; radiotherapy SMD = 0.153.
check_sensitivity_value(
  exact_smd["Stage_Final"],
  0.000,
  0.005,
  "Exact-matched overall TNM-stage SMD"
)
check_sensitivity_value(
  exact_smd["Radiation"],
  0.153,
  0.03,
  "Exact-matched radiotherapy SMD"
)


cox_exact_stage <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Age_Group_65 +
    Sex +
    Marital_Status +
    Grade_Final +
    T_Final +
    N_Final +
    M_Final +
    Surgery +
    Chemo +
    Radiation +
    cluster(subclass),
  data = SEER_exact_stage_dataset,
  ties = "efron"
)

exact_stage_result <- extract_subtype_result(
  cox_exact_stage,
  "Exact TNM-stage matched multivariable Cox"
)


saveRDS(
  PSM_exact_stage_model,
  file.path("results", "SEER_exact_stage_PSM_model.rds")
)
saveRDS(
  SEER_exact_stage_dataset,
  file.path("results", "SEER_exact_stage_matched_dataset.rds")
)

# ---------------------------------------------------------------------------
# D. Unmatched-cohort sensitivity analyses
#
# These models deliberately exclude histological grade and post-diagnosis
# treatments. Model 1 adjusts for sex, race, and marital status. Model 2
# additionally adjusts for staging source. Model 3 stratifies by age group,
# overall TNM stage, and staging source.
# ---------------------------------------------------------------------------

cox_unmatched_sens1 <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Sex +
    Race_Group +
    Marital_Status,
  data = data_strict,
  ties = "efron"
)

cox_unmatched_sens2 <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Sex +
    Race_Group +
    Marital_Status +
    Stage_Source,
  data = data_strict,
  ties = "efron"
)

cox_unmatched_stratified <- survival::coxph(
  survival::Surv(Survival_Months, Status_OS) ~
    Subtype +
    Sex +
    Race_Group +
    Marital_Status +
    strata(Age_Group_65, Stage_Final, Stage_Source),
  data = data_strict,
  ties = "efron"
)

unmatched_sensitivity_results <- dplyr::bind_rows(
  extract_subtype_result(
    cox_unmatched_sens1,
    "Unmatched cohort: sex, race, and marital-status adjusted"
  ),
  extract_subtype_result(
    cox_unmatched_sens2,
    "Unmatched cohort: additionally adjusted for staging source"
  ),
  extract_subtype_result(
    cox_unmatched_stratified,
    "Unmatched cohort: stratified by age, overall stage, and staging source"
  )
)

unmatched_ph_results <- dplyr::bind_rows(
  extract_ph_result(
    cox_unmatched_sens2,
    "Unmatched cohort: staging-source adjusted model"
  ),
  extract_ph_result(
    cox_unmatched_stratified,
    "Unmatched cohort: stratified model"
  )
)

sensitivity_summary <- dplyr::bind_rows(
  no_grade_result,
  matched_stratified_result,
  exact_stage_result,
  unmatched_sensitivity_results
)



cat("\n===== FINALIZED SEER SENSITIVITY RESULTS =====\n")
print(sensitivity_summary, digits = 4, row.names = FALSE)



check_sensitivity_value(
  no_grade_result$HR,
  0.83,
  0.03,
  "Matched model excluding grade HR"
)
check_sensitivity_value(
  matched_stratified_result$HR,
  0.829,
  0.03,
  "Matched stratified Cox HR"
)
check_sensitivity_value(
  exact_stage_result$HR,
  0.802,
  0.03,
  "Exact-stage matched Cox HR"
)
check_sensitivity_value(
  unmatched_sensitivity_results$HR[1],
  0.824,
  0.03,
  "Unmatched sensitivity model 1 HR"
)
check_sensitivity_value(
  unmatched_sensitivity_results$HR[2],
  0.900,
  0.03,
  "Unmatched sensitivity model 2 HR"
)
check_sensitivity_value(
  unmatched_sensitivity_results$HR[3],
  0.917,
  0.03,
  "Unmatched stratified Cox HR"
)

# Save reproducibility information after the sensitivity analyses.
